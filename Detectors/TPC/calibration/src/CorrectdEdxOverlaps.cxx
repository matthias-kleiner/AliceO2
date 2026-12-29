// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file CorrectdEdxOverlaps.cxx

#include "TPCCalibration/CorrectdEdxOverlaps.h"

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <thread>
#include "DataFormatsTPC/Constants.h"
#include "DataFormatsTPC/PIDResponse.h"
#include "TPCBase/ParameterElectronics.h"
#include "TPCBase/ParameterGas.h"

using namespace o2::tpc;

namespace
{
constexpr int Window = 2; // the cluster finder uses the peak +- 2 pads and time bins (InnerNeighbors and OuterNeighbors in CfConsts.h)
constexpr int NWindow = 2 * Window + 1;
constexpr int Margin = 2 * Window;      // of the map of the peaks
constexpr int NAround = 2 * Margin + 1; // pads and time bins around a peak which matter for its share of the charge

using Pulse = std::array<float, NWindow>;

/// number of peaks in 3 and in 5 pads around every pad of the window, for all combinations of peaks in the NAround pads of a time bin. One byte per pad of the window, so that the counts of several time bins are added at once
class PeakCounts
{
 public:
  PeakCounts()
  {
    for (uint32_t peaks = 0; peaks < mInner.size(); ++peaks) {
      for (int iPad = 0; iPad < NWindow; ++iPad) {
        mInner[peaks] |= static_cast<uint64_t>(std::popcount((peaks >> (iPad + 1)) & 0b111u)) << (8 * iPad);
        mAll[peaks] |= static_cast<uint64_t>(std::popcount((peaks >> iPad) & 0b11111u)) << (8 * iPad);
      }
    }
  }
  uint64_t getInner(const uint32_t peaks) const { return mInner[peaks]; }
  uint64_t getAll(const uint32_t peaks) const { return mAll[peaks]; }

 private:
  std::array<uint64_t, 1 << NAround> mInner{};
  std::array<uint64_t, 1 << NAround> mAll{};
};
const PeakCounts peakCounts;

/// error function from a table with second-order expansion around the closest entry: as exact as std::erf in single precision (1e-7) and several times faster
class FastErf
{
 public:
  FastErf()
  {
    for (int i = 0; i <= NBins; ++i) {
      const double x = static_cast<double>(i) / BinsPerUnit;
      mValue[i] = std::erf(x);
      mSlope[i] = 2. / std::sqrt(M_PI) * std::exp(-x * x);
    }
  }

  float operator()(const float x) const
  {
    const float absX = std::abs(x);
    if (absX >= Max) {
      return std::copysign(1.f, x);
    }
    const int bin = static_cast<int>(absX * BinsPerUnit + 0.5f);
    const float centre = bin * (1.f / BinsPerUnit);
    const float d = absX - centre;
    return std::copysign(mValue[bin] + d * mSlope[bin] * (1.f - d * centre), x);
  }

 private:
  static constexpr int BinsPerUnit = 256;
  static constexpr float Max = 4.f; // erf is 1 in single precision from 3.9 on
  static constexpr int NBins = static_cast<int>(Max) * BinsPerUnit;
  std::array<float, NBins + 1> mValue{};
  std::array<float, NBins + 1> mSlope{};
};
const FastErf fastErf;

/// fraction of a Gaussian in the bins of the window around centre
Pulse getPulse(const float mean, const float sigma, const int centre)
{
  Pulse pulse{};
  const float scale = 1.f / (sigma * std::sqrt(2.f));
  float low = fastErf((centre - Window - 0.5f - mean) * scale);
  for (int i = 0; i < NWindow; ++i) {
    const float high = fastErf((centre - Window + 0.5f + i - mean) * scale);
    pulse[i] = 0.5f * (high - low);
    low = high;
  }
  return pulse;
}

float toY(const int row, const float pad) { return (pad - 0.5f * (o2::gpu::GPUTPCGeometry::NPads(row) - 1)) * o2::gpu::GPUTPCGeometry::PadWidth(row); }
float toPad(const int row, const float y) { return y / o2::gpu::GPUTPCGeometry::PadWidth(row) + 0.5f * (o2::gpu::GPUTPCGeometry::NPads(row) - 1); }

/// call function(point) for all points in the time window around points[index], without the point itself
template <typename Points, typename Function>
void forNeighbours(const Points& points, const size_t index, const float window, Function&& function)
{
  const float time = points[index].time;
  for (size_t j = index + 1; j < points.size() && points[j].time < time + window; ++j) {
    function(points[j]);
  }
  for (size_t j = index; j > 0 && points[j - 1].time >= time - window; --j) {
    function(points[j - 1]);
  }
}
} // namespace

size_t CorrectdEdxOverlaps::Buffers::getMemory() const
{
  size_t memory = hits.capacity() * sizeof(Hit) + peaks.capacity() + attached.capacity() + freeClusters.capacity() * sizeof(freeClusters[0]) + pairs.capacity() * sizeof(pairs[0]) + firstOfBin.capacity() * sizeof(firstOfBin[0]) + sorted.capacity() * sizeof(RowPoint);
  for (const auto& row : points) {
    memory += row.capacity() * sizeof(RowPoint);
  }
  return memory;
}

template <typename Function>
void CorrectdEdxOverlaps::forSectors(std::vector<Buffers>& buffers, Function&& function) const
{
  std::atomic<int> next{0};
  auto work = [&next, &function](Buffers& buffer) {
    for (int sector = next++; sector < constants::MAXSECTOR; sector = next++) {
      function(sector, buffer);
    }
  };
  std::vector<std::thread> threads;
  for (size_t i = 1; i < buffers.size(); ++i) {
    threads.emplace_back(work, std::ref(buffers[i]));
  }
  work(buffers[0]);
  for (auto& thread : threads) {
    thread.join();
  }
}

bool CorrectdEdxOverlaps::setCorrecteddEdx(TrackTPC& track, const dEdxInfo& corrected, const bool keepOriginal)
{
  const auto valid = [](const float dEdx) { return dEdx > 0.f && dEdx < 1.e6f ? dEdx : 0.f; };
  const auto original = track.getdEdx();
  auto dEdx = corrected;
  dEdx.dEdxTotIROC = valid(corrected.dEdxTotIROC);
  dEdx.dEdxTotOROC1 = valid(corrected.dEdxTotOROC1);
  dEdx.dEdxTotOROC2 = valid(corrected.dEdxTotOROC2);
  dEdx.dEdxTotOROC3 = valid(corrected.dEdxTotOROC3);
  dEdx.dEdxTotTPC = valid(corrected.dEdxTotTPC);
  dEdx.dEdxMaxIROC = original.dEdxMaxIROC;
  dEdx.dEdxMaxOROC1 = original.dEdxMaxOROC1;
  dEdx.dEdxMaxOROC2 = original.dEdxMaxOROC2;
  dEdx.dEdxMaxOROC3 = original.dEdxMaxOROC3;
  dEdx.dEdxMaxTPC = original.dEdxMaxTPC;
  track.setdEdx(dEdx);
  const bool hasdEdx = dEdx.dEdxTotTPC > 0.f;
  if (!hasdEdx) {
    track.setdEdxAlt(dEdxInfo{});
  } else if (keepOriginal) {
    track.setdEdxAlt(original);
  }
  return hasdEdx;
}

CorrectdEdxOverlaps::PulseWidth CorrectdEdxOverlaps::getPulseWidth() const
{
  const auto& gas = ParameterGas::Instance();
  const auto& electronics = ParameterElectronics::Instance();
  // standard deviation of the pulse t^4 exp(-4 t / PeakingTime), SAMPAProcessing::getGamma4()
  const float sigmaElectronics = std::sqrt(5.f) / 4.f * electronics.PeakingTime;
  const float vDrift = mVDrift > 0.f ? mVDrift : gas.DriftV;
  return {gas.DiffT, gas.DiffL, sigmaElectronics / electronics.ZbinWidth, vDrift * electronics.ZbinWidth};
}

void CorrectdEdxOverlaps::process(const ClusterNativeAccess& clusters, std::span<const TrackTPC> tracks, std::span<const TPCClRefElem> clusterReferences)
{
  mClusters = &clusters;
  mTracks = tracks;
  mClusterReferences = clusterReferences;
  mPulseWidth = getPulseWidth();
  const float maxdEdx = dEdxOverlapParam::Instance().maxdEdx;
  const float defaultdEdx = PIDResponse().getMIP(); // for neighbours without dE/dx: minimum ionising particle

  const size_t nTracks = tracks.size();
  mTrackInfo.resize(nTracks);
  mFirstOverlap.assign(nTracks + 1, 0);
  for (auto& list : mTracksOfSector) {
    list.clear();
  }
  for (size_t i = 0; i < nTracks; ++i) {
    const auto& track = tracks[i];
    const float dEdx = track.getdEdx().dEdxTotTPC;
    mTrackInfo[i] = {dEdx > 0.f ? std::min(dEdx, maxdEdx) : defaultdEdx, track.getTgl(), track.getX(), track.getZ()};
    uint64_t sectors = 0;
    for (int k = 0; k < track.getNClusterReferences(); ++k) {
      uint8_t sector = 0;
      uint8_t row = 0;
      uint32_t index = 0;
      track.getClusterReference(clusterReferences, k, sector, row, index);
      if (!(sectors & (1ull << sector))) {
        sectors |= 1ull << sector;
        mTracksOfSector[sector].emplace_back(i);
      }
    }
    mFirstOverlap[i + 1] = mFirstOverlap[i] + track.getNClusterReferences();
  }
  mOverlaps.assign(mFirstOverlap[nTracks], ClusterOverlap{});

  std::vector<Buffers> buffers(std::clamp(mNThreads, 1, static_cast<int>(constants::MAXSECTOR)));
  forSectors(buffers, [this](const int sector, Buffers& buffer) {
    fillPoints(sector, buffer);
    findPairs(sector, buffer);
  });
  selectSameParticle(buffers);
  forSectors(buffers, [this](const int sector, Buffers& buffer) {
    fillPoints(sector, buffer);
    for (int row = 0; row < Geo::NROWS; ++row) {
      calculateRow(sector, row, buffer);
    }
  });

  mMemory = mOverlaps.capacity() * sizeof(ClusterOverlap) + mTrackInfo.capacity() * sizeof(TrackInfo) + mFirstOverlap.capacity() * sizeof(uint32_t) + mSameParticle.capacity() * sizeof(uint64_t) + mHasSameParticle.capacity();
  for (const auto& buffer : buffers) {
    mMemory += buffer.getMemory();
  }
  for (const auto& list : mTracksOfSector) {
    mMemory += list.capacity() * sizeof(uint32_t);
  }
}

void CorrectdEdxOverlaps::fillPoints(const int sector, Buffers& buffers)
{
  const auto& param = dEdxOverlapParam::Instance();
  for (auto& row : buffers.points) {
    row.clear();
  }
  auto& hits = buffers.hits;
  for (const auto iTrack : mTracksOfSector[sector]) {
    const auto& track = mTracks[iTrack];
    const int nHits = track.getNClusterReferences();
    hits.resize(nHits);
    for (int k = 0; k < nHits; ++k) {
      uint8_t hitSector = 0;
      uint8_t row = 0;
      uint32_t index = 0;
      track.getClusterReference(mClusterReferences, k, hitSector, row, index);
      hits[k] = {hitSector, row, static_cast<int>(index), 0.f, 0.f};
      if (hitSector == sector) {
        const auto& cluster = mClusters->clusters[sector][row][index];
        hits[k].y = toY(row, cluster.getPad());
        hits[k].time = cluster.getTime();
      }
    }
    uint32_t crossing = 0;
    for (int k = 0; k < nHits; ++k) {
      const auto& hit = hits[k];
      if (hit.sector != sector) {
        continue;
      }
      // closest clusters of the track in other rows
      int before = k - 1;
      int after = k + 1;
      while (before >= 0 && hits[before].row == hit.row) {
        --before;
      }
      while (after < nHits && hits[after].row == hit.row) {
        ++after;
      }
      const bool hasBefore = before >= 0 && hits[before].sector == sector && std::abs(hits[before].row - hit.row) <= param.maxGap;
      const bool hasAfter = after < nHits && hits[after].sector == sector && std::abs(hits[after].row - hit.row) <= param.maxGap;
      const float x = Geo::Row2X(hit.row);
      const uint32_t overlap = mFirstOverlap[iTrack] + k;
      if (k == 0 || hits[k - 1].row != hit.row || hits[k - 1].sector != sector) {
        crossing = overlap;
      }
      RowPoint point{toPad(hit.row, hit.y), hit.time, 0.f, iTrack, hit.index, overlap, crossing};
      if (hasBefore && hasAfter && hits[before].row != hits[after].row) { // same row: the track turns around here, no interpolation
        const float xBefore = Geo::Row2X(hits[before].row);
        const float xAfter = Geo::Row2X(hits[after].row);
        const float fraction = (x - xBefore) / (xAfter - xBefore);
        const float dPad = (point.pad - toPad(hit.row, hits[before].y + fraction * (hits[after].y - hits[before].y)));
        const float dTime = hit.time - (hits[before].time + fraction * (hits[after].time - hits[before].time));
        const float relPad = dPad / param.resolutionPad;
        const float relTime = dTime / param.resolutionTime;
        mOverlaps[overlap].weight = 1.f / (1.f + (relPad * relPad + relTime * relTime) / param.distanceScale);
        point.pad -= dPad;
        point.time -= dTime;
        point.tanPhi = (hits[after].y - hits[before].y) / (xAfter - xBefore);
      }
      buffers.points[hit.row].emplace_back(point);

      // rows without cluster before the next cluster of the track
      if (hasAfter && std::abs(hits[after].row - hit.row) > 1 && (k + 1 == nHits || hits[k + 1].row != hit.row)) {
        const float xAfter = Geo::Row2X(hits[after].row);
        const float tanPhi = (hits[after].y - hit.y) / (xAfter - x);
        const int direction = hits[after].row > hit.row ? 1 : -1;
        for (int row = hit.row + direction; row != hits[after].row; row += direction) {
          const float fraction = (Geo::Row2X(row) - x) / (xAfter - x);
          buffers.points[row].push_back({toPad(row, hit.y + fraction * (hits[after].y - hit.y)), hit.time + fraction * (hits[after].time - hit.time), tanPhi, iTrack, -1, mFirstOverlap[iTrack] + after, mFirstOverlap[iTrack] + after});
        }
      }
    }
  }
  for (auto& row : buffers.points) {
    sortInTime(row, buffers);
  }
}

void CorrectdEdxOverlaps::sortInTime(std::vector<RowPoint>& points, Buffers& buffers)
{
  // first into bins of the time, then the few points of a bin: several times faster than std::sort for the many points of a row
  constexpr float BinsPerTimeBin = 0.5f;
  auto getBin = [](const RowPoint& point) { return static_cast<size_t>(std::max(0.f, point.time) * BinsPerTimeBin); };
  size_t nBins = 0;
  for (const auto& point : points) {
    nBins = std::max(nBins, getBin(point) + 1);
  }
  auto& first = buffers.firstOfBin;
  first.assign(nBins + 1, 0);
  for (const auto& point : points) {
    ++first[getBin(point) + 1];
  }
  std::partial_sum(first.begin(), first.end(), first.begin());
  auto& sorted = buffers.sorted;
  sorted.resize(points.size());
  for (const auto& point : points) {
    sorted[first[getBin(point)]++] = point;
  }
  for (size_t i = 1; i < sorted.size(); ++i) {
    if (sorted[i].time >= sorted[i - 1].time) {
      continue;
    }
    const RowPoint point = sorted[i];
    size_t j = i;
    for (; j > 0 && sorted[j - 1].time > point.time; --j) {
      sorted[j] = sorted[j - 1];
    }
    sorted[j] = point;
  }
  points.swap(sorted);
}

void CorrectdEdxOverlaps::findPairs(const int sector, Buffers& buffers) const
{
  const auto& param = dEdxOverlapParam::Instance();
  for (int row = 0; row < Geo::NROWS; ++row) {
    const auto& points = buffers.points[row];
    const auto firstPair = buffers.pairs.size();
    for (size_t i = 0; i < points.size(); ++i) {
      const auto& own = points[i];
      if (own.cluster < 0 || own.isFurther()) {
        continue;
      }
      const auto& cluster = mClusters->clusters[sector][row][own.cluster];
      const float pad = cluster.getPad();
      const float time = cluster.getTime();
      auto& closest = buffers.closest; // several tracks if they are at the same place
      closest.clear();
      float minDistance = std::numeric_limits<float>::max();
      forNeighbours(points, i, param.windowTime, [&](const RowPoint& other) {
        const float dPad = other.pad - pad;
        const float dTime = other.time - time;
        const float distance = dPad * dPad + 0.5f * dTime * dTime;
        if (other.track == own.track || (other.cluster >= 0 && other.cluster != own.cluster) || std::abs(dPad) >= param.maxDistancePadSame || std::abs(dTime) >= param.maxDistanceTimeSame || distance > minDistance) {
          return;
        }
        if (distance < minDistance) {
          minDistance = distance;
          closest.clear();
        }
        closest.emplace_back(other.track);
      });
      for (const auto other : closest) {
        buffers.pairs.emplace_back(static_cast<uint64_t>(own.track) << 32 | other);
      }
    }
    // every row counts once, also if a turning track crosses it twice
    std::sort(buffers.pairs.begin() + firstPair, buffers.pairs.end());
    buffers.pairs.erase(std::unique(buffers.pairs.begin() + firstPair, buffers.pairs.end()), buffers.pairs.end());
  }
}

void CorrectdEdxOverlaps::selectSameParticle(std::vector<Buffers>& buffers)
{
  const auto& param = dEdxOverlapParam::Instance();
  std::vector<uint64_t> pairs;
  for (auto& buffer : buffers) {
    pairs.insert(pairs.end(), buffer.pairs.begin(), buffer.pairs.end());
    std::vector<uint64_t>().swap(buffer.pairs);
  }
  std::sort(pairs.begin(), pairs.end());
  mSameParticle.clear();
  mHasSameParticle.assign(mTracks.size(), 0);
  std::vector<uint32_t> parts; // tracks on top of the same longer track
  for (auto first = pairs.begin(); first != pairs.end();) {
    const auto last = std::upper_bound(first, pairs.end(), *first);
    const auto nRows = std::distance(first, last);
    const auto track = static_cast<uint32_t>(*first >> 32);
    const auto other = static_cast<uint32_t>(*first);
    if (first == pairs.begin() || static_cast<uint32_t>(*(first - 1) >> 32) != track) {
      parts.clear();
    }
    if (nRows > param.minRowsSame && nRows > param.minFractionSame * mTracks[other].getNClusterReferences()) {
      mSameParticle.emplace_back(getPair(track, other));
      mHasSameParticle[track] = 1;
      mHasSameParticle[other] = 1;
      // they belong together as well. Not the other way round: two longer tracks with the same short one can be different particles
      for (const auto part : parts) {
        mSameParticle.emplace_back(getPair(part, other));
      }
      parts.emplace_back(other);
    }
    first = last;
  }
  // the pair counts for both tracks: a short track on top of a complete one lost no clusters, so it is mostly found in one order only
  std::sort(mSameParticle.begin(), mSameParticle.end());
  mSameParticle.erase(std::unique(mSameParticle.begin(), mSameParticle.end()), mSameParticle.end());
}

bool CorrectdEdxOverlaps::isSameParticle(const uint32_t track, const uint32_t other) const
{
  return mHasSameParticle[track] && std::binary_search(mSameParticle.begin(), mSameParticle.end(), getPair(track, other));
}

void CorrectdEdxOverlaps::calculateRow(const int sector, const int row, Buffers& buffers)
{
  const auto& points = buffers.points[row];
  if (points.empty()) {
    return;
  }
  const auto& param = dEdxOverlapParam::Instance();
  const auto* clusters = mClusters->clusters[sector][row];
  const int nClusters = mClusters->nClusters[sector][row];
  const float padHeight = Geo::PadHeight(row);
  const float padWidth = Geo::PadWidth(row);

  // peaks of all clusters of the row
  float maxTime = 0.f;
  for (int i = 0; i < nClusters; ++i) {
    maxTime = std::max(maxTime, clusters[i].getTime());
  }
  constexpr int NBytes = 24;   // one bit per pad, next to each other for close time bins; with space to read a word at the last pad
  auto& peaks = buffers.peaks; // all 0 between two calls
  peaks.resize(std::max(peaks.size(), (static_cast<size_t>(maxTime) + 2 + 2 * Margin) * NBytes), 0);
  auto getByte = [&peaks](const int pad, const int time) -> uint8_t& { return peaks[static_cast<size_t>(time + Margin) * NBytes + (pad + Margin) / 8]; };
  // bits of the pads from pad - Margin to pad + Margin
  auto getPads = [&getByte](const int pad, const int time) {
    uint32_t word = 0;
    std::memcpy(&word, &getByte(pad - Margin, time), sizeof(word));
    return (word >> (pad % 8)) & ((1u << NAround) - 1);
  };

  // clusters without track
  auto& attached = buffers.attached;
  attached.assign(nClusters, 0);
  for (const auto& point : points) {
    if (point.cluster >= 0) {
      attached[point.cluster] = 1;
    }
  }
  auto& freeClusters = buffers.freeClusters;
  freeClusters.clear();
  for (int i = 0; i < nClusters; ++i) {
    const int pad = std::lround(clusters[i].getPad());
    getByte(pad, std::lround(clusters[i].getTime())) |= 1 << ((pad + Margin) % 8);
    if (!attached[i]) {
      freeClusters.emplace_back(clusters[i].getTime(), i);
    }
  }
  std::sort(freeClusters.begin(), freeClusters.end());

  auto getCharge = [this](const RowPoint& point) { // expected charge: dE/dx times path length, in units of the pad length
    const auto& info = mTrackInfo[point.track];
    const float tan2 = point.tanPhi * point.tanPhi;
    return info.dEdx * std::sqrt((1.f + tan2) * (1.f + info.tgl * info.tgl));
  };

  // is there a cluster within the window of the cluster finder around the track?
  auto hasCluster = [&getPads, row, maxTime](const RowPoint& point) {
    constexpr uint32_t InWindow = ((1u << NWindow) - 1) << (Margin - Window);
    const int pad = std::lround(point.pad);
    const int time = std::lround(point.time);
    if (pad < 0 || pad >= static_cast<int>(Geo::NPads(row)) || time < 0 || time > maxTime + Window) { // the map ends after the last cluster
      return false;
    }
    for (int i = -Window; i <= Window; ++i) {
      if (getPads(pad, time + i) & InWindow) {
        return true;
      }
    }
    return false;
  };

  size_t firstFree = 0;
  auto& nearTracks = buffers.nearTracks;
  auto& nearFree = buffers.nearFree;
  for (size_t i = 0; i < points.size(); ++i) {
    const auto& own = points[i];
    if (own.cluster < 0) {
      if (hasCluster(own)) {
        mOverlaps[own.overlap].isGapTaken = true;
      }
      continue;
    }
    const auto& cluster = clusters[own.cluster];
    const float clusterPad = cluster.getPad();
    nearTracks.clear();
    nearFree.clear();
    // is a point better than another one of the same particle? In this order: in the cluster itself, with an own cluster, the longer track
    auto isBetter = [this, &own](const RowPoint& a, const RowPoint& b) {
      auto getRank = [&own](const RowPoint& point) { return point.cluster == own.cluster ? 2 : (point.cluster >= 0 ? 1 : 0); };
      auto getLength = [this](const RowPoint& point) { return mFirstOverlap[point.track + 1] - mFirstOverlap[point.track]; };
      if (getRank(a) != getRank(b)) {
        return getRank(a) > getRank(b);
      }
      return getLength(a) != getLength(b) ? getLength(a) > getLength(b) : a.track < b.track;
    };
    forNeighbours(points, i, param.windowTime, [&](const RowPoint& other) {
      if (other.track == own.track || std::abs(other.pad - clusterPad) > param.windowPad || (other.isFurther() && other.cluster != own.cluster) || isSameParticle(own.track, other.track)) {
        return;
      }
      for (auto& near : nearTracks) { // every particle counts once, also with split clusters or several tracks
        const bool isSame = near->track == other.track ? near->crossing == other.crossing : (std::abs(near->pad - other.pad) < param.maxDistancePadSame && std::abs(near->time - other.time) < param.maxDistanceTimeSame && isSameParticle(near->track, other.track));
        if (isSame) {
          if (isBetter(other, *near)) {
            near = &other;
          }
          return;
        }
      }
      nearTracks.emplace_back(&other);
    });
    while (firstFree < freeClusters.size() && freeClusters[firstFree].first < own.time - param.windowTime) {
      ++firstFree;
    }
    for (size_t j = firstFree; j < freeClusters.size() && freeClusters[j].first < own.time + param.windowTime; ++j) {
      if (std::abs(clusters[freeClusters[j].second].getPad() - clusterPad) <= param.windowPad) {
        nearFree.emplace_back(freeClusters[j].second);
      }
    }
    if (nearTracks.empty() && nearFree.empty()) {
      continue;
    }

    // fraction of the charge of a pad and time bin which is counted in this cluster: shared with the other peaks as in GPUTPCCFDeconvolution
    const int pad0 = std::lround(clusterPad);
    const int time0 = std::lround(cluster.getTime());
    std::array<Pulse, NWindow> share;
    std::array<uint32_t, NAround> around; // peaks per time bin, one bit per pad
    uint32_t others = 0;
    for (int i = 0; i < NAround; ++i) {
      around[i] = getPads(pad0, time0 - Margin + i);
      others |= i == Margin ? around[i] & ~(1u << Margin) : around[i];
    }
    const bool isAlone = others == 0; // no other peak: all the charge is counted
    if (!isAlone) {
      static constexpr std::array<float, 3 * 3 + 1> InverseInner{0.f, 1.f, 1.f / 2, 1.f / 3, 1.f / 4, 1.f / 5, 1.f / 6, 1.f / 7, 1.f / 8, 1.f / 9};
      for (int iTime = 0; iTime < NWindow; ++iTime) {
        const int i = iTime + Window; // in around
        uint64_t inner = peakCounts.getInner(around[i - 1]) + peakCounts.getInner(around[i]) + peakCounts.getInner(around[i + 1]);
        uint64_t all = 0;
        for (int k = i - Window; k <= i + Window; ++k) {
          all += peakCounts.getAll(around[k]);
        }
        for (int iPad = 0; iPad < NWindow; ++iPad, inner >>= 8, all >>= 8) {
          const int nInner = inner & 0xff;
          const int nOuter = (all & 0xff) - nInner;
          const bool isInner = std::abs(iPad - Window) <= 1 && std::abs(iTime - Window) <= 1;
          share[iPad][iTime] = (around[i] >> (iPad + Window)) & 1u ? 0.f : (nInner > 0 ? (isInner ? InverseInner[nInner] : 0.f) : 1.f / std::max(1, nOuter));
        }
      }
      share[Window][Window] = 1.f; // the cluster itself
    }
    auto getFraction = [&share, isAlone, pad0, time0](const float pad, const float time, const float sigmaPad, const float sigmaTime) {
      const auto inPad = getPulse(pad, sigmaPad, pad0);
      const auto inTime = getPulse(time, sigmaTime, time0);
      if (isAlone) {
        return std::accumulate(inPad.begin(), inPad.end(), 0.f) * std::accumulate(inTime.begin(), inTime.end(), 0.f);
      }
      float sum = 0.f;
      for (int iPad = 0; iPad < NWindow; ++iPad) {
        float sumTime = 0.f;
        for (int iTime = 0; iTime < NWindow; ++iTime) {
          sumTime += share[iPad][iTime] * inTime[iTime];
        }
        sum += inPad[iPad] * sumTime;
      }
      return sum;
    };

    const auto& info = mTrackInfo[own.track];
    const float drift = std::clamp(Geo::TPCLength() - std::abs(info.z + info.tgl * (Geo::Row2X(row) - info.x)), 0.f, Geo::TPCLength());
    const float charge = getCharge(own);
    float swallowed = 0.f;
    float neighbours = 0.f;
    for (const auto* other : nearTracks) {
      const float tan2 = other->tanPhi * other->tanPhi;
      const float tgl = mTrackInfo[other->track].tgl;
      const float dzdx2 = tgl * tgl * (1.f + tan2);
      const float sigmaPad = std::sqrt(mPulseWidth.diffusionT * mPulseWidth.diffusionT * drift + param.sigmaPadResponse * param.sigmaPadResponse + tan2 * padHeight * padHeight / 12.f) / padWidth;
      const float sigmaTime = std::sqrt((mPulseWidth.diffusionL * mPulseWidth.diffusionL * drift + dzdx2 * padHeight * padHeight / 12.f) / (mPulseWidth.timeBin * mPulseWidth.timeBin) + mPulseWidth.electronics * mPulseWidth.electronics);
      const bool isSwallowed = other->cluster < 0 || other->cluster == own.cluster;
      (isSwallowed ? swallowed : neighbours) += getFraction(other->pad, other->time, sigmaPad, sigmaTime) * getCharge(*other) / charge;
    }
    float free = 0.f;
    for (const int j : nearFree) {
      const auto& other = clusters[j];
      free += getFraction(other.getPad(), other.getTime(), std::clamp(other.getSigmaPad(), param.minSigmaPad, param.maxSigmaPad), std::clamp(other.getSigmaTime(), param.minSigmaTime, param.maxSigmaTime)) * other.getQtot();
    }
    auto& overlap = mOverlaps[own.overlap];
    overlap.tracks = param.scaleSwallowed * swallowed + param.scaleNeighbours * neighbours / (1.f + param.saturationNeighbours * neighbours);
    overlap.free = free / std::max<float>(1.f, cluster.getQtot());
  }

  for (int i = 0; i < nClusters; ++i) {
    getByte(std::lround(clusters[i].getPad()), std::lround(clusters[i].getTime())) = 0;
  }
}
