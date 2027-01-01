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

/// \file CorrectClusterIonTail.cxx

#include "TPCCalibration/CorrectClusterIonTail.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <thread>
#include "Framework/Logger.h"
#include "TPCBase/CRU.h"
#include "TPCBase/FEEConfig.h"
#include "TPCBase/Mapper.h"

using namespace o2::tpc;

namespace
{
constexpr int Window = 2; // the cluster finder uses the peak +- 2 pads and time bins
constexpr int NWindow = 2 * Window + 1;

/// parts of the charge of a cluster in the pads (time bins) of the window, for all positions and widths: both are stored in steps of 1/64 and 1/32, so the table is exact
class WindowShares
{
 public:
  using Shares = std::array<float, NWindow>;

  /// \param minSigma smaller and larger widths are set to the limits
  WindowShares(const float minSigma, const float maxSigma)
  {
    for (int iSigma = 0; iSigma < NSigma; ++iSigma) {
      const float sigma = std::clamp(iSigma / static_cast<float>(ClusterNative::scaleSigmaPadPacked), minSigma, maxSigma);
      for (int iPosition = 0; iPosition < StepsPerBin; ++iPosition) {
        const float position = (iPosition - StepsPerBin / 2) / static_cast<float>(StepsPerBin); // relative to the centre of the window
        auto& shares = mShares[iSigma][iPosition];
        float sum = 0.f;
        for (int i = 0; i < NWindow; ++i) {
          const float distance = (i - Window - position) / sigma;
          shares[i] = std::exp(-0.5f * distance * distance);
          sum += shares[i];
        }
        for (auto& share : shares) {
          share /= sum;
        }
      }
    }
  }

  /// \param position packed position
  /// \return pad (time bin) in the centre of the window
  static int getCentre(const uint32_t position) { return static_cast<int>((position + StepsPerBin / 2) / StepsPerBin); }

  /// \param sigma packed width
  const Shares& get(const uint32_t position, const int sigma) const { return mShares[std::min(sigma, NSigma - 1)][(position + StepsPerBin / 2) % StepsPerBin]; }

 private:
  static constexpr int StepsPerBin = ClusterNative::scalePadPacked;
  static constexpr int NSigma = 2 * ClusterNative::scaleSigmaPadPacked + 1; // up to 2 pads (time bins), the largest width which is used
  static_assert(ClusterNative::scalePadPacked == ClusterNative::scaleTimePacked && ClusterNative::scaleSigmaPadPacked == ClusterNative::scaleSigmaTimePacked);
  std::array<std::array<Shares, StepsPerBin>, NSigma> mShares{};
};

const WindowShares padShares(0.35f, 2.f);
const WindowShares timeShares(0.6f, 2.f);

/// window of a cluster and the parts of its charge in it
struct Cells {
  Cells(const ClusterNative& cluster) : firstPad(WindowShares::getCentre(cluster.padPacked) - Window),
                                        firstTime(WindowShares::getCentre(cluster.getTimePacked()) - Window),
                                        inPad(padShares.get(cluster.padPacked, cluster.sigmaPadPacked)),
                                        inTime(timeShares.get(cluster.getTimePacked(), cluster.isSaturated() ? 0 : cluster.sigmaTimePacked)) // saturated: the length of the tail is stored instead of the width
  {
  }

  /// call function(index of the pad and time bin in the row, pad, part of the charge, true in the centre)
  template <typename Function>
  void forEach(const int nPads, Function&& function) const
  {
    for (int j = std::max(0, -firstTime); j < NWindow; ++j) {
      const size_t offset = static_cast<size_t>(firstTime + j) * nPads;
      for (int i = std::max(0, -firstPad); i < std::min(NWindow, nPads - firstPad); ++i) {
        function(offset + firstPad + i, firstPad + i, inPad[i] * inTime[j], i == Window && j == Window);
      }
    }
  }

  int firstPad;
  int firstTime;
  const WindowShares::Shares& inPad;
  const WindowShares::Shares& inTime;
};
} // namespace

void CorrectClusterIonTail::setFEEConfig(const FEEConfig& config)
{
  mIsNeeded = false;
  const auto getMap = [&config](const FEEConfig::PadConfig type) {
    const auto map = config.padMaps.find(FEEConfig::PadConfigNames.at(type));
    return map != config.padMaps.end() ? &map->second : nullptr;
  };
  const auto* fraction = getMap(FEEConfig::PadConfig::ITfraction);
  const auto* slope = getMap(FEEConfig::PadConfig::ITexpLambda);
  const auto* threshold = getMap(FEEConfig::PadConfig::ThresholdMap);
  if (!fraction || !slope || !threshold) {
    LOGP(error, "No maps of the ion tail or of the threshold in the settings of the front-end electronics, the ion tail is not corrected");
    return;
  }

  size_t nPads = 0;
  size_t nCorrected = 0;
  double sumAmplitude = 0.;
  for (int sector = 0; sector < constants::MAXSECTOR; ++sector) {
    for (int row = 0; row < Geo::NROWS; ++row) {
      const auto& cru = config.cruConfig.at(CRU(Sector(sector), Mapper::REGION[row]));
      const float missing = std::max(0.f, NominalScaling - (cru.itfEnabled ? cru.itCorr0 : 0.f));
      auto& pads = mPads[sector][row];
      pads.assign(Geo::NPads(row), Pad{});
      for (int pad = 0; pad < static_cast<int>(pads.size()); ++pad) {
        const float f = fraction->getValue(sector, row, pad);
        const float s = slope->getValue(sector, row, pad);
        ++nPads;
        pads[pad].threshold = threshold->getValue(sector, row, pad);
        if (missing > 0.f && f > 0.f && s > 0.f && s < 1.f) { // otherwise no tail is known
          pads[pad].amplitude = missing * f * (1.f - s);
          pads[pad].slope = s;
          sumAmplitude += pads[pad].amplitude;
          ++nCorrected;
        }
      }
    }
  }
  mIsNeeded = nCorrected > 0;
  if (mIsNeeded) {
    LOGP(info, "The ion tail filter was not active in the CRUs (configuration {}), the clusters are corrected in {} of {} pads, mean amplitude of the tail {:.5f} per time bin", static_cast<int>(config.tag), nCorrected, nPads, sumAmplitude / nCorrected);
  } else {
    LOGP(info, "The ion tail was filtered in the CRUs (configuration {}), the clusters are not corrected", static_cast<int>(config.tag));
  }
}

const ClusterNativeAccess& CorrectClusterIonTail::process(const ClusterNativeAccess& clusters)
{
  mRemainingCharge = 1.;
  if (!mIsNeeded) {
    return clusters;
  }
  mAccess = clusters;
  mAccess.clustersMCTruth = nullptr;
  mClusters.resize(clusters.nClustersTotal);
  mAccess.clustersLinear = mClusters.data();
  mAccess.setOffsetPtrs();

  std::atomic<int> next{0};
  std::array<std::array<double, 2>, constants::MAXSECTOR> charge{};
  auto work = [&]() {
    Buffers buffers;
    for (int sector = next++; sector < constants::MAXSECTOR; sector = next++) {
      for (int row = 0; row < Geo::NROWS; ++row) {
        const auto n = clusters.nClusters[sector][row];
        if (n == 0) {
          continue;
        }
        auto* output = mClusters.data() + mAccess.clusterOffset[sector][row];
        std::copy_n(clusters.clusters[sector][row], n, output);
        const auto sum = processRow(sector, row, output, n, buffers);
        charge[sector][0] += sum[0];
        charge[sector][1] += sum[1];
      }
    }
  };
  std::vector<std::thread> threads;
  for (int i = 1; i < std::clamp(mNThreads, 1, static_cast<int>(constants::MAXSECTOR)); ++i) {
    threads.emplace_back(work);
  }
  work();
  for (auto& thread : threads) {
    thread.join();
  }
  double before = 0.;
  double after = 0.;
  for (const auto& sum : charge) {
    before += sum[0];
    after += sum[1];
  }
  mRemainingCharge = before > 0. ? after / before : 1.;
  return mAccess;
}

std::array<double, 2> CorrectClusterIonTail::processRow(const int sector, const int row, ClusterNative* clusters, const unsigned int nClusters, Buffers& buffers) const
{
  const auto& pads = mPads[sector][row];
  const int nPads = static_cast<int>(pads.size());
  uint32_t maxTime = 0;
  for (unsigned int i = 0; i < nClusters; ++i) {
    maxTime = std::max(maxTime, clusters[i].getTimePacked());
  }
  const size_t nTime = WindowShares::getCentre(maxTime) + Window + 1;

  // charge of all clusters in the pads and time bins
  auto& charge = buffers.charge;
  charge.assign(nTime * nPads, 0.f);
  for (unsigned int i = 0; i < nClusters; ++i) {
    const float qTot = clusters[i].getQtot();
    Cells(clusters[i]).forEach(nPads, [&charge, qTot](const size_t cell, int, const float share, bool) { charge[cell] += qTot * share; });
  }

  // replace it by the tail of all charge before, all pads of a time bin at once
  buffers.amplitude.resize(nPads);
  buffers.slope.resize(nPads);
  buffers.memory.assign(nPads, 0.f);
  for (int pad = 0; pad < nPads; ++pad) {
    buffers.amplitude[pad] = pads[pad].amplitude;
    buffers.slope[pad] = pads[pad].slope;
  }
  constexpr float MinMemory = 1e-3f; // [ADC counts], far below everything which matters: no calculation with denormal numbers, which is slow
  const float* amplitude = buffers.amplitude.data();
  const float* slope = buffers.slope.data();
  float* memory = buffers.memory.data();
  for (size_t time = 0; time < nTime; ++time) {
    float* cell = charge.data() + time * nPads;
#pragma omp simd
    for (int pad = 0; pad < nPads; ++pad) {
      const float sum = (memory[pad] + cell[pad]) * slope[pad];
      cell[pad] = amplitude[pad] * memory[pad];
      memory[pad] = sum > MinMemory ? sum : 0.f;
    }
  }

  const auto& tail = charge;
  std::array<double, 2> sum{};
  for (unsigned int i = 0; i < nClusters; ++i) {
    auto& cluster = clusters[i];
    const float qTot = cluster.getQtot();
    float lossTot = 0.f;
    float lossMax = 0.f;
    Cells(cluster).forEach(nPads, [&](const size_t cell, const int pad, const float share, const bool isCentre) {
      const float q = qTot * share;
      const float threshold = pads[pad].threshold;
      if (q > threshold) {
        lossTot += q - tail[cell] < threshold ? q : tail[cell];
      }
      if (isCentre) {
        lossMax = tail[cell];
      }
    });
    sum[0] += qTot;
    const auto newTot = static_cast<uint32_t>(std::max(1.f, std::round(qTot - lossTot)));
    if (cluster.isSaturated()) { // stays in this format, in which the length of the tail is stored
      cluster.setSaturatedQtot(std::max<uint32_t>(newTot, ClusterNative::scaleSaturatedQtot));
    } else {
      cluster.qTotPacked = static_cast<uint16_t>(newTot);
    }
    cluster.qMax = static_cast<uint16_t>(std::max(1.f, std::round(static_cast<float>(cluster.getQmax()) - lossMax)));
    sum[1] += cluster.getQtot();
  }
  return sum;
}
