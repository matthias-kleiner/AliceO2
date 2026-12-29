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

/// \file testO2TPCCorrectdEdxOverlaps.cxx
/// \brief Straight tracks in one sector: a track alone, with a cluster without track next to it, with a swallowed track, with a split cluster, which turns around, and a particle reconstructed as two tracks

#define BOOST_TEST_MODULE Test TPC CorrectdEdxOverlaps
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include "DataFormatsTPC/ClusterNative.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "DataFormatsTPC/VDriftCorrFact.h"
#include "GPUTPCGeometry.h"
#include "TPCBase/ParameterGas.h"
#include "TPCCalibration/CorrectdEdxOverlaps.h"

namespace o2::tpc
{

/// clusters and tracks of a timeframe
struct Event {
  static constexpr int Sector = 3;
  static constexpr int NRows = 60;

  struct Point {
    int track; // -1: no track
    int row;
    float pad;
    float time;
    int sameAs = -1; // index of the point with the cluster, if the cluster is shared with another track
  };

  static float getPad(const int row, const float y) { return y / o2::gpu::GPUTPCGeometry::PadWidth(row) + 0.5f * (o2::gpu::GPUTPCGeometry::NPads(row) - 1); }

  /// \param y position in all rows [cm]
  /// \param isFound function(row), false for the rows without cluster
  template <typename Function>
  void addTrack(const float y, const float time, Function&& isFound)
  {
    for (int row = NRows - 1; row >= 0; --row) {
      if (isFound(row)) {
        points.push_back({nTracks, row, getPad(row, y), time});
      }
    }
    ++nTracks;
  }

  void build()
  {
    std::vector<int> order; // points with an own cluster
    for (size_t i = 0; i < points.size(); ++i) {
      if (points[i].sameAs < 0) {
        order.push_back(i);
      }
    }
    std::stable_sort(order.begin(), order.end(), [this](const int a, const int b) { return points[a].row < points[b].row; });
    clusters.resize(order.size());
    std::vector<uint32_t> indexInRow(points.size());
    for (size_t i = 0; i < order.size(); ++i) {
      const auto& point = points[order[i]];
      auto& cluster = clusters[i];
      cluster.setPad(point.pad);
      cluster.setTimeFlags(point.time, 0);
      cluster.setSigmaPad(0.5f);
      cluster.setSigmaTime(0.7f);
      cluster.qTotPacked = 200;
      cluster.qMax = 60;
      indexInRow[order[i]] = access.nClusters[Sector][point.row]++;
    }
    for (size_t i = 0; i < points.size(); ++i) {
      if (points[i].sameAs >= 0) {
        indexInRow[i] = indexInRow[points[i].sameAs];
      }
    }
    access.clustersLinear = clusters.data();
    access.setOffsetPtrs();
    for (int track = 0; track < nTracks; ++track) {
      std::vector<uint32_t> indices;
      std::vector<uint8_t> rows;
      for (size_t i = 0; i < points.size(); ++i) {
        if (points[i].track == track) {
          indices.push_back(indexInRow[i]);
          rows.push_back(points[i].row);
        }
      }
      const size_t n = indices.size();
      const size_t first = references.size();
      references.insert(references.end(), indices.begin(), indices.end());
      references.resize(first + n + (2 * n + sizeof(TPCClRefElem) - 1) / sizeof(TPCClRefElem));
      auto* bytes = reinterpret_cast<uint8_t*>(&references[first + n]);
      std::fill(bytes, bytes + n, Sector);
      std::copy(rows.begin(), rows.end(), bytes + n);
      auto& tr = tracks.emplace_back();
      tr.setClusterRef(first, n);
      dEdxInfo info{};
      info.dEdxTotTPC = 50.f;
      tr.setdEdx(info);
    }
    overlaps.setNThreads(2);
    overlaps.process(access, tracks, references);
  }

  int nTracks = 0;
  std::vector<Point> points;
  std::vector<ClusterNative> clusters;
  ClusterNativeAccess access{};
  std::vector<TrackTPC> tracks;
  std::vector<TPCClRefElem> references;
  CorrectdEdxOverlaps overlaps;
};

const auto always = [](int) { return true; };

BOOST_AUTO_TEST_CASE(TrackWithoutCorrecteddEdx)
{
  dEdxInfo original{};
  original.dEdxTotTPC = 50.f;
  original.dEdxMaxTPC = 45.f;
  dEdxInfo alternative{};
  alternative.dEdxTotTPC = 48.f;
  // as in the AOD: the alternative one if there is no other
  const auto getAOD = [](const TrackTPC& track) { return track.getdEdx().dEdxTotTPC > 0 ? track.getdEdx().dEdxTotTPC : track.getdEdxAlt().dEdxTotTPC; };
  for (const bool keepOriginal : {false, true}) {
    for (const float value : {0.f, -1.f, 1.e10f}) { // no corrected dE/dx
      TrackTPC track;
      track.setdEdx(original);
      track.setdEdxAlt(alternative);
      dEdxInfo corrected{};
      corrected.dEdxTotTPC = value;
      BOOST_CHECK(!CorrectdEdxOverlaps::setCorrecteddEdx(track, corrected, keepOriginal));
      BOOST_CHECK_EQUAL(track.getdEdx().dEdxTotTPC, 0.f);
      BOOST_CHECK_EQUAL(getAOD(track), 0.f);
    }
    TrackTPC track;
    track.setdEdx(original);
    track.setdEdxAlt(alternative);
    dEdxInfo corrected{};
    corrected.dEdxTotTPC = 40.f;
    BOOST_CHECK(CorrectdEdxOverlaps::setCorrecteddEdx(track, corrected, keepOriginal));
    BOOST_CHECK_EQUAL(getAOD(track), 40.f);
    BOOST_CHECK_EQUAL(track.getdEdx().dEdxMaxTPC, 45.f);
    BOOST_CHECK_EQUAL(track.getdEdxAlt().dEdxTotTPC, keepOriginal ? 50.f : 48.f);
  }
}

BOOST_AUTO_TEST_CASE(ClusterInTheGap)
{
  constexpr int MissingRow = 30;
  constexpr int NextCluster = Event::NRows - 1 - MissingRow; // of the track after the gap, the rows go down
  const auto notMissing = [](const int row) { return row != MissingRow; };
  const float pad = o2::gpu::GPUTPCGeometry::PadWidth(MissingRow);
  struct Case {
    float distancePad;
    float distanceTime;
    bool isFree; // cluster without track
    bool isTaken;
  };
  for (const auto& c : {Case{1.f, 0.f, false, true}, Case{0.f, 1.f, true, true}, Case{4.f, 0.f, false, false}, Case{0.f, 4.f, true, false}}) {
    Event event;
    event.addTrack(1.f, 1000.f, notMissing);
    if (c.isFree) {
      event.points.push_back({-1, MissingRow, Event::getPad(MissingRow, 1.f + c.distancePad * pad), 1000.f + c.distanceTime});
    } else {
      event.addTrack(1.f + c.distancePad * pad, 1000.f + c.distanceTime, always);
    }
    event.build();
    const auto overlaps = event.overlaps.getOverlaps(0);
    for (int i = 0; i < static_cast<int>(overlaps.size()); ++i) {
      BOOST_CHECK_EQUAL(overlaps[i].isGapTaken, c.isTaken && i == NextCluster);
    }
    for (int track = 1; track < event.nTracks; ++track) {
      for (const auto& overlap : event.overlaps.getOverlaps(track)) {
        BOOST_CHECK(!overlap.isGapTaken);
      }
    }
  }
  Event event;
  event.addTrack(1.f, 1000.f, notMissing); // nothing in this row at all
  event.build();
  for (const auto& overlap : event.overlaps.getOverlaps(0)) {
    BOOST_CHECK(!overlap.isGapTaken);
  }
}

BOOST_AUTO_TEST_CASE(TrackAlone)
{
  Event event;
  event.addTrack(1.f, 1000.f, always);
  event.addTrack(9.f, 1000.f, always); // too far away
  event.build();
  for (int track = 0; track < 2; ++track) {
    BOOST_REQUIRE_EQUAL(event.overlaps.getOverlaps(track).size(), Event::NRows);
    for (const auto& overlap : event.overlaps.getOverlaps(track)) {
      BOOST_CHECK_EQUAL(overlap.tracks, 0.f);
      BOOST_CHECK_EQUAL(overlap.free, 0.f);
      BOOST_CHECK_CLOSE(overlap.weight, 1.f, 0.1); // rounding of the pad
      BOOST_CHECK_EQUAL(overlap.getExtraCharge(100.f, 100.f, dEdxOverlapParam::Instance()), 0.f);
    }
  }
}

BOOST_AUTO_TEST_CASE(ClusterWithoutTrack)
{
  constexpr int Row = 30;
  Event event;
  event.addTrack(1.f, 1000.f, always);
  event.points.push_back({-1, Row, Event::getPad(Row, 1.f) + 2.f, 1000.f});
  event.build();
  const auto overlaps = event.overlaps.getOverlaps(0);
  for (int i = 0; i < Event::NRows; ++i) {
    const int row = Event::NRows - 1 - i;
    BOOST_CHECK_EQUAL(overlaps[i].tracks, 0.f);
    BOOST_CHECK(row == Row ? overlaps[i].free > 0.f && overlaps[i].free < 1.f : overlaps[i].free == 0.f);
  }
}

BOOST_AUTO_TEST_CASE(SwallowedTrack)
{
  auto isFound = [](int row) { return row < 30 || row > 32; };
  Event event;
  event.addTrack(1.f, 1000.f, always);
  event.addTrack(1.2f, 1001.f, isFound); // half a pad away
  event.build();
  BOOST_CHECK_EQUAL(event.overlaps.getNSameParticle(), 0);
  const auto overlaps = event.overlaps.getOverlaps(0);
  const auto& param = dEdxOverlapParam::Instance();
  for (int i = 0; i < Event::NRows; ++i) {
    const int row = Event::NRows - 1 - i;
    if (!isFound(row)) { // nearly the complete charge of the other track, which has the same dE/dx
      BOOST_CHECK_GT(overlaps[i].tracks, 0.85f * param.scaleSwallowed);
      BOOST_CHECK_LE(overlaps[i].tracks, param.scaleSwallowed);
    } else { // the other track has an own cluster, only a part of its charge is counted here
      BOOST_CHECK_GT(overlaps[i].tracks, 0.f);
      BOOST_CHECK_LT(overlaps[i].tracks, 0.6f);
    }
  }
}

BOOST_AUTO_TEST_CASE(DriftVelocity)
{
  Event event;
  event.addTrack(1.f, 1000.f, always);
  event.addTrack(1.2f, 1002.f, always);
  event.build();
  auto getCharges = [&event]() {
    std::vector<float> charges;
    for (const auto& overlap : event.overlaps.getOverlaps(0)) {
      charges.push_back(overlap.tracks);
    }
    return charges;
  };
  const auto nominal = getCharges();
  VDriftCorrFact vDrift;
  vDrift.refVDrift = ParameterGas::Instance().DriftV;
  event.overlaps.setTPCVDrift(vDrift);
  event.overlaps.process(event.access, event.tracks, event.references);
  const auto same = getCharges();
  BOOST_CHECK_EQUAL_COLLECTIONS(nominal.begin(), nominal.end(), same.begin(), same.end());
  vDrift.corrFact = 0.9f; // slower: longer pulses in time bins, more charge from the other track
  event.overlaps.setTPCVDrift(vDrift);
  event.overlaps.process(event.access, event.tracks, event.references);
  const auto slower = getCharges();
  for (int i = 0; i < Event::NRows; ++i) {
    BOOST_CHECK_GT(slower[i], nominal[i]);
  }
}

BOOST_AUTO_TEST_CASE(ParticleAsTwoTracks)
{
  Event event;
  event.addTrack(1.f, 1000.f, [](int row) { return row % 2 == 0; });
  event.addTrack(1.f, 1000.f, [](int row) { return row % 2 == 1; });
  event.build();
  BOOST_CHECK_EQUAL(event.overlaps.getNSameParticle(), 1);
  for (int track = 0; track < 2; ++track) {
    for (const auto& overlap : event.overlaps.getOverlaps(track)) {
      BOOST_CHECK_EQUAL(overlap.tracks, 0.f);
    }
  }
}

BOOST_AUTO_TEST_CASE(ShortTrackOnCompleteTrack)
{
  Event event;
  event.addTrack(1.f, 1000.f, always);
  event.addTrack(1.1f, 1000.f, [](int row) { return row >= 20 && row < 40 && row % 2 == 0; }); // a part of the same particle: it lost no clusters to the complete track
  event.build();
  BOOST_CHECK_EQUAL(event.overlaps.getNSameParticle(), 1);
  for (int track = 0; track < 2; ++track) {
    for (const auto& overlap : event.overlaps.getOverlaps(track)) {
      BOOST_CHECK_EQUAL(overlap.tracks, 0.f);
    }
  }
}

BOOST_AUTO_TEST_CASE(TwoCopiesOnCompleteTrack)
{
  Event event;
  const auto isFound = [](int row) { return row >= 20 && row < 40 && row % 2 == 0; };
  event.addTrack(1.f, 1000.f, always);
  event.addTrack(1.1f, 1000.f, isFound);
  event.addTrack(1.1f, 1000.f, isFound); // at the same place: both are the same particle as the complete track
  event.build();
  BOOST_CHECK_EQUAL(event.overlaps.getNSameParticle(), 3); // the two short ones belong together as well
  for (int track = 0; track < 3; ++track) {
    for (const auto& overlap : event.overlaps.getOverlaps(track)) {
      BOOST_CHECK_EQUAL(overlap.tracks, 0.f);
    }
  }
}

BOOST_AUTO_TEST_CASE(CopiesCountOnceForNeighbour)
{
  auto getCharges = [](const int nCopies) {
    Event event;
    event.addTrack(1.7f, 1000.f, always);
    event.addTrack(1.f, 1000.f, always);
    for (int i = 0; i < nCopies; ++i) {
      event.addTrack(1.f, 1000.f, [](int row) { return row >= 20 && row < 40 && row % 2 == 0; }); // the same pads and time bins: the sharing of the charge does not change
    }
    event.build();
    std::vector<float> charges;
    for (const auto& overlap : event.overlaps.getOverlaps(0)) {
      charges.push_back(overlap.tracks);
    }
    return charges;
  };
  const auto single = getCharges(0);
  BOOST_CHECK_GT(single[30], 0.f);
  for (const int nCopies : {1, 2}) {
    const auto charges = getCharges(nCopies);
    BOOST_CHECK_EQUAL_COLLECTIONS(charges.begin(), charges.end(), single.begin(), single.end());
  }
}

BOOST_AUTO_TEST_CASE(NeighboursOfShortTrackAreNotTheSame)
{
  // a short track on top of two different tracks: it does not make them the same particle
  Event event;
  const auto isFound = [](int row) { return row >= 20 && row < 40; };
  event.addTrack(1.f, 1000.f, always);
  event.addTrack(1.3f, 1000.f, always);
  event.addTrack(1.15f, 1000.f, [isFound](int row) { return isFound(row) && row % 2 == 0; });
  event.build();
  for (int track = 0; track < 2; ++track) {
    BOOST_CHECK_GT(event.overlaps.getOverlaps(track)[Event::NRows - 1 - 30].tracks, 0.f);
  }
}

BOOST_AUTO_TEST_CASE(SplitClusterOfNeighbour)
{
  constexpr int Row = 30;
  constexpr float Distance = 0.7f; // [cm]
  auto getCharge = [](const bool isSplit) {
    Event event;
    event.addTrack(1.f, 1000.f, always);
    for (int row = Event::NRows - 1; row >= 0; --row) {
      event.points.push_back({1, row, Event::getPad(row, 1.f + Distance), 1000.f});
      if (row == Row && isSplit) {
        event.points.push_back({1, row, Event::getPad(row, 1.f + Distance), 1000.25f}); // the same pad and time bin: the sharing of the charge does not change
      }
    }
    event.nTracks = 2;
    event.build();
    return event.overlaps.getOverlaps(0)[Event::NRows - 1 - Row].tracks;
  };
  const float charge = getCharge(false);
  BOOST_CHECK_GT(charge, 0.f);
  BOOST_CHECK_EQUAL(getCharge(true), charge);
}

BOOST_AUTO_TEST_CASE(SharedClusterOfSplitNeighbour)
{
  constexpr int Row = 30;
  constexpr float Distance = 0.7f; // [cm]
  auto getCharge = [](const bool hasShared, const bool isSharedFirst) {
    Event event;
    event.addTrack(1.f, 1000.f, always);
    for (int row = Event::NRows - 1; row >= 0; --row) {
      const Event::Point own{1, row, Event::getPad(row, 1.f + Distance), 1000.f};
      const int index = Event::NRows - 1 - row; // point of the first track in this row
      const Event::Point shared{1, row, event.points[index].pad, event.points[index].time, index};
      if (row == Row && hasShared && isSharedFirst) {
        event.points.push_back(shared);
      }
      event.points.push_back(own);
      if (row == Row && hasShared && !isSharedFirst) {
        event.points.push_back(shared);
      }
    }
    event.nTracks = 2;
    event.build();
    return event.overlaps.getOverlaps(0)[Event::NRows - 1 - Row].tracks;
  };
  const float charge = getCharge(true, true);
  BOOST_CHECK_GT(charge, getCharge(false, false)); // a part of the neighbour is in the shared cluster
  BOOST_CHECK_CLOSE(getCharge(true, false), charge, 0.1);
}

BOOST_AUTO_TEST_CASE(RowsCountOnceForSameParticle)
{
  const auto& param = dEdxOverlapParam::Instance();
  Event event;
  event.addTrack(1.f, 1000.f, [](int row) { return row >= 20 && row < 40; });
  for (int row = 39; row >= 20; --row) { // a crossing track without cluster in the rows 24, 26, ..., where the first track has two clusters
    if (row % 2 == 1 || row >= 24 + 2 * param.minRowsSame || row < 24) {
      event.points.push_back({1, row, Event::getPad(row, 1.f), 1000.f});
    }
  }
  event.nTracks = 2;
  std::vector<Event::Point> points;
  for (const auto& point : event.points) {
    points.push_back(point);
    if (point.track == 0 && point.row >= 24 && point.row < 24 + 2 * param.minRowsSame && point.row % 2 == 0) {
      points.push_back({0, point.row, point.pad, point.time + 0.25f});
    }
  }
  event.points = points;
  event.build();
  BOOST_CHECK_EQUAL(event.overlaps.getNSameParticle(), 0); // minRowsSame rows, one more is needed
}

BOOST_AUTO_TEST_CASE(TurningTrack)
{
  Event event;
  for (const int row : {32, 31, 30, 31, 32}) {
    event.points.push_back({0, row, Event::getPad(row, 1.f), 1000.f});
  }
  event.nTracks = 1;
  event.addTrack(1.7f, 1000.f, always);
  event.build();
  for (int track = 0; track < 2; ++track) {
    for (const auto& overlap : event.overlaps.getOverlaps(track)) {
      BOOST_CHECK(std::isfinite(overlap.tracks) && std::isfinite(overlap.free) && std::isfinite(overlap.weight));
    }
  }
  BOOST_CHECK_EQUAL(event.overlaps.getOverlaps(0)[2].weight, 1.f);
}

BOOST_AUTO_TEST_CASE(TurningTrackWithMissingRows)
{
  // both legs of the turning track cross the 4 missing rows at the same place: 4 rows, not 8
  constexpr int First = 33;
  constexpr int Last = 20;
  auto isFound = [](const int row) { return row % 2 == 0 || row < 25 || row > 31; };
  Event event;
  for (int i = -(First - Last); i <= First - Last; ++i) {
    const int row = Last + std::abs(i);
    if (isFound(row)) {
      event.points.push_back({0, row, Event::getPad(row, 0.f), 1000.f});
    }
  }
  event.nTracks = 1;
  event.addTrack(0.f, 1000.f, always);
  event.build();
  BOOST_CHECK_EQUAL(event.overlaps.getNSameParticle(), 0);
}

} // namespace o2::tpc
