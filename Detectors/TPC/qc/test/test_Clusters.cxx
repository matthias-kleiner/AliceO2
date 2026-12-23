// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#define BOOST_TEST_MODULE Test TPC QC
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "DataFormatsTPC/ClusterNative.h"
#include "TPCBase/Mapper.h"
#include "TPCQC/Clusters.h"
#include <utility>
#include <vector>

BOOST_AUTO_TEST_CASE(ReadWriteROOTFile)
{
  o2::tpc::qc::Clusters clusters;
}

namespace
{
o2::tpc::ClusterNative makeCluster(float pad)
{
  o2::tpc::ClusterNative cluster;
  cluster.setTimeFlags(1000.f, 0);
  cluster.setPad(pad);
  cluster.setSigmaTime(0.5f);
  cluster.setSigmaPad(0.5f);
  cluster.qMax = 50;
  cluster.qTotPacked = 200;
  return cluster;
}
} // namespace

// a cluster is counted on the pad whose centre is the nearest one, also at the edges of the row
BOOST_AUTO_TEST_CASE(NearestPad)
{
  const auto& mapper = o2::tpc::Mapper::instance();
  for (const int row : {10, 100}) { // one row in the IROC and one in the OROC
    const int roc = row < 63 ? 0 : 36;
    const int rocRow = row < 63 ? row : row - 63;
    const int lastPad = mapper.getNumberOfPadsInRowROC(roc, rocRow) - 1;
    const std::vector<std::pair<float, int>> positions{{0.f, 0}, {0.75f, 1}, {10.25f, 10}, {10.75f, 11}, {lastPad - 0.25f, lastPad}, {float(lastPad), lastPad}, {lastPad + 0.75f, lastPad}};
    for (const auto& [position, pad] : positions) {
      o2::tpc::qc::Clusters clusters;
      BOOST_CHECK(clusters.processCluster(makeCluster(position), o2::tpc::Sector(0), row));
      BOOST_CHECK_EQUAL(clusters.getNClusters().getCalArray(roc).getValue(rocRow, pad), 1.f);
      BOOST_CHECK_EQUAL(clusters.getNClusters().getCalArray(roc).getSum(), 1.f);
    }
  }
}

// the occupancy does not change if objects with the same content are merged
BOOST_AUTO_TEST_CASE(MergeProcessedTFs)
{
  auto fill = [](o2::tpc::qc::Clusters& clusters, int nTFs) {
    for (int tf = 0; tf < nTFs; ++tf) {
      for (int i = 0; i < 100; ++i) {
        clusters.processCluster(makeCluster(10.f), o2::tpc::Sector(0), 10);
      }
      clusters.endTF();
    }
  };
  auto getOccupancy = [](o2::tpc::qc::Clusters& clusters) { return clusters.getOccupancy().getCalArray(0).getValue(10, 10); };

  o2::tpc::qc::Clusters first;
  o2::tpc::qc::Clusters second;
  fill(first, 1);
  fill(second, 3);
  const float occupancy = getOccupancy(first);
  BOOST_CHECK_GT(occupancy, 0.f);

  second.normalize(); // as it is published
  first.merge(second);
  BOOST_CHECK_EQUAL(first.getProcessedTFs(), 4);
  BOOST_CHECK_EQUAL(second.getProcessedTFs(), 3);
  BOOST_CHECK_CLOSE(getOccupancy(first), occupancy, 1e-3);
}
