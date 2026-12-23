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
#include "DataFormatsTPC/Defs.h"
#include "GlobalTracking/TrackMethods.h"
#include "TPCQC/TrackClusters.h"
#include <algorithm>
#include <memory>
#include <numeric>
#include <vector>

BOOST_AUTO_TEST_CASE(ReadWriteROOTFile)
{
  o2::tpc::qc::TrackClusters trackClusters;
}

// rows without cluster count as crossed if there is a cluster at most two rows away, each row only once
BOOST_AUTO_TEST_CASE(CrossedRows)
{
  auto count = [](const std::vector<uint8_t>& rows) {
    const uint32_t nClusters = rows.size();
    std::vector<o2::tpc::TPCClRefElem> references(nClusters + (2 * nClusters + 3) / 4); // index, sector and row of the clusters
    std::copy(rows.begin(), rows.end(), reinterpret_cast<uint8_t*>(references.data() + nClusters) + nClusters);
    o2::tpc::TrackTPC track;
    track.setClusterRef(0, nClusters);
    const std::vector<unsigned char> sharedMap(1);
    const auto access = std::make_unique<o2::tpc::ClusterNativeAccess>();
    uint8_t shared = 0, found = 0, crossed = 0;
    o2::TrackMethods::countTPCClusters(track, references, sharedMap, *access, shared, found, crossed);
    BOOST_CHECK_EQUAL(found, nClusters);
    BOOST_CHECK_EQUAL(shared, 0);
    return int(crossed);
  };

  std::vector<uint8_t> allRows(152);
  std::iota(allRows.begin(), allRows.end(), 0);
  BOOST_CHECK_EQUAL(count(allRows), 152);
  BOOST_CHECK_EQUAL(count({0, 1, 2, 3, 20, 21, 22, 23}), 14);  // and 4, 5, 18, 19, 24, 25
  BOOST_CHECK_EQUAL(count({0, 1, 2, 3, 20}), 11);              // and 4, 5, 18, 19, 21, 22
  BOOST_CHECK_EQUAL(count({0, 1, 2, 5, 6, 7}), 10);            // and 3, 4, 8, 9
  BOOST_CHECK_EQUAL(count({0, 1, 2, 148, 149, 150, 151}), 11); // and 3, 4, 146, 147
}
