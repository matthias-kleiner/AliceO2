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

#define BOOST_TEST_MODULE Test TPCIntegrateCluster
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include <algorithm>
#include <vector>
#include "TPCBase/Mapper.h"
#include "TPCWorkflow/TPCIntegrateClusterSpec.h"

using namespace o2::tpc;

// each pad of a side and slice has its own index
BOOST_AUTO_TEST_CASE(IndexCurrents3D_unique)
{
  const auto& mapper = Mapper::instance();
  const int nSlices = 2;
  for (const int firstSector : {0, 18}) { // A and C side
    std::vector<int> count(nSlices * Mapper::getNumberOfPadsPerSide());
    for (int slice = 0; slice < nSlices; ++slice) {
      for (int sector = firstSector; sector < firstSector + 18; ++sector) {
        for (int row = 0; row < Mapper::PADROWS; ++row) {
          for (int pad = 0; pad < mapper.getNumberOfPadsInRowSector(row); ++pad) {
            ++count.at(getIndexCurrents3D(slice, sector, row, pad));
          }
        }
      }
    }
    BOOST_CHECK(std::all_of(count.begin(), count.end(), [](int n) { return n == 1; }));
  }
}

// a cluster is counted on the nearest pad of its own row, also behind the last pad
BOOST_AUTO_TEST_CASE(IndexCurrents3D_nearestPad)
{
  const auto& mapper = Mapper::instance();
  for (const int sector : {0, 17, 18, 35}) {
    for (int row = 0; row < Mapper::PADROWS; ++row) {
      const int lastPad = mapper.getNumberOfPadsInRowSector(row) - 1;
      const unsigned int first = getIndexCurrents3D(0, sector, row, 0);
      const unsigned int last = getIndexCurrents3D(0, sector, row, lastPad);
      BOOST_CHECK_EQUAL(last - first, lastPad);
      BOOST_CHECK_EQUAL(getIndexCurrents3D(0, sector, row, 0.25f), first);
      BOOST_CHECK_EQUAL(getIndexCurrents3D(0, sector, row, 10.25f), first + 10);
      BOOST_CHECK_EQUAL(getIndexCurrents3D(0, sector, row, 10.75f), first + 11);
      BOOST_CHECK_EQUAL(getIndexCurrents3D(0, sector, row, lastPad - 0.25f), last);
      BOOST_CHECK_EQUAL(getIndexCurrents3D(0, sector, row, lastPad + 0.25f), last);
      BOOST_CHECK_EQUAL(getIndexCurrents3D(0, sector, row, lastPad + 0.98f), last);
    }
  }
}
