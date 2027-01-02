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

/// \file  testO2TPCCalibPadGainTracksBase.cxx
/// \brief this task tests the normalization of the pad-by-pad gain map with pads without data

#define BOOST_TEST_MODULE Test TPC CalibPadGainTracksBase class
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCCalibration/CalibPadGainTracksBase.h"
#include "TPCBase/Mapper.h"
#include "TMath.h"
#include <cmath>
#include <vector>

namespace o2::tpc
{

BOOST_AUTO_TEST_CASE(CalibPadGainTracksBase_padsWithoutData)
{
  CalibPadGainTracksBase calib;
  calib.init(20, 0, std::log(4.f), false, true);
  calib.setNormalizationType(CalibPadGainTracksBase::region);

  // first region, no data in the first 30 % of the pads
  const int pads = Mapper::PADSPERREGION[0];
  const int padsWithoutData = 0.3 * pads;
  for (int pad = padsWithoutData; pad < pads; ++pad) {
    const float gain = 0.7f + 0.01f * (pad % 21);
    for (int i = 0; i < 100; ++i) {
      calib.fillPadByPadHistogram(0, pad, std::log(1 + gain * (0.7f + 0.006f * i)));
    }
  }
  calib.finalize(40);

  const auto& map = calib.getPadGainMap().getCalArray(0).getData();
  const std::vector<float> withData(map.begin() + padsWithoutData, map.begin() + pads);
  BOOST_CHECK_CLOSE(TMath::Median(withData.size(), withData.data()), 1., 0.1);
  for (int pad = 0; pad < padsWithoutData; ++pad) {
    BOOST_REQUIRE_EQUAL(map[pad], 1.f);
  }
}

} // namespace o2::tpc
