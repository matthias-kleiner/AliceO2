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

#define BOOST_TEST_MODULE Test TPC DataFormatsTPC LtrCalibData
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK

#include <boost/test/unit_test.hpp>
#include <limits>
#include <utility>
#include "DataFormatsTPC/LtrCalibData.h"

using o2::tpc::LtrCalibData;

bool isValid(float corrA, float corrC)
{
  LtrCalibData ltr;
  ltr.dvCorrectionA = corrA;
  ltr.dvCorrectionC = corrC;
  return ltr.isValid();
}

BOOST_AUTO_TEST_CASE(LtrCalibData_isValid)
{
  // both sides agree
  BOOST_CHECK(isValid(1.f, 1.f));
  BOOST_CHECK(isValid(0.93f, 0.94f));
  BOOST_CHECK(isValid(0.98f, 1.02f));

  // only one side was fitted
  BOOST_CHECK(isValid(1.01f, 0.f));
  BOOST_CHECK(isValid(0.f, 1.01f));

  // no fit, or too far from the reference
  BOOST_CHECK(!isValid(0.f, 0.f));
  BOOST_CHECK(!isValid(1.3f, 1.3f));

  // the sides contradict each other
  BOOST_CHECK(!isValid(0.97f, 1.03f));
  BOOST_CHECK(!isValid(0.86f, 1.14f));
  BOOST_CHECK(!isValid(1.f, 0.73f));
  BOOST_CHECK(!isValid(1.f, -11.f));
  BOOST_CHECK(!isValid(1.f, -1.f));

  // the sides agree, but one of them is too far from the reference
  BOOST_CHECK(isValid(1.18f, 1.19f));
  BOOST_CHECK(!isValid(1.19f, 1.21f));
  BOOST_CHECK(!isValid(1.21f, 1.19f));
  BOOST_CHECK(!isValid(0.79f, 0.81f));

  // only one side was fitted, too far from the reference
  BOOST_CHECK(!isValid(1.21f, 0.f));
  BOOST_CHECK(!isValid(0.f, 0.79f));

  // failed fits
  for (const float bad : {std::numeric_limits<float>::quiet_NaN(), std::numeric_limits<float>::infinity()}) {
    BOOST_CHECK(!isValid(bad, 1.f));
    BOOST_CHECK(!isValid(1.f, bad));
    BOOST_CHECK(!isValid(bad, 0.f));
  }
}

// normalizing to the measured drift velocity does not change it
BOOST_AUTO_TEST_CASE(LtrCalibData_normalize)
{
  for (const auto& [corrA, corrC] : {std::pair{1.02f, 1.04f}, std::pair{1.17f, 1.19f}, std::pair{0.f, 0.95f}}) {
    LtrCalibData ltr;
    ltr.refVDrift = 2.6f;
    ltr.dvCorrectionA = corrA;
    ltr.dvCorrectionC = corrC;
    BOOST_REQUIRE(ltr.isValid());
    const float vDrift = ltr.getVDrift();
    ltr.normalize();
    BOOST_CHECK_CLOSE(ltr.getVDrift(), vDrift, 1e-3);
  }
}
