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

#define BOOST_TEST_MODULE Test TPC CalibdEdxCorrection
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "DataFormatsTPC/CalibdEdxCorrection.h"
#include <cstring>
#include <new>

// all members have to be initialised, also if no file could be read
BOOST_AUTO_TEST_CASE(Initialisation)
{
  using o2::tpc::CalibdEdxCorrection;
  const o2::tpc::StackID stack{5, o2::tpc::OROC1gem};
  alignas(CalibdEdxCorrection) unsigned char memory[sizeof(CalibdEdxCorrection)];

  const auto check = [&stack](const CalibdEdxCorrection& corr) {
    for (const auto charge : {o2::tpc::ChargeType::Max, o2::tpc::ChargeType::Tot}) {
      BOOST_CHECK_EQUAL(corr.getEntries(stack, charge), 0);
      BOOST_CHECK_EQUAL(corr.getChi2(stack, charge), 0.f);
      BOOST_CHECK_EQUAL(corr.getParams(stack, charge)[0], 0.f);
      BOOST_CHECK_EQUAL(corr.getCorrection(stack, charge), 1.f);
    }
  };

  std::memset(memory, 0x5a, sizeof(memory));
  check(*new (memory) CalibdEdxCorrection);
  std::memset(memory, 0x5a, sizeof(memory));
  check(*new (memory) CalibdEdxCorrection("this_file_does_not_exist.root"));
}
