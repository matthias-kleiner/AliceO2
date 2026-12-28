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

/// \file testTPCZSDecoderTrigger.cxx
/// \brief decode zero suppressed raw data relative to a trigger (e.g. laser)

#define BOOST_TEST_MODULE Test TPC ZS decoder with trigger
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include <array>
#include <map>
#include <memory>
#include <numeric>
#include <span>
#include <vector>
#include "CommonDataFormat/InteractionRecord.h"
#include "DataFormatsTPC/Constants.h"
#include "DataFormatsTPC/Digit.h"
#include "DataFormatsTPC/ZeroSuppression.h"
#include "GPUO2InterfaceUtils.h"

namespace o2::tpc
{

using DigitArray = std::array<std::span<const Digit>, constants::MAXSECTOR>;
constexpr int NEndpoints = 20; // per sector
constexpr uint32_t FirstOrbit = 1000;

/// samples of one pad in the given time bins, the charge is the time bin
std::vector<Digit> makeDigits(const std::vector<int>& timeBins)
{
  std::vector<Digit> digits;
  for (const int timeBin : timeBins) {
    digits.emplace_back(0, float(timeBin), 10, 20, timeBin);
  }
  return digits;
}

/// encode the digits, decode them relative to the trigger
/// \return time bin before the encoding (charge) -> time bin relative to the trigger
std::map<int, int> decode(const std::vector<Digit>& digits, int version, uint32_t triggerBC)
{
  DigitArray input;
  input[0] = digits;
  std::unique_ptr<uint64_t[]> buffer;
  std::vector<uint32_t> sizes(constants::MAXSECTOR * NEndpoints);
  const InteractionRecord ir{0, FirstOrbit};
  gpu::GPUO2InterfaceUtils::RunZSEncoder<DigitArray>(input, &buffer, sizes.data(), nullptr, &ir, version, true);

  gpu::GPUO2InterfaceUtils::GPUReconstructionZSDecoder decoder;
  std::vector<Digit> output;
  const auto* pages = reinterpret_cast<const char*>(buffer.get());
  const uint32_t nPages = std::accumulate(sizes.begin(), sizes.end(), 0u);
  for (uint32_t page = 0; page < nPages; ++page) {
    decoder.DecodePage(output, pages + page * TPCZSHDR::TPC_ZS_PAGE_SIZE, FirstOrbit, nullptr, triggerBC);
  }
  std::map<int, int> times;
  for (const auto& digit : output) {
    BOOST_CHECK(times.emplace(int(digit.getChargeFloat() + 0.5f), digit.getTimeStamp()).second);
  }
  return times;
}

/// samples which start before the trigger are skipped, the time bins of all others are relative to the trigger
BOOST_AUTO_TEST_CASE(SamplesBeforeTrigger)
{
  const std::vector<int> timeBins{10, 98, 99, 100, 101, 102, 200, 440, 450, 460}; // the last ones in the next orbit
  const auto digits = makeDigits(timeBins);
  for (const int version : {int(ZSVersion::ZSVersionLinkBasedWithMeta), int(ZSVersion::ZSVersionDenseLinkBased)}) {
    for (const uint32_t triggerBC : {0u, 792u, 799u, 800u, 801u, 804u, 807u, 808u, 3600u}) {
      BOOST_TEST_CONTEXT("ZS version " << version << ", trigger at BC " << triggerBC)
      {
        std::map<int, int> expected;
        for (const int timeBin : timeBins) {
          const int deltaBC = timeBin * constants::LHCBCPERTIMEBIN - int(triggerBC);
          if (deltaBC >= 0) {
            expected[timeBin] = deltaBC / constants::LHCBCPERTIMEBIN;
          }
        }
        const auto times = decode(digits, version, triggerBC);
        BOOST_CHECK(times == expected);
      }
    }
  }
}

} // namespace o2::tpc
