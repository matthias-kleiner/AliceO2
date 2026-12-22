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
/// \file  testO2TPCIDCScalerBuffer.cxx
/// \brief this task tests the creation of the TPC scalers in case of out of order data, lost data, sides without data and at the end of the run
///
/// \author  Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#define BOOST_TEST_MODULE Test TPC O2TPCIDCScalerBuffer class
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCCalibration/IDCScalerBuffer.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>
#include <vector>

namespace o2::tpc
{

static constexpr double START = 1730893134771;                                               // start of the run in ms
static constexpr double ORBITMS = o2::constants::lhc::LHCOrbitMUS / 1000;                    // length of one orbit in ms
static constexpr double INTEGRATIONTIME = 12 * ORBITMS;                                      // length of one value in ms
static constexpr double INTERVAL = 1000 * 128 * ORBITMS;                                     // length of one aggregation interval in ms
static constexpr float RATIOCA = 1.1;                                                        // ratio between C- and A-side
static float getExpected(const double timeStamp) { return 20 + (timeStamp - START) * 1e-5; } // time dependence of the scalers for the A-side
static double getStart(const int interval) { return START + interval * INTERVAL; }

struct Object {
  double start{};
  std::pair<long, long> validity{};
  std::array<std::vector<float>, SIDES> values{};
};

/// create scalers for given aggregation intervals (in the order in which they are received)
std::vector<Object> createScalers(const std::vector<int>& intervals, const std::set<int>& missingC = {}, const float lengthS = 40, const int maxDelay = 4, const double lengthLast = INTERVAL)
{
  IDCScalerBuffer buffer;
  buffer.setLength(lengthS);
  buffer.setMaxDelay(maxDelay);

  std::vector<Object> objects;
  const auto create = [&](const bool endOfStream) {
    TPCScaler scaler;
    Object object;
    if (!buffer.createScaler(endOfStream, scaler, object.validity)) {
      return false;
    }
    object.start = scaler.getStartTimeStampMS();
    object.values = {scaler.getScalers(Side::A), scaler.getScalers(Side::C)};
    BOOST_CHECK_EQUAL(static_cast<long>(scaler.getEndTimeStampMS(Side::A)), object.validity.second);
    objects.emplace_back(object);
    return true;
  };

  const int last = *std::max_element(intervals.begin(), intervals.end());
  for (const auto interval : intervals) {
    const long start = getStart(interval);
    const int nValues = ((interval == last) ? lengthLast : INTERVAL) / INTEGRATIONTIME + 0.5;
    IDCScalerBuffer::IDCOneSides idcs;
    for (int i = 0; i < nValues; ++i) {
      idcs[Side::A].emplace_back(getExpected(start + i * INTEGRATIONTIME));
      if (!missingC.count(interval)) {
        idcs[Side::C].emplace_back(RATIOCA * idcs[Side::A].back());
      }
    }
    buffer.add(start, start + nValues * INTEGRATIONTIME, std::move(idcs));
    create(false);
  }
  while (create(true)) {
  }
  return objects;
}

/// check that the validity has no gaps and that the values are correct for all time stamps. During gaps the value has to be the mean value before the gap
void checkScalers(const std::vector<Object>& objects, const std::set<int>& lost = {})
{
  long lastEnd = START;
  for (const auto& object : objects) {
    BOOST_CHECK_EQUAL(object.validity.first, lastEnd);
    BOOST_CHECK(object.validity.second > object.validity.first);
    lastEnd = object.validity.second;

    BOOST_CHECK_EQUAL(object.values[Side::A].size(), object.values[Side::C].size());
    int nWrong = 0;
    for (int i = 0; i < object.values[Side::A].size(); ++i) {
      const double timeStamp = object.start + i * INTEGRATIONTIME;
      // do not check values directly at the start or end of a gap, as the time stamps are rounded to ms
      const int interval = (timeStamp - START) / INTERVAL;
      const bool isLost = lost.count(interval);
      if ((isLost != lost.count((timeStamp + 5 - START) / INTERVAL)) || (isLost != lost.count((timeStamp - 5 - START) / INTERVAL))) {
        continue;
      }
      int gapStart = interval;
      while (lost.count(gapStart - 1)) {
        --gapStart;
      }
      const float expected = getExpected(isLost ? getStart(gapStart) : timeStamp);
      const float tolerance = isLost ? 0.12 : 1e-3; // mean of the last aggregation interval or of the overlap is used
      nWrong += std::abs(object.values[Side::A][i] - expected) > tolerance;
      nWrong += std::abs(object.values[Side::C][i] - RATIOCA * expected) > RATIOCA * tolerance;
    }
    BOOST_CHECK_EQUAL(nWrong, 0);
  }
}

std::vector<int> getIntervals(const int nIntervals, const std::set<int>& lost = {})
{
  std::vector<int> intervals;
  for (int i = 0; i < nIntervals; ++i) {
    if (!lost.count(i)) {
      intervals.emplace_back(i);
    }
  }
  return intervals;
}

BOOST_AUTO_TEST_CASE(IDCScalerBuffer_complete)
{
  auto intervals = getIntervals(20);
  const auto objects = createScalers(intervals);
  BOOST_CHECK(objects.size() > 2);
  checkScalers(objects);
  BOOST_CHECK(std::abs(objects.back().validity.second - getStart(20)) < 5);

  // the objects do not depend on the order of the received data
  for (int i = 0; i + 3 < intervals.size(); i += 4) {
    std::swap(intervals[i], intervals[i + 3]);
  }
  const auto objectsShuffled = createScalers(intervals);
  checkScalers(objectsShuffled);
  BOOST_CHECK(std::abs(objectsShuffled.back().validity.second - getStart(20)) < 5);
}

BOOST_AUTO_TEST_CASE(IDCScalerBuffer_lost)
{
  // lost aggregation intervals during the run and close to the end of the run
  for (const std::set<int>& lost : {std::set<int>{6}, std::set<int>{6, 7, 8}, std::set<int>{18}}) {
    const auto objects = createScalers(getIntervals(20, lost));
    checkScalers(objects, lost);
    BOOST_CHECK(std::abs(objects.back().validity.second - getStart(20)) < 5);
  }
}

BOOST_AUTO_TEST_CASE(IDCScalerBuffer_long_gap)
{
  // for a long gap no values are added, but the validity has no gap
  for (const int gapStart : {8, 19}) {
    std::set<int> lost;
    for (int i = gapStart; i < gapStart + 50; ++i) {
      lost.emplace(i);
    }
    const auto objects = createScalers(getIntervals(gapStart + 60, lost));
    checkScalers(objects, lost);
    for (const auto& object : objects) {
      BOOST_CHECK(object.values[Side::A].size() * INTEGRATIONTIME < 20 * INTERVAL);
    }
    BOOST_CHECK(std::abs(objects.back().validity.second - getStart(gapStart + 60)) < 5);
  }
}

BOOST_AUTO_TEST_CASE(IDCScalerBuffer_missing_side)
{
  // no data for the C-side: the values of the A-side are used with the last ratio between the sides
  std::set<int> missingC;
  for (int i = 3; i < 15; ++i) {
    missingC.emplace(i);
  }
  checkScalers(createScalers(getIntervals(20), missingC));
}

BOOST_AUTO_TEST_CASE(IDCScalerBuffer_end_of_run)
{
  // last aggregation interval is not complete: the validity ends with the last data
  const auto objects = createScalers(getIntervals(20), {}, 40, 4, 0.3 * INTERVAL);
  checkScalers(objects);
  BOOST_CHECK(std::abs(objects.back().validity.second - (getStart(19) + 0.3 * INTERVAL)) < 5);

  // run is shorter than one aggregation interval
  const auto objectsShort = createScalers({0}, {}, 40, 4, 100);
  BOOST_CHECK_EQUAL(objectsShort.size(), 1);
  checkScalers(objectsShort);
}

} // namespace o2::tpc
