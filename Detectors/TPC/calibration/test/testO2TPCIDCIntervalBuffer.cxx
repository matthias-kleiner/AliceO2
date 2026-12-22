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

/// \file  testO2TPCIDCIntervalBuffer.cxx
/// \brief this task tests the assignment of the received IDCs to the aggregation intervals and output lanes, in particular in case of lost, late and duplicated data
///
/// \author  Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#define BOOST_TEST_MODULE Test TPC O2TPCIDCIntervalBuffer class
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCCalibration/IDCIntervalBuffer.h"
#include <algorithm>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <vector>

namespace o2::tpc
{

using CRUs = std::vector<uint32_t>;

/// replaces the distribute device and checks the messages which are sent to the lanes
class Sender
{
 public:
  /// messages sent for one aggregation interval
  struct Interval {
    long firstTF{};
    unsigned int nMessages{};
    std::set<std::pair<long, unsigned int>> data{}; ///< TF, CRU
  };

  Sender(const CRUs& crus, const unsigned int timeframes, const int nTFsBuffer, const unsigned int lanes, const long firstTF) : mNReal{static_cast<long>(timeframes) * nTFsBuffer}, mNExpected{timeframes * static_cast<unsigned int>(crus.size())}, mBuffer{crus, timeframes, nTFsBuffer, lanes} { mBuffer.setFirstTF(firstTF); }

  void setNTFsDrop(const int nTFs) { mBuffer.setNTFsDrop(nTFs); }

  void receive(const long tf, const CRUs& crus)
  {
    const auto sendEmpty = [this](const unsigned int lane, const unsigned int cru) { ++getLastInterval(lane).nMessages; };
    const auto slot = mBuffer.startTF(tf, sendEmpty);
    if (!slot) {
      return;
    }
    if (slot->firstInInterval) {
      // the previous interval of this lane has to be complete
      BOOST_CHECK(mLanes[slot->lane].empty() || (mLanes[slot->lane].back().nMessages == mNExpected));
      mLanes[slot->lane].emplace_back(Interval{slot->firstTF});
    }
    for (const auto cru : crus) {
      if (mBuffer.addCRU(*slot, cru)) {
        auto& interval = getLastInterval(slot->lane);
        ++interval.nMessages;
        // data have to be sent to the correct interval and only once
        BOOST_CHECK(interval.firstTF == slot->firstTF);
        BOOST_CHECK((tf >= interval.firstTF) && (tf < interval.firstTF + mNReal));
        BOOST_CHECK(interval.data.emplace(tf, cru).second);
      }
    }
    mBuffer.finishTF(*slot, sendEmpty);
  }

  /// \return returns intervals sorted in time
  std::map<long, Interval> getIntervals() const
  {
    std::map<long, Interval> intervals;
    for (const auto& [lane, laneIntervals] : mLanes) {
      for (const auto& interval : laneIntervals) {
        BOOST_CHECK(intervals.emplace(interval.firstTF, interval).second);
      }
    }
    return intervals;
  }

  unsigned int getNExpected() const { return mNExpected; }

 private:
  const long mNReal{};
  const unsigned int mNExpected{};
  IDCIntervalBuffer mBuffer;
  std::map<unsigned int, std::vector<Interval>> mLanes{};

  Interval& getLastInterval(const unsigned int lane)
  {
    BOOST_REQUIRE(!mLanes[lane].empty()); // the start of the interval has to be sent before the data
    return mLanes[lane].back();
  }
};

CRUs getCRUs(const unsigned int nCRUs)
{
  CRUs crus(nCRUs);
  std::iota(crus.begin(), crus.end(), 0);
  return crus;
}

BOOST_AUTO_TEST_CASE(IDCIntervalBuffer_complete)
{
  const auto crus = getCRUs(360);
  Sender sender(crus, 10, 100, 12, 99);
  for (long tf = 99; tf < 99 + 30 * 1000; tf += 100) {
    sender.receive(tf, crus);
  }
  const auto intervals = sender.getIntervals();
  BOOST_CHECK_EQUAL(intervals.size(), 30);
  for (const auto& [firstTF, interval] : intervals) {
    BOOST_CHECK_EQUAL((firstTF - 99) % 1000, 0);
    BOOST_CHECK_EQUAL(interval.nMessages, sender.getNExpected());
    BOOST_CHECK_EQUAL(interval.data.size(), sender.getNExpected());
  }
}

BOOST_AUTO_TEST_CASE(IDCIntervalBuffer_missing_CRU)
{
  // one CRU is missing for one TF: all other data have to be sent. Check for all positions in the aggregation interval, for receiving all CRUs at once and for receiving them in several parts
  const auto crus = getCRUs(20);
  for (const unsigned int nParts : {1, 4}) {
    for (long tfMissing = 0; tfMissing < 10; ++tfMissing) {
      Sender sender(crus, 10, 1, 3, 0);
      for (long tf = 0; tf < 60; ++tf) {
        for (unsigned int part = 0; part < nParts; ++part) {
          CRUs received;
          std::copy_if(crus.begin(), crus.end(), std::back_inserter(received), [=](const auto cru) { return (cru % nParts == part) && !((tf == tfMissing) && (cru == 3)); });
          sender.receive(tf, received);
        }
      }
      const auto intervals = sender.getIntervals();
      BOOST_CHECK_EQUAL(intervals.size(), 6);
      for (const auto& [firstTF, interval] : intervals) {
        BOOST_CHECK_EQUAL(interval.nMessages, sender.getNExpected());
        BOOST_CHECK_EQUAL(interval.data.size(), sender.getNExpected() - (firstTF == 0));
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(IDCIntervalBuffer_gap)
{
  // no data for a longer time: the data after the gap have to be used, no output for intervals without data
  const auto crus = getCRUs(20);
  for (const long gapEnd : {28, 30, 47, 60, 100005}) {
    Sender sender(crus, 10, 1, 3, 0);
    for (long tf = 0; tf < 15; ++tf) {
      sender.receive(tf, crus);
    }
    for (long tf = gapEnd; tf < gapEnd + 30; ++tf) {
      sender.receive(tf, crus);
    }
    const auto intervals = sender.getIntervals();
    unsigned int nData = 0;
    for (const auto& [firstTF, interval] : intervals) {
      BOOST_CHECK(!interval.data.empty());
      BOOST_CHECK_EQUAL(firstTF % 10, 0);
      nData += interval.data.size();
    }
    BOOST_CHECK_EQUAL(nData, 45 * crus.size());
  }
}

BOOST_AUTO_TEST_CASE(IDCIntervalBuffer_late_and_duplicated)
{
  const auto crus = getCRUs(20);
  const CRUs late{7};
  CRUs other(crus);
  other.erase(other.begin() + 7);

  Sender sender(crus, 10, 1, 3, 0);
  for (long tf = 0; tf < 40; ++tf) {
    sender.receive(tf, other);
    if (tf >= 3) {
      sender.receive(tf - 3, late);                               // still accepted
      sender.receive(tf - 3, late);                               // duplicated
      sender.receive(tf - 3, {CRU::MaxCRU - 1, CRU::MaxCRU + 5}); // not specified as input
    }
  }
  auto intervals = sender.getIntervals();
  BOOST_CHECK_EQUAL(intervals.size(), 4);
  for (long firstTF : {0, 10, 20}) {
    BOOST_CHECK_EQUAL(intervals[firstTF].data.size(), sender.getNExpected());
  }

  // data which are received too late are replaced by empty data. The last TFs of an interval are kept until half of the next interval was received, i.e. relTF 4 to 8 are still accepted
  Sender senderTooLate(crus, 10, 1, 3, 0);
  for (long tf = 0; tf < 40; ++tf) {
    senderTooLate.receive(tf, other);
    if (tf >= 6) {
      senderTooLate.receive(tf - 6, late);
    }
  }
  intervals = senderTooLate.getIntervals();
  for (long firstTF : {0, 10, 20}) {
    BOOST_CHECK_EQUAL(intervals[firstTF].nMessages, sender.getNExpected());
    BOOST_CHECK_EQUAL(intervals[firstTF].data.size(), sender.getNExpected() - 5);
  }
}

BOOST_AUTO_TEST_CASE(IDCIntervalBuffer_random)
{
  // random losses, gaps and delays: the sender checks that all data are sent to the correct interval and that each interval is complete before the next one is sent to the same lane
  std::mt19937 gen(42);
  const auto rnd = [&gen](const int min, const int max) { return std::uniform_int_distribution<int>(min, max)(gen); };
  const auto crus = getCRUs(6);
  for (int iter = 0; iter < 2000; ++iter) {
    const int timeframes = rnd(1, 12);
    const int nTFsBuffer = std::array<int, 3>{1, 10, 100}[rnd(0, 2)];
    const int nDrop = rnd(1, timeframes);
    const int lossCRU = rnd(0, 1) * rnd(0, 30);
    const int lossTF = rnd(0, 1) * rnd(0, 30);
    const long firstTF = rnd(0, 1000);

    // messages: arrival time, slot, CRU. The maximum delay is smaller than the time after which data are considered as lost
    std::vector<std::tuple<int, int, uint32_t>> messages;
    int slot = 0;
    for (int i = 0; i < 100; ++i, ++slot) {
      if (rnd(0, 99) < 2) {
        slot += rnd(1, 5 * timeframes); // longer gap
      }
      if (rnd(0, 99) < lossTF) {
        continue;
      }
      for (const auto cru : crus) {
        if (rnd(0, 99) >= lossCRU) {
          messages.emplace_back(slot + rnd(0, nDrop - 1), slot, cru);
        }
      }
    }
    std::shuffle(messages.begin(), messages.end(), gen);
    std::stable_sort(messages.begin(), messages.end(), [](const auto& a, const auto& b) { return std::get<0>(a) < std::get<0>(b); });

    Sender sender(crus, timeframes, nTFsBuffer, rnd(3, 12), firstTF);
    sender.setNTFsDrop(nDrop);
    std::set<std::pair<long, unsigned int>> sent;
    for (const auto& [time, slotMessage, cru] : messages) {
      const long tf = firstTF + static_cast<long>(slotMessage) * nTFsBuffer;
      sender.receive(tf, {cru});
      sent.emplace(tf, cru);
    }

    std::set<std::pair<long, unsigned int>> received;
    for (const auto& [first, interval] : sender.getIntervals()) {
      BOOST_CHECK_EQUAL((first - firstTF) % (timeframes * nTFsBuffer), 0);
      BOOST_CHECK(interval.nMessages <= sender.getNExpected());
      received.insert(interval.data.begin(), interval.data.end());
    }
    BOOST_CHECK(sent == received);
  }
}

} // namespace o2::tpc
