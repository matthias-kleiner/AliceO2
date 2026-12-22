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

/// \file IDCIntervalBuffer.h
/// \brief Bookkeeping of the received IDCs for the aggregation intervals in TPCDistributeIDCSpec
/// \author Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#ifndef O2_TPCIDCINTERVALBUFFER_H
#define O2_TPCIDCINTERVALBUFFER_H

#include <algorithm>
#include <array>
#include <bitset>
#include <functional>
#include <optional>
#include <vector>
#include "Framework/Logger.h"
#include "TPCBase/CRU.h"

namespace o2::tpc
{

/// Keeps track of the received CRUs for two consecutive aggregation intervals: the data of the next interval can arrive before the last data of the current interval.
/// Each interval is assigned to one output lane when its first data are received. For each interval with data exactly 'number of TFs * number of CRUs' messages are sent to its lane:
/// missing data are replaced by empty messages. The intervals are always closed in chronological order. Intervals without any data are skipped, i.e. nothing is sent.
///
/// Usage for each received TF: startTF() -> addCRU() for each received CRU -> finishTF()
class IDCIntervalBuffer
{
 public:
  /// function which is called for each CRU without data (output lane, CRU)
  using SendEmpty = std::function<void(unsigned int, unsigned int)>;

  /// position of the received TF
  struct Slot {
    unsigned int buffer{};  ///< index of the buffer
    unsigned int relTF{};   ///< index of the (buffered) TF in the aggregation interval
    unsigned int lane{};    ///< output lane
    long firstTF{};         ///< first TF of the aggregation interval
    bool firstInInterval{}; ///< first data which are received for the aggregation interval
  };

  /// \param crus expected CRUs
  /// \param timeframes number of (buffered) TFs per aggregation interval
  /// \param nTFsBuffer number of TFs which are buffered on the FLPs
  /// \param lanes number of output lanes
  IDCIntervalBuffer(const std::vector<uint32_t>& crus, const unsigned int timeframes, const int nTFsBuffer, const unsigned int lanes) : mTimeFrames{timeframes}, mNTFsBuffer{nTFsBuffer}, mLanes{lanes}, mNTFsDrop{std::max(1, static_cast<int>(timeframes) / 2)}
  {
    for (const auto cru : crus) {
      mCRUs.set(cru);
    }
    for (auto& interval : mIntervals) {
      interval.received.resize(mTimeFrames);
    }
  }

  /// \param firstTF first TF of the first aggregation interval
  void setFirstTF(const long firstTF)
  {
    mIntervals[mOldest].firstTF = firstTF;
    mIntervals[!mOldest].firstTF = firstTF + getNRealTFs();
  }

  /// \param nTFs number of (buffered) TFs after which missing data are considered as lost. For negative values an interval is only closed if it is complete or if data from the interval after the next one are received
  void setNTFsDrop(const int nTFs) { mNTFsDrop = nTFs; }

  /// find the position for the received TF. Older intervals are closed if necessary
  /// \return returns the position or no value if the data can not be used anymore
  std::optional<Slot> startTF(const long tf, const SendEmpty& sendEmpty)
  {
    while (tf > getLastTF(mIntervals[!mOldest])) {
      if ((mIntervals[mOldest].lane < 0) && (mIntervals[!mOldest].lane < 0)) {
        // no open interval: go directly to the interval of the current TF and keep the interval before it for late data
        const long nSkip = (tf - mIntervals[mOldest].firstTF) / getNRealTFs() - 1;
        LOGP(warning, "No data received for {} aggregation intervals (TFs {} to {})", nSkip, mIntervals[mOldest].firstTF, mIntervals[mOldest].firstTF + nSkip * getNRealTFs() - 1);
        setFirstTF(mIntervals[mOldest].firstTF + nSkip * getNRealTFs());
      } else {
        closeOldestInterval(sendEmpty);
      }
    }

    const unsigned int buffer = (tf > getLastTF(mIntervals[mOldest])) ? !mOldest : mOldest;
    auto& interval = mIntervals[buffer];
    if (tf < interval.firstTF) {
      LOGP(warning, "Current TF {} is older than start of the oldest aggregation interval {}. Skipping this TF", tf, interval.firstTF);
      return std::nullopt;
    }

    const unsigned int relTF = (tf - interval.firstTF) / mNTFsBuffer;
    if (interval.received[relTF] == mCRUs) {
      LOGP(warning, "All CRUs for current TF {} (relTF {}, lane {}) already received. Skipping this TF", tf, relTF, interval.lane);
      return std::nullopt;
    }

    const bool firstInInterval = interval.lane < 0;
    if (firstInInterval) {
      interval.lane = mNextLane;
      mNextLane = (mNextLane + 1) % mLanes;
    }
    return Slot{buffer, relTF, static_cast<unsigned int>(interval.lane), interval.firstTF, firstInInterval};
  }

  /// \return returns true if the data of the CRU have to be sent (i.e. the CRU is expected and was not received before)
  bool addCRU(const Slot& slot, const unsigned int cru)
  {
    auto& received = mIntervals[slot.buffer].received[slot.relTF];
    if ((cru >= CRU::MaxCRU) || !mCRUs[cru] || received[cru]) {
      return false;
    }
    received.set(cru);
    return true;
  }

  /// check for lost data and close the intervals which are complete. Has to be called after all CRUs of the TF were added
  void finishTF(const Slot& slot, const SendEmpty& sendEmpty)
  {
    if (mNTFsDrop >= 0) {
      const int relTF = slot.relTF;
      if ((slot.buffer != mOldest) && (relTF >= mNTFsDrop)) {
        closeOldestInterval(sendEmpty);
      }
      sendMissingData(mIntervals[slot.buffer], relTF - mNTFsDrop, sendEmpty);
    }

    while (isComplete(mIntervals[mOldest])) {
      closeOldestInterval(sendEmpty);
    }
  }

  /// \return returns number of received CRUs for given position
  unsigned int getNCRUs(const Slot& slot) const { return mIntervals[slot.buffer].received[slot.relTF].count(); }

 private:
  using CRUMask = std::bitset<CRU::MaxCRU>;

  struct Interval {
    long firstTF{};                  ///< first TF of the interval
    int lane{-1};                    ///< output lane of the interval (-1: no data received so far)
    std::vector<CRUMask> received{}; ///< received CRUs for each (buffered) TF
  };

  const unsigned int mTimeFrames{};     ///< number of (buffered) TFs per aggregation interval
  const int mNTFsBuffer{1};             ///< number of TFs for which the IDCs are buffered on the FLPs
  const unsigned int mLanes{};          ///< number of output lanes
  int mNTFsDrop{};                      ///< number of (buffered) TFs after which missing data are considered as lost
  CRUMask mCRUs{};                      ///< expected CRUs
  std::array<Interval, 2> mIntervals{}; ///< the oldest open interval and the interval after it
  bool mOldest{false};                  ///< index of the oldest open interval
  unsigned int mNextLane{0};            ///< output lane for the next interval with data

  /// \return returns number of TFs per interval without buffering
  long getNRealTFs() const { return static_cast<long>(mTimeFrames) * mNTFsBuffer; }

  long getLastTF(const Interval& interval) const { return interval.firstTF + getNRealTFs() - 1; }

  bool isComplete(const Interval& interval) const
  {
    return std::all_of(interval.received.begin(), interval.received.end(), [this](const auto& received) { return received == mCRUs; });
  }

  /// send empty data for all CRUs which were not received in the TFs before endTF
  void sendMissingData(Interval& interval, const int endTF, const SendEmpty& sendEmpty)
  {
    for (int iTF = 0; iTF < endTF; ++iTF) {
      auto& received = interval.received[iTF];
      if (received == mCRUs) {
        continue;
      }
      LOGP(warning, "CRUs for lane {} rel. TF: {} curr TF {} are missing! Processed {} CRUs out of {}", interval.lane, iTF, interval.firstTF + static_cast<long>(iTF) * mNTFsBuffer + mNTFsBuffer - 1, received.count(), mCRUs.count());
      const CRUMask missing = mCRUs & ~received;
      for (unsigned int cru = 0; cru < CRU::MaxCRU; ++cru) {
        if (missing[cru]) {
          sendEmpty(interval.lane, cru);
        }
      }
      received = mCRUs;
    }
  }

  /// send the missing data of the oldest interval and use its buffer for the interval after the next one
  void closeOldestInterval(const SendEmpty& sendEmpty)
  {
    auto& interval = mIntervals[mOldest];
    if (interval.lane < 0) {
      LOGP(warning, "No data received for aggregation interval [{}, {}]. Skipping it", interval.firstTF, getLastTF(interval));
    } else {
      sendMissingData(interval, mTimeFrames, sendEmpty);
      LOGP(info, "All data for aggregation interval [{}, {}] sent to lane {}", interval.firstTF, getLastTF(interval), interval.lane);
    }

    interval.firstTF = getLastTF(mIntervals[!mOldest]) + 1;
    interval.lane = -1;
    std::fill(interval.received.begin(), interval.received.end(), CRUMask{});
    mOldest = !mOldest;
  }
};

} // namespace o2::tpc

#endif
