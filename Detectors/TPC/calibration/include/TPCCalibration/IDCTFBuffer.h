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

/// \file IDCTFBuffer.h
/// \brief Buffering of the IDCs of several TFs on the FLPs in TPCFLPIDCSpec
/// \author Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#ifndef O2_TPCIDCTFBUFFER_H
#define O2_TPCIDCTFBUFFER_H

#include <algorithm>
#include <array>
#include <map>
#include <unordered_map>
#include <vector>
#include "Framework/Logger.h"
#include "MemoryResources/MemoryResources.h"
#include "TPCBase/CRU.h"
#include "TPCBase/Mapper.h"

namespace o2::tpc
{

/// Buffers the IDCs of n TFs for each CRU.
/// The buffers have fixed boundaries, which are the same for all FLPs: TF 1 to n, n+1 to 2n, ... Missing IDCs are filled with -1.
/// Lost TFs therefore do not change the position of the other IDCs in the buffer, i.e. the IDCs of all FLPs stay aligned in time.
///
/// Usage for each TF: startTF() -> add() for each CRU -> isComplete() -> getIDCs() for each CRU -> clear()
class IDCTFBuffer
{
 public:
  /// \param nTFs number of TFs which are buffered
  IDCTFBuffer(const int nTFs) : mNTFs{std::max(1, nTFs)} {}

  /// The boundaries of the buffers are fixed. If the last TF of a buffer is lost, the data are sent with the number of a later TF, which is before the end of the next buffer
  /// \param tf number of the TF in which the data were sent
  /// \param nTFs number of TFs which are buffered
  /// \return returns number of the last TF for which the data were buffered
  static long getLastTFSent(const long tf, const int nTFs) { return (nTFs > 1) ? (tf / nTFs) * nTFs : tf; }

  /// start processing of next TF
  /// \param run run number: the buffer is reset if it changes (0: not known)
  /// \return returns true if the buffer still contains data from the last TFs, which have to be sent before adding new data (the last TF of the buffer was not received)
  bool startTF(const long tf, const long run = 0)
  {
    if ((run != 0) && (run != mRun)) {
      if (mRun != 0) {
        reset();
      }
      mRun = run;
    }

    const long lastTF = getLastTFInBuffer(tf);
    mSlot = mNTFs - 1 - (lastTF - tf);
    mTF = tf;

    // TF from an older buffer or from a buffer which was already sent (late or received twice). Without buffering all TFs are sent directly
    if ((mNTFs > 1) && ((lastTF < mLastTF) || (lastTF <= mLastTFSent))) {
      // without run number many old TFs in a row are the only sign that the TF counter started again
      if ((mRun != 0) || (++mNSkipped < mNTFs)) {
        LOGP(warning, "Received TF {} after data until TF {} were sent or dropped. Skipping this TF", tf, std::max(mLastTF - mNTFs, mLastTFSent));
        mSlot = -1;
        return false;
      }
      LOGP(warning, "Received {} old TFs in a row, the TF counter started again. Resetting the buffer", mNSkipped);
      reset();
    }
    mNSkipped = 0;

    if (mLastTF == lastTF) {
      return false;
    }

    bool send = false;
    if (hasData()) {
      // the aggregator uses the number of the current TF to get the position of the data. The old data can only be sent if this TF is before the end of the next buffer
      send = tf < mLastTF + mNTFs;
      if (!send) {
        LOGP(warning, "Received TF {}, but data until TF {} were not sent. Dropping them", tf, mLastTF);
        mIDCs.clear();
      }
    }
    mLastTFNext = lastTF;
    if (!send) {
      mLastTF = lastTF;
    }
    return send;
  }

  /// add IDCs for current TF
  void add(const unsigned int cru, o2::pmr::vector<float>&& idcs)
  {
    if (mSlot < 0) {
      return;
    }

    auto& buffer = mIDCs[cru];
    buffer.resize(mNTFs);
    if (idcs.size() <= buffer[mSlot].size()) {
      return; // no data or already received
    }
    const unsigned int nPads = Mapper::PADSPERREGION[CRU(cru).region()];
    auto& counts = mNIntervals[mTF % sPeriod];
    if (!buffer[mSlot].empty()) {
      --counts[buffer[mSlot].size() / nPads]; // received again with more data
    }
    ++counts[idcs.size() / nPads];
    buffer[mSlot] = std::move(idcs);
  }

  /// \return returns true if the last TF of the buffer was received
  bool isComplete() const { return hasData() && (mTF == mLastTF); }

  bool hasData() const { return !mIDCs.empty(); }

  /// \return returns IDCs of all TFs in the buffer
  o2::pmr::vector<float> getIDCs(const unsigned int cru)
  {
    const auto it = mIDCs.find(cru);
    if (it == mIDCs.end()) {
      return {};
    }

    const unsigned int nPads = Mapper::PADSPERREGION[CRU(cru).region()];
    std::vector<std::size_t> nIDCs(mNTFs);
    std::size_t nTotal = 0;
    int nMissing = 0;
    int nTooLarge = 0;
    for (int slot = 0; slot < mNTFs; ++slot) {
      // the received data can be too small if the last IDCs of a TF were lost, or too large in case of packets with a wrong orbit
      nIDCs[slot] = static_cast<std::size_t>(nPads) * getNIntervals(mLastTF - mNTFs + 1 + slot);
      nTotal += nIDCs[slot];
      nMissing += it->second[slot].empty();
      nTooLarge += it->second[slot].size() > nIDCs[slot];
    }
    if (nTooLarge > 0) {
      LOGP(warning, "{} out of {} TFs until TF {} have more IDCs than expected for CRU {}. Skipping the additional IDCs", nTooLarge, mNTFs, mLastTF, cru);
    }
    if (nMissing > 0) {
      LOGP(warning, "{} out of {} TFs until TF {} are missing for CRU {}", nMissing, mNTFs, mLastTF, cru);
    }

    if (mNTFs == 1) {
      it->second.front().resize(nTotal, -1.f);
      return std::move(it->second.front());
    }

    o2::pmr::vector<float> idcs;
    idcs.reserve(nTotal);
    std::size_t end = 0;
    for (int slot = 0; slot < mNTFs; ++slot) {
      const auto& idcsTF = it->second[slot];
      idcs.insert(idcs.end(), idcsTF.begin(), idcsTF.begin() + std::min(idcsTF.size(), nIDCs[slot]));
      end += nIDCs[slot];
      idcs.resize(end, -1.f);
    }
    return idcs;
  }

  /// clear the buffer after the data were sent
  void clear()
  {
    mIDCs.clear();
    mLastTFSent = mLastTF;
    mLastTF = mLastTFNext;
  }

 private:
  /// The IDCs are integrated over 12 orbits independently of the start of the TF. The number of integration intervals per TF is therefore repeated after three TFs, e.g. 10, 11, 11 for 128 orbits per TF or 2, 3, 3 for 32 orbits per TF
  static constexpr int sPeriod = 3;

  const int mNTFs{1};                                                            ///< number of TFs in the buffer
  long mTF{-1};                                                                  ///< current TF
  int mSlot{};                                                                   ///< position of the current TF in the buffer
  long mLastTF{-1};                                                              ///< last TF of the buffer
  long mLastTFNext{-1};                                                          ///< last TF of the buffer which is used for the current TF
  long mLastTFSent{-1};                                                          ///< last TF of the last buffer which was sent
  long mRun{0};                                                                  ///< current run number (0: not known)
  int mNSkipped{0};                                                              ///< number of old TFs which were skipped in a row
  std::array<std::map<unsigned int, unsigned long>, sPeriod> mNIntervals{};      ///< received numbers of integration intervals per TF and how often they were received
  std::unordered_map<unsigned int, std::vector<o2::pmr::vector<float>>> mIDCs{}; ///< buffered IDCs for each CRU and TF

  /// \return returns last TF of the buffer which contains given TF
  long getLastTFInBuffer(const long tf) const { return ((tf + mNTFs - 1) / mNTFs) * mNTFs; }

  /// \return returns expected number of integration intervals for given TF
  unsigned int getNIntervals(const long tf) const
  {
    const auto nIntervals = getExpected(mNIntervals[((tf % sPeriod) + sPeriod) % sPeriod]);
    if (nIntervals > 0) {
      return nIntervals;
    }
    // use maximum number in case no such TF was received so far. This can only happen for lost TFs directly at the start of the run
    unsigned int nMax = 0;
    for (const auto& counts : mNIntervals) {
      nMax = std::max(nMax, getExpected(counts));
    }
    return nMax;
  }

  /// \return returns the largest number of integration intervals which was received in at least 20% of the TFs. Smaller numbers are TFs with lost data. Larger numbers which are received only rarely are wrong (e.g. packets with a wrong orbit) and must not change the size of all following buffers
  static unsigned int getExpected(const std::map<unsigned int, unsigned long>& counts)
  {
    unsigned long nTFs = 0;
    for (const auto& [nIntervals, count] : counts) {
      nTFs += count;
    }
    for (auto it = counts.rbegin(); it != counts.rend(); ++it) {
      if ((it->second > 0) && (5 * it->second >= nTFs)) {
        return it->first;
      }
    }
    return 0;
  }

  /// forget everything, e.g. at the start of a new run
  void reset()
  {
    if (hasData()) {
      LOGP(warning, "Data until TF {} were not sent. Dropping them", mLastTF);
    }
    mIDCs.clear();
    mLastTF = -1;
    mLastTFNext = -1;
    mLastTFSent = -1;
    mNSkipped = 0;
    mNIntervals = {};
  }
};

} // namespace o2::tpc

#endif
