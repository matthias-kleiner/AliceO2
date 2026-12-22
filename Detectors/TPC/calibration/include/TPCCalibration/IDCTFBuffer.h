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

  /// start processing of next TF
  /// \return returns true if the buffer still contains data from the last TFs, which have to be sent before adding new data (the last TF of the buffer was not received)
  bool startTF(const long tf)
  {
    const long lastTF = getLastTFInBuffer(tf);
    mSlot = mNTFs - 1 - (lastTF - tf);
    mTF = tf;
    if (mLastTF == lastTF) {
      return false;
    }

    if (hasData() && (lastTF == mLastTF - mNTFs)) {
      LOGP(warning, "Received TF {} after data from TFs > {}. Skipping this TF", tf, lastTF);
      mSlot = -1;
      return false;
    }

    bool send = false;
    if (hasData()) {
      // the aggregator uses the number of the current TF to get the position of the data. The old data can only be sent if this TF is before the end of the next buffer
      // For smaller TFs the counter was reset, e.g. in case of a new run
      send = (tf > mLastTF) && (tf < mLastTF + mNTFs);
      if (!send) {
        LOGP(warning, "Received TF {}, but data until TF {} were not sent. Dropping them", tf, mLastTF);
        clear();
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

    auto& nIntervals = mNIntervals[mTF % sPeriod];
    nIntervals = std::max(nIntervals, static_cast<unsigned int>(idcs.size() / Mapper::PADSPERREGION[CRU(cru).region()]));

    auto& buffer = mIDCs[cru];
    buffer.resize(mNTFs);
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
    for (int slot = 0; slot < mNTFs; ++slot) {
      // the received data can be too small if the last IDCs of a TF were lost
      nIDCs[slot] = std::max<std::size_t>(it->second[slot].size(), nPads * getNIntervals(mLastTF - mNTFs + 1 + slot));
      nTotal += nIDCs[slot];
      nMissing += it->second[slot].empty();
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
      idcs.insert(idcs.end(), idcsTF.begin(), idcsTF.end());
      end += nIDCs[slot];
      idcs.resize(end, -1.f);
    }
    return idcs;
  }

  /// clear the buffer after the data were sent
  void clear()
  {
    mIDCs.clear();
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
  std::array<unsigned int, sPeriod> mNIntervals{};                               ///< number of integration intervals per TF
  std::unordered_map<unsigned int, std::vector<o2::pmr::vector<float>>> mIDCs{}; ///< buffered IDCs for each CRU and TF

  /// \return returns last TF of the buffer which contains given TF
  long getLastTFInBuffer(const long tf) const { return ((tf + mNTFs - 1) / mNTFs) * mNTFs; }

  /// \return returns expected number of integration intervals for given TF
  unsigned int getNIntervals(const long tf) const
  {
    const auto nIntervals = mNIntervals[((tf % sPeriod) + sPeriod) % sPeriod];
    // use maximum number in case no such TF was received so far. This can only happen for lost TFs directly at the start of the run
    return (nIntervals > 0) ? nIntervals : *std::max_element(mNIntervals.begin(), mNIntervals.end());
  }
};

} // namespace o2::tpc

#endif
