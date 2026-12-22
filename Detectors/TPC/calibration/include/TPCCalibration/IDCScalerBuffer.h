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

/// \file IDCScalerBuffer.h
/// \brief Buffering of the 1D-IDCs and creation of the TPC scalers in TPCIDCScalerSpec
/// \author Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#ifndef O2_TPCIDCSCALERBUFFER_H
#define O2_TPCIDCSCALERBUFFER_H

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <vector>
#include "CommonConstants/LHCConstants.h"
#include "DataFormatsTPC/Defs.h"
#include "Framework/Logger.h"
#include "TPCCalibration/TPCScaler.h"

namespace o2::tpc
{

/// Buffers the 1D-IDCs of the aggregation intervals, which can be received out of order, and creates TPC scalers which are contiguous in time.
/// If an aggregation interval got lost, the missing values are replaced by the mean of the values before the gap. For very long gaps a new TPC scaler without overlap is started.
class IDCScalerBuffer
{
 public:
  using IDCOneSides = std::array<std::vector<float>, SIDES>;

  /// \param lengthS minimum length of the TPC scalers in seconds
  void setLength(const float lengthS) { mLengthS = lengthS; }

  /// \param maxDelay maximum number of aggregation intervals which can be received after a gap before the missing data are considered as lost
  void setMaxDelay(const int maxDelay) { mMaxDelay = maxDelay; }

  /// add the data of one aggregation interval
  /// \param startTS start time stamp in ms
  /// \param endTS end time stamp in ms
  /// \param idcOne 1D-IDCs scaled with the mean IDC0. Empty in case of no data for this side
  void add(const long startTS, const long endTS, IDCOneSides&& idcOne)
  {
    if (endTS <= mEndTSLast) {
      // e.g. IDCs which were considered as lost, as they were received too late
      LOGP(warning, "Received IDCs from {} to {}, which are already covered by the written TPC scalers (until {}). Not using the IDCs for the TPC scalers", startTS, endTS, mEndTSLast);
      return;
    }
    if (!idcOne[Side::A].empty() && !idcOne[Side::C].empty() && (idcOne[Side::A].size() != idcOne[Side::C].size())) {
      // this should never happen as the number of integration intervals is the same for both sides
      LOGP(error, "Received {} IDCs for A-side and {} IDCs for C-side from {} to {}. Not using them", idcOne[Side::A].size(), idcOne[Side::C].size(), startTS, endTS);
      return;
    }
    if (idcOne[Side::A].empty() && idcOne[Side::C].empty()) {
      LOGP(warning, "No IDCs for both sides from {} to {}", startTS, endTS);
      return;
    }
    mIntervals[startTS] = {endTS, std::move(idcOne)};
  }

  /// create the next TPC scaler if enough data were received
  /// \param endOfStream use all remaining data. Has to be called until false is returned
  /// \param scaler TPC scaler which will be filled
  /// \param validity start and end time stamp in ms for the CCDB
  /// \return returns true if the scaler was filled
  bool createScaler(const bool endOfStream, TPCScaler& scaler, std::pair<long, long>& validity)
  {
    const int nIntervals = getNIntervalsForScaler(endOfStream);
    LOGP(info, "Creating IDC scalers with {} IDC objects", nIntervals);
    if (nIntervals == 0) {
      return false;
    }

    const auto duration = getDuration();
    const long firstTS = mIntervals.begin()->first;
    double startTS = firstTS;
    IDCOneSides values;

    // add internal overlap with the last object
    if (!mOverlap[Side::A].empty()) {
      const long gap = firstTS - mEndTSLast;
      if (gap <= sMaxGap * duration) {
        const int nMissing = isGap(gap) ? getNValues(gap) : 0;
        for (const auto side : {Side::A, Side::C}) {
          values[side] = mOverlap[side];
          values[side].insert(values[side].end(), nMissing, getMean(mOverlap[side]));
        }
        startTS -= (sNOverlap + nMissing) * sIntegrationTimeMS;
      }
    }

    for (int i = 0; i < nIntervals; ++i) {
      const long endTSInterval = mIntervals.begin()->second.endTS;
      auto& idcOne = mIntervals.begin()->second.idcOne;
      fillMissingSide(idcOne, mIntervals.begin()->first);
      std::array<float, SIDES> meanInterval{};
      for (const auto side : {Side::A, Side::C}) {
        meanInterval[side] = getMean(idcOne[side]);
        values[side].insert(values[side].end(), idcOne[side].begin(), idcOne[side].end());
      }
      mIntervals.erase(mIntervals.begin());

      // replace lost data between two aggregation intervals
      const long gap = (i < nIntervals - 1) ? (mIntervals.begin()->first - endTSInterval) : 0;
      if (gap > duration / sGapFraction) {
        for (const auto side : {Side::A, Side::C}) {
          values[side].insert(values[side].end(), getNValues(gap), meanInterval[side]);
        }
      }
    }

    scaler.setStartTimeStampMS(startTS);
    scaler.setIntegrationTimeMS(sIntegrationTimeMS);
    scaler.setScaler(values[Side::A], Side::A);
    scaler.setScaler(values[Side::C], Side::C);

    // no gaps in the validity
    validity.first = (mEndTSLast == 0) ? firstTS : mEndTSLast;
    validity.second = scaler.getEndTimeStampMS(Side::A);

    mEndTSLast = validity.second;
    for (const auto side : {Side::A, Side::C}) {
      const bool enoughValues = values[side].size() > sNOverlap;
      mOverlap[side] = enoughValues ? std::vector<float>(values[side].end() - sNOverlap, values[side].end()) : std::vector<float>{};
    }
    return true;
  }

 private:
  struct Interval {
    long endTS{};         ///< end time stamp in ms
    IDCOneSides idcOne{}; ///< scaled 1D-IDCs
  };

  static constexpr double sIntegrationTimeMS = 12 /*12 orbits integration interval per IDC*/ * o2::constants::lhc::LHCOrbitMUS / 1000; ///< integration time of one value
  static constexpr int sNOverlap = 500;                                                                                                ///< number of values which are stored also in the next object (~500ms)
  static constexpr int sGapFraction = 10;                                                                                              ///< a time difference larger than 1/sGapFraction of the aggregation interval is a gap
  static constexpr int sMaxGap = 10;                                                                                                   ///< maximum length of a gap in units of aggregation intervals which is filled

  float mLengthS{300};                   ///< minimum length of the TPC scalers in seconds
  int mMaxDelay{1};                      ///< maximum number of aggregation intervals which can be received after a gap before the missing data are considered as lost
  std::map<long, Interval> mIntervals{}; ///< buffered data sorted in time
  long mEndTSLast{0};                    ///< end time stamp of the last TPC scaler
  IDCOneSides mOverlap{};                ///< last values of the last TPC scaler
  float mRatioCA{1};                     ///< last measured ratio of the mean values of C- and A-side

  /// \return returns length of the first buffered aggregation interval
  long getDuration() const { return mIntervals.begin()->second.endTS - mIntervals.begin()->first; }

  bool isGap(const long deltaTime) const { return deltaTime > getDuration() / sGapFraction; }

  static int getNValues(const long deltaTime) { return deltaTime / sIntegrationTimeMS + 0.5; }

  static float getMean(const std::vector<float>& values) { return values.empty() ? 0 : std::reduce(values.begin(), values.end()) / static_cast<float>(values.size()); }

  /// \return returns number of aggregation intervals which will be used for the next TPC scaler
  int getNIntervalsForScaler(const bool endOfStream) const
  {
    if (mIntervals.empty()) {
      return 0;
    }

    int nValid = 0;
    int index = 1;
    const auto duration = getDuration();
    for (auto last = mIntervals.begin(), current = std::next(last); current != mIntervals.end(); last = current++, ++index) {
      const long gap = current->first - last->second.endTS;
      if (isGap(gap)) {
        const bool longGap = gap > sMaxGap * duration;
        if (endOfStream && !longGap) {
          continue; // will be filled
        }
        // check if the gap is very large or if more IDCs were received after the gap than expected from the maximum delay of the IDCs (e.g. due to the parallel processing in the factorize lanes)
        // in this case the missing IDCs are probably lost, so just write out the TPC scaler until the gap
        const int nAfterGap = mIntervals.size() - index;
        LOGP(info, "Gap between IDCs of {} ms detected ({} IDCs received after the gap)", gap, nAfterGap);
        return (longGap || (nAfterGap > mMaxDelay)) ? index : nValid;
      }

      if ((current->first - mIntervals.begin()->first) / 1000 >= mLengthS) {
        nValid = index + 1;
      }
    }
    return endOfStream ? mIntervals.size() : nValid;
  }

  /// use the values of the other side in case one side has no data: both sides see the same luminosity. The values are scaled with the last measured ratio between the sides
  void fillMissingSide(IDCOneSides& idcOne, const long startTS)
  {
    auto& idcA = idcOne[Side::A];
    auto& idcC = idcOne[Side::C];
    if (!idcA.empty() && !idcC.empty()) {
      const float ratio = getMean(idcC) / getMean(idcA);
      if (std::isfinite(ratio) && (ratio > 0)) {
        mRatioCA = ratio;
      }
      return;
    }
    LOGP(warning, "No IDCs for {}-side at {}. Using the IDCs of the other side with a C/A ratio of {}", idcA.empty() ? "A" : "C", startTS, mRatioCA);
    auto& missing = idcA.empty() ? idcA : idcC;
    const auto& other = idcA.empty() ? idcC : idcA;
    const float scale = idcA.empty() ? (1 / mRatioCA) : mRatioCA;
    missing.resize(other.size());
    std::transform(other.begin(), other.end(), missing.begin(), [scale](const float val) { return val * scale; });
  }
};

} // namespace o2::tpc

#endif
