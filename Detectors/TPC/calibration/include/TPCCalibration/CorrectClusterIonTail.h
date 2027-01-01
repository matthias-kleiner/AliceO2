// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file CorrectClusterIonTail.h
/// \brief Ion tails of earlier signals subtracted from the charge of the clusters, for runs in which the filter of the CRUs was not active

#ifndef ALICEO2_TPC_CORRECTCLUSTERIONTAIL_H
#define ALICEO2_TPC_CORRECTCLUSTERIONTAIL_H

#include <array>
#include <cstddef>
#include <vector>
#include "DataFormatsTPC/ClusterNative.h"
#include "DataFormatsTPC/Constants.h"
#include "GPUTPCGeometry.h"

namespace o2::tpc
{

struct FEEConfig;

/// \brief Ion tail filter of the CRUs, applied to the clusters after the data taking
///
/// Every signal leaves a small, slowly falling charge on its pad. The CRUs subtract from the charge of every pad and time bin
///   scaling * fraction * (1 - slope) * S,    S = (S + charge) * slope from time bin to time bin.
/// If this was not done, the digits are gone, but the clusters are known: the charge of every cluster is distributed over its 5 x 5 pads and time bins (Gaussian with the measured widths), the same filter gives the tail in every pad and
/// time bin, and every cluster loses the tail at its place. Where the charge without the tail is below the threshold of the zero suppression the digit would not exist, its charge is lost completely.
///
/// Fraction, slope and threshold of the pads and the scaling which was used in the CRUs are the settings of the front-end electronics of the run. Only the missing part of the scaling is corrected, nothing in a run with active filter.
/// Only for data: simulated clusters have a tail only if it was switched on in the digitisation.
///
/// How to use:
/// CorrectClusterIonTail ionTail;
/// ionTail.setNThreads(8);
/// ionTail.setFEEConfig(feeConfig);                    // for every new object, TPC/Config/RunInfoV2
/// const auto& corrected = ionTail.process(clusters);  // once per timeframe; same clusters in the same order, qTot and qMax are smaller
class CorrectClusterIonTail
{
 public:
  /// \param nThreads number of threads, one sector per task
  void setNThreads(const int nThreads) { mNThreads = nThreads; }

  /// set the constants of the pads and the missing part of the scaling
  void setFEEConfig(const FEEConfig& config);

  /// \return true if the filter was not fully active in at least one pad
  bool isNeeded() const { return mIsNeeded; }

  /// subtract the tails from all clusters of a timeframe. Uses its own threads, only one call at a time per object
  /// \return corrected clusters without MC labels, valid until the next call; the clusters of the input if nothing has to be corrected
  const ClusterNativeAccess& process(const ClusterNativeAccess& clusters);

  /// \return charge (qTot) of all clusters after / before the correction in the last timeframe
  double getRemainingCharge() const { return mRemainingCharge; }

  /// scaling of the filter in the CRUs (itCorr0) in the runs where it was active; the rest up to this value is corrected
  static constexpr float NominalScaling = 0.8f;

 private:
  using Geo = o2::gpu::GPUTPCGeometry;

  struct Pad {
    float amplitude = 0.f; ///< missing scaling * fraction * (1 - slope)
    float slope = 0.f;     ///< decrease of the tail per time bin
    float threshold = 0.f; ///< of the zero suppression [ADC counts]
  };

  /// buffers of a thread
  struct Buffers {
    std::vector<float> charge; ///< of all pads and time bins of a row, replaced by the tail
    std::vector<float> amplitude;
    std::vector<float> slope;
    std::vector<float> memory;
  };

  /// correct the clusters of a pad row
  /// \return charge before and after the correction
  std::array<double, 2> processRow(int sector, int row, ClusterNative* clusters, unsigned int nClusters, Buffers& buffers) const;

  std::array<std::array<std::vector<Pad>, Geo::NROWS>, constants::MAXSECTOR> mPads{};
  std::vector<ClusterNative> mClusters{}; ///< corrected clusters
  ClusterNativeAccess mAccess{};
  double mRemainingCharge = 1.;
  int mNThreads = 1;
  bool mIsNeeded = false;
};

} // namespace o2::tpc

#endif
