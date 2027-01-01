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

/// \file CorrectdEdxOverlapsSpec.h
/// \brief Device which replaces the dE/dx of the TPC tracks by the one corrected for overlapping tracks

#ifndef O2_TPC_CORRECTDEDXOVERLAPSSPEC_H_
#define O2_TPC_CORRECTDEDXOVERLAPSSPEC_H_

#include <vector>
#include "DataFormatsTPC/Defs.h"
#include "Framework/DataProcessorSpec.h"

namespace o2::tpc
{

struct CorrectdEdxOverlapsConfig {
  bool usePadWeights = true;             ///< weight the clusters with the charge resolution of their pad
  std::vector<StackID> excludedStacks{}; ///< GEM stacks which are not used, only with the weights of the pads
  bool keepOriginaldEdx = false;         ///< copy the dE/dx of the tracker to getdEdxAlt(), to compare both
  bool correctIonTail = false;           ///< subtract the ion tails from the charge of the clusters first, if the filter was not active in the CRUs (CorrectClusterIonTail); only for data
  bool useMCTimeGain = false;            ///< time gain of MC
  int deadMapSources = -1;               ///< sources of the dead channel map (SourcesDeadMap), -1: all; as in the tracker
};

/// Input: tracks of the tracker (TPC/TRACKSPREDEDX, option tracks-before-dedx-correction of o2-gpu-reco-workflow), their cluster references, the native clusters and the calibration as in the tracker.
/// Output: all tracks as TPC/TRACKS, same order. Only qTot and the numbers of clusters of getdEdx() are replaced (CorrectdEdxOverlaps, CalculatedEdx without second track fit); qMax, which has no correction for overlaps, the PID and all other values stay.
/// The correction of the ion tail changes only the charges which are used here, the clusters of all other devices stay as they are.
o2::framework::DataProcessorSpec getCorrectdEdxOverlapsSpec(const CorrectdEdxOverlapsConfig& config);

} // namespace o2::tpc

#endif // O2_TPC_CORRECTDEDXOVERLAPSSPEC_H_
