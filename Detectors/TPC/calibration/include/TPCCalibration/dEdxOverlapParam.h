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

/// \file dEdxOverlapParam.h
/// \brief Constants of the correction of the dE/dx for overlapping tracks (CorrectdEdxOverlaps, CalculatedEdx)

#ifndef ALICEO2_TPC_DEDXOVERLAPPARAM_H_
#define ALICEO2_TPC_DEDXOVERLAPPARAM_H_

#include "CommonUtils/ConfigurableParam.h"
#include "CommonUtils/ConfigurableParamHelper.h"

namespace o2::tpc
{

/// The charge q of a cluster is corrected to q / (1 + a) and its weight in the truncated mean to w / (1 + a)^2, with the charge from others relative to the own charge
///   a = scaleSwallowed * s + scaleNeighbours * n / (1 + saturationNeighbours * n) + scaleFree * f^powerFree
/// s, n: expected charge of the tracks without and with an own cluster in the row, relative to the expected charge of the track; f: charge of the clusters without track, relative to the mean charge of the track.
/// The constants were fitted with minimum ionising pions in Pb-Pb collisions.
struct dEdxOverlapParam : public o2::conf::ConfigurableParamHelper<dEdxOverlapParam> {
  float scaleSwallowed = 0.97f;       ///< tracks without own cluster in the row
  float scaleNeighbours = 0.90f;      ///< tracks with an own cluster
  float saturationNeighbours = 0.56f; ///< the neighbours add less than expected if they have a large charge
  float scaleFree = 1.66f;            ///< clusters without track
  float powerFree = 0.65f;
  float meanMIP = 0.926f;       ///< truncated mean of the corrected charges of minimum ionising pions, in units of their mean charge without overlaps
  float resolutionPad = 0.35f;  ///< resolution of the cluster position [pads], for the weight 1 / (1 + distance^2 / distanceScale) with the distance of the cluster to the track in units of the resolution
  float resolutionTime = 0.40f; ///< same in time [time bins]
  float distanceScale = 8.f;
  float weightSubThreshold = 0.5f; ///< weight of the rows below threshold relative to the mean weight of the clusters in the same GEM stack
  int iterations = 3;              ///< f needs the corrected mean charge of the track

  O2ParamDef(dEdxOverlapParam, "TPCdEdxOverlap");
};

} // namespace o2::tpc

#endif // ALICEO2_TPC_DEDXOVERLAPPARAM_H_
