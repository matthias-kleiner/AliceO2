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
/// Diffusion, drift velocity, time bin and shaping time are not set here, they are taken from ParameterGas, ParameterElectronics and the calibration of the drift velocity.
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

  // search for the neighbours
  int maxGap = 4;         ///< largest distance of two clusters of a track with an interpolation between them [rows]
  float windowPad = 5.f;  ///< largest distance of a neighbour to the cluster [pads]
  float windowTime = 6.f; ///< largest distance of a neighbour to the track in time [time bins]
  float maxdEdx = 1000.f; ///< larger dE/dx of a neighbour are cut

  // two tracks are the same particle if one has no cluster next to the other one in more than minRowsSame rows and in more than minFractionSame of the clusters of the other one. In MC 92 % of these pairs are the same particle
  int minRowsSame = 6;
  float minFractionSame = 0.3f;
  float maxDistancePadSame = 1.f;   ///< largest distance to the cluster of the other track in such a row [pads]
  float maxDistanceTimeSame = 1.5f; ///< same in time [time bins]

  // width of the pulse
  float sigmaPadResponse = 0.05f; ///< width of the pad response [cm]. Not measured; 0 or 0.1 cm change the charge per track by less than 0.05 %
  float minSigmaPad = 0.4f;       ///< range of the measured width of the clusters without track [pads]
  float maxSigmaPad = 1.2f;
  float minSigmaTime = 0.5f; ///< same in time [time bins]
  float maxSigmaTime = 1.5f;

  O2ParamDef(dEdxOverlapParam, "TPCdEdxOverlap");
};

} // namespace o2::tpc

#endif // ALICEO2_TPC_DEDXOVERLAPPARAM_H_
