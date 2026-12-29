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

/// \file GPUdEdx.h
/// \author David Rohr

#ifndef GPUDEDX_H
#define GPUDEDX_H

#include "GPUCommonDef.h"

#include "GPUDef.h"
#include "GPUCommonMath.h"
#include "GPUParam.h"
#include "GPUdEdxInfo.h"
#include "DataFormatsTPC/Defs.h"
#include "CalibdEdxContainer.h"
#include "GPUTPCGeometry.h"
#include "GPUDebugStreamer.h"
#include "GPUDataTypesIO.h"

namespace o2::gpu
{

class GPUdEdx
{
 public:
  // The driver must call clear(), fill clusters row by row outside-in, then run computedEdx() to get the result
  GPUd() void clear();
  GPUd() void fillCluster(float qtot, float qmax, int32_t padRow, uint8_t sector, float trackSnp, float trackTgl, const GPUCalibObjectsConst& calib, float z, float pad, float relTime, bool usePadWeights GPUCA_DEBUG_STREAMER_CHECK(, int32_t iTrk, uint8_t flags));
  GPUd() void fillSubThreshold(int32_t padRow, uint8_t sector, const GPUCalibObjectsConst& calib, bool usePadWeights);
  GPUd() void computedEdx(GPUdEdxInfo& output, const GPUParam& param);

  static GPUglobalconstexpr() size_t MAX_NCL = GPUTPCGeometry::NROWS;

 private:
  struct WeightedCharge {
    GPUCA_PAR_DEDX_STORAGE_TYPE_A charge;
    GPUCA_PAR_DEDX_STORAGE_TYPE_A weight; // weight in the truncated mean, 1 if dEdxUsePadWeights is off
  };

  GPUd() float GetSortTruncMean(WeightedCharge* array, int32_t count, int32_t trunclow, int32_t trunchigh, bool weighted);
  GPUd() void checkSubThresh(int32_t roc);

  WeightedCharge mChargeTot[MAX_NCL]; // No need for default, just some memory
  WeightedCharge mChargeMax[MAX_NCL]; // No need for default, just some memory
  float mSubThreshMinTot = 0.f;
  float mSubThreshMinMax = 0.f;
  float mWeightSum = 0.f; // of the clusters in the current ROC, the rows below threshold get their mean weight
  uint8_t mWeightCount = 0;
  uint8_t mNClsROC[4] = {0};
  uint8_t mNClsROCSubThresh[4] = {0};
  uint8_t mCount = 0;
  uint8_t mLastROC = 255;
  uint8_t mNSubThresh = 0;
};

GPUdi() void GPUdEdx::checkSubThresh(int32_t roc)
{
  if (roc != mLastROC) {
    if (mNSubThresh && mCount + mNSubThresh <= MAX_NCL) {
      const float weight = mWeightCount ? mWeightSum / mWeightCount : 0.f; // without cluster in this ROC the charge is not known: only the truncation of the unweighted mean removes the row
      for (int32_t i = 0; i < mNSubThresh; i++) {
        mChargeTot[mCount] = {(GPUCA_PAR_DEDX_STORAGE_TYPE_A)mSubThreshMinTot, (GPUCA_PAR_DEDX_STORAGE_TYPE_A)weight};
        mChargeMax[mCount++] = {(GPUCA_PAR_DEDX_STORAGE_TYPE_A)mSubThreshMinMax, (GPUCA_PAR_DEDX_STORAGE_TYPE_A)weight};
      }
      mNClsROC[mLastROC] += mNSubThresh;
      mNClsROCSubThresh[mLastROC] += mNSubThresh;
    }
    mNSubThresh = 0;
    mSubThreshMinTot = 1e10f;
    mSubThreshMinMax = 1e10f;
    mWeightSum = 0.f;
    mWeightCount = 0;
  }

  mLastROC = roc;
}

GPUdnii() void GPUdEdx::fillCluster(float qtot, float qmax, int32_t padRow, uint8_t sector, float trackSnp, float trackTgl, const GPUCalibObjectsConst& calib, float z, float pad, float relTime, bool usePadWeights GPUCA_DEBUG_STREAMER_CHECK(, int32_t iTrk, uint8_t flags))
{
  // container containing all the dE/dx corrections
  auto calibContainer = calib.dEdxCalibContainer;
  constexpr GPUTPCGeometry geo;

  const int32_t roc = geo.GetROC(padRow);
  checkSubThresh(roc);
  if (mCount >= MAX_NCL) {
    return;
  }
  GPUCA_DEBUG_STREAMER_CHECK(const float clqTot = qtot; const float clqMax = qmax;)
  const float snp2 = CAMath::Min(trackSnp * trackSnp, constants::MAX_SIN_PHI_LOW);

  // setting maximum for snp for which the calibration object was created
  const float snp = CAMath::Abs(trackSnp);

  // tanTheta local dip angle: z angle - dz/dx (cm/cm)
  const float sec2 = 1.f / (1.f - snp2);
  const float tgl2 = trackTgl * trackTgl;
  const float tanTheta = CAMath::Sqrt(tgl2 * sec2);

  // getting the topology correction
  const uint32_t padPos = CAMath::Min<uint32_t>(GPUTPCGeometry::NPads(padRow) - 1, CAMath::Float2UIntRn(pad)); // position of the pad is shifted half a pad ( pad=3 -> centre position of third pad)
  const float absRelPad = CAMath::Abs(pad - padPos);
  const int32_t region = geo.GetRegion(padRow);
  z = CAMath::Abs(z);
  const float threshold = calibContainer->getZeroSupressionThreshold(sector, padRow, padPos); // TODO: Use the mean zero suppression threshold of all pads in the cluster?
  const bool useFullGainMap = calibContainer->isUsageOfFullGainMap();
  float qTotIn = qtot;
  const float fullGainMapGain = calibContainer->getGain(sector, padRow, padPos);
  if (useFullGainMap) {
    qmax /= fullGainMapGain;
    qtot /= fullGainMapGain;
  } else {
    qTotIn *= fullGainMapGain;
  }

  const float qMaxTopologyCorr = calibContainer->getTopologyCorrection(region, o2::tpc::ChargeType::Max, tanTheta, snp, z, absRelPad, relTime, threshold, qTotIn);
  const float qTotTopologyCorr = calibContainer->getTopologyCorrection(region, o2::tpc::ChargeType::Tot, tanTheta, snp, z, absRelPad, relTime, threshold, qTotIn);
  qmax /= qMaxTopologyCorr;
  qtot /= qTotTopologyCorr;

  tpc::StackID stack{
    sector,
    static_cast<tpc::GEMstack>(roc)};

  const float qMaxResidualCorr = calibContainer->getResidualCorrection(stack, tpc::ChargeType::Max, trackTgl, trackSnp);
  const float qTotResidualCorr = calibContainer->getResidualCorrection(stack, tpc::ChargeType::Tot, trackTgl, trackSnp);
  qmax /= qMaxResidualCorr;
  qtot /= qTotResidualCorr;

  const float residualGainMapGain = calibContainer->getResidualGain(sector, padRow, padPos);
  qmax /= residualGainMapGain;
  qtot /= residualGainMapGain;

  const float weight = usePadWeights ? calibContainer->getPadWeight(sector, padRow, padPos) : 1.f;
  mChargeTot[mCount] = {(GPUCA_PAR_DEDX_STORAGE_TYPE_A)qtot, (GPUCA_PAR_DEDX_STORAGE_TYPE_A)weight};
  mChargeMax[mCount++] = {(GPUCA_PAR_DEDX_STORAGE_TYPE_A)qmax, (GPUCA_PAR_DEDX_STORAGE_TYPE_A)weight};
  mWeightSum += weight;
  mWeightCount++;
  mNClsROC[roc]++;
  if (weight > 0.f) { // the charge of an excluded GEM stack is not used for the rows below threshold either
    mSubThreshMinTot = CAMath::Min(mSubThreshMinTot, qtot);
    mSubThreshMinMax = CAMath::Min(mSubThreshMinMax, qmax);
  }

  GPUCA_DEBUG_STREAMER_CHECK(if (o2::utils::DebugStreamer::checkStream(o2::utils::StreamFlags::streamdEdx)) {
    float padlx = geo.Row2X(padRow);
    float padly = geo.LinearPad2Y(sector, padRow, padPos);
    o2::utils::DebugStreamer::instance()->getStreamer("debug_dedx", "UPDATE") << o2::utils::DebugStreamer::instance()->getUniqueTreeName("tree_dedx").data()
                                                                              << "qTot=" << mChargeTot[mCount - 1].charge
                                                                              << "qMax=" << mChargeMax[mCount - 1].charge
                                                                              << "region=" << region
                                                                              << "padRow=" << padRow
                                                                              << "sector=" << sector
                                                                              << "lx=" << padlx
                                                                              << "ly=" << padly
                                                                              << "tanTheta=" << tanTheta
                                                                              << "trackTgl=" << trackTgl
                                                                              << "sinPhi=" << trackSnp
                                                                              << "z=" << z
                                                                              << "absRelPad=" << absRelPad
                                                                              << "relTime=" << relTime
                                                                              << "threshold=" << threshold
                                                                              << "qTotIn=" << qTotIn
                                                                              << "qMaxTopologyCorr=" << qMaxTopologyCorr
                                                                              << "qTotTopologyCorr=" << qTotTopologyCorr
                                                                              << "qMaxResidualCorr=" << qMaxResidualCorr
                                                                              << "qTotResidualCorr=" << qTotResidualCorr
                                                                              << "residualGainMapGain=" << residualGainMapGain
                                                                              << "fullGainMapGain=" << fullGainMapGain
                                                                              << "padWeight=" << weight
                                                                              << "iTrk=" << iTrk
                                                                              << "flags=" << flags
                                                                              << "clqTot=" << clqTot
                                                                              << "clqMax=" << clqMax
                                                                              << "\n";
  })
}

GPUdi() void GPUdEdx::fillSubThreshold(int32_t padRow, uint8_t sector, const GPUCalibObjectsConst& calib, bool usePadWeights)
{
  if (usePadWeights && !(calib.dEdxCalibContainer->getPadWeight(sector, padRow, GPUTPCGeometry::NPads(padRow) / 2) > 0.f)) { // excluded GEM stack
    return;
  }
  const int32_t roc = GPUTPCGeometry::GetROC(padRow);
  checkSubThresh(roc);
  mNSubThresh++;
}

} // namespace o2::gpu

#endif
