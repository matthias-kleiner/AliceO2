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

/// \file GPUdEdx.cxx
/// \author David Rohr

#include "GPUdEdx.h"
#include "GPUdEdxInfo.h"
#include "GPUCommonAlgorithm.h"
#include "GPUParam.h"
#include "GPUGetConstexpr.h"

using namespace o2::gpu;

static_assert(GPUdEdx::MAX_NCL <= 255); // Must fit in mNClsROC (uint8_t)!

#ifndef GPUCA_GPUCODE_DEVICE
GPUd() void GPUdEdx::clear()
{
  new (this) GPUdEdx;
}
#endif

GPUd() void GPUdEdx::computedEdx(GPUdEdxInfo& GPUrestrict() output, const GPUParam& GPUrestrict() param)
{
  checkSubThresh(255);
  const int32_t truncLow = param.rec.tpc.dEdxTruncLow;
  const int32_t truncHigh = param.rec.tpc.dEdxTruncHigh;
  const bool weighted = GPUCA_GET_CONSTEXPR(param.rec.tpc, dEdxUsePadWeights);
  const int32_t countIROC = mNClsROC[0];
  const int32_t countOROC1 = mNClsROC[1];
  const int32_t countOROC2 = mNClsROC[2];
  const int32_t countOROC3 = mNClsROC[3];
  output.dEdxTotIROC = GetSortTruncMean(mChargeTot + countOROC3 + countOROC2 + countOROC1, countIROC, truncLow, truncHigh, weighted);
  output.dEdxTotOROC1 = GetSortTruncMean(mChargeTot + countOROC3 + countOROC2, countOROC1, truncLow, truncHigh, weighted);
  output.dEdxTotOROC2 = GetSortTruncMean(mChargeTot + countOROC3, countOROC2, truncLow, truncHigh, weighted);
  output.dEdxTotOROC3 = GetSortTruncMean(mChargeTot, countOROC3, truncLow, truncHigh, weighted);
  output.dEdxTotTPC = GetSortTruncMean(mChargeTot, mCount, truncLow, truncHigh, weighted);
  output.dEdxMaxIROC = GetSortTruncMean(mChargeMax + countOROC3 + countOROC2 + countOROC1, countIROC, truncLow, truncHigh, weighted);
  output.dEdxMaxOROC1 = GetSortTruncMean(mChargeMax + countOROC3 + countOROC2, countOROC1, truncLow, truncHigh, weighted);
  output.dEdxMaxOROC2 = GetSortTruncMean(mChargeMax + countOROC3, countOROC2, truncLow, truncHigh, weighted);
  output.dEdxMaxOROC3 = GetSortTruncMean(mChargeMax, countOROC3, truncLow, truncHigh, weighted);
  output.dEdxMaxTPC = GetSortTruncMean(mChargeMax, mCount, truncLow, truncHigh, weighted);
  output.NHitsIROC = countIROC - mNClsROCSubThresh[0];
  output.NHitsSubThresholdIROC = countIROC;
  output.NHitsOROC1 = countOROC1 - mNClsROCSubThresh[1];
  output.NHitsSubThresholdOROC1 = countOROC1;
  output.NHitsOROC2 = countOROC2 - mNClsROCSubThresh[2];
  output.NHitsSubThresholdOROC2 = countOROC2;
  output.NHitsOROC3 = countOROC3 - mNClsROCSubThresh[3];
  output.NHitsSubThresholdOROC3 = countOROC3;
}

GPUd() float GPUdEdx::GetSortTruncMean(WeightedCharge* GPUrestrict() array, int32_t count, int32_t trunclow, int32_t trunchigh, bool weighted)
{
  const int32_t first = count * trunclow / 128;
  const int32_t last = count * trunchigh / 128;
  if (first >= last) {
    return (0.f);
  }
  CAAlgo::sort(array, array + count, [](const WeightedCharge& a, const WeightedCharge& b) { return a.charge < b.charge; });
  float mean = 0;
  if (!weighted) {
    for (int32_t i = first; i < last; i++) {
      mean += (float)array[i].charge;
    }
    return (mean / (last - first));
  }

  // The truncation cuts at the given fractions of the sum of the weights, a cluster at the edge counts with the part of its weight which is inside
  float sum = 0;
  for (int32_t i = 0; i < count; i++) {
    sum += (float)array[i].weight;
  }
  if (sum <= 0.f) {
    return (0.f);
  }
  const float low = sum * trunclow / 128;
  const float high = sum * trunchigh / 128;
  float lower = 0;
  for (int32_t i = 0; i < count && lower < high; i++) {
    const float upper = lower + (float)array[i].weight;
    const float weight = CAMath::Min(upper, high) - CAMath::Max(lower, low);
    if (weight > 0.f) {
      mean += weight * (float)array[i].charge;
    }
    lower = upper;
  }
  return (mean / (high - low));
}
