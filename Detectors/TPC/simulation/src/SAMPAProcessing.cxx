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

/// \file SAMPAProcessing.cxx
/// \brief Implementation of the SAMPA response
/// \author Andi Mathis, TU München, andreas.mathis@ph.tum.de

#include "TPCSimulation/SAMPAProcessing.h"
#include "TPCBaseRecSim/CDBInterface.h"
#include "TPCBaseRecSim/CDBTypes.h"
#include "TPCBase/Mapper.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "Framework/Logger.h"

using namespace o2::tpc;

SAMPAProcessing::SAMPAProcessing(TRandom* rng) : mRandomNoiseRing(o2::math_utils::RandomRing<>::RandomType::Gaus, rng)
{
  updateParameters();
}

void SAMPAProcessing::updateParameters(float vdrift)
{
  mGasParam = &(ParameterGas::Instance());
  mDetParam = &(ParameterDetector::Instance());
  mEleParam = &(ParameterElectronics::Instance());
  auto& cdb = CDBInterface::instance();
  mPedestalMap = &(cdb.getPedestals());
  mPedestalMapCRU = &(cdb.getPedestalsCRU());
  mNoiseMap = &(cdb.getNoise());
  mZeroSuppression = &(cdb.getZeroSuppressionThreshold());
  mVDrift = vdrift > 0 ? vdrift : mGasParam->DriftV;
}

float SAMPAProcessing::getPedestalShift(const CalPad& pedestals, const CalPad& pedestalsCRU, const int sector, const GEMstack stack, const CalDet<bool>* deadMap)
{
  constexpr float MaskedPedestal = 1000.f; // bad pads have a pedestal of 1023 in the CRU
  const auto& mapper = Mapper::instance();
  std::vector<float> shift;
  shift.reserve(Mapper::getNumberOfPads(stack));
  for (int pad = 0; pad < Mapper::getPadsInSector(); ++pad) {
    if (CRU(mapper.getCRU(Sector(sector), pad)).gemStack() != stack) {
      continue;
    }
    if (deadMap && deadMap->getValue(sector, pad)) {
      continue;
    }
    const float pedestalCRU = pedestalsCRU.getValue(sector, pad);
    if (pedestalCRU < MaskedPedestal) {
      shift.emplace_back(std::abs(pedestals.getValue(sector, pad) - pedestalCRU));
    }
  }
  if (shift.empty()) {
    return 0.f;
  }
  const auto median = shift.begin() + shift.size() / 2;
  std::nth_element(shift.begin(), median, shift.end());
  return *median;
}

void SAMPAProcessing::checkPedestals(const int sector, const CalDet<bool>* deadMap) const
{
  // the other modes do not subtract the pedestals
  const auto mode = mEleParam->DigiMode;
  if (mode == DigitzationMode::FullMode || mode == DigitzationMode::NoSaturation || mode == DigitzationMode::PropagateADC) {
    return;
  }
  constexpr float MaxShift = 20.f; // good objects: < 1 ADC, empty or doubled ones: > 70 ADC
  for (int stack = 0; stack < GEMSTACKSPERSECTOR; ++stack) {
    const float shift = getPedestalShift(*mPedestalMap, *mPedestalMapCRU, sector, static_cast<GEMstack>(stack), deadMap);
    if (!(shift < MaxShift)) {
      LOGP(fatal, "Pedestals of sector {}, GEM stack {} differ by {:.1f} ADC from the ones subtracted in the CRU, all signals would be shifted. Check the object {} for the time stamp of this simulation",
           sector, stack, shift, CDBTypeMap.at(CDBType::CalPedestalNoise));
    }
  }
}

void SAMPAProcessing::getShapedSignal(float ADCsignal, float driftTime, std::vector<float>& signalArray) const
{
  const float timeBinTime = getTimeBinTime(driftTime);
  const float offset = driftTime - timeBinTime;
  for (float bin = 0; bin < mEleParam->NShapedPoints; bin += Vc::float_v::Size) {
    Vc::float_v binvector;
    for (int i = 0; i < Vc::float_v::Size; ++i) {
      binvector[i] = bin + i;
    }
    Vc::float_v time = timeBinTime + binvector * mEleParam->ZbinWidth;
    Vc::float_v signal = getGamma4(time, Vc::float_v(timeBinTime + offset), Vc::float_v(ADCsignal));
    for (int i = 0; i < Vc::float_v::Size; ++i) {
      signalArray[bin + i] = signal[i];
    }
  }
}
