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

#include "TPCCalibration/CorrectionMapsLoader.h"
#include "TPCCalibration/CorrMapParam.h"
#include "TPCBaseRecSim/CDBTypes.h"
#include "Framework/Logger.h"
#include "Framework/ProcessingContext.h"
#include "Framework/CCDBParamSpec.h"
#include "Framework/ConfigParamSpec.h"
#include "Framework/ConcreteDataMatcher.h"
#include "Framework/InitContext.h"
#include "Framework/DeviceSpec.h"
#include "DataFormatsCTP/LumiInfo.h"
#include "TTree.h"
#include <algorithm>

using namespace o2::tpc;
using namespace o2::framework;

//________________________________________________________
void CorrectionMapsLoader::extractCCDBInputs(ProcessingContext& pc, float tpcScaler)
{
  pc.inputs().get<o2::tpc::CorrMapParam*>("tpcCorrPar");
  const auto lumiMode = getLumiScaleMode();
  if (lumiMode != LumiScaleMode::NoCorrection && lumiMode != LumiScaleMode::StaticMapOnly) {
    pc.inputs().get<o2::gpu::TPCFastTransform*>("tpcCorrMap");
  }
  if (lumiMode != LumiScaleMode::NoCorrection) {
    pc.inputs().get<o2::gpu::TPCFastTransform*>("tpcCorrMapRef");
  }

  if (mApplySecEdgeFlucCorr) {
    pc.inputs().get<o2::gpu::TPCFastTransform*>("tpcCorrMapSecFluc");
    pc.inputs().get<o2::gpu::TPCFastTransform*>("tpcCorrMapSecFlucLo");
    pc.inputs().get<TTree*>("tpcSecFlucInfo");
  }

  o2::ctp::LumiInfo lumiInfo;
  bool lumiReceived = false;
  if (getLumiCTPAvailable() && mInstCTPLumiOverride <= 0. && pc.inputs().get<gsl::span<char>>("CTPLumi").size() == sizeof(o2::ctp::LumiInfo)) {
    lumiInfo = pc.inputs().get<o2::ctp::LumiInfo>("CTPLumi");
    lumiReceived = true;
  }
  updateInstLumi(tpcScaler, lumiReceived ? &lumiInfo : nullptr);

  reportScaling();
}

//________________________________________________________
void CorrectionMapsLoader::updateInstLumi(float tpcScaler, const o2::ctp::LumiInfo* lumiInfo)
{
  // CTP lumi: updated first, since it is needed to decide if the fallback from IDC to CTP scaling is possible
  if (mInstCTPLumiOverride > 0.) {
    mLumiCTPValid = true; // the value was set when the parameters were received
  } else if (getLumiCTPAvailable()) {
    // an object without counted HBFs is no measurement (e.g. no CTP data received yet): as for a dummy input, keep the lumi of the previous TF
    const bool isMeasured = lumiInfo && ((mLumiCTPSource == 0 ? lumiInfo->nHBFCounted : lumiInfo->nHBFCountedFV0) > 0);
    if (isMeasured) {
      setInstLumiCTP(mInstLumiCTPFactor * (mLumiCTPSource == 0 ? lumiInfo->getLumi() : lumiInfo->getLumiAlt()));
      mLumiCTPValid = true;
    }
  }

  if (getLumiScaleMode() == LumiScaleMode::NoCorrection || getLumiScaleMode() == LumiScaleMode::StaticMapOnly) {
    return; // there is no map to scale
  }

  if (getLumiScaleType() == LumiScaleType::TPCScaler || mIDC2CTPFallbackActive) {
    // check if tpcScaler is valid and CTP fallback is allowed
    if (tpcScaler < 0.f) {
      const bool hasMeanValues = mCorrMap && mCorrMapRef && mCorrMap->isIDCSet() && mCorrMapRef->isIDCSet() && mCorrMapRef->isLumiSet() && areMeanValuesValid(mCorrMap->getLumi(), mCorrMapRef->getLumi());
      if (hasMeanValues && mLumiCTPValid) {
        LOGP(info, "Invalid TPC scaler value {} received for IDC-based scaling! Using CTP fallback", tpcScaler);
        if (!mIDC2CTPFallbackActive) {
          mMeanIDC = getMeanLumi();
          mMeanIDCRef = getMeanLumiRef();
        }
        mIDC2CTPFallbackActive = true;
        setMeanLumi(mCorrMap->getLumi(), false);
        setMeanLumiRef(mCorrMapRef->getLumi());
        setLumiScaleType(LumiScaleType::CTPLumi);
      } else if (mCorrMap) {
        // CTP scaling is not possible, dont do any scaling to avoid applying wrong corrections
        LOGP(warning, "Invalid TPC scaler value {} received for IDC-based scaling! CTP fallback not possible, using the mean map without scaling to avoid applying wrong corrections", tpcScaler);
        disableScalingForTF();
        return;
      }
    } else {
      if (mIDC2CTPFallbackActive) {
        // reset back to normal operation
        LOGP(info, "Valid TPC scaler value {} received, switching back to IDC-based scaling", tpcScaler);
        stopCTPFallback();
      }
      // correct IDC received
      setInstLumi(tpcScaler);
    }
  }

  if (getLumiScaleType() == LumiScaleType::CTPLumi) {
    if (mLumiCTPValid) {
      setInstLumi(getInstLumiCTP());
    } else {
      constexpr int MaxWarnings = 5;
      static int nWarnings = 0;
      if (nWarnings < MaxWarnings) {
        LOGP(alarm, "No valid CTP lumi received yet for the scaling of the correction maps, using the mean map without scaling, warning {} of {}", ++nWarnings, MaxWarnings);
      }
      disableScalingForTF();
    }
  }

  const bool isScaled = getLumiScaleType() == LumiScaleType::CTPLumi || getLumiScaleType() == LumiScaleType::TPCScaler;
  if (isScaled && !areMeanValuesValid(getMeanLumi(), getMeanLumiRef())) {
    constexpr int MaxWarnings = 5;
    static int nWarnings = 0;
    if (nWarnings < MaxWarnings) {
      LOGP(warning, "No valid mean value for the scaling of the correction maps (map: {}, reference map: {}), using the mean map without scaling, warning {} of {}", getMeanLumi(), getMeanLumiRef(), ++nWarnings, MaxWarnings);
    }
    disableScalingForTF();
  }
}

//________________________________________________________
bool CorrectionMapsLoader::areMeanValuesValid(float meanLumi, float meanLumiRef) const
{
  const bool isDerivative = getLumiScaleMode() == LumiScaleMode::DerivativeMap || getLumiScaleMode() == LumiScaleMode::DerivativeMapMC;
  return meanLumi > 0.f && (!isDerivative || meanLumiRef > 0.f);
}

//________________________________________________________
void CorrectionMapsLoader::stopCTPFallback()
{
  if (!mIDC2CTPFallbackActive) {
    return;
  }
  mIDC2CTPFallbackActive = false;
  setLumiScaleType(LumiScaleType::TPCScaler);
  setMeanLumi(mMeanIDC, false);
  setMeanLumiRef(mMeanIDCRef);
}

//________________________________________________________
void CorrectionMapsLoader::requestCCDBInputs(std::vector<InputSpec>& inputs, const CorrectionMapsGloOpts& gloOpts)
{
  LOGP(info, "Requesting CCDB inputs for TPC correction maps with lumiType={} and lumiMode={}", static_cast<int>(gloOpts.lumiType), static_cast<int>(gloOpts.lumiMode));
  if (gloOpts.lumiMode == LumiScaleMode::Linear) {
    addInput(inputs, {"tpcCorrMap", o2::header::gDataOriginTPC, "CorrMap", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalCorrMap), {}, 1)});          // time-dependent
    addInput(inputs, {"tpcCorrMapRef", o2::header::gDataOriginTPC, "CorrMapRef", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalCorrMapRef), {}, 0)}); // load once
  } else if (gloOpts.lumiMode == LumiScaleMode::DerivativeMap) {
    addInput(inputs, {"tpcCorrMap", o2::header::gDataOriginTPC, "CorrMap", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalCorrMap), {}, 1)});            // time-dependent
    addInput(inputs, {"tpcCorrMapRef", o2::header::gDataOriginTPC, "CorrMapRef", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalCorrDerivMap), {}, 1)}); // time-dependent
  } else if (gloOpts.lumiMode == LumiScaleMode::DerivativeMapMC) {
    // for MC corrections
    addInput(inputs, {"tpcCorrMap", "TPC", "CorrMap", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalCorrMapMC), {}, 1)});            // time-dependent
    addInput(inputs, {"tpcCorrMapRef", "TPC", "CorrMapRef", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalCorrDerivMapMC), {}, 1)}); // time-dependent
  } else if (gloOpts.lumiMode == LumiScaleMode::NoCorrection) {
    // no correction maps needed — a dummy map is created at runtime
  } else if (gloOpts.lumiMode == LumiScaleMode::StaticMapOnly) {
    addInput(inputs, {"tpcCorrMapRef", "TPC", "CorrMapRef", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalCorrMapRef), {}, 0)}); // load once
  } else {
    LOG(fatal) << "Correction mode unknown! Choose either 0 (default) or 1 (derivative map) for flag corrmap-lumi-mode.";
  }

  // load sector edge fluctuation correction only for data
  if (gloOpts.enableSecEdgeFlucCorrection) {
    addInput(inputs, {"tpcCorrMapSecFluc", o2::header::gDataOriginTPC, "CorrMapSecFluc", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalSecEdgeCorrection), {}, 1)});    // time-dependent
    addInput(inputs, {"tpcCorrMapSecFlucLo", o2::header::gDataOriginTPC, "CorrMapSecFlucLo", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalSecEdgeCorrLower), {}, 1)}); // time-dependent
    addInput(inputs, {"tpcSecFlucInfo", o2::header::gDataOriginTPC, "InfoMapSecFluc", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CalSecEdgeInfo), {}, 1)});             // time-dependent
  }

  if (gloOpts.requestCTPLumi) {
    addInput(inputs, {"CTPLumi", "CTP", "LUMI", 0, Lifetime::Timeframe});
  }

  addInput(inputs, {"tpcCorrPar", o2::header::gDataOriginTPC, "CorrMapParam", 0, Lifetime::Condition, ccdbParamSpec(CDBTypeMap.at(CDBType::CorrMapParam), {}, 0)}); // load once
}

//________________________________________________________
void CorrectionMapsLoader::addInput(std::vector<InputSpec>& inputs, InputSpec&& isp)
{
  if (std::find(inputs.begin(), inputs.end(), isp) == inputs.end()) {
    inputs.emplace_back(isp);
  }
}

//________________________________________________________
void CorrectionMapsLoader::addOption(std::vector<ConfigParamSpec>& options, ConfigParamSpec&& osp)
{
  if (std::find(options.begin(), options.end(), osp) == options.end()) {
    options.emplace_back(osp);
  }
}

//________________________________________________________
bool CorrectionMapsLoader::accountCCDBInputs(const ConcreteDataMatcher& matcher, void* obj)
{
  if (matcher == ConcreteDataMatcher(o2::header::gDataOriginTPC, "CorrMap", 0)) {
    stopCTPFallback(); // new maps are treated with the requested scaling type, the fallback is decided again for this TF
    setCorrMap((o2::gpu::TPCFastTransform*)obj);
    mCorrMap->rectifyAfterReadingFromFile();
    mCorrMap->setCTP2IDCFallBackThreshold(o2::tpc::CorrMapParam::Instance().CTP2IDCFallBackThreshold);
    if (getMeanLumiOverride() != 0) {
      if (getLumiScaleType() == LumiScaleType::CTPLumi) {
        mCorrMap->setLumi(getMeanLumiOverride());
        LOGP(info, "CorrMap mean lumi rate is overridden to {}", mCorrMap->getLumi());
      } else if (getLumiScaleType() == LumiScaleType::TPCScaler) {
        mCorrMap->setIDC(getMeanLumiOverride());
        LOGP(info, "CorrMap mean IDC rate is overridden to {}", mCorrMap->getIDC());
      }
    }
    float mapMeanRate = 0;
    if (getLumiScaleType() == LumiScaleType::CTPLumi) {
      mapMeanRate = mCorrMap->getLumi();
    } else if (getLumiScaleType() == LumiScaleType::TPCScaler) {
      mapMeanRate = mCorrMap->getIDC();
    }
    if (mCheckCTPIDCConsistency) {
      checkMeanScaleConsistency(mapMeanRate, mCorrMap->getCTP2IDCFallBackThreshold());
    }
    if (getMeanLumiOverride() == 0) {
      // 0 if the map has no valid mean value: never keep the one of the previous map, and a negative value would switch off all corrections
      setMeanLumi(std::max(mapMeanRate, 0.f), false);
    }
    LOGP(debug, "MeanLumiOverride={} MeanLumiMap={} -> meanLumi = {}", getMeanLumiOverride(), mapMeanRate, getMeanLumi());
    setUpdatedMap();
    return true;
  }
  if (matcher == ConcreteDataMatcher(o2::header::gDataOriginTPC, "CorrMapRef", 0)) {
    stopCTPFallback();
    setCorrMapRef((o2::gpu::TPCFastTransform*)obj);
    mCorrMapRef->rectifyAfterReadingFromFile();
    mCorrMapRef->setCTP2IDCFallBackThreshold(o2::tpc::CorrMapParam::Instance().CTP2IDCFallBackThreshold);
    if (getMeanLumiRefOverride() != 0) {
      if (getLumiScaleType() == LumiScaleType::CTPLumi) {
        mCorrMapRef->setLumi(getMeanLumiRefOverride());
        LOGP(info, "CorrMapRef mean lumi rate is overridden to {}", mCorrMapRef->getLumi());
      } else if (getLumiScaleType() == LumiScaleType::TPCScaler) {
        mCorrMapRef->setIDC(getMeanLumiRefOverride());
        LOGP(info, "CorrMapRef mean IDC rate is overridden to {}", mCorrMapRef->getIDC());
      }
    }
    float mapRefMeanRate = 0;
    if (getLumiScaleType() == LumiScaleType::CTPLumi) {
      mapRefMeanRate = mCorrMapRef->getLumi();
    } else if (getLumiScaleType() == LumiScaleType::TPCScaler) {
      mapRefMeanRate = mCorrMapRef->getIDC();
    }
    if (mCheckCTPIDCConsistency) {
      checkMeanScaleConsistency(mapRefMeanRate, mCorrMapRef->getCTP2IDCFallBackThreshold());
    }
    if (getMeanLumiRefOverride() == 0) {
      setMeanLumiRef(mapRefMeanRate);
    }
    LOGP(debug, "MeanLumiRefOverride={} MeanLumiMap={} -> meanLumi = {}", getMeanLumiRefOverride(), mapRefMeanRate, getMeanLumiRef());
    setUpdatedMapRef();
    return true;
  }
  if (matcher == ConcreteDataMatcher(o2::header::gDataOriginTPC, "CorrMapParam", 0)) {
    stopCTPFallback();
    const auto& par = o2::tpc::CorrMapParam::Instance();
    mMeanLumiOverride = par.lumiMean; // negative value switches off corrections !!!
    mMeanLumiRefOverride = par.lumiMeanRef;
    mInstCTPLumiOverride = par.lumiInst;
    mInstLumiCTPFactor = par.lumiInstFactor;
    mLumiCTPSource = par.ctpLumiSource;

    if (mMeanLumiOverride != 0.) {
      setMeanLumi(mMeanLumiOverride, false);
    }
    if (mMeanLumiRefOverride != 0.) {
      setMeanLumiRef(mMeanLumiRefOverride);
    }
    if (mInstCTPLumiOverride != 0.) {
      setInstLumiCTP(mInstCTPLumiOverride * mInstLumiCTPFactor);
      if (getLumiScaleType() == LumiScaleType::CTPLumi) {
        setInstLumi(getInstLumiCTP(), false);
      }
    }
    setUpdatedLumi();
    int scaleType = static_cast<int>(getLumiScaleType());
    const std::array<std::string, 3> lumiS{"OFF", "CTP", "TPC scaler"};
    if (scaleType >= lumiS.size()) {
      LOGP(fatal, "Wrong corrmap-lumi-mode provided!");
    }

    LOGP(info, "TPC correction map params updated: SP corrections: {} (corr.map scaling type={}, override values: lumiMean={} lumiRefMean={} lumiScaleMode={}), CTP Lumi: source={} lumiInstOverride={} , LumiInst scale={} ",
         canUseCorrections() ? "ON" : "OFF",
         lumiS[scaleType], mMeanLumiOverride, mMeanLumiRefOverride, static_cast<int>(getLumiScaleMode()), mLumiCTPSource, mInstCTPLumiOverride, mInstLumiCTPFactor);
  }
  if (matcher == ConcreteDataMatcher(o2::header::gDataOriginTPC, "CorrMapSecFluc", 0)) {
    setCorrMapSecEdgeFluc((o2::gpu::TPCFastTransform*)obj);
    mCorrMapSecEdgeFluc->rectifyAfterReadingFromFile();
    setUpdatedMapSecEdgeFluc();
    return true;
  }
  if (matcher == ConcreteDataMatcher(o2::header::gDataOriginTPC, "CorrMapSecFlucLo", 0)) {
    setCorrMapSecEdgeFlucLower((o2::gpu::TPCFastTransform*)obj);
    mCorrMapSecEdgeFlucLower->rectifyAfterReadingFromFile();
    setUpdatedMapSecEdgeFlucLower();
    return true;
  }
  if (matcher == ConcreteDataMatcher(o2::header::gDataOriginTPC, "InfoMapSecFluc", 0)) {
    LOGP(info, "Updating TPC sector edge fluctuation info");
    mSecEdgeFlucInfo.setFromTree(*((TTree*)obj));
    LOGP(info, "Loaded sector edge fluctuation information with {} intervals for {} runs", mSecEdgeFlucInfo.size(), mSecEdgeFlucInfo.getNRuns());
    return true;
  }
  return false;
}

//________________________________________________________
void CorrectionMapsLoader::init(o2::framework::InitContext& ic, bool idcsAvailable)
{
  if (getLumiScaleMode() == LumiScaleMode::Unset) {
    LOGP(fatal, "TPC correction lumi scaling mode is not set");
  }
  const auto& inputRouts = ic.services().get<const o2::framework::DeviceSpec>().inputs;
  bool foundCTP = false;
  for (const auto& route : inputRouts) {
    if (route.matcher == InputSpec{"CTPLumi", "CTP", "LUMI", 0, Lifetime::Timeframe}) {
      foundCTP = true;
    }
  }
  setLumiCTPAvailable(foundCTP);
  if ((getLumiScaleType() == LumiScaleType::CTPLumi && !foundCTP) || (getLumiScaleType() == LumiScaleType::TPCScaler && !idcsAvailable)) {
    LOGP(fatal, "Lumi scaling source {}({}) is not available for TPC correction", static_cast<int>(getLumiScaleType()), getLumiScaleType() == LumiScaleType::CTPLumi ? "CTP" : "TPCScaler");
  }
}

void CorrectionMapsLoader::checkMeanScaleConsistency(float meanLumi, float threshold) const
{
  if (getLumiScaleType() == LumiScaleType::CTPLumi) {
    if (meanLumi < threshold) {
      LOGP(fatal, "CTP Lumi scaling source is requested, but the map mean scale {} is below the threshold {}", meanLumi, threshold);
    }
  } else if (getLumiScaleType() == LumiScaleType::TPCScaler) {
    if (meanLumi > threshold) {
      LOGP(fatal, "IDC scaling source is requested, but the map mean scale {} is above the threshold {}", meanLumi, threshold);
    }
  }
}
