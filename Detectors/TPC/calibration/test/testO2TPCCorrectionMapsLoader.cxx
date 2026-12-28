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

/// \file testO2TPCCorrectionMapsLoader.cxx
/// \brief test the scaling of the correction maps, with valid and with missing CTP lumi and TPC scalers

#define BOOST_TEST_MODULE Test TPC CorrectionMapsLoader
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include <memory>
#include <stdexcept>
#include <string>
#include "CommonConstants/LHCConstants.h"
#include "CommonUtils/ConfigurableParam.h"
#include "DataFormatsCTP/LumiInfo.h"
#include "Framework/ConcreteDataMatcher.h"
#include "Framework/Logger.h"
#include "TPCCalibration/CorrectionMapsLoader.h"
#include "TPCReconstruction/TPCFastTransformHelperO2.h"

namespace o2::tpc
{

using MapPtr = std::unique_ptr<o2::gpu::TPCFastTransform>;
const o2::framework::ConcreteDataMatcher MatcherMap("TPC", "CorrMap", 0);
const o2::framework::ConcreteDataMatcher MatcherMapRef("TPC", "CorrMapRef", 0);
const o2::framework::ConcreteDataMatcher MatcherParam("TPC", "CorrMapParam", 0);
constexpr float InvalidScaler = -1.f;
constexpr float Tolerance = 1.e-3f;
constexpr float NotSet = o2::gpu::TPCFastTransform::DEFLUMI; ///< mean value of a map for which it was not set

/// fatal errors end the device: exception, as in the framework. Alarms are counted
struct LoggerSetup {
  LoggerSetup()
  {
    fair::Logger::OnFatal([] { throw std::runtime_error("fatal error"); });
    fair::Logger::AddCustomSink("countAlarms", "alarm", [](const std::string&, const fair::LogMetaData& metadata) { nAlarms += metadata.severity == fair::Severity::alarm; });
  }
  ~LoggerSetup() { fair::Logger::RemoveCustomSink("countAlarms"); }
  static inline int nAlarms = 0;
};
BOOST_GLOBAL_FIXTURE(LoggerSetup);

/// set parameters of TPCCorrMap, and set them back at the end
struct ParamSetup {
  ParamSetup(const std::string& params) { o2::conf::ConfigurableParam::updateFromString(params); }
  ~ParamSetup() { o2::conf::ConfigurableParam::updateFromString("TPCCorrMap.lumiInst=0;TPCCorrMap.lumiMean=0;TPCCorrMap.lumiMeanRef=0;TPCCorrMap.lumiInstFactor=1"); }
};

MapPtr makeMap(float lumi, float idc)
{
  auto map = TPCFastTransformHelperO2::instance()->create(0);
  map->setLumi(lumi);
  map->setIDC(idc);
  return map;
}

o2::ctp::LumiInfo makeLumi(float lumi)
{
  o2::ctp::LumiInfo info;
  info.nHBFCounted = 100000;
  info.counts = lumi * info.nHBFCounted * o2::constants::lhc::LHCOrbitMUS * 1.e-6;
  return info;
}

/// loader with a mean map (lumi 1000, IDC 10) and a reference or derivative map (lumi 500, IDC 5)
struct Setup {
  Setup(LumiScaleType type, LumiScaleMode mode, bool ctpAvailable = true)
  {
    loader.setLumiScaleType(type);
    loader.setLumiScaleMode(mode);
    loader.setLumiCTPAvailable(ctpAvailable);
    loader.accountCCDBInputs(MatcherParam, nullptr);
    loader.accountCCDBInputs(MatcherMap, mean.get());
    loader.accountCCDBInputs(MatcherMapRef, ref.get());
  }
  float getScale(float tpcScaler, const o2::ctp::LumiInfo* lumi)
  {
    loader.updateInstLumi(tpcScaler, lumi);
    return loader.getLumiScale();
  }
  MapPtr mean = makeMap(1000.f, 10.f);
  MapPtr ref = makeMap(500.f, 5.f);
  CorrectionMapsLoader loader;
};

/// scale for which the mean map is used as it is
float getNoScaling(LumiScaleMode mode) { return mode == LumiScaleMode::Linear ? 1.f : 0.f; }

/// all corrections switched off by a negative mean lumi: no alarm that the mean map is used. The first test, since the number of alarms is limited
BOOST_AUTO_TEST_CASE(SwitchedOff_test)
{
  const o2::ctp::LumiInfo empty;
  const auto lumi = makeLumi(1500.f);
  {
    const ParamSetup params("TPCCorrMap.lumiMean=-1");
    CorrectionMapsLoader loader; // the maps are not loaded in this case
    loader.setLumiScaleType(LumiScaleType::CTPLumi);
    loader.setLumiScaleMode(LumiScaleMode::Linear);
    loader.setLumiCTPAvailable(true);
    loader.accountCCDBInputs(MatcherParam, nullptr);
    BOOST_CHECK(loader.getLumiScaleMode() == LumiScaleMode::NoCorrection);
    loader.updateInstLumi(InvalidScaler, &empty);
    BOOST_CHECK_EQUAL(LoggerSetup::nAlarms, 0);
    loader.updateInstLumi(InvalidScaler, &lumi);
    BOOST_CHECK_CLOSE(loader.getInstLumiCTP(), 1500.f, 0.1f); // still published
    BOOST_CHECK(loader.getLumiScaleMode() == LumiScaleMode::NoCorrection);
  }
  Setup s(LumiScaleType::CTPLumi, LumiScaleMode::Linear);
  s.getScale(InvalidScaler, &empty);
  BOOST_CHECK_EQUAL(LoggerSetup::nAlarms, 1);
}

BOOST_AUTO_TEST_CASE(ScalingCTP_test)
{
  const auto lumi = makeLumi(1500.f);
  Setup linear(LumiScaleType::CTPLumi, LumiScaleMode::Linear);
  BOOST_CHECK_CLOSE(linear.getScale(InvalidScaler, &lumi), 1500.f / 1000.f, 0.1f);
  Setup derivative(LumiScaleType::CTPLumi, LumiScaleMode::DerivativeMap);
  BOOST_CHECK_CLOSE(derivative.getScale(InvalidScaler, &lumi), (1500.f - 1000.f) / 500.f, 0.1f);
}

BOOST_AUTO_TEST_CASE(ScalingIDC_test)
{
  const auto lumi = makeLumi(1500.f); // not used for the scaling
  Setup linear(LumiScaleType::TPCScaler, LumiScaleMode::Linear);
  BOOST_CHECK_CLOSE(linear.getScale(12.f, &lumi), 12.f / 10.f, 0.1f);
  Setup derivative(LumiScaleType::TPCScaler, LumiScaleMode::DerivativeMap);
  BOOST_CHECK_CLOSE(derivative.getScale(12.f, &lumi), (12.f - 10.f) / 5.f, 0.1f);
  BOOST_CHECK_CLOSE(derivative.loader.getInstLumiCTP(), 1500.f, 0.1f);
  BOOST_CHECK_CLOSE(derivative.getScale(0.f, &lumi), (0.f - 10.f) / 5.f, 0.1f); // 0 is a valid value
}

/// as long as no CTP lumi was measured the mean map is used, afterwards the last measured value
BOOST_AUTO_TEST_CASE(MissingCTPLumi_test)
{
  const o2::ctp::LumiInfo empty;
  const auto lumi = makeLumi(1500.f);
  const auto noLumi = makeLumi(0.f); // measured: no collisions
  for (const auto mode : {LumiScaleMode::Linear, LumiScaleMode::DerivativeMap}) {
    Setup s(LumiScaleType::CTPLumi, mode);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, nullptr) - getNoScaling(mode), Tolerance);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &empty) - getNoScaling(mode), Tolerance);
    const float scale = s.getScale(InvalidScaler, &lumi);
    BOOST_CHECK_GT(scale, getNoScaling(mode) + 0.1f);
    BOOST_CHECK_EQUAL(s.getScale(InvalidScaler, &empty), scale);
    BOOST_CHECK_EQUAL(s.getScale(InvalidScaler, nullptr), scale);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &noLumi) - (mode == LumiScaleMode::Linear ? 0.f : -2.f), Tolerance);
  }
}

/// TPC scaler not valid: CTP scaling if there is a CTP lumi, otherwise the mean map
BOOST_AUTO_TEST_CASE(MissingTPCScaler_test)
{
  const o2::ctp::LumiInfo empty;
  const auto lumi = makeLumi(1500.f);
  for (const auto mode : {LumiScaleMode::Linear, LumiScaleMode::DerivativeMap}) {
    const float scaleCTP = mode == LumiScaleMode::Linear ? 1.5f : 1.f;
    const float scaleIDC = mode == LumiScaleMode::Linear ? 1.2f : 0.4f;

    // fallback to CTP and back
    Setup s(LumiScaleType::TPCScaler, mode);
    BOOST_CHECK_SMALL(s.getScale(12.f, &lumi) - scaleIDC, Tolerance);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &lumi) - scaleCTP, Tolerance);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, nullptr) - scaleCTP, Tolerance);
    BOOST_CHECK_SMALL(s.getScale(12.f, &lumi) - scaleIDC, Tolerance);

    // CTP lumi not requested, or not measured yet
    Setup notRequested(LumiScaleType::TPCScaler, mode, false);
    BOOST_CHECK_SMALL(notRequested.getScale(12.f, nullptr) - scaleIDC, Tolerance);
    BOOST_CHECK_SMALL(notRequested.getScale(InvalidScaler, nullptr) - getNoScaling(mode), Tolerance);
    BOOST_CHECK_SMALL(notRequested.getScale(12.f, nullptr) - scaleIDC, Tolerance);
    Setup notMeasured(LumiScaleType::TPCScaler, mode);
    BOOST_CHECK_SMALL(notMeasured.getScale(InvalidScaler, &empty) - getNoScaling(mode), Tolerance);

    // CTP lumi set by hand
    const ParamSetup params("TPCCorrMap.lumiInst=750;TPCCorrMap.lumiInstFactor=2");
    Setup fixedLumi(LumiScaleType::TPCScaler, mode, false);
    BOOST_CHECK_SMALL(fixedLumi.getScale(12.f, nullptr) - scaleIDC, Tolerance);
    BOOST_CHECK_SMALL(fixedLumi.getScale(InvalidScaler, nullptr) - scaleCTP, Tolerance);
  }
}

/// the scale must not depend on the map which was used before
BOOST_AUTO_TEST_CASE(NewMap_test)
{
  Setup s(LumiScaleType::TPCScaler, LumiScaleMode::Linear);
  BOOST_CHECK_CLOSE(s.getScale(20.f, nullptr), 2.f, 0.1f);
  auto map = makeMap(2000.f, 20.f);
  s.loader.accountCCDBInputs(MatcherMap, map.get());
  BOOST_CHECK_CLOSE(s.getScale(20.f, nullptr), 1.f, 0.1f);
  auto mapNoIDC = makeMap(2000.f, 0.f);
  s.loader.accountCCDBInputs(MatcherMap, mapNoIDC.get());
  BOOST_CHECK_EQUAL(s.loader.getMeanLumi(), 0.f);
  BOOST_CHECK_EQUAL(s.getScale(20.f, nullptr), 0.f); // no scaling: the mean map is used
}

/// new maps while the fallback from IDC to CTP scaling is active are maps for the IDC scaling, as all others
BOOST_AUTO_TEST_CASE(NewMapDuringFallback_test)
{
  const auto lumi = makeLumi(1500.f);
  for (const auto mode : {LumiScaleMode::Linear, LumiScaleMode::DerivativeMap}) {
    const bool isLinear = mode == LumiScaleMode::Linear;
    Setup s(LumiScaleType::TPCScaler, mode);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &lumi) - (isLinear ? 1.5f : 1.f), Tolerance);

    // without CTP mean: no fallback possible
    auto mapNoCTP = makeMap(NotSet, 20.f);
    BOOST_REQUIRE_NO_THROW(s.loader.accountCCDBInputs(MatcherMap, mapNoCTP.get()));
    BOOST_CHECK_SMALL(s.getScale(12.f, &lumi) - (isLinear ? 12.f / 20.f : (12.f - 20.f) / 5.f), Tolerance);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &lumi) - getNoScaling(mode), Tolerance);

    // with both mean values
    auto map = makeMap(2000.f, 20.f);
    BOOST_REQUIRE_NO_THROW(s.loader.accountCCDBInputs(MatcherMap, map.get()));
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &lumi) - (isLinear ? 1500.f / 2000.f : (1500.f - 2000.f) / 500.f), Tolerance);
    auto ref = makeMap(250.f, 2.5f);
    BOOST_REQUIRE_NO_THROW(s.loader.accountCCDBInputs(MatcherMapRef, ref.get()));
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &lumi) - (isLinear ? 1500.f / 2000.f : (1500.f - 2000.f) / 250.f), Tolerance);
    BOOST_CHECK_SMALL(s.getScale(12.f, &lumi) - (isLinear ? 12.f / 20.f : (12.f - 20.f) / 2.5f), Tolerance);
  }
}

/// mean values set by hand are IDCs for the IDC scaling, also if the fallback is active when a new map arrives
BOOST_AUTO_TEST_CASE(MeanOverrideDuringFallback_test)
{
  const ParamSetup params("TPCCorrMap.lumiMean=8;TPCCorrMap.lumiMeanRef=4");
  const auto lumi = makeLumi(1500.f);
  for (const auto mode : {LumiScaleMode::Linear, LumiScaleMode::DerivativeMap}) {
    const bool isLinear = mode == LumiScaleMode::Linear;
    const float scaleIDC = isLinear ? 12.f / 8.f : (12.f - 8.f) / 4.f;
    Setup s(LumiScaleType::TPCScaler, mode);
    BOOST_CHECK_SMALL(s.getScale(12.f, &lumi) - scaleIDC, Tolerance);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &lumi) - (isLinear ? 1500.f / 1000.f : (1500.f - 1000.f) / 500.f), Tolerance);
    auto map = makeMap(2000.f, 20.f);
    BOOST_REQUIRE_NO_THROW(s.loader.accountCCDBInputs(MatcherMap, map.get()));
    BOOST_CHECK_SMALL(s.getScale(12.f, &lumi) - scaleIDC, Tolerance);
    BOOST_CHECK_SMALL(s.getScale(InvalidScaler, &lumi) - (isLinear ? 1500.f / 2000.f : (1500.f - 2000.f) / 500.f), Tolerance);
    BOOST_CHECK_SMALL(s.getScale(12.f, &lumi) - scaleIDC, Tolerance);
  }
}

/// a map without a valid mean value can not be scaled: it is used as it is, and the next map is not affected
BOOST_AUTO_TEST_CASE(MissingMeanValue_test)
{
  const auto lumi = makeLumi(1500.f);
  for (const auto mode : {LumiScaleMode::Linear, LumiScaleMode::DerivativeMap}) {
    const bool isLinear = mode == LumiScaleMode::Linear;
    auto good = makeMap(1000.f, 10.f);
    for (const float mean : {0.f, -1.f, NotSet}) {
      // IDC scaling, scale 0: the mean map in both modes
      Setup idc(LumiScaleType::TPCScaler, mode);
      auto mapIDC = makeMap(mean == NotSet ? NotSet : 1000.f, mean);
      idc.getScale(12.f, nullptr);
      idc.loader.accountCCDBInputs(MatcherMap, mapIDC.get());
      BOOST_CHECK_SMALL(idc.getScale(12.f, nullptr), Tolerance);
      idc.loader.accountCCDBInputs(MatcherMap, good.get());
      BOOST_CHECK_SMALL(idc.getScale(12.f, nullptr) - (isLinear ? 1.2f : 0.4f), Tolerance);

      // CTP scaling without the check of the mean values, which stops the processing
      Setup ctp(LumiScaleType::CTPLumi, mode);
      ctp.loader.setCheckCTPIDCConsistency(false);
      auto mapCTP = makeMap(mean, 10.f);
      ctp.loader.accountCCDBInputs(MatcherMap, mapCTP.get());
      BOOST_CHECK_SMALL(ctp.getScale(InvalidScaler, &lumi), Tolerance);

      // no fallback to CTP without a mean lumi, and the corrections stay switched on
      Setup fallback(LumiScaleType::TPCScaler, mode);
      auto mapNoCTP = makeMap(mean, 10.f);
      fallback.loader.accountCCDBInputs(MatcherMap, mapNoCTP.get());
      BOOST_CHECK_SMALL(fallback.getScale(InvalidScaler, &lumi) - getNoScaling(mode), Tolerance);
      BOOST_CHECK_SMALL(fallback.getScale(12.f, &lumi) - (isLinear ? 1.2f : 0.4f), Tolerance);
      BOOST_CHECK(fallback.loader.getLumiScaleMode() == mode);
    }
  }
  // the mean value of the derivative map is the normalization
  Setup s(LumiScaleType::TPCScaler, LumiScaleMode::DerivativeMap);
  auto ref = makeMap(500.f, -1.f);
  s.loader.accountCCDBInputs(MatcherMapRef, ref.get());
  BOOST_CHECK_SMALL(s.getScale(12.f, nullptr), Tolerance);
}

} // namespace o2::tpc
