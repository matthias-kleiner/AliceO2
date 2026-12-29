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

/// \file testO2TPCCalculatedEdxWeights.cxx
/// \brief Weights of the pads: map of the weights, and dE/dx of a track with an excluded GEM stack, in CalculatedEdx and in GPUdEdx

#define BOOST_TEST_MODULE Test TPC CalculatedEdxWeights
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/property_tree/ptree.hpp>
#include <boost/test/unit_test.hpp>

#include <filesystem>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>
#include <unistd.h>
#include "TFile.h"
#include "GPUO2ExternalUser.h"
#include "CalibdEdxContainer.h"
#include "CommonUtils/ConfigurableParam.h"
#include "DataFormatsTPC/ClusterNative.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "GPUParam.h"
#include "GPUTPCGeometry.h"
#include "GPUdEdx.h"
#include "MathUtils/Utils.h"
#include "TPCBase/CalDet.h"
#include "TPCBase/Utils.h"
#include "TPCCalibration/CalculatedEdx.h"
#include "TPCCalibration/dEdxOverlapParam.h"
#include "TPCFastTransformPOD.h"
#include "TPCReconstruction/TPCFastTransformHelperO2.h"

namespace o2::tpc
{

using Geo = o2::gpu::GPUTPCGeometry;
using Maps = std::unordered_map<std::string, CalDet<float>>;

/// width and residual gain of all pads are 1
Maps getMaps()
{
  Maps maps;
  for (const std::string name : {"SigmaMap", "GainMap"}) {
    CalDet<float> map(name);
    map += 1.f;
    maps[name] = map;
  }
  return maps;
}

int getGlobalPad(const int row, const int pad)
{
  int globalPad = pad;
  for (int i = 0; i < row; ++i) {
    globalPad += Geo::NPads(i);
  }
  return globalPad;
}

BOOST_AUTO_TEST_CASE(MapOfWeights)
{
  constexpr int Row = 10;
  constexpr float Tolerance = 0.1f; // [%], the weights are stored with 16 bits
  const float length = Geo::PadHeight(Row) / Geo::PadHeight(Geo::NROWS - 1);
  auto maps = getMaps();
  auto& sigma = maps["SigmaMap"];
  auto& gain = maps["GainMap"];
  sigma.setValue(0, getGlobalPad(Row, 20), 2.f);
  sigma.setValue(0, getGlobalPad(Row, 21), 0.f);
  sigma.setValue(0, getGlobalPad(Row, 22), std::numeric_limits<float>::infinity());
  sigma.setValue(0, getGlobalPad(Row, 23), std::numeric_limits<float>::quiet_NaN());
  gain.setValue(0, getGlobalPad(Row, 24), std::numeric_limits<float>::infinity());
  auto calib = std::make_unique<CalibdEdxContainer>();
  BOOST_CHECK_EQUAL(calib->getPadWeight(0, Row, 30), 1.f); // nothing set
  calib->setPadWeights(&sigma, &gain, {{1, GEMstack::IROCgem}});
  BOOST_CHECK_CLOSE(calib->getPadWeight(0, Row, 30), 1.f, Tolerance);
  BOOST_CHECK_CLOSE(calib->getPadWeight(0, Row, 20), 0.25f, Tolerance);
  for (int pad = 21; pad < 25; ++pad) { // width not known
    BOOST_CHECK_CLOSE(calib->getPadWeight(0, Row, pad), length, Tolerance);
  }
  BOOST_CHECK_EQUAL(calib->getPadWeight(1, Row, 30), 0.f);
  for (const bool hasSigma : {false, true}) { // one map or both missing
    calib->setPadWeights(hasSigma ? &sigma : nullptr, nullptr);
    BOOST_CHECK_CLOSE(calib->getPadWeight(0, Row, 30), length, Tolerance);
    BOOST_CHECK_CLOSE(calib->getPadWeight(1, Row, 30), length, Tolerance);
  }
}

/// dE/dx of a track from the IROC of sector 0 to the excluded IROC of sector 1, with a row without cluster in sector 0
/// \param useOverlaps with the correction for overlapping tracks, but without overlaps
/// \param isGapTaken another cluster is in the row without cluster
/// \param MissingRow row without cluster, from 30 on downwards in the excluded GEM stack, -1: none
dEdxInfo getdEdx(CalculatedEdx& calc, const int chargeExcluded, const bool useOverlaps = false, const bool isGapTaken = false, const int MissingRow = 35)
{
  constexpr int FirstRow = 40;
  constexpr int Boundary = 30;
  constexpr int LastRow = 25;
  constexpr int Charge = 100;
  std::vector<ClusterNative> clusters;
  ClInfoVec infos;
  for (int row = FirstRow; row >= LastRow; --row) {
    if (row == MissingRow) {
      continue;
    }
    const int sector = row > Boundary ? 0 : 1;
    ClusterNative cluster;
    cluster.setPad(0.5f * Geo::NPads(row));
    cluster.setTimeFlags(1000.f, 0);
    cluster.setSigmaPad(0.5f);
    cluster.setSigmaTime(0.7f);
    cluster.qTotPacked = sector == 0 ? Charge : chargeExcluded;
    cluster.qMax = cluster.qTotPacked / 2;
    clusters.push_back(cluster);
    infos.push_back({static_cast<unsigned char>(sector), static_cast<unsigned char>(row), false});
  }
  TrackTPC track;
  static_cast<o2::track::TrackParCov&>(track) = o2::track::TrackParCov(Geo::Row2X(FirstRow), o2::math_utils::detail::sector2Angle<float>(0), {0.f, 50.f, 0.f, 0.3f, 0.1f}, {1e-2f, 0, 1e-2f, 0, 0, 1e-4f, 0, 0, 0, 1e-4f, 0, 0, 0, 0, 1e-2f});
  dEdxSettings settings;
  settings.correctionMask = CorrectionFlags::PadWeights;
  settings.clusterMask = ClusterFlags::None;
  std::vector<dEdxInfo> output;
  AverageOccupancy occupancy;
  std::vector<ClusterOverlap> overlaps;
  if (useOverlaps) {
    settings.correctionMask = settings.correctionMask | CorrectionFlags::Overlaps;
    overlaps.resize(clusters.size());
    overlaps[FirstRow - MissingRow].isGapTaken = isGapTaken;
  }
  calc.calculatedEdxMultipleSettings(track, clusters, infos, output, occupancy, {settings}, nullptr, overlaps);
  return output[0];
}

BOOST_AUTO_TEST_CASE(ExcludedStackAndRowBelowThreshold)
{
  const auto maps = getMaps();
  const auto file = std::filesystem::temp_directory_path() / ("testO2TPCCalculatedEdxWeights_" + std::to_string(getpid()) + ".root");
  {
    TFile f(file.c_str(), "RECREATE");
    f.WriteObjectAny(&maps, "std::unordered_map<std::string, o2::tpc::CalDet<float>>", "ccdb_object");
  }
  auto calc = std::make_unique<CalculatedEdx>();
  calc->setPropagateParams(true);
  calc->setLoadPadWeights(true, {{1, GEMstack::IROCgem}});
  calc->setGainMapResidualFromFile(file.parent_path().c_str(), ("/" + file.filename().string()).c_str(), "ccdb_object");
  std::filesystem::remove(file);

  const auto same = getdEdx(*calc, 100);
  BOOST_CHECK_EQUAL(same.NHitsIROC, 15);
  BOOST_CHECK_EQUAL(same.NHitsSubThresholdIROC, 16);
  BOOST_CHECK_GT(same.dEdxTotTPC, 0.f);
  // the row without cluster is only filled if there is no other cluster
  BOOST_CHECK_EQUAL(getdEdx(*calc, 100, true, false).NHitsSubThresholdIROC, 16);
  BOOST_CHECK_EQUAL(getdEdx(*calc, 100, true, true).NHitsSubThresholdIROC, 15);
  // a row without cluster in the excluded GEM stack is not filled
  const auto noGap = getdEdx(*calc, 100, false, false, -1);
  for (const bool useOverlaps : {false, true}) {
    const auto gapExcluded = getdEdx(*calc, 100, useOverlaps, false, 28);
    BOOST_CHECK_EQUAL(gapExcluded.NHitsSubThresholdIROC, 15);
    BOOST_CHECK_EQUAL(gapExcluded.NHitsIROC, 15);
    if (!useOverlaps) {
      BOOST_CHECK_CLOSE(gapExcluded.dEdxTotTPC, noGap.dEdxTotTPC, 1e-4);
    }
  }
  // without correction of the charge if the number of iterations makes no sense, and nothing left from the track before
  o2::conf::ConfigurableParam::setValue("TPCdEdxOverlap", "iterations", 0);
  const auto noIteration = getdEdx(*calc, 100, true);
  o2::conf::ConfigurableParam::setValue("TPCdEdxOverlap", "iterations", -1);
  const auto negative = getdEdx(*calc, 100, true);
  o2::conf::ConfigurableParam::setValue("TPCdEdxOverlap", "iterations", 3);
  BOOST_CHECK_GT(noIteration.dEdxTotTPC, 0.f);
  BOOST_CHECK_EQUAL(negative.dEdxTotTPC, noIteration.dEdxTotTPC);
  BOOST_CHECK_EQUAL(negative.dEdxTotIROC, noIteration.dEdxTotIROC);
  for (const int charge : {10, 1000}) {
    const auto other = getdEdx(*calc, charge);
    BOOST_CHECK_CLOSE(other.dEdxTotTPC, same.dEdxTotTPC, 1e-3);
    BOOST_CHECK_CLOSE(other.dEdxTotIROC, same.dEdxTotIROC, 1e-3);
    BOOST_CHECK_CLOSE(other.dEdxMaxTPC, same.dEdxMaxTPC, 1e-3);
  }

  // the same with the calibration and the correction map from outside, as in the reconstruction
  auto calib = std::make_unique<CalibdEdxContainer>();
  calib->setCorrectionCCDB(CalibsdEdx::CalPadWeights);
  calib->setGainMapResidual(maps.at("GainMap"));
  calib->setPadWeights(&maps.at("SigmaMap"), &maps.at("GainMap"), utils::parseStacks("1:0"));
  o2::gpu::aligned_unique_buffer_ptr<o2::gpu::TPCFastTransformPOD> map;
  o2::gpu::TPCFastTransformPOD::create(map, *TPCFastTransformHelperO2::instance()->create(0));
  auto calcOutside = std::make_unique<CalculatedEdx>();
  calcOutside->setPropagateParams(true);
  calcOutside->setCalibration(*calib);
  calcOutside->setTPCCorrMap(*map.get());
  const auto outside = getdEdx(*calcOutside, 1000);
  const auto own = getdEdx(*calc, 1000);
  BOOST_CHECK_EQUAL(outside.dEdxTotTPC, own.dEdxTotTPC);
  BOOST_CHECK_EQUAL(outside.dEdxMaxTPC, own.dEdxMaxTPC);
  BOOST_CHECK_EQUAL(outside.NHitsSubThresholdIROC, own.NHitsSubThresholdIROC);
}

BOOST_AUTO_TEST_CASE(ResidualMapsWithoutGainMap)
{
  auto maps = getMaps();
  maps.erase("GainMap");
  const auto file = std::filesystem::temp_directory_path() / ("testO2TPCCalculatedEdxWeights_noGain_" + std::to_string(getpid()) + ".root");
  {
    TFile f(file.c_str(), "RECREATE");
    f.WriteObjectAny(&maps, "std::unordered_map<std::string, o2::tpc::CalDet<float>>", "ccdb_object");
  }
  auto calc = std::make_unique<CalculatedEdx>();
  calc->setPropagateParams(true);
  calc->setLoadPadWeights(true);
  BOOST_CHECK_NO_THROW(calc->setGainMapResidualFromFile(file.parent_path().c_str(), ("/" + file.filename().string()).c_str(), "ccdb_object"));
  std::filesystem::remove(file);
  BOOST_CHECK_GT(getdEdx(*calc, 100).dEdxTotTPC, 0.f); // weights from the length of the pads
}

BOOST_AUTO_TEST_CASE(ListOfStacks)
{
  BOOST_CHECK(utils::parseStacks("").empty());
  const auto stacks = utils::parseStacks("11:0,35:3");
  BOOST_REQUIRE_EQUAL(stacks.size(), 2);
  BOOST_CHECK(stacks[0].sector == 11 && stacks[0].type == GEMstack::IROCgem);
  BOOST_CHECK(stacks[1].sector == 35 && stacks[1].type == GEMstack::OROC3gem);
}

/// dE/dx of the reconstruction, with a row without cluster in the OROC1, where the track has no cluster at all
/// \param isExcluded cluster in the excluded GEM stack
/// \param hasGapExcluded with a second row without cluster in the excluded GEM stack
o2::gpu::GPUdEdxInfo getdEdxGPU(const CalibdEdxContainer& calib, const bool isExcluded, const bool usePadWeights, const bool hasGapExcluded = false)
{
  constexpr int FirstRowOROC1 = 63;
  o2::gpu::GPUCalibObjectsConst objects{};
  objects.dEdxCalibContainer = const_cast<CalibdEdxContainer*>(&calib);
  o2::gpu::GPUParam param{};
  param.SetDefaults(5.f);
  param.rec.tpc.dEdxUsePadWeights = usePadWeights;
  o2::gpu::GPUdEdx dEdx;
  dEdx.clear();
  dEdx.fillSubThreshold(FirstRowOROC1, 0, objects, usePadWeights);
  for (int row = FirstRowOROC1 - 1; row > 40; --row) {
    dEdx.fillCluster(100.f, 50.f, row, isExcluded ? 1 : 0, 0.f, 0.3f, objects, 50.f, 0.5f * Geo::NPads(row), 0.f, usePadWeights GPUCA_DEBUG_STREAMER_CHECK(, 0, 0));
  }
  if (hasGapExcluded) {
    dEdx.fillSubThreshold(40, 1, objects, usePadWeights);
  }
  o2::gpu::GPUdEdxInfo info{};
  dEdx.computedEdx(info, param);
  return info;
}

BOOST_AUTO_TEST_CASE(RowBelowThresholdInStackWithoutCluster)
{
  auto maps = getMaps();
  auto calib = std::make_unique<CalibdEdxContainer>();
  calib->setPadWeights(&maps["SigmaMap"], &maps["GainMap"], {{1, GEMstack::IROCgem}});
  const auto unweighted = getdEdxGPU(*calib, false, false);
  BOOST_CHECK_EQUAL(unweighted.NHitsSubThresholdOROC1 - unweighted.NHitsOROC1, 1);
  BOOST_CHECK_GT(unweighted.dEdxTotTPC, 0.f);
  const auto weighted = getdEdxGPU(*calib, false, true); // all pads have the same width
  BOOST_CHECK_CLOSE(weighted.dEdxTotTPC, unweighted.dEdxTotTPC, 1.f);
  BOOST_CHECK_CLOSE(weighted.dEdxMaxTPC, unweighted.dEdxMaxTPC, 1.f);
  const auto gapExcluded = getdEdxGPU(*calib, false, true, true); // not filled in the excluded GEM stack
  BOOST_CHECK_EQUAL(gapExcluded.NHitsSubThresholdIROC, weighted.NHitsSubThresholdIROC);
  BOOST_CHECK_EQUAL(gapExcluded.dEdxTotTPC, weighted.dEdxTotTPC);
  BOOST_CHECK_EQUAL(getdEdxGPU(*calib, false, false, true).NHitsSubThresholdIROC, unweighted.NHitsSubThresholdIROC + 1); // without weights no GEM stack is excluded
  const auto excluded = getdEdxGPU(*calib, true, true);                                                                  // no cluster with a weight
  BOOST_CHECK_EQUAL(excluded.dEdxTotTPC, 0.f);
  BOOST_CHECK_EQUAL(excluded.dEdxMaxTPC, 0.f);
}

} // namespace o2::tpc
