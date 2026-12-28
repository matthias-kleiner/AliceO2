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
/// \brief Weights of the pads: map of the weights, and dE/dx of a track with an excluded GEM stack

#define BOOST_TEST_MODULE Test TPC CalculatedEdxWeights
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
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
#include "DataFormatsTPC/ClusterNative.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "GPUTPCGeometry.h"
#include "MathUtils/Utils.h"
#include "TPCBase/CalDet.h"
#include "TPCCalibration/CalculatedEdx.h"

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
dEdxInfo getdEdx(CalculatedEdx& calc, const int chargeExcluded)
{
  constexpr int FirstRow = 40;
  constexpr int Boundary = 30;
  constexpr int LastRow = 25;
  constexpr int MissingRow = 35;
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
  calc.calculatedEdxMultipleSettings(track, clusters, infos, output, occupancy, {settings});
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
  for (const int charge : {10, 1000}) {
    const auto other = getdEdx(*calc, charge);
    BOOST_CHECK_CLOSE(other.dEdxTotTPC, same.dEdxTotTPC, 1e-3);
    BOOST_CHECK_CLOSE(other.dEdxTotIROC, same.dEdxTotIROC, 1e-3);
    BOOST_CHECK_CLOSE(other.dEdxMaxTPC, same.dEdxMaxTPC, 1e-3);
  }
}

} // namespace o2::tpc
