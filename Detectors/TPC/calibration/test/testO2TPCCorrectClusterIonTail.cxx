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

/// \file testO2TPCCorrectClusterIonTail.cxx
/// \brief Ion tails of clusters: two clusters on the same pads by hand, many clusters against a simple calculation, runs with active filter

#define BOOST_TEST_MODULE Test TPC CorrectClusterIonTail
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>
#include "DataFormatsTPC/ClusterNative.h"
#include "GPUTPCGeometry.h"
#include "TPCBase/FEEConfig.h"
#include "TPCCalibration/CorrectClusterIonTail.h"

namespace o2::tpc
{

constexpr float Fraction = 0.077f;
constexpr float Slope = 0.921f;
constexpr float Threshold = 3.f;

/// \param scaling scaling of the filter in the CRUs
FEEConfig getConfig(const float scaling, const bool isEnabled = true)
{
  FEEConfig config;
  for (auto& cru : config.cruConfig) {
    cru.itfEnabled = isEnabled;
    cru.itCorr0 = scaling;
  }
  for (const auto& [type, value] : {std::pair{FEEConfig::PadConfig::ITfraction, Fraction}, {FEEConfig::PadConfig::ITexpLambda, Slope}, {FEEConfig::PadConfig::ThresholdMap, Threshold}}) {
    const auto& name = FEEConfig::PadConfigNames.at(type);
    auto& map = config.padMaps[name];
    map = CalPad(name);
    for (auto& roc : map.getData()) {
      std::fill(roc.getData().begin(), roc.getData().end(), value);
    }
  }
  return config;
}

ClusterNative getCluster(const float pad, const float time, const float sigmaPad, const float sigmaTime, const unsigned int qTot, const unsigned int qMax)
{
  ClusterNative cluster;
  cluster.setTimeFlags(time, 0);
  cluster.setPad(pad);
  cluster.setSigmaPad(sigmaPad);
  cluster.setSigmaTime(sigmaTime);
  cluster.qMax = qMax;
  cluster.qTotPacked = qTot;
  return cluster;
}

/// clusters of a few rows
struct Event {
  std::vector<ClusterNative> clusters;
  ClusterNativeAccess access{};

  void addRow(const int sector, const int row, const std::vector<ClusterNative>& list) // in the order of sectors and rows
  {
    access.nClusters[sector][row] = list.size();
    clusters.insert(clusters.end(), list.begin(), list.end());
  }
  const ClusterNativeAccess& get()
  {
    access.clustersLinear = clusters.data();
    access.setOffsetPtrs();
    return access;
  }
};

/// simple calculation with maps of all pads and time bins, as in the studies with which the correction was tested
std::vector<std::array<double, 2>> getExpected(const std::vector<ClusterNative>& clusters, const int nPads, const double scaling)
{
  constexpr int NTime = 2000;
  std::vector<std::vector<double>> charge(nPads, std::vector<double>(NTime, 0.));
  std::vector<std::vector<double>> tail(nPads, std::vector<double>(NTime, 0.));
  const auto getShares = [](const double position, const double sigma) {
    std::array<double, 5> shares{};
    const int centre = std::lround(position);
    double sum = 0.;
    for (int i = 0; i < 5; ++i) {
      sum += shares[i] = std::exp(-0.5 * std::pow((centre + i - 2 - position) / sigma, 2));
    }
    for (auto& share : shares) {
      share /= sum;
    }
    return shares;
  };
  const auto forCells = [&](const ClusterNative& c, auto&& function) {
    const auto inPad = getShares(c.getPad(), std::clamp(c.getSigmaPad(), 0.35f, 2.f));
    const auto inTime = getShares(c.getTime(), std::clamp(c.getSigmaTime(), 0.6f, 2.f));
    for (int i = 0; i < 5; ++i) {
      for (int j = 0; j < 5; ++j) {
        const int pad = std::lround(c.getPad()) + i - 2;
        const int time = std::lround(c.getTime()) + j - 2;
        if (pad >= 0 && pad < nPads && time >= 0) {
          function(pad, time, c.getQtot() * inPad[i] * inTime[j], i == 2 && j == 2);
        }
      }
    }
  };
  for (const auto& c : clusters) {
    forCells(c, [&](const int pad, const int time, const double q, bool) { charge[pad][time] += q; });
  }
  for (int pad = 0; pad < nPads; ++pad) {
    double memory = 0.;
    for (int time = 0; time < NTime; ++time) {
      tail[pad][time] = scaling * Fraction * (1. - Slope) * memory;
      memory = (memory + charge[pad][time]) * Slope;
    }
  }
  std::vector<std::array<double, 2>> expected;
  for (const auto& c : clusters) {
    double lossTot = 0.;
    double lossMax = 0.;
    forCells(c, [&](const int pad, const int time, const double q, const bool isCentre) {
      if (q > Threshold) {
        lossTot += q - tail[pad][time] < Threshold ? q : tail[pad][time];
      }
      if (isCentre) {
        lossMax = tail[pad][time];
      }
    });
    expected.push_back({std::max(1., c.getQtot() - lossTot), std::max(1., c.getQmax() - lossMax)});
  }
  return expected;
}

std::vector<ClusterNative> getRandomClusters(const int nClusters, const int nPads, std::mt19937& random)
{
  std::uniform_real_distribution<float> uniform;
  std::vector<ClusterNative> clusters;
  for (int i = 0; i < nClusters; ++i) {
    const unsigned int qTot = 20 + std::min(20000.f, 100.f / (uniform(random) + 1e-3f)); // many small ones, some very large ones
    clusters.emplace_back(getCluster((nPads - 1) * uniform(random), 1900.f * uniform(random), 0.1f + 2.2f * uniform(random), 0.2f + 2.f * uniform(random), qTot, qTot / 4));
  }
  std::sort(clusters.begin(), clusters.end());
  return clusters;
}

/// a cluster of 10000 ADC counts and a small one 12 time bins later on the same pads: 0.8 * 0.077 * 0.079 * 0.921^12 = 0.00181 of the charge of the same pad per time bin
BOOST_AUTO_TEST_CASE(CorrectClusterIonTail_TwoClusters)
{
  Event event;
  event.addRow(3, 10, {getCluster(30.f, 100.f, 0.5f, 0.7f, 10000, 4000), getCluster(30.f, 112.f, 0.5f, 0.7f, 400, 160), getCluster(50.f, 112.f, 0.5f, 0.7f, 400, 160)});
  CorrectClusterIonTail ionTail;
  ionTail.setFEEConfig(getConfig(0.f));
  BOOST_REQUIRE(ionTail.isNeeded());
  const auto& corrected = ionTail.process(event.get());
  BOOST_CHECK_EQUAL(corrected.nClustersTotal, 3);
  const auto* clusters = corrected.clusters[3][10];
  const double inCentralPad = 1. / (1. + 2. * std::exp(-2.) + 2. * std::exp(-8.)); // of the large cluster
  const double tail = 10000. * inCentralPad * 0.8 * Fraction * (1. - Slope) * std::pow(Slope, 12);
  BOOST_CHECK_CLOSE(160. - clusters[1].getQmax(), tail, 8.); // rounding, pulse length
  BOOST_CHECK_LT(clusters[1].getQtot(), 400 - 3 * tail);     // at least three time bins are above the threshold
  BOOST_CHECK_LE(400 - clusters[2].getQtot(), 4);            // other pads: only the tail of the cluster itself and digits just above the threshold
  BOOST_CHECK_EQUAL(event.clusters[1].getQtot(), 400);       // the input is not changed
  BOOST_CHECK(clusters[1].getPad() == 30.f && clusters[1].getTime() == 112.f);
}

BOOST_AUTO_TEST_CASE(CorrectClusterIonTail_ManyClusters)
{
  std::mt19937 random(1);
  for (const float scaling : {0.f, 0.3f}) { // filter off, and only a part of it active
    Event event;
    std::vector<std::array<double, 2>> expected;
    for (const auto& [sector, row] : {std::pair{0, 0}, {0, 70}, {20, 151}, {35, 100}}) {
      const int nPads = o2::gpu::GPUTPCGeometry::NPads(row);
      const auto clusters = getRandomClusters(3000, nPads, random);
      event.addRow(sector, row, clusters);
      const auto list = getExpected(clusters, nPads, CorrectClusterIonTail::NominalScaling - scaling);
      expected.insert(expected.end(), list.begin(), list.end());
    }
    CorrectClusterIonTail ionTail;
    ionTail.setFEEConfig(getConfig(scaling));
    const std::vector<ClusterNative> one(ionTail.process(event.get()).clustersLinear, ionTail.process(event.get()).clustersLinear + expected.size());
    double loss = 0.;
    int nDifferent = 0; // next to the threshold the rounding in single precision may decide differently
    for (size_t i = 0; i < expected.size(); ++i) {
      nDifferent += std::abs(one[i].getQtot() - expected[i][0]) > 0.51 || std::abs(one[i].getQmax() - expected[i][1]) > 0.51;
      loss += event.clusters[i].getQtot() - expected[i][0];
    }
    BOOST_CHECK_LE(nDifferent, 2);
    BOOST_CHECK_GT(loss / expected.size(), 5.); // the test is not empty
    ionTail.setNThreads(4);
    BOOST_CHECK(std::equal(one.begin(), one.end(), ionTail.process(event.get()).clustersLinear));
  }
}

/// saturated clusters are in another format, with the length of the tail instead of the width
BOOST_AUTO_TEST_CASE(CorrectClusterIonTail_Saturated)
{
  auto first = getCluster(30.f, 100.f, 0.5f, 0.7f, 10000, 1023);
  auto second = getCluster(30.f, 110.f, 0.5f, 0.7f, 0, 1023);
  second.setSaturatedQtot(ClusterNative::maxRegularQtot + 2 * ClusterNative::scaleSaturatedQtot); // below the limit of the normal format after the correction
  second.setSaturatedTailLength(40);
  Event event;
  event.addRow(0, 0, {first, second});
  CorrectClusterIonTail ionTail;
  ionTail.setFEEConfig(getConfig(0.f));
  const auto& corrected = ionTail.process(event.get()).clusters[0][0][1];
  BOOST_CHECK(corrected.isSaturated());
  BOOST_CHECK_LT(corrected.getQtot(), second.getQtot());
  BOOST_CHECK_GT(corrected.getQtot(), 0.95 * second.getQtot());
  BOOST_CHECK_EQUAL(corrected.getSaturatedTailLength(), second.getSaturatedTailLength());
}

/// nothing is done, not even a copy
BOOST_AUTO_TEST_CASE(CorrectClusterIonTail_ActiveFilter)
{
  Event event;
  event.addRow(3, 10, {getCluster(30.f, 100.f, 0.5f, 0.7f, 10000, 4000), getCluster(30.f, 112.f, 0.5f, 0.7f, 400, 160)});
  const auto& clusters = event.get();
  CorrectClusterIonTail ionTail;
  BOOST_CHECK(&ionTail.process(clusters) == &clusters); // no settings yet
  ionTail.setFEEConfig(getConfig(0.8f));
  BOOST_CHECK(!ionTail.isNeeded());
  BOOST_CHECK(&ionTail.process(clusters) == &clusters);
  ionTail.setFEEConfig(getConfig(0.8f, false)); // scaling set, but the filter was off
  BOOST_CHECK(ionTail.isNeeded());
  ionTail.setFEEConfig(FEEConfig{}); // no maps
  BOOST_CHECK(!ionTail.isNeeded());
}

} // namespace o2::tpc
