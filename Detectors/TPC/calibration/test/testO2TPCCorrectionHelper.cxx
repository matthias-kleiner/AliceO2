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

/// \file testO2TPCCorrectionHelper.cxx
/// \brief test adding, merging and inverting space-charge correction maps

#define BOOST_TEST_MODULE Test TPC CorrectionHelper
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <random>
#include <vector>
#include "TPCCalibration/TPCFastSpaceChargeCorrectionHelper.h"

namespace o2::tpc
{

using Correction = o2::gpu::TPCFastSpaceChargeCorrection;
using CorrectionPtr = std::unique_ptr<Correction>;
using Values = std::array<float, 6>; ///< direct correction dx, dy, dz and inverse correction dx, dy, dz

struct Point {
  int sector;
  int row;
  float y;
  float z;
};

TPCFastSpaceChargeCorrectionHelper& helper()
{
  static bool isInitialized = false;
  auto* instance = TPCFastSpaceChargeCorrectionHelper::instance();
  if (!isInitialized) {
    instance->setNthreads(4);
    isInitialized = true;
  }
  return *instance;
}

/// smooth correction of a few mm, which is described exactly by the splines (up to second order in y and z)
/// \param knotsY number of knots or their positions
template <class Knots = int>
CorrectionPtr makeCorrection(double size, const Knots& knotsY = 4, const Knots& knotsZ = 4)
{
  auto function = [size](int sector, int, double y, double z, double& dx, double& dy, double& dz) {
    const double v = std::abs(z) / 250.;
    const double u = y / 50.;
    dx = size * (1. + u + v * v + 0.01 * sector);
    dy = size * (0.5 * u * v - 0.2);
    dz = size * (0.3 * v + 0.1 * u * u);
  };
  return helper().createFromLocalCorrection(function, knotsY, knotsZ);
}

CorrectionPtr clone(const Correction& correction)
{
  auto copy = std::make_unique<Correction>();
  copy->cloneFromObject(correction, nullptr);
  return copy;
}

/// random positions in the active area
std::vector<Point> getPoints(int nPoints = 5000)
{
  std::mt19937 gen(1);
  std::uniform_real_distribution<float> uniform(0.f, 1.f);
  const auto& geo = helper().getGeometry();
  std::vector<Point> points;
  for (int i = 0; i < nPoints; ++i) {
    const int sector = i % geo.getNumberOfSectors();
    const int row = std::min(int(uniform(gen) * geo.getNumberOfRows()), geo.getNumberOfRows() - 1);
    const auto& info = geo.getRowInfo(row);
    const float z = 5.f + 235.f * uniform(gen);
    points.push_back({sector, row, float(info.getYmin() + uniform(gen) * info.getYwidth()), sector < geo.getNumberOfSectorsA() ? z : -z});
  }
  return points;
}

Values getValues(const Correction& correction, const Point& p)
{
  Values v{};
  correction.getCorrectionLocal(p.sector, p.row, p.y, p.z, v[0], v[1], v[2]);
  v[3] = correction.getCorrectionXatRealYZ(p.sector, p.row, p.y, p.z);
  correction.getCorrectionYZatRealYZ(p.sector, p.row, p.y, p.z, v[4], v[5]);
  return v;
}

/// largest difference between a map and the expected values, infinity if a value is not finite
float getMaxDifference(const Correction& correction, const std::function<float(const Point&, int)>& expected)
{
  float maxDifference = 0;
  for (const auto& p : getPoints()) {
    const auto values = getValues(correction, p);
    for (int i = 0; i < int(values.size()); ++i) {
      const float difference = std::abs(values[i] - expected(p, i));
      if (!std::isfinite(difference)) { // would be ignored by std::max
        return std::numeric_limits<float>::infinity();
      }
      maxDifference = std::max(maxDifference, difference);
    }
  }
  return maxDifference;
}

constexpr float Tolerance = 1.e-4f; // cm

BOOST_AUTO_TEST_CASE(AddCorrections_test)
{
  const auto map1 = makeCorrection(1.);
  const auto map2 = makeCorrection(-0.3);
  const auto map3 = makeCorrection(0.7);

  auto sum = clone(*map1);
  helper().addCorrections(*sum, 0.5, {{map2.get(), 2.}, {map3.get(), -1.}});
  auto expected = [&](const Point& p, int i) { return 0.5f * getValues(*map1, p)[i] + 2.f * getValues(*map2, p)[i] - getValues(*map3, p)[i]; };
  BOOST_CHECK_SMALL(getMaxDifference(*sum, expected), Tolerance);

  // nothing to add
  auto same = clone(*map1);
  helper().addCorrections(*same, 1., {{map2.get(), 0.}});
  BOOST_CHECK_EQUAL(getMaxDifference(*same, [&](const Point& p, int i) { return getValues(*map1, p)[i]; }), 0.f);
}

/// the same steps as in the TPC scaler workflow: map = (mean - reference) * scale + reference
BOOST_AUTO_TEST_CASE(LinearScaling_test)
{
  const auto mean = makeCorrection(1.);
  const auto ref = makeCorrection(0.2);
  for (const double scale : {0.5, 1., 1.7}) {
    auto map = clone(*mean);
    helper().addCorrections(*map, 1., {{ref.get(), -1.}});
    helper().addCorrections(*map, scale, {{ref.get(), 1.}});
    auto expected = [&](const Point& p, int i) { return (getValues(*mean, p)[i] - getValues(*ref, p)[i]) * float(scale) + getValues(*ref, p)[i]; };
    BOOST_CHECK_SMALL(getMaxDifference(*map, expected), Tolerance);
  }
}

/// maps with different numbers of knots: the derivatives have to be converted from one grid to the other
BOOST_AUTO_TEST_CASE(AddCorrectionsDifferentKnots_test)
{
  const auto fine = makeCorrection(1., 7, 9);
  const auto coarse = makeCorrection(0.4, 4, 5);
  auto sum = clone(*fine);
  helper().addCorrections(*sum, 1., {{coarse.get(), 1.5}});
  auto expected = [&](const Point& p, int i) { return getValues(*fine, p)[i] + 1.5f * getValues(*coarse, p)[i]; };
  BOOST_CHECK_SMALL(getMaxDifference(*sum, expected), 5.f * Tolerance);
}

BOOST_AUTO_TEST_CASE(SectorScales_test)
{
  const auto map1 = makeCorrection(1.);
  const auto map2 = makeCorrection(0.5);
  TPCFastSpaceChargeCorrectionHelper::SectorScales one;
  one.fill(1.);
  TPCFastSpaceChargeCorrectionHelper::SectorScales scales{};
  scales[3] = 2.;
  scales[21] = -1.;

  auto sum = clone(*map1);
  helper().addCorrections(*sum, one, {{map2.get(), scales}});
  auto expected = [&](const Point& p, int i) { return getValues(*map1, p)[i] + float(scales[p.sector]) * getValues(*map2, p)[i]; };
  BOOST_CHECK_SMALL(getMaxDifference(*sum, expected), Tolerance);
}

BOOST_AUTO_TEST_CASE(MergeCorrections_test)
{
  const auto map1 = makeCorrection(1.);
  const auto map2 = makeCorrection(0.5);
  const std::vector<int> sectors{3, 21};

  // only the merged sectors change, bit by bit the values of the other map
  auto merged = clone(*map1);
  BOOST_CHECK(helper().mergeCorrections(*merged, *map2, sectors));
  auto expected = [&](const Point& p, int i) {
    const bool isMerged = std::find(sectors.begin(), sectors.end(), p.sector) != sectors.end();
    return getValues(isMerged ? *map2 : *map1, p)[i];
  };
  BOOST_CHECK_EQUAL(getMaxDifference(*merged, expected), 0.f);

  // different grids are refused and the map is not changed: different number of knots, the same number at different positions,
  // and the same positions with other internal coordinates (0, 10, 20, 30 instead of 0, 1, 2, 3), i.e. with other units of the derivatives
  const std::vector<double> regular{0., 1., 2., 3.};
  const auto otherNumber = makeCorrection(0.5, 5, 4);
  const auto otherPositions = makeCorrection(0.5, regular, std::vector<double>{0., 1., 2., 4.});
  const auto otherCoordinates = makeCorrection(0.5, regular, regular);
  for (const auto* other : {otherNumber.get(), otherPositions.get(), otherCoordinates.get()}) {
    auto map = clone(*map1);
    BOOST_CHECK(!helper().mergeCorrections(*map, *other, sectors));
    BOOST_REQUIRE_EQUAL(map->getFlatBufferSize(), map1->getFlatBufferSize());
    BOOST_CHECK_EQUAL(getMaxDifference(*map, [&](const Point& p, int i) { return getValues(*map1, p)[i]; }), 0.f);
  }

  // two maps with the same irregular grid
  auto irregular = makeCorrection(1., regular, regular);
  BOOST_CHECK(helper().mergeCorrections(*irregular, *otherCoordinates, sectors));
  BOOST_CHECK_SMALL(getMaxDifference(*irregular, expected), Tolerance);
}

/// measured position m -> real position r = m + d(m) -> m = r - inverse(r)
BOOST_AUTO_TEST_CASE(Inverse_test)
{
  const auto map = makeCorrection(1.);
  const auto& geo = helper().getGeometry();
  float maxDifference = 0;
  std::array<int, 2> nPoints{}; // A and C side
  for (const auto& p : getPoints()) {
    float dx = 0, dy = 0, dz = 0;
    map->getCorrectionLocal(p.sector, p.row, p.y, p.z, dx, dy, dz);
    const float y = p.y + dy;
    const float z = p.z + dz;
    if (!map->isRealLocalInsideGrid(p.sector, p.row, y, z)) {
      continue;
    }
    float iy = 0, iz = 0;
    map->getCorrectionYZatRealYZ(p.sector, p.row, y, z, iy, iz);
    const float ix = map->getCorrectionXatRealYZ(p.sector, p.row, y, z);
    BOOST_REQUIRE(std::isfinite(ix) && std::isfinite(iy) && std::isfinite(iz));
    maxDifference = std::max({maxDifference, std::abs(ix - dx), std::abs(iy - dy), std::abs(iz - dz)});
    ++nPoints[p.sector < geo.getNumberOfSectorsA() ? 0 : 1];
  }
  BOOST_CHECK_SMALL(maxDifference, 0.01f); // cm
  BOOST_CHECK_GT(nPoints[0], 1000);
  BOOST_CHECK_GT(nPoints[1], 1000);
}

} // namespace o2::tpc
