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

/// \file testO2TPCScaler.cxx
/// \brief test the TPC scalers and the M-shape potentials: access for a given time and writing of parts of the data

#define BOOST_TEST_MODULE Test TPC Scaler
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include <algorithm>
#include <filesystem>
#include <map>
#include <numeric>
#include <string>
#include <unistd.h>
#include <vector>
#include "TPCCalibration/TPCMShapeCorrection.h"
#include "TPCCalibration/TPCScaler.h"

namespace o2::tpc
{

/// empty folder for the output of a test, removed at the end
struct TmpDir {
  TmpDir() : path(std::filesystem::temp_directory_path() / ("testO2TPCScaler_" + std::to_string(getpid()))) { std::filesystem::create_directories(path); }
  ~TmpDir() { std::filesystem::remove_all(path); }
  std::string getFile(const char* name) const { return (path / name).string(); }
  std::filesystem::path path;
};

constexpr double StartTime = 1.7e12; // ms

/// one value per ms: 0, 1, 2 ... on the A side, 10 more on the C side
void fillScaler(TPCScaler& scaler, int nValuesA, int nValuesC)
{
  scaler.setRun(1);
  scaler.setStartTimeStampMS(StartTime);
  scaler.setIntegrationTimeMS(1.f);
  scaler.setIonDriftTimeMS(100.f);
  std::vector<float> valuesA(nValuesA), valuesC(nValuesC);
  std::iota(valuesA.begin(), valuesA.end(), 0.f);
  std::iota(valuesC.begin(), valuesC.end(), 10.f);
  scaler.setScaler(valuesA, Side::A);
  scaler.setScaler(valuesC, Side::C);
}

/// \return mean of both sides 500 ms after the start
float getMean(int nValuesA, int nValuesC)
{
  TPCScaler scaler;
  fillScaler(scaler, nValuesA, nValuesC);
  return scaler.getMeanScaler(StartTime + 500);
}

BOOST_AUTO_TEST_CASE(ScalerMean_test)
{
  TPCScaler scaler;
  fillScaler(scaler, 1000, 1000);
  // mean of the last 100 ms before the time stamp: values 400 ... 499
  BOOST_CHECK_CLOSE(scaler.getMeanScaler(StartTime + 500, Side::A), 449.5f, 1.e-3f);
  BOOST_CHECK_CLOSE(scaler.getMeanScaler(StartTime + 500, Side::C), 459.5f, 1.e-3f);
  BOOST_CHECK_CLOSE(scaler.getMeanScaler(StartTime + 500), 454.5f, 1.e-3f);
  // outside of the data: first and last values
  BOOST_CHECK_CLOSE(scaler.getMeanScaler(StartTime - 500, Side::A), 49.5f, 1.e-3f);
  BOOST_CHECK_CLOSE(scaler.getMeanScaler(StartTime + 5000, Side::A), 949.5f, 1.e-3f);
}

BOOST_AUTO_TEST_CASE(ScalerMeanMissingSide_test)
{
  // not enough values on one or on both sides
  BOOST_CHECK_EQUAL(getMean(1000, 50), -1.f);
  BOOST_CHECK_EQUAL(getMean(50, 1000), -1.f);
  BOOST_CHECK_EQUAL(getMean(0, 0), -1.f);
  // one side without data, stored as -1
  TPCScaler scaler;
  fillScaler(scaler, 1000, 1000);
  scaler.setScaler(std::vector<float>(1000, -1.f), Side::C);
  BOOST_CHECK_EQUAL(scaler.getMeanScaler(StartTime + 500), -1.f);
}

BOOST_AUTO_TEST_CASE(ScalerWeights_test)
{
  TPCScaler scaler;
  fillScaler(scaler, 1000, 1000);
  // only the last 50 ms have a weight
  TPCScalerWeights weights;
  weights.mSamplingTimeMS = 1.f;
  weights.mFirstTimeStampMS = -100.f;
  weights.mWeights.assign(101, 0.f);
  std::fill(weights.mWeights.begin() + 50, weights.mWeights.end(), 2.f);
  scaler.setScalerWeights(weights);
  scaler.useWeights(true);
  BOOST_CHECK_CLOSE(scaler.getMeanScaler(StartTime + 500, Side::A), 474.5f, 1.e-3f); // values 450 ... 499
}

BOOST_AUTO_TEST_CASE(ScalerTimeRange_test)
{
  const TmpDir dir;
  TPCScaler scaler;
  fillScaler(scaler, 1000, 900);
  struct Range {
    double start;
    double end;
    int first; ///< first expected value on the A side
    int nA;
    int nC;
  };
  for (const auto& range : {Range{StartTime + 100, StartTime + 300, 100, 200, 200}, Range{StartTime + 100, -1, 100, 900, 800}, Range{-1, StartTime + 300, 0, 300, 300}, Range{-1, -1, 0, 1000, 900},
                            Range{StartTime - 100, StartTime + 300, 0, 300, 300}, Range{StartTime + 850, StartTime + 5000, 850, 150, 50}}) {
    scaler.dumpToFile(dir.getFile("range.root").data(), "ccdb_object", range.start, range.end);
    TPCScaler part;
    part.loadFromFile(dir.getFile("range.root").data(), "ccdb_object");
    BOOST_REQUIRE_EQUAL(part.getNValues(Side::A), range.nA);
    BOOST_REQUIRE_EQUAL(part.getNValues(Side::C), range.nC);
    BOOST_CHECK_EQUAL(part.getScalers(0, Side::A), range.first);
    BOOST_CHECK_EQUAL(part.getStartTimeStampMS(), StartTime + range.first);
  }
}

/// M-shapes every 80 ms, the potential is the number of the M-shape
TPCMShapeCorrection makeMShapes(int nShapes)
{
  TPCMShape shapes;
  for (int i = 0; i < nShapes; ++i) {
    BoundaryPotentialIFC potential;
    potential.addValue(i, 0.f);
    shapes.addBoundaryPotentialIFC(potential, StartTime + i * 80);
  }
  TPCMShapeCorrection mshape;
  mshape.setMShapes(shapes);
  mshape.setMaxDeltaTimeMS(50);
  return mshape;
}

/// \return number of the M-shape at a given time, -1 if there is none
int getMShape(const TPCMShapeCorrection& mshape, double time)
{
  const auto potential = mshape.getBoundaryPotential(time).mPotential;
  return potential.empty() ? -1 : int(potential.front());
}

BOOST_AUTO_TEST_CASE(MShapeTime_test)
{
  const auto mshape = makeMShapes(5); // up to StartTime + 320
  const std::map<int, int> expected{{-60, -1}, {-40, 0}, {0, 0}, {39, 0}, {41, 1}, {80, 1}, {290, 4}, {320, 4}, {360, 4}, {380, -1}};
  for (const auto& [time, shape] : expected) {
    BOOST_CHECK_EQUAL(getMShape(mshape, StartTime + time), shape);
  }
  // only one M-shape, no M-shape
  BOOST_CHECK_EQUAL(getMShape(makeMShapes(1), StartTime + 10), 0);
  BOOST_CHECK_EQUAL(getMShape(makeMShapes(0), StartTime + 10), -1);
  // gap between two M-shapes
  TPCMShape shapes = makeMShapes(2).getMShapes();
  shapes.mTimeMS[1] = StartTime + 1000;
  TPCMShapeCorrection gap;
  gap.setMShapes(shapes);
  BOOST_CHECK_EQUAL(getMShape(gap, StartTime + 500), -1);
}

/// the slices together have to give the same M-shapes as the full object, without gaps in the validity
BOOST_AUTO_TEST_CASE(MShapeSlices_test)
{
  for (const auto& [nShapes, nSlices] : std::vector<std::pair<int, int>>{{100, 7}, {100, 10}, {12, 4}, {10, 9}, {5, 5}, {3, 10}, {7, 1}, {1, 1}}) {
    const TmpDir dir;
    auto mshape = makeMShapes(nShapes);
    mshape.dumpToFileSlices(dir.getFile("slice").data(), "ccdb_object", nSlices);

    std::map<long, std::pair<long, std::string>> slices; // start -> end, file. Name of the files: <file>_<slice>_<start>_<end>.root
    for (const auto& entry : std::filesystem::directory_iterator(dir.path)) {
      const auto name = entry.path().stem().string();
      const auto posEnd = name.rfind('_');
      const auto posStart = name.rfind('_', posEnd - 1);
      slices[std::stol(name.substr(posStart + 1, posEnd - posStart - 1))] = {std::stol(name.substr(posEnd + 1)), entry.path().string()};
    }
    BOOST_TEST_MESSAGE(nShapes << " M-shapes, " << nSlices << " slices requested, " << slices.size() << " written");
    BOOST_REQUIRE(!slices.empty());
    BOOST_CHECK_LE(int(slices.size()), nSlices);

    long lastEnd = slices.begin()->first;
    BOOST_CHECK_LT(lastEnd, StartTime);
    for (const auto& [start, slice] : slices) {
      BOOST_CHECK_EQUAL(start, lastEnd);
      lastEnd = slice.first;
      TPCMShapeCorrection part;
      part.loadFromFile(slice.second.data(), "ccdb_object");
      for (long time = start; time < slice.first; time += 5) {
        BOOST_REQUIRE_EQUAL(getMShape(part, time), getMShape(mshape, time));
      }
    }
    BOOST_CHECK_GT(lastEnd, StartTime + (nShapes - 1) * 80);
  }
}

} // namespace o2::tpc
