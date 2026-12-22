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

/// \file  testO2TPCRobustAverage.cxx
/// \brief this task tests the truncated mean, median and standard deviation, in particular in case of several identical values
///
/// \author  Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#define BOOST_TEST_MODULE Test TPC O2TPCRobustAverage class
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCCalibration/RobustAverage.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <vector>

namespace o2::tpc
{

/// compare to the reference obtained from the sorted values
void check(const std::vector<float>& values)
{
  auto sorted = values;
  std::sort(sorted.begin(), sorted.end());

  for (const bool weights : {false, true}) {
    for (const auto& [low, high] : {std::pair{0.05f, 0.95f}, std::pair{0.1f, 0.9f}, std::pair{0.2f, 0.8f}}) {
      RobustAverage average(values.size(), weights);
      for (const auto val : values) {
        average.addValue(val);
      }

      const int start = low * values.size();
      const int end = high * values.size();
      const double mean = std::accumulate(sorted.begin() + start, sorted.begin() + end, 0.) / (end - start);
      BOOST_CHECK_SMALL(average.getTrunctedMean(low, high) - mean, 1e-5 * (1 + std::abs(mean)));
      BOOST_CHECK_EQUAL(average.getMedian(), sorted[sorted.size() / 2]);

      const double meanAll = std::accumulate(sorted.begin(), sorted.end(), 0.) / sorted.size();
      const double var = std::accumulate(sorted.begin(), sorted.end(), 0., [meanAll](const double sum, const double val) { return sum + (val - meanAll) * (val - meanAll); }) / sorted.size();
      BOOST_CHECK_SMALL(average.getStdDev() - std::sqrt(var), 1e-4 * (1 + std::sqrt(var)));
    }
  }
}

BOOST_AUTO_TEST_CASE(RobustAverage_test)
{
  std::mt19937 gen(42);
  for (const int size : {2, 3, 10, 21, 100, 1000}) {
    for (int iter = 0; iter < 50; ++iter) {
      std::vector<float> values(size);

      // no identical values
      std::normal_distribution<float> gaus(1, 0.2);
      std::generate(values.begin(), values.end(), [&]() { return gaus(gen); });
      check(values);

      // many identical values, e.g. square root of the number of contributors of a vertex
      std::exponential_distribution<float> exponential(0.1);
      std::generate(values.begin(), values.end(), [&]() { return std::sqrt(2 + std::floor(exponential(gen))); });
      check(values);

      // negative values
      std::uniform_int_distribution<int> uniform(-3, 3);
      std::generate(values.begin(), values.end(), [&]() { return uniform(gen); });
      check(values);
    }

    // all values are identical
    check(std::vector<float>(size, 2.f));
    check(std::vector<float>(size, 0.f));
  }
}

} // namespace o2::tpc
