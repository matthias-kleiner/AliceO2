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

/// \file  testO2TPCIDCTFBuffer.cxx
/// \brief this task tests the buffering of the IDCs of several TFs on the FLPs, in particular that the position of the IDCs does not change in case of lost TFs
///
/// \author  Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#define BOOST_TEST_MODULE Test TPC O2TPCIDCTFBuffer class
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCCalibration/IDCTFBuffer.h"
#include <map>
#include <random>
#include <set>
#include <vector>

namespace o2::tpc
{

static constexpr unsigned int CRUTEST = 13;

/// \return returns global index of the first integration interval which is sent in given TF. The integration of 12 orbits is not synchronized to the TFs
static long getFirstInterval(const long tf, const int nOrbitsPerTF) { return (tf * nOrbitsPerTF + 5 + 11) / 12; }

/// \return returns IDCs for one TF. The value of all pads is the global index of the integration interval
static o2::pmr::vector<float> getIDCsTF(const long tf, const int nOrbitsPerTF, const int nLost = 0)
{
  o2::pmr::vector<float> idcs;
  for (long interval = getFirstInterval(tf, nOrbitsPerTF); interval < getFirstInterval(tf + 1, nOrbitsPerTF) - nLost; ++interval) {
    idcs.insert(idcs.end(), Mapper::PADSPERREGION[CRU(CRUTEST).region()], static_cast<float>(interval));
  }
  return idcs;
}

/// \return returns the data which are sent for all TFs: number of current TF, global index of the integration intervals
static std::map<long, std::vector<float>> process(const std::vector<long>& tfs, const int nTFsBuffer, const int nOrbitsPerTF, const std::set<long>& lostIDCs = {}, const std::set<long>& empty = {})
{
  std::map<long, std::vector<float>> output;
  IDCTFBuffer buffer(nTFsBuffer);
  const auto send = [&](const long tf) {
    const auto idcs = buffer.getIDCs(CRUTEST);
    const unsigned int nPads = Mapper::PADSPERREGION[CRU(CRUTEST).region()];
    BOOST_CHECK_EQUAL(idcs.size() % nPads, 0);
    BOOST_CHECK(output.count(tf) == 0); // only one output per TF
    for (std::size_t i = 0; i < idcs.size(); i += nPads) {
      BOOST_CHECK(std::all_of(idcs.begin() + i, idcs.begin() + i + nPads, [val = idcs[i]](const float idc) { return idc == val; }));
      output[tf].emplace_back(idcs[i]);
    }
    buffer.clear();
  };

  for (const auto tf : tfs) {
    if (buffer.startTF(tf)) {
      send(tf);
    }
    buffer.add(CRUTEST, empty.count(tf) ? o2::pmr::vector<float>{} : getIDCsTF(tf, nOrbitsPerTF, lostIDCs.count(tf)));
    if (buffer.isComplete()) {
      send(tf);
    }
  }
  return output;
}

/// check that all values are at the correct position
/// \return returns number of missing values
static int check(const std::vector<float>& idcs, const long lastTF, const int nTFsBuffer, const int nOrbitsPerTF)
{
  const long firstInterval = getFirstInterval(lastTF - nTFsBuffer + 1, nOrbitsPerTF);
  BOOST_CHECK_EQUAL(idcs.size(), getFirstInterval(lastTF + 1, nOrbitsPerTF) - firstInterval);
  int nMissing = 0;
  for (std::size_t i = 0; i < idcs.size(); ++i) {
    if (idcs[i] == -1) {
      ++nMissing;
    } else {
      BOOST_CHECK_EQUAL(idcs[i], firstInterval + i);
    }
  }
  return nMissing;
}

static std::vector<long> getTFs(const long first, const long last, const std::set<long>& lost = {})
{
  std::vector<long> tfs;
  for (long tf = first; tf <= last; ++tf) {
    if (!lost.count(tf)) {
      tfs.emplace_back(tf);
    }
  }
  return tfs;
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_complete)
{
  for (const int nOrbitsPerTF : {32, 128}) {
    for (const int nTFsBuffer : {1, 10, 100}) {
      const auto output = process(getTFs(1, 300), nTFsBuffer, nOrbitsPerTF);
      BOOST_CHECK_EQUAL(output.size(), 300 / nTFsBuffer);
      for (const auto& [tf, idcs] : output) {
        BOOST_CHECK_EQUAL(tf % nTFsBuffer, 0);
        BOOST_CHECK_EQUAL(check(idcs, tf, nTFsBuffer, nOrbitsPerTF), 0);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_lost)
{
  // lost TFs in the buffer, at the start and at the end of the buffer
  for (const int nOrbitsPerTF : {32, 128}) {
    for (const std::set<long>& lost : {std::set<long>{14}, std::set<long>{11}, std::set<long>{20}, std::set<long>{19, 20, 21, 22}, std::set<long>{12, 13, 14, 15, 16, 33}}) {
      const auto output = process(getTFs(1, 50, lost), 10, nOrbitsPerTF);
      BOOST_CHECK_EQUAL(output.size(), 5);
      int nMissing = 0;
      for (const auto& [tf, idcs] : output) {
        const long lastTF = (tf / 10) * 10; // sent with a later TF in case the last TF is lost
        nMissing += check(idcs, lastTF, 10, nOrbitsPerTF);
      }
      int nExpected = 0;
      for (const auto tf : lost) {
        nExpected += getFirstInterval(tf + 1, nOrbitsPerTF) - getFirstInterval(tf, nOrbitsPerTF);
      }
      BOOST_CHECK_EQUAL(nMissing, nExpected);

      // online the proxy on the FLPs injects empty messages for lost data
      nMissing = 0;
      for (const auto& [tf, idcs] : process(getTFs(1, 50), 10, nOrbitsPerTF, {}, lost)) {
        BOOST_CHECK_EQUAL(tf % 10, 0);
        nMissing += check(idcs, tf, 10, nOrbitsPerTF);
      }
      BOOST_CHECK_EQUAL(nMissing, nExpected);
    }

    // last IDCs of one TF are lost
    const auto output = process(getTFs(1, 50), 10, nOrbitsPerTF, {25});
    for (const auto& [tf, idcs] : output) {
      BOOST_CHECK_EQUAL(check(idcs, tf, 10, nOrbitsPerTF), tf == 30);
    }
  }
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_long_gap_and_reset)
{
  // long gap: data which can not be assigned anymore are not sent
  auto tfs = getTFs(1, 15);
  auto tfsAfterGap = getTFs(45, 70);
  tfs.insert(tfs.end(), tfsAfterGap.begin(), tfsAfterGap.end());
  auto output = process(tfs, 10, 128);
  BOOST_CHECK_EQUAL(output.size(), 4); // 10, 50, 60, 70
  for (const auto& [tf, idcs] : output) {
    BOOST_CHECK_EQUAL(check(idcs, tf, 10, 128) > 0, tf == 50);
  }

  // TF counter starts again
  tfs = getTFs(101, 115);
  const auto tfsNew = getTFs(1, 30);
  tfs.insert(tfs.end(), tfsNew.begin(), tfsNew.end());
  output = process(tfs, 10, 128);
  BOOST_CHECK_EQUAL(output.size(), 4); // 110, 10, 20, 30
  for (const auto& [tf, idcs] : output) {
    BOOST_CHECK_EQUAL(check(idcs, tf, 10, 128), 0);
  }
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_random)
{
  // random losses: position of all received data has to be correct, independent of the first received TF
  std::mt19937 gen(42);
  const auto rnd = [&gen](const int min, const int max) { return min + static_cast<int>(gen() % (max - min + 1)); }; // same numbers on all systems
  for (int iter = 0; iter < 200; ++iter) {
    const int nTFsBuffer = rnd(4, 40);
    const int lossRate = rnd(0, 40);
    const long firstTF = rnd(1, 100);
    std::set<long> lost;
    for (long tf = firstTF; tf < firstTF + 400; ++tf) {
      if (rnd(0, 99) < lossRate) {
        lost.emplace(tf);
      }
    }
    const auto tfs = getTFs(firstTF, firstTF + 400, lost);
    for (const auto& [tf, idcs] : process(tfs, nTFsBuffer, (iter % 2) ? 32 : 128)) {
      // the number of integration intervals of lost TFs is only known after receiving three TFs with different number of integration intervals.
      // If the last TF of the buffer is lost, the data are sent before the current TF is used
      const long lastTFUsed = (tf % nTFsBuffer == 0) ? tf : (tf - 1);
      std::set<long> received;
      for (const auto tfReceived : tfs) {
        if (tfReceived <= lastTFUsed) {
          received.emplace(tfReceived % 3);
        }
      }
      if (received.size() < 3) {
        continue;
      }
      check(idcs, (tf / nTFsBuffer) * nTFsBuffer, nTFsBuffer, (iter % 2) ? 32 : 128);
    }
  }
}

} // namespace o2::tpc
