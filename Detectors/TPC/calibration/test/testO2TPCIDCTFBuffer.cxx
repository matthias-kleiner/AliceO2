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
#include "TPCCalibration/IDCIntervalBuffer.h"
#include <map>
#include <numeric>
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

/// \param newRun the run number is known and changes if the TF counter starts again
/// \return returns the data which are sent for all TFs: number of current TF, global index of the integration intervals
static std::map<long, std::vector<float>> process(const std::vector<long>& tfs, const int nTFsBuffer, const int nOrbitsPerTF, const std::set<long>& lostIDCs = {}, const std::set<long>& empty = {}, const bool newRun = false)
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

  long run = newRun;
  long lastTF = -1;
  for (const auto tf : tfs) {
    run += newRun && (tf < lastTF);
    lastTF = tf;
    if (buffer.startTF(tf, run)) {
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

  // TF counter starts again: no loss in case of a new run, otherwise the first TFs are skipped as they could also be late TFs
  tfs = getTFs(101, 115);
  const auto tfsNew = getTFs(1, 30);
  tfs.insert(tfs.end(), tfsNew.begin(), tfsNew.end());
  for (const bool newRun : {true, false}) {
    output = process(tfs, 10, 128, {}, {}, newRun);
    BOOST_CHECK_EQUAL(output.size(), 4); // 110, 10, 20, 30
    for (const auto& [tf, idcs] : output) {
      if (newRun || (tf != 10)) {
        BOOST_CHECK_EQUAL(check(idcs, tf, 10, 128), 0);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_late_and_repeated)
{
  // late TFs (from the last buffer and from an older one) and TFs which are received twice must not change the output
  const auto expected = process(getTFs(1, 60), 10, 32);
  for (const long tfLate : {10, 15, 20, 30, 38, 40, 45}) {
    auto tfs = getTFs(1, 60);
    tfs.insert(tfs.begin() + 45, tfLate); // after TF 45
    BOOST_CHECK(process(tfs, 10, 32) == expected);
  }

  // the last TF of the buffer is received twice, directly after each other
  auto tfs = getTFs(1, 60);
  tfs.insert(tfs.begin() + 40, 40);
  BOOST_CHECK(process(tfs, 10, 32) == expected);

  // known run number: many old TFs in a row are not a new start of the TF counter. A run number which is not known for one TF is not a new run
  const auto processRun = [](const std::vector<long>& tfs, const std::set<long>& noRun) {
    IDCTFBuffer buffer(10);
    std::map<long, std::vector<float>> output;
    for (const auto tf : tfs) {
      BOOST_CHECK(!buffer.startTF(tf, noRun.count(tf) ? 0 : 572693));
      buffer.add(CRUTEST, getIDCsTF(tf, 32));
      if (buffer.isComplete()) {
        const auto idcs = buffer.getIDCs(CRUTEST);
        for (std::size_t i = 0; i < idcs.size(); i += Mapper::PADSPERREGION[CRU(CRUTEST).region()]) {
          output[tf].emplace_back(idcs[i]);
        }
        buffer.clear();
      }
    }
    return output;
  };
  BOOST_CHECK(processRun(getTFs(1, 60), {25}) == expected);
  for (const long nRepeated : {9, 10, 11, 40}) {
    auto tfsRepeated = getTFs(1, 45);
    const auto repeated = getTFs(1, nRepeated);
    const auto tfsEnd = getTFs(46, 60);
    tfsRepeated.insert(tfsRepeated.end(), repeated.begin(), repeated.end());
    tfsRepeated.insert(tfsRepeated.end(), tfsEnd.begin(), tfsEnd.end());
    BOOST_CHECK(processRun(tfsRepeated, {}) == expected);
  }
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_short_TFs)
{
  // start of the data in the middle of a buffer, two of three TFs with the same number of integration intervals lost their last IDCs: the third one must not be cut
  const auto output = process(getTFs(393, 400), 400, 32, {393, 396});
  BOOST_CHECK_EQUAL(output.size(), 1);
  const long nReceived = getFirstInterval(401, 32) - getFirstInterval(393, 32) - 2;
  BOOST_CHECK_EQUAL(check(output.at(400), 400, 400, 32), getFirstInterval(401, 32) - getFirstInterval(1, 32) - nReceived);

  // TF which is received again with more data
  IDCTFBuffer buffer(10);
  for (long tf = 1; tf <= 10; ++tf) {
    buffer.startTF(tf);
    buffer.add(CRUTEST, getIDCsTF(tf, 32, (tf == 5) ? 1 : 0));
    buffer.add(CRUTEST, getIDCsTF(tf, 32));
  }
  const auto idcs = buffer.getIDCs(CRUTEST);
  BOOST_CHECK(std::none_of(idcs.begin(), idcs.end(), [](const float idc) { return idc == -1; }));
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_wrong_size)
{
  // one TF with too many integration intervals, e.g. due to a packet with a wrong orbit, must not change the size and the position of the other data
  for (const int nTFsBuffer : {1, 10}) {
    for (const int nOrbitsPerTF : {32, 128}) {
      IDCTFBuffer buffer(nTFsBuffer);
      for (long tf = 1; tf <= 60; ++tf) {
        BOOST_CHECK(!buffer.startTF(tf));
        auto idcs = getIDCsTF(tf, nOrbitsPerTF);
        if (tf == 25) {
          idcs.insert(idcs.end(), 2 * Mapper::PADSPERREGION[CRU(CRUTEST).region()], 1e6f);
        }
        buffer.add(CRUTEST, std::move(idcs));
        if (buffer.isComplete()) {
          const auto output = buffer.getIDCs(CRUTEST);
          std::vector<float> intervals;
          for (std::size_t i = 0; i < output.size(); i += Mapper::PADSPERREGION[CRU(CRUTEST).region()]) {
            intervals.emplace_back(output[i]);
          }
          BOOST_CHECK_EQUAL(check(intervals, tf, nTFsBuffer, nOrbitsPerTF), 0);
          buffer.clear();
        }
      }
    }
  }
}

/// send the data of several FLPs with the buffers to the aggregator and check the position in time as it is calculated in the distribute and factorize devices
/// \param lost lost TFs for each FLP
static void checkFLPsToAggregator(const std::vector<std::set<long>>& lost, const long nTFs, const int nTFsBuffer, const unsigned int timeframes)
{
  const int nOrbitsPerTF = 32;
  std::vector<uint32_t> crus(lost.size());
  std::iota(crus.begin(), crus.end(), 0);
  std::vector<IDCTFBuffer> buffers(lost.size(), IDCTFBuffer(nTFsBuffer));
  IDCIntervalBuffer intervals(crus, timeframes, nTFsBuffer, 12);
  const auto sendEmpty = [](unsigned int, unsigned int) {};
  bool firstMessage = true;
  int nSent = 0;
  int nReceived = 0;
  std::set<std::pair<long, uint32_t>> buffersSent; // last TF, CRU

  const auto send = [&](const long tfCurrent, const uint32_t cru) {
    const auto output = buffers[cru].getIDCs(cru);
    buffers[cru].clear();
    ++nSent;

    // distribute
    const long tf = IDCTFBuffer::getLastTFSent(tfCurrent, nTFsBuffer);
    if (firstMessage) {
      intervals.setFirstTF(tf);
      firstMessage = false;
    }
    const auto slot = intervals.startTF(tf, sendEmpty);
    if (!slot) {
      return;
    }
    nReceived += intervals.addCRU(*slot, cru);
    intervals.finishTF(*slot, sendEmpty);

    // factorize: first TF of the aggregation interval from the current TF, see setTimeStampCCDB()
    const long relTF = (tf - slot->firstTF) / nTFsBuffer;
    BOOST_CHECK_EQUAL(relTF, slot->relTF);
    const long startTF = tfCurrent - (relTF * nTFsBuffer + (nTFsBuffer - 1) + (tfCurrent - tf));
    BOOST_CHECK_EQUAL((startTF - 1) % (static_cast<long>(timeframes) * nTFsBuffer), 0);
    std::vector<float> values;
    for (std::size_t i = 0; i < output.size(); i += Mapper::PADSPERREGION[CRU(cru).region()]) {
      values.emplace_back(output[i]);
    }
    const long lastTF = startTF + (relTF + 1) * nTFsBuffer - 1;
    int nExpected = 0;
    for (const auto tfLost : lost[cru]) {
      if ((tfLost > lastTF - nTFsBuffer) && (tfLost <= lastTF)) {
        nExpected += getFirstInterval(tfLost + 1, nOrbitsPerTF) - getFirstInterval(tfLost, nOrbitsPerTF);
      }
    }
    BOOST_CHECK_EQUAL(check(values, lastTF, nTFsBuffer, nOrbitsPerTF), nExpected);
    BOOST_CHECK(buffersSent.emplace(lastTF, cru).second);
  };

  for (long tf = 1; tf <= nTFs; ++tf) {
    for (const auto cru : crus) {
      if (lost[cru].count(tf)) {
        continue;
      }
      if (buffers[cru].startTF(tf)) {
        send(tf, cru);
      }
      o2::pmr::vector<float> idcs;
      for (long interval = getFirstInterval(tf, nOrbitsPerTF); interval < getFirstInterval(tf + 1, nOrbitsPerTF); ++interval) {
        idcs.insert(idcs.end(), Mapper::PADSPERREGION[CRU(cru).region()], static_cast<float>(interval));
      }
      buffers[cru].add(cru, std::move(idcs));
      if (buffers[cru].isComplete()) {
        send(tf, cru);
      }
    }
  }
  BOOST_CHECK(nSent > 0);
  BOOST_CHECK_EQUAL(nSent, nReceived); // nothing which was sent by the FLPs is discarded

  // a buffer has to be sent if it contains data and if at least one TF from its last TF to the last but one TF of the next buffer was received
  for (const auto cru : crus) {
    const auto isReceived = [&](const long first, const long last) {
      for (long tf = first; tf <= std::min(last, nTFs); ++tf) {
        if (!lost[cru].count(tf)) {
          return true;
        }
      }
      return false;
    };
    for (long lastTF = nTFsBuffer; lastTF <= nTFs; lastTF += nTFsBuffer) {
      const bool expected = isReceived(lastTF - nTFsBuffer + 1, lastTF) && isReceived(lastTF, lastTF + nTFsBuffer - 1);
      BOOST_CHECK_EQUAL(buffersSent.count({lastTF, cru}), expected);
    }
  }
}

BOOST_AUTO_TEST_CASE(IDCTFBuffer_FLPs_to_aggregator)
{
  // last TF of the first buffer, of a later buffer and of the first buffer of the second aggregation interval lost on all or on some FLPs
  for (const std::set<long>& tfs : {std::set<long>{}, std::set<long>{10}, std::set<long>{10, 11, 12}, std::set<long>{10, 30}, std::set<long>{60}, std::set<long>{57, 58, 59, 60, 61}}) {
    checkFLPsToAggregator({tfs, tfs, tfs}, 200, 10, 5);
    checkFLPsToAggregator({tfs, {}, {}}, 200, 10, 5);
    checkFLPsToAggregator({{}, tfs, {40}}, 200, 10, 5);
  }

  // random losses. The first three TFs are needed to get the number of integration intervals
  std::mt19937 gen(42);
  for (int iter = 0; iter < 200; ++iter) {
    std::vector<std::set<long>> lost(4);
    for (long tf = 4; tf <= 400; ++tf) {
      const bool lostAll = (gen() % 100) < 5;
      for (auto& lostFLP : lost) {
        if (lostAll || ((gen() % 100) < 10)) {
          lostFLP.emplace(tf);
        }
      }
    }
    checkFLPsToAggregator(lost, 400, 5 + gen() % 20, 4 + gen() % 8);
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
