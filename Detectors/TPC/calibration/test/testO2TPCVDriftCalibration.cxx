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

/// \file testO2TPCVDriftCalibration.cxx
/// \brief test of the averages and the fit used for the drift velocity calibration

#define BOOST_TEST_MODULE Test TPC drift velocity calibration
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK

#include <boost/test/unit_test.hpp>
#include <cmath>
#include <vector>
#include "TPCCalibration/CalibLaserTracks.h"
#include "TPCCalibration/TPCVDriftTglCalibration.h"
#include "TPCCalibration/VDriftHelper.h"

using namespace o2::tpc;
using Data = std::vector<o2::dataformats::Triplet<float, float, float>>;

/// data of one TF: drift velocity and T/P, time offset, one track
Data makeTF(float vDrift, float tp, float tOffset = 1.f)
{
  return Data{{vDrift, vDrift, tp}, {tOffset, tOffset, -999.f}, {0.5f, 0.5f, 0.f}};
}

BOOST_AUTO_TEST_CASE(VDriftTgl_mergeSlots)
{
  // the averages must not depend on whether the TFs were filled in one slot or merged from two
  TPCVDTglContainer previous(20, 2, 50, 0.15), slot(20, 2, 50, 0.15), all(20, 2, 50, 0.15);
  auto fill = [&all](TPCVDTglContainer& cont, const Data& data, int n) {
    for (int i = 0; i < n; ++i) {
      cont.fill(data);
      all.fill(data);
    }
  };
  fill(previous, makeTF(2.60f, 0.300f), 100);
  fill(slot, makeTF(2.62f, 0.302f), 1);
  slot.merge(&previous);
  fill(slot, makeTF(2.62f, 0.302f), 9);

  BOOST_CHECK_EQUAL(slot.entries, 110);
  BOOST_CHECK_EQUAL(slot.nTFProc, 110);
  BOOST_CHECK_CLOSE(slot.driftVFullMean, all.driftVFullMean, 1e-3);
  BOOST_CHECK_CLOSE(slot.tp, all.tp, 1e-3);

  const TPCVDTglContainer copy(slot);
  BOOST_CHECK_EQUAL(copy.nTFProc, slot.nTFProc);
}

BOOST_AUTO_TEST_CASE(VDriftTgl_missingTP)
{
  TPCVDTglContainer cont(20, 2, 50, 0.15);
  for (int i = 0; i < 100; ++i) {
    cont.fill(makeTF(2.6f, (i % 10) ? 0.300f : 0.f));
  }
  BOOST_CHECK_CLOSE(cont.tp, 0.300f, 1e-3);

  TPCVDTglContainer noTP(20, 2, 50, 0.15);
  noTP.fill(makeTF(2.6f, 0.f));
  BOOST_CHECK_EQUAL(noTP.tp, 0.f);
  cont.merge(&noTP);
  BOOST_CHECK_CLOSE(cont.tp, 0.300f, 1e-3);
}

BOOST_AUTO_TEST_CASE(VDriftTgl_newRun)
{
  TPCVDriftTglCalibration calib(20, 2, 50, 0.15, 600, 0, 0.1, 100);
  calib.reset();
  calib.emplaceNewSlot(true, 0, 10).getContainer()->fill(makeTF(2.6f, 0.3f, 1.0f));
  BOOST_CHECK_EQUAL(TPCVDTglContainer::tOffsetRef, 1.0f);
  calib.reset();
  calib.emplaceNewSlot(true, 0, 10).getContainer()->fill(makeTF(2.65f, 0.3f, 0.4f));
  BOOST_CHECK_EQUAL(TPCVDTglContainer::tOffsetRef, 0.4f);
  BOOST_CHECK_EQUAL(TPCVDTglContainer::driftVRef, 2.65f);
}

BOOST_AUTO_TEST_CASE(VDriftTgl_sparseSlices)
{
  // slope 0.01 in the well filled slices. Slices with entries in 1 or 2 bins only must not change the result
  const double slope = 0.01;
  auto correction = [slope](bool sparse) {
    TPCVDriftTglCalibration calib(20, 2, 50, 0.15, 600, 0, 0.1, 100);
    calib.reset();
    auto& slot = calib.emplaceNewSlot(true, 0, 10);
    Data data{{2.6f, 2.6f, 0.3f}, {1.f, 1.f, -999.f}};
    auto add = [&data](double tgl, double dTgl, int n) { data.insert(data.end(), n, {float(tgl), float(tgl - dTgl), 0.f}); };
    for (int iTgl = 0; iTgl < 10; ++iTgl) {
      const double tgl = -0.9 + 0.2 * iTgl;
      for (int iBin = 0; iBin < 50; ++iBin) {
        const double dTgl = -0.147 + 0.006 * iBin;
        add(tgl, dTgl, int(std::round(2000 * std::exp(-0.5 * std::pow((dTgl - slope * tgl) / 0.008, 2)))));
      }
    }
    if (sparse) {
      add(-1.1, 0.051, 5);
      add(-1.3, 0.057, 3);
      add(-1.3, 0.063, 3);
    }
    slot.getContainer()->fill(data);
    calib.finalizeSlot(slot);
    BOOST_REQUIRE_EQUAL(calib.getVDPerSlot().size(), 1);
    return calib.getVDPerSlot()[0].corrFact;
  };
  BOOST_CHECK_CLOSE(correction(false), 1. / (1. - slope), 0.02);
  BOOST_CHECK_EQUAL(correction(true), correction(false));
}

BOOST_AUTO_TEST_CASE(Laser_missingTP)
{
  const std::vector<TrackTPC> tracks(1);
  CalibLaserTracks calib, other;
  for (int i = 0; i < 100; ++i) {
    calib.fill(tracks, (i % 10) ? 0.300f : 0.f);
  }
  other.fill(tracks, 0.f);
  calib.merge(&other); // no TF with T/P
  CalibLaserTracks last;
  last.fill(tracks, 0.310f);
  calib.merge(&last);
  calib.finalize();
  BOOST_CHECK_EQUAL(calib.getCalibData().processedTFs, 102);
  BOOST_CHECK_CLOSE(calib.getCalibData().tp, (90 * 0.300f + 0.310f) / 91, 1e-3);
}

/// access to the functions which are called for each TF
struct TestVDriftHelper : public VDriftHelper {
  /// T/P values, one per minute, 0: no pressure
  void setTP(const std::vector<float>& values, long start)
  {
    std::pair<std::vector<float>, std::vector<ULong64_t>> temperature, pressure;
    for (size_t i = 0; i < values.size(); ++i) {
      temperature.first.emplace_back(293.f);
      pressure.first.emplace_back(values[i] > 0 ? 293.f / values[i] : 0.f);
      temperature.second.emplace_back(start + i * 60000);
      pressure.second.emplace_back(start + i * 60000);
    }
    mPTHelper.setTemperature(temperature, temperature);
    mPTHelper.setPressure(pressure);
  }
  bool extractTP(VDriftCorrFact& vd) { return extractTPForVDrift(vd, 60000); }
};

BOOST_AUTO_TEST_CASE(VDriftHelper_missingTP)
{
  // reference T/P of a drift object without T/P: times without pressure do not count
  constexpr long Start = 1760000000000;
  VDriftCorrFact vd;
  vd.refVDrift = 2.6f;
  vd.firstTime = Start;
  vd.lastTime = Start + 6 * 60000;

  TestVDriftHelper helper;
  for (const auto& values : {std::vector<float>(7, 0.300f), std::vector<float>{0.300f, 0.300f, 0.f, 0.300f, 0.f, 0.f, 0.300f}}) {
    helper.setTP(values, Start);
    vd.refTP = 0.f;
    BOOST_CHECK(helper.extractTP(vd));
    BOOST_CHECK_CLOSE(vd.refTP, 0.300f, 1e-3);
  }

  // no pressure at all: no reference
  helper.setTP(std::vector<float>(7, 0.f), Start);
  vd.refTP = 0.f;
  BOOST_CHECK(!helper.extractTP(vd));
  BOOST_CHECK_EQUAL(vd.refTP, 0.f);
}
