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

#define BOOST_TEST_MODULE Test TPC QC
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "CommonConstants/MathConstants.h"
#include "DataFormatsTPC/Defs.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "TH2.h"
#include "TPCQC/PID.h"
#include <array>
#include <cmath>
#include <utility>

BOOST_AUTO_TEST_CASE(ReadWriteROOTFile)
{
  o2::tpc::qc::PID pid;
}

namespace
{
/// track with a momentum of 0.5 GeV/c, clusters in all rows and the dE/dx of a MIP
o2::tpc::TrackTPC makeTrack(int charge, float alpha, float bz)
{
  const std::array<float, 5> par{1.f, 10.f, 0.1f, 0.1f, charge / 0.5f};
  const o2::track::TrackParCov inner(85.f, alpha, par, std::array<float, 15>{});
  auto outer = inner;
  outer.propagateTo(245.f, bz);
  outer.rotate(alpha + o2::constants::math::SectorSpanRad); // the outer parameters are usually in another sector

  o2::tpc::TrackTPC track;
  static_cast<o2::track::TrackParCov&>(track) = inner;
  track.setOuterParam(std::move(outer));
  track.setClusterRef(0, 152);
  track.setHasASideClusters();
  o2::tpc::dEdxInfo dEdx;
  dEdx.dEdxTotTPC = dEdx.dEdxTotIROC = dEdx.dEdxTotOROC1 = dEdx.dEdxTotOROC2 = dEdx.dEdxTotOROC3 = 50.f;
  dEdx.dEdxMaxTPC = dEdx.dEdxMaxIROC = dEdx.dEdxMaxOROC1 = dEdx.dEdxMaxOROC2 = dEdx.dEdxMaxOROC3 = 50.f;
  dEdx.NHitsIROC = dEdx.NHitsSubThresholdIROC = 63;
  dEdx.NHitsOROC1 = dEdx.NHitsSubThresholdOROC1 = 34;
  dEdx.NHitsOROC2 = dEdx.NHitsSubThresholdOROC2 = 30;
  dEdx.NHitsOROC3 = dEdx.NHitsSubThresholdOROC3 = 25;
  track.setdEdx(dEdx);
  return track;
}
} // namespace

// the position of the track in the sector histograms is the one in the field of the run
BOOST_AUTO_TEST_CASE(Sector)
{
  constexpr std::array<float, 5> xRoc{90.f, 108.475f, 151.7f, 188.8f, 227.65f};
  for (const float bz : {-5.f, -2.f, 0.f, 2.f, 5.f}) {
    for (const int charge : {-1, 1}) {
      for (const float alpha : {0.17f, 3.3f, 6.1f}) {
        const auto track = makeTrack(charge, alpha, bz);
        o2::tpc::qc::PID pid;
        pid.initializeHistograms();
        pid.processTrack(track, 1);
        for (size_t iRoc = 0; iRoc < xRoc.size(); ++iRoc) {
          bool ok = false;
          float phi = track.getXYZGloAt(xRoc[iRoc], bz, ok).Phi();
          BOOST_REQUIRE(ok);
          phi += phi < 0 ? o2::constants::math::TwoPI : 0.f;
          const auto& hist = pid.getMapOfHisto().at("hdEdxTotMIPVsSec")[iRoc];
          BOOST_CHECK_EQUAL(hist->GetEntries(), 1);
          BOOST_CHECK_SMALL(hist->GetMean(1) - 18. * phi / o2::constants::math::TwoPI, 1e-3);
        }
      }
    }
  }
}
