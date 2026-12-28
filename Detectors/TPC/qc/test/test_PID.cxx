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
#include "TList.h"
#include "TPCQC/PID.h"
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>
#include <vector>

BOOST_AUTO_TEST_CASE(ReadWriteROOTFile)
{
  o2::tpc::qc::PID pid;
}

namespace
{
/// track with a momentum of 0.5 GeV/c, clusters in all rows and the dE/dx of a MIP
o2::tpc::TrackTPC makeTrack(int charge, float alpha, float bz, o2::track::PID pid = o2::track::PID::Pion, bool cSide = false)
{
  const std::array<float, 5> par{1.f, 10.f, 0.1f, 0.1f, charge / 0.5f};
  const o2::track::TrackParCov inner(85.f, alpha, par, std::array<float, 15>{});
  auto outer = inner;
  outer.propagateTo(245.f, bz);
  outer.rotate(alpha + o2::constants::math::SectorSpanRad); // the outer parameters are usually in another sector

  o2::tpc::TrackTPC track;
  static_cast<o2::track::TrackParCov&>(track) = inner;
  track.setPID(pid);
  track.setOuterParam(std::move(outer));
  track.setClusterRef(0, 152);
  cSide ? track.setHasCSideClusters() : track.setHasASideClusters();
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

// tracks whose field can not be calculated are in the underflow of the sector histograms, and not in a normal sector
BOOST_AUTO_TEST_CASE(InvalidOuterParameters)
{
  using Track = o2::track::TrackParCov;
  const float nan = std::numeric_limits<float>::quiet_NaN();
  const std::vector<std::function<void(Track&)>> changes{
    [nan](Track& outer) { outer.setSnp(nan); },
    [](Track& outer) { outer.setSnp(1.0001f); },
    [nan](Track& outer) { outer.setX(nan); },
    [nan](Track& outer) { outer.setAlpha(nan); },
    [](Track& outer) { outer = Track(); }};
  for (const auto& change : changes) {
    for (const float x : {85.f, 90.f}) { // at 90 cm the first histogram needs no extrapolation
      auto track = makeTrack(1, 0.17f, 5.f);
      track.setX(x);
      auto outer = track.getOuterParam();
      change(outer);
      track.setOuterParam(std::move(outer));
      o2::tpc::qc::PID pid;
      pid.initializeHistograms();
      pid.processTrack(track, 1);
      for (const auto& name : {"hdEdxTotMIPVsSec", "hdEdxMaxMIPVsSec"}) {
        for (const auto& hist : pid.getMapOfHisto().at(name)) {
          const int nBins = hist->GetNbinsX();
          auto hist2D = dynamic_cast<TH2*>(hist.get());
          BOOST_REQUIRE(hist2D);
          BOOST_CHECK_EQUAL(hist2D->GetEntries(), 1);
          BOOST_CHECK_EQUAL(hist2D->Integral(0, 0, 0, -1), 1);         // underflow
          BOOST_CHECK_EQUAL(hist2D->Integral(1, nBins + 1, 0, -1), 0); // sectors and overflow
        }
      }
    }
  }
}

// merging the histograms with the PID hypothesis does not change the hypothesis
BOOST_AUTO_TEST_CASE(MergeHypothesis)
{
  std::array<o2::tpc::qc::PID, 3> parts;
  for (auto& part : parts) {
    part.setPIDCuts(60, 1., 10., 70., 0.05, 20., 0.45, 0.55, true, true);
    part.initializeHistograms();
    for (int i = 0; i < 5; ++i) {
      part.processTrack(makeTrack(1, 0.f, 5.f, o2::track::PID::Kaon), 1);
      part.processTrack(makeTrack(-1, 0.f, 5.f, o2::track::PID::Proton), 1);
    }
  }
  for (const auto& [name, id] : {std::pair{"hdEdxVspHypoPos", o2::track::PID::Kaon}, std::pair{"hdEdxVspHypoNeg", o2::track::PID::Proton}}) {
    auto& merged = parts[0].getMapOfHisto().at(name)[0];
    BOOST_CHECK_CLOSE(merged->GetMaximum(), id + 1., 1e-4);
    TList list;
    list.Add(parts[1].getMapOfHisto().at(name)[0].get());
    list.Add(parts[2].getMapOfHisto().at(name)[0].get());
    merged->Merge(&list);
    BOOST_CHECK_CLOSE(merged->GetMaximum(), id + 1., 1e-4);
    BOOST_CHECK_EQUAL(merged->GetEntries(), 15);
  }
}

// the MIP histograms against phi exist only for the whole TPC: one entry per track, also if regions are missing
BOOST_AUTO_TEST_CASE(MipsVsPhi)
{
  o2::tpc::qc::PID pid;
  pid.initializeHistograms();
  auto track = makeTrack(1, 0.17f, 5.f);
  pid.processTrack(track, 1);
  auto dEdx = track.getdEdx();
  dEdx.NHitsOROC3 = dEdx.NHitsSubThresholdOROC3 = 0;
  track.setdEdx(dEdx);
  pid.processTrack(track, 1);

  pid.processTrack(makeTrack(-1, 3.3f, 5.f, o2::track::PID::Pion, true), 1);

  const auto& hists = pid.getMapOfHisto();
  BOOST_CHECK_EQUAL(hists.at("hdEdxTotMIP")[0]->GetEntries(), 3);
  BOOST_CHECK_EQUAL(hists.at("hdEdxTotMIP")[4]->GetEntries(), 2);
  BOOST_CHECK_EQUAL(hists.at("hdEdxVsPhiMipsAside")[0]->GetEntries(), 2);
  BOOST_CHECK_EQUAL(hists.at("hdEdxVsPhiMipsCside")[0]->GetEntries(), 1);
}
