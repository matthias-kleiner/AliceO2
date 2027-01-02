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
#include "DataFormatsTPC/TrackCuts.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "TFile.h"
#include <cstdio>
#include <memory>
#include <string>
#include <unistd.h>

// the track ends closer to the central electrode than it starts
o2::tpc::TrackTPC makeLooper()
{
  o2::tpc::TrackTPC looper;
  looper.setZ(100.f);
  o2::track::TrackParCov outer;
  outer.setZ(50.f);
  looper.setOuterParam(std::move(outer));
  return looper;
}

BOOST_AUTO_TEST_CASE(ReadWriteROOTFile)
{
  const auto looper = makeLooper();
  const std::string fileName = "test_TrackCuts_" + std::to_string(getpid()) + ".root";
  {
    o2::tpc::TrackCuts cutsClusters; // the track has not enough clusters
    cutsClusters.setCutLooper(false);
    cutsClusters.setNClusMin(looper.getNClusters() + 1);
    o2::tpc::TrackCuts cuts;
    cuts.setCutLooper(false);
    TFile file(fileName.data(), "RECREATE");
    file.WriteObject(&cuts, "cuts");
    file.WriteObject(&cutsClusters, "cutsClusters");
  }
  TFile file(fileName.data());
  std::unique_ptr<o2::tpc::TrackCuts> cuts(file.Get<o2::tpc::TrackCuts>("cuts"));
  std::unique_ptr<o2::tpc::TrackCuts> cutsClusters(file.Get<o2::tpc::TrackCuts>("cutsClusters"));
  std::remove(fileName.data());
  BOOST_REQUIRE(cuts && cutsClusters);
  BOOST_CHECK(cuts->goodTrack(looper));
  BOOST_CHECK(!cutsClusters->goodTrack(looper));
}

BOOST_AUTO_TEST_CASE(CutLooper)
{
  const auto looper = makeLooper();
  o2::tpc::TrackCuts cuts;
  BOOST_CHECK(!cuts.goodTrack(looper)); // on by default
  cuts.setCutLooper(false);
  BOOST_CHECK(cuts.goodTrack(looper));
  cuts.setCutLooper(true);
  BOOST_CHECK(!cuts.goodTrack(looper));
}
