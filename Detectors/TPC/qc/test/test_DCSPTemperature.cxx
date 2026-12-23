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
#include "DataFormatsTPC/Defs.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TPCQC/DCSPTemperature.h"
#include "TROOT.h"
#include <cmath>
#include <memory>
#include <vector>

BOOST_AUTO_TEST_CASE(ReadWriteROOTFile)
{
  o2::tpc::qc::DCSPTemperature temp;
}

// each update replaces the content of the canvases
BOOST_AUTO_TEST_CASE(SeveralUpdates)
{
  gROOT->SetBatch();
  o2::tpc::qc::DCSPTemperature temp;
  temp.initializeCanvases();

  std::vector<std::unique_ptr<o2::tpc::dcs::Temperature>> data;
  for (int update = 1; update <= 3; ++update) {
    data.emplace_back(std::make_unique<o2::tpc::dcs::Temperature>());
    data.back()->statsA.fill(1000 * update, {20.f, 0.f, 0.f});
    data.back()->statsC.fill(1000 * update, {20.f, 0.f, 0.f});
    for (auto& sensor : data.back()->raw) {
      sensor.fill(1000 * update, 20.f);
    }
    temp.processData(data);

    auto canvas = temp.getCanvases().at(0);
    BOOST_CHECK_EQUAL(canvas->GetListOfPrimitives()->GetEntries(), 6);
    for (int iPad = 1; iPad <= 6; ++iPad) {
      int nGraphs = 0;
      for (auto object : *canvas->GetPad(iPad)->GetListOfPrimitives()) {
        if (auto graph = dynamic_cast<TGraph*>(object)) {
          ++nGraphs;
          BOOST_CHECK_EQUAL(graph->GetN(), update);
        }
      }
      BOOST_CHECK_EQUAL(nGraphs, 1);
    }
  }
}
