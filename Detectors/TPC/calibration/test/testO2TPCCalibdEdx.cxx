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

/// \file  testO2TPCCalibdEdx.cxx
/// \brief this task tests the fits of the time gain calibration: fits in snp, window of the Gaussian fits

#define BOOST_TEST_MODULE Test TPC CalibdEdx class
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCCalibration/CalibdEdx.h"
#include "TFile.h"
#include "THn.h"
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <unistd.h>

namespace o2::tpc
{

using Function = std::function<double(const StackID& stack, double tgl, double snp)>; // tgl divided by the maximum of the stack

constexpr int NBins = 12; // in tgl, and in snp if it is used
constexpr double Tolerance = 0.01;
constexpr double EntriesPerBin = 900; // 10800 entries per stack

/// \param dEdx position of the MIP peak
/// \param entries number of tracks for each bin in tgl and snp
/// \param tail additional tracks in the bin of this dE/dx
CalibdEdx makeCalib(const Function& dEdx, const Function& entries, bool fitSnp = false, int sectorThreshold = 1000, double tail = 0, double sigma = 0.08)
{
  CalibdEdx calib(70, 10, 90, NBins, fitSnp);
  calib.setSectorFitThreshold(sectorThreshold);
  calib.set1DFitThreshold(1000);
  calib.set2DFitThreshold(1000);

  std::unique_ptr<THnF> hist(calib.getRootHist());
  const auto axis = [&hist](CalibdEdx::Axis i) { return hist->GetAxis(i); };
  int bin[CalibdEdx::Size];
  for (int sector = 0; sector < SECTORSPERSIDE * SIDES; ++sector) {
    for (int type = 0; type < GEMSTACKSPERSECTOR; ++type) {
      const StackID stack{sector, static_cast<GEMstack>(type)};
      for (int iTgl = 1; iTgl <= axis(CalibdEdx::Tgl)->GetNbins(); ++iTgl) {
        for (int iSnp = 1; iSnp <= axis(CalibdEdx::Snp)->GetNbins(); ++iSnp) {
          const double tgl = axis(CalibdEdx::Tgl)->GetBinCenter(iTgl);
          const double snp = axis(CalibdEdx::Snp)->GetBinCenter(iSnp);
          const double mean = dEdx(stack, tgl, snp);
          const double norm = entries(stack, tgl, snp) * axis(CalibdEdx::dEdx)->GetBinWidth(1) / (std::sqrt(2 * M_PI) * sigma);
          for (int idEdx = 1; idEdx <= axis(CalibdEdx::dEdx)->GetNbins(); ++idEdx) {
            const double pull = (axis(CalibdEdx::dEdx)->GetBinCenter(idEdx) - mean) / sigma;
            const double counts = norm * std::exp(-0.5 * pull * pull) + (idEdx == axis(CalibdEdx::dEdx)->FindBin(tail) ? 0.9 * norm : 0.);
            for (int charge = 1; charge <= CHARGETYPES; ++charge) {
              bin[CalibdEdx::dEdx] = idEdx;
              bin[CalibdEdx::Tgl] = iTgl;
              bin[CalibdEdx::Snp] = iSnp;
              bin[CalibdEdx::Sector] = sector + 1;
              bin[CalibdEdx::Stack] = type + 1;
              bin[CalibdEdx::Charge] = charge;
              hist->SetBinContent(bin, std::round(counts));
            }
          }
        }
      }
    }
  }

  // the histogram can only be set from a file
  const std::string fileName = "testO2TPCCalibdEdx_" + std::to_string(getpid()) + ".root";
  {
    TFile file(fileName.data(), "RECREATE");
    file.WriteObject(&calib, "calib");
    file.WriteObject(hist.get(), "histogram_data");
  }
  auto result = CalibdEdx::readFromFile(fileName.data());
  std::remove(fileName.data());
  return result;
}

double getCorrection(const CalibdEdx& calib, const StackID& stack, double tgl, double snp = 0, ChargeType charge = ChargeType::Tot)
{
  return calib.getCalib().getCorrection(stack, charge, tgl * conf_dedx_corr::TglScale[stack.type], snp);
}

/// \return largest relative difference between the correction and the position of the peak for the selected stacks
double getLargestError(const CalibdEdx& calib, const Function& dEdx, const std::function<bool(const StackID&)>& select)
{
  double largest = 0;
  for (int sector = 0; sector < SECTORSPERSIDE * SIDES; ++sector) {
    for (int type = 0; type < GEMSTACKSPERSECTOR; ++type) {
      const StackID stack{sector, static_cast<GEMstack>(type)};
      for (const double tgl : {0.1, 0.5, 0.9}) {
        for (const auto charge : {ChargeType::Max, ChargeType::Tot}) {
          if (select(stack)) {
            largest = std::max(largest, std::abs(getCorrection(calib, stack, tgl, 0, charge) / dEdx(stack, tgl, 0) - 1));
          }
        }
      }
    }
  }
  return largest;
}

const StackID TestStack{5, OROC1gem};

BOOST_AUTO_TEST_CASE(CalibdEdx_fitSnp)
{
  const auto dEdx = [](const StackID&, double, double snp) { return 1 + 0.1 * snp; };
  auto calib = makeCalib(dEdx, [](const StackID&, double, double) { return EntriesPerBin / NBins; }, true);
  calib.finalize();
  BOOST_CHECK_EQUAL(calib.getCalib().getDims(), 2);
  for (const double snp : {-0.8, 0., 0.8}) {
    BOOST_CHECK_SMALL(getCorrection(calib, TestStack, 0.5, snp) / dEdx(TestStack, 0.5, snp) - 1, Tolerance);
  }
}

BOOST_AUTO_TEST_CASE(CalibdEdx_startWindow)
{
  // the window of the first Gaussian fit starts at 0.7 times the center of the bin with the maximum: 0.708 here.
  // The additional tracks are in the bin below, 0.680 - 0.703
  const double peak = 1.0114;
  const auto dEdx = [peak](const StackID&, double, double) { return peak; };
  auto calib = makeCalib(dEdx, [](const StackID&, double, double) { return EntriesPerBin; }, false, 1000, 0.69, 0.04);
  calib.finalize();
  BOOST_CHECK_SMALL(getLargestError(calib, dEdx, [](const StackID&) { return true; }), 1e-3);
}

} // namespace o2::tpc
