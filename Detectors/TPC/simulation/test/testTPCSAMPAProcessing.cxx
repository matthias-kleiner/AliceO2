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

/// \file testSAMPAProcessing.cxx
/// \brief This task tests the SAMPAProcessing module of the TPC digitization
/// \author Andi Mathis, TU München, andreas.mathis@ph.tum.de

#define BOOST_TEST_MODULE Test TPC SAMPAProcessing
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCSimulation/SAMPAProcessing.h"
#include "TPCBaseRecSim/CDBInterface.h"

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <fairlogger/Logger.h>

namespace o2
{
namespace tpc
{

/// \brief Test of the conversion to ADC value
BOOST_AUTO_TEST_CASE(SAMPA_ADC_test)
{
  auto& cdb = CDBInterface::instance();
  cdb.setUseDefaults();
  auto& eleParam = ParameterElectronics::Instance();
  const SAMPAProcessing& sampa = SAMPAProcessing::instance();
  BOOST_CHECK_CLOSE(sampa.getADCvalue(1000.f),
                    1000.f * eleParam.ElectronCharge * 1.e15 * eleParam.ChipGain *
                      eleParam.ADCsaturation / eleParam.ADCdynamicRange,
                    1E-5);
}

/// \brief Test of the saturation effect
/// read in the file on which the spline for the SAMPA saturation are based and compare the final spline
/// to the contents of the file
BOOST_AUTO_TEST_CASE(SAMPA_saturation_test)
{
  auto& cdb = CDBInterface::instance();
  cdb.setUseDefaults();
  const SAMPAProcessing& sampa = SAMPAProcessing::instance();

  std::vector<float> ADCin = {{1.f, 50.f, 100.f, 1000.f, 1023.f, 1024.f, 2000.f, 10000.f}};
  std::vector<float> ADCout = {{1.f, 50.f, 100.f, 1000.f, 1023.f, 1023.f, 1023.f, 1023.f}};

  for (size_t i = 0; i < ADCin.size(); ++i) {
    BOOST_CHECK(sampa.getADCSaturation(ADCin[i]) == ADCout[i]);
  }
}

/// \brief Test of the comparison of the pedestals added to the signal with the ones subtracted in the CRU
BOOST_AUTO_TEST_CASE(SAMPA_pedestalShift_test)
{
  CalPad pedestals("Pedestals");
  CalPad pedestalsCRU("Pedestals");
  for (size_t iROC = 0; iROC < pedestals.getData().size(); ++iROC) {
    auto& roc = pedestals.getCalArray(iROC).getData();
    auto& rocCRU = pedestalsCRU.getCalArray(iROC).getData();
    for (size_t iPad = 0; iPad < roc.size(); ++iPad) {
      roc[iPad] = 77.25f;
      rocCRU[iPad] = 77.f;
      if (iPad % 10 == 0) {
        roc[iPad] = 0.f; // some pads without a pedestal are normal
      } else if (iPad % 10 == 1) {
        rocCRU[iPad] = 1023.f; // masked in the CRU
      }
    }
  }
  // sector 3: IROC without data, sector 5: OROC added twice
  auto& iroc = pedestals.getCalArray(3).getData();
  std::fill(iroc.begin(), iroc.end(), 0.f);
  for (auto& val : pedestals.getCalArray(5 + 36).getData()) {
    val *= 2;
  }

  for (int sector = 0; sector < 36; ++sector) {
    for (int stack = 0; stack < GEMSTACKSPERSECTOR; ++stack) {
      const float shift = SAMPAProcessing::getPedestalShift(pedestals, pedestalsCRU, sector, static_cast<GEMstack>(stack));
      const float expected = (sector == 3 && stack == IROCgem) ? 77.f : (sector == 5 && stack != IROCgem) ? 77.5f
                                                                                                          : 0.25f;
      BOOST_CHECK_CLOSE(shift, expected, 1E-3);
    }
  }
}

/// \brief Pads which give no digits must not be used in the comparison of the pedestals, pads which give digits always
BOOST_AUTO_TEST_CASE(SAMPA_pedestalShift_masked_test)
{
  for (const bool useDeadMap : {false, true}) {
    // 60% of the pads are masked, either with a pedestal of 1023 in the CRU or in the dead channel map
    for (const bool maskedAreGood : {false, true}) {
      CalPad pedestals("Pedestals");
      CalPad pedestalsCRU("Pedestals");
      CalDet<bool> deadMap("DeadMap");
      for (size_t iROC = 0; iROC < pedestals.getData().size(); ++iROC) {
        for (size_t iPad = 0; iPad < pedestals.getCalArray(iROC).getData().size(); ++iPad) {
          const bool masked = iPad % 10 < 6;
          pedestals.getCalArray(iROC).getData()[iPad] = (masked == maskedAreGood) ? 77.25f : 0.f;
          pedestalsCRU.getCalArray(iROC).getData()[iPad] = (masked && !useDeadMap) ? 1023.f : 77.f;
          deadMap.getCalArray(iROC).getData()[iPad] = masked && useDeadMap;
        }
      }
      for (int stack = 0; stack < GEMSTACKSPERSECTOR; ++stack) {
        const float shift = SAMPAProcessing::getPedestalShift(pedestals, pedestalsCRU, 7, static_cast<GEMstack>(stack), useDeadMap ? &deadMap : nullptr);
        BOOST_CHECK_CLOSE(shift, maskedAreGood ? 77.f : 0.25f, 1E-3);
      }

      // stack without any active pad
      for (auto& roc : deadMap.getData()) {
        std::fill(roc.getData().begin(), roc.getData().end(), true);
      }
      BOOST_CHECK_EQUAL(SAMPAProcessing::getPedestalShift(pedestals, pedestalsCRU, 7, IROCgem, &deadMap), 0.f);
    }
  }
}

// On non-x86_64 architectures, the vectorization code doesn't work and triggers
// an assertion error in Vc at runtime.
#ifdef __x86_64__
/// \brief Test of the Gamma4 function
BOOST_AUTO_TEST_CASE(SAMPA_Gamma4_test)
{
  auto& cdb = CDBInterface::instance();
  cdb.setUseDefaults();
  auto& eleParam = ParameterElectronics::Instance();
  const SAMPAProcessing& sampa = SAMPAProcessing::instance();
  float timeInit[4] = {0.1, 3.3, 1.f, 90.5};
  float startTimeInit[4] = {0.f, 3.f, 0.f, 90.f};
  float ADCinit[4] = {1.f, 50.f, 100.f, 100.f};
  Vc::float_v time;
  Vc::float_v startTime;
  Vc::float_v ADC;
  for (int i = 0; i < 4; ++i) {
    time[i] = timeInit[i];
    startTime[i] = startTimeInit[i];
    ADC[i] = ADCinit[i];
  }
  /// @todo here one should consider to load an exemplary wave form of a real SAMPA pulse (once available)
  /// and compare to the outcome of the Digitization
  Vc::float_v adcValue = 55.f * ADC * Vc::exp(-4.f * (time - startTime) / eleParam.PeakingTime) *
                         (time - startTime) / eleParam.PeakingTime * (time - startTime) /
                         eleParam.PeakingTime * (time - startTime) / eleParam.PeakingTime *
                         (time - startTime) / eleParam.PeakingTime;
  Vc::float_v signal = sampa.getGamma4(time, startTime, ADC);
  for (int i = 0; i < 4; ++i) {
    float currentSignal = signal[i];
    float currentADC = adcValue[i];
    BOOST_CHECK_CLOSE(currentSignal, currentADC, 1E-3);
  }
}
#endif

/// \brief Test of the digitization modes with zero suppression
/// the pedestal has to be added before it is subtracted, otherwise signals below the pedestal are lost
BOOST_AUTO_TEST_CASE(SAMPA_ZeroSuppression_test)
{
  auto& cdb = CDBInterface::instance();
  cdb.setUseDefaults();
  SAMPAProcessing& sampa = SAMPAProcessing::instance();
  const int sector = 0;
  const int pad = 1000;
  const float signal = 50.f;
  const float commonMode = 10.f;
  float pedestal = 0;
  float noise = 0;

  const float adcZS = sampa.makeSignal<DigitzationMode::ZeroSuppression>(signal, sector, pad, commonMode, pedestal, noise);
  BOOST_CHECK_SMALL(adcZS - (signal - commonMode + noise + pedestal - sampa.getPedestalCRU(sector, pad)), 1E-3f);

  const float adcZSCMCorr = sampa.makeSignal<DigitzationMode::ZeroSuppressionCMCorr>(signal, sector, pad, commonMode, pedestal, noise);
  BOOST_CHECK_SMALL(adcZSCMCorr - (signal + noise + pedestal - sampa.getPedestalCRU(sector, pad)), 1E-3f);

  // without signal the noise is suppressed
  const float adcEmpty = sampa.makeSignal<DigitzationMode::ZeroSuppression>(0.f, sector, pad, commonMode, pedestal, noise);
  BOOST_CHECK(adcEmpty == 0.f);
}

/// \brief Test of the conversion functions
BOOST_AUTO_TEST_CASE(SAMPA_Conversion_test)
{
  auto& cdb = CDBInterface::instance();
  cdb.setUseDefaults();
  auto& eleParam = ParameterElectronics::Instance();
  auto& detParam = ParameterDetector::Instance();
  static SAMPAProcessing& sampa = SAMPAProcessing::instance();
  BOOST_CHECK(sampa.getTimeBin(detParam.TPClength) == 0);
  BOOST_CHECK_CLOSE(sampa.getZfromTimeBin(0, Side::A), detParam.TPClength, 1E-6);
}
} // namespace tpc
} // namespace o2
