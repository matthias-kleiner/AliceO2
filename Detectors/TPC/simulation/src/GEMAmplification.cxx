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

/// \file GEMAmplification.cxx
/// \brief Implementation of the GEM amplification
/// \author Andi Mathis, TU München, andreas.mathis@ph.tum.de

#include "TPCSimulation/GEMAmplification.h"
#include <TStopwatch.h>
#include "MathUtils/CachingTF1.h"
#include <TFile.h>
#include <TNamed.h>
#include "TPCBaseRecSim/CDBInterface.h"
#include <fstream>
#include "Framework/Logger.h"
#include <filesystem>
#include <memory>
#include <string>
#include <system_error>
#include <vector>
#include <unistd.h>
#include <fmt/format.h>

using namespace o2::tpc;
using namespace o2::math_utils;
using boost::format;

GEMAmplification::GEMAmplification(TRandom* rng)
  : mRandomGaus(RandomRing<>::RandomType::Gaus, rng),
    mRandomFlat(RandomRing<>::RandomType::Flat, rng),
    // the gain rings are refilled from the Polya distributions below; with an explicit generator they start empty
    mGain{RandomRing<>(rng ? RandomRing<>::RandomType::CustomTF1 : RandomRing<>::RandomType::Gaus),
          RandomRing<>(rng ? RandomRing<>::RandomType::CustomTF1 : RandomRing<>::RandomType::Gaus),
          RandomRing<>(rng ? RandomRing<>::RandomType::CustomTF1 : RandomRing<>::RandomType::Gaus),
          RandomRing<>(rng ? RandomRing<>::RandomType::CustomTF1 : RandomRing<>::RandomType::Gaus)},
    mGainFullStack(rng ? RandomRing<>::RandomType::CustomTF1 : RandomRing<>::RandomType::Gaus)
{
  updateParameters();

  TStopwatch watch;
  watch.Start();
  const float sigmaOverMu = mGasParam->SigmaOverMu;
  const float kappa = 1 / (sigmaOverMu * sigmaOverMu);
  boost::format polya("1/(TMath::Gamma(%1%)*%2%) * TMath::Power(x/%3%, %4%) * TMath::Exp(-x/%5%)");

  /// Definition of one polya distribution
  struct PolyaDefinition {
    std::string name;     ///< name in the cache file
    std::string formula;  ///< formula with the parameters
    double xMax;          ///< upper edge
    int nPoints;          ///< number of points used for sampling
    RandomRing<>* ring;   ///< ring to be filled
    CachingTF1* function; ///< the distribution
  };
  std::vector<PolyaDefinition> distributions;

  /// The polya distributions for the individual GEMs
  /// The large number of points dramatically alters the speed with which the filling is executed...
  /// without this, the distribution makes discrete steps at every int
  for (int i = 0; i < 4; ++i) {
    float s = mGEMParam->AbsoluteGain[i] / kappa;
    polya % kappa % s % s % (kappa - 1) % s;
    distributions.push_back({fmt::format("func{}", i), polya.str(), 10.f * mGEMParam->AbsoluteGain[i], 100000, &mGain[i], nullptr});
  }

  /// The polya distribution for the full stack
  const float gainStack = mGEMParam->TotalGainStack;
  const float kappaStack = mGEMParam->KappaStack;
  const float effStack = mGEMParam->EfficiencyStack;
  // Correct for electron losses occurring when changing kappa and the efficiency
  const float sStack = gainStack / (kappaStack * effStack);
  polya % kappaStack % sStack % sStack % (kappaStack - 1) % sStack;
  distributions.push_back({"polyaStack", polya.str(), 25.f * gainStack, 50000, &mGainFullStack, nullptr});

  // the cache is only valid for the parameters it was made with, they are stored next to the distributions
  const char* polyaFileName = "tpc_polya.root";
  const char* definitionName = "definition";
  std::string definition;
  for (const auto& dist : distributions) {
    definition += fmt::format("{}: {}, xMax {}, points {}\n", dist.name, dist.formula, dist.xMax, dist.nPoints);
  }

  bool useCache = false;
  std::unique_ptr<TFile> cacheFile;
  if (std::filesystem::exists(polyaFileName)) {
    cacheFile.reset(TFile::Open(polyaFileName));
    if (cacheFile && !cacheFile->IsZombie()) {
      std::unique_ptr<TNamed> cachedDefinition(cacheFile->Get<TNamed>(definitionName));
      useCache = cachedDefinition && definition == cachedDefinition->GetTitle();
    }
    for (auto& dist : distributions) {
      if (useCache) {
        dist.function = cacheFile->Get<CachingTF1>(dist.name.data());
        useCache = dist.function != nullptr;
      }
    }
    if (!useCache) {
      LOG(info) << "TPC: GEM setup - the existing cache was made with other parameters or is not complete, it is replaced";
    }
  }
  LOG(info) << "TPC: GEM setup " << (useCache ? "from existing cache" : "- initialization from scratch");

  for (auto& dist : distributions) {
    if (!useCache) {
      delete dist.function;
      dist.function = new CachingTF1("polya", dist.formula.data(), 0, dist.xMax);
      dist.function->SetNpx(dist.nPoints);
    }
    dist.ring->initialize(*dist.function, rng);
  }

  if (!useCache) {
    // several processes can do this at the same time: write to an own file and move it, so that nobody reads an incomplete one
    const std::string tmpFileName = fmt::format("tpc_polya_{}.root", getpid());
    std::unique_ptr<TFile> outfile(TFile::Open(tmpFileName.data(), "RECREATE"));
    if (outfile && !outfile->IsZombie()) {
      bool written = true;
      for (const auto& dist : distributions) {
        written = (outfile->WriteTObject(dist.function, dist.name.data()) > 0) && written;
      }
      const TNamed definitionObject(definitionName, definition.data());
      written = (outfile->WriteTObject(&definitionObject, definitionName) > 0) && written;
      outfile->Close();
      written = written && !outfile->TestBit(TFile::kWriteError);
      std::error_code error;
      if (written) {
        std::filesystem::rename(tmpFileName, polyaFileName, error);
      }
      if (!written || error) {
        // e.g. disk full: keep the existing file, the distributions in memory are fine
        LOG(warning) << "TPC: could not write the GEM setup cache " << polyaFileName << (error ? ": " + error.message() : "");
        std::filesystem::remove(tmpFileName, error);
      }
    } else {
      LOG(warning) << "TPC: could not create the GEM setup cache " << tmpFileName;
    }
  }

  for (auto& dist : distributions) {
    delete dist.function;
  }
  watch.Stop();
  LOG(info) << "TPC: GEM setup (polya) took " << watch.CpuTime();
}

void GEMAmplification::setRandomRingPositions(TRandom& rng)
{
  mRandomGaus.setRandomPosition(rng);
  mRandomFlat.setRandomPosition(rng);
  for (auto& gain : mGain) {
    gain.setRandomPosition(rng);
  }
  mGainFullStack.setRandomPosition(rng);
}

void GEMAmplification::updateParameters(bool useGainMapMC)
{
  auto& cdb = CDBInterface::instance();
  mGEMParam = &(ParameterGEM::Instance());
  mGasParam = &(ParameterGas::Instance());
  mGainMap = useGainMapMC ? &(cdb.getGainMapMC()) : &(cdb.getGainMap());
}

int GEMAmplification::getStackAmplification(int nElectrons)
{
  /// We start with an arbitrary number of electrons given to the first amplification stage
  /// The amplification in the GEM stack is handled for each electron individually and the resulting amplified
  /// electrons are passed to the next amplification stage.
  const int nElectronsGEM1 = getSingleGEMAmplification(nElectrons, 0);
  const int nElectronsGEM2 = getSingleGEMAmplification(nElectronsGEM1, 1);
  const int nElectronsGEM3 = getSingleGEMAmplification(nElectronsGEM2, 2);
  const int nElectronsGEM4 = getSingleGEMAmplification(nElectronsGEM3, 3);
  return nElectronsGEM4;
}

int GEMAmplification::getEffectiveStackAmplification(int nElectrons)
{
  /// We start with an arbitrary number of electrons given to the first amplification stage
  /// The amplification in the GEM stack is handled for each electron individually and the amplification
  /// in the stack is handled in an effective manner
  int nElectronsGEM = 0;
  for (int i = 0; i < nElectrons; ++i) {
    if (mRandomFlat.getNextValue() > mGEMParam->EfficiencyStack) {
      continue;
    }
    nElectronsGEM += mGainFullStack.getNextValue();
  }
  return nElectronsGEM;
}

int GEMAmplification::getSingleGEMAmplification(int nElectrons, int GEM)
{
  /// The effective gain of the GEM foil is given by three components
  /// -# Collection of the electrons, which is related to the collection efficiency ε_coll
  /// -# Amplification of the charges in the GEM holes, which is related to the GEM absolute gain G_abs
  /// -# Extraction of the electrons, which is related to the extraction efficiency ε_extr
  /// The effective gain, and thus the overall amplification of the GEM is then given by
  /// G_eff  = ε_coll * G_abs * ε_extr
  /// Each of the three processes is handled by a sub-routine
  int collectionGEM = getElectronLosses(nElectrons, mGEMParam->CollectionEfficiency[GEM]);
  int amplificationGEM = getGEMMultiplication(collectionGEM, GEM);
  int extractionGEM = getElectronLosses(amplificationGEM, mGEMParam->ExtractionEfficiency[GEM]);
  return extractionGEM;
}

int GEMAmplification::getGEMMultiplication(int nElectrons, int GEM)
{
  /// Total charge multiplication in the GEM
  /// We take into account fluctuations of the avalanche process
  if (nElectrons < 1) {
    /// All electrons are lost in case none are given to the GEM
    return 0;
  } else if (nElectrons > 500) {
    /// For this condition the central limit theorem holds and we can approximate the amplification fluctuations by
    /// a Gaussian for all electrons
    /// The mean is given by nElectrons * G_abs and the width by sqrt(nElectrons) * Sigma/Mu (Polya) * G_abs
    return ((mRandomGaus.getNextValue() * std::sqrt(static_cast<float>(nElectrons)) *
             mGasParam->SigmaOverMu) +
            nElectrons) *
           mGEMParam->AbsoluteGain[GEM];
  } else {
    /// Otherwise we compute the gain fluctuations as the convolution of many single electron amplification
    /// fluctuations
    int electronsOut = 0;
    for (int i = 0; i < nElectrons; ++i) {
      electronsOut += mGain[GEM].getNextValue();
    }
    return electronsOut;
  }
}

int GEMAmplification::getElectronLosses(int nElectrons, float probability)
{
  /// Electrons losses due to collection or extraction processes
  float electronsFloat = static_cast<float>(nElectrons);
  if (nElectrons < 1 || probability < 0.00001) {
    /// All electrons are lost in case none are given to the GEM, or the probability is negligible
    return 0;
  } else if (probability > 0.99999) {
    /// For sufficiently large probabilities all electrons are passed further on
    return nElectrons;
  } else if (electronsFloat * probability >= 5.f && electronsFloat * (1.f - probability) >= 5.f) {
    /// Condition whether the binomial distribution can be approximated by a Gaussian with mean n*p+0.5 and
    /// width sqrt(n*p*(1-p))
    return (mRandomGaus.getNextValue() * std::sqrt(electronsFloat * probability * (1 - probability))) +
           electronsFloat * probability + 0.5;
  } else {
    /// Explicit handling of the probability for each individual electron
    int nElectronsOut = 0;
    for (int i = 0; i < nElectrons; ++i) {
      if (mRandomFlat.getNextValue() < probability) {
        ++nElectronsOut;
      }
    }
    return nElectronsOut;
  }
}
