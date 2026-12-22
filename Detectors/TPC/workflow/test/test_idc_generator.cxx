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

/// \file  test_idc_generator.cxx
/// \brief generation of random IDCs (or IDCs loaded from a file) for testing the IDC workflows
///
/// \author  Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#include "TPCWorkflow/TPCIntegrateIDCSpec.h"
#include "TPCWorkflow/ProcessingHelpers.h"
#include "DetectorsRaw/HBFUtilsInitializer.h"
#include "DetectorsRaw/HBFUtils.h"

#include "Framework/ControlService.h"
#include "Algorithm/RangeTokenizer.h"
#include "TRandom.h"
#include "TKey.h"

#include <unistd.h>

using namespace o2::framework;

DataProcessorSpec generateIDCsCRU(int lane, const unsigned int maxTFs, const std::vector<uint32_t>& crus, const bool delay, const bool loadFromFile, const int dropTFsRandom, const std::vector<int>& rangeTFsDrop);

// we need to add workflow options before including Framework/runDataProcessing
void customize(std::vector<ConfigParamSpec>& workflowOptions)
{
  const std::string cruDefault = "0-" + std::to_string(o2::tpc::CRU::MaxCRU - 1);

  std::vector<ConfigParamSpec> options{
    {"crus", VariantType::String, cruDefault.c_str(), {"List of CRUs, comma separated ranges, e.g. 0-3,7,9-15"}},
    {"timeframes", VariantType::Int, 20, {"Number of TFs which will be produced"}},
    {"seed", VariantType::Int, 0, {"Seed for the random IDC generator."}},
    {"load-from-file", VariantType::Bool, false, {"load from file"}},
    {"idc-gen-lanes", VariantType::Int, 1, {"number of parallel lanes for generation of IDCs"}},
    {"idc-gen-time-lanes", VariantType::Int, 1, {"number of parallel lanes for generation of IDCs"}},
    {"delay", VariantType::Bool, false, {"Add delay for sending IDCs"}},
    {"dropTFsRandom", VariantType::Int, 0, {"Drop randomly whole TFs every dropTFsRandom TFs (for all CRUs)"}},
    {"dropTFsRange", VariantType::String, "", {"Drop range of TFs"}},
    {"hbfutils-config", VariantType::String, "hbfutils", {"config file for HBFUtils (or none) to get number of orbits per TF"}},
    {"configKeyValues", VariantType::String, "", {"Semicolon separated key=value strings"}}};
  o2::raw::HBFUtilsInitializer::addConfigOption(options);
  std::swap(workflowOptions, options);
}

void customize(std::vector<o2::framework::CallbacksPolicy>& policies)
{
  o2::raw::HBFUtilsInitializer::addNewTimeSliceCallback(policies);
}

#include "Framework/runDataProcessing.h"

WorkflowSpec defineDataProcessing(ConfigContext const& config)
{
  const auto tpcCRUs = o2::RangeTokenizer::tokenize<int>(config.options().get<std::string>("crus"));
  const auto rangeTFsDrop = o2::RangeTokenizer::tokenize<int>(config.options().get<std::string>("dropTFsRange"));
  o2::conf::ConfigurableParam::updateFromString(config.options().get<std::string>("configKeyValues"));
  const auto nCRUs = tpcCRUs.size();
  const auto timeframes = static_cast<unsigned int>(config.options().get<int>("timeframes"));
  const auto seed = static_cast<unsigned int>(config.options().get<int>("seed"));
  const auto idcgenlanes = static_cast<unsigned int>(config.options().get<int>("idc-gen-lanes"));
  const auto idcgentimelanes = static_cast<unsigned int>(config.options().get<int>("idc-gen-time-lanes"));
  const auto delay = static_cast<unsigned int>(config.options().get<bool>("delay"));
  const int dropTFsRandom = config.options().get<int>("dropTFsRandom");
  const bool loadFromFileGen = config.options().get<bool>("load-from-file");
  gRandom->SetSeed(seed);

  WorkflowSpec workflow;
  for (int ilane = 0; ilane < idcgenlanes; ++ilane) {
    const auto crusPerLane = nCRUs / idcgenlanes + ((nCRUs % idcgenlanes) != 0);
    const auto first = tpcCRUs.begin() + ilane * crusPerLane;
    if (first >= tpcCRUs.end()) {
      break;
    }
    const auto last = std::min(tpcCRUs.end(), first + crusPerLane);
    const std::vector<uint32_t> rangeCRUs(first, last);
    workflow.emplace_back(timePipeline(generateIDCsCRU(ilane, timeframes, rangeCRUs, delay, loadFromFileGen, dropTFsRandom, rangeTFsDrop), idcgentimelanes));
  }

  auto& hbfu = o2::raw::HBFUtils::Instance();
  long startTime = hbfu.startTime > 0 ? hbfu.startTime : std::chrono::time_point_cast<std::chrono::milliseconds>(std::chrono::system_clock::now()).time_since_epoch().count();
  o2::conf::ConfigurableParam::updateFromString(fmt::format("HBFUtils.startTime={}", startTime).data());
  o2::raw::HBFUtilsInitializer hbfIni(config, workflow);

  return workflow;
}

DataProcessorSpec generateIDCsCRU(int lane, const unsigned int maxTFs, const std::vector<uint32_t>& crus, const bool delay, const bool loadFromFile, const int dropTFsRandom, const std::vector<int>& rangeTFsDrop)
{
  using timer = std::chrono::high_resolution_clock;

  std::array<std::vector<float>, CRU::MaxCRU> mIDCs{};
  if (loadFromFile) {
    TFile fInp("IDCGroup.root", "READ");
    for (TObject* keyAsObj : *fInp.GetListOfKeys()) {
      const auto key = dynamic_cast<TKey*>(keyAsObj);
      LOGP(info, "Key name: {} Type: {}", key->GetName(), key->GetClassName());
      std::vector<float>* idcData = (std::vector<float>*)fInp.Get(key->GetName());
      std::string name = key->GetName();
      const auto pos = name.find_last_of('_') + 1;
      const int cru = std::stoi(name.substr(pos, name.length()));
      mIDCs[cru] = *idcData;
      LOGP(info, "Loaded {} IDCs from file for CRU {}", mIDCs[cru].size(), cru);
      delete idcData;
    }
  }

  std::vector<OutputSpec> outputSpecs;
  outputSpecs.reserve(crus.size());
  for (const auto& cru : crus) {
    const o2::header::DataHeader::SubSpecificationType subSpec{cru << 7};
    outputSpecs.emplace_back(ConcreteDataMatcher{gDataOriginTPC, TPCIntegrateIDCDevice::getDataDescription(TPCIntegrateIDCDevice::IDCFormat::Sim), subSpec});
  }

  gRandom->SetSeed(42);
  return DataProcessorSpec{
    fmt::format("idc-generator-{:02}", lane).data(),
    Inputs{},
    outputSpecs,
    AlgorithmSpec{
      [maxTFs, delay, cruStart = crus.front(), cruEnde = crus.back(), mIDCs, dropTFsRandom, rangeTFsDrop](ProcessingContext& ctx) {
        const auto tf = processing_helpers::getCurrentTF(ctx);

        if (!rangeTFsDrop.empty()) {
          if (tf >= rangeTFsDrop.front() && tf <= rangeTFsDrop.back()) {
            LOGP(info, "Dropping TF as specified from range: {}", tf);
            return;
          }
        }

        if (dropTFsRandom && !gRandom->Integer(dropTFsRandom)) {
          LOGP(info, "Dropping TF: {}", tf);
          return;
        }

        auto start = timer::now();
        // the integration of 12 orbits is not synchronized to the TFs: 10 or 11 integration intervals for 128 orbits per TF, 2 or 3 for 32 orbits per TF
        const long nOrbitsPerIDC = 12;                                             // integration interval in units of orbits per IDC
        const long nOrbitsPerTF = o2::raw::HBFUtils::Instance().getNOrbitsPerTF(); // number of orbits per TF, can be set with HBFUtils.nHBFPerTF
        const unsigned int intervals = ((tf + 1) * nOrbitsPerTF) / nOrbitsPerIDC - (tf * nOrbitsPerTF) / nOrbitsPerIDC;
        const bool generateIDCs = mIDCs.front().empty();
        const float irVar = 1 + 0.1 * std::sin(tf * 0.0035); // IR variations

        std::vector<int> intervalsRand;
        std::vector<float> normFac;
        intervalsRand.reserve(intervals);
        normFac.reserve(intervals);
        const int nIntervalsMax = generateIDCs ? intervals : (mIDCs[0].size() / o2::tpc::Mapper::PADSPERREGION[0]);
        const float globalScaling = gRandom->Gaus(1, 0.2);
        for (int i = 0; i < intervals; ++i) {
          intervalsRand.emplace_back(gRandom->Integer(nIntervalsMax));
          normFac.emplace_back(globalScaling + gRandom->Gaus(1, 0.02));
        }

        for (uint32_t icru = cruStart; icru <= cruEnde; ++icru) {
          o2::tpc::CRU cruTmp(icru);
          const unsigned int nPads = o2::tpc::Mapper::PADSPERREGION[cruTmp.region()];
          const int cru = (icru + tf * Mapper::NREGIONS) % o2::tpc::CRU::MaxCRU; // shuffle CRUs
          o2::pmr::vector<float> idcs;
          idcs.reserve(generateIDCs ? o2::tpc::Mapper::PADSPERREGION[cruTmp.region()] : mIDCs[cru].size());
          const int nIntervals = intervalsRand.size();
          for (int interval = 0; interval < nIntervals; ++interval) {
            const int offset = intervalsRand[interval] * nPads;
            for (int iPad = 0; iPad < nPads; ++iPad) {
              if (generateIDCs) {
                idcs.emplace_back(irVar * gRandom->Gaus(10, 20) / normFac[interval]);
              } else {
                idcs.emplace_back(irVar * mIDCs[cru][offset + iPad] / normFac[interval]);
              }
            }
          }
          ctx.outputs().adoptContainer(Output{gDataOriginTPC, TPCIntegrateIDCDevice::getDataDescription(TPCIntegrateIDCDevice::IDCFormat::Sim), o2::header::DataHeader::SubSpecificationType{icru << 7}}, std::move(idcs));
        }

        if (delay) {
          auto stop = timer::now();
          auto milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(stop - start);
          float totalTime = milliseconds.count();
          const int sleepTime = (totalTime < intervals) ? (intervals - totalTime) : 0;
          if (!(tf % 100)) {
            LOGP(info, "time: {}  for {} intervals (ms): sleep for {} for TF: {}", totalTime, intervals, sleepTime, tf);
          }
          std::this_thread::sleep_for(std::chrono::milliseconds(sleepTime));
        }

        if (tf >= (maxTFs - 1)) {
          ctx.services().get<ControlService>().readyToQuit(QuitRequest::Me);
        }
      }}};
}
