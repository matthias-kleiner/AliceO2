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

/// \file CorrectdEdxOverlapsSpec.cxx
/// \brief Device which replaces the dE/dx of the TPC tracks by the one corrected for overlapping tracks

#include "TPCWorkflow/CorrectdEdxOverlapsSpec.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <memory>
#include <span>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include "DataFormatsParameters/GRPMagField.h"
#include "DataFormatsTPC/CalibdEdxCorrection.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "DataFormatsTPC/WorkflowHelper.h"
#include "GPUO2ExternalUser.h" // has to be the first GPU header
#include "CalibdEdxContainer.h"
#include "CalibdEdxTrackTopologyPol.h"
#include "DetectorsBase/GRPGeomHelper.h"
#include "Framework/CCDBParamSpec.h"
#include "Framework/ConfigParamRegistry.h"
#include "Framework/Logger.h"
#include "Framework/Task.h"
#include "GPUO2InterfaceUtils.h"
#include "GPUWorkflow/GPUWorkflowSpec.h"
#include "TPCBase/CalDet.h"
#include "TPCBase/FEEConfig.h"
#include "TPCBaseRecSim/CDBTypes.h"
#include "TPCBaseRecSim/DeadChannelMapCreator.h"
#include "TPCCalibration/CalculatedEdx.h"
#include "TPCCalibration/CorrectClusterIonTail.h"
#include "TPCCalibration/CorrectdEdxOverlaps.h"
#include "TPCCalibration/VDriftHelper.h"
#include "TPCFastTransformPOD.h"

using namespace o2::framework;
using o2::header::gDataOriginTPC;

namespace o2::tpc
{

class CorrectdEdxOverlapsDevice : public Task
{
 public:
  CorrectdEdxOverlapsDevice(std::shared_ptr<o2::base::GRPGeomRequest> request, const CorrectdEdxOverlapsConfig& config) : mGRPGeomRequest(request), mConfig(config) {}

  void init(InitContext& ic) final
  {
    o2::base::GRPGeomHelper::instance().setRequest(mGRPGeomRequest);
    const int nThreads = std::max(1, ic.options().get<int>("threads"));
    mOverlaps.setNThreads(nThreads);
    mIonTail.setNThreads(nThreads);
    for (int i = 0; i < nThreads; ++i) {
      mCalculators.emplace_back(std::make_unique<CalculatedEdx>())->setPropagateParams(true);
    }
    mDeadMapCreator.init();
    mDeadMapCreator.setSource(mConfig.deadMapSources < 0 ? SourcesDeadMap::All : static_cast<SourcesDeadMap>(mConfig.deadMapSources));
    if (mConfig.usePadWeights) {
      mCalib.setCorrectionCCDB(CalibsdEdx::CalPadWeights);
    }

    mSettings.clusterMask = ClusterFlags::ExcludeEdgeCl; // the correction needs the split clusters
    mSettings.calculateMax = false;                      // the one of the tracker stays
    mSettings.correctionMask = mSettings.correctionMask | CorrectionFlags::Overlaps;
    if (mConfig.usePadWeights) {
      mSettings.correctionMask = mSettings.correctionMask | CorrectionFlags::PadWeights;
    }
    LOGP(info, "Correcting the dE/dx for overlapping tracks with {} threads, {} weights of the pads, {} GEM stacks excluded, {} correction of the ion tail", nThreads, mConfig.usePadWeights ? "with" : "without", mConfig.excludedStacks.size(), mConfig.correctIonTail ? "with" : "without");
    if (mConfig.correctIonTail && mConfig.useMCTimeGain) {
      LOGP(warning, "Correction of the ion tail together with the time gain of MC: simulated clusters have an ion tail only if it was switched on in the digitisation");
    }
  }

  void run(ProcessingContext& pc) final
  {
    updateCalibration(pc);
    const auto start = std::chrono::steady_clock::now();
    const auto tracks = pc.inputs().get<gsl::span<TrackTPC>>("trackTPC");
    const auto references = pc.inputs().get<gsl::span<TPCClRefElem>>("trackTPCClRefs");
    const auto clusters = getWorkflowTPCInput(pc);
    const std::span<const TrackTPC> tracksIn{tracks.data(), tracks.size()};
    const std::span<const TPCClRefElem> referencesIn{references.data(), references.size()};
    auto tracksOut = pc.outputs().make<TrackTPC>(Output{gDataOriginTPC, "TRACKS", 0}, tracksIn.size());

    mOverlaps.setTPCVDrift(mVDriftHelper.getVDriftObject());
    const auto& clusterIndex = mConfig.correctIonTail ? mIonTail.process(clusters->clusterIndex) : clusters->clusterIndex;
    const std::chrono::duration<float> timeIonTail = std::chrono::steady_clock::now() - start;
    mOverlaps.process(clusterIndex, tracksIn, referencesIn);

    const auto& corrMap = o2::gpu::TPCFastTransformPOD::get(pc.inputs().get<const char*>("corrMap"));
    const float bz = o2::gpu::GPUO2InterfaceUtils::getNominalGPUBz(*o2::base::GRPGeomHelper::instance().getGRPMagField());
    for (auto& calculator : mCalculators) {
      calculator->setCalibration(mCalib);
      calculator->setTPCCorrMap(corrMap);
      calculator->setFieldNominalGPUBz(bz);
      calculator->setMembers(referencesIn, clusterIndex, tracksIn);
    }

    constexpr size_t Chunk = 500;
    std::atomic<size_t> next{0};
    std::atomic<size_t> nWithdEdx{0};
    std::atomic<size_t> nFailed{0};
    auto work = [&](CalculatedEdx& calculator) {
      const std::vector<dEdxSettings> settings{mSettings};
      std::vector<dEdxInfo> corrected;
      AverageOccupancy occupancy;
      size_t nWith = 0;
      size_t nFail = 0;
      for (size_t first = next.fetch_add(Chunk); first < tracksIn.size(); first = next.fetch_add(Chunk)) {
        for (size_t i = first; i < std::min(first + Chunk, tracksIn.size()); ++i) {
          auto track = tracksIn[i]; // is changed by the propagation
          calculator.calculatedEdxMultipleSettings(track, corrected, occupancy, settings, nullptr, mOverlaps.getOverlaps(i));
          tracksOut[i] = tracksIn[i];
          const auto& original = tracksIn[i].getdEdx();
          const bool failed = !CorrectdEdxOverlaps::setCorrecteddEdx(tracksOut[i], corrected[0], mConfig.keepOriginaldEdx);
          if (original.dEdxTotTPC > 0.f) {
            ++nWith;
            nFail += failed;
          }
        }
      }
      nWithdEdx += nWith;
      nFailed += nFail;
    };
    std::vector<std::thread> threads;
    for (size_t i = 1; i < mCalculators.size(); ++i) {
      threads.emplace_back(work, std::ref(*mCalculators[i]));
    }
    work(*mCalculators[0]);
    for (auto& thread : threads) {
      thread.join();
    }

    if (mConfig.correctIonTail && mIonTail.isNeeded()) {
      LOGP(info, "Ion tails subtracted from {} clusters in {:.2f} s, {:.4f} of the charge is left", clusterIndex.nClustersTotal, timeIonTail.count(), mIonTail.getRemainingCharge());
    }
    if (nWithdEdx == 0 && !tracksIn.empty()) {
      LOGP(error, "None of the {} tracks has a dE/dx from the tracker, which is needed for the correction (GPU_global.rundEdx)", tracksIn.size());
    }
    LOGP(info, "Corrected the dE/dx of {} tracks in {:.2f} s, {} tracks with a dE/dx from the tracker have none after the correction", tracksIn.size(), std::chrono::duration<float>(std::chrono::steady_clock::now() - start).count(), nFailed.load());
  }

  void finaliseCCDB(ConcreteDataMatcher& matcher, void* obj) final
  {
    using Maps = std::unordered_map<std::string, CalDet<float>>;
    if (o2::base::GRPGeomHelper::instance().finaliseCCDB(matcher, obj) || mVDriftHelper.accountCCDBInputs(matcher, obj)) {
      return;
    }
    // same objects and limits as in GPURecoWorkflowSpec::finaliseCCDBTPC
    if (matcher == ConcreteDataMatcher(gDataOriginTPC, "PADGAINFULL", 0)) {
      mCalib.setGainMap(*static_cast<const CalDet<float>*>(obj), 0.f, 2.f);
    } else if (matcher == ConcreteDataMatcher(gDataOriginTPC, "PADGAINRESIDUAL", 0)) {
      const auto& maps = *static_cast<const Maps*>(obj);
      const auto gainMap = maps.find("GainMap");
      if (gainMap != maps.end()) {
        mCalib.setGainMapResidual(gainMap->second);
      } else {
        LOGP(error, "No residual gain map in the calibration object, no residual gain is applied");
        mCalib.setDefaultResidualGainMap();
      }
      if (mConfig.usePadWeights) {
        const auto sigmaMap = maps.find("SigmaMap");
        mCalib.setPadWeights(sigmaMap != maps.end() ? &sigmaMap->second : nullptr, gainMap != maps.end() ? &gainMap->second : nullptr, mConfig.excludedStacks);
      }
    } else if (matcher == ConcreteDataMatcher(gDataOriginTPC, "PADTHRESHOLD", 0)) {
      mCalib.setZeroSupresssionThreshold(static_cast<const Maps*>(obj)->at("ThresholdMap"));
    } else if (matcher == ConcreteDataMatcher(gDataOriginTPC, "TOPOLOGYGAIN", 0)) {
      CalibdEdxTrackTopologyPol topology;
      topology.setFromContainer(*static_cast<const CalibdEdxTrackTopologyPolContainer*>(obj));
      mCalib.setPolTopologyCorrection(topology);
    } else if (matcher == ConcreteDataMatcher(gDataOriginTPC, "TIMEGAIN", 0)) {
      mCalib.setResidualCorrection(*static_cast<const CalibdEdxCorrection*>(obj));
    } else if (matcher == ConcreteDataMatcher(gDataOriginTPC, "IDCPADFLAGS", 0)) {
      mDeadMapCreator.setDeadChannelMapIDCPadStatus(*static_cast<const CalDet<PadFlags>*>(obj));
      mDeadMapCreator.finalizeDeadChannelMap();
      mCalib.setDeadChannelMap(mDeadMapCreator.getDeadChannelMap());
    } else if (matcher == ConcreteDataMatcher(gDataOriginTPC, "TPCRUNINFO", 0)) {
      const auto& feeConfig = *static_cast<const FEEConfig*>(obj);
      if (mDeadMapCreator.useSource(SourcesDeadMap::FEEConfig)) {
        mDeadMapCreator.setDeadChannelMapFEEConfig(feeConfig);
        mDeadMapCreator.finalizeDeadChannelMap();
        mCalib.setDeadChannelMap(mDeadMapCreator.getDeadChannelMap());
      }
      if (mConfig.correctIonTail) {
        mIonTail.setFEEConfig(feeConfig);
      }
    } else {
      return;
    }
    LOGP(info, "Updated TPC/{} from the CCDB", matcher.description.as<std::string>());
  }

 private:
  /// fetch the objects, which calls finaliseCCDB() for the new ones
  void updateCalibration(ProcessingContext& pc)
  {
    o2::base::GRPGeomHelper::instance().checkUpdates(pc);
    mVDriftHelper.extractCCDBInputs(pc);
    pc.inputs().get<CalibdEdxTrackTopologyPolContainer*>("tpctopologygain"); // before the threshold map, which is limited to the range of the topology correction
    pc.inputs().get<CalDet<float>*>("tpcgain");
    pc.inputs().get<std::unordered_map<std::string, CalDet<float>>*>("tpcgainresidual");
    pc.inputs().get<std::unordered_map<std::string, CalDet<float>>*>("tpcthreshold");
    pc.inputs().get<CalibdEdxCorrection*>("tpctimegain");
    if (mDeadMapCreator.useSource(SourcesDeadMap::IDCPadStatus)) {
      pc.inputs().get<CalDet<PadFlags>*>("tpcidcpadflags");
    }
    if (mConfig.correctIonTail || mDeadMapCreator.useSource(SourcesDeadMap::FEEConfig)) {
      pc.inputs().get<FEEConfig*>("tpcruninfo");
    }
  }

  std::shared_ptr<o2::base::GRPGeomRequest> mGRPGeomRequest;
  CorrectdEdxOverlapsConfig mConfig;
  dEdxSettings mSettings{};
  CorrectClusterIonTail mIonTail{};
  CorrectdEdxOverlaps mOverlaps{};
  CalibdEdxContainer mCalib{};                              ///< calibration used by all threads
  std::vector<std::unique_ptr<CalculatedEdx>> mCalculators; ///< one per thread
  VDriftHelper mVDriftHelper{};
  DeadChannelMapCreator mDeadMapCreator{};
};

DataProcessorSpec getCorrectdEdxOverlapsSpec(const CorrectdEdxOverlapsConfig& config)
{
  std::vector<InputSpec> inputs;
  inputs.emplace_back("trackTPC", gDataOriginTPC, o2::gpu::TracksBeforedEdxCorrection, 0, Lifetime::Timeframe);
  inputs.emplace_back("trackTPCClRefs", gDataOriginTPC, "CLUSREFS", 0, Lifetime::Timeframe);
  inputs.emplace_back("clusTPC", ConcreteDataTypeMatcher{gDataOriginTPC, "CLUSTERNATIVE"}, Lifetime::Timeframe);
  inputs.emplace_back("corrMap", gDataOriginTPC, "TPCCORRMAP", 0, Lifetime::Timeframe);
  // same objects as in GPURecoWorkflowSpec::inputs()
  const auto path = [](const CDBType type) { return CDBTypeMap.at(type); };
  inputs.emplace_back("tpcgain", gDataOriginTPC, "PADGAINFULL", 0, Lifetime::Condition, ccdbParamSpec(path(CDBType::CalPadGainFull)));
  inputs.emplace_back("tpcgainresidual", gDataOriginTPC, "PADGAINRESIDUAL", 0, Lifetime::Condition, ccdbParamSpec(path(CDBType::CalPadGainResidual), {}, 1));                               // time-dependent
  inputs.emplace_back("tpctimegain", gDataOriginTPC, "TIMEGAIN", 0, Lifetime::Condition, ccdbParamSpec(path(config.useMCTimeGain ? CDBType::CalTimeGainMC : CDBType::CalTimeGain), {}, 1)); // time-dependent
  inputs.emplace_back("tpctopologygain", gDataOriginTPC, "TOPOLOGYGAIN", 0, Lifetime::Condition, ccdbParamSpec(path(CDBType::CalTopologyGain)));
  inputs.emplace_back("tpcthreshold", gDataOriginTPC, "PADTHRESHOLD", 0, Lifetime::Condition, ccdbParamSpec(path(CDBType::ConfigFEEPad)));
  const auto deadMapSources = config.deadMapSources < 0 ? SourcesDeadMap::All : static_cast<SourcesDeadMap>(config.deadMapSources);
  if ((deadMapSources & SourcesDeadMap::IDCPadStatus) == SourcesDeadMap::IDCPadStatus) {
    inputs.emplace_back("tpcidcpadflags", gDataOriginTPC, "IDCPADFLAGS", 0, Lifetime::Condition, ccdbParamSpec(path(CDBType::CalIDCPadStatusMapA), {}, 1)); // time-dependent
  }
  if (config.correctIonTail || (deadMapSources & SourcesDeadMap::FEEConfig) == SourcesDeadMap::FEEConfig) {
    inputs.emplace_back("tpcruninfo", gDataOriginTPC, "TPCRUNINFO", 0, Lifetime::Condition, ccdbParamSpec(path(CDBType::ConfigRunInfo)));
  }
  VDriftHelper::requestCCDBInputs(inputs);
  auto request = std::make_shared<o2::base::GRPGeomRequest>(false,                          // orbitResetTime
                                                            false,                          // GRPECS
                                                            false,                          // GRPLHCIF
                                                            true,                           // GRPMagField
                                                            false,                          // askMatLUT
                                                            o2::base::GRPGeomRequest::None, // geometry
                                                            inputs);

  return DataProcessorSpec{
    "tpc-correct-dedx-overlaps",
    inputs,
    Outputs{{gDataOriginTPC, "TRACKS", 0, Lifetime::Timeframe}},
    AlgorithmSpec{adaptFromTask<CorrectdEdxOverlapsDevice>(request, config)},
    Options{{"threads", VariantType::Int, 8, {"number of threads"}}}};
}

} // namespace o2::tpc
