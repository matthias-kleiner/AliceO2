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

/// \file tpc-correct-dedx-overlaps.cxx
/// \brief Workflow which replaces the dE/dx of the TPC tracks by the one corrected for overlapping tracks, between the tracker with the option tracks-before-dedx-correction and all devices which use TPC/TRACKS

#include <string>
#include <vector>
#include "CommonUtils/ConfigurableParam.h"
#include "Framework/CompletionPolicy.h"
#include "Framework/ConfigParamSpec.h"
#include "TPCBase/Utils.h"
#include "TPCReaderWorkflow/TPCSectorCompletionPolicy.h"
#include "TPCWorkflow/CorrectdEdxOverlapsSpec.h"

using namespace o2::framework;

void customize(std::vector<CompletionPolicy>& policies)
{
  // wait for the native clusters of all sectors and for all other inputs
  policies.push_back(o2::tpc::TPCSectorCompletionPolicy("tpc-correct-dedx-overlaps",
                                                        o2::tpc::TPCSectorCompletionPolicy::Config::RequireAll,
                                                        InputSpec{"cluster", ConcreteDataTypeMatcher{"TPC", "CLUSTERNATIVE"}})());
}

void customize(std::vector<ConfigParamSpec>& workflowOptions)
{
  std::vector<ConfigParamSpec> options{
    {"no-pad-weights", VariantType::Bool, false, {"do not weight the clusters with the charge resolution of their pad"}},
    {"exclude-stacks", VariantType::String, "", {"GEM stacks which are not used, comma-separated <sector>:<stack>, e.g. 11:0 for the IROC of A11; not possible with no-pad-weights"}},
    {"correct-ion-tail", VariantType::Bool, false, {"subtract the ion tails of earlier signals from the charge of the clusters first, if the filter was not active in the CRUs (settings of the front-end electronics of the run); only for data"}},
    {"keep-original-dedx", VariantType::Bool, false, {"copy the dE/dx of the tracker to the alternative dE/dx of the track, to compare both"}},
    {"tpc-mc-time-gain", VariantType::Bool, false, {"use time gain calibration for MC (true) or for data (false)"}},
    {"tpc-deadMap-sources", VariantType::Int, -1, {"Sources to consider for TPC dead channel map creation; -1=all, 0=deactivated; as for the tracker"}},
    {"configKeyValues", VariantType::String, "", {"Semicolon separated key=value strings, e.g. for TPCdEdxOverlap"}}};
  std::swap(workflowOptions, options);
}

#include "Framework/runDataProcessing.h"

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  o2::conf::ConfigurableParam::updateFromString(context.options().get<std::string>("configKeyValues"));
  o2::tpc::CorrectdEdxOverlapsConfig config;
  config.usePadWeights = !context.options().get<bool>("no-pad-weights");
  config.excludedStacks = o2::tpc::utils::parseStacks(context.options().get<std::string>("exclude-stacks"));
  config.keepOriginaldEdx = context.options().get<bool>("keep-original-dedx");
  config.correctIonTail = context.options().get<bool>("correct-ion-tail");
  config.useMCTimeGain = context.options().get<bool>("tpc-mc-time-gain");
  config.deadMapSources = context.options().get<int>("tpc-deadMap-sources");
  if (!config.usePadWeights && !config.excludedStacks.empty()) {
    throw std::invalid_argument("exclude-stacks is not possible with no-pad-weights");
  }
  return {o2::tpc::getCorrectdEdxOverlapsSpec(config)};
}
