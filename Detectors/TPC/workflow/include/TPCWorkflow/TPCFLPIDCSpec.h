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

/// \file TPCFLPIDCSpec.h
/// \brief TPC device for processing on FLPs
/// \author Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>
/// \date Apr 16, 2021

#ifndef O2_TPCFLPIDCSPEC_H
#define O2_TPCFLPIDCSPEC_H

#include <vector>
#include <fmt/format.h>
#include "Framework/Task.h"
#include "Framework/ControlService.h"
#include "Framework/Logger.h"
#include "Framework/DataProcessorSpec.h"
#include "Framework/InputRecordWalker.h"
#include "Framework/ConfigParamRegistry.h"
#include "Headers/DataHeader.h"
#include "TPCCalibration/IDCTFBuffer.h"
#include "TPCWorkflow/TPCIntegrateIDCSpec.h"
#include "TPCWorkflow/ProcessingHelpers.h"
#include "TPCBase/CRU.h"
#include "TFile.h"

using namespace o2::framework;
using o2::header::gDataOriginTPC;
using namespace o2::tpc;

namespace o2::tpc
{

class TPCFLPIDCDevice : public o2::framework::Task
{
 public:
  TPCFLPIDCDevice(const int lane, const std::vector<uint32_t>& crus, const int nTFsBuffer) : mLane{lane}, mCRUs{crus}, mBuffer{nTFsBuffer} {}

  void init(o2::framework::InitContext& ic) final
  {
    mDumpIDCs = ic.options().get<bool>("dump-idcs-flp");
  }

  void run(o2::framework::ProcessingContext& pc) final
  {
    LOGP(debug, "Processing IDCs for TF {} for CRUs {} to {}", processing_helpers::getCurrentTF(pc), mCRUs.front(), mCRUs.back());

    if (mBuffer.startTF(processing_helpers::getCurrentTF(pc), processing_helpers::getRunNumber(pc))) {
      sendOutput(pc);
    }

    for (auto& ref : InputRecordWalker(pc.inputs(), mFilter)) {
      auto const* tpcCRUHeader = o2::framework::DataRefUtils::getHeader<o2::header::DataHeader*>(ref);
      const int cru = tpcCRUHeader->subSpecification >> 7;
      mBuffer.add(cru, pc.inputs().get<o2::pmr::vector<float>>(ref));
    }

    // check if the condition for sending the data is met
    if (mBuffer.isComplete()) {
      sendOutput(pc);
    }

    if (mDumpIDCs) {
      TFile fOut(fmt::format("IDCs_{}_tf_{}.root", mLane, processing_helpers::getCurrentTF(pc)).data(), "RECREATE");
      for (auto& ref : InputRecordWalker(pc.inputs(), mFilter)) {
        auto const* tpcCRUHeader = o2::framework::DataRefUtils::getHeader<o2::header::DataHeader*>(ref);
        const int cru = tpcCRUHeader->subSpecification >> 7;
        auto vec = pc.inputs().get<std::vector<float>>(ref);
        fOut.WriteObject(&vec, fmt::format("CRU_{}", cru).data());
      }
    }
  }

  void endOfStream(o2::framework::EndOfStreamContext& ec) final { ec.services().get<ControlService>().readyToQuit(QuitRequest::Me); }

  static constexpr header::DataDescription getDataDescriptionIDCGroup(const Side side) { return (side == Side::A) ? getDataDescriptionIDCGroupA() : getDataDescriptionIDCGroupC(); }

  /// return data description for IDC Group on A Side
  static constexpr header::DataDescription getDataDescriptionIDCGroupA() { return header::DataDescription{"IDCGROUPA"}; }

  /// return data description for IDC Group on C Side
  static constexpr header::DataDescription getDataDescriptionIDCGroupC() { return header::DataDescription{"IDCGROUPC"}; }

 private:
  const int mLane{};                                                                                                                                                                                 ///< lane number of processor
  const std::vector<uint32_t> mCRUs{};                                                                                                                                                               ///< CRUs to process in this instance
  IDCTFBuffer mBuffer;                                                                                                                                                                               ///< buffer for the IDCs of several TFs
  bool mDumpIDCs{};                                                                                                                                                                                  ///< dump IDCs to tree for debugging
  const std::vector<InputSpec> mFilter = {{"idcs", ConcreteDataTypeMatcher{gDataOriginTPC, TPCIntegrateIDCDevice::getDataDescription(TPCIntegrateIDCDevice::IDCFormat::Sim)}, Lifetime::Timeframe}}; ///< filter for looping over input data

  /// send buffered IDCs for all CRUs
  void sendOutput(o2::framework::ProcessingContext& pc)
  {
    for (const auto cru : mCRUs) {
      const header::DataHeader::SubSpecificationType subSpec{cru << 7};
      auto idcs = mBuffer.getIDCs(cru);
      LOGP(debug, "Sending IDCs of size {} for TF {}", idcs.size(), processing_helpers::getCurrentTF(pc));
      pc.outputs().adoptContainer(Output{gDataOriginTPC, getDataDescriptionIDCGroup(CRU(cru).side()), subSpec}, std::move(idcs));
    }
    mBuffer.clear();
  }
};

DataProcessorSpec getTPCFLPIDCSpec(const int ilane, const std::vector<uint32_t>& crus, const int nTFsBuffer = 1)
{
  std::vector<OutputSpec> outputSpecs;
  std::vector<InputSpec> inputSpecs;
  outputSpecs.reserve(crus.size());
  inputSpecs.reserve(crus.size());

  for (const auto& cru : crus) {
    const header::DataHeader::SubSpecificationType subSpec{cru << 7};
    inputSpecs.emplace_back(InputSpec{"idcs", gDataOriginTPC, TPCIntegrateIDCDevice::getDataDescription(TPCIntegrateIDCDevice::IDCFormat::Sim), subSpec, Lifetime::Timeframe});

    const Side side = CRU(cru).side();
    outputSpecs.emplace_back(ConcreteDataMatcher{gDataOriginTPC, TPCFLPIDCDevice::getDataDescriptionIDCGroup(side), subSpec}, Lifetime::Sporadic);
  }

  const auto id = fmt::format("tpc-flp-idc-{:02}", ilane);
  return DataProcessorSpec{
    id.data(),
    inputSpecs,
    outputSpecs,
    AlgorithmSpec{adaptFromTask<TPCFLPIDCDevice>(ilane, crus, nTFsBuffer)},
    Options{{"dump-idcs-flp", VariantType::Bool, false, {"Dump IDCs to file"}}}}; // end DataProcessorSpec
}

} // namespace o2::tpc

#endif
