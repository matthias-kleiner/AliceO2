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

/// \file TPCDistributeIDCSpec.h
/// \brief TPC aggregation of grouped IDCs and factorization
/// \author Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>
/// \date Apr 22, 2021

#ifndef O2_TPCDISTRIBUTEIDCIDCSPEC_H
#define O2_TPCDISTRIBUTEIDCIDCSPEC_H

#include <vector>
#include "Framework/Task.h"
#include "Framework/ControlService.h"
#include "Framework/Logger.h"
#include "Framework/DataProcessorSpec.h"
#include "Framework/CommonLabels.h"
#include "Framework/InputRecordWalker.h"
#include "Headers/DataHeader.h"
#include "Framework/ConfigParamRegistry.h"
#include "TPCWorkflow/TPCFLPIDCSpec.h"
#include "TPCCalibration/IDCFactorization.h"
#include "TPCCalibration/IDCIntervalBuffer.h"
#include "TPCCalibration/IDCTFBuffer.h"
#include "TPCBase/CRU.h"
#include "MemoryResources/MemoryResources.h"
#include "TPCWorkflow/ProcessingHelpers.h"
#include "DetectorsBase/GRPGeomHelper.h"
#include "CommonDataFormat/Pair.h"

using namespace o2::framework;
using o2::header::gDataOriginTPC;
using namespace o2::tpc;

namespace o2::tpc
{

class TPCDistributeIDCSpec : public o2::framework::Task
{
 public:
  TPCDistributeIDCSpec(const std::vector<uint32_t>& crus, const unsigned int timeframes, const int nTFsBuffer, const unsigned int outlanes, const int firstTF, std::shared_ptr<o2::base::GRPGeomRequest> req)
    : mCRUs{crus}, mOutLanes{outlanes}, mFirstTF{firstTF}, mNTFsBuffer{nTFsBuffer}, mIntervals{crus, timeframes, nTFsBuffer, outlanes}, mCCDBRequest(req), mSendTimeInfo(outlanes)
  {
    // pre calculate data description for output
    mDataDescrOut.reserve(mOutLanes);
    for (unsigned int i = 0; i < mOutLanes; ++i) {
      mDataDescrOut.emplace_back(getDataDescriptionIDC(i));
    }

    const auto sides = IDCFactorization::getSides(mCRUs);
    for (auto side : sides) {
      const std::string name = (side == Side::A) ? "idcsgroupa" : "idcsgroupc";
      mFilter.emplace_back(InputSpec{name.data(), ConcreteDataTypeMatcher{o2::header::gDataOriginTPC, TPCFLPIDCDevice::getDataDescriptionIDCGroup(side)}, Lifetime::Sporadic});
    }
  };

  void init(o2::framework::InitContext& ic) final
  {
    o2::base::GRPGeomHelper::instance().setRequest(mCCDBRequest);
    const int nTFsDataDrop = ic.options().get<int>("drop-data-after-nTFs");
    if (nTFsDataDrop != 0) {
      mIntervals.setNTFsDrop(nTFsDataDrop);
    }
  }

  void finaliseCCDB(ConcreteDataMatcher& matcher, void* obj) final
  {
    o2::base::GRPGeomHelper::instance().finaliseCCDB(matcher, obj);
    if (matcher == ConcreteDataMatcher("CTP", "ORBITRESET", 0)) {
      LOGP(info, "Updating ORBITRESET");
      mOrbitResetValid = true;
      std::fill(mSendTimeInfo.begin(), mSendTimeInfo.end(), true);
    } else if (matcher == ConcreteDataMatcher("GLO", "GRPECS", 0)) {
      // check if received object is valid
      if (o2::base::GRPGeomHelper::instance().getGRPECS()->getRun() != 0) {
        LOGP(info, "Updating GRPECS");
        mGRPECSValid = true;
        std::fill(mSendTimeInfo.begin(), mSendTimeInfo.end(), true);
      } else {
        LOGP(info, "Detected default GRPECS object");
      }
    }
  }

  void run(o2::framework::ProcessingContext& pc) final
  {
    // send orbit reset and orbits per TF only once
    if (mCCDBRequest->askTime) {
      const bool grpecsValid = pc.inputs().isValid("grpecs");
      const bool orbitResetValid = pc.inputs().isValid("orbitReset");
      if (grpecsValid) {
        pc.inputs().get<o2::parameters::GRPECSObject*>("grpecs");
      }
      if (orbitResetValid) {
        pc.inputs().get<std::vector<Long64_t>*>("orbitReset");
      }
      if (pc.inputs().countValidInputs() == (grpecsValid + orbitResetValid)) {
        return;
      }
    }

    // last TF of the received buffer. This is not the current TF in case the last TF of the buffer was lost on the FLP
    const long tf = IDCTFBuffer::getLastTFSent(processing_helpers::getCurrentTF(pc), mNTFsBuffer);

    if (!mFirstTFSet) {
      // automatically detect firstTF in case firstTF was not specified. Values < -1 are used as an offset
      const long firstTF = (mFirstTF <= -1) ? (tf + std::abs(mFirstTF + 1)) : mFirstTF;
      LOGP(info, "Setting {} as first TF", firstTF);
      mIntervals.setFirstTF(firstTF);
      mFirstTFSet = true;
    }

    const auto sendEmpty = [this, &pc](const unsigned int lane, const unsigned int cru) { sendEmptyIDCOutput(pc, lane, cru); };

    // get the aggregation interval, the relative TF and the output lane for the current TF
    const auto slot = mIntervals.startTF(tf, sendEmpty);
    if (!slot) {
      return;
    }
    const unsigned int currentOutLane = slot->lane;
    LOGP(debug, "current TF: {}   relative TF: {}    current output lane: {}     first TF: {}", tf, slot->relTF, currentOutLane, slot->firstTF);

    // send start info only once per aggregation interval
    if (slot->firstInInterval) {
      pc.outputs().snapshot(Output{gDataOriginTPC, getDataDescriptionIDCFirstTF(), header::DataHeader::SubSpecificationType{currentOutLane}}, slot->firstTF);
    }

    // send orbit reset time and number of orbits per TF if one of them was updated
    if (mOrbitResetValid && mGRPECSValid && mSendTimeInfo[currentOutLane]) {
      mSendTimeInfo[currentOutLane] = false;
      pc.outputs().snapshot(Output{gDataOriginTPC, getDataDescriptionIDCOrbitReset(), header::DataHeader::SubSpecificationType{currentOutLane}}, dataformats::Pair<long, int>{o2::base::GRPGeomHelper::instance().getOrbitResetTimeMS(), o2::base::GRPGeomHelper::instance().getNHBFPerTF()});
    }

    auto inputs = o2::framework::InputRecordWalker(pc.inputs(), mFilter);
    for (auto it = inputs.begin(); it != inputs.end(); ++it) {
      auto const* tpcCRUHeader = o2::framework::DataRefUtils::getHeader<o2::header::DataHeader*>(*it);
      const unsigned int cru = tpcCRUHeader->subSpecification >> 7;

      // check if the CRU is specified in the input CRU list and if it was not received already
      if (!mIntervals.addCRU(*slot, cru)) {
        LOGP(debug, "CRU {} for current TF {} (relTF {}, lane {}) not specified as input or already received. Skipping", cru, tf, slot->relTF, currentOutLane);
        continue;
      }

      // forward payload by shallow copy
      if (auto* payloadMsg = it.getPayload()) {
        pc.outputs().forwardPayload(Output{gDataOriginTPC, mDataDescrOut[currentOutLane], header::DataHeader::SubSpecificationType{cru}}, *payloadMsg);
      } else [[unlikely]] {
        // this should never happen
        LOGP(warning, "No IDCGROUP payload for CRU {} (TF {}, relTF {}); sending empty IDCAGG{} payload", cru, tf, slot->relTF, currentOutLane);
        sendEmptyIDCOutput(pc, currentOutLane, cru);
      }
    }

    LOGP(info, "number of received CRUs for current TF: {}    Needed a total number of processed CRUs of: {}   Current TF: {}", mIntervals.getNCRUs(*slot), mCRUs.size(), tf);

    // check for missing data and close complete aggregation intervals
    mIntervals.finishTF(*slot, sendEmpty);
  }

  void endOfStream(o2::framework::EndOfStreamContext& ec) final { ec.services().get<ControlService>().readyToQuit(QuitRequest::Me); }

  /// return data description for aggregated IDCs for given lane
  static header::DataDescription getDataDescriptionIDC(const unsigned int lane)
  {
    const std::string name = fmt::format("IDCAGG{}", lane).data();
    header::DataDescription description;
    description.runtimeInit(name);
    return description;
  }

  static constexpr header::DataDescription getDataDescriptionIDCFirstTF() { return header::DataDescription{"IDCFIRSTTF"}; }
  static constexpr header::DataDescription getDataDescriptionIDCOrbitReset() { return header::DataDescription{"IDCORBITRESET"}; }

 private:
  const std::vector<uint32_t> mCRUs{};                    ///< CRUs to process in this instance
  const unsigned int mOutLanes{};                         ///< number of output lanes
  const int mFirstTF{};                                   ///< first TF which is used (<= -1: automatic detection)
  const int mNTFsBuffer{1};                               ///< number of TFs which are buffered on the FLPs
  bool mFirstTFSet{false};                                ///< flag if the first TF of the first aggregation interval was set
  IDCIntervalBuffer mIntervals;                           ///< received CRUs for the current aggregation intervals
  std::shared_ptr<o2::base::GRPGeomRequest> mCCDBRequest; ///< info for CCDB request
  bool mOrbitResetValid{false};                           ///< orbit reset time received from CCDB
  bool mGRPECSValid{false};                               ///< GRPECS received from CCDB
  std::vector<bool> mSendTimeInfo{};                      ///< flag for each output lane if the orbit reset time and the orbits per TF have to be sent
  std::vector<InputSpec> mFilter{};                       ///< filter for looping over input data
  std::vector<header::DataDescription> mDataDescrOut{};

  void sendEmptyIDCOutput(o2::framework::ProcessingContext& pc, const unsigned int currentOutLane, const unsigned int cru)
  {
    pc.outputs().adoptContainer(Output{gDataOriginTPC, mDataDescrOut[currentOutLane], header::DataHeader::SubSpecificationType{cru}}, pmr::vector<float>());
  }
};

DataProcessorSpec getTPCDistributeIDCSpec(const int ilane, const std::vector<uint32_t>& crus, const unsigned int timeframes, const unsigned int outlanes, const int firstTF, const bool sendPrecisetimeStamp = false, const int nTFsBuffer = 1)
{
  std::vector<InputSpec> inputSpecs;
  const auto sides = IDCFactorization::getSides(crus);
  for (auto side : sides) {
    const std::string name = (side == Side::A) ? "idcsgroupa" : "idcsgroupc";
    inputSpecs.emplace_back(InputSpec{name.data(), ConcreteDataTypeMatcher{gDataOriginTPC, TPCFLPIDCDevice::getDataDescriptionIDCGroup(side)}, Lifetime::Sporadic});
  }

  std::vector<OutputSpec> outputSpecs;
  outputSpecs.reserve(outlanes);
  for (unsigned int lane = 0; lane < outlanes; ++lane) {
    outputSpecs.emplace_back(ConcreteDataTypeMatcher{gDataOriginTPC, TPCDistributeIDCSpec::getDataDescriptionIDC(lane)}, Lifetime::Sporadic);
    outputSpecs.emplace_back(ConcreteDataMatcher{gDataOriginTPC, TPCDistributeIDCSpec::getDataDescriptionIDCFirstTF(), header::DataHeader::SubSpecificationType{lane}}, Lifetime::Sporadic);
  }

  bool fetchCCDB = false;
  if (sendPrecisetimeStamp && (ilane == 0)) {
    fetchCCDB = true;
    for (unsigned int lane = 0; lane < outlanes; ++lane) {
      outputSpecs.emplace_back(ConcreteDataMatcher{gDataOriginTPC, TPCDistributeIDCSpec::getDataDescriptionIDCOrbitReset(), header::DataHeader::SubSpecificationType{lane}}, Lifetime::Sporadic);
    }
  }

  auto ccdbRequest = std::make_shared<o2::base::GRPGeomRequest>(fetchCCDB,                      // orbitResetTime
                                                                fetchCCDB,                      // GRPECS=true
                                                                false,                          // GRPLHCIF
                                                                false,                          // GRPMagField
                                                                false,                          // askMatLUT
                                                                o2::base::GRPGeomRequest::None, // geometry
                                                                inputSpecs);

  const std::string type = "idc";
  const auto id = fmt::format("tpc-distribute-{}-{:02}", type, ilane);
  DataProcessorSpec spec{
    id.data(),
    inputSpecs,
    outputSpecs,
    AlgorithmSpec{adaptFromTask<TPCDistributeIDCSpec>(crus, timeframes, nTFsBuffer, outlanes, firstTF, ccdbRequest)},
    Options{{"drop-data-after-nTFs", VariantType::Int, 0, {"Number of TFs (in units of buffered TFs) after which missing data are considered as lost and replaced by empty data (0: half of the aggregation interval, < 0: no check)."}}}}; // end DataProcessorSpec
  spec.rank = ilane;
  // do not send the oldest possible time slice to the output lanes: a lane which is busy with the factorization does not read these messages, its channel gets full and this device is blocked for all lanes
  spec.labels.emplace_back(suppressDomainInfoLabel);
  return spec;
}

} // namespace o2::tpc

#endif
