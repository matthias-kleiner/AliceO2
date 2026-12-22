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

/// \file TPCIDCScalerSpec.h
/// \brief Creation of the TPC scalers from the 1D-IDCs and the mean IDC0 of the factorization
/// \author Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>
/// \date Jun 16, 2021

#ifndef O2_TPCIDCSCALERSPEC_H
#define O2_TPCIDCSCALERSPEC_H

#include <vector>
#include <fmt/format.h>
#include "Framework/Task.h"
#include "Framework/ControlService.h"
#include "Framework/Logger.h"
#include "Framework/DataProcessorSpec.h"
#include "Headers/DataHeader.h"
#include "CCDB/CcdbApi.h"
#include "TPCWorkflow/TPCFactorizeIDCSpec.h"
#include "TPCCalibration/IDCScalerBuffer.h"
#include "CommonUtils/NameConf.h"
#include "TPCCalibration/TPCScaler.h"

using namespace o2::framework;
using o2::header::gDataOriginTPC;
using namespace o2::tpc;

namespace o2::tpc
{

class TPCIDCScalerSpec : public o2::framework::Task
{
 public:
  TPCIDCScalerSpec(const int inputLanes) : mInputLanes{inputLanes} {};

  void init(o2::framework::InitContext& ic) final
  {
    mDumpScaler = ic.options().get<bool>("dump-scaler");
    mBuffer.setLength(ic.options().get<float>("tpcScalerLengthS"));
    const int maxDelay = ic.options().get<int>("tpcScalerMaxDelay");
    mBuffer.setMaxDelay((maxDelay > 0) ? maxDelay : (mInputLanes + 1));
  }

  void run(o2::framework::ProcessingContext& pc) final
  {
    const int lane = pc.inputs().get<int>("lane");
    if (lane >= mInputLanes) {
      LOGP(error, "Received data from lane {} which is >= than the specified number of expected lanes of {}!", lane, mInputLanes);
      return;
    }

    const auto tsTmp = pc.inputs().get<std::vector<long>>("tsccdb");
    if (tsTmp.front() == 0) {
      LOGP(warning, "Received dummy data with empty timestamp");
      return;
    }
    const long startTS = tsTmp.front();
    const long endTS = tsTmp.back();
    if (mLastStartTS > startTS) {
      LOGP(warning, "Already received data from a later time stamp {} then the currently received time stamp {}! (This might not be an issue)", mLastStartTS, startTS);
    } else {
      mLastStartTS = startTS;
    }

    IDCScalerBuffer::IDCOneSides idcOne;
    for (auto& ref : InputRecordWalker(pc.inputs(), mFilterI1)) {
      auto const* dataHeader = o2::framework::DataRefUtils::getHeader<o2::header::DataHeader*>(ref);
      const int side = dataHeader->subSpecification;
      idcOne[side] = pc.inputs().get<std::vector<float>>(ref);
      LOGP(info, "Received {} 1D-IDCs for side {}", idcOne[side].size(), side);
    }

    // normalize the IDCs
    for (auto& ref : InputRecordWalker(pc.inputs(), mFilterI0)) {
      auto const* dataHeader = o2::framework::DataRefUtils::getHeader<o2::header::DataHeader*>(ref);
      const int side = dataHeader->subSpecification;
      const float idc0mean = pc.inputs().get<float>(ref);
      LOGP(info, "Received {} IDC0 mean for side {}", idc0mean, side);
      auto& vecIDC = idcOne[side];

      // normalize 1D-IDCs to unity as it should be
      if (vecIDC.size() > 0) {
        const float mean = std::reduce(vecIDC.begin(), vecIDC.end()) / static_cast<float>(vecIDC.size());
        LOGP(info, "normalizing by {}", mean);
        if (std::abs(mean) > 0.001) {
          std::transform(vecIDC.begin(), vecIDC.end(), vecIDC.begin(), [&mean](auto val) { return val / mean; });
        }
      }

      // scale IDC1 with IDC0Mean
      std::transform(vecIDC.begin(), vecIDC.end(), vecIDC.begin(), [&idc0mean](auto idc) { return idc * idc0mean; });
    }

    mRun = processing_helpers::getRunNumber(pc);
    mBuffer.add(startTS, endTS, std::move(idcOne));
    makeTPCScaler(pc.outputs(), false);
  }

  void endOfStream(o2::framework::EndOfStreamContext& ec) final
  {
    // several objects are created in case of long gaps
    while (makeTPCScaler(ec.outputs(), true)) {
    }
    ec.services().get<ControlService>().readyToQuit(QuitRequest::Me);
  }

  static constexpr header::DataDescription getDataDescriptionCCDBTPCScaler() { return header::DataDescription{"TPC_IDCScaler"}; }

 private:
  const int mInputLanes{1}; ///< number of lanes from which input is expected
  bool mDumpScaler{false};  ///< dump the TPC scalers to file
  long mLastStartTS{0};     ///< latest start time stamp of the received IDCs
  IDCScalerBuffer mBuffer;  ///< buffer for the IDCs for the creation of the TPC scalers
  int mRun{};               ///< run number

  const std::vector<InputSpec> mFilterI1 = {{"idcone", ConcreteDataTypeMatcher{o2::header::gDataOriginTPC, TPCFactorizeIDCSpec::getDataDescriptionIDC1()}, Lifetime::Sporadic}};          ///< filter for looping over input data from IDC1
  const std::vector<InputSpec> mFilterI0 = {{"idczeromean", ConcreteDataTypeMatcher{o2::header::gDataOriginTPC, TPCFactorizeIDCSpec::getDataDescriptionIDC0Mean()}, Lifetime::Sporadic}}; ///< filter for looping over input data from IDC0 mean

  /// \return returns true if a TPC scaler was created
  bool makeTPCScaler(DataAllocator& output, const bool eos)
  {
    o2::tpc::TPCScaler scaler;
    std::pair<long, long> validity;
    if (!mBuffer.createScaler(eos, scaler, validity)) {
      return false;
    }
    scaler.setIonDriftTimeMS(170);
    scaler.setRun(mRun);

    // store in CCDB
    TTree tree("ccdb_object", "ccdb_object");
    tree.Branch("TPCScaler", &scaler);
    tree.Fill();

    o2::ccdb::CcdbObjectInfo ccdbInfoIDC(CDBTypeMap.at(CDBType::CalScaler), std::string{}, std::string{}, std::map<std::string, std::string>{}, validity.first, validity.second);
    auto imageIDC = o2::ccdb::CcdbApi::createObjectImage(&tree, &ccdbInfoIDC);
    LOGP(info, "Sending object {} / {} of size {} bytes, valid for {} : {} ", ccdbInfoIDC.getPath(), ccdbInfoIDC.getFileName(), imageIDC->size(), ccdbInfoIDC.getStartValidityTimestamp(), ccdbInfoIDC.getEndValidityTimestamp());
    output.snapshot(Output{o2::calibration::Utils::gDataOriginCDBPayload, getDataDescriptionCCDBTPCScaler(), 0}, *imageIDC.get());
    output.snapshot(Output{o2::calibration::Utils::gDataOriginCDBWrapper, getDataDescriptionCCDBTPCScaler(), 0}, ccdbInfoIDC);

    // for debugging
    if (mDumpScaler) {
      static int countwrite = 0;
      scaler.dumpToFile(fmt::format("TPCScaler_snapshot_{}.root", countwrite++).data(), "ccdb_object");
    }
    return true;
  }
};

DataProcessorSpec getTPCIDCScalerSpec(const int inputLanes)
{
  std::vector<OutputSpec> outputSpecs;
  outputSpecs.emplace_back(ConcreteDataTypeMatcher{o2::calibration::Utils::gDataOriginCDBPayload, TPCIDCScalerSpec::getDataDescriptionCCDBTPCScaler()}, Lifetime::Sporadic);
  outputSpecs.emplace_back(ConcreteDataTypeMatcher{o2::calibration::Utils::gDataOriginCDBWrapper, TPCIDCScalerSpec::getDataDescriptionCCDBTPCScaler()}, Lifetime::Sporadic);

  std::vector<InputSpec> inputSpecs;
  inputSpecs.emplace_back(InputSpec{"idczeromean", ConcreteDataTypeMatcher{gDataOriginTPC, TPCFactorizeIDCSpec::getDataDescriptionIDC0Mean()}, Lifetime::Sporadic});
  inputSpecs.emplace_back(InputSpec{"idcone", ConcreteDataTypeMatcher{gDataOriginTPC, TPCFactorizeIDCSpec::getDataDescriptionIDC1()}, Lifetime::Sporadic});
  inputSpecs.emplace_back(InputSpec{"tsccdb", gDataOriginTPC, TPCFactorizeIDCSpec::getDataDescriptionTimeStamp(), Lifetime::Sporadic});
  inputSpecs.emplace_back(InputSpec{"lane", gDataOriginTPC, TPCFactorizeIDCSpec::getDataDescriptionLane(), Lifetime::Sporadic});

  return DataProcessorSpec{
    "tpc-idc-scaler",
    inputSpecs,
    outputSpecs,
    AlgorithmSpec{adaptFromTask<TPCIDCScalerSpec>(inputLanes)},
    Options{{"tpcScalerLengthS", VariantType::Float, 300.f, {"Length of the TPC scalers in seconds"}},
            {"tpcScalerMaxDelay", VariantType::Int, 0, {"Maximum number of IDC objects (aggregation intervals) which can be received after missing IDCs before the missing IDCs are considered as lost and the TPC scalers are written until the gap (<=0: number of input lanes + 1)"}},
            {"dump-scaler", VariantType::Bool, false, {"Dump the TPC scalers to file"}}}};
}

} // namespace o2::tpc

#endif
