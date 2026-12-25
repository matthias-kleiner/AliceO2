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

/// @file   CalDetMergerPublisherSpec.cxx
/// @brief  TPC CalDet merger and CCDB publisher
/// @author Jens Wiechula, Jens.Wiechula@ikf.uni-frankfurt.de
/// @author David Silvermyr

#include <bitset>
#include <map>
#include <memory>
#include <unordered_map>
#include <vector>
#include <string>
#include <algorithm>
#include <sstream>

#include <fmt/format.h>

#include "TMemFile.h"
#include "TFile.h"

#include "Framework/Task.h"
#include "Framework/ControlService.h"
#include "Framework/Logger.h"
#include "Framework/ConfigParamRegistry.h"
#include "Framework/DataProcessorSpec.h"

#include "Headers/DataHeader.h"
#include "DetectorsCalibration/Utils.h"
#include "CCDB/CcdbApi.h"
#include "CCDB/CcdbObjectInfo.h"
#include "TPCBaseRecSim/CDBInterface.h"
#include "TPCBase/CalDet.h"
#include "TPCBase/CRUCalibHelpers.h"
#include "TPCWorkflow/CalibRawPartInfo.h"
#include "TPCWorkflow/CalDetMergerPublisherSpec.h"
#include "TPCWorkflow/ProcessingHelpers.h"
#include "CommonUtils/NameConf.h"

using namespace o2::framework;
using namespace o2::tpc;
using clbUtils = o2::calibration::Utils;
using o2::header::gDataOriginTPC;

class CalDetMergerPublisherSpec : public o2::framework::Task
{
  using CcdbObjectInfo = o2::ccdb::CcdbObjectInfo;

 public:
  CalDetMergerPublisherSpec(uint32_t lanes, bool skipCCDB, bool sendToDCS, bool dumpAfterComplete = false) : mLanesToExpect(lanes), mSkipCCDB(skipCCDB), mSendToDCS(sendToDCS), mPublishAfterComplete(dumpAfterComplete) {}

  void init(o2::framework::InitContext& ic) final
  {
    mForceQuit = ic.options().get<bool>("force-quit");
    mDirectFileDump = ic.options().get<bool>("direct-file-dump");
    mCheckCalibInfos = ic.options().get<bool>("check-calib-infos");
  }

  void run(o2::framework::ProcessingContext& pc) final
  {
    int nSlots = pc.inputs().getNofParts(0);
    assert(pc.inputs().getNofParts(1) == nSlots);

    mRunNumber = processing_helpers::getRunNumber(pc);

    for (int isl = 0; isl < nSlots; isl++) {
      const auto calibInfo = pc.inputs().get<CalibRawPartInfo>("clbInfo", isl);
      const auto type = calibInfo.calibType;
      const auto pld = pc.inputs().get<gsl::span<char>>("clbPayload", isl); // this is actually an image of TMemFile
      const auto* dh = DataRefUtils::getHeader<o2::header::DataHeader*>(pc.inputs().get("clbInfo", isl));
      const auto subSpec = dh->subSpecification;
      const int lane = subSpec >> 4;
      const int calibType = subSpec & 0xf;

      LOGP(info, "getting slot {}, subspec {:#8x}, lane {}, type {} ({}), firstTF {}, cycle {}", isl, subSpec, lane, calibType, type, calibInfo.tfIDInfo.tfCounter, calibInfo.publishCycle);

      // the lanes are not synchronized, a fast one can send its next cycle before a slow one has sent the present one
      auto& cycle = mCycles.try_emplace(calibInfo.publishCycle, mLanesToExpect).first->second;
      if (cycle.receivedLanes.test(lane)) {
        LOGP(warning, "lane {} received multiple times for cycle {}, ignoring it", lane, calibInfo.publishCycle);
        continue;
      }

      // const auto& path = wrp->getPath();
      bool isRead = false;
      TMemFile f("file", (char*)pld.data(), pld.size(), "READ");
      if (!f.IsZombie()) {
        const std::unique_ptr<CalDetMap> calDetMap(f.Get<CalDetMap>("data"));
        if (calDetMap) {
          isRead = true;
          if (cycle.calDetsMap.empty()) {
            cycle.calDetMapType = CDBType(type);
            cycle.calDetsMap = std::move(*calDetMap);
          } else {
            if (int(cycle.calDetMapType) != type) {
              LOGP(fatal, "received CalDetMap of different type for merging, previous: {}, present{}", CDBTypeMap.at(cycle.calDetMapType), CDBTypeMap.at(CDBType(type)));
            }
            for (auto& [key, obj] : *calDetMap) {
              cycle.calDetsMap[key] += obj;
            }
          }
        }

        const std::unique_ptr<dataType> calDet(f.Get<dataType>("data"));
        if (calDet) {
          isRead = true;
          if (cycle.calDets.find(type) == cycle.calDets.end()) {
            cycle.calDets[type] = *calDet;
          } else {
            cycle.calDets[type] += *calDet;
          }
        }
      }
      f.Close();

      if (!isRead) {
        // the cycle stays incomplete and is not sent: an object without the sectors of this lane would replace a good one
        LOGP(error, "could not read the calibration data of lane {} for cycle {}, ignoring it", lane, calibInfo.publishCycle);
        continue;
      }
      cycle.receivedLanes.set(lane);
      cycle.calibInfos[lane] = calibInfo;
    }

    if (mPublishAfterComplete) {
      publishCompleteCycles(pc.outputs());
    }
  }

  void endOfStream(o2::framework::EndOfStreamContext& ec) final
  {
    LOGP(info, "endOfStream");

    publishCompleteCycles(ec.outputs());
    for (const auto& [publishCycle, cycle] : mCycles) {
      LOGP(warning, "Received lanes {} of cycle {} does not match expected lanes {}, object not sent", cycle.receivedLanes.count(), publishCycle, mLanesToExpect);
    }
    ec.services().get<ControlService>().readyToQuit(QuitRequest::Me);
  }

 private:
  using dataType = o2::tpc::CalDet<float>;
  using CalDetMap = std::unordered_map<std::string, dataType>;

  /// data of all lanes for one publishing cycle
  struct Cycle {
    Cycle(uint32_t lanes) : calibInfos(lanes) {}
    std::bitset<128> receivedLanes;            ///< counter for received lanes
    std::unordered_map<int, dataType> calDets; ///< calibration data to merge
    std::vector<CalibRawPartInfo> calibInfos;  ///< calibration info of all partially sent data sets
    CalDetMap calDetsMap;                      ///< calibration data to merge; Map
    CDBType calDetMapType{};                   ///< calibration type of CalDetMap object
  };

  std::map<uint32_t, Cycle> mCycles; ///< cycles which were not published yet
  uint64_t mRunNumber{0};            ///< processed run number
  uint32_t mLanesToExpect{0};        ///< number of expected lanes sending data
  uint32_t mDCSSpecOffset{32768};    ///< offset for DCS specs
  bool mForceQuit{false};            ///< for quit after processing finished
  bool mDirectFileDump{false};       ///< directly dump the calibration data to file
  bool mPublishAfterComplete{false}; ///< dump calibration directly after data from all lanes received
  bool mSkipCCDB{false};             ///< skip sending of calibration data
  bool mSendToDCS{false};            ///< skip sending of calibration data
  bool mCheckCalibInfos{false};      ///< check calib infos

  //____________________________________________________________________________
  /// publish the cycles for which the data of all lanes were received and remove them
  void publishCompleteCycles(DataAllocator& output)
  {
    for (auto it = mCycles.begin(); it != mCycles.end();) {
      if (it->second.receivedLanes.count() != mLanesToExpect) {
        ++it;
        continue;
      }
      LOGP(info, "data of all lanes received for cycle {}, publishing", it->first);
      sendOutput(output, it->second);
      it = mCycles.erase(it);
    }
  }

  //____________________________________________________________________________
  /// check if any pad has a value
  static bool hasData(const Cycle& cycle)
  {
    auto isFilled = [](const dataType& calDet) {
      return std::any_of(calDet.getData().begin(), calDet.getData().end(), [](const auto& calArray) {
        return std::any_of(calArray.getData().begin(), calArray.getData().end(), [](const float val) { return val != 0.f; });
      });
    };
    return std::any_of(cycle.calDetsMap.begin(), cycle.calDetsMap.end(), [&](const auto& entry) { return isFilled(entry.second); }) ||
           std::any_of(cycle.calDets.begin(), cycle.calDets.end(), [&](const auto& entry) { return isFilled(entry.second); });
  }

  //____________________________________________________________________________
  void sendOutput(DataAllocator& output, Cycle& cycle)
  {
    if (!hasData(cycle)) {
      LOGP(warning, "No data received for any pad, the calibration object is not sent");
      return;
    }

    if (mCheckCalibInfos) {
      if (std::adjacent_find(cycle.calibInfos.begin(), cycle.calibInfos.end(), std::not_equal_to<>()) != cycle.calibInfos.end()) {
        LOGP(warning, "Different calib info found");
      }
    }

    // perhaps should be changed to time of the run
    const long timeStart = cycle.calibInfos[0].tfIDInfo.creation + cycle.calibInfos[0].publishCycle;
    const long timeEnd = o2::ccdb::CcdbObjectInfo::INFINITE_TIMESTAMP;

    std::map<std::string, std::string> md;

    if (cycle.calDetsMap.size() > 0) {
      o2::ccdb::CcdbObjectInfo w;
      auto image = o2::ccdb::CcdbApi::createObjectImage(&cycle.calDetsMap, &w);

      w.setPath(CDBTypeMap.at(cycle.calDetMapType));
      w.setStartValidityTimestamp(timeStart);
      w.setEndValidityTimestamp(timeEnd);

      md = w.getMetaData();
      md[o2::base::NameConf::CCDBRunTag.data()] = std::to_string(mRunNumber);
      w.setMetaData(md);

      LOGP(info, "{} object {}/{} of size {} bytes, valid for {} : {}", mSkipCCDB ? "Not sending" : "Sending", w.getPath(), w.getFileName(), image->size(), w.getStartValidityTimestamp(), w.getEndValidityTimestamp());

      o2::header::DataHeader::SubSpecificationType subSpec{(o2::header::DataHeader::SubSpecificationType)cycle.calDetMapType};
      if (!mSkipCCDB) {
        output.snapshot(Output{clbUtils::gDataOriginCDBPayload, "TPC_CALIB", subSpec}, *image.get());
        output.snapshot(Output{clbUtils::gDataOriginCDBWrapper, "TPC_CALIB", subSpec}, w);
      }

      // for pedestal calibration send to DCS if requested
      if (mSendToDCS && (cycle.calDetMapType == CDBType::CalPedestalNoise)) {
        sendPedestalNoiseToDCS(output, cycle);
      }
    }

    for (auto& [type, object] : cycle.calDets) {
      o2::ccdb::CcdbObjectInfo w;
      auto image = o2::ccdb::CcdbApi::createObjectImage(&object, &w);

      w.setPath(CDBTypeMap.at(CDBType(type)));
      w.setStartValidityTimestamp(timeStart);
      w.setEndValidityTimestamp(timeEnd);

      md = w.getMetaData();
      md[o2::base::NameConf::CCDBRunTag.data()] = std::to_string(mRunNumber);
      w.setMetaData(md);

      LOG(info) << (mSkipCCDB ? "Not sending" : "Sending") << " object " << w.getPath() << "/" << w.getFileName() << " of size " << image->size()
                << " bytes, valid for " << w.getStartValidityTimestamp() << " : " << w.getEndValidityTimestamp();

      o2::header::DataHeader::SubSpecificationType subSpec{(o2::header::DataHeader::SubSpecificationType)type};
      if (!mSkipCCDB) {
        output.snapshot(Output{clbUtils::gDataOriginCDBPayload, "TPC_CALIB", subSpec}, *image.get());
        output.snapshot(Output{clbUtils::gDataOriginCDBWrapper, "TPC_CALIB", subSpec}, w);
      }
    }

    dumpCalibData(cycle);
  }

  //____________________________________________________________________________
  void dumpCalibData(Cycle& cycle)
  {
    if (mDirectFileDump) {
      LOGP(info, "Dumping output to file");
      std::string fileName = "merged_CalDet.root";
      if (cycle.calDetsMap.size()) {
        const auto& cdbType = CDBTypeMap.at(cycle.calDetMapType);
        const auto name = cdbType.substr(cdbType.rfind("/") + 1);
        fileName = fmt::format("merged_{}_{}_{}.root", name, cycle.calibInfos[0].tfIDInfo.tfCounter, cycle.calibInfos[0].publishCycle);
      }
      TFile f(fileName.data(), "recreate");
      for (auto& [key, object] : cycle.calDetsMap) {
        f.WriteObject(&object, object.getName().data());
      }
      for (auto& [type, object] : cycle.calDets) {
        f.WriteObject(&object, object.getName().data());
      }
    }
  }

  void sendPedestalNoiseToDCS(DataAllocator& output, const Cycle& cycle)
  {
    auto sendObject = [this, &output, &cycle](const CalPad& data, const std::string& path, const std::string& fileNameBase = "") {
      const long timeStart = cycle.calibInfos[0].tfIDInfo.creation + cycle.calibInfos[0].publishCycle;
      const long timeEnd = o2::ccdb::CcdbObjectInfo::INFINITE_TIMESTAMP;

      const auto dataMap = cru_calib_helpers::getDataMap(data);
      std::ostringstream dataStr;
      cru_calib_helpers::writeValues(dataStr, dataMap);

      std::vector<char> dataVec;
      const auto& str = dataStr.str();
      std::copy(str.begin(), str.end(), std::back_inserter(dataVec));

      o2::ccdb::CcdbObjectInfo w;

      w.setPath(path);
      w.setFileName(fmt::format("{}_{}_{}.txt", fileNameBase, mRunNumber, timeStart));
      w.setStartValidityTimestamp(timeStart);
      w.setEndValidityTimestamp(timeEnd);

      auto md = w.getMetaData();
      md[o2::base::NameConf::CCDBRunTag.data()] = std::to_string(mRunNumber);
      w.setMetaData(md);

      LOGP(info, "Sending object to DCS DB {}/{} of size {} ({}) bytes, valid for {} : {}", w.getPath(), w.getFileName(), dataVec.size(), dataStr.str().size(), w.getStartValidityTimestamp(), w.getEndValidityTimestamp());

      o2::header::DataHeader::SubSpecificationType subSpec{(o2::header::DataHeader::SubSpecificationType)cycle.calDetMapType + mDCSSpecOffset};
      output.snapshot(Output{clbUtils::gDataOriginCDBPayload, "TPC_CALIB_DCS", subSpec}, dataVec);
      output.snapshot(Output{clbUtils::gDataOriginCDBWrapper, "TPC_CALIB_DCS", subSpec}, w);
    };

    const auto& pedestals = cycle.calDetsMap.at("Pedestals");
    const auto& noise = cycle.calDetsMap.at("Noise");

    bool first = true;
    for (auto threshold : {2.5f, 3.f, 3.5f}) {
      auto pedestalsThreshold = cru_calib_helpers::preparePedestalFiles(pedestals, noise, {threshold});

      // pedestals don't depend on threshold, publish on first iteration only
      if (first) {
        const auto& pedestalsPhys = pedestalsThreshold["PedestalsPhys"];
        sendObject(pedestalsPhys, "TPC/Calib/PedestalsPhys", "Pedestals");
      }

      const auto& thresholdsPhys = pedestalsThreshold["ThresholdMapPhys"];
      const auto fileNameBase = fmt::format("ThresholdsPhys-{:.0f}", threshold * 10);
      sendObject(thresholdsPhys, "TPC/Calib/" + fileNameBase, fileNameBase);

      first = false;
    }
  }
};

o2::framework::DataProcessorSpec o2::tpc::getCalDetMergerPublisherSpec(uint32_t lanes, bool skipCCDB, bool sendToDCS, bool dumpAfterComplete)
{
  std::vector<OutputSpec> outputs;
  if (!skipCCDB) {
    outputs.emplace_back(ConcreteDataTypeMatcher{clbUtils::gDataOriginCDBPayload, "TPC_CALIB"}, Lifetime::Sporadic);
    outputs.emplace_back(ConcreteDataTypeMatcher{clbUtils::gDataOriginCDBWrapper, "TPC_CALIB"}, Lifetime::Sporadic);
  }

  if (sendToDCS) {
    outputs.emplace_back(ConcreteDataTypeMatcher{clbUtils::gDataOriginCDBPayload, "TPC_CALIB_DCS"}, Lifetime::Sporadic);
    outputs.emplace_back(ConcreteDataTypeMatcher{clbUtils::gDataOriginCDBWrapper, "TPC_CALIB_DCS"}, Lifetime::Sporadic);
  }

  std::vector<InputSpec> inputs;
  inputs.emplace_back("clbPayload", ConcreteDataTypeMatcher{gDataOriginTPC, "CLBPART"}, Lifetime::Sporadic);
  inputs.emplace_back("clbInfo", ConcreteDataTypeMatcher{gDataOriginTPC, "CLBPARTINFO"}, Lifetime::Sporadic);

  const std::string id = "calib-tpc-caldet-merger-publisher";

  return DataProcessorSpec{
    id.data(),
    inputs,
    outputs,
    AlgorithmSpec{adaptFromTask<CalDetMergerPublisherSpec>(lanes, skipCCDB, sendToDCS, dumpAfterComplete)},
    Options{
      {"force-quit", VariantType::Bool, false, {"force quit after max-events have been reached"}},
      {"direct-file-dump", VariantType::Bool, false, {"directly dump calibration to file"}},
      {"check-calib-infos", VariantType::Bool, false, {"make consistency check of calib infos"}},
    } // end Options
  }; // end DataProcessorSpec
}
