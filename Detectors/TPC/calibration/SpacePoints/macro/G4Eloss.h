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

/// \file G4Eloss.h
/// \brief Energy loss of a reference track from the GEANT4 dE/dx tables instead of O2's silicon Bethe-Bloch on the material LUT
///
/// The loss of each step is the sum over the materials TGeo finds on its straight segment. The scattering is not touched.
/// The table file: tree g4check (columns material, materialID) and one TSpline3 "g4dedx_<materialID>_<pdg>" per material and species,
/// dE/dx [GeV / (g/cm2)] vs ln(beta gamma), keyed here by the material name of the loaded geometry. Species e, mu, pi, K, p have their own
/// curve, the others take the pion's at their own beta gamma. Uniform LUT regions (one z and phi bin, e.g. the TPC gas) are walked once and
/// then served from a cache. One TGeo navigator per propagating thread: at most the nThreads of create(), started once.

#ifndef O2_TPC_SPACEPOINTS_MACRO_G4ELOSS_H
#define O2_TPC_SPACEPOINTS_MACRO_G4ELOSS_H

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "TFile.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoVolume.h"
#include "TKey.h"
#include "TSpline.h"
#include "TTree.h"

#include "DetectorsBase/MatLayerCylSet.h"
#include "DetectorsBase/Propagator.h"
#include "Framework/Logger.h"
#include "ReconstructionDataFormats/TrackParametrization.h"

namespace o2::tpc::g4_eloss
{

class G4Eloss
{
 public:
  struct Segment {
    int material;
    double xRho; ///< [g/cm2]
  };
  struct UniformRegion {
    float rMin = 0.f;
    float rMax = 0.f;
    float zMin = 0.f;
    float zMax = 0.f;
    std::atomic<bool> cached{false};
    int material = -1;
    double rho = 0.;
  };

  /// main thread, geometry loaded (gGeoManager), before the fit threads start; null (with a message) on failure
  static std::unique_ptr<G4Eloss> create(const std::string& fileName, const o2::base::MatLayerCylSet* lut, int nThreads)
  {
    if (!gGeoManager) {
      LOGP(error, "G4Eloss: no geometry loaded");
      return nullptr;
    }
    std::unique_ptr<G4Eloss> table(new G4Eloss());
    std::vector<std::string> names;
    TIter next(gGeoManager->GetListOfMaterials());
    while (auto* material = static_cast<TGeoMaterial*>(next())) {
      names.emplace_back(material->GetName());
    }
    std::sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    for (size_t i = 0; i < names.size(); ++i) {
      table->mMaterialIds[names[i]] = static_cast<int>(i);
    }
    std::unique_ptr<TFile> file(TFile::Open(fileName.c_str()));
    if (!file || file->IsZombie()) {
      LOGP(error, "G4Eloss: cannot open {}", fileName);
      return nullptr;
    }
    auto* tree = file->Get<TTree>("g4check");
    if (!tree) {
      LOGP(error, "G4Eloss: no tree g4check in {}", fileName);
      return nullptr;
    }
    std::map<int, std::string> nameOfTableId;
    std::string* name = nullptr;
    int id = -1;
    tree->SetBranchAddress("material", &name);
    tree->SetBranchAddress("materialID", &id);
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
      tree->GetEntry(i);
      nameOfTableId.emplace(id, *name);
    }
    tree->ResetBranchAddresses();
    int nCurves = 0;
    int nNoName = 0;
    int nNotInGeometry = 0;
    for (auto* object : *file->GetListOfKeys()) {
      auto* key = static_cast<TKey*>(object);
      if (std::string(key->GetClassName()) != "TSpline3") {
        continue;
      }
      int tableId = -1;
      int pdg = 0;
      if (std::sscanf(key->GetName(), "g4dedx_%d_%d", &tableId, &pdg) != 2) {
        continue;
      }
      const auto tableName = nameOfTableId.find(tableId);
      if (tableName == nameOfTableId.end()) {
        ++nNoName;
        continue;
      }
      const auto material = table->mMaterialIds.find(tableName->second);
      if (material == table->mMaterialIds.end()) {
        ++nNotInGeometry;
        continue;
      }
      auto* spline = dynamic_cast<TSpline3*>(key->ReadObj());
      if (!spline) {
        continue;
      }
      table->mLnBgMin = nCurves == 0 ? spline->GetXmin() : std::min(table->mLnBgMin, spline->GetXmin());
      table->mLnBgMax = nCurves == 0 ? spline->GetXmax() : std::max(table->mLnBgMax, spline->GetXmax());
      table->mSplines[{material->second, std::abs(pdg)}] = std::unique_ptr<TSpline3>(spline);
      ++nCurves;
    }
    if (lut) {
      for (int i = 0; i < lut->getNLayers(); ++i) {
        const auto& layer = lut->getLayer(i);
        if (layer.getNZBins() == 1 && layer.getNPhiBins() == 1) {
          auto region = std::make_unique<UniformRegion>();
          region->rMin = layer.getRMin();
          region->rMax = layer.getRMax();
          region->zMin = layer.getZMin();
          region->zMax = layer.getZMax();
          table->mUniform.push_back(std::move(region));
        }
      }
    }
    LOGP(info, "G4Eloss: {} (material, species) dE/dx curves from {} (ln(beta gamma) {:.2f} - {:.2f}; {} without a material name, {} materials "
               "not in this geometry), {} materials in the geometry, {} uniform LUT regions, TGeo navigation for {} threads",
         nCurves, fileName, table->mLnBgMin, table->mLnBgMax, nNoName, nNotInGeometry, names.size(), table->mUniform.size(), nThreads);
    if (nCurves == 0) {
      return nullptr;
    }
    gGeoManager->SetMaxThreads(std::max(1, nThreads));
    gGeoManager->AddNavigator(); // the calling thread: SetMaxThreads dropped the navigators that existed
    return table;
  }

  /// once in every thread that propagates with the table
  static void registerThread()
  {
    thread_local bool registered = false;
    if (!registered && gGeoManager) {
      gGeoManager->AddNavigator();
      registered = true;
    }
  }

  /// energy lost [GeV] on the straight segment p0 -> p1 [cm, global] by species pid (O2 PID index) at beta gamma bg; < 0 if a material on
  /// the way has no curve (the caller falls back to the LUT)
  double energyLoss(const std::array<double, 3>& p0, const std::array<double, 3>& p1, int pid, double bg) const
  {
    thread_local std::vector<Segment> segments;
    const int absPdg = curveOfPid(pid);
    const double r0 = std::hypot(p0[0], p0[1]);
    const double r1 = std::hypot(p1[0], p1[1]);
    const double length = std::sqrt((p1[0] - p0[0]) * (p1[0] - p0[0]) + (p1[1] - p0[1]) * (p1[1] - p0[1]) + (p1[2] - p0[2]) * (p1[2] - p0[2]));
    UniformRegion* region = nullptr;
    for (const auto& candidate : mUniform) {
      if (r0 >= candidate->rMin && r0 <= candidate->rMax && r1 >= candidate->rMin && r1 <= candidate->rMax && p0[2] >= candidate->zMin &&
          p0[2] <= candidate->zMax && p1[2] >= candidate->zMin && p1[2] <= candidate->zMax) {
        region = candidate.get();
        break;
      }
    }
    if (region && region->cached.load(std::memory_order_acquire)) {
      const double d = dedx(region->material, absPdg, bg);
      return d < 0. ? -1. : d * region->rho * length;
    }
    walk(p0, p1, length, segments);
    if (region && segments.size() == 1 && length > 1e-6) { // one material over a whole step inside the region: confirmed uniform
      std::lock_guard<std::mutex> lock(mConfirmMutex);
      if (!region->cached.load(std::memory_order_relaxed)) {
        region->material = segments[0].material;
        region->rho = segments[0].xRho / length;
        region->cached.store(true, std::memory_order_release);
      }
    }
    double loss = 0.;
    for (const auto& segment : segments) {
      const double d = dedx(segment.material, absPdg, bg);
      if (d < 0.) {
        return -1.;
      }
      loss += d * segment.xRho;
    }
    return loss;
  }

 private:
  G4Eloss() = default;

  static int curveOfPid(int pid)
  {
    switch (pid) {
      case o2::track::PID::Electron:
        return 11;
      case o2::track::PID::Muon:
        return 13;
      case o2::track::PID::Kaon:
        return 321;
      case o2::track::PID::Proton:
        return 2212;
      default:
        return 211;
    }
  }

  double dedx(int material, int absPdg, double bg) const
  {
    const auto it = mSplines.find({material, absPdg});
    if (it == mSplines.end() || bg <= 0.) {
      return -1.;
    }
    return it->second->Eval(std::clamp(std::log(bg), mLnBgMin, mLnBgMax));
  }

  void walk(const std::array<double, 3>& p0, const std::array<double, 3>& p1, double length, std::vector<Segment>& segments) const
  {
    segments.clear();
    // legs shorter than 10 um carry no direction (float-coincident end points made TGeoPcon::DistFromInside recurse)
    if (length <= 1e-3) {
      return;
    }
    gGeoManager->InitTrack(p0[0], p0[1], p0[2], (p1[0] - p0[0]) / length, (p1[1] - p0[1]) / length, (p1[2] - p0[2]) / length);
    double travelled = 0.;
    for (int guard = 0; !gGeoManager->IsOutside() && travelled < length - 1e-5 && guard < 200000; ++guard) {
      TGeoVolume* volume = gGeoManager->GetCurrentVolume();
      TGeoMaterial* material = volume ? volume->GetMaterial() : nullptr; // the material of the step about to be taken
      gGeoManager->FindNextBoundaryAndStep(length - travelled, kFALSE);
      const double step = std::min(gGeoManager->GetStep(), length - travelled);
      if (step > 1e-7 && material && material->GetDensity() > 0. && material->GetZ() > 0.5 && material->GetA() > 0.) {
        const auto id = mMaterialIds.find(material->GetName());
        segments.push_back({id == mMaterialIds.end() ? -1 : id->second, material->GetDensity() * step});
      }
      travelled += step;
    }
  }

  std::map<std::string, int, std::less<>> mMaterialIds;
  std::map<std::pair<int, int>, std::unique_ptr<TSpline3>> mSplines; ///< (material id, |pdg|) -> dE/dx vs ln(beta gamma)
  double mLnBgMin = 0.;
  double mLnBgMax = 0.;
  std::vector<std::unique_ptr<UniformRegion>> mUniform;
  mutable std::mutex mConfirmMutex; ///< first confirmation of a uniform region's material (once per region)
};

/// propagation to x in steps of at most maxStep (in x) without material, with the GEANT4 loss on each step's straight segment (the LUT loss
/// where a material on the step has no curve); forward in x loses energy, backward gains it, as O2's Propagator
template <typename value_T>
bool propagateToX(const G4Eloss& table, o2::track::TrackParametrization<value_T>& track, value_T x, value_T maxSnp, value_T maxStep)
{
  using Propagator = o2::base::PropagatorImpl<value_T>;
  auto* propagator = Propagator::Instance();
  const double direction = x > track.getX() ? 1. : -1.;
  bool last = false;
  while (!last) {
    last = std::abs(x - track.getX()) <= maxStep;
    const auto start = track.getXYZGlo();
    const value_T stepX = last ? x : static_cast<value_T>(track.getX() + direction * maxStep);
    if (!propagator->PropagateToXBxByBz(track, stepX, maxSnp, maxStep, Propagator::MatCorrType::USEMatCorrNONE)) {
      return false;
    }
    const auto end = track.getXYZGlo();
    const double momentum = track.getP();
    const double mass = track.getPID().getMass();
    const double loss = table.energyLoss({start.X(), start.Y(), start.Z()}, {end.X(), end.Y(), end.Z()}, track.getPID().getID(), momentum / mass);
    if (loss >= 0.) {
      const double energy = std::sqrt(momentum * momentum + mass * mass) - direction * loss;
      if (energy <= mass) {
        return false;
      }
      track.setQ2Pt(track.getQ2Pt() * momentum / std::sqrt(energy * energy - mass * mass));
    } else {
      const auto budget = propagator->getMatBudget(Propagator::MatCorrType::USEMatCorrLUT, start, end);
      if (!track.correctForELoss(-direction * budget.length * budget.meanRho)) {
        return false;
      }
    }
  }
  return true;
}

} // namespace o2::tpc::g4_eloss

#endif
