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

/// \file  TPCMShapeCorrection.cxx
/// \brief Definition of TPCMShapeCorrection class
///
/// \author Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#include "TPCCalibration/TPCMShapeCorrection.h"
#include <TFile.h>
#include <TTree.h>
#include "Framework/Logger.h"
#include <algorithm>
#include <cmath>

using namespace o2::tpc;

void TPCMShapeCorrection::dumpToFile(const char* file, const char* name)
{
  TFile out(file, "RECREATE");
  TTree tree(name, name);
  tree.SetAutoSave(0);
  tree.Branch("TPCMShapeCorrection", this);
  tree.Fill();
  out.WriteObject(&tree, name);
}

void TPCMShapeCorrection::dumpToFileSlices(const char* file, const char* name, int nSlices)
{
  const int nPotentials = mMShapes.mTimeMS.size();
  if (nPotentials == 0 || nSlices <= 0) {
    LOGP(error, "Nothing to store: {} M-shapes, {} slices", nPotentials, nSlices);
    return;
  }
  // rounded up: the last slice can have less values, and there are less slices if there are not enough values
  const int nValuesPerSlice = (nPotentials + nSlices - 1) / nSlices;
  for (int i = 0; i * nValuesPerSlice < nPotentials; ++i) {
    TPCMShapeCorrection corr = *this;
    const int idx = i * nValuesPerSlice;
    const int idxNext = idx + nValuesPerSlice; // first value of the next slice
    const bool isLast = idxNext >= nPotentials;

    // each slice contains also the last value of the previous slice and the first two values of the next slice
    const int idxStart = std::max(idx - 1, 0);
    const int idxEnd = std::min(idxNext + 2, nPotentials);

    corr.mMShapes.mTimeMS = std::vector<double>(mMShapes.mTimeMS.begin() + idxStart, mMShapes.mTimeMS.begin() + idxEnd);
    corr.mMShapes.mBoundaryPotentialIFC = std::vector<BoundaryPotentialIFC>(mMShapes.mBoundaryPotentialIFC.begin() + idxStart, mMShapes.mBoundaryPotentialIFC.begin() + idxEnd);

    // the validity ends where the one of the next slice starts, with an additional margin for the first and the last slice
    long tsCCDBStart = mMShapes.mTimeMS[idx];
    if (i == 0) {
      tsCCDBStart -= 2. * mMaxDeltaTimeMS;
    }
    long tsCCDBEnd = mMShapes.mTimeMS[isLast ? (nPotentials - 1) : idxNext];
    if (isLast) {
      tsCCDBEnd += 2. * mMaxDeltaTimeMS;
    }
    const std::string fileOut = fmt::format("{}_{}_{}_{}.root", file, i, tsCCDBStart, tsCCDBEnd);
    corr.dumpToFile(fileOut.data(), name);
  }
}

void TPCMShapeCorrection::loadFromFile(const char* inpf, const char* name)
{
  TFile out(inpf, "READ");
  TTree* tree = (TTree*)out.Get(name);
  setFromTree(*tree);
}

void TPCMShapeCorrection::setFromTree(TTree& tpcMShapeTree)
{
  TPCMShapeCorrection* mshapeTmp = this;
  tpcMShapeTree.SetBranchAddress("TPCMShapeCorrection", &mshapeTmp);
  const int entries = tpcMShapeTree.GetEntries();
  if (entries > 0) {
    tpcMShapeTree.GetEntry(0);
  } else {
    LOGP(error, "TPCMShapeCorrection not found in input file");
  }
  tpcMShapeTree.SetBranchAddress("TPCMShapeCorrection", nullptr);
}

BoundaryPotentialIFC TPCMShapeCorrection::getBoundaryPotential(const double timestamp) const
{
  const auto& time = mMShapes.mTimeMS;
  if (time.empty()) {
    return BoundaryPotentialIFC{};
  }
  // find closest stored M-Shape: the first one at or after the timestamp, or the one before
  const auto lower = std::lower_bound(time.begin(), time.end(), timestamp);
  auto closest = lower;
  if ((lower == time.end()) || ((lower != time.begin()) && (std::abs(timestamp - *(lower - 1)) < std::abs(timestamp - *lower)))) {
    --closest;
  }
  if (std::abs(timestamp - *closest) < mMaxDeltaTimeMS) {
    return mMShapes.mBoundaryPotentialIFC[std::distance(time.begin(), closest)];
  }
  return BoundaryPotentialIFC{};
}
