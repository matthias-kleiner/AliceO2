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

/// \file ElectronTransport.h
/// \brief Definition of the electron transport
/// \author Andi Mathis, TU München, andreas.mathis@ph.tum.de

#ifndef ALICEO2_TPC_ElectronTransport_H_
#define ALICEO2_TPC_ElectronTransport_H_

#include "TPCBase/ParameterDetector.h"
#include "TPCBase/ParameterGas.h"

#include "TPCBase/Mapper.h"
#include "MathUtils/RandomRing.h"

namespace o2
{
namespace tpc
{

/// \class ElectronTransport
/// This class handles the electron transport in the active volume of the TPC.
/// In particular, in deals with the diffusion of the charge cloud while drifting towards the readout chambers and the
/// loss of electrons during that drift due to attachement.

class ElectronTransport
{
 public:
  static ElectronTransport& instance()
  {
    static ElectronTransport electronTransport;
    return electronTransport;
  }

  /// Constructor
  /// \param rng random generator to fill the random rings from, gRandom if null
  explicit ElectronTransport(TRandom* rng = nullptr);

  /// Destructor
  ~ElectronTransport() = default;

  /// Move the random rings to new positions drawn from rng
  void setRandomRingPositions(TRandom& rng);

  /// Update the OCDB parameters cached in the class. To be called once per event
  void updateParameters(float vdrift = 0);

  /// Drift of electrons in electric field taking into account diffusion
  /// \param posEle GlobalPosition3D with start position of the electrons
  /// \return driftTime Drift time taking into account diffusion in z direction
  /// \return GlobalPosition3D with position of the electrons after the drift taking into account diffusion
  GlobalPosition3D getElectronDrift(GlobalPosition3D posEle, float& driftTime);

  /// Put an electron, which was moved across the central electrode by the distortions, back next to the central electrode on its side
  /// \param posEle position of the electron, z is changed if it is on the wrong side
  /// \param side side of the TPC on which the electron was created
  /// \return additional drift time for the distance behind the central electrode, 0 if the electron is on its side
  float keepSide(GlobalPosition3D& posEle, const Side side) const;

  /// Drift of electrons in electric field taking into account diffusion with 3 sigma of the width
  /// \param posEle GlobalPosition3D with start position of the electrons
  /// \return GlobalPosition3D with position of the electrons after the drift taking into account diffusion with
  /// 3 sigma of the width
  bool isCompletelyOutOfSectorCoarseElectronDrift(GlobalPosition3D posEle, const Sector& sector) const;

  /// Attachment probability for a given drift time
  /// \param driftTime Drift time of the electron
  /// \return Boolean whether the electron is attached (and lost) or not
  bool isElectronAttachment(float driftTime);

  /// Compute electron drift time from z position
  /// \param zPos z position of the charge
  /// \param signChange If the zPosition of the charge is shifted to the other TPC side, the drift length needs to be
  /// accordingly longer. In such cases, this parameter is set to -1
  /// \return Time of the charge
  float getDriftTime(float zPos, float signChange = 1.f) const;

 private:
  /// Circular random buffer containing random values of the Gauss distribution to take into account diffusion of the
  /// electrons
  math_utils::RandomRing<> mRandomGaus;
  /// Circular random buffer containing flat random values to take into account electron attachment during drift
  math_utils::RandomRing<> mRandomFlat;
  const ParameterDetector* mDetParam; ///< Caching of the parameter class to avoid multiple CDB calls
  const ParameterGas* mGasParam;      ///< Caching of the parameter class to avoid multiple CDB calls
  float mVDrift = 0;                  ///< VDrift for current timestamp
};

inline bool ElectronTransport::isElectronAttachment(float driftTime)
{
  if (mRandomFlat.getNextValue() < mGasParam->AttCoeff * mGasParam->OxygenCont * driftTime) {
    return true; /// electron is attached and lost
  } else {
    return false; /// not attached
  }
}

inline float ElectronTransport::getDriftTime(float zPos, float signChange) const
{
  float time = (mDetParam->TPClength - signChange * std::abs(zPos)) / mVDrift;
  return time;
}

inline float ElectronTransport::keepSide(GlobalPosition3D& posEle, const Side side) const
{
  constexpr float zMin = 1.e-4f; // distance to the central electrode [cm], z must not be 0: its sign defines the side
  const float zSign = (side == Side::A) ? 1.f : -1.f;
  if (zSign * posEle.Z() >= 0.f) {
    return 0.f;
  }
  const float extraDriftTime = getDriftTime(posEle.Z(), -1.f) - getDriftTime(0.f);
  posEle.SetZ(zSign * zMin);
  return extraDriftTime;
}
} // namespace tpc
} // namespace o2

#endif // ALICEO2_TPC_ElectronTransport_H_
