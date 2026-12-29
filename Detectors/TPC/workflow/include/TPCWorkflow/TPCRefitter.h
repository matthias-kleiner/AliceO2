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

#ifndef O2_TPC_DATA_FILTER_H
#define O2_TPC_DATA_FILTER_H

#include "ReconstructionDataFormats/GlobalTrackID.h"
#include "Framework/DataProcessorSpec.h"

namespace o2
{
struct InteractionRecord;
namespace steer
{
class DigitizationContext;
}
} // namespace o2

namespace o2::trackstudy
{
/// create a processor spec
o2::framework::DataProcessorSpec getTPCRefitterSpec(o2::dataformats::GlobalTrackID::mask_t srcTracks, o2::dataformats::GlobalTrackID::mask_t srcClus, bool useMC, bool requestCosmics = false);

/// \return returns the number of the collision to which a simulated event belongs, -1 if the event is not in the context
/// The number of the event is in general not the number of the collision, if there are several sources. A background event can be
/// used for several collisions: the one closest in time is returned
/// \param context collisions with the source and the number of their events
/// \param source source of the event (from the MC label)
/// \param event number of the event in this source (from the MC label)
/// \param timeBin time of the track in TPC time bins from the start of the TF
/// \param startIR start of the TF
int findCollision(const o2::steer::DigitizationContext& context, const int source, const int event, const float timeBin, const o2::InteractionRecord& startIR);

} // namespace o2::trackstudy

#endif
