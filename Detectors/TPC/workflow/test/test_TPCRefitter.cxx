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

#define BOOST_TEST_MODULE Test TPCRefitter
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include <vector>
#include "CommonDataFormat/InteractionRecord.h"
#include "SimulationDataFormat/DigitizationContext.h"
#include "TPCWorkflow/TPCRefitter.h"

using o2::steer::EventPart;
using o2::trackstudy::findCollision;

namespace
{
const o2::InteractionRecord startIR(0, 1000); // start of the TF

/// collisions every 800 bunch crossings (100 TPC time bins), the first one 100 time bins after the start of the TF
o2::steer::DigitizationContext makeContext(const std::vector<std::vector<EventPart>>& parts)
{
  o2::steer::DigitizationContext context;
  context.getEventParts() = parts;
  for (size_t i = 0; i < parts.size(); ++i) {
    context.getEventRecords().emplace_back(startIR + static_cast<int64_t>(800 * (i + 1)), 0.);
  }
  context.setNCollisions(parts.size());
  return context;
}
} // namespace

// one source: the number of the event is the number of the collision
BOOST_AUTO_TEST_CASE(FindCollision_oneSource)
{
  const auto context = makeContext({{EventPart(0, 0)}, {EventPart(0, 1)}, {EventPart(0, 2)}});
  for (int event = 0; event < 3; ++event) {
    BOOST_CHECK_EQUAL(findCollision(context, 0, event, 0.f, startIR), event); // for each time
    BOOST_CHECK_EQUAL(findCollision(context, 0, event, 1000.f, startIR), event);
  }
}

// the events of the second source start with the third collision
BOOST_AUTO_TEST_CASE(FindCollision_twoSources)
{
  const auto context = makeContext({{EventPart(0, 0)}, {EventPart(0, 1)}, {EventPart(1, 0)}, {EventPart(0, 2), EventPart(1, 1)}});
  BOOST_CHECK_EQUAL(findCollision(context, 0, 1, 200.f, startIR), 1);
  BOOST_CHECK_EQUAL(findCollision(context, 0, 2, 200.f, startIR), 3);
  BOOST_CHECK_EQUAL(findCollision(context, 1, 0, 200.f, startIR), 2);
  BOOST_CHECK_EQUAL(findCollision(context, 1, 1, 200.f, startIR), 3);
}

// embedding: two background events are used for five collisions, the one closest to the track is taken
BOOST_AUTO_TEST_CASE(FindCollision_reusedEvents)
{
  const auto context = makeContext({{EventPart(0, 0), EventPart(1, 0)}, {EventPart(0, 1), EventPart(1, 1)}, {EventPart(0, 0), EventPart(1, 2)}, {EventPart(0, 1), EventPart(1, 3)}, {EventPart(0, 0), EventPart(1, 4)}});
  BOOST_CHECK_EQUAL(findCollision(context, 0, 0, 90.f, startIR), 0);
  BOOST_CHECK_EQUAL(findCollision(context, 0, 0, 310.f, startIR), 2);
  BOOST_CHECK_EQUAL(findCollision(context, 0, 0, 480.f, startIR), 4);
  BOOST_CHECK_EQUAL(findCollision(context, 0, 1, 480.f, startIR), 3);
  BOOST_CHECK_EQUAL(findCollision(context, 1, 3, 90.f, startIR), 3); // the signal is used once
}

// events which are not in the context
BOOST_AUTO_TEST_CASE(FindCollision_missing)
{
  const auto context = makeContext({{EventPart(0, 0)}, {EventPart(0, 1)}});
  BOOST_CHECK_EQUAL(findCollision(context, 0, 2, 100.f, startIR), -1);
  BOOST_CHECK_EQUAL(findCollision(context, 1, 0, 100.f, startIR), -1);
  BOOST_CHECK_EQUAL(findCollision(makeContext({}), 0, 0, 100.f, startIR), -1);
}
