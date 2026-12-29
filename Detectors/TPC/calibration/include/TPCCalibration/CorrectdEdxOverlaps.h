// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file CorrectdEdxOverlaps.h
/// \brief Charge which the clusters of the tracks got from other tracks and from clusters without track, for the correction of the dE/dx at high occupancy

#ifndef ALICEO2_TPC_CORRECTDEDXOVERLAPS_H
#define ALICEO2_TPC_CORRECTDEDXOVERLAPS_H

#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <span>
#include <utility>
#include <vector>
#include "DataFormatsTPC/ClusterNative.h"
#include "DataFormatsTPC/TrackTPC.h"
#include "DataFormatsTPC/VDriftCorrFact.h"
#include "GPUTPCGeometry.h"
#include "TPCCalibration/dEdxOverlapParam.h"

namespace o2::tpc
{

/// \brief overlap of one cluster of a track with other tracks and with clusters without track
struct ClusterOverlap {
  float tracks = 0.f;      ///< charge from other tracks / own charge
  float free = 0.f;        ///< charge of the clusters without track inside the cluster / charge of the cluster
  float weight = 1.f;      ///< weight from the distance of the cluster to the track
  bool isGapTaken = false; ///< the track has no cluster in a row before this one (in the order of the cluster references), but there is another cluster at its place: the signal was not below threshold

  /// \return charge from others / own charge
  /// \param charge charge of the cluster with all other corrections
  /// \param mean truncated mean of the charges of the track, in the same units
  float getExtraCharge(const float charge, const float mean, const dEdxOverlapParam& param) const
  {
    return tracks + ((free > 0.f && charge > 0.f && mean > 0.f) ? param.scaleFree * std::pow(free * charge * param.meanMIP / mean, param.powerFree) : 0.f);
  }
};

/// \brief expected charge of the other tracks and of the clusters without track in every cluster of every track of a timeframe
///
/// The position of a track in a pad row is interpolated between its neighbouring clusters in pad and time as measured, so neither the time of the track nor the distortions matter. The expected charge of
/// a track in a cluster is its dE/dx times its path length, times the part of its pulse in the 5 x 5 window of the cluster finder, shared between the peaks about as the cluster finder does it (from the positions of the clusters, the digits are not known).
/// Particles which are reconstructed as two tracks are found first, none of the two is corrected for the other one, which would be its own charge.
///
/// How to use, once per timeframe after the reconstruction of all tracks:
/// CorrectdEdxOverlaps overlaps;
/// overlaps.setNThreads(8);
/// overlaps.setTPCVDrift(vDriftCorrFact);                     // calibrated drift velocity, optional
/// overlaps.process(clusterIndex, tracks, clusterReferences); // the dE/dx of the tracks has to be filled
/// overlaps.getOverlaps(iTrack);                              // one entry per cluster reference of the track, input of CalculatedEdx
class CorrectdEdxOverlaps
{
 public:
  /// \param nThreads number of threads, one sector per task
  void setNThreads(const int nThreads) { mNThreads = nThreads; }

  /// set the calibrated drift velocity; without it the nominal one of ParameterGas is used
  void setTPCVDrift(const VDriftCorrFact& v) { mVDrift = v.getVDrift(); }

  /// calculate the overlaps of all clusters of all tracks, with the constants of dEdxOverlapParam. Uses its own threads, only one call at a time per object
  void process(const ClusterNativeAccess& clusters, std::span<const TrackTPC> tracks, std::span<const TPCClRefElem> clusterReferences);

  /// \return overlaps of the clusters of a track, in the order of its cluster references, valid until the next call of process()
  std::span<const ClusterOverlap> getOverlaps(const size_t track) const { return {mOverlaps.data() + mFirstOverlap[track], mFirstOverlap[track + 1] - mFirstOverlap[track]}; }

  /// replace qTot and the numbers of clusters of a track by the corrected ones, qMax stays
  /// A track without corrected dE/dx gets none at all, also not as alternative one: the AOD would take the alternative, uncorrected one instead
  /// \param keepOriginal copy the dE/dx of the tracker to getdEdxAlt()
  /// \return true if the track has a corrected dE/dx, otherwise qTot is 0 as for tracks without dE/dx in the tracker
  static bool setCorrecteddEdx(TrackTPC& track, const dEdxInfo& corrected, bool keepOriginal);

  /// \return number of pairs of tracks which are the same particle
  size_t getNSameParticle() const { return mSameParticle.size(); }

  /// \return memory after the last timeframe [bytes]: result and buffers of all threads, without the short-lived lists of pairs
  size_t getMemory() const { return mMemory; }

 private:
  using Geo = o2::gpu::GPUTPCGeometry;

  /// position of a track in a pad row
  struct RowPoint {
    float pad;
    float time;
    float tanPhi; ///< dy/dx in the sector, 0 if the position is not interpolated
    uint32_t track;
    int32_t cluster;   ///< index of the cluster in the row, -1: the track has no cluster in this row
    uint32_t overlap;  ///< index in mOverlaps; without cluster: of the next cluster of the track
    uint32_t crossing; ///< same for all clusters of the track in this crossing of the row (split clusters), the charge of the track is expected only once: index in mOverlaps of the first one
    /// \return true for the second and further clusters of a crossing
    bool isFurther() const { return crossing != overlap; }
  };

  struct Hit {
    int sector;
    int row;
    int index;
    float y;
    float time;
  };

  /// what is needed of a track as a neighbour
  struct TrackInfo {
    float dEdx;
    float tgl;
    float x;
    float z;
  };

  /// contributions to the width of the pulse of a track, the same for all clusters
  struct PulseWidth {
    float diffusionT;  ///< [sqrt(cm)]
    float diffusionL;  ///< [sqrt(cm)]
    float electronics; ///< [time bins]
    float timeBin;     ///< drift length in a time bin [cm]
  };

  /// buffers of a thread, kept for all sectors
  struct Buffers {
    std::array<std::vector<RowPoint>, Geo::NROWS> points; ///< sorted in time
    std::vector<Hit> hits;
    std::vector<uint8_t> peaks; ///< map of the peaks of the clusters of a row, one bit per pad and time bin, all 0 between two rows
    std::vector<uint8_t> attached;
    std::vector<std::pair<float, int>> freeClusters; ///< time and index
    std::vector<const RowPoint*> nearTracks;
    std::vector<int> nearFree;
    std::vector<uint64_t> pairs;
    std::vector<uint32_t> closest;
    std::vector<uint32_t> firstOfBin; ///< for the sorting in time
    std::vector<RowPoint> sorted;     ///< for the sorting in time
    size_t getMemory() const;
  };

  /// \return width of the pulse from the parameters of the gas and of the electronics and the drift velocity
  PulseWidth getPulseWidth() const;

  /// positions of all tracks in the rows of a sector, from their clusters and between them; sets the weights of the clusters
  void fillPoints(int sector, Buffers& buffers);

  static void sortInTime(std::vector<RowPoint>& points, Buffers& buffers);

  /// tracks which have no cluster next to the cluster of another track
  void findPairs(int sector, Buffers& buffers) const;

  /// keep the pairs with many of these rows, and all pairs of the tracks which are parts of the same longer track
  void selectSameParticle(std::vector<Buffers>& buffers);

  /// key of a pair of tracks, the same for both orders
  static uint64_t getPair(const uint32_t a, const uint32_t b) { return static_cast<uint64_t>(std::min(a, b)) << 32 | std::max(a, b); }

  /// \return true if the two tracks are the same particle
  bool isSameParticle(uint32_t track, uint32_t other) const;

  void calculateRow(int sector, int row, Buffers& buffers);

  /// run a function(sector, buffers) for all sectors
  template <typename Function>
  void forSectors(std::vector<Buffers>& buffers, Function&& function) const;

  const ClusterNativeAccess* mClusters = nullptr;
  std::span<const TrackTPC> mTracks{};
  std::span<const TPCClRefElem> mClusterReferences{};
  std::vector<TrackInfo> mTrackInfo{};
  std::array<std::vector<uint32_t>, constants::MAXSECTOR> mTracksOfSector{};
  std::vector<uint64_t> mSameParticle{};   ///< pairs of tracks (getPair), sorted
  std::vector<uint8_t> mHasSameParticle{}; ///< per track
  std::vector<uint32_t> mFirstOverlap{};   ///< per track
  std::vector<ClusterOverlap> mOverlaps{};
  PulseWidth mPulseWidth{};
  float mVDrift = 0.f; ///< calibrated drift velocity [cm/us], 0: not set
  size_t mMemory = 0;
  int mNThreads = 1;
};

} // namespace o2::tpc

#endif
