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

/// \file fineMapCreatorGBL.C
/// \brief Fine level of the TPC space-charge distortion map from the unbinned residuals: per ITS-TPC track a TPC-only GBL fit, the
/// unbiased residuals of its clusters summed per voxel of the map-creation grid, and the voxel solve of the slope model.
///
/// Per track:
/// - the TPC clusters as the residual stream stores them (uncorrected, at the track's time), y snapped back to the 1/64-pad cluster grid
///   and, with clusterBiasFile, corrected for the cluster-position biases of the reconstruction (ClusterBiasCorrection.h: pad-phase
///   S-curve, sector-edge truncation), then corrected with the base correction
///   d = d_map + lumiScale * d_derivative (both evaluated at the cluster; lumiScale from the TF's IDC as in the reconstruction,
///   LumiScaleMode::DerivativeMap) and optionally with a previous fine map (the iteration); along the motion (a cluster on a row not
///   beyond the previous one is dropped);
/// - clusters near the stack boundaries, on the first / last rows and at the sector edges (on the pad plane) stay in the fit with their
///   errors x ExcludedSigmaScale: they hardly pull the track, and their unbiased residuals are summed like the others;
/// - reference: the ITS track propagated cluster to cluster with the PropagatorD (field map, LUT energy loss or with env FINE_G4_DEDX the
///   GEANT4 tables (G4Eloss), the mass hypothesis of the
///   tracking = the stored track's PID); one GBL point per cluster with the step Jacobian (helix in the mean local Bz, central
///   differences) and a thin scatterer every ScatterEvery points with the x/X0 of its steps (Highland with the PID's mass, the charge and
///   the momentum of the pass's seed, the log term of the whole track); the seed takes GBL's correction at the first cluster every
///   pass; from FirstOutlierPass on, measurements beyond OutlierSigma of the previous pass's fit are dropped; a track stops once no new
///   outlier appears and GBL's correction is negligible;
/// - per cluster the unbiased residual r m^2 / e^2 (m: its error in the fit, e: GBL's residual error) with the variance sigma^2 + u,
///   u = v m^2 / (m^2 - v), v = m^2 - e^2 (sigma: the cluster's own error); the voxel from the best position y - r sigma^2 / (sigma^2 + u)
///   (cluster and prediction combined: binning by the measured position is Berkson); unbiased pull > OutlierSigma and the outermost
///   skipEdgePads pads of the row (argument, default 1; the best position moved onto the pad plane by the cluster's own correction)
///   not summed;
/// - bestEdgeBiasFile: the edge part of the cluster bias as a function of the BEST position (ClusterBiasCorrection.h text table,
///   E records only, dist = d_best = pads of the best position from the pad-plane edge; built from the fine pass's own edge tree of
///   no-distortion MC with makeEdgeBestTable.C): per summed residual r_y += sign(y) * B(d_best, unit, drift, |t|, class) with t the
///   voxel model's slope, applied after the outlier and edge cuts (the table is the mean bias of exactly these clusters). The cluster
///   itself, its weight and its voxel are not changed.
///   edgeBiasInFit: instead, the CLUSTERS are corrected inside the track fit (the fitted track is then no longer pulled by the
///   biased clusters): after every pass each TPC cluster gets y = y_0 + sign(y) * B(d_pred, ...), d_pred = pads of the unbiased track
///   position (this pass's fit without the cluster) from the pad-plane edge, t from this pass's reference; the next pass fits the
///   corrected clusters, and the fit is converged only once the corrections no longer change (1 um). The table must then be indexed
///   by d_pred (makeEdgeBestTable.C byPred, from the edge tree's dPred).
/// Voxel model ((dX, dY, dZ) = measured - true, as voxResTree): r_y = dY - t dX, r_z = dZ - c dX with t = dy/dx, c = dz/dx of the track;
/// dX, dY from the y channel, then dZ = <r_z> + <c> dX. Errors scaled by sqrt(chi2 / ndf) if > 1.
///
/// No smoothing here: DS = D (the voxel solve). The map is smoothed from the per-voxel sums (writeSums: tree fineSums) with smoothVoxelMap.C
/// (source "fineSums"), which also adds the sums of several runs (e.g. the chunks of a split GRID stage 3). Iterations: a second run with
/// fineMapInput = the smoothed map of the first, subtracted from the clusters after the base correction; with addBackFineMap the
/// subtracted correction is added back to each residual (r_y + S_Y - t S_X, r_z + S_Z - c S_X, the voxel model), so the output (D, sums)
/// is the full fine map S + what the first one left, else only the latter (e.g. injection tests: the recovered part of an injected map).
///
/// ITS clusters and primary vertex in the fit (itsInFit, for tests; ITS-TPC tracks with at least MinITSClusters ITS clusters): the points
/// of the residual stream (reference + residual; ITS in the sensor's tracking frame of the ideal geometry for MC, the aligned one for data)
/// in front of the TPC clusters, a scatterer at every point before the TPC and scatterer points every GapStep in the gap to the TPC, the
/// reference from the vertex (or the innermost ITS cluster) on; only the TPC clusters' unbiased residuals are summed. The track's kinks are
/// then fitted: the reference does not follow them, so the slopes of the voxel model should be the fitted track's (fitSlopes).
/// The scattering before the TPC has non-Gaussian tails (single large-angle and nuclear scatters; in MC 3-5 % of the gap kinks beyond 3
/// sigma of Highland): from the first outlier pass on, a kink there with |residual / error| > KinkTailPull (the larger of its two
/// directions) gets its variance x (pull / KinkTailPull)^2 for this track and the fit continues until no kink is beyond. Otherwise a hard
/// scatter in the gap bends the TPC part of the track towards the ITS direction, a bias of the slope regressor (in no-dist MC a radial dX
/// tilt OROC1 - OROC3 of 16 um, 7 um with the inflation; a scaled Gaussian core in the gap on top changes it by ~1 um).
/// kinkQAEvery > 0 (with itsInFit): per sampled track the kink residuals of the scatterers before the TPC with their prior (Highland) and
/// post-fit errors: unit Gaussian pulls residual / error if the modelled scattering is right (tree kinkQA in <output stem>.kinkQA.root).
/// edgeTreePads > 0: the edge tree (tree edgeTree in <output stem>.edgeTree.root, for studies of the cluster biases at the pad plane's
/// edge; one entry per fitted track of every edgeTreeEvery-th track of a TF with a TPC cluster within edgeTreePads pads of the edge at the
/// measured, best or true position): the track's TF (file, entry, CTP luminosity, IDC, lumi scale), occupancy (TrackDataCompact::multStack
/// per stack: the reconstruction's TPC occupancy map over the track's time span) and fit, and per such cluster its row, sector, nominal x,
/// stack and occupancy of its stack (mult), measured pad-plane y before any correction (padY0, snapped), after the cluster-bias correction (padY), the best position on the pad
/// plane (bestPadY), z, slope (tgSlp: the residual stream's = ITS-extrapolated reference's; tgSlpFit: the fitted track's, as the voxel
/// model; NaN without a residual), flags, de-weighting, the unbiased residuals with the cluster's and the track's errors, the y/x bin and what
/// the fine pass did with it (status: 0 summed, 1 outlier of the fit's last pass, 2 flagged, 3 no residual, 4 unbiased pull > OutlierSigma,
/// 5 within SkipEdgePads at the best position (edgeByPred: at the track without the cluster), 6 outside the grid, 7 not in the fit's last pass, 8 beside a dead pad) and the distances from the edge in pads
/// (d = (pad plane edge - side * y) / pad width, side = the sign of padY0; pad-0 centre at d = 0.5) of the measured, best and true position.
/// MC (trkMC in the input, e.g. --enable-mc residuals): the true y (yTrue) at the cluster's row, from TrackDataMC::parTPCIn swept row by row
/// (sector frame, nominal row x, material LUT, true PID) for a usable truth (parTPCIn, not fake, distTPCRef <= EdgeTreeMaxDistTPCRef).
/// Tests of the fit near the edge on such tracks (MC, needs the edge tree; a track without a complete truth is dropped): truthClusters: every
/// TPC cluster y = the truth + Gaussian noise of the cluster's error (no cluster bias at all); edgeRemovePads > 0: the clusters within this
/// many pads of the edge at the true position practically out of the fit (errors x RemovedSigmaScale), their unbiased residuals still there;
/// edgeWeightByTruth: the de-weighting within EdgePads decided at the true position instead of the measured one.
/// edgeFitPads > 0 replaces the de-weighting within EdgePads, which is decided by the cluster's own measured position: near that line clusters
/// with an inward fluctuation keep their weight and those with an outward one lose it, a selection on the cluster's noise that pulls the fit
/// inward, worst for tracks riding along the edge. Instead the clusters within edgeFitPads of the edge at the track WITHOUT the cluster are
/// practically out of the fit (errors x RemovedSigmaScale), re-decided after every pass; the first pass by the measured position with a margin
/// of one pad, which with MinFitClusters also drops the tracks riding along the edge over most of their length.
/// centreFitPads > 0 (with edgeFitPads): the same at the sector centre (the IROC / OROC spacer cross along y = 0), in the rows
/// centreFitRowFirst - centreFitRowLast: clusters within centreFitPads of the centre line at the track WITHOUT the cluster practically out of the
/// fit, still summed, so that the cross is measured against a prediction from clusters outside it; with MinFitClusters the tracks riding
/// along the centre (whose prediction moves with the shifted clusters, so that cluster - prediction cannot see the shift) drop out.
/// centreBiasFile (with centreFitPads): the spacer cross as a per-cluster table (a cluster truncation at the GEM spacer, not a distortion),
/// lines "group class bin shift_um" (group 0 rows 0-9, 1 10-24, 2 25-62, 3 63-151; class -1 = all, 0 normal, 1 split pad / shared, 2 single pad
/// on the pad centre; bin = 0.25 pads of the track's distance from y = 0, 0-23; shift = the push AWAY from the centre): subtracted from the
/// summed residual by the track without the cluster and the class, like the edge table (bestEdgeBiasFile by d_pred), so the map holds only
/// the distortion there; the soft centre zone of the merge should then be off (smoothVoxelMap.C softCentrePads 0). The file may also hold
/// lines "sector side row bin shift_um" (side 0 = -y, 1 = +y): a data-driven table per sector x side x pad row, used first where present.
/// centreBiasInFit (with centreBiasFile and edgeFitPads; meant with centreFitPads 0): the table applied to the clusters INSIDE the track fit,
/// between the fit passes at the track without the cluster (as edgeBiasInFit for the edge table), instead of to the summed residuals: the
/// centre clusters stay in the fit without pulling the track, so the track at the line is not smeared by a gap; the summed residuals already
/// hold the correction, centreRowSums record the residual before it (the full push, the next table directly).
/// centreRowSums (with edgeQA; meant with centreFitPads): the per-row sums for the next table in the same pass (histogram edgeQA_centreRow:
/// sector x side x row x 0.25-pad bin by the track without the cluster, all |z/x|, the residual before any centre table). With the centre zone
/// out of the fit the tracks never see the clusters near the line nor the table, so the push is measured in full and does not depend on the
/// table subtracted here: table = push - its 4-6 pad level; if it equals the table subtracted, this pass is final, else rerun with the new one.
/// The log counts the centre riders (tracks lost only through the centre zone).
/// deadPadFile ("sector row pad", pad = pad number in the row; the dead channel map): a dead pad cuts the charge cloud like the pad plane's edge, so
/// the clusters beside it are shifted by up to a pad. Clusters within deadPadMargin pads of a dead pad at the track WITHOUT the cluster are out of the fit
/// (with edgeFitPads) and not summed (status 8), and the voxels there are left to the smoothing.
/// edgeByPred: the skipEdgePads cut, the y/x bin and the lookup in bestEdgeBiasFile by the track WITHOUT the cluster (d_pred) instead of the
/// best position (d_best), so that nothing there depends on the cluster's own noise; z/x stays at the best position. The table must then be
/// indexed by d_pred, from a fine pass with the same setting. Binning by the prediction alone is Berkson through the prediction's error.
///
/// TF time and IDC: the first orbit (records tree) and the CTPLumi of every TF are read first, with the time window cut of
/// staticMapCreatorCPM.C (firstTFTime / lastTFTime: the TFs of the coarse map of that window); the TFs are sorted in time and the TPC
/// scaler objects fetched from the CCDB in that order (each once); the IDC (mean of A and C side) and the lumi scale per TF go into a table.
/// Only this reader thread touches the input files and the CCDB (TGrid is not thread-safe): it reads one TF after the other into memory,
/// the fit threads take chunks of its tracks. With a derivative map, TFs without a valid scaler object are skipped; without one, the map
/// is applied as is (no IDC needed, e.g. the coarse map of the same time window).
///
/// Output: voxResTree (D = (dX, dY, dZ), E, flags DistDone | DispDone where solved; DS = D; binning, CTP / IDC means and medians in the user info) and the OrbitLumiInfo tree as staticMapCreatorCPM.C, with the per-TF IDC values; with writeSums also the tree fineSums
/// (per voxel and charge the sums of the solve, float) for adding outputs.
///
/// The GBL, Mille (GBL >= V04 includes its headers) and Eigen headers and libGBL are not on ROOT's paths in an O2 environment; e.g. in alienv:
///   GBL=$BASEDIR/$(tr ':' '\n' <<< "$LOADEDMODULES" | grep '^GBL/')
///   MILLE=$BASEDIR/$(tr ':' '\n' <<< "$LOADEDMODULES" | grep '^Mille/')
///   EIGEN=$(ls -d $BASEDIR/Eigen3/* | tail -1)
///   export ROOT_INCLUDE_PATH=$GBL/include:$MILLE/include:$EIGEN/include/eigen3:$ROOT_INCLUDE_PATH
///   export LD_LIBRARY_PATH=$GBL/lib:$MILLE/lib:$LD_LIBRARY_PATH
///   root -l -b -q 'fineMapCreatorGBL.C+("files.txt", 568041, "fineVoxRes.root", "corrMap.root", "corrMapDerivative.root")'

#if !defined(__CLING__) || defined(__ROOTCLING__)
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdlib>
#include <deque>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <sys/resource.h>
#include <unistd.h>

#include <Eigen/Core>
#include <Eigen/Dense>

#include "GblPoint.h"
#include "GblTrajectory.h"

#include "TFile.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoVolume.h"
#include "TGrid.h"
#include "TH1D.h"
#include "TKey.h"
#include "TNamed.h"
#include "TROOT.h"
#include "TSpline.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"

#include "Algorithm/RangeTokenizer.h"
#include "CCDB/BasicCCDBManager.h"
#include "CommonConstants/LHCConstants.h"
#include "CommonUtils/ConfigurableParam.h"
#include "CommonUtils/TreeStreamRedirector.h"
#include "CorrectionMapsHelper.h"
#include "DataFormatsCTP/LumiInfo.h"
#include "DataFormatsParameters/GRPLHCIFData.h"
#include "DataFormatsParameters/GRPMagField.h"
#include "DetectorsBase/MatLayerCylSet.h"
#include "DetectorsBase/Propagator.h"
#include "Framework/Logger.h"
#include "ITSBase/GeometryTGeo.h"
#include "MathUtils/Utils.h"
#include "ReconstructionDataFormats/GlobalTrackID.h"
#include "ReconstructionDataFormats/TrackParametrization.h"
#include "SpacePoints/TrackInterpolation.h"
#include "SpacePoints/TrackResiduals.h"
#include "TPCBase/Mapper.h"
#include "TPCBaseRecSim/CDBTypes.h"
#include "TPCCalibration/TPCScaler.h"
#include "TPCFastTransform.h"

#include "ClusterBiasCorrection.h"
R__LOAD_LIBRARY(libGBL)
#else
#error This macro must run in compiled mode
#endif

namespace fine_map
{

using GID = o2::dataformats::GlobalTrackID;
using MatCorrType = o2::base::PropagatorD::MatCorrType;
using TrackParD = o2::track::TrackParametrization<double>;
using TrackResiduals = o2::tpc::TrackResiduals;

constexpr int NSectors = 36;
constexpr int NRows = 152;

// track fit, validated at the production grid (20 x 28) on data and MC
constexpr int MaxFitPasses = 7;            ///< at most; a track stops once converged
constexpr int FirstOutlierPass = 2;        ///< from this pass on, the previous pass's outliers are dropped
constexpr double OutlierSigma = 5.;        ///< outliers in the fit and of the unbiased residuals
constexpr int MinMeasurements = 30;        ///< clusters reached by the reference
constexpr double MaxSnp = 0.98;            ///< clusters beyond are dropped from the fit
constexpr int ScatterEvery = 5;            ///< a scatterer every n points with the x/X0 of its n steps
constexpr int MinFitClusters = 60;         ///< clusters not de-weighted
constexpr double ExcludedSigmaScale = 10.; ///< errors of the de-weighted clusters in the fit
constexpr double RemovedSigmaScale = 1000.; ///< errors of the clusters of the test edgeRemovePads in the fit
// clusters de-weighted in the fit, on the pad plane
constexpr int StackRows = 2;    ///< rows on each side of a stack boundary
constexpr int EdgeRows = 4;     ///< the first / last rows
constexpr double EdgePads = 2.; ///< pads from the pad plane's edge, in every row
// residuals not summed
constexpr double SkipEdgePads = 1.; ///< default of skipEdgePads: the outermost pads of the row, at the best position
// edge tree (edgeTreePads > 0)
constexpr float EdgeTreeMaxDistTPCRef = 1.f; ///< [cm] MC truth used up to this distance of parTPCIn from the track's TPC reference
// threading
constexpr size_t TFQueueDepth = 2;       ///< TFs read ahead of the fit
constexpr size_t TracksPerChunk = 16;    ///< tracks a fit thread takes at once
constexpr size_t SumsBatchSize = 100000; ///< contributions of a fit thread added to the shared sums at once
// ITS clusters and primary vertex in the track fit (itsInFit)
constexpr int RowVertex = 190;                         ///< the primary vertex in the residual stream (UnbinnedResid::isITS() is true for it too)
constexpr int MinITSClusters = 3;                      ///< for a track to be fitted
constexpr double ITSSigmaY = 0.0012;                   ///< [cm] ITS cluster errors
constexpr double ITSSigmaZ = 0.0036;                   ///< [cm]
constexpr double VertexSigmaY = 0.002;                 ///< [cm] primary vertex errors
constexpr double VertexSigmaZ = 0.005;                 ///< [cm]
constexpr double GapStep = 5.;                         ///< [cm] scatterers in the gap from the ITS to the TPC: one per step of at most this length
constexpr long IdealGeometryTimeStamp = 1704063600000; ///< GLO/Config/Geometry of MC (the ideal geometry)
constexpr double KinkTailPull = 3.;                    ///< a kink before the TPC beyond this pull gets its scattering variance x (pull / KinkTailPull)^2
constexpr double MaxKinkInflation = 1e4;               ///< at most
// fit tests (11-26, env read in the main function; defaults = the fit as before): FINE_KINK_INNER=<n> refits (same reference, same
// Jacobians) inside a pass while the kink inflation changes, FINE_CONV_SCALE=<f> factor on the convergence thresholds, FINE_TRACK_DUMP=<n>
// every n-th track's fit to <output stem>.trackDump.root (track by track comparisons of fit variants)
int gKinkInner = 0;
double gConvScale = 1.;
int gTrackDumpEvery = 0;
// smoothing
constexpr double SmoothTukey = 4.685;        ///< Tukey's bisquare constant of the robust reweighting
constexpr double SmoothCGTolerance = 1e-8;   ///< relative residual norm of the conjugate gradients
constexpr int SmoothCGMaxIterations = 20000; ///< per sector and cycle

/// resident memory of the process [GB]: the current one where /proc/self/statm exists (Linux), else the peak (getrusage)
double residentMemoryGB()
{
  std::ifstream statm("/proc/self/statm");
  long size = 0;
  long resident = 0;
  if (statm >> size >> resident) {
    return resident * double(sysconf(_SC_PAGESIZE)) / 1e9;
  }
  struct rusage usage;
  getrusage(RUSAGE_SELF, &usage);
#ifdef __APPLE__
  return usage.ru_maxrss / 1e9;
#else
  return usage.ru_maxrss / 1e6;
#endif
}

template <typename T>
double calculateMean(const std::vector<T>& values)
{
  return values.empty() ? 0. : std::accumulate(values.begin(), values.end(), 0.) / values.size();
}

template <typename T>
double calculateMedian(std::vector<T> values)
{
  if (values.empty()) {
    return 0.;
  }
  const size_t middle = values.size() / 2;
  std::nth_element(values.begin(), values.begin() + middle, values.end());
  if (values.size() % 2) {
    return values[middle];
  }
  const T upper = values[middle];
  std::nth_element(values.begin(), values.begin() + middle - 1, values.end());
  return (values[middle - 1] + upper) / 2.;
}

/// one residual file, or a .txt file with one per line
std::vector<std::string> getInputFileList(const std::string& fileInput)
{
  std::vector<std::string> files;
  if (fileInput.size() > 4 && fileInput.substr(fileInput.size() - 4) == ".txt") {
    std::ifstream list(fileInput);
    for (std::string line; std::getline(list, line);) {
      if (!line.empty() && line[0] != '#') {
        files.push_back(line);
      }
    }
  } else {
    files.push_back(fileInput);
  }
  return files;
}

/// the map-creation binning: one number = uniform, else the bin boundaries (scaled by maxZ2X in z/x)
std::unique_ptr<TrackResiduals> makeBinning(const std::string& y2xBinning, const std::string& z2xBinning, float maxZ2X)
{
  o2::conf::ConfigurableParam::setValue("scdcalib.maxZ2X", std::to_string(maxZ2X));
  auto binning = std::make_unique<TrackResiduals>();
  binning->setY2XBinning(o2::RangeTokenizer::tokenize<float>(y2xBinning));
  binning->setZ2XBinning(o2::RangeTokenizer::tokenize<float>(z2xBinning));
  binning->init();
  return binning;
}

/// the y/x grid edge of the TrackResiduals this runs with: "padplane" (the pad plane's edge in each row; O2 with the y/x edge fix) or
/// "deadzone" (x tan 10 deg - 1.5 cm; before). Written to the user info "y2xEdge" of the maps (missing in older files: "deadzone")
static std::string y2xEdgeDefinition(const o2::tpc::TrackResiduals& binning)
{
  const auto& mapper = o2::tpc::Mapper::instance();
  const float x = binning.getX(0);
  int row = 0;
  for (int other = 1; other < o2::tpc::param::NPadRows; ++other) {
    if (std::abs(o2::tpc::param::RowX[other] - x) < std::abs(o2::tpc::param::RowX[row] - x)) {
      row = other;
    }
  }
  const double halfWidth = 0.5 * mapper.getNumberOfPadsInRowSector(row) * mapper.getPadRegionInfo(o2::tpc::Mapper::REGION[row]).getPadWidth();
  return std::abs(binning.getMaxY2X(0) * x - halfWidth) < 1e-3 ? "padplane" : "deadzone";
}

/// warns if a map was binned with another y/x grid edge than the TrackResiduals this runs with (its bin centres then differ by up to
/// about a pad at the sector edges: read it with an O2 version of its own definition)
static void checkY2XEdge(const TList* userInfo, const o2::tpc::TrackResiduals& binning, const std::string& file)
{
  const auto* stored = userInfo ? userInfo->FindObject("y2xEdge") : nullptr;
  const std::string storedEdge = stored ? stored->GetTitle() : "deadzone";
  const std::string currentEdge = y2xEdgeDefinition(binning);
  if (storedEdge != currentEdge) {
    LOGP(warning, "{}: binned with the y/x grid edge \"{}\"{}, this O2 has \"{}\": the bin centres differ by up to about a pad at the sector "
                  "edges -- use an O2 version with the map's definition",
         file, storedEdge, stored ? "" : " (no y2xEdge: an older file)", currentEdge);
  }
}

/// pad-row x, pad width and the pad plane's edge (|y| of the outer edge of the outermost pad) per row
struct RowGeometry {
  std::array<double, NRows> x{};
  std::array<double, NRows> padWidth{};
  std::array<double, NRows> padPlaneEdge{};
  std::array<double, NRows> padAtYZero{}; ///< pad coordinate of y = 0 ((nPads - 1) / 2), pad 0 = the pad at the +y edge
  RowGeometry()
  {
    const auto& mapper = o2::tpc::Mapper::instance();
    for (int row = 0; row < NRows; ++row) {
      const int nPads = mapper.getNumberOfPadsInRowSector(row);
      x[row] = mapper.getPadCentre(o2::tpc::PadPos(row, 0)).X();
      padWidth[row] = mapper.getPadRegionInfo(o2::tpc::Mapper::REGION[row]).getPadWidth();
      padPlaneEdge[row] = std::max(std::abs(mapper.getPadCentre(o2::tpc::PadPos(row, 0)).Y()),
                                   std::abs(mapper.getPadCentre(o2::tpc::PadPos(row, nPads - 1)).Y())) +
                          0.5 * padWidth[row];
      padAtYZero[row] = 0.5 * (nPads - 1);
    }
  }
};

/// the rows de-weighted in the track fit: stack boundaries (first rows of OROC1 / 2 / 3) and the first / last rows
bool isExcludedRow(int row)
{
  for (int boundary : {63, 97, 127}) {
    if (row >= boundary - StackRows && row < boundary + StackRows) {
      return true;
    }
  }
  return row < EdgeRows || row >= NRows - EdgeRows;
}

/// the clusters de-weighted in the track fit: the rows above and within EdgePads of the pad plane's edge (counted in pads per row: the pad
/// plane's edge does not follow a constant y/x)
bool isExcludedFromFit(int row, double padY, const RowGeometry& geometry)
{
  if (isExcludedRow(row)) {
    return true;
  }
  const double absY = std::abs(padY);
  return absY > geometry.padPlaneEdge[row] - EdgePads * geometry.padWidth[row];
}

/// TPC cluster errors (GPUParam's parametrisation)
void clusterErrors(int row, double z, double tgSlp, double tgl, double& sigmaY, double& sigmaZ)
{
  constexpr double ErrorsY[3] = {0.06, 0.24, 0.12};
  constexpr double ErrorsZ[3] = {0.06, 0.24, 0.15};
  constexpr double PadHeight[4] = {0.75, 1.0, 1.2, 1.5};
  constexpr double DriftLength = 250.;
  const double padHeight = PadHeight[row < 63 ? 0 : (row < 97 ? 1 : (row < 127 ? 2 : 3))];
  const double drift = DriftLength - std::abs(z);
  const double angleY2 = tgSlp * tgSlp;
  const double angleZ2 = tgl * tgl * (1. + tgSlp * tgSlp);
  sigmaY = std::sqrt(ErrorsY[0] * ErrorsY[0] + ErrorsY[1] * ErrorsY[1] * padHeight * angleY2 + ErrorsY[2] * ErrorsY[2] / DriftLength / padHeight * drift);
  sigmaZ = std::sqrt(ErrorsZ[0] * ErrorsZ[0] + ErrorsZ[1] * ErrorsZ[1] * padHeight * angleZ2 + ErrorsZ[2] * ErrorsZ[2] / DriftLength / padHeight * drift);
}

/// the stack (IROC, OROC1 / 2 / 3) of a pad row
int stackOfRow(int row)
{
  return row < 63 ? 0 : (row < 97 ? 1 : (row < 127 ? 2 : 3));
}

/// the bilinear interpolation between the bin centres of the pad row in y/x and the side-oriented z/x (z/x on the A side, -z/x on the C
/// side; constant beyond the outermost centres): up to 4 voxels (sector-local index) and their weights; returns their number. A fine
/// map is applied with it.
int bilinearNodes(const TrackResiduals& binning, int row, double y2x, double z2xSide, int voxels[4], double weights[4])
{
  auto bracket = [](int nBins, double value, auto centre, int& low, double& fraction) {
    low = 0;
    fraction = 0.;
    if (nBins < 2 || value <= centre(0)) {
      return;
    }
    if (value >= centre(nBins - 1)) {
      low = nBins - 1;
      return;
    }
    while (low < nBins - 2 && value >= centre(low + 1)) {
      ++low;
    }
    fraction = (value - centre(low)) / (centre(low + 1) - centre(low));
  };
  int binY2X = 0;
  int binZ2X = 0;
  double fractionY2X = 0.;
  double fractionZ2X = 0.;
  bracket(binning.getNY2XBins(), y2x, [&](int bin) { return double(binning.getY2X(row, bin)); }, binY2X, fractionY2X);
  bracket(binning.getNZ2XBins(), z2xSide, [&](int bin) { return double(binning.getZ2X(bin)); }, binZ2X, fractionZ2X);
  int nVoxels = 0;
  for (int stepY2X = 0; stepY2X < 2; ++stepY2X) {
    for (int stepZ2X = 0; stepZ2X < 2; ++stepZ2X) {
      const double weight = (stepY2X ? fractionY2X : 1. - fractionY2X) * (stepZ2X ? fractionZ2X : 1. - fractionZ2X);
      if (weight > 0.) {
        voxels[nVoxels] = int(binning.getGlbVoxBin(row, binY2X + stepY2X, binZ2X + stepZ2X));
        weights[nVoxels++] = weight;
      }
    }
  }
  return nVoxels;
}

/// a previous pass's voxResTree (DS where smoothed, else D where fitted, else 0), bilinear between the bin centres (bilinearNodes)
struct FineMapInput {
  std::unique_ptr<TrackResiduals> binning;
  int voxelsPerSector = 0;
  std::vector<float> nodes;

  bool load(const std::string& fileName)
  {
    std::unique_ptr<TFile> file(TFile::Open(fileName.c_str()));
    auto* tree = file ? file->Get<TTree>("voxResTree") : nullptr;
    auto info = [&](const char* key) -> std::string {
      auto* object = tree ? tree->GetUserInfo()->FindObject(key) : nullptr;
      return object ? object->GetTitle() : "";
    };
    // an empty binning string is the default binning (staticMapCreatorCPM.C writes the arguments as given)
    auto has = [&](const char* key) { return tree->GetUserInfo()->FindObject(key) != nullptr; };
    if (!tree || !has("y2xBinning") || !has("z2xBinning") || info("maxZ2X").empty()) {
      LOGP(error, "Fine map {}: no voxResTree with the binning in its user info", fileName);
      return false;
    }
    binning = makeBinning(info("y2xBinning"), info("z2xBinning"), std::stof(info("maxZ2X")));
    checkY2XEdge(tree->GetUserInfo(), *binning, fileName);
    voxelsPerSector = binning->getNVoxelsPerSector();
    TrackResiduals::VoxRes* result = nullptr;
    tree->SetBranchAddress("voxRes", &result);
    nodes.assign(size_t(NSectors) * voxelsPerSector * 3, 0.f);
    for (long entry = 0; entry < tree->GetEntries(); ++entry) {
      tree->GetEntry(entry);
      const size_t voxel = size_t(result->bsec) * voxelsPerSector + binning->getGlbVoxBin(result->bvox);
      const bool smoothed = result->flags & TrackResiduals::SmoothDone;
      const bool fitted = result->flags & TrackResiduals::DistDone;
      for (int coordinate = 0; coordinate < 3; ++coordinate) {
        nodes[3 * voxel + coordinate] = smoothed ? result->DS[coordinate] : (fitted ? result->D[coordinate] : 0.f);
      }
    }
    tree->ResetBranchAddresses();
    LOGP(info, "Fine map {} is subtracted from the clusters", fileName);
    return true;
  }

  /// subtracts the map from (x, y, z); the correction subtracted in applied (optional); lookup (x, y, z): the position the map is read at, default (x, y, z)
  void apply(int sector, int row, double& x, double& y, double& z, double* applied = nullptr, const double* lookup = nullptr) const
  {
    const double lookupX = lookup ? lookup[0] : x;
    const double lookupY = lookup ? lookup[1] : y;
    const double lookupZ = lookup ? lookup[2] : z;
    int voxels[4];
    double weights[4];
    const int nVoxels = bilinearNodes(*binning, row, lookupY / lookupX, (sector < 18 ? lookupZ : -lookupZ) / lookupX, voxels, weights);
    double correction[3] = {0., 0., 0.};
    for (int node = 0; node < nVoxels; ++node) {
      const size_t voxel = size_t(sector) * voxelsPerSector + voxels[node];
      for (int coordinate = 0; coordinate < 3; ++coordinate) {
        correction[coordinate] += weights[node] * nodes[3 * voxel + coordinate];
      }
    }
    x -= correction[0];
    y -= correction[1];
    z -= correction[2];
    if (applied) {
      std::copy(correction, correction + 3, applied);
    }
  }
};

/// the base correction at the cluster's nominal position: d_map + lumiScale * d_derivative, both evaluated there (the derivative-map
/// merging of the reconstruction, without resampling the derivative onto the map's knots)
struct BaseCorrection {
  std::unique_ptr<o2::gpu::TPCFastTransform> map;
  std::unique_ptr<o2::gpu::TPCFastTransform> derivative;

  void apply(int sector, int row, float lumiScale, float& x, float& y, float& z) const
  {
    float dx = 0.f;
    float dy = 0.f;
    float dz = 0.f;
    float derivativeX = 0.f;
    float derivativeY = 0.f;
    float derivativeZ = 0.f;
    map->getCorrection().getCorrectionLocal(sector, row, y, z, dx, dy, dz);
    if (derivative) {
      derivative->getCorrection().getCorrectionLocal(sector, row, y, z, derivativeX, derivativeY, derivativeZ);
    }
    x += dx + lumiScale * derivativeX;
    y += dy + lumiScale * derivativeY;
    z += dz + lumiScale * derivativeZ;
  }
};

/// a TPCFastTransform from a file (object "ccdb_object") or from the CCDB at timestamp: "ccdb" = defaultPath, "ccdb:<path>"
std::unique_ptr<o2::gpu::TPCFastTransform> loadTransform(const std::string& source, const std::string& defaultPath, long timestamp)
{
  if (source == "ccdb" || source.rfind("ccdb:", 0) == 0) {
    const std::string path = source == "ccdb" ? defaultPath : source.substr(5);
    auto* object = o2::ccdb::BasicCCDBManager::instance().getForTimeStamp<o2::gpu::TPCFastTransform>(path, timestamp);
    if (!object) {
      LOGP(fatal, "No {} in the CCDB at {}", path, timestamp);
    }
    object->rectifyAfterReadingFromFile();
    auto transform = std::make_unique<o2::gpu::TPCFastTransform>();
    transform->cloneFromObject(*object, nullptr);
    LOGP(info, "Correction {} at {} from the CCDB, IDC {}", path, timestamp, transform->getIDC());
    return transform;
  }
  std::unique_ptr<TFile> file(TFile::Open(source.c_str()));
  std::unique_ptr<o2::gpu::TPCFastTransform> transform((file && !file->IsZombie()) ? file->Get<o2::gpu::TPCFastTransform>("ccdb_object") : nullptr);
  if (!transform) {
    LOGP(fatal, "No TPCFastTransform ccdb_object in {}", source);
  }
  transform->rectifyAfterReadingFromFile();
  LOGP(info, "Correction {}, IDC {}", source, transform->getIDC());
  return transform;
}

/// one TF of the input
struct TFInfo {
  int file = 0;
  long entry = 0;
  uint32_t orbit = 0; ///< CTPLumi orbit
  float ctpLumi = 0.f;
  double timeMS = 0.;
  bool hasIDC = false;
  float idcA = 0.f;
  float idcC = 0.f;
  float lumiScale = 0.f;
  double refVD = 0.; ///< the drift reference of the TF's residual file (records tree TPCVDriftRef; with FINE_DRIFT_NORM objects: the object's), cm/us; 0: not read
  float refT0 = 0.f;  ///< TPCDriftTimeOffsetRef, us
  int64_t tfTimeMS = 0; ///< the TF time with the integer arithmetic of staticMapCreatorCPM.C (VDriftTgl object lookup)
};

/// FINE_DRIFT_NORM 5th token: the VDriftTgl objects the residuals were produced with, lines "obj <valid from ms> <valid until ms> <getVDrift>"
/// (other lines ignored; o2_macros gsi/fromscratch/readout/vdObjects.C), as staticMapCreatorCPM.C DriftNorm. The stored TPCVDriftRef of a file is
/// the aggregator's value at slot finalization, so the late files of an object period carry the NEXT object's vD; with the objects each TF's
/// reference = getVDrift of the object valid at its time; TFs outside every object keep the stored value; t0 stays the stored one.
struct VDriftRefObjects {
  struct Obj {
    int64_t fromMS = 0;
    int64_t untilMS = 0;
    double vDrift = 0.;
  };
  std::vector<Obj> objs; ///< sorted by fromMS
  void load(const std::string& fileName)
  {
    std::ifstream in(fileName);
    if (!in) {
      LOGP(fatal, "FINE_DRIFT_NORM: cannot open the VDriftTgl object list {}", fileName);
    }
    std::string line;
    while (std::getline(in, line)) {
      if (line.rfind("obj ", 0) != 0) {
        continue;
      }
      std::istringstream l(line.substr(4));
      Obj o;
      if (l >> o.fromMS >> o.untilMS >> o.vDrift && o.vDrift > 0. && o.untilMS > o.fromMS) {
        objs.push_back(o);
      }
    }
    if (objs.empty()) {
      LOGP(fatal, "FINE_DRIFT_NORM: no 'obj <from> <until> <vD>' lines in {}", fileName);
    }
    std::sort(objs.begin(), objs.end(), [](const Obj& x, const Obj& y) { return x.fromMS < y.fromMS; });
  }
  /// the reference vD at time t (ms): the last object starting at or before t whose validity contains t; 0 = none
  double at(int64_t t) const
  {
    double v = 0.;
    for (const auto& o : objs) {
      if (o.fromMS > t) {
        break;
      }
      if (t < o.untilMS) {
        v = o.vDrift;
      }
    }
    return v;
  }
};

/// the TFs of the input files with their time as staticMapCreatorCPM.C (orbit reset + firstTForbit of the records tree; in data the
/// CTPLumi orbit is firstTForbit + 1, in MC equal to it) and their CTPLumi orbit and luminosity; isMC: a file has the MC truth (trkMC)
std::vector<TFInfo> scanTFs(const std::vector<std::string>& files, long firstEntry, long entriesPerFile, double orbitResetMS, long firstTFTime, long lastTFTime,
                            long& nOutsideWindow, bool& isMC)
{
  std::vector<TFInfo> tfs;
  for (size_t fileIndex = 0; fileIndex < files.size(); ++fileIndex) {
    std::unique_ptr<TFile> file(TFile::Open(files[fileIndex].c_str()));
    auto* residualTree = (file && !file->IsZombie()) ? file->Get<TTree>("unbinnedResid") : nullptr;
    auto* trackTree = (file && !file->IsZombie()) ? file->Get<TTree>("trackData") : nullptr;
    auto* recordsTree = (file && !file->IsZombie()) ? file->Get<TTree>("records") : nullptr;
    if (!residualTree || !trackTree || !recordsTree || residualTree->GetEntries() != trackTree->GetEntries()) {
      LOGP(warning, "Skipping {}: no unbinnedResid / trackData / records or different entries", files[fileIndex]);
      continue;
    }
    isMC |= trackTree->GetBranch("trkMC") != nullptr;
    // the first orbits of the TFs, in TF order (MC files can have several records entries, one per merged chunk)
    std::vector<uint32_t> firstOrbits;
    TTreeReader recordsReader(recordsTree);
    TTreeReaderValue<std::vector<uint32_t>> recordOrbits(recordsReader, "firstTForbit");
    while (recordsReader.Next()) {
      firstOrbits.insert(firstOrbits.end(), recordOrbits->begin(), recordOrbits->end());
    }
    if (long(firstOrbits.size()) < residualTree->GetEntries()) {
      LOGP(warning, "Skipping {}: firstTForbit has fewer entries than the residual tree ({} vs {})", files[fileIndex], firstOrbits.size(), residualTree->GetEntries());
      continue;
    }
    // the drift reference the TPC z of this file was made with (one value per file), for FINE_DRIFT_NORM
    float fileRefVD = 0.f;
    float fileRefT0 = 0.f;
    if (recordsTree->GetBranch("TPCVDriftRef") && recordsTree->GetBranch("TPCDriftTimeOffsetRef")) {
      recordsTree->SetBranchAddress("TPCVDriftRef", &fileRefVD);
      recordsTree->SetBranchAddress("TPCDriftTimeOffsetRef", &fileRefT0);
      recordsTree->GetEntry(0);
      recordsTree->ResetBranchAddresses();
    }
    const long endEntry = entriesPerFile > 0 ? std::min<long>(firstEntry + entriesPerFile, residualTree->GetEntries()) : residualTree->GetEntries();
    TTreeReader reader(residualTree);
    TTreeReaderValue<o2::ctp::LumiInfo> lumi(reader, "CTPLumi");
    for (long entry = firstEntry; entry < endEntry; ++entry) {
      // the time window with the integer arithmetic of staticMapCreatorCPM.C: the same TFs as the coarse map of the window
      const int64_t orbitResetTimeMS = static_cast<int64_t>(orbitResetMS);
      const int64_t tfTimeInMS = static_cast<int64_t>(orbitResetTimeMS + firstOrbits[entry] * o2::constants::lhc::LHCOrbitMUS * 1.e-3);
      if (firstTFTime > 0 && (tfTimeInMS < firstTFTime || tfTimeInMS > lastTFTime)) {
        ++nOutsideWindow;
        continue;
      }
      if (reader.SetEntry(entry) != TTreeReader::kEntryValid) {
        LOGP(warning, "Skipping entry {} of {}: cannot be read", entry, files[fileIndex]);
        continue;
      }
      const auto& lumiInfo = *lumi;
      if (lumi.GetReadStatus() != ROOT::Internal::TTreeReaderValueBase::kReadSuccess) {
        LOGP(warning, "Skipping entry {} of {}: no CTPLumi", entry, files[fileIndex]);
        continue;
      }
      TFInfo tf;
      tf.file = int(fileIndex);
      tf.entry = entry;
      tf.orbit = lumiInfo.orbit;
      tf.ctpLumi = lumiInfo.getLumi();
      tf.timeMS = orbitResetMS + double(firstOrbits[entry]) * o2::constants::lhc::LHCOrbitMUS * 1e-3;
      tf.refVD = fileRefVD;
      tf.refT0 = fileRefT0;
      tf.tfTimeMS = tfTimeInMS;
      tfs.push_back(tf);
    }
  }
  return tfs;
}

/// the IDC per TF: the TFs in time order, a TPC/Calib/Scaler object fetched only when the current one does not cover the TF (each object
/// once); weights and integration time as the reconstruction's TPCScalerSpec (weights from TPC/Calib/ScalerWeights, at most 500 ms)
void fillIDCs(std::vector<TFInfo>& tfs, const o2::tpc::TPCScalerWeights* weights)
{
  std::vector<size_t> order(tfs.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](size_t first, size_t second) { return tfs[first].timeMS < tfs[second].timeMS; });
  auto& ccdb = o2::ccdb::BasicCCDBManager::instance();
  std::unique_ptr<o2::tpc::TPCScaler> scaler;
  double retryAfterMS = 0.;
  long nObjects = 0;
  for (const size_t index : order) {
    auto& tf = tfs[index];
    const bool inside = scaler && tf.timeMS >= scaler->getStartTimeStampMS() && tf.timeMS <= scaler->getEndTimeStampMS(o2::tpc::Side::A);
    if (!inside && tf.timeMS >= retryAfterMS) {
      auto* tree = ccdb.getForTimeStamp<TTree>(o2::tpc::CDBTypeMap.at(o2::tpc::CDBType::CalScaler), long(tf.timeMS));
      auto next = std::make_unique<o2::tpc::TPCScaler>();
      if (tree) {
        next->setFromTree(*tree);
      }
      // a default object (no scaler at this time, e.g. after the end of the run) starts at 0: keep the current one, try again 10 s later
      if (!tree || next->getStartTimeStampMS() <= 0) {
        retryAfterMS = tf.timeMS + 1e4;
      } else {
        if (weights && weights->isValid()) {
          next->setScalerWeights(*weights);
          next->useWeights(true);
          const float integrationTimeMS = std::min(std::abs(weights->mFirstTimeStampMS), 500.f);
          if (integrationTimeMS > 0) {
            next->setIonDriftTimeMS(integrationTimeMS);
          }
        }
        scaler = std::move(next);
        ++nObjects;
        LOGP(info, "TPC scaler {:.0f} - {:.0f} ms (TF time {:.0f} ms), ion drift time {} ms", scaler->getStartTimeStampMS(),
             scaler->getEndTimeStampMS(o2::tpc::Side::A), tf.timeMS, scaler->getIonDriftTimeMS());
      }
    }
    if (scaler && tf.timeMS >= scaler->getStartTimeStampMS() - 1e3 && tf.timeMS <= scaler->getEndTimeStampMS(o2::tpc::Side::A) + 1e3) {
      tf.idcA = scaler->getMeanScaler(tf.timeMS, o2::tpc::Side::A);
      tf.idcC = scaler->getMeanScaler(tf.timeMS, o2::tpc::Side::C);
      tf.hasIDC = tf.idcA > 0.f && tf.idcC > 0.f; // getMeanScaler: -1 without values, 0 with zero weights
    }
  }
  const long nWithIDC = std::count_if(tfs.begin(), tfs.end(), [](const TFInfo& tf) { return tf.hasIDC; });
  LOGP(info, "IDC for {} of {} TFs from {} scaler objects", nWithIDC, tfs.size(), nObjects);
}

/// one TF's tracks and residuals (copied out of the readers) and the next of its tracks to deal (guarded by the queue's lock)
struct TFTask {
  const TFInfo* info = nullptr;
  std::vector<o2::tpc::TrackDataCompact> trackRefs;
  std::vector<o2::tpc::TrackData> tracks;
  std::vector<o2::tpc::UnbinnedResid> residuals;
  std::vector<o2::tpc::TrackDataMC> tracksMC; ///< the MC truth per track (edge tree with trkMC in the input; empty otherwise)
  size_t nextTrack = 0;
};

/// the TFs read and not yet dealt completely: a fit thread takes the next chunk of tracks of the oldest TF; a TF is released with its
/// last chunk. The reader waits while TFQueueDepth TFs are queued.
class TFQueue
{
 public:
  void push(std::shared_ptr<TFTask> task)
  {
    std::unique_lock<std::mutex> lock(mMutex);
    mNotFull.wait(lock, [this] { return mTasks.size() < TFQueueDepth; });
    mTasks.push_back(std::move(task));
    lock.unlock();
    mNotEmpty.notify_all();
  }

  void setDone()
  {
    {
      std::lock_guard<std::mutex> lock(mMutex);
      mDone = true;
    }
    mNotEmpty.notify_all();
  }

  /// tracks [firstTrack, lastTrack) of task; false once the reader is done and every TF is dealt
  bool next(std::shared_ptr<TFTask>& task, size_t& firstTrack, size_t& lastTrack)
  {
    std::unique_lock<std::mutex> lock(mMutex);
    mNotEmpty.wait(lock, [this] { return !mTasks.empty() || mDone; });
    if (mTasks.empty()) {
      return false;
    }
    task = mTasks.front();
    firstTrack = task->nextTrack;
    lastTrack = std::min(firstTrack + TracksPerChunk, task->trackRefs.size());
    task->nextTrack = lastTrack;
    if (lastTrack >= task->trackRefs.size()) {
      mTasks.pop_front();
      lock.unlock();
      mNotFull.notify_one();
    }
    return true;
  }

 private:
  std::mutex mMutex;
  std::condition_variable mNotEmpty;
  std::condition_variable mNotFull;
  std::deque<std::shared_ptr<TFTask>> mTasks;
  bool mDone = false;
};

/// one summed residual
/// default QA of the cluster bias, filled before the edge cut: sums at the sector edge and at the spacer cross by the distance of the track without the cluster, in pads from the pad plane's edge or from y = 0, status 0 and 5
/// (after the outlier cut), not beside dead pads, z/x < 1. Sign: outward at the edge, away from the centre at the cross. Four blocks, each a flat TH1D (hadd adds the chunks): per sector x half x row group x drift x distance, and
/// per row group x class x mult group x drift x distance, each cell NStat sums (+ edgeClassMult: the sum of mult per edge class cell). Row groups: IROC, OROC1, OROC2, OROC3 rows < 146, rows >= 146; drift in 50 cm bins; mult < 30k, 30 - 60k, 60 - 100k, >= 100k; distance in 0.25 pads from 0 to 6.
struct EdgeQA {
  static constexpr int NSector = 36;
  static constexpr int NHalf = 2;
  static constexpr int NGroup = 5;
  static constexpr int NDrift = 5;
  static constexpr int NClass = 3;
  static constexpr int NMult = 4;
  static constexpr int NDist = 24;
  static constexpr double DistStep = 0.25;
  enum Stat { Entries, W, WR, WR2, WT, WTR, WT2, WTable, NStat }; ///< w = the map's weight, r = c - p [um], t = slope, table = what the table adds [um]
  static constexpr size_t SectorSize = size_t(NSector) * NHalf * NGroup * NDrift * NDist * NStat;
  static constexpr size_t ClassSize = size_t(NGroup) * NClass * NMult * NDrift * NDist * NStat;
  std::vector<double> edgeSector = std::vector<double>(SectorSize, 0.);
  std::vector<double> edgeClass = std::vector<double>(ClassSize, 0.);
  std::vector<double> centreSector = std::vector<double>(SectorSize, 0.);
  std::vector<double> centreClass = std::vector<double>(ClassSize, 0.);
  // edgeClassMult (11-22): per edgeClass cell (no stat axis) the sum of the stack occupancy (mult) of its clusters, so the data correction of
  // the edge table (fitEdgeDelta.py, slope in mult per class) gets each cell's mean mult = sum / entries of edgeClass
  static constexpr size_t ClassMultSize = ClassSize / NStat;
  std::vector<double> edgeClassMult = std::vector<double>(ClassMultSize, 0.);
  // centreRowSums (11-19): the one-pass spacer-cross table. Per sector x half (0 = y < 0 of the track without the cluster) x pad row x
  // distance (0.25 pads of the track without the cluster from y = 0, out to 6 pads), all |z/x|, not beside dead pads, after the outlier cut:
  // the unbiased residual as fitted, i.e. before any centre table (which is only subtracted from the summed residuals), signed away from the
  // line: n, sum s r, sum r^2, w, w s r, w r^2 (r [um], w = the map's weight). With centreFitPads the clusters near the line are out of the
  // fit, so cluster - prediction holds the full push (no pull of the track by the shifted clusters, no iteration); table = the push minus
  // its 4-6 pad level.
  static constexpr int NRow = 152;
  enum RowStat { RowN,
                 RowSR,
                 RowR2,
                 RowW,
                 RowWSR,
                 RowWR2,
                 NRowStat };
  static constexpr size_t RowSize = size_t(NSector) * NHalf * NRow * NDist * NRowStat;
  std::vector<double> centreRow; ///< empty: centreRowSums off
  explicit EdgeQA(bool rowSums = false) : centreRow(rowSums ? RowSize : 0, 0.) {}
  static size_t rowCell(int sector, int half, int row, int dist) { return (((size_t(sector) * NHalf + half) * NRow + row) * NDist + dist) * NRowStat; }
  static size_t sectorCell(int sector, int half, int group, int drift, int dist) { return ((((size_t(sector) * NHalf + half) * NGroup + group) * NDrift + drift) * NDist + dist) * NStat; }
  static size_t classCell(int group, int cls, int mult, int drift, int dist) { return ((((size_t(group) * NClass + cls) * NMult + mult) * NDrift + drift) * NDist + dist) * NStat; }
  static void fill(double* cell, double w, double r, double t, double table)
  {
    cell[Entries] += 1.;
    cell[W] += w;
    cell[WR] += w * r;
    cell[WR2] += w * r * r;
    cell[WT] += w * t;
    cell[WTR] += w * t * r;
    cell[WT2] += w * t * t;
    cell[WTable] += w * table;
  }
  void add(const EdgeQA& other)
  {
    std::transform(edgeSector.begin(), edgeSector.end(), other.edgeSector.begin(), edgeSector.begin(), std::plus<double>());
    std::transform(edgeClass.begin(), edgeClass.end(), other.edgeClass.begin(), edgeClass.begin(), std::plus<double>());
    std::transform(centreSector.begin(), centreSector.end(), other.centreSector.begin(), centreSector.begin(), std::plus<double>());
    std::transform(centreClass.begin(), centreClass.end(), other.centreClass.begin(), centreClass.begin(), std::plus<double>());
    std::transform(edgeClassMult.begin(), edgeClassMult.end(), other.edgeClassMult.begin(), edgeClassMult.begin(), std::plus<double>());
    if (!centreRow.empty() && other.centreRow.size() == centreRow.size()) {
      std::transform(centreRow.begin(), centreRow.end(), other.centreRow.begin(), centreRow.begin(), std::plus<double>());
    }
  }
  static void write(const char* name, const char* title, const std::vector<double>& block)
  {
    TH1D histogram(name, title, int(block.size()), 0., double(block.size()));
    histogram.SetDirectory(nullptr);
    for (size_t bin = 0; bin < block.size(); ++bin) {
      histogram.SetBinContent(int(bin) + 1, block[bin]);
    }
    histogram.Write();
  }
  void write() const
  {
    const char* sectorLayout = "sector, half (0 y < 0), row group, drift, distance, stat: entries, w, w r, w r^2, w t, w t r, w t^2, w table";
    const char* classLayout = "row group, class, mult group, drift, distance, stat: entries, w, w r, w r^2, w t, w t r, w t^2, w table";
    write("edgeQA_edgeSector", sectorLayout, edgeSector);
    write("edgeQA_edgeClass", classLayout, edgeClass);
    write("edgeQA_centreSector", sectorLayout, centreSector);
    write("edgeQA_centreClass", classLayout, centreClass);
    write("edgeQA_edgeClassMult", "row group, class, mult group, drift, distance: sum of the stack occupancy (mult) of the edge clusters (mean = / entries of edgeQA_edgeClass)",
          edgeClassMult);
    if (!centreRow.empty()) {
      write("edgeQA_centreRow", "sector, half (0 y < 0 of the track without the cluster), pad row, distance (0.25 pads of the track without the cluster from y = 0), "
                                "stat: n, sum s r, sum r^2, w, w s r, w r^2 (r = unbiased residual before any centre table [um], s = +1 away from the line); all |z/x|",
            centreRow);
    }
  }
};

/// padSums: per-pad sums for a per-cluster pad table (the readout fingerprint of the pads that a voxel map cannot hold). The same clusters as the
/// voxel sums, with the residual those get minus a fineMapInput added back: the unbiased c - p after everything the clusters were corrected
/// with (base, fineMapInput, padTableFile, the edge table), i.e. what a pad table on top would have to take. Cells: sector x the sector's pads
/// (row by row, pad = padAtYZero - y / width of the measured position, pad 0 at +y) x drift (0 - 83 - 167 - 250 cm) x phase (padPhaseBins bins
/// of the measured position inside the pad, from -0.5 to 0.5 pad) x track parity, each n, w, w r, w_z, w_z r_z [um] (w, w_z = the map's weights,
/// r, r_z the y and z residuals). One flat TH1D "padSums" (hadd adds the chunks); its title holds the layout.
struct PadSums {
  static constexpr int NSector = 36;
  static constexpr int NHalf = 2;
  enum Stat { Entries, W, WR, WZ, WZR, NStat };
  int nPhase = 2;
  int nDrift = 3; ///< drift bins of 250 / nDrift cm
  std::array<int, NRows + 1> rowOffset{}; ///< first pad of each row in the sector's pad list; [NRows] = pads per sector
  std::vector<double> data;
  PadSums(int phaseBins, int driftBins) : nPhase(std::max(1, phaseBins)), nDrift(std::max(1, driftBins))
  {
    const auto& mapper = o2::tpc::Mapper::instance();
    for (int row = 0; row < NRows; ++row) {
      rowOffset[row + 1] = rowOffset[row] + mapper.getNumberOfPadsInRowSector(row);
    }
    data.assign(size_t(NSector) * rowOffset[NRows] * nDrift * nPhase * NHalf * NStat, 0.);
  }
  int pads(int row) const { return rowOffset[row + 1] - rowOffset[row]; }
  int phaseBin(double phase) const { return std::max(0, std::min(nPhase - 1, int((phase + 0.5) * nPhase))); } ///< phase in [-0.5, 0.5]
  int driftBin(double driftLength) const { return std::max(0, std::min(nDrift - 1, int(driftLength * nDrift / 250.))); }
  long cell(int sector, int row, int pad, int drift, int phase, int half) const
  {
    return ((((long(sector) * rowOffset[NRows] + rowOffset[row] + pad) * nDrift + drift) * nPhase + phase) * NHalf + half) * NStat;
  }
  void add(long cell, double w, double r, double wz, double rz)
  {
    double* c = &data[cell];
    c[Entries] += 1.;
    c[W] += w;
    c[WR] += w * r;
    c[WZ] += wz;
    c[WZR] += wz * rz;
  }
  void write() const
  {
    const std::string title = "sector, pad of the sector (row by row, pad 0 at +y), drift (" + std::to_string(nDrift) + " bins, 0-250 cm), phase (" + std::to_string(nPhase) +
                              " bins of the measured position, -0.5 to 0.5 pad), track parity, stat: entries, w, w r, w_z, w_z r_z [um]";
    TH1D histogram("padSums", title.c_str(), int(data.size()), 0., double(data.size()));
    histogram.SetDirectory(nullptr);
    for (size_t bin = 0; bin < data.size(); ++bin) {
      histogram.SetBinContent(int(bin) + 1, data[bin]);
    }
    histogram.Write();
  }
};

/// sShapeSums (with padSums): the pad-phase dependence (S-shape) from data, common to all pads, for the bulk (>= 5 pads from the pad plane's edge
/// and >= 3 pads from y = 0 at the measured position, not row 47). Cells: row group (IROC, OROC1, OROC2, OROC3 rows < 146, rows >= 146) x class
/// (cluster_bias::classOfFlags) x drift (12.5 cm bins) x |dy/dx of the track| (0 - 0.1 - 0.2 - 0.35 - 0.6 - ...) x frame (0: phase of the measured
/// position, 1: of the track without the cluster) x phase (40 bins, -0.5 to 0.5 pad, pad coordinate as padSums). Stats: n, w, w r, w r0, w r^2,
/// w r1^2 [um, um^2]: r = the summed residual (as padSums), r0 = r without what the edge table (bestEdgeBias, MC S-curve + edge part) added, i.e. the
/// whole S-shape of the data, r1 = r without the pad table's correction (rms with / without the pad table). One flat TH1D "sShapeSums".
struct SShapeSums {
  static constexpr int NGroup = 5;
  static constexpr int NClass = 3;
  static constexpr int NDrift = 20;
  static constexpr double DriftStep = 12.5;
  static constexpr int NSlope = 5;
  static constexpr int NFrame = 2;
  static constexpr int NPhase = 40;
  enum Stat { Entries, W, WR, WR0, WR2, WR12, NStat };
  std::vector<double> data = std::vector<double>(size_t(NGroup) * NClass * NDrift * NSlope * NFrame * NPhase * NStat, 0.);
  static int slopeBin(double slope)
  {
    const double edges[NSlope - 1] = {0.1, 0.2, 0.35, 0.6};
    int bin = 0;
    while (bin < NSlope - 1 && std::abs(slope) >= edges[bin]) {
      ++bin;
    }
    return bin;
  }
  static long cell(int group, int cls, int drift, int slope, int frame, int phase)
  {
    return (((((long(group) * NClass + cls) * NDrift + drift) * NSlope + slope) * NFrame + frame) * NPhase + phase) * NStat;
  }
  void add(long cell, double w, double r, double r0, double r1)
  {
    double* c = &data[cell];
    c[Entries] += 1.;
    c[W] += w;
    c[WR] += w * r;
    c[WR0] += w * r0;
    c[WR2] += w * r * r;
    c[WR12] += w * r1 * r1;
  }
  void write() const
  {
    TH1D histogram("sShapeSums", "row group, class, drift (12.5 cm), |slope| (0-0.1-0.2-0.35-0.6-), frame (measured / predicted phase), phase (40 bins), stat: entries, w, w r, w r0 (no edge table), w r^2, w r1^2 (no pad table) [um]",
                   int(data.size()), 0., double(data.size()));
    histogram.SetDirectory(nullptr);
    for (size_t bin = 0; bin < data.size(); ++bin) {
      histogram.SetBinContent(int(bin) + 1, data[bin]);
    }
    histogram.Write();
  }
};

/// padTableFile: a per-cluster pad table, applied to the measured cluster position before the fit (c' = c - T, as the cluster-bias correction).
/// Raw float32, sector (36) x the sector's pads (row by row, pad 0 at +y as padSums) x drift (nDrift bins over 0 - 250 cm, linear between the bin
/// centres, constant outside) x phase, in um. Version 1 (no header): 3 drift bins, 2 phases (halves of the pad, steps), y only. Version 2: a header
/// of 4 int32 (0x50414432, nPhase, hasZ, nDrift; 0 = 3), y with nPhase bins inside the pad (linear between the bin centres inside the pad, constant
/// towards its boundaries; no interpolation across pads), then, if hasZ, z per sector x pad x drift. The first and the last pad of each row get no correction.
/// Version 3: header of 5 int32 (0x50414433, nPhase, hasZ, nDrift, inPadMode), as version 2 with inPadMode 0 = linear between the bin centres inside the
/// pad, 1 = the same but not across the pad centre (the bin on the cluster's side; the per-pad structure jumps there like the S-shape), 2 = constant per bin.
struct PadTable {
  static constexpr int Magic = 0x50414432;
  static constexpr int MagicV3 = 0x50414433;
  int nDrift = 3;
  int nPhase = 2;
  bool hasZ = false;
  bool interpolate = false;
  int inPadMode = 0;
  std::array<int, NRows + 1> rowOffset{};
  std::vector<float> values;
  std::vector<float> valuesZ;
  bool load(const std::string& name)
  {
    const auto& mapper = o2::tpc::Mapper::instance();
    for (int row = 0; row < NRows; ++row) {
      rowOffset[row + 1] = rowOffset[row] + mapper.getNumberOfPadsInRowSector(row);
    }
    std::ifstream in(name, std::ios::binary);
    int header[4] = {0, 0, 0, 0};
    in.read(reinterpret_cast<char*>(header), sizeof(header));
    if (header[0] == Magic || header[0] == MagicV3) {
      nPhase = header[1];
      hasZ = header[2] != 0;
      nDrift = header[3] > 0 ? header[3] : 3;
      interpolate = true;
      if (header[0] == MagicV3) {
        in.read(reinterpret_cast<char*>(&inPadMode), sizeof(inPadMode));
      }
    } else {
      in.clear();
      in.seekg(0);
    }
    const size_t nCells = size_t(36) * rowOffset[NRows] * nDrift;
    values.assign(nCells * nPhase, 0.f);
    in.read(reinterpret_cast<char*>(values.data()), std::streamsize(values.size() * sizeof(float)));
    bool ok = bool(in) && in.gcount() == std::streamsize(values.size() * sizeof(float));
    if (ok && hasZ) {
      valuesZ.assign(nCells, 0.f);
      in.read(reinterpret_cast<char*>(valuesZ.data()), std::streamsize(valuesZ.size() * sizeof(float)));
      ok = bool(in) && in.gcount() == std::streamsize(valuesZ.size() * sizeof(float));
    }
    return ok && nPhase > 0 && nDrift > 1;
  }
  /// drift bin and weight: value = (1 - t) v[d0] + t v[d0 + 1]
  void driftWeights(double driftLength, int& d0, double& t) const
  {
    const double x = driftLength / (250. / nDrift) - 0.5; // drift bin coordinate, bin centres at integers
    d0 = std::max(0, std::min(nDrift - 2, int(std::floor(x))));
    t = std::max(0., std::min(1., x - d0));
  }
  bool inside(int row, int pad) const { return pad > 0 && pad < rowOffset[row + 1] - rowOffset[row] - 1; }
  size_t base(int sector, int row, int pad) const { return (size_t(sector) * rowOffset[NRows] + rowOffset[row] + pad) * nDrift; }
  /// the y correction [cm] for a cluster at pad coordinate padCoordinate (pad centres at integers) and drift length
  double dy(int sector, int row, double padCoordinate, double driftLength) const
  {
    const int pad = int(std::lround(padCoordinate));
    if (!inside(row, pad)) {
      return 0.;
    }
    int d0 = 0;
    double t = 0.;
    driftWeights(driftLength, d0, t);
    const size_t b = base(sector, row, pad);
    auto inPad = [&](size_t cell) {
      if (!interpolate) {
        return double(values[cell * nPhase + (padCoordinate < pad ? 0 : std::min(1, nPhase - 1))]);
      }
      const double pos = (padCoordinate - pad + 0.5) * nPhase - 0.5; // bin coordinate inside the pad, centres at integers
      if (nPhase == 1) {
        return double(values[cell * nPhase]);
      }
      if (inPadMode == 2) {
        return double(values[cell * nPhase + std::max(0, std::min(nPhase - 1, int(std::floor(pos + 0.5))))]);
      }
      const int i0 = std::max(0, std::min(nPhase - 2, int(std::floor(pos))));
      if (inPadMode == 1 && nPhase % 2 == 0 && i0 == nPhase / 2 - 1) { // the pair straddles the pad centre: the bin on the cluster's side
        return double(values[cell * nPhase + (pos < 0.5 * nPhase - 0.5 ? i0 : i0 + 1)]);
      }
      const double u = std::max(0., std::min(1., pos - i0));
      return (1. - u) * values[cell * nPhase + i0] + u * values[cell * nPhase + i0 + 1];
    };
    return 1e-4 * ((1. - t) * inPad(b + d0) + t * inPad(b + d0 + 1));
  }
  /// the z correction [cm] (0 without a z part)
  double dz(int sector, int row, double padCoordinate, double driftLength) const
  {
    const int pad = int(std::lround(padCoordinate));
    if (!hasZ || !inside(row, pad)) {
      return 0.;
    }
    int d0 = 0;
    double t = 0.;
    driftWeights(driftLength, d0, t);
    const size_t b = base(sector, row, pad);
    return 1e-4 * ((1. - t) * valuesZ[b + d0] + t * valuesZ[b + d0 + 1]);
  }
};

/// sShapeTableFile: the common pad-phase correction (S-shape) from data, applied to the measured cluster position before the fit (c' = c - S) in the
/// bulk only (as sShapeSums: >= 5 pads from the pad plane's edge and >= 3 pads from y = 0, not row 47). Header 8 int32 (0x53534831, nGroup 5, nClass 3,
/// nDrift, nSlope 5, nPhase, driftStep [mm], splitCentre), then float32 group x class x drift x |slope| bin (SShapeSums::slopeBin) x phase, in um.
/// Linear in the phase (periodic over the pad boundary; splitCentre = 1: not across the pad centre, where the S-shape jumps at short drift) and in
/// the drift (bin centres), the |slope| bin and the class as they are.
struct SShapeTable {
  static constexpr int Magic = 0x53534831;
  int nGroup = 5, nClass = 3, nDrift = 10, nSlope = 5, nPhase = 20;
  double driftStep = 25.;
  bool splitCentre = false;
  std::vector<float> values;
  bool load(const std::string& name)
  {
    std::ifstream in(name, std::ios::binary);
    int header[8] = {0};
    in.read(reinterpret_cast<char*>(header), sizeof(header));
    if (!in || header[0] != Magic) {
      return false;
    }
    nGroup = header[1];
    nClass = header[2];
    nDrift = header[3];
    nSlope = header[4];
    nPhase = header[5];
    driftStep = 0.1 * header[6];
    splitCentre = header[7] != 0;
    values.assign(size_t(nGroup) * nClass * nDrift * nSlope * nPhase, 0.f);
    in.read(reinterpret_cast<char*>(values.data()), std::streamsize(values.size() * sizeof(float)));
    return bool(in) && in.gcount() == std::streamsize(values.size() * sizeof(float)) && nPhase > 1 && nDrift > 1;
  }
  /// the correction [cm]; phase = measured position - nearest pad centre in pads [-0.5, 0.5]
  double dy(int row, int cls, double driftLength, double slope, double phase) const
  {
    const int group = row < 63 ? 0 : row < 97 ? 1 : row < 127 ? 2 : row < 146 ? 3 : 4;
    cls = std::max(0, std::min(nClass - 1, cls));
    const int s = std::min(nSlope - 1, SShapeSums::slopeBin(slope));
    const double xd = driftLength / driftStep - 0.5;
    const int d0 = std::max(0, std::min(nDrift - 2, int(std::floor(xd))));
    const double t = std::max(0., std::min(1., xd - d0));
    const double pos = (phase + 0.5) * nPhase - 0.5;
    const int p0 = int(std::floor(pos));
    const double u = pos - p0;
    int i0 = (p0 % nPhase + nPhase) % nPhase;
    int i1 = (i0 + 1) % nPhase;
    if (splitCentre && i0 == nPhase / 2 - 1) { // the pair straddles the pad centre: the value of the bin on the cluster's side
      i0 = i1 = phase < 0. ? nPhase / 2 - 1 : nPhase / 2;
    }
    auto at = [&](int d, int i) { return double(values[(((size_t(group) * nClass + cls) * nDrift + d) * nSlope + s) * nPhase + i]); };
    const double v0 = (1. - u) * at(d0, i0) + u * at(d0, i1);
    const double v1 = (1. - u) * at(d0 + 1, i0) + u * at(d0 + 1, i1);
    return 1e-4 * ((1. - t) * v0 + t * v1);
  }
};

struct Contribution {
  long padCell = -1;       ///< padSums cell, -1: none
  double padResidualY = 0; ///< padSums: the residual without a fineMapInput added back [um]
  double padResidualZ = 0; ///< padSums: the same for z [um]
  long sShapeCell[2] = {-1, -1}; ///< sShapeSums cells (measured / predicted phase), -1: none
  double tableAddedY = 0;  ///< sShapeSums: what the edge table added to the residual [um]
  double padTableY = 0;    ///< sShapeSums: the pad table's correction of the cluster [um]
  size_t voxel = 0;
  int charge = 0;
  double x = 0.;
  double y2x = 0.;
  double z2x = 0.;
  double slopeY = 0.;
  double residualY = 0.;
  double weightY = 0.;
  double slopeZ = 0.;
  double residualZ = 0.;
  double weightZ = 0.;
  std::array<float, 3> edgeR{}; ///< (11-20) edgeTableFile: the regressors (u, v_L, v_R) of the cluster's TF and sector, centred
};

/// per voxel and charge: entries, position sums, and per channel (y, z) sum w, w s, w s^2, w r, w s r, w r^2 (s the track slope)
struct ChargeSums {
  enum Sum { W,
             WS,
             WSS,
             WR,
             WSR,
             WRR,
             NSums };
  double entries = 0.;
  double x = 0.;
  double y2x = 0.;
  double z2x = 0.;
  std::array<double, NSums> y{};
  std::array<double, NSums> z{};

  static void fill(std::array<double, NSums>& channel, double slope, double residual, double weight)
  {
    channel[W] += weight;
    channel[WS] += weight * slope;
    channel[WSS] += weight * slope * slope;
    channel[WR] += weight * residual;
    channel[WSR] += weight * slope * residual;
    channel[WRR] += weight * residual * residual;
  }

  void add(const Contribution& contribution)
  {
    entries += 1.;
    x += contribution.x;
    y2x += contribution.y2x;
    z2x += contribution.z2x;
    fill(y, contribution.slopeY, contribution.residualY, contribution.weightY);
    fill(z, contribution.slopeZ, contribution.residualZ, contribution.weightZ);
  }

  void add(const ChargeSums& other)
  {
    entries += other.entries;
    x += other.x;
    y2x += other.y2x;
    z2x += other.z2x;
    for (int sum = 0; sum < NSums; ++sum) {
      y[sum] += other.y[sum];
      z[sum] += other.z[sum];
    }
  }
};

/// (11-20) The regressors of the sector-edge fluctuations per second (edgeTableFile, from o2_macros gsi/edgedipole/makeEdgeTable.C), as in
/// staticMapCreatorCPM.C: text lines "<time ms> <IDC A> <IDC C> <v_0> ... <v_35>" (v_b = the smoothed edge dipole Dc of boundary b = sector
/// s | s + 1 on the same side, b = 0..17 A, 18..35 C, in um; "nan" = no value). Every column is centred on its mean over the table; looked up
/// by the TF time (nearest entry within maxGapMS); a missing value enters as 0 (= the mean).
struct EdgeTable {
  static constexpr int NBoundaries = 36;
  static constexpr int NColumns = 2 + NBoundaries; ///< IDC A, IDC C, v_0 .. v_35
  std::vector<long> timeMS;
  std::vector<std::array<float, NColumns>> values; ///< centred; NaN = no value
  std::array<double, NColumns> mean{};
  long maxGapMS = 500;

  bool load(const std::string& fileName)
  {
    std::ifstream input(fileName);
    std::string line;
    std::array<double, NColumns> sum{};
    std::array<long, NColumns> count{};
    while (std::getline(input, line)) {
      if (line.empty() || line[0] == '#') {
        continue;
      }
      std::istringstream fields(line);
      long time = 0;
      std::array<float, NColumns> row{};
      std::string token;
      if (!(fields >> time)) {
        continue;
      }
      int column = 0;
      for (; column < NColumns && fields >> token; ++column) {
        row[column] = (token == "nan" || token == "-nan") ? NAN : std::stof(token);
        if (std::isfinite(row[column])) {
          sum[column] += row[column];
          ++count[column];
        }
      }
      if (column != NColumns) {
        LOGP(fatal, "edgeTableFile {}: {} columns after the time instead of {} in line '{}'", fileName, column, NColumns, line);
      }
      timeMS.push_back(time);
      values.push_back(row);
    }
    for (int column = 0; column < NColumns; ++column) {
      mean[column] = count[column] ? sum[column] / count[column] : 0.;
    }
    for (auto& row : values) {
      for (int column = 0; column < NColumns; ++column) {
        row[column] -= mean[column];
      }
    }
    for (size_t i = 1; i < timeMS.size(); ++i) {
      if (timeMS[i] < timeMS[i - 1]) {
        LOGP(fatal, "edgeTableFile {}: times not sorted (line {})", fileName, i + 1);
      }
    }
    return !timeMS.empty();
  }

  /// the centred row nearest to tfTimeMS within maxGapMS, nullptr if none
  const std::array<float, NColumns>* lookup(long tfTimeMS) const
  {
    const auto upper = std::lower_bound(timeMS.begin(), timeMS.end(), tfTimeMS);
    long best = -1;
    long bestGap = maxGapMS + 1;
    for (const auto candidate : {upper - timeMS.begin(), upper - timeMS.begin() - 1}) {
      if (candidate >= 0 && candidate < long(timeMS.size()) && std::abs(timeMS[candidate] - tfTimeMS) < bestGap) {
        best = candidate;
        bestGap = std::abs(timeMS[candidate] - tfTimeMS);
      }
    }
    return best < 0 ? nullptr : &values[best];
  }

  /// boundaries of sector sec (0..35): low-y side s - 1 | s, high-y side s | s + 1 (same side of the TPC)
  static int boundaryLow(int sec) { return (sec / 18) * 18 + (sec % 18 + 17) % 18; }
  static int boundaryHigh(int sec) { return sec; }
};

/// (11-20) Per voxel (both charges together) the moments of the summed residuals in the regressors r = (u, v_L, v_R) of the sector-edge
/// fluctuations (edgeTableFile), as staticMapCreatorCPM.C: u = IDC of the voxel's side, v_L / v_R = edge dipole of the sector's low-y / high-y
/// boundary (all centred on the table). Per channel the first moments sum r_k S and the second moments sum r_k r_l S (pairs (0,0) (0,1) (0,2)
/// (1,1) (1,2) (2,2)) of the six sums S of ChargeSums -> the voxel model D(r) = D0 + D1 u + E_L v_L + E_R v_R (o2_macros
/// gsi/binning/cbc2/idcDerivative.C edgeMoments 1): at the fine level the IDC slope and the edge shapes the TPC-only fit sees.
struct EdgeMoments {
  static constexpr int NReg = 3;
  static constexpr int NPairs = NReg * (NReg + 1) / 2;
  std::array<std::array<double, ChargeSums::NSums>, NReg> yR{};
  std::array<std::array<double, ChargeSums::NSums>, NPairs> yRR{};
  std::array<std::array<double, ChargeSums::NSums>, NReg> zR{};
  std::array<std::array<double, ChargeSums::NSums>, NPairs> zRR{};

  static void fill(std::array<std::array<double, ChargeSums::NSums>, NReg>& first, std::array<std::array<double, ChargeSums::NSums>, NPairs>& second,
                   double slope, double residual, double weight, const std::array<float, NReg>& r)
  {
    const double values[ChargeSums::NSums] = {weight, weight * slope, weight * slope * slope, weight * residual, weight * slope * residual, weight * residual * residual};
    int pair = 0;
    for (int k = 0; k < NReg; ++k) {
      for (int sum = 0; sum < ChargeSums::NSums; ++sum) {
        first[k][sum] += r[k] * values[sum];
      }
      for (int l = k; l < NReg; ++l, ++pair) {
        const double rr = double(r[k]) * r[l];
        for (int sum = 0; sum < ChargeSums::NSums; ++sum) {
          second[pair][sum] += rr * values[sum];
        }
      }
    }
  }
};

/// (11-20) The coarse-level sector-edge fluctuation correction (o2_macros gblfit io/EdgeCorrection, gsi/edgedipole) applied to the clusters
/// after the base correction (edgeShapeR / edgeShapeL with edgeTableFile): per sector the edge-shape maps of its high-y ("R", boundary s|s+1)
/// and low-y ("L", s-1|s) boundary (voxResTree DS in cm per scaleUM um of the boundary's dipole; uniform y/x grid over the pad plane, uniform
/// z/x), bilinear between the bin centres in u = y / pad-plane half width and the side-oriented z/x (constant beyond the outermost centres),
/// times the boundary's dipole at the TF minus its mean over this pass's TF window (the window maps hold the window's mean edge state):
/// x, y, z -= shapeR (v_R - <v_R>_w) / scale + shapeL (v_L - <v_L>_w) / scale. Same numbers as EdgeCorrection (window = this pass's
/// firstTFTime .. lastTFTime instead of the windows file).
struct EdgeTerm {
  int nX = 152;
  int nY = 20;
  int nZ = 40;
  double maxZ2X = 2.;
  double scaleUM = 100.;
  std::array<std::vector<float>, 2> nodes; ///< [term][((sector * nX + row) * nY + iy) * nZ + iz][3]
  std::vector<double> halfWidth;           ///< per pad row: half width of the pad plane [cm]
  const EdgeTable* table = nullptr;
  std::array<double, EdgeTable::NBoundaries> windowMean{}; ///< of the centred v over the window's table rows
  long windowRows = 0;

  bool loadMap(const std::string& file, int term)
  {
    std::unique_ptr<TFile> input(TFile::Open(file.c_str()));
    auto* tree = input ? input->Get<TTree>("voxResTree") : nullptr;
    auto info = [&](const char* key) -> std::string {
      auto* object = tree ? tree->GetUserInfo()->FindObject(key) : nullptr;
      return object ? object->GetTitle() : "";
    };
    if (!tree || info("y2xBinning").empty() || info("z2xBinning").empty() || info("maxZ2X").empty()) {
      LOGP(error, "edge term: {} has no voxResTree with the binning in its user info", file);
      return false;
    }
    const std::string y2x = info("y2xBinning");
    const std::string z2x = info("z2xBinning");
    if (y2x.find_first_not_of("0123456789") != std::string::npos || z2x.find_first_not_of("0123456789") != std::string::npos || info("y2xEdge") != "padplane") {
      LOGP(error, "edge term: {}: uniform binnings on the pad plane only (y/x \"{}\", z/x \"{}\", edge \"{}\")", file, y2x, z2x, info("y2xEdge"));
      return false;
    }
    nY = std::stoi(y2x);
    nZ = std::stoi(z2x);
    maxZ2X = std::stod(info("maxZ2X"));
    TrackResiduals::VoxRes* result = nullptr;
    tree->SetBranchAddress("voxRes", &result);
    auto& termNodes = nodes[term];
    termNodes.assign(size_t(NSectors) * nX * nY * nZ * 3, 0.f);
    long nSet = 0;
    for (long entry = 0; entry < tree->GetEntries(); ++entry) {
      tree->GetEntry(entry);
      const int row = result->bvox[TrackResiduals::VoxX];
      const int iy = result->bvox[TrackResiduals::VoxF];
      const int iz = result->bvox[TrackResiduals::VoxZ];
      if (result->bsec >= NSectors || row >= nX || iy >= nY || iz >= nZ || !(result->flags & TrackResiduals::SmoothDone)) {
        continue;
      }
      const size_t node = ((size_t(result->bsec) * nX + row) * nY + iy) * nZ + iz;
      for (int c = 0; c < 3; ++c) {
        termNodes[3 * node + c] = result->DS[c];
      }
      ++nSet;
    }
    tree->ResetBranchAddresses();
    delete result;
    LOGP(info, "edge term: {}: {} smoothed nodes (grid {} x {} x {}, maxZ2X {})", file, nSet, nX, nY, nZ, maxZ2X);
    return nSet > 0;
  }

  bool load(const std::string& mapR, const std::string& mapL, const EdgeTable& edgeTable, long firstTFTime, long lastTFTime, double scale)
  {
    table = &edgeTable;
    scaleUM = scale;
    if (!loadMap(mapR, 0) || !loadMap(mapL, 1)) {
      return false;
    }
    const auto& mapper = o2::tpc::Mapper::instance();
    halfWidth.assign(nX, 0.);
    for (int row = 0; row < nX; ++row) {
      halfWidth[row] = 0.5 * mapper.getNumberOfPadsInRowSector(row) * mapper.getPadRegionInfo(o2::tpc::Mapper::REGION[row]).getPadWidth();
    }
    std::array<double, EdgeTable::NBoundaries> sum{};
    std::array<long, EdgeTable::NBoundaries> count{};
    for (size_t i = 0; i < edgeTable.timeMS.size(); ++i) {
      if (firstTFTime > 0 && (edgeTable.timeMS[i] < firstTFTime || edgeTable.timeMS[i] > lastTFTime)) {
        continue;
      }
      ++windowRows;
      for (int b = 0; b < EdgeTable::NBoundaries; ++b) {
        const float v = edgeTable.values[i][2 + b];
        if (std::isfinite(v)) {
          sum[b] += v;
          ++count[b];
        }
      }
    }
    for (int b = 0; b < EdgeTable::NBoundaries; ++b) {
      windowMean[b] = count[b] ? sum[b] / count[b] : 0.;
    }
    return windowRows > 0;
  }

  /// per boundary v(TF) - <v>_window [um] (0 without a table row or value)
  std::array<float, EdgeTable::NBoundaries> scales(double tfTimeMS) const
  {
    std::array<float, EdgeTable::NBoundaries> s{};
    const auto* row = table ? table->lookup(long(tfTimeMS)) : nullptr;
    for (int b = 0; row && b < EdgeTable::NBoundaries; ++b) {
      const float v = (*row)[2 + b];
      s[b] = std::isfinite(v) ? float(v - windowMean[b]) : 0.f;
    }
    return s;
  }

  /// shape of term (0 R, 1 L) at the cluster [cm per scaleUM um]
  std::array<double, 3> shape(int term, int sector, int row, double rowX, double y, double z) const
  {
    std::array<double, 3> value{};
    if (sector < 0 || sector >= NSectors || row < 0 || row >= nX || !(rowX > 0.) || !(halfWidth[row] > 0.)) {
      return value;
    }
    const double u = y / halfWidth[row];
    const double zx = (sector >= 18 ? -z : z) / rowX;
    const double fu = std::clamp((u + 1.) * nY / 2. - 0.5, 0., double(nY - 1));
    const double fz = std::clamp(zx / maxZ2X * nZ - 0.5, 0., double(nZ - 1));
    const int iu = std::min(int(fu), nY - 2);
    const int iz = std::min(int(fz), nZ - 2);
    const double wu = fu - iu;
    const double wz = fz - iz;
    const auto& termNodes = nodes[term];
    for (int a = 0; a < 2; ++a) {
      for (int b = 0; b < 2; ++b) {
        const double w = (a ? wu : 1. - wu) * (b ? wz : 1. - wz);
        const size_t node = ((size_t(sector) * nX + row) * nY + iu + a) * nZ + iz + b;
        for (int c = 0; c < 3; ++c) {
          value[c] += w * termNodes[3 * node + c];
        }
      }
    }
    return value;
  }

  /// x, y, z of a cluster (as corrected so far) minus the term at the TF's scales
  void apply(int sector, int row, double rowX, const std::array<float, EdgeTable::NBoundaries>& s, double& x, double& y, double& z) const
  {
    if (sector < 0 || sector >= NSectors) {
      return;
    }
    const auto r = shape(0, sector, row, rowX, y, z);
    const auto l = shape(1, sector, row, rowX, y, z);
    const double fr = s[EdgeTable::boundaryHigh(sector)] / scaleUM;
    const double fl = s[EdgeTable::boundaryLow(sector)] / scaleUM;
    x -= r[0] * fr + l[0] * fl;
    y -= r[1] * fr + l[1] * fl;
    z -= r[2] * fr + l[2] * fl;
  }
};

struct VoxelSolution {
  std::array<double, 3> value{}; ///< dX, dY, dZ
  std::array<double, 3> error{}; ///< scaled by sqrt(chi2Scale)
  double correlationXY = 0.;
  double rmsY = 0.;
  double rmsZ = 0.;
  double chi2Scale = 1.; ///< max(1, chi2 / ndf)
};

/// the voxel solve: dX, dY from the y channel (2 x 2), then dZ = <r_z> + <c> dX; false below minEntries or singular
bool solveVoxel(const ChargeSums& sums, double minEntries, VoxelSolution& solution)
{
  using S = ChargeSums;
  if (sums.entries < minEntries || sums.y[S::W] <= 0. || sums.z[S::W] <= 0.) {
    return false;
  }
  Eigen::Matrix2d normalY;
  normalY << sums.y[S::WSS], -sums.y[S::WS], -sums.y[S::WS], sums.y[S::W];
  if (!(normalY.determinant() > 1e-12 * sums.y[S::WSS] * sums.y[S::W])) {
    return false;
  }
  const Eigen::Matrix2d covarianceY = normalY.inverse();
  const Eigen::Vector2d solutionY = covarianceY * Eigen::Vector2d(-sums.y[S::WSR], sums.y[S::WR]);
  const double meanSlopeZ = sums.z[S::WS] / sums.z[S::W];
  const double dX = solutionY(0);
  const double dY = solutionY(1);
  const double dZ = sums.z[S::WR] / sums.z[S::W] + meanSlopeZ * dX;
  const double chi2Y = sums.y[S::WRR] + dY * dY * sums.y[S::W] + dX * dX * sums.y[S::WSS] - 2. * dY * sums.y[S::WR] + 2. * dX * sums.y[S::WSR] - 2. * dX * dY * sums.y[S::WS];
  const double chi2Z = sums.z[S::WRR] + dZ * dZ * sums.z[S::W] + dX * dX * sums.z[S::WSS] - 2. * dZ * sums.z[S::WR] + 2. * dX * sums.z[S::WSR] - 2. * dX * dZ * sums.z[S::WS];
  const int ndf = int(2. * sums.entries + 0.5) - 3;
  const double chi2 = std::max(0., chi2Y) + std::max(0., chi2Z);
  const double scale = ndf > 0 ? std::max(1., chi2 / ndf) : 1.;
  solution.value = {dX, dY, dZ};
  solution.error[0] = std::sqrt(std::max(0., covarianceY(0, 0)) * scale);
  solution.error[1] = std::sqrt(std::max(0., covarianceY(1, 1)) * scale);
  solution.error[2] = std::sqrt(std::max(0., 1. / sums.z[S::W] + meanSlopeZ * meanSlopeZ * covarianceY(0, 0)) * scale);
  solution.correlationXY = covarianceY(0, 0) * covarianceY(1, 1) > 0. ? covarianceY(0, 1) / std::sqrt(covarianceY(0, 0) * covarianceY(1, 1)) : 0.;
  solution.rmsY = std::sqrt(std::max(0., chi2Y) / sums.y[S::W]);
  solution.rmsZ = std::sqrt(std::max(0., chi2Z) / sums.z[S::W]);
  solution.chi2Scale = scale;
  return std::isfinite(dX) && std::isfinite(dY) && std::isfinite(dZ);
}

/// GBL's parameters (q/p, snp, tgl, y, z) of a state: a scattering kink changes only snp and tgl
std::array<double, 5> toGbl(const TrackParD& track)
{
  const double tgl = track.getTgl();
  return {track.getQ2Pt() / std::sqrt(1. + tgl * tgl), track.getSnp(), tgl, track.getY(), track.getZ()};
}

/// a state from GBL's parameters with the charge and mass hypothesis of track
TrackParD fromGbl(const std::array<double, 5>& parameters, double alpha, double x, const TrackParD& track)
{
  return TrackParD(x, alpha, {parameters[3], parameters[4], parameters[1], parameters[2], parameters[0] * std::sqrt(1. + parameters[2] * parameters[2])},
                   track.getAbsCharge(), track.getPID());
}

bool rotateTo(TrackParD& track, double alpha)
{
  return std::abs(std::remainder(alpha - track.getAlpha(), 2. * M_PI)) < 1e-12 || track.rotateParam(alpha);
}

/// GEANT4 energy loss of the reference (12-07, env FINE_G4_DEDX=<g4EmCalculatorCheck.root>, as O2Align AlignParams.g4DedxFile; a port of
/// gblfit's G4ElossTable): the loss on each step of the reference from the GEANT4 dE/dx tables of the materials TGeo finds on the step's
/// straight segment, instead of O2's silicon Bethe-Bloch on the material LUT. The scattering stays on the LUT x/X0. Measured on MC truth
/// (ITS exit -> TPC entrance): GEANT4 tables +0.1 %, the LUT Bethe-Bloch -6.2 %.
/// The table file: tree g4check (columns material, materialID) and one TSpline3 "g4dedx_<materialID>_<pdg>" per material and species,
/// dE/dx [GeV / (g/cm2)] vs ln(beta gamma). Keyed here by the material NAME of the loaded geometry (ids = alphabetical order of its
/// materials). Species e, mu, pi, K, p have their own curve, d / t / He3 / alpha take the pion's at their own beta gamma. Uniform LUT
/// regions (one z and phi bin, e.g. the TPC gas) are walked once and then served from a cache. One TGeo navigator per fit thread.
class G4Eloss
{
 public:
  // public: ACLiC's dictionary of the macro needs the nested types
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
std::unique_ptr<G4Eloss> gG4Eloss; ///< env FINE_G4_DEDX: set in the main function before the fit threads start

/// the reference's propagation to x: O2's PropagatorD with the LUT energy loss, or (FINE_G4_DEDX) steps of at most maxStep in x without
/// material and the GEANT4 loss on each step's straight segment (the LUT loss where a material on the step has no curve)
bool propagateReference(TrackParD& track, double x, double maxSnp, double maxStep = 2.)
{
  auto* propagator = o2::base::PropagatorD::Instance();
  if (!gG4Eloss) {
    return propagator->PropagateToXBxByBz(track, x, maxSnp, maxStep, MatCorrType::USEMatCorrLUT);
  }
  double dx = x - track.getX();
  const double direction = dx > 0. ? 1. : -1.;
  while (std::abs(dx) > 1e-6) {
    const auto start = track.getXYZGlo();
    const double stepX = std::abs(dx) > maxStep ? track.getX() + direction * maxStep : x;
    if (!propagator->PropagateToXBxByBz(track, stepX, maxSnp, maxStep, MatCorrType::USEMatCorrNONE)) {
      return false;
    }
    const auto end = track.getXYZGlo();
    // the motion is towards +x: forward loses energy, backward gains it
    const double momentum = track.getP();
    const double mass = track.getPID().getMass();
    const double loss = gG4Eloss->energyLoss({start.X(), start.Y(), start.Z()}, {end.X(), end.Y(), end.Z()}, track.getPID().getID(), momentum / mass);
    if (loss >= 0.) {
      const double energy = std::sqrt(momentum * momentum + mass * mass) - direction * loss;
      if (energy <= mass) {
        return false;
      }
      track.setQ2Pt(track.getQ2Pt() * momentum / std::sqrt(energy * energy - mass * mass));
    } else {
      const auto budget = propagator->getMatBudget(MatCorrType::USEMatCorrLUT, start, end);
      if (!track.correctForELoss(-direction * budget.length * budget.meanRho)) {
        return false;
      }
    }
    dx = x - track.getX();
  }
  return true;
}

/// d(GBL parameters at the plane x of frame alpha) / d(those of from): the helix in the uniform bz, central differences (TrackParD
/// computes in double precision)
bool stepJacobian(const TrackParD& from, double alpha, double x, double bz, Eigen::Matrix<double, 5, 5>& jacobian)
{
  const auto base = toGbl(from);
  const double steps[5] = {1e-6 * std::max(std::abs(base[0]), 1e-2), 1e-6, 1e-6, 1e-5, 1e-5};
  for (int column = 0; column < 5; ++column) {
    std::array<double, 5> moved[2];
    for (int sign = 0; sign < 2; ++sign) {
      auto parameters = base;
      parameters[column] += (sign ? -1. : 1.) * steps[column];
      TrackParD track = fromGbl(parameters, from.getAlpha(), from.getX(), from);
      if (!rotateTo(track, alpha) || !track.propagateParamTo(x, bz)) {
        return false;
      }
      moved[sign] = toGbl(track);
    }
    for (int row = 0; row < 5; ++row) {
      jacobian(row, column) = (moved[0][row] - moved[1][row]) / (2. * steps[column]);
    }
  }
  return true;
}

double localBz(const TrackParD& track)
{
  double field[3];
  const auto position = track.getXYZGlo();
  o2::base::PropagatorD::Instance()->getFieldXYZ(o2::math_utils::Point3D<double>(position.X(), position.Y(), position.Z()), field);
  return field[2];
}

/// a point of the track fit: a TPC cluster, or with itsInFit an ITS cluster, the primary vertex or a scatterer without measurement
struct Cluster {
  enum Type { TPC,
              ITS,
              Vertex,
              Material };
  int type = TPC;
  int sector = 0;
  int row = 0;       ///< TPC pad row, ITS layer, -1 vertex
  double alpha = 0.; ///< the frame
  double x = 0.;     ///< TPC: corrected
  double y = 0.;
  double z = 0.;
  double padY = 0.; ///< measured y on the pad plane (snapped, cluster-bias corrected), before the map corrections
  double tgSlp = 0.;
  bool tgSlpValid = true;
  bool excluded = false; ///< de-weighted in the fit
  bool removed = false;  ///< test edgeRemovePads: practically out of the fit, the unbiased residual still there
  bool spotOut = false;  ///< (12-09) FINE_EDGE_SERIES_OUT: a hot-spot row, practically out of the fit (RemovedSigmaScale), the unbiased residual still there
  bool flagged = false;  ///< a TPC cluster flag of clusterFlagMask: de-weighted in the fit (excluded) and not summed
  double sigmaY = 0.;    ///< the cluster's own error
  double sigmaZ = 0.;
  double fineCorrection[3] = {0., 0., 0.}; ///< TPC: the fineMapInput correction subtracted from (x, y, z)
  double edgeTermDx = 0.;                  ///< (12-09) TPC: what the edge term subtracted from x [cm] (FINE_EDGE_SERIES adds it back)
  double edgeTermDy = 0.;                  ///< (12-09) TPC: what the edge term subtracted from y [cm]
  // edge tree only
  int flags = 0;                                           ///< TPC cluster flags (UnbinnedResid::channel)
  double xNominal = 0.;                                    ///< the row's x
  double padY0 = 0.;                                       ///< measured y on the pad plane (snapped), before any correction
  double padTableDy = 0.;                                  ///< the pad table's correction subtracted from y (padTableFile) [cm]
  double injectedY = 0.;                                   ///< test injectEdge: the known edge distortion added to y [cm]
  double z0 = 0.;                                          ///< measured z, before any correction
  double yUncorrected = 0.;                                ///< y as fitted without the in-fit edge correction (after the map corrections)
  double edgeShift = 0.;                                   ///< edgeBiasInFit: the edge correction currently added to y [cm]
  double centreShift = 0.;                                 ///< centreBiasInFit: the spacer-cross correction currently added to y [cm] (toward the line)
  double yTrue = std::numeric_limits<double>::quiet_NaN(); ///< MC: the true y at the row (sector frame, nominal x)
};

/// the fit of a track: active = the clusters in the final pass, reference the states at their planes, outlier the last pass's flags
struct FitResult {
  std::vector<int> active;
  std::vector<TrackParD> reference;
  std::vector<char> outlier;
  std::unique_ptr<gbl::GblTrajectory> trajectory;
  double qOverPt = 0.;
  int passes = 0;
  double chi2 = 0.; ///< of the last pass's fit
  int ndf = 0;
  std::vector<float> kinkInflation; ///< per active point: the tail inflation of its scattering variance (1: none)
};

/// the dead channel map per sector and row, in pads from the -y edge of the pad plane
struct DeadPads {
  std::vector<char> dead;  ///< [sector][row][pad]
  int maxPads = 0;
  double margin = 0.;
  const RowGeometry* geometry = nullptr;
  bool active() const { return !dead.empty(); }
  /// the list "sector row pad", pad number in the row: pad 0 at the -y edge on the A side, at the +y edge on the C side (checked against the clusters per pad)
  void load(const std::string& fileName, double marginPads, const RowGeometry& rowGeometry)
  {
    geometry = &rowGeometry;
    margin = marginPads;
    maxPads = 0;
    for (int row = 0; row < NRows; ++row) {
      maxPads = std::max(maxPads, int(std::round(2. * rowGeometry.padPlaneEdge[row] / rowGeometry.padWidth[row])));
    }
    dead.assign(size_t(36) * NRows * maxPads, 0);
    std::ifstream in(fileName);
    int sector = 0;
    int row = 0;
    int pad = 0;
    long n = 0;
    while (in >> sector >> row >> pad) {
      const int nPads = int(std::round(2. * rowGeometry.padPlaneEdge[row] / rowGeometry.padWidth[row]));
      dead[(size_t(sector) * NRows + row) * maxPads + (sector < 18 ? pad : nPads - 1 - pad)] = 1;
      ++n;
    }
    if (n == 0) {
      LOGP(fatal, "no dead pads in {}", fileName);
    }
    LOGP(info, "{} dead pads from {}: clusters within {} pads of them at the track without the cluster out of the fit and not summed", n, fileName, margin);
  }
  /// within margin + extra pads of a dead pad at pad-plane y
  bool near(int sector, int row, double padY, double extra = 0.) const
  {
    if (dead.empty()) {
      return false;
    }
    const double width = geometry->padWidth[row];
    const double position = padY / width + geometry->padPlaneEdge[row] / width; // pads from the -y edge
    const int nPads = int(std::round(2. * geometry->padPlaneEdge[row] / width));
    const int first = std::max(0, int(std::floor(position - margin - extra)) - 1);
    const int last = std::min(nPads - 1, int(std::floor(position + margin + extra)) + 1);
    const char* flags = &dead[(size_t(sector) * NRows + row) * maxPads];
    for (int pad = first; pad <= last; ++pad) {
      if (flags[pad] && position >= pad - margin - extra && position < pad + 1 + margin + extra) {
        return true;
      }
    }
    return false;
  }
};

/// centreBiasFile: the per-cluster shift away from the sector centre line per row group x cluster class (-1 = all) x 0.25-pad bin of |y|
/// (lines "group class bin shift_um"), and optionally per sector x side (0 = -y, 1 = +y) x pad row x bin (lines "sector side row bin
/// shift_um", the data-driven table), used first where present with the group x class entries as the fallback
struct CentreBiasTable {
  static constexpr int NGroups = 4;
  static constexpr int NClasses = 4; // class -1 (all), 0, 1, 2
  static constexpr int NBins = 24;
  static constexpr int NSectors = 36;
  static constexpr int NRows = 152;
  std::array<double, NGroups * NClasses * NBins> shift{};
  std::array<char, NGroups * NClasses * NBins> valid{};
  std::vector<float> rowShift; ///< [sector][side][row][bin], cm
  std::vector<char> rowValid;
  int nGroupEntries = 0;
  int nRowEntries = 0;
  static int group(int row) { return row < 10 ? 0 : (row < 25 ? 1 : (row < 63 ? 2 : 3)); }
  static size_t rowIndex(int sector, int side, int row, int bin) { return ((size_t(sector) * 2 + side) * NRows + row) * NBins + bin; }
  bool load(const std::string& file)
  {
    std::ifstream in(file);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') {
        continue;
      }
      std::istringstream f(line);
      std::vector<double> t;
      double x;
      while (f >> x) {
        t.push_back(x);
      }
      if (t.size() == 4) { // group class bin shift_um
        const int g = int(t[0]);
        const int c = int(t[1]);
        const int b = int(t[2]);
        if (g < 0 || g >= NGroups || c < -1 || c > 2 || b < 0 || b >= NBins) {
          continue;
        }
        const size_t k = (size_t(g) * NClasses + (c + 1)) * NBins + b;
        shift[k] = t[3] * 1e-4;
        valid[k] = 1;
        ++nGroupEntries;
      } else if (t.size() == 5) { // sector side row bin shift_um
        const int s = int(t[0]);
        const int sd = int(t[1]);
        const int r = int(t[2]);
        const int b = int(t[3]);
        if (s < 0 || s >= NSectors || sd < 0 || sd > 1 || r < 0 || r >= NRows || b < 0 || b >= NBins) {
          continue;
        }
        if (rowShift.empty()) {
          rowShift.assign(size_t(NSectors) * 2 * NRows * NBins, 0.f);
          rowValid.assign(rowShift.size(), 0);
        }
        rowShift[rowIndex(s, sd, r, b)] = float(t[4] * 1e-4);
        rowValid[rowIndex(s, sd, r, b)] = 1;
        ++nRowEntries;
      }
    }
    return nGroupEntries + nRowEntries > 0;
  }
  /// shift [cm] away from the centre at |y| [pads] on side (0 = -y, 1 = +y) of sector: the per-row entry if present, else the group x class
  /// one (a missing class falls back to the all-class entry)
  double at(int sector, int side, int row, int cls, double padsFromCentre) const
  {
    const int b = int(padsFromCentre / 0.25);
    if (b < 0 || b >= NBins) {
      return 0.;
    }
    if (!rowValid.empty() && sector >= 0 && sector < NSectors && row >= 0 && row < NRows && rowValid[rowIndex(sector, side, row, b)]) {
      return rowShift[rowIndex(sector, side, row, b)];
    }
    const int g = group(row);
    const size_t kc = (size_t(g) * NClasses + (cls + 1)) * NBins + b;
    if (cls >= 0 && valid[kc]) {
      return shift[kc];
    }
    const size_t ka = (size_t(g) * NClasses) * NBins + b;
    return valid[ka] ? shift[ka] : 0.;
  }
};

/// edgeBiasInFit: the edge part of the cluster bias vs the unbiased track position, applied to the clusters between the fit passes
struct EdgeFitCorrection {
  const o2::tpc::cluster_bias::ClusterBiasCorrection* table = nullptr;
  const RowGeometry* geometry = nullptr;
  double pads = 0.; ///< edgeFitPads: clusters within this many pads of the edge at the track without the cluster out of the fit
  const DeadPads* deadPads = nullptr; ///< with edgeFitPads: also the clusters beside a dead pad at the track without the cluster out of the fit
  double centrePads = 0.;             ///< centreFitPads: clusters within this many pads of the centre line (y = 0) out of the fit (rows below)
  int centreRowFirst = 0;
  int centreRowLast = -1;
  const CentreBiasTable* centre = nullptr; ///< centreBiasInFit: the spacer-cross table applied to the clusters between the fit passes
  /// within centrePads (+ margin) of the centre line at pad-plane y [cm] in a row of pad width `width`
  bool inCentre(int row, double padY, double width, double margin = 0.) const
  {
    return centrePads > 0. && row >= centreRowFirst && row <= centreRowLast && std::abs(padY) < (centrePads + margin) * width;
  }
};

bool fitTrack(std::vector<Cluster>& clusters, TrackParD seed, FitResult& result, const EdgeFitCorrection* edgeFit = nullptr)
{
  auto* propagator = o2::base::PropagatorD::Instance();
  result.active.resize(clusters.size());
  std::iota(result.active.begin(), result.active.end(), 0);
  std::vector<char> flagged(clusters.size(), 0);
  // with points before the TPC (itsInFit) the reference follows the kinks fitted there: per point the kink (snp, tgl) of the previous pass,
  // the reference continues with it (Gauss-Newton on the kinked track; a smooth reference misses ~kink^2 x lever arm, mrad kinks over the
  // gap: tens of um, proportional to the track slope)
  const bool kinkedReference = clusters.front().type != Cluster::TPC;
  std::vector<std::array<double, 2>> kinks(clusters.size(), {0., 0.});
  std::vector<double> kinkInflation(clusters.size(), 1.);
  Eigen::VectorXd residuals(2);
  Eigen::VectorXd measurementErrors(2);
  // GBL fills these without resizing them: two directions of a thin scatterer
  Eigen::VectorXd kinkResiduals(2);
  Eigen::VectorXd kinkPriors(2);
  Eigen::VectorXd kinkErrors(2);
  Eigen::VectorXd kinkDownWeights(2);
  for (int pass = 0; pass < MaxFitPasses; ++pass) {
    // multiple scattering with the momentum of the current seed (pass 0: the ITS track, then GBL's fit), the mass hypothesis of the
    // tracking (the PID of the stored track) and the charge
    const double momentum = seed.getP();
    const double mass = seed.getPID().getMass();
    const double beta = momentum / std::sqrt(momentum * momentum + mass * mass);
    // reference from the seed through the clusters still active (not reached: dropped; flagged by the previous pass: dropped)
    std::vector<int> kept;
    std::vector<TrackParD> reference; ///< at each point, in front of its kink
    std::vector<TrackParD> leaving;   ///< at each point, after its kink
    TrackParD state = seed;
    for (int index : result.active) {
      if (pass >= FirstOutlierPass && flagged[index]) {
        continue;
      }
      TrackParD next = state;
      if (!rotateTo(next, clusters[index].alpha) || !propagateReference(next, clusters[index].x, 0.999) ||
          std::abs(next.getSnp()) > MaxSnp) {
        continue;
      }
      kept.push_back(index);
      reference.push_back(next);
      if (kinkedReference && kept.size() > 1 && clusters[index].type != Cluster::TPC && (kinks[index][0] != 0. || kinks[index][1] != 0.)) {
        auto parameters = toGbl(next);
        parameters[1] += kinks[index][0];
        parameters[2] += kinks[index][1];
        next = fromGbl(parameters, next.getAlpha(), next.getX(), next);
      }
      leaving.push_back(next);
      state = next;
    }
    result.active.swap(kept);
    const size_t nPoints = result.active.size();
    if (std::count_if(result.active.begin(), result.active.end(), [&](int index) { return clusters[index].type != Cluster::Material; }) < MinMeasurements) {
      return false;
    }
    // the points before the first TPC cluster (vertex, ITS, gap)
    const size_t nInner = std::find_if(result.active.begin(), result.active.end(), [&](int index) { return clusters[index].type == Cluster::TPC; }) -
                          result.active.begin();
    // the TPC cluster errors from the first reference (the stored tgSlp where valid)
    if (pass == 0) {
      for (size_t point = nInner; point < nPoints; ++point) {
        auto& cluster = clusters[result.active[point]];
        const double snp = reference[point].getSnp();
        clusterErrors(cluster.row, cluster.z, cluster.tgSlpValid ? cluster.tgSlp : snp / std::sqrt((1. - snp) * (1. + snp)), reference[point].getTgl(),
                      cluster.sigmaY, cluster.sigmaZ);
      }
    }
    // x/X0 of the step before each point, the Highland log term of the whole track
    std::vector<double> stepXOverX0(nPoints, 0.);
    double totalXOverX0 = 0.;
    for (size_t point = 1; point < nPoints; ++point) {
      stepXOverX0[point] = propagator->getMatBudget(MatCorrType::USEMatCorrLUT, reference[point - 1].getXYZGlo(), reference[point].getXYZGlo()).meanX2X0;
      totalXOverX0 += stepXOverX0[point];
    }
    const double theta0 = 0.0136 * seed.getAbsCharge() / (beta * momentum) * (1. + 0.038 * std::log(std::max(totalXOverX0, 1e-12)));
    // before the TPC a scatterer at every point with half of the steps on either side (the step after the first point to the second, the
    // step into the TPC to the last point before it); in the TPC a scatterer every ScatterEvery points, carrying the x/X0 of its
    // ScatterEvery steps (centred)
    std::vector<double> scattererXOverX0(nPoints, 0.);
    for (size_t point = 1; point <= nInner && point < nPoints; ++point) {
      if (point == 1) {
        scattererXOverX0[1] += stepXOverX0[1];
      } else if (point == nInner) {
        scattererXOverX0[point - 1] += stepXOverX0[point];
      } else {
        scattererXOverX0[point - 1] += 0.5 * stepXOverX0[point];
        scattererXOverX0[point] += 0.5 * stepXOverX0[point];
      }
    }
    constexpr size_t Every = ScatterEvery;
    const size_t nTPC = nPoints - nInner;
    for (size_t point = nInner + 1; point < nPoints; ++point) {
      const size_t step = point - nInner;
      const size_t scatterer = nInner + (Every == 1 ? step : std::clamp<size_t>(((step - 1) / Every) * Every + (Every + 1) / 2, 1, nTPC > 2 ? nTPC - 2 : 1));
      scattererXOverX0[scatterer] += stepXOverX0[point];
    }
    // the Jacobians of this pass's reference (kept for the refits of FINE_KINK_INNER)
    std::vector<Eigen::Matrix<double, 5, 5>> jacobians(nPoints, Eigen::Matrix<double, 5, 5>::Identity());
    for (size_t point = 1; point < nPoints; ++point) {
      if (!stepJacobian(leaving[point - 1], reference[point].getAlpha(), reference[point].getX(),
                        0.5 * (localBz(leaving[point - 1]) + localBz(reference[point])), jacobians[point])) {
        return false;
      }
    }
    double chi2 = 0.;
    int ndf = 0;
    double lostWeight = 0.;
    // the GBL trajectory of this pass's reference with the current kink inflation, fitted
    auto buildAndFit = [&]() {
      std::vector<gbl::GblPoint> points;
      points.reserve(nPoints);
      for (size_t point = 0; point < nPoints; ++point) {
        const auto& cluster = clusters[result.active[point]];
        gbl::GblPoint gblPoint(jacobians[point]);
        if (cluster.type != Cluster::Material) {
          const double scale = (cluster.removed || cluster.spotOut) ? RemovedSigmaScale : (cluster.excluded ? ExcludedSigmaScale : 1.);
          gblPoint.addMeasurement(Eigen::Vector2d(cluster.y - reference[point].getY(), cluster.z - reference[point].getZ()),
                                  Eigen::Vector2d(1. / std::pow(cluster.sigmaY * scale, 2), 1. / std::pow(cluster.sigmaZ * scale, 2)));
        }
        // a kinked point before the TPC keeps its scatterer (residual = minus the reference's kink) even without material in its steps
        const bool kinked = kinkedReference && point < nInner;
        const double theta2 = theta0 * theta0 * (kinked ? std::max(scattererXOverX0[point], 1e-9) : scattererXOverX0[point]);
        if (point > 0 && point + 1 < nPoints && theta2 > 0.) {
          const double snp = reference[point].getSnp();
          const double secLambda2 = 1. + reference[point].getTgl() * reference[point].getTgl();
          const auto& kink = kinks[result.active[point]];
          const double inflatedTheta2 = theta2 * (point < nInner ? kinkInflation[result.active[point]] : 1.);
          gblPoint.addScatterer(kinked ? Eigen::Vector2d(-kink[0], -kink[1]) : Eigen::Vector2d::Zero(),
                                Eigen::Vector2d(1. / (inflatedTheta2 * (1. - snp * snp) * secLambda2), 1. / (inflatedTheta2 * secLambda2 * secLambda2)));
        }
        points.push_back(gblPoint);
      }
      result.trajectory = std::make_unique<gbl::GblTrajectory>(points, true);
      return result.trajectory->isValid() && result.trajectory->fit(chi2, ndf, lostWeight) == 0;
    };
    // tail kinks before the TPC: variance x (pull / KinkTailPull)^2 (true: an inflation changed)
    auto updateInflation = [&]() {
      bool changed = false;
      for (size_t point = 1; point < nInner && point + 1 < nPoints; ++point) {
        unsigned int numData = 0;
        if (result.trajectory->getScatResults(point + 1, numData, kinkResiduals, kinkPriors, kinkErrors, kinkDownWeights) != 0 || numData < 2) {
          continue;
        }
        double pull = 0.;
        for (int direction = 0; direction < 2; ++direction) {
          if (kinkErrors(direction) > 0.) {
            pull = std::max(pull, std::abs(kinkResiduals(direction) / kinkErrors(direction)));
          }
        }
        auto& inflation = kinkInflation[result.active[point]];
        if (pull > KinkTailPull && inflation < MaxKinkInflation) {
          inflation = std::min(MaxKinkInflation, inflation * (pull / KinkTailPull) * (pull / KinkTailPull));
          changed = true;
        }
      }
      return changed;
    };
    if (!buildAndFit()) {
      return false;
    }
    // the kink inflation for the next pass; FINE_KINK_INNER: refitted here (same reference) until it no longer changes (at most n refits)
    bool newInflation = pass + 1 >= FirstOutlierPass && updateInflation();
    for (int inner = 0; newInflation && inner < gKinkInner; ++inner) {
      if (!buildAndFit()) {
        return false;
      }
      newInflation = updateInflation();
    }
    result.chi2 = chi2;
    result.ndf = ndf;
    // outliers: residuals to this pass's fit beyond OutlierSigma of the error in the fit (dropped at the start of the next pass)
    result.outlier.assign(nPoints, 0);
    bool newOutliers = false;
    if (pass + 1 >= FirstOutlierPass) {
      for (size_t point = 0; point < nPoints; ++point) {
        unsigned int numData = 0;
        result.trajectory->getMeasResults(point + 1, numData, residuals, measurementErrors);
        result.outlier[point] = numData >= 2 && (std::abs(residuals(0)) > OutlierSigma * measurementErrors(0) ||
                                                 std::abs(residuals(1)) > OutlierSigma * measurementErrors(1));
        flagged[result.active[point]] = result.outlier[point];
        newOutliers |= result.outlier[point] != 0;
      }
    }
    // edgeBiasInFit: the clusters' edge correction at this pass's unbiased track position, for the next pass
    bool newEdgeShift = false;
    if (edgeFit) {
      Eigen::VectorXd residualErrors(2);
      Eigen::VectorXd downWeights(2);
      const auto& geometry = *edgeFit->geometry;
      for (size_t point = nInner; point < nPoints; ++point) {
        auto& cluster = clusters[result.active[point]];
        if (cluster.type != Cluster::TPC) {
          continue;
        }
        unsigned int numData = 0;
        result.trajectory->getMeasResults(point + 1, numData, residuals, measurementErrors, residualErrors, downWeights);
        const double fitError2 = measurementErrors(0) * measurementErrors(0);
        const double residualError2 = residualErrors(0) * residualErrors(0);
        if (numData < 2 || !(residualError2 > 1e-4 * fitError2)) {
          continue;
        }
        const double yPredicted = cluster.y - residuals(0) * fitError2 / residualError2; // the track without the cluster
        const double predictedPadY = cluster.padY + (yPredicted - cluster.yUncorrected);
        const double width = geometry.padWidth[cluster.row];
        const double side = cluster.padY0 < 0. ? -1. : 1.;
        const double dPredicted = (geometry.padPlaneEdge[cluster.row] - side * predictedPadY) / width;
        if (edgeFit->pads > 0.) {
          const bool removed = dPredicted < edgeFit->pads || (edgeFit->deadPads && edgeFit->deadPads->near(cluster.sector, cluster.row, predictedPadY)) ||
                               edgeFit->inCentre(cluster.row, predictedPadY, width);
          newEdgeShift |= removed != cluster.removed;
          cluster.removed = removed;
        }
        if (!edgeFit->table && !edgeFit->centre) {
          continue;
        }
        const double padMeas = (geometry.padPlaneEdge[cluster.row] - std::abs(cluster.padY0)) / width - 0.5;
        const int cls = o2::tpc::cluster_bias::classOfFlags(cluster.flags, std::abs(padMeas - std::round(padMeas)) < 0.25 / 64.);
        if (edgeFit->table) {
          const double snp = reference[point].getSnp();
          const double slope = snp / std::sqrt(std::max(1e-6, (1. - snp) * (1. + snp)));
          const double shift = side * edgeFit->table->inwardBias(edgeFit->table->unitOfRow(cluster.row), cls, o2::tpc::cluster_bias::driftLength(cluster.z0),
                                                                 std::abs(slope), dPredicted);
          newEdgeShift |= std::abs(shift - cluster.edgeShift) > 1e-4;
          cluster.edgeShift = shift;
        }
        if (edgeFit->centre) {
          // centreBiasInFit: the spacer cross pushes the cluster AWAY from the centre line by the table's shift at the track without the
          // cluster; the cluster is moved back toward the line, so that the centre clusters can stay in the fit without pulling the track
          const double sideC = predictedPadY < 0. ? -1. : 1.;
          const double shift = -sideC * edgeFit->centre->at(cluster.sector, predictedPadY < 0. ? 0 : 1, cluster.row, cls, std::abs(predictedPadY) / width);
          newEdgeShift |= std::abs(shift - cluster.centreShift) > 1e-4;
          cluster.centreShift = shift;
        }
        cluster.y = cluster.yUncorrected + cluster.edgeShift + cluster.centreShift;
      }
    }
    // the seed: the first point's reference plus GBL's correction there
    Eigen::VectorXd corrections;
    Eigen::MatrixXd covariance;
    if (result.trajectory->getResults(1, corrections, covariance) != 0) {
      return false;
    }
    auto parameters = toGbl(reference.front());
    for (int parameter = 0; parameter < 5; ++parameter) {
      parameters[parameter] += corrections(parameter);
    }
    seed = fromGbl(parameters, reference.front().getAlpha(), reference.front().getX(), reference.front());
    // the kinks before the TPC for the next reference: + the fitted change of the direction across each point
    double kinkUpdate = 0.;
    if (kinkedReference) {
      Eigen::VectorXd before;
      Eigen::VectorXd after;
      for (size_t point = 1; point < nInner && point + 1 < nPoints; ++point) {
        if (result.trajectory->getResults(-int(point + 1), before, covariance) != 0 || result.trajectory->getResults(int(point + 1), after, covariance) != 0) {
          return false;
        }
        auto& kink = kinks[result.active[point]];
        for (int direction = 0; direction < 2; ++direction) {
          kink[direction] += after(direction + 1) - before(direction + 1);
          kinkUpdate = std::max(kinkUpdate, std::abs(after(direction + 1) - before(direction + 1)));
        }
      }
    }
    result.reference.swap(reference);
    result.passes = pass + 1;
    // converged: from the first outlier pass on, no new outlier or inflated kink and GBL's correction at the first point negligible (1 um
    // in y / z, 1e-6 in snp / tgl, 1e-4 of q/p): the reference is the fit, further passes change nothing
    // (FINE_CONV_SCALE: all four thresholds x gConvScale)
    if (pass >= FirstOutlierPass && !newOutliers && !newInflation && !newEdgeShift && std::abs(corrections(3)) < 1e-4 * gConvScale &&
        std::abs(corrections(4)) < 1e-4 * gConvScale && std::abs(corrections(1)) < 1e-6 * gConvScale && std::abs(corrections(2)) < 1e-6 * gConvScale &&
        std::abs(corrections(0)) < 1e-4 * gConvScale * std::abs(parameters[0]) && kinkUpdate < 1e-6 * gConvScale) {
      break;
    }
  }
  result.qOverPt = seed.getQ2Pt();
  result.kinkInflation.clear();
  for (int index : result.active) {
    result.kinkInflation.push_back(kinkInflation[index]);
  }
  return true;
}

enum Counter { Selected,
               Fitted,
               FitFailed,
               FitPasses,
               AtMaxPasses,
               OutOfRowOrder,
               Residuals,
               ResidualsExcluded,
               Outliers,
               EdgePadResiduals,
               DeadPadResiduals,
               FlaggedResiduals,
               OutsideGrid,
               NoResidual,
               NoInnerPoints,
               KinkQAWritten,
               KinkQASkipped,
               EdgeTreeTracks,
               EdgeTreeClusters,
               EdgeTreeTruth,
               EdgeTreeSweepFailed,
               EdgeBiasCorrected,
               CentreRiders,
               CentreRiderClusters,
               NCounters };

/// (12-09) env FINE_EDGE_SERIES="<stepOrbits>[,<clip cm>[,<flag mask>[,<window index>]]]": the sector-edge dipole series of o2_macros
/// gsi/edgedipole/edgeSeries.C (mode 1) from this pass's tracks, written to <output stem>.edgeSums.root in edgeSeries.C's format (tree edgeSums:
/// step, orbitMin, nTF, win, n / s1 / s2 per cell; edgeDipole.C reads it): per step of stepOrbits orbits (the TF's first orbit = CTPLumi orbit - 1)
/// and cell (sector x edge (u < 0 / u > 0) x |u| band (0.1 wide, 10 = 1.0-1.1) x row group (env EDGE_ROWGROUPS, default rows 0-4, 5-19, 20-35,
/// 36-62, 63-96)) the sums n, sum r, sum r^2 [cm] of r = the cluster's unbiased residual in y + what the edge term subtracted from it (dY - tgSlp dX):
/// the full sector-edge displacement against a track fitted to edge-corrected clusters (the hotspot clusters pull the track only by what the
/// edge table misses). Every TPC cluster of the fit with a residual, also the fit's outliers and those above the unbiased-pull cut (a fast swing
/// the table misses must not be cut away); u = the unbiased track position on the pad plane / (row x tan 10 deg), |tgSlp| < 0.5 (reference),
/// (cluster flags & mask) == 0 (default 0x19, as edgeSeries.C), |r| < clip (default 2 cm = the 20 mm cut of the 0.25-s series).
/// env FINE_EDGE_SERIES_OUT="<lo-hi,...>:<|u| min>" (e.g. "0-42,70-76:0"): the clusters of these rows with a measured |u| >= the threshold practically out
/// of the fit (errors x RemovedSigmaScale, decided once, not by the edge / dead-pad logic): the hot spots do not pull the track, their residual is
/// against the track of ITS + the other TPC rows (no echo of the applied edge table, no attenuation).
struct EdgeSeriesSums {
  static constexpr int NEdge = 2, NBand = 11, NGroup = 5, NCell = NSectors * NEdge * NBand * NGroup;
  static constexpr double UMax = 1.1, BandWidth = 0.1;
  int stepOrbits = 2812;
  double clip = 2.;
  int flagMask = 0x19;
  int window = -1;
  std::string rowGroups = "0-4,5-19,20-35,36-62,63-96";
  std::array<int, NRows> groupOfRow{};
  std::array<char, NRows> outRows{}; ///< env FINE_EDGE_SERIES_OUT="<lo-hi,...>:<|u| min>": rows taken out of the fit (no pull by the hot spots)
  double outUMin = 0.;
  std::string outSpec;
  struct Acc {
    std::vector<int> n = std::vector<int>(NCell, 0);
    std::vector<double> s1 = std::vector<double>(NCell, 0.);
    std::vector<double> s2 = std::vector<double>(NCell, 0.);
  };
  std::map<long, Acc> steps;
  std::mutex mutex;
  long nClusters = 0;

  static int cell(int sector, int edge, int band, int group) { return ((sector * NEdge + edge) * NBand + band) * NGroup + group; }

  bool parse(const std::string& spec, const char* groups)
  {
    std::vector<std::string> tokens;
    std::stringstream ss(spec);
    for (std::string token; std::getline(ss, token, ',');) {
      tokens.push_back(token);
    }
    if (tokens.empty() || tokens.size() > 4) {
      return false;
    }
    stepOrbits = std::stoi(tokens[0]);
    clip = tokens.size() > 1 ? std::stod(tokens[1]) : clip;
    flagMask = tokens.size() > 2 ? int(std::stol(tokens[2], nullptr, 0)) : flagMask;
    window = tokens.size() > 3 ? std::stoi(tokens[3]) : window;
    if (groups && *groups) {
      rowGroups = groups;
    }
    groupOfRow.fill(-1);
    std::stringstream gs(rowGroups);
    int g = 0;
    for (std::string item; std::getline(gs, item, ','); ++g) {
      int lo = -1, hi = -1;
      if (g >= NGroup || sscanf(item.c_str(), "%d-%d", &lo, &hi) != 2 || lo < 0 || hi < lo || hi > 96) {
        return false;
      }
      for (int row = lo; row <= hi; ++row) {
        if (groupOfRow[row] >= 0) {
          return false;
        }
        groupOfRow[row] = g;
      }
    }
    return g == NGroup && stepOrbits > 0 && clip > 0.;
  }

  bool parseOut(const std::string& spec)
  {
    outSpec = spec;
    outRows.fill(0);
    const auto colon = spec.find(':');
    const std::string rows = spec.substr(0, colon);
    outUMin = colon == std::string::npos ? 0. : std::stod(spec.substr(colon + 1));
    std::stringstream rs(rows);
    int n = 0;
    for (std::string item; std::getline(rs, item, ',');) {
      int lo = -1, hi = -1;
      if (sscanf(item.c_str(), "%d-%d", &lo, &hi) != 2 || lo < 0 || hi < lo || hi >= NRows) {
        return false;
      }
      for (int row = lo; row <= hi; ++row) {
        outRows[row] = 1;
        ++n;
      }
    }
    return n > 0 && outUMin >= 0.;
  }

  void add(long step, const std::vector<std::pair<int, double>>& entries)
  {
    std::lock_guard<std::mutex> lock(mutex);
    auto& acc = steps[step];
    for (const auto& [c, r] : entries) {
      acc.n[c]++;
      acc.s1[c] += r;
      acc.s2[c] += r * r;
    }
    nClusters += entries.size();
  }

  /// tree edgeSums as edgeSeries.C; nTF and orbitMin of a step from the selected TFs (CTPLumi orbits), also steps without a cluster
  void write(const std::string& fileName, const std::vector<uint32_t>& orbits)
  {
    std::map<long, std::pair<int, unsigned int>> tfs; // step -> (TFs, first orbit)
    for (const auto orbit : orbits) {
      if (orbit == 0) {
        continue;
      }
      auto& t = tfs.try_emplace(long((orbit - 1) / stepOrbits), 0, 0xffffffffu).first->second;
      t.first++;
      t.second = std::min(t.second, orbit - 1);
    }
    TFile output(fileName.c_str(), "recreate");
    TTree tree("edgeSums", "per step and cell (sector x edge x band x row group): n, sum, sum2 of the fine pass's unbiased dy + edge term (cm)");
    tree.GetUserInfo()->Add(new TNamed("rowGroups", rowGroups.c_str()));
    tree.GetUserInfo()->Add(new TNamed("source", fmt::format("fineMapCreatorGBL.C FINE_EDGE_SERIES stepOrbits {} clip {} cm flagMask {:#x}", stepOrbits, clip, flagMask).c_str()));
    long step = 0;
    unsigned int orbitMin = 0;
    int nTF = 0;
    int win = window;
    Acc empty;
    tree.Branch("step", &step);
    tree.Branch("orbitMin", &orbitMin);
    tree.Branch("nTF", &nTF);
    tree.Branch("win", &win);
    Acc out;
    tree.Branch("n", out.n.data(), Form("n[%d]/I", NCell));
    tree.Branch("s1", out.s1.data(), Form("s1[%d]/D", NCell));
    tree.Branch("s2", out.s2.data(), Form("s2[%d]/D", NCell));
    for (const auto& [k, t] : tfs) {
      step = k;
      nTF = t.first;
      orbitMin = t.second;
      const auto it = steps.find(k);
      const Acc& a = it == steps.end() ? empty : it->second;
      std::copy(a.n.begin(), a.n.end(), out.n.begin());
      std::copy(a.s1.begin(), a.s1.end(), out.s1.begin());
      std::copy(a.s2.begin(), a.s2.end(), out.s2.begin());
      tree.Fill();
    }
    tree.Write();
    LOGP(info, "edge series: {} clusters in {} steps of {} orbits ({} with clusters) -> {}", nClusters, tfs.size(), stepOrbits, steps.size(), fileName);
  }
};

/// what the fit threads share read-only
struct FitContext {
  GID::mask_t sources;
  double trackPtMin = 0.;  ///< > 0: tracks with the ITS track's pT below this [GeV] skipped (as collisionDcaSeries ptMin)
  double trackTglMax = 0.; ///< > 0: tracks with |tgl| of the ITS track at or above this skipped (as collisionDcaSeries maxTgl)
  int trackMinTPC = 0;     ///< > 0: tracks with fewer TPC residuals skipped (as collisionDcaSeries minTpc)
  const BaseCorrection* baseCorrection = nullptr; ///< nullptr: no base correction
  const EdgeTerm* edgeTerm = nullptr;             ///< (11-20) the coarse-level edge term applied after the base correction; nullptr: off
  const EdgeTable* edgeTable = nullptr;           ///< (11-20) regressors of the edge moments; nullptr: off
  std::vector<EdgeMoments>* edgeMoments = nullptr; ///< (11-20) per voxel the edge moments (filled under the sums mutex); nullptr: off
  const FineMapInput* fineMap = nullptr;          ///< nullptr: no previous fine map
  bool addBackFineMap = false;                    ///< the fineMap correction added back to the summed residuals
  const TrackResiduals* binning = nullptr;
  const RowGeometry* geometry = nullptr;
  float maxZ2X = 0.f;
  int clusterFlagMask = 0; ///< TPC cluster flags (UnbinnedResid::channel) whose clusters are de-weighted in the fit and not summed
  const o2::tpc::cluster_bias::ClusterBiasCorrection* clusterBias = nullptr; ///< nullptr: no per-cluster bias correction
  int voxelsPerSector = 0;
  int itsInFit = 0;                                  ///< 1: the ITS clusters in the fit, 2: also the primary vertex
  bool fitSlopes = false;                            ///< the slopes of the voxel model from the fitted track instead of the reference
  o2::utils::TreeStreamRedirector* kinkQA = nullptr; ///< kink QA (itsInFit): one streamer for all fit threads
  std::mutex* kinkQAMutex = nullptr;
  int kinkQAEvery = 0;
  o2::utils::TreeStreamRedirector* edgeTree = nullptr; ///< edge tree: one streamer for all fit threads
  std::mutex* edgeTreeMutex = nullptr;
  double edgeTreePads = 0.; ///< clusters within this many pads of the pad plane's edge
  int edgeTreeEvery = 1;    ///< every n-th track of a TF
  const o2::tpc::cluster_bias::ClusterBiasCorrection* bestEdgeBias = nullptr; ///< edge part vs the best position, on the summed residual
  double skipEdgePads = SkipEdgePads;                                         ///< residuals within this many pads of the edge not summed
  EdgeFitCorrection edgeFit;                                                  ///< edgeBiasInFit: the table on the clusters inside the fit
  bool truthClusters = false;                                                 ///< test: the TPC clusters at the MC truth + noise
  EdgeSeriesSums* edgeSeries = nullptr;                                       ///< (12-09) FINE_EDGE_SERIES: the per-step edge sums (own lock)
  double edgeRemovePads = 0.;                                                 ///< test: clusters within this many pads of the edge (truth) out of the fit
  bool edgeWeightByTruth = false;                                             ///< test: the de-weighting within EdgePads decided at the truth
  bool edgeByPred = false;                                                    ///< edge cut, y/x bin and table lookup by the track without the cluster
  bool measuredFrameBins = false;                                             ///< voxels and fineMapInput lookup in the measured frame (before the map corrections), as stage 1 and the FT
  const CentreBiasTable* centreBias = nullptr;                                ///< centreBiasFile: the spacer cross per cluster (by the track without the cluster)
  std::array<double, 4> injectEdge = {0., 0., 0., 0.};                        ///< test: known edge distortion (A [cm], lambda [pads], B [cm], u0), see injectEdgeY
  bool injectEdgeOn = false;                                                  ///< test: injectEdge given
  bool injectSumOnly = false;                                                 ///< test: sum the injected shift instead of the residual (the truth map)
  bool edgeQA = false;                                                        ///< fill the sums of EdgeQA
  PadSums* padSums = nullptr;                                                 ///< the per-pad sums (filled under the sums mutex), nullptr: off
  SShapeSums* sShapeSums = nullptr;                                           ///< the S-shape sums (with padSums, filled under the sums mutex)
  const PadTable* padTable = nullptr;                                         ///< per-cluster pad table, nullptr: off
  const SShapeTable* sShapeTable = nullptr;                                   ///< common data S-shape per cluster (bulk), nullptr: off
  std::vector<double> rowShiftX;                                              ///< (11-24) rowShiftFile: radial shift [cm] per side x pad row (2 x 152), empty: off
  DeadPads deadPads;                                                          ///< deadPadFile: clusters beside dead pads out
  bool lastRowsInFit = false;                                                 ///< the last EdgeRows rows keep their weight in the fit (with edgeFitPads)
  bool driftNorm = false;                                                     ///< FINE_DRIFT_NORM: cluster z on one drift reference minus the window's vD slope
  double driftVD0 = 0.;                                                       ///< common reference vD [cm/us]
  double driftT00 = 0.;                                                       ///< common reference t0 [us]
  std::array<double, 2> driftSlope = {0., 0.};                                ///< the window's vD / vD0 - 1, A and C
};

/// kink QA: the scatterers before the TPC (ITS layers, gap) of a fitted track (x, z of each: the material crossed depends on z / x, not only
/// on tgl, with the vertex z spread), per scatterer and direction (snp, tgl) GBL's kink residual
/// (0 - fitted kink), its prior error (Highland) and its error after the fit: residual / error is unit Gaussian if the scattering model is
/// right; the summed (residual / prior)^2 of the gap and its expectation sum (error / prior)^2; the prior includes the tail inflation
/// (inflation per scatterer, 1: none). An entry is skipped while another thread writes.
void writeKinkQA(const FitResult& fit, const std::vector<Cluster>& clusters, const FitContext& context, std::array<long, NCounters>& counters)
{
  std::vector<float> x;
  std::vector<float> z;
  std::vector<int> type;
  std::vector<float> inflation;
  std::array<std::vector<float>, 2> residual;
  std::array<std::vector<float>, 2> prior;
  std::array<std::vector<float>, 2> error;
  double chi2Gap = 0.;
  double expectedGap = 0.;
  double chi2Inner = 0.;
  double expectedInner = 0.;
  // GBL fills these without resizing them: two directions of a thin scatterer
  Eigen::VectorXd residuals(2);
  Eigen::VectorXd priorErrors(2);
  Eigen::VectorXd errors(2);
  Eigen::VectorXd downWeights(2);
  for (size_t point = 1; point + 1 < fit.active.size(); ++point) {
    const auto& cluster = clusters[fit.active[point]];
    if (cluster.type == Cluster::TPC) {
      break;
    }
    unsigned int numData = 0;
    if (fit.trajectory->getScatResults(point + 1, numData, residuals, priorErrors, errors, downWeights) != 0 || numData < 2) {
      continue;
    }
    x.push_back(cluster.x);
    z.push_back(fit.reference[point].getZ());
    type.push_back(cluster.type);
    inflation.push_back(fit.kinkInflation[point]);
    for (int direction = 0; direction < 2; ++direction) {
      residual[direction].push_back(residuals(direction));
      prior[direction].push_back(priorErrors(direction));
      error[direction].push_back(errors(direction));
      const double chi2 = std::pow(residuals(direction) / priorErrors(direction), 2);
      const double expected = std::pow(errors(direction) / priorErrors(direction), 2);
      chi2Inner += chi2;
      expectedInner += expected;
      if (cluster.type == Cluster::Material) {
        chi2Gap += chi2;
        expectedGap += expected;
      }
    }
  }
  if (x.empty()) {
    return;
  }
  std::unique_lock<std::mutex> lock(*context.kinkQAMutex, std::try_to_lock);
  if (!lock.owns_lock()) {
    ++counters[KinkQASkipped];
    return;
  }
  const auto& first = fit.reference.front();
  float p = first.getP();
  float pt = first.getPt();
  float tgl = first.getTgl();
  int charge = fit.qOverPt > 0. ? 1 : -1;
  int pid = first.getPID().getID();
  (*context.kinkQA) << "kinkQA"
                    << "p=" << p << "pt=" << pt << "tgl=" << tgl << "charge=" << charge << "pid=" << pid << "x=" << x << "z=" << z << "inflation=" << inflation << "type=" << type
                    << "residualSnp=" << residual[0] << "residualTgl=" << residual[1] << "priorSnp=" << prior[0] << "priorTgl=" << prior[1]
                    << "errorSnp=" << error[0] << "errorTgl=" << error[1] << "chi2Gap=" << chi2Gap << "expectedGap=" << expectedGap
                    << "chi2Inner=" << chi2Inner << "expectedInner=" << expectedInner << "\n";
  ++counters[KinkQAWritten];
}

/// itsInFit: the track's ITS clusters (2: and its primary vertex) in front of its TPC clusters, from the inside out, and scatterer points in
/// the gap between the last of them and the first TPC cluster (in that cluster's frame, centres of equal steps of at most GapStep); false
/// with fewer than MinITSClusters ITS clusters or without the vertex
bool addInnerPoints(const TFTask& task, const o2::tpc::TrackDataCompact& trackRef, int itsInFit, std::vector<Cluster>& clusters)
{
  auto decode = [](short value, float maximum) { return value * maximum / 0x7fff; };
  std::vector<Cluster> inner;
  const unsigned int firstExternal = trackRef.idxFirstResidual + trackRef.nResiduals;
  for (unsigned int residualIndex = firstExternal; residualIndex < firstExternal + trackRef.nExtDetResid; ++residualIndex) {
    const auto& residual = task.residuals[residualIndex];
    Cluster point;
    // reference + residual, in the frame of the sensor (ITS) or of the track at its closest approach (vertex)
    point.y = decode(residual.y, o2::tpc::param::MaxY) + decode(residual.dy, o2::tpc::param::MaxResid);
    point.z = decode(residual.z, o2::tpc::param::MaxZ) + decode(residual.dz, o2::tpc::param::MaxResid);
    if (residual.row == RowVertex) {
      if (itsInFit < 2) {
        continue;
      }
      point.type = Cluster::Vertex;
      point.row = -1;
      point.alpha = decode(residual.tgSlp, o2::tpc::param::MaxTgSlp) * M_PI;
      point.x = decode(residual.channel, o2::tpc::param::MaxVtxX);
      point.sigmaY = VertexSigmaY;
      point.sigmaZ = VertexSigmaZ;
    } else if (residual.isITS()) {
      point.type = Cluster::ITS;
      point.row = residual.getITSLayer();
      point.alpha = residual.getAlpha();
      point.x = residual.getX();
      point.sigmaY = ITSSigmaY;
      point.sigmaZ = ITSSigmaZ;
    } else {
      continue;
    }
    inner.push_back(point);
  }
  std::sort(inner.begin(), inner.end(), [](const Cluster& first, const Cluster& second) { return first.row < second.row || (first.row == second.row && first.x < second.x); });
  const long nITS = std::count_if(inner.begin(), inner.end(), [](const Cluster& point) { return point.type == Cluster::ITS; });
  if (nITS < MinITSClusters || (itsInFit >= 2 && inner.front().type != Cluster::Vertex)) {
    return false;
  }
  const Cluster& last = inner.back();
  const Cluster& first = clusters.front();
  const double start = last.x * std::cos(last.alpha - first.alpha) - last.y * std::sin(last.alpha - first.alpha);
  const int nSteps = std::max(1, int(std::ceil((first.x - start) / GapStep)));
  for (int step = 0; step < nSteps; ++step) {
    Cluster point;
    point.type = Cluster::Material;
    point.sector = first.sector;
    point.row = -1;
    point.alpha = first.alpha;
    point.x = start + (step + 0.5) * (first.x - start) / nSteps;
    inner.push_back(point);
  }
  clusters.insert(clusters.begin(), inner.begin(), inner.end());
  return true;
}

/// edge tree: per cluster what the fine pass did with it (the status codes of the edge tree), its best position and unbiased residuals
struct EdgeRecord {
  int status = 7; ///< not in the fit's last pass
  double bestPadY = std::numeric_limits<double>::quiet_NaN();
  double residualY = std::numeric_limits<double>::quiet_NaN();
  double residualZ = std::numeric_limits<double>::quiet_NaN();
  double trackSigmaY = std::numeric_limits<double>::quiet_NaN(); ///< the track's error at the cluster without the cluster
  double tgSlpFit = std::numeric_limits<double>::quiet_NaN();    ///< dy/dx of the fitted track at the cluster (the voxel model's slope)
  double edgeCorr = 0.;                                          ///< bestEdgeBias correction added to the summed residual [cm]
  double predPadY = std::numeric_limits<double>::quiet_NaN();    ///< the unbiased track position (fit without the cluster) on the pad plane
  double edgeShift = 0.;                                         ///< edgeBiasInFit: the correction of the cluster in the last fit pass [cm]
  int binY2X = -1;
};

/// test injectEdge: a known distortion in y near the pad plane's edge, outward-signed (side = sign of the pad-plane y), growing linearly
/// with the drift length (half at the readout, full at the central electrode): A exp(-d / lambda) + B max(0, (|u| - u0) / (1 - u0))^2,
/// d = distance from the edge in pads, u = y / (x tan(10 deg)); evaluated at the cluster's measured pad-plane position [cm]
double injectEdgeY(const std::array<double, 4>& spec, const RowGeometry& geometry, int row, double padY, double x, double z)
{
  const double side = padY < 0. ? -1. : 1.;
  const double d = (geometry.padPlaneEdge[row] - std::abs(padY)) / geometry.padWidth[row];
  const double u = std::abs(padY) / (x * std::tan(10. * M_PI / 180.));
  const double ramp = std::max(0., (u - spec[3]) / (1. - spec[3]));
  const double drift = std::max(0., std::min(1., o2::tpc::cluster_bias::driftLength(z) / 250.));
  return side * (0.5 + 0.5 * drift) * (spec[0] * std::exp(-std::max(0., d) / spec[1]) + spec[2] * ramp * ramp);
}

/// edge tree: one entry per track with its TPC clusters within edgeTreePads pads of the pad plane's edge (measured, best or true position)
void writeEdgeTree(const TFTask& task, size_t trackIndex, const FitResult& fit, const std::vector<Cluster>& clusters, const std::vector<EdgeRecord>& records,
                   int truthState, bool sweepOK, const FitContext& context, std::array<long, NCounters>& counters)
{
  std::vector<int> row;
  std::vector<int> stack;
  std::vector<int> sector;
  std::vector<int> flags;
  std::vector<int> excluded;
  std::vector<int> status;
  std::vector<int> binY2X;
  std::vector<float> x;
  std::vector<float> padY0;
  std::vector<float> padY;
  std::vector<float> bestPadY;
  std::vector<float> yTrue;
  std::vector<float> z;
  std::vector<float> tgSlp;
  std::vector<float> tgSlpFit;
  std::vector<float> edgeCorr;
  std::vector<float> edgeShift;
  std::vector<float> predPadY;
  std::vector<float> dPred;
  std::vector<float> residualY;
  std::vector<float> residualZ;
  std::vector<float> sigmaY;
  std::vector<float> trackSigmaY;
  std::vector<float> dMeas;
  std::vector<float> dBest;
  std::vector<float> dTrue;
  std::vector<float> mult;
  const auto& trackRef = task.trackRefs[trackIndex];
  std::vector<float> multStack(4, 0.f);
  for (int iStack = 0; iStack < 4; ++iStack) {
    multStack[iStack] = trackRef.getMultStackPacked(iStack) > 0 ? trackRef.getMultStack(iStack) : 0.f;
  }
  const auto& geometry = *context.geometry;
  for (size_t index = 0; index < clusters.size(); ++index) {
    const auto& cluster = clusters[index];
    if (cluster.type != Cluster::TPC) {
      continue;
    }
    const auto& record = records[index];
    const double width = geometry.padWidth[cluster.row];
    const double edge = geometry.padPlaneEdge[cluster.row];
    const double side = cluster.padY0 < 0. ? -1. : 1.;
    const double distMeas = (edge - std::abs(cluster.padY0)) / width;
    const double distBest = (edge - side * record.bestPadY) / width; // NaN without a best position
    const double distTrue = (edge - side * cluster.yTrue) / width;   // NaN without the truth
    if (!(distMeas < context.edgeTreePads) && !(distBest < context.edgeTreePads) && !(distTrue < context.edgeTreePads)) {
      continue;
    }
    row.push_back(cluster.row);
    const int clusterStack = cluster.row < 63 ? 0 : (cluster.row < 97 ? 1 : (cluster.row < 127 ? 2 : 3));
    stack.push_back(clusterStack);
    mult.push_back(multStack[clusterStack]);
    sector.push_back(cluster.sector);
    flags.push_back(cluster.flags);
    excluded.push_back(cluster.excluded);
    status.push_back(record.status);
    binY2X.push_back(record.binY2X);
    x.push_back(cluster.xNominal);
    padY0.push_back(cluster.padY0);
    padY.push_back(cluster.padY);
    bestPadY.push_back(record.bestPadY);
    yTrue.push_back(cluster.yTrue);
    z.push_back(cluster.z0);
    tgSlp.push_back(cluster.tgSlpValid ? cluster.tgSlp : std::numeric_limits<double>::quiet_NaN());
    tgSlpFit.push_back(record.tgSlpFit);
    edgeCorr.push_back(record.edgeCorr);
    edgeShift.push_back(record.edgeShift);
    predPadY.push_back(record.predPadY);
    dPred.push_back((edge - side * record.predPadY) / width); // NaN without a residual
    residualY.push_back(record.residualY);
    residualZ.push_back(record.residualZ);
    sigmaY.push_back(cluster.sigmaY);
    trackSigmaY.push_back(record.trackSigmaY);
    dMeas.push_back(distMeas);
    dBest.push_back(distBest);
    dTrue.push_back(distTrue);
  }
  if (row.empty()) {
    return;
  }
  const auto& info = *task.info;
  int file = info.file;
  int entry = static_cast<int>(info.entry);
  int track = static_cast<int>(trackIndex);
  int source = trackRef.sourceId;
  float ctpLumi = info.ctpLumi;
  float idc = info.hasIDC ? 0.5f * (info.idcA + info.idcC) : -1.f;
  float lumiScale = info.lumiScale;
  const auto& first = fit.reference.front();
  float qOverPt = fit.qOverPt;
  float p = first.getP();
  float tgl = first.getTgl();
  int passes = fit.passes;
  int mc = truthState;
  int truthComplete = sweepOK;
  float pTrue = -1.f;
  float distTPCRef = -1.f;
  int pidTrue = -1;
  if (truthState > 0) {
    const auto& truthIn = task.tracksMC[trackIndex];
    pTrue = truthIn.parTPCIn.getP();
    distTPCRef = truthIn.distTPCRef;
    pidTrue = truthIn.parTPCIn.getPID().getID();
  }
  {
    std::lock_guard<std::mutex> lock(*context.edgeTreeMutex);
    (*context.edgeTree) << "edgeTree"
                        << "file=" << file << "entry=" << entry << "track=" << track << "source=" << source << "ctpLumi=" << ctpLumi << "idc=" << idc
                        << "lumiScale=" << lumiScale << "multStack=" << multStack << "qOverPt=" << qOverPt << "p=" << p << "tgl=" << tgl
                        << "passes=" << passes << "mc=" << mc << "truthComplete=" << truthComplete << "pTrue=" << pTrue << "distTPCRef=" << distTPCRef
                        << "pidTrue=" << pidTrue << "row=" << row << "stack=" << stack << "mult=" << mult << "sector=" << sector << "flags=" << flags << "excluded=" << excluded
                        << "status=" << status << "binY2X=" << binY2X << "x=" << x << "padY0=" << padY0 << "padY=" << padY << "bestPadY=" << bestPadY
                        << "yTrue=" << yTrue << "z=" << z << "tgSlp=" << tgSlp << "tgSlpFit=" << tgSlpFit << "edgeCorr=" << edgeCorr << "edgeShift=" << edgeShift << "predPadY=" << predPadY << "dPred=" << dPred << "residualY=" << residualY << "residualZ=" << residualZ
                        << "sigmaY=" << sigmaY << "trackSigmaY=" << trackSigmaY << "dMeas=" << dMeas << "dBest=" << dBest << "dTrue=" << dTrue << "\n";
  }
  ++counters[EdgeTreeTracks];
  counters[EdgeTreeClusters] += row.size();
  counters[EdgeTreeTruth] += truthState == 1;
  counters[EdgeTreeSweepFailed] += truthState == 1 && !sweepOK;
}

/// one cluster into the sums of EdgeQA: padY = the pad-plane position of the edge cut, residual = unbiased c - p [cm], weight = the map's, slope = dy/dx of the reference, mult = occupancy of the cluster's stack
void fillEdgeQA(EdgeQA& qa, const Cluster& cluster, const FitContext& context, double padY, double residual, double weight, double slope, double mult)
{
  const double width = context.geometry->padWidth[cluster.row];
  const double planeEdge = context.geometry->padPlaneEdge[cluster.row];
  const double side = cluster.padY0 < 0. ? -1. : 1.;
  const double dEdge = (planeEdge - side * padY) / width;
  const double dCentre = std::abs(padY) / width;
  const double distMax = EdgeQA::NDist * EdgeQA::DistStep;
  const bool atEdge = dEdge >= 0. && dEdge < distMax;
  const bool atCentre = dCentre < distMax;
  if (!atEdge && !atCentre) {
    return;
  }
  const double padMeas = (planeEdge - std::abs(cluster.padY0)) / width - 0.5;
  const int cls = o2::tpc::cluster_bias::classOfFlags(cluster.flags, std::abs(padMeas - std::round(padMeas)) < 0.25 / 64.);
  const double driftLength = o2::tpc::cluster_bias::driftLength(cluster.z0);
  double bias = 0.;
  if (context.bestEdgeBias && !context.edgeFit.table && dEdge >= context.skipEdgePads) {
    bias = context.bestEdgeBias->inwardBias(context.bestEdgeBias->unitOfRow(cluster.row), cls, driftLength, std::abs(slope), dEdge, context.bestEdgeBias->hasOccupancy() ? mult : -1.);
  }
  const int group = cluster.row < 63 ? 0 : cluster.row < 97 ? 1 : cluster.row < 127 ? 2 : cluster.row < 146 ? 3 : 4;
  const int drift = std::max(0, std::min(EdgeQA::NDrift - 1, int(driftLength / 50.)));
  const int multGroup = mult < 30e3 ? 0 : mult < 60e3 ? 1 : mult < 100e3 ? 2 : 3;
  if (atEdge) {
    const int dist = int(dEdge / EdgeQA::DistStep);
    EdgeQA::fill(&qa.edgeSector[EdgeQA::sectorCell(cluster.sector, side < 0. ? 0 : 1, group, drift, dist)], weight, side * 1e4 * residual, side * slope, 1e4 * bias);
    EdgeQA::fill(&qa.edgeClass[EdgeQA::classCell(group, cls, multGroup, drift, dist)], weight, side * 1e4 * residual, side * slope, 1e4 * bias);
    qa.edgeClassMult[EdgeQA::classCell(group, cls, multGroup, drift, dist) / EdgeQA::NStat] += mult;
  }
  if (atCentre) {
    const double away = padY < 0. ? -1. : 1.;
    const int dist = int(dCentre / EdgeQA::DistStep);
    EdgeQA::fill(&qa.centreSector[EdgeQA::sectorCell(cluster.sector, padY < 0. ? 0 : 1, group, drift, dist)], weight, away * 1e4 * residual, away * slope, away * side * 1e4 * bias);
    EdgeQA::fill(&qa.centreClass[EdgeQA::classCell(group, cls, multGroup, drift, dist)], weight, away * 1e4 * residual, away * slope, away * side * 1e4 * bias);
  }
}

/// fit one track of a TF and append the contributions of its clusters
/// FINE_TRACK_DUMP (11-26): one fitted track (every n-th by its index in the TF) for track by track comparisons of fit variants
struct TrackDumpRecord {
  int file = 0;
  long entry = 0;    ///< TF entry in the file
  int track = 0;     ///< index in the TF
  int passes = 0;
  int nActive = 0;   ///< points in the last pass's fit
  int nOutliers = 0; ///< of the last pass
  float chi2 = 0.f;
  int ndf = 0;
  float q2pt = 0.f;                    ///< fitted, at the first point
  float first[5] = {};                 ///< x, y, z, snp, tgl at the first TPC point (fitted)
  float last[5] = {};                  ///< the same at the last point
};
std::mutex gTrackDumpMutex;
std::vector<TrackDumpRecord> gTrackDump;

void processTrack(const TFTask& task, size_t trackIndex, const FitContext& context, std::array<long, NCounters>& counters,
                  std::vector<Cluster>& clusters, std::vector<Contribution>& batch, EdgeQA* edgeQA)
{
  const auto& trackRef = task.trackRefs[trackIndex];
  const auto& itsTrack = task.tracks[trackIndex].par;
  if (!GID::includesSource(trackRef.sourceId, context.sources) || trackRef.filterFlag > 0 || std::abs(itsTrack.getQ2Pt()) < 1e-9 ||
      trackRef.idxFirstResidual + trackRef.nResiduals + (context.itsInFit ? trackRef.nExtDetResid : 0) > task.residuals.size()) {
    return;
  }
  // trackCuts (11-19): the track selection of collisionDcaSeries (ITS track pT, |tgl|, TPC clusters), to compare the two chains' tables
  if ((context.trackPtMin > 0. && 1. / std::abs(itsTrack.getQ2Pt()) < context.trackPtMin) ||
      (context.trackTglMax > 0. && std::abs(itsTrack.getTgl()) >= context.trackTglMax) ||
      (context.trackMinTPC > 0 && int(trackRef.nResiduals) < context.trackMinTPC)) {
    return;
  }
  // edge term (11-20): the boundaries' dipoles at this TF minus their window means
  std::array<float, EdgeTable::NBoundaries> edgeScales{};
  if (context.edgeTerm) {
    edgeScales = context.edgeTerm->scales(task.info->timeMS);
  }
  auto decodeResidual = [](short value) { return value * o2::tpc::param::MaxResid / 0x7fff; };
  // edge tree: a sampled track with a TPC cluster near the pad plane's edge (measured; one pad of margin for the best / true position)
  bool edgeTrack = false;
  if (context.edgeTree && trackIndex % context.edgeTreeEvery == 0) {
    for (unsigned int residualIndex = trackRef.idxFirstResidual; residualIndex < trackRef.idxFirstResidual + trackRef.nResiduals && !edgeTrack; ++residualIndex) {
      const auto& residual = task.residuals[residualIndex];
      if (residual.row >= NRows) {
        continue;
      }
      const double y = residual.y * o2::tpc::param::MaxY / 0x7fff + decodeResidual(residual.dy);
      edgeTrack = context.geometry->padPlaneEdge[residual.row] - std::abs(y) < (context.edgeTreePads + 1.) * context.geometry->padWidth[residual.row];
    }
  }
  // MC: the truth swept along the rows (edge tree only)
  int truthState = 0; // 0 no truth, 1 swept, 2 present but not usable
  TrackParD truth;
  if (edgeTrack && trackIndex < task.tracksMC.size()) {
    const auto& mc = task.tracksMC[trackIndex];
    if (mc.hasTPCIn() && !mc.isFakeITSTPC() && mc.label.isValid() && !mc.label.isFake() && mc.distTPCRef >= 0.f && mc.distTPCRef <= EdgeTreeMaxDistTPCRef) {
      const auto& in = mc.parTPCIn;
      truth = TrackParD(in.getX(), in.getAlpha(), {in.getY(), in.getZ(), in.getSnp(), in.getTgl(), in.getQ2Pt()}, in.getAbsCharge(), in.getPID());
      truthState = 1;
    } else {
      truthState = 2;
    }
  }
  bool sweepOK = truthState == 1;
  clusters.clear();
  int nFitClusters = 0;
  int nCentreOnly = 0; // clusters out of the fit only because of the centre zone (the centre riders' count)
  for (unsigned int residualIndex = trackRef.idxFirstResidual; residualIndex < trackRef.idxFirstResidual + trackRef.nResiduals; ++residualIndex) {
    const auto& residual = task.residuals[residualIndex];
    if (residual.rejected) {
      continue;
    }
    Cluster cluster;
    cluster.sector = residual.sec;
    cluster.row = residual.row;
    cluster.alpha = o2::math_utils::sector2Angle(cluster.sector % 18);
    if (!clusters.empty() && cluster.row <= clusters.back().row) {
      ++counters[OutOfRowOrder];
      continue;
    }
    cluster.x = residual.getX();
    cluster.y = residual.y * o2::tpc::param::MaxY / 0x7fff + decodeResidual(residual.dy);
    // the stored cluster y (track y + dy, ideal pad-plane coordinates) back on the ClusterNative grid of 1/64 pad: UnbinnedResid packed
    // y and dy into shorts by truncation towards zero (rounding since the O2 fix), which moves y + dy by up to 21 um depending on the
    // sign of dy; binned on sub-pad scales that splits the clusters of a grid point by the sign of dy. Exact while the packing error is
    // below half a grid step (>= 32 um). Before any correction (a corrected position is not on the grid)
    {
      const double padWidth = context.geometry->padWidth[cluster.row];
      const double padAtYZero = context.geometry->padAtYZero[cluster.row];
      const double pad = padAtYZero - cluster.y / padWidth;
      cluster.y = (padAtYZero - std::round(pad * 64.) / 64.) * padWidth;
    }
    cluster.z = residual.z * o2::tpc::param::MaxZ / 0x7fff + decodeResidual(residual.dz);
    if (context.driftNorm && task.info && task.info->refVD > 0.f) {
      const double s = cluster.sector < 18 ? 1. : -1.;
      const double drift = 250. - std::abs(cluster.z);
      cluster.z += s * ((1. - context.driftVD0 / task.info->refVD) * drift + context.driftVD0 * (context.driftT00 - task.info->refT0) -
                        context.driftSlope[cluster.sector < 18 ? 0 : 1] * drift);
    }
    cluster.flags = residual.channel;
    cluster.xNominal = cluster.x;
    cluster.padY0 = cluster.y;
    cluster.z0 = cluster.z;
    if (edgeTrack) {
      if (sweepOK) {
        sweepOK = rotateTo(truth, cluster.alpha) && o2::base::PropagatorD::Instance()->PropagateToXBxByBz(truth, cluster.x, 0.99, 2., MatCorrType::USEMatCorrLUT);
        if (sweepOK) {
          cluster.yTrue = truth.getY();
          if (context.truthClusters) {
            thread_local std::mt19937 generator{std::random_device{}()};
            thread_local std::normal_distribution<double> gauss;
            const double snp = truth.getSnp();
            double sigmaY = 0.;
            double sigmaZ = 0.;
            clusterErrors(cluster.row, cluster.z, snp / std::sqrt(std::max(1e-6, (1. - snp) * (1. + snp))), truth.getTgl(), sigmaY, sigmaZ);
            cluster.y = cluster.yTrue + sigmaY * gauss(generator);
            cluster.padY0 = cluster.y;
          }
          cluster.removed = context.geometry->padPlaneEdge[cluster.row] - std::abs(cluster.yTrue) < context.edgeRemovePads * context.geometry->padWidth[cluster.row];
        }
      }
    }
    // position-only cluster or saturated tgSlp: the reference's angle instead
    cluster.tgSlpValid = !residual.isPositionOnly() && !residual.isTgSlpClamped();
    cluster.tgSlp = residual.tgSlp * o2::tpc::param::MaxTgSlp / 0x7fff;
    // per-cluster correction of the cluster-position biases of the reconstruction (pad-phase S-curve, sector-edge truncation;
    // ClusterBiasCorrection.h) on the snapped position, before the edge cut and the binning
    if (context.clusterBias) {
      cluster.y += context.clusterBias->dy(cluster.row, cluster.y, o2::tpc::cluster_bias::driftLength(cluster.z),
                                           residual.isPositionOnly() ? 0. : cluster.tgSlp, residual.channel);
    }
    // per-cluster data S-shape (bulk) and pad table on the measured position (c' = c - S - T; z: c'_z = c_z - T_z)
    cluster.padTableDy = 0.;
    if (context.padTable || context.sShapeTable) {
      const double width = context.geometry->padWidth[cluster.row];
      const double padCoordinate = context.geometry->padAtYZero[cluster.row] - cluster.padY0 / width;
      const double driftLength = o2::tpc::cluster_bias::driftLength(cluster.z0);
      if (context.sShapeTable) {
        const double planeEdge = context.geometry->padPlaneEdge[cluster.row];
        if (cluster.row != 47 && (planeEdge - std::abs(cluster.padY0)) / width >= 5. && std::abs(cluster.padY0) / width >= 3.) {
          const double padMeas = (planeEdge - std::abs(cluster.padY0)) / width - 0.5;
          const int cls = o2::tpc::cluster_bias::classOfFlags(residual.channel, std::abs(padMeas - std::round(padMeas)) < 0.25 / 64.);
          cluster.padTableDy += context.sShapeTable->dy(cluster.row, cls, driftLength, cluster.tgSlpValid ? cluster.tgSlp : 0., padCoordinate - std::round(padCoordinate));
        }
      }
      if (context.padTable) {
        cluster.padTableDy += context.padTable->dy(cluster.sector, cluster.row, padCoordinate, driftLength);
        cluster.z -= context.padTable->dz(cluster.sector, cluster.row, padCoordinate, driftLength);
      }
      cluster.y -= cluster.padTableDy;
    }
    // (11-24) rowShiftFile: the readout row artifacts (GEM HV-segment gaps, spacer-cross arm) as a radial shift of the cluster: x -= dx(side, row);
    // xNominal (the voxel binning with measuredFrameBins, the edge / dead-pad geometry) stays the row's x
    if (!context.rowShiftX.empty()) {
      cluster.x -= context.rowShiftX[(cluster.sector < 18 ? 0 : 1) * NRows + cluster.row];
    }
    cluster.padY = cluster.y;
    // test injectEdge: the known edge distortion on top of the measured cluster (after padY, so that the edge cut, the table and the voxel stay
    // on the pad plane as in data: at convergence the track without the cluster maps back to the undistorted position); injectSumOnly: the
    // cluster is left as it is and the shift is summed instead of the residual (the truth of the same clusters and weights)
    if (context.injectEdgeOn) {
      cluster.injectedY = injectEdgeY(context.injectEdge, *context.geometry, cluster.row, cluster.padY, cluster.xNominal, cluster.z0);
      if (!context.injectSumOnly) {
        cluster.y += cluster.injectedY;
      }
    }
    if (context.baseCorrection) {
      float x = cluster.x;
      float y = cluster.y;
      float z = cluster.z;
      context.baseCorrection->apply(cluster.sector, cluster.row, task.info->lumiScale, x, y, z);
      cluster.x = x;
      cluster.y = y;
      cluster.z = z;
    }
    if (context.edgeTerm) {
      const double xBefore = cluster.x;
      const double yBefore = cluster.y;
      context.edgeTerm->apply(cluster.sector, cluster.row, cluster.xNominal, edgeScales, cluster.x, cluster.y, cluster.z);
      cluster.edgeTermDx = xBefore - cluster.x;
      cluster.edgeTermDy = yBefore - cluster.y;
    }
    if (context.fineMap) {
      const double measuredPosition[3] = {cluster.xNominal, cluster.padY, cluster.z0};
      context.fineMap->apply(cluster.sector, cluster.row, cluster.x, cluster.y, cluster.z, cluster.fineCorrection, context.measuredFrameBins ? measuredPosition : nullptr);
    }
    cluster.yUncorrected = cluster.y;
    // TPC cluster flags (ClusterNative split pad 0x1 / split time 0x2 / edge 0x4 / single 0x8, merger shared 0x10), stored by
    // TrackInterpolation in UnbinnedResid::channel
    cluster.flagged = context.clusterFlagMask != 0 && (residual.channel & context.clusterFlagMask);
    if (context.edgeFit.pads > 0.) {
      cluster.excluded = cluster.flagged || (isExcludedRow(cluster.row) && !(context.lastRowsInFit && cluster.row >= NRows - EdgeRows));
      const bool removedEdgeOrDead = context.geometry->padPlaneEdge[cluster.row] - std::abs(cluster.padY) < (context.edgeFit.pads + 1.) * context.geometry->padWidth[cluster.row] ||
                                     context.deadPads.near(cluster.sector, cluster.row, cluster.padY, 1.);
      const bool removedCentre = context.edgeFit.inCentre(cluster.row, cluster.padY, context.geometry->padWidth[cluster.row], 1.);
      cluster.removed = removedEdgeOrDead || removedCentre;
      nCentreOnly += !cluster.excluded && !removedEdgeOrDead && removedCentre;
    } else {
      cluster.excluded = cluster.flagged || isExcludedFromFit(cluster.row, context.edgeWeightByTruth && std::isfinite(cluster.yTrue) ? cluster.yTrue : cluster.padY, *context.geometry);
    }
    // (12-09) FINE_EDGE_SERIES_OUT: the hot-spot rows out of the fit (measured |u| >= the threshold), decided once
    if (context.edgeSeries && cluster.row >= 0 && cluster.row < NRows && context.edgeSeries->outRows[cluster.row]) {
      cluster.spotOut = std::abs(cluster.padY) >= context.edgeSeries->outUMin * cluster.xNominal * std::tan(10. * M_PI / 180.);
    }
    nFitClusters += !cluster.excluded && !cluster.removed && !cluster.spotOut;
    clusters.push_back(cluster);
  }
  if (nFitClusters < MinFitClusters || clusters.empty()) {
    if (nFitClusters < MinFitClusters && nFitClusters + nCentreOnly >= MinFitClusters) { // a centre rider: lost only through the centre zone
      ++counters[CentreRiders];
      counters[CentreRiderClusters] += clusters.size();
    }
    return;
  }
  if (edgeTrack && !sweepOK && (context.truthClusters || context.edgeRemovePads > 0. || context.edgeWeightByTruth)) {
    return; // the tests need the truth at every cluster
  }
  ++counters[Selected];
  if (context.itsInFit && !addInnerPoints(task, trackRef, context.itsInFit, clusters)) {
    ++counters[NoInnerPoints];
    return;
  }
  // the seed: the ITS track's outer parameters at the first point
  TrackParD seed(itsTrack.getX(), itsTrack.getAlpha(), {itsTrack.getY(), itsTrack.getZ(), itsTrack.getSnp(), itsTrack.getTgl(), itsTrack.getQ2Pt()},
                 itsTrack.getAbsCharge(), itsTrack.getPID());
  FitResult fit;
  if (!rotateTo(seed, clusters.front().alpha) ||
      !propagateReference(seed, clusters.front().x, 0.999) ||
      !fitTrack(clusters, seed, fit, context.edgeFit.table || context.edgeFit.centre || context.edgeFit.pads > 0. ? &context.edgeFit : nullptr)) {
    ++counters[FitFailed];
    return;
  }
  ++counters[Fitted];
  if (context.kinkQA) {
    thread_local long nKinkQA = 0;
    if (++nKinkQA % context.kinkQAEvery == 0) {
      writeKinkQA(fit, clusters, context, counters);
    }
  }
  counters[FitPasses] += fit.passes;
  counters[AtMaxPasses] += fit.passes >= MaxFitPasses;
  if (gTrackDumpEvery > 0 && trackIndex % gTrackDumpEvery == 0) {
    TrackDumpRecord record;
    record.file = task.info->file;
    record.entry = task.info->entry;
    record.track = int(trackIndex);
    record.passes = fit.passes;
    record.nActive = int(fit.active.size());
    record.nOutliers = int(std::count(fit.outlier.begin(), fit.outlier.end(), char(1)));
    record.chi2 = float(fit.chi2);
    record.ndf = fit.ndf;
    record.q2pt = float(fit.qOverPt);
    // the fitted state at a point: its reference + GBL's correction there
    auto fitted = [&](size_t point, float* out) {
      Eigen::VectorXd correction;
      Eigen::MatrixXd covariance;
      if (point >= fit.reference.size() || fit.trajectory->getResults(int(point + 1), correction, covariance) != 0) {
        return;
      }
      auto parameters = toGbl(fit.reference[point]);
      for (int parameter = 0; parameter < 5; ++parameter) {
        parameters[parameter] += correction(parameter);
      }
      const auto state = fromGbl(parameters, fit.reference[point].getAlpha(), fit.reference[point].getX(), fit.reference[point]);
      out[0] = float(state.getX());
      out[1] = float(state.getY());
      out[2] = float(state.getZ());
      out[3] = float(state.getSnp());
      out[4] = float(state.getTgl());
    };
    size_t firstTPC = 0;
    while (firstTPC < fit.active.size() && clusters[fit.active[firstTPC]].type != Cluster::TPC) {
      ++firstTPC;
    }
    fitted(firstTPC, record.first);
    fitted(fit.active.size() - 1, record.last);
    std::lock_guard<std::mutex> lock(gTrackDumpMutex);
    gTrackDump.push_back(record);
  }
  const int charge = fit.qOverPt > 0. ? 1 : 0;
  Eigen::VectorXd residuals(2);
  Eigen::VectorXd measurementErrors(2);
  Eigen::VectorXd residualErrors(2);
  Eigen::VectorXd downWeights(2);
  Eigen::VectorXd corrections;
  Eigen::MatrixXd covariance;
  // edge tree: per cluster what the fine pass did with it, its best position and unbiased residuals
  std::vector<EdgeRecord> edgeRecords(edgeTrack ? clusters.size() : 0);
  auto mark = [&](size_t point, int status) {
    if (edgeTrack) {
      edgeRecords[fit.active[point]].status = status;
    }
  };
  // (12-09) FINE_EDGE_SERIES: this track's entries (cell, r [cm]), added to the step of its TF after the loop
  std::vector<std::pair<int, double>> seriesEntries;
  const bool series = context.edgeSeries && task.info->orbit > 0;
  for (size_t point = 0; point < fit.active.size(); ++point) {
    const auto& cluster = clusters[fit.active[point]];
    if (cluster.type != Cluster::TPC) {
      continue;
    }
    if (series) {
      const auto& es = *context.edgeSeries;
      const int group = cluster.row < NRows ? es.groupOfRow[cluster.row] : -1;
      const double snpRef = fit.reference[point].getSnp();
      const double tgSlpRef = snpRef / std::sqrt(std::max(1e-6, (1. - snpRef) * (1. + snpRef)));
      unsigned int numDataES = 0;
      if (group >= 0 && std::abs(tgSlpRef) < 0.5 && !(cluster.flags & es.flagMask) &&
          fit.trajectory->getMeasResults(point + 1, numDataES, residuals, measurementErrors, residualErrors, downWeights) == 0 && numDataES >= 1) {
        const double fitError2 = measurementErrors(0) * measurementErrors(0);
        const double residualError2 = residualErrors(0) * residualErrors(0);
        if (residualError2 > 1e-4 * fitError2) {
          const double unbiasedY = residuals(0) * fitError2 / residualError2;
          const double predPadYES = cluster.padY + (cluster.y - unbiasedY) - cluster.yUncorrected;
          const double u = predPadYES / (cluster.xNominal * std::tan(10. * M_PI / 180.));
          const double r = unbiasedY + cluster.edgeTermDy - tgSlpRef * cluster.edgeTermDx;
          if (std::abs(u) < EdgeSeriesSums::UMax && std::abs(r) < es.clip) {
            const int band = std::min(EdgeSeriesSums::NBand - 1, int(std::abs(u) / EdgeSeriesSums::BandWidth));
            seriesEntries.emplace_back(EdgeSeriesSums::cell(cluster.sector, u > 0. ? 1 : 0, band, group), r);
          }
        }
      }
    }
    if (fit.outlier[point]) {
      mark(point, 1);
      continue;
    }
    if (cluster.flagged) {
      ++counters[FlaggedResiduals];
      mark(point, 2);
      continue;
    }
    unsigned int numData = 0;
    fit.trajectory->getMeasResults(point + 1, numData, residuals, measurementErrors, residualErrors, downWeights);
    double unbiased[2] = {0., 0.};
    double weight[2] = {0., 0.};
    double bestPosition[2] = {cluster.y, cluster.z};
    bool valid = numData >= 2;
    for (int coordinate = 0; coordinate < 2 && valid; ++coordinate) {
      const double fitError2 = measurementErrors(coordinate) * measurementErrors(coordinate);
      const double residualError2 = residualErrors(coordinate) * residualErrors(coordinate);
      if (!(residualError2 > 1e-4 * fitError2)) {
        valid = false;
        break;
      }
      const double sigma = coordinate == 0 ? cluster.sigmaY : cluster.sigmaZ;
      const double withoutPoint = (fitError2 - residualError2) * fitError2 / residualError2;
      unbiased[coordinate] = residuals(coordinate) * fitError2 / residualError2;
      weight[coordinate] = 1. / (sigma * sigma + withoutPoint);
      bestPosition[coordinate] -= unbiased[coordinate] * sigma * sigma * weight[coordinate];
    }
    if (!valid) {
      ++counters[NoResidual];
      mark(point, 3);
      continue;
    }
    const double bestPadY = cluster.padY + bestPosition[0] - cluster.yUncorrected; // = - cluster.y without edgeBiasInFit
    const double predY = cluster.y - unbiased[0];                                  // the track without the cluster
    const double predPadY = cluster.padY + predY - cluster.yUncorrected;
    const double edgePadY = context.edgeByPred ? predPadY : bestPadY; // the position of the edge cut and the table
    if (edgeTrack) {
      auto& record = edgeRecords[fit.active[point]];
      record.bestPadY = bestPadY;
      record.residualY = unbiased[0];
      record.residualZ = unbiased[1];
      record.trackSigmaY = std::sqrt(std::max(0., 1. / weight[0] - cluster.sigmaY * cluster.sigmaY));
      record.predPadY = predPadY;
      record.edgeShift = cluster.edgeShift;
      // the slope of the voxel model (as below): the reference's, with fitSlopes the fitted track's
      double snpFit = fit.reference[point].getSnp();
      if (context.fitSlopes && fit.trajectory->getResults(-int(point + 1), corrections, covariance) == 0) {
        snpFit += corrections(1);
      }
      record.tgSlpFit = snpFit / std::sqrt(std::max(1e-6, (1. - snpFit) * (1. + snpFit)));
    }
    if (unbiased[0] * unbiased[0] * weight[0] > OutlierSigma * OutlierSigma || unbiased[1] * unbiased[1] * weight[1] > OutlierSigma * OutlierSigma) {
      ++counters[Outliers];
      mark(point, 4);
      continue;
    }
    if (edgeQA && std::abs(cluster.z0) < cluster.xNominal && !context.deadPads.near(cluster.sector, cluster.row, predPadY)) {
      const auto& trackRefQA = task.trackRefs[trackIndex];
      const int stackQA = o2::tpc::cluster_bias::stackOfRow(cluster.row);
      const double snpQA = fit.reference[point].getSnp();
      fillEdgeQA(*edgeQA, cluster, context, edgePadY, unbiased[0], weight[0], snpQA / std::sqrt(std::max(1e-6, (1. - snpQA) * (1. + snpQA))),
                 trackRefQA.getMultStackPacked(stackQA) > 0 ? trackRefQA.getMultStack(stackQA) : 0.);
    }
    if (edgeQA && !edgeQA->centreRow.empty() && !context.deadPads.near(cluster.sector, cluster.row, predPadY)) {
      // centreRowSums: the push by the track without the cluster, all |z/x| (see EdgeQA); with centreBiasInFit the residual before the
      // in-fit centre correction (the full push against a track that the corrected centre clusters no longer pull)
      const int dist = int(std::abs(predPadY) / context.geometry->padWidth[cluster.row] / EdgeQA::DistStep);
      if (dist < EdgeQA::NDist) {
        const double away = predPadY < 0. ? -1. : 1.;
        const double r = 1e4 * (unbiased[0] - cluster.centreShift);
        double* cell = &edgeQA->centreRow[EdgeQA::rowCell(cluster.sector, predPadY < 0. ? 0 : 1, cluster.row, dist)];
        cell[EdgeQA::RowN] += 1.;
        cell[EdgeQA::RowSR] += away * r;
        cell[EdgeQA::RowR2] += r * r;
        cell[EdgeQA::RowW] += weight[0];
        cell[EdgeQA::RowWSR] += weight[0] * away * r;
        cell[EdgeQA::RowWR2] += weight[0] * r * r;
      }
    }
    if (std::abs(edgePadY) > context.geometry->padPlaneEdge[cluster.row] - context.skipEdgePads * context.geometry->padWidth[cluster.row]) {
      ++counters[EdgePadResiduals];
      mark(point, 5);
      continue;
    }
    if (context.deadPads.near(cluster.sector, cluster.row, predPadY)) {
      ++counters[DeadPadResiduals];
      mark(point, 8);
      continue;
    }
    // the voxel: by default in the corrected frame; measuredFrameBins: on the pad plane, the correction of the cluster taken back from the position
    const double binX = context.measuredFrameBins ? cluster.xNominal : cluster.x;
    const double binY = context.measuredFrameBins ? edgePadY : (context.edgeByPred ? predY : bestPosition[0]);
    const double binZ = context.measuredFrameBins ? cluster.z0 + bestPosition[1] - cluster.z : bestPosition[1];
    const double y2x = binY / binX;
    const double z2x = binZ / binX;
    const int binY2X = std::abs(z2x) > context.maxZ2X ? -1 : context.binning->getY2XBinExact(y2x, cluster.row);
    const int binZ2X = context.binning->getZ2XBinExact(cluster.sector < 18 ? z2x : -z2x);
    if (edgeTrack) {
      edgeRecords[fit.active[point]].binY2X = binY2X;
    }
    if (binY2X < 0 || binY2X >= context.binning->getNY2XBins() || binZ2X < 0 || std::abs(z2x) > context.maxZ2X) {
      ++counters[OutsideGrid];
      mark(point, 6);
      continue;
    }
    // the slopes: the reference's, or the fitted track's arriving at the cluster: with the kinks fitted (the ITS in the fit), only these
    // are uncorrelated with the cluster's unbiased residual
    double snp = fit.reference[point].getSnp();
    double tgl = fit.reference[point].getTgl();
    if (context.fitSlopes && fit.trajectory->getResults(-int(point + 1), corrections, covariance) == 0) {
      snp += corrections(1);
      tgl += corrections(2);
    }
    const double cosPhi = std::sqrt(std::max(1e-6, (1. - snp) * (1. + snp)));
    Contribution contribution;
    contribution.voxel = size_t(cluster.sector) * context.voxelsPerSector + context.binning->getGlbVoxBin(cluster.row, binY2X, binZ2X);
    contribution.charge = charge;
    contribution.x = binX;
    contribution.y2x = y2x;
    contribution.z2x = z2x;
    contribution.slopeY = snp / cosPhi;
    contribution.residualY = unbiased[0];
    contribution.weightY = weight[0];
    contribution.slopeZ = tgl / cosPhi;
    contribution.residualZ = unbiased[1];
    if (context.addBackFineMap) {
      // the residual of the uncorrected cluster: (dX, dY, dZ) = fine correction + what is left (r_y = dY - t dX, r_z = dZ - c dX)
      const double* correction = cluster.fineCorrection;
      contribution.residualY += correction[1] - contribution.slopeY * correction[0];
      contribution.residualZ += correction[2] - contribution.slopeZ * correction[0];
    }
    if (context.bestEdgeBias && !context.edgeFit.table) {
      // the edge part of the cluster bias at the table's conditioning variable (best position; edgeByPred: the track without the cluster), the voxel model's slope
      const double width = context.geometry->padWidth[cluster.row];
      const double side = cluster.padY0 < 0. ? -1. : 1.;
      const double dEdge = (context.geometry->padPlaneEdge[cluster.row] - side * edgePadY) / width;
      const double padMeas = (context.geometry->padPlaneEdge[cluster.row] - std::abs(cluster.padY0)) / width - 0.5;
      const int cls = o2::tpc::cluster_bias::classOfFlags(cluster.flags, std::abs(padMeas - std::round(padMeas)) < 0.25 / 64.);
      const auto& trackRefOcc = task.trackRefs[trackIndex];
      const int occStack = o2::tpc::cluster_bias::stackOfRow(cluster.row);
      const double occupancy = context.bestEdgeBias->hasOccupancy() ? (trackRefOcc.getMultStackPacked(occStack) > 0 ? trackRefOcc.getMultStack(occStack) : 0.) : -1.;
      const double bias = context.bestEdgeBias->inwardBias(context.bestEdgeBias->unitOfRow(cluster.row), cls, o2::tpc::cluster_bias::driftLength(cluster.z0),
                                                           std::abs(contribution.slopeY), dEdge, occupancy);
      contribution.residualY += side * bias;
      contribution.tableAddedY = 1e4 * side * bias;
      counters[EdgeBiasCorrected] += bias != 0.;
      if (edgeTrack) {
        edgeRecords[fit.active[point]].edgeCorr = side * bias;
      }
    }
    if (context.edgeFit.centre) {
      // centreBiasInFit: the residual already holds the table's correction (applied to the cluster in the fit)
      contribution.tableAddedY += 1e4 * cluster.centreShift;
    } else if (context.centreBias) {
      // the spacer-cross truncation: a shift away from the sector centre line, by the track without the cluster and the cluster class
      const double width = context.geometry->padWidth[cluster.row];
      const double sideC = predPadY < 0. ? -1. : 1.;
      const double padMeas = (context.geometry->padPlaneEdge[cluster.row] - std::abs(cluster.padY0)) / width - 0.5;
      const int cls = o2::tpc::cluster_bias::classOfFlags(cluster.flags, std::abs(padMeas - std::round(padMeas)) < 0.25 / 64.);
      const double shift = context.centreBias->at(cluster.sector, predPadY < 0. ? 0 : 1, cluster.row, cls, std::abs(predPadY) / width);
      contribution.residualY -= sideC * shift;
      contribution.tableAddedY -= 1e4 * sideC * shift;
    }
    contribution.weightZ = weight[1];
    if (context.padSums) {
      // the pad of the measured position (pad centres at integers), the residual as summed but without a fineMapInput added back
      const double width = context.geometry->padWidth[cluster.row];
      const double padCoordinate = context.geometry->padAtYZero[cluster.row] - cluster.padY0 / width;
      const int pad = int(std::lround(padCoordinate));
      const double driftLength = o2::tpc::cluster_bias::driftLength(cluster.z0);
      double residual = contribution.residualY;
      if (context.addBackFineMap) {
        residual -= cluster.fineCorrection[1] - contribution.slopeY * cluster.fineCorrection[0];
      }
      contribution.padResidualY = 1e4 * residual;
      double residualZ = contribution.residualZ;
      if (context.addBackFineMap) {
        residualZ -= cluster.fineCorrection[2] - contribution.slopeZ * cluster.fineCorrection[0];
      }
      contribution.padResidualZ = 1e4 * residualZ;
      contribution.padTableY = 1e4 * cluster.padTableDy;
      if (pad >= 0 && pad < context.padSums->pads(cluster.row)) {
        const int drift = context.padSums->driftBin(driftLength);
        contribution.padCell = context.padSums->cell(cluster.sector, cluster.row, pad, drift, context.padSums->phaseBin(padCoordinate - pad), int(trackIndex & 1));
      }
      // the S-shape sums: bulk only (measured position >= 5 pads from the edge, >= 3 pads from y = 0), not row 47
      const double planeEdge = context.geometry->padPlaneEdge[cluster.row];
      if (context.sShapeSums && cluster.row != 47 && (planeEdge - std::abs(cluster.padY0)) / width >= 5. && std::abs(cluster.padY0) / width >= 3.) {
        const double padMeas = (planeEdge - std::abs(cluster.padY0)) / width - 0.5;
        const int cls = o2::tpc::cluster_bias::classOfFlags(cluster.flags, std::abs(padMeas - std::round(padMeas)) < 0.25 / 64.);
        const int group = cluster.row < 63 ? 0 : cluster.row < 97 ? 1 : cluster.row < 127 ? 2 : cluster.row < 146 ? 3 : 4;
        const int driftBin = std::max(0, std::min(SShapeSums::NDrift - 1, int(driftLength / SShapeSums::DriftStep)));
        const int slopeBin = SShapeSums::slopeBin(contribution.slopeY);
        const double padPred = context.geometry->padAtYZero[cluster.row] - predPadY / width;
        const double phases[2] = {padCoordinate - std::round(padCoordinate), padPred - std::round(padPred)};
        for (int frame = 0; frame < 2; ++frame) {
          const int phaseBin = std::max(0, std::min(SShapeSums::NPhase - 1, int((phases[frame] + 0.5) * SShapeSums::NPhase)));
          contribution.sShapeCell[frame] = SShapeSums::cell(group, std::max(0, std::min(SShapeSums::NClass - 1, cls)), driftBin, slopeBin, frame, phaseBin);
        }
      }
    }
    if (context.injectSumOnly) {
      contribution.residualY = cluster.injectedY;
      contribution.residualZ = 0.;
    }
    batch.push_back(contribution);
    ++counters[Residuals];
    counters[ResidualsExcluded] += cluster.excluded;
    mark(point, 0);
  }
  if (series && !seriesEntries.empty()) {
    context.edgeSeries->add(long((task.info->orbit - 1) / context.edgeSeries->stepOrbits), seriesEntries);
  }
  if (edgeTrack) {
    writeEdgeTree(task, trackIndex, fit, clusters, edgeRecords, truthState, sweepOK, context, counters);
  }
}

/// per selected TF: the time, CTPLumi orbit and luminosity, the IDC and the lumi scale applied
struct SelectedTFs {
  std::vector<long> timeMS;
  std::vector<uint32_t> orbits;
  std::vector<float> ctpLumi;
  std::vector<float> idcA;
  std::vector<float> idcC;
  std::vector<float> lumiScale;
  std::vector<float> idc; ///< (A + C) / 2 of the TFs with IDC
};

/// voxResTree (DS = D; with the binning, the CTP / IDC means and medians in the user info), OrbitLumiInfo and optionally fineSums;
/// extraInfo: more user info
void writeOutput(const std::string& fileOutput, const TrackResiduals& binning, const std::string& y2xBinning, const std::string& z2xBinning, float maxZ2X,
                 const std::vector<std::array<ChargeSums, 2>>& sums, const std::vector<std::pair<std::string, std::string>>& extraInfo, long nTracks,
                 double minEntries, bool writeSums, int runNumber, double orbitResetMS, bool isPbPb, long firstTFTime, long lastTFTime, const SelectedTFs& selected, const EdgeQA* edgeQA,
                 const PadSums* padSums = nullptr, const SShapeSums* sShapeSums = nullptr, const std::vector<EdgeMoments>* edgeMoments = nullptr,
                 const EdgeTable* edgeTable = nullptr, const std::string& edgeTableFile = "", const std::string& edgeTermInfo = "")
{
  // CTP luminosity and IDC of the selected TFs, as staticMapCreatorCPM.C (PbPb: mean CTP luminosity x 2.414)
  double meanCTP = calculateMean(selected.ctpLumi) * (isPbPb ? 2.414 : 1.);
  float medianCTP = static_cast<float>(calculateMedian(selected.ctpLumi));
  float meanIDC = static_cast<float>(calculateMean(selected.idc));
  float medianIDC = static_cast<float>(calculateMedian(selected.idc));
  long meanTimeMS = static_cast<long>(calculateMean(selected.timeMS));
  long medianTimeMS = static_cast<long>(calculateMedian(selected.timeMS));

  // the trees are destroyed before the file (end of this scope)
  TFile output(fileOutput.c_str(), "recreate");
  TTree voxTree("voxResTree", "voxRes map results and statistics");
  voxTree.SetAlias("z2xBin", "bvox[0]");
  voxTree.SetAlias("y2xBin", "bvox[1]");
  voxTree.SetAlias("xBin", "bvox[2]");
  voxTree.SetAlias("z2xAV", "stat[0]");
  voxTree.SetAlias("y2xAV", "stat[1]");
  voxTree.SetAlias("xAV", "stat[2]");
  voxTree.SetAlias("fsector", "bsec+0.5+9.*(y2xAV)/pi");
  voxTree.SetAlias("phi", "(bsec%18+0.5+9.*(stat[1])/pi)/9*pi");
  voxTree.SetAlias("r", "stat[2]");
  voxTree.SetAlias("z", "z2xAV*xAV");
  voxTree.SetAlias("dX", "D[0]");
  voxTree.SetAlias("dY", "D[1]");
  voxTree.SetAlias("dZ", "D[2]");
  voxTree.SetAlias("dXS", "DS[0]");
  voxTree.SetAlias("dYS", "DS[1]");
  voxTree.SetAlias("dZS", "DS[2]");
  voxTree.SetAlias("dXE", "E[0]");
  voxTree.SetAlias("dYE", "E[1]");
  voxTree.SetAlias("dZE", "E[2]");
  voxTree.SetAlias("voxelIndex", Form("xBin + %i * (y2xBin + %i * z2xBin) + %i * bsec", binning.getNXBins(), binning.getNY2XBins(), binning.getNVoxelsPerSector()));
  voxTree.SetAlias("entries", "stat[3]");
  voxTree.SetAlias("fitOK", Form("(flags & %u) == %u", TrackResiduals::DistDone, TrackResiduals::DistDone));
  voxTree.SetAlias("dispOK", Form("(flags & %u) == %u", TrackResiduals::DispDone, TrackResiduals::DispDone));
  voxTree.SetAlias("smtOK", Form("(flags & %u) == %u", TrackResiduals::SmoothDone, TrackResiduals::SmoothDone));
  voxTree.SetAlias("masked", Form("(flags & %u) == %u", TrackResiduals::Masked, TrackResiduals::Masked));
  TrackResiduals::VoxRes result;
  TrackResiduals::VoxRes* resultPointer = &result;
  voxTree.Branch("voxRes", &resultPointer);
  auto* userInfo = voxTree.GetUserInfo();
  userInfo->Add(new TNamed("meanIDC", std::to_string(meanIDC).data()));
  userInfo->Add(new TNamed("meanCTP", std::to_string(meanCTP).data()));
  userInfo->Add(new TNamed("meanTimeMS", std::to_string(meanTimeMS).data()));
  userInfo->Add(new TNamed("medianIDC", std::to_string(medianIDC).data()));
  userInfo->Add(new TNamed("medianCTP", std::to_string(medianCTP).data()));
  userInfo->Add(new TNamed("medianTimeMS", std::to_string(medianTimeMS).data()));
  userInfo->Add(new TNamed("y2xBinning", y2xBinning.data()));
  userInfo->Add(new TNamed("z2xBinning", z2xBinning.data()));
  userInfo->Add(new TNamed("maxZ2X", std::to_string(maxZ2X).data()));
  userInfo->Add(new TNamed("y2xEdge", y2xEdgeDefinition(binning).data()));
  userInfo->Add(new TNamed("nTracks", std::to_string(nTracks).data()));
  userInfo->Add(new TNamed("nTracksProcessed", std::to_string(nTracks).data()));
  userInfo->Add(new TNamed("runNumber", std::to_string(runNumber).data()));
  userInfo->Add(new TNamed("firstTFTime", std::to_string(firstTFTime).data()));
  userInfo->Add(new TNamed("lastTFTime", std::to_string(lastTFTime).data()));
  for (const auto& [key, value] : extraInfo) {
    userInfo->Add(new TNamed(key.data(), value.data()));
  }
  if (!selected.timeMS.empty()) {
    const auto [minTimeMS, maxTimeMS] = std::minmax_element(selected.timeMS.begin(), selected.timeMS.end());
    userInfo->Add(new TNamed("minTimeMS", std::to_string(*minTimeMS).data()));
    userInfo->Add(new TNamed("maxTimeMS", std::to_string(*maxTimeMS).data()));
  }
  const int voxelsPerSector = binning.getNVoxelsPerSector();
  long nSolved = 0;
  // env FINE_SUMS_ONLY=1 (11-26, the chunks of a split stage 3): no per-voxel solve and no voxResTree (smoothVoxelMap.C solves the summed
  // chunks), only OrbitLumiInfo, fineSums and the QA histograms; the voxel loop + voxResTree were ~1/4 of a chunk job's output time
  const char* sumsOnlyEnv = gSystem->Getenv("FINE_SUMS_ONLY");
  const bool sumsOnly = sumsOnlyEnv && std::string(sumsOnlyEnv) == "1";
  if (sumsOnly && !writeSums) {
    LOGP(fatal, "FINE_SUMS_ONLY=1 needs writeSums");
  }
  for (int sector = 0; !sumsOnly && sector < NSectors; ++sector) {
    for (int binZ2X = 0; binZ2X < binning.getNZ2XBins(); ++binZ2X) {
      for (int binY2X = 0; binY2X < binning.getNY2XBins(); ++binY2X) {
        for (int binX = 0; binX < binning.getNXBins(); ++binX) {
          const size_t voxel = size_t(sector) * voxelsPerSector + binning.getGlbVoxBin(binX, binY2X, binZ2X);
          ChargeSums total = sums[voxel][0];
          total.add(sums[voxel][1]);
          result = TrackResiduals::VoxRes();
          float centreX = 0.f;
          float centreY2X = 0.f;
          float centreZ2X = 0.f;
          binning.getVoxelCoordinates(sector, binX, binY2X, binZ2X, centreX, centreY2X, centreZ2X);
          result.stat[TrackResiduals::VoxX] = total.entries > 0. ? total.x / total.entries : centreX;
          result.stat[TrackResiduals::VoxF] = total.entries > 0. ? total.y2x / total.entries : centreY2X;
          result.stat[TrackResiduals::VoxZ] = total.entries > 0. ? total.z2x / total.entries : centreZ2X;
          result.stat[TrackResiduals::VoxV] = total.entries;
          result.bvox[TrackResiduals::VoxZ] = binZ2X;
          result.bvox[TrackResiduals::VoxF] = binY2X;
          result.bvox[TrackResiduals::VoxX] = binX;
          result.bsec = sector;
          VoxelSolution solution;
          if (solveVoxel(total, minEntries, solution)) {
            ++nSolved;
            for (int coordinate = 0; coordinate < 3; ++coordinate) {
              result.D[coordinate] = solution.value[coordinate];
              result.DS[coordinate] = solution.value[coordinate];
              result.E[coordinate] = solution.error[coordinate];
            }
            result.EXYCorr = solution.correlationXY;
            result.dYSigMAD = solution.rmsY;
            result.dZSigLTM = solution.rmsZ;
            result.D[TrackResiduals::ResD] = solution.rmsY;
            result.DS[TrackResiduals::ResD] = solution.rmsY;
            result.flags = TrackResiduals::DistDone | TrackResiduals::DispDone;
          }
          voxTree.Fill();
        }
      }
    }
  }
  if (sumsOnly) {
    LOGP(info, "{}: FINE_SUMS_ONLY: no voxel solve, no voxResTree ({} voxels in fineSums)", fileOutput, sums.size());
  } else {
    voxTree.Write();
    LOGP(info, "{}: {} voxels, {} solved (min entries {}), not smoothed (DS = D)", fileOutput, sums.size(), nSolved, minEntries);
  }

  TTree orbitLumiTree("OrbitLumiInfo", "Orbit and Lumi Info");
  int64_t orbitResetTimeMS = orbitResetMS;
  std::vector<long> timeMSsel = selected.timeMS;
  std::vector<uint32_t> orbitsSel = selected.orbits;
  std::vector<float> idcScalerASel = selected.idcA;
  std::vector<float> idcScalerCSel = selected.idcC;
  std::vector<float> ctpLumiSel = selected.ctpLumi;
  std::vector<float> lumiScaleSel = selected.lumiScale;
  orbitLumiTree.Branch("orbitResetTimeMS", &orbitResetTimeMS);
  orbitLumiTree.Branch("timeMSsel", &timeMSsel);
  orbitLumiTree.Branch("orbitsSel", &orbitsSel);
  orbitLumiTree.Branch("idcScalerASel", &idcScalerASel);
  orbitLumiTree.Branch("idcScalerCSel", &idcScalerCSel);
  orbitLumiTree.Branch("ctpLumiSel", &ctpLumiSel);
  orbitLumiTree.Branch("lumiScaleSel", &lumiScaleSel);
  orbitLumiTree.Branch("meanIDC", &meanIDC);
  orbitLumiTree.Branch("meanCTP", &meanCTP);
  orbitLumiTree.Branch("meanTimeMS", &meanTimeMS);
  orbitLumiTree.Branch("medianIDC", &medianIDC);
  orbitLumiTree.Branch("medianCTP", &medianCTP);
  orbitLumiTree.Branch("medianTimeMS", &medianTimeMS);
  orbitLumiTree.Fill();
  orbitLumiTree.Write();

  auto writeSumsTree = [&](const char* name, const char* title, const std::vector<std::array<ChargeSums, 2>>& treeSums) {
    TTree sumsTree(name, title);
    for (const char* key : {"y2xBinning", "z2xBinning", "maxZ2X", "nTracks", "y2xEdge"}) {
      sumsTree.GetUserInfo()->Add(userInfo->FindObject(key)->Clone());
    }
    int voxelIndex = 0;
    float entries[2] = {};
    float position[2][3] = {};
    float channelY[2][ChargeSums::NSums] = {};
    float channelZ[2][ChargeSums::NSums] = {};
    sumsTree.Branch("voxel", &voxelIndex);
    sumsTree.Branch("entries", entries, "entries[2]/F");
    sumsTree.Branch("position", position, "position[2][3]/F");
    sumsTree.Branch("y", channelY, "y[2][6]/F");
    sumsTree.Branch("z", channelZ, "z[2][6]/F");
    // (11-20) edge moments as staticMapCreatorCPM.C (both charges summed, float; idcDerivative.C edgeMoments reads them)
    const bool withEdge = edgeMoments && edgeTable && edgeMoments->size() == treeSums.size();
    float edgeYR[EdgeMoments::NReg][ChargeSums::NSums] = {};
    float edgeYRR[EdgeMoments::NPairs][ChargeSums::NSums] = {};
    float edgeZR[EdgeMoments::NReg][ChargeSums::NSums] = {};
    float edgeZRR[EdgeMoments::NPairs][ChargeSums::NSums] = {};
    if (withEdge) {
      sumsTree.Branch("yR", edgeYR, Form("yR[%d][%d]/F", EdgeMoments::NReg, ChargeSums::NSums));
      sumsTree.Branch("yRR", edgeYRR, Form("yRR[%d][%d]/F", EdgeMoments::NPairs, ChargeSums::NSums));
      sumsTree.Branch("zR", edgeZR, Form("zR[%d][%d]/F", EdgeMoments::NReg, ChargeSums::NSums));
      sumsTree.Branch("zRR", edgeZRR, Form("zRR[%d][%d]/F", EdgeMoments::NPairs, ChargeSums::NSums));
      sumsTree.GetUserInfo()->Add(new TNamed("edgeRegressors", "u = IDC of the side - mean; v_L, v_R = edge dipole (um) of the sector's boundary s-1|s, s|s+1 - mean; pairs (0,0) (0,1) (0,2) (1,1) (1,2) (2,2)"));
      sumsTree.GetUserInfo()->Add(new TNamed("edgeTable", edgeTableFile.data()));
      std::string means;
      for (int column = 0; column < EdgeTable::NColumns; ++column) {
        means += fmt::format("{}{:.4f}", column ? " " : "", edgeTable->mean[column]);
      }
      sumsTree.GetUserInfo()->Add(new TNamed("edgeTableMeans", means.data())); // IDC A, IDC C, v_0..v_35
      sumsTree.GetUserInfo()->Add(new TNamed("edgeTerm", edgeTermInfo.empty() ? "none" : edgeTermInfo.data()));
    }
    for (size_t voxel = 0; voxel < treeSums.size(); ++voxel) {
      if (treeSums[voxel][0].entries + treeSums[voxel][1].entries <= 0.) {
        continue;
      }
      voxelIndex = int(voxel);
      if (withEdge) {
        const auto& moments = (*edgeMoments)[voxel];
        for (int sum = 0; sum < ChargeSums::NSums; ++sum) {
          for (int k = 0; k < EdgeMoments::NReg; ++k) {
            edgeYR[k][sum] = float(moments.yR[k][sum]);
            edgeZR[k][sum] = float(moments.zR[k][sum]);
          }
          for (int pair = 0; pair < EdgeMoments::NPairs; ++pair) {
            edgeYRR[pair][sum] = float(moments.yRR[pair][sum]);
            edgeZRR[pair][sum] = float(moments.zRR[pair][sum]);
          }
        }
      }
      for (int charge = 0; charge < 2; ++charge) {
        const auto& chargeSums = treeSums[voxel][charge];
        entries[charge] = chargeSums.entries;
        position[charge][0] = chargeSums.x;
        position[charge][1] = chargeSums.y2x;
        position[charge][2] = chargeSums.z2x;
        for (int sum = 0; sum < ChargeSums::NSums; ++sum) {
          channelY[charge][sum] = chargeSums.y[sum];
          channelZ[charge][sum] = chargeSums.z[sum];
        }
      }
      sumsTree.Fill();
    }
    sumsTree.Write();
  };
  if (edgeQA) {
    output.cd();
    edgeQA->write();
  }
  if (padSums) {
    output.cd();
    padSums->write();
  }
  if (sShapeSums) {
    output.cd();
    sShapeSums->write();
  }
  if (writeSums) {
    writeSumsTree("fineSums", "per voxel and charge the sums of the unbiased TPC-only residuals", sums);
  }

  const std::filesystem::path outputPath(fileOutput);
  const std::string infoFile = (outputPath.parent_path().empty() ? std::filesystem::path(".") : outputPath.parent_path()) / (outputPath.stem().string() + ".txt");
  std::ofstream info(infoFile);
  info << "meanIDC: " << meanIDC << "\n";
  info << "meanCTP: " << meanCTP << "\n";
  info << "meanTimeMS: " << meanTimeMS << "\n";
  info << "medianIDC: " << medianIDC << "\n";
  info << "medianCTP: " << medianCTP << "\n";
  info << "medianTimeMS: " << medianTimeMS << "\n";
  LOGP(info, "meanIDC {}, medianIDC {}, meanCTP {}, medianCTP {}, meanTimeMS {}, medianTimeMS {}", meanIDC, medianIDC, meanCTP, medianCTP, meanTimeMS, medianTimeMS);
}

/// the per-TF readers of the open file (destroyed before the file)
struct InputFile {
  std::unique_ptr<TFile> file;
  std::unique_ptr<TTreeReader> residualReader;
  std::unique_ptr<TTreeReader> trackReader;
  std::unique_ptr<TTreeReaderValue<std::vector<o2::tpc::UnbinnedResid>>> residuals;
  std::unique_ptr<TTreeReaderValue<std::vector<o2::tpc::TrackDataCompact>>> trackRefs;
  std::unique_ptr<TTreeReaderValue<std::vector<o2::tpc::TrackData>>> tracks;
  std::unique_ptr<TTreeReaderValue<std::vector<o2::tpc::TrackDataMC>>> tracksMC; ///< edge tree with trkMC in the input

  void close()
  {
    tracksMC.reset();
    tracks.reset();
    trackRefs.reset();
    residuals.reset();
    trackReader.reset();
    residualReader.reset();
    file.reset();
  }

  /// externalDetectors: also what the ITS clusters and the vertex need; edgeTree: also the occupancy and the MC truth (if present)
  bool open(const std::string& fileName, bool externalDetectors, bool clusterFlags = false, bool edgeTree = false)
  {
    close();
    file.reset(TFile::Open(fileName.c_str()));
    if (!file || file->IsZombie()) {
      LOGP(warning, "Cannot open {}", fileName);
      return false;
    }
    const bool isAlien = fileName.rfind("alien://", 0) == 0;
    if (isAlien) {
      file->SetBufferSize(4000000);
    }
    residualReader = std::make_unique<TTreeReader>("unbinnedResid", file.get());
    trackReader = std::make_unique<TTreeReader>("trackData", file.get());
    if (!residualReader->GetTree() || !trackReader->GetTree()) {
      LOGP(warning, "No unbinnedResid / trackData in {}", fileName);
      return false;
    }
    // read only what the fit uses; a large TTreeCache against slow remote reads
    for (auto* tree : {residualReader->GetTree(), trackReader->GetTree()}) {
      tree->SetCacheSize(256LL * 1024 * 1024);
      tree->AddBranchToCache("*", true);
    }
    std::vector<const char*> unused{"detInfo*"};
    if (!edgeTree) {
      unused.push_back("trackInfo.multStack*");
    }
    if (!externalDetectors) {
      unused.push_back("trackInfo.nExtDetResid");
      if (!clusterFlags) {
        unused.push_back("res.channel"); // also the TPC cluster flags (clusterFlagMask)
      }
    }
    for (const char* branch : unused) {
      residualReader->GetTree()->SetBranchStatus(branch, 0);
    }
    for (const char* branch : {"trk.gid*", "trk.chi2TRD", "trk.deltaTOF", "trk.nTrkltsTRD", "trk.clAvailTOF", "trk.TRDTrkltSlope*", "trk.nExtDetResid",
                               "trk.clIdx.*", "trk.multStack*"}) {
      trackReader->GetTree()->SetBranchStatus(branch, 0);
    }
    residuals = std::make_unique<TTreeReaderValue<std::vector<o2::tpc::UnbinnedResid>>>(*residualReader, "res");
    trackRefs = std::make_unique<TTreeReaderValue<std::vector<o2::tpc::TrackDataCompact>>>(*residualReader, "trackInfo");
    tracks = std::make_unique<TTreeReaderValue<std::vector<o2::tpc::TrackData>>>(*trackReader, "trk");
    if (edgeTree && trackReader->GetTree()->GetBranch("trkMC")) {
      tracksMC = std::make_unique<TTreeReaderValue<std::vector<o2::tpc::TrackDataMC>>>(*trackReader, "trkMC");
    }
    return true;
  }

  /// the TF's data copied into task; false on a read error (a storage hiccup leaves the values unusable without an exception)
  bool read(long entry, TFTask& task)
  {
    if (residualReader->SetEntry(entry) != TTreeReader::kEntryValid || trackReader->SetEntry(entry) != TTreeReader::kEntryValid) {
      return false;
    }
    const auto readOK = [](ROOT::Internal::TTreeReaderValueBase& value) { return value.GetReadStatus() == ROOT::Internal::TTreeReaderValueBase::kReadSuccess; };
    task.trackRefs = **trackRefs;
    if (!readOK(*trackRefs)) {
      return false;
    }
    task.residuals = **residuals;
    if (!readOK(*residuals)) {
      return false;
    }
    task.tracks = **tracks;
    if (!readOK(*tracks)) {
      return false;
    }
    if (tracksMC) {
      task.tracksMC = **tracksMC;
      if (!readOK(*tracksMC) || task.tracksMC.size() != task.tracks.size()) {
        task.tracksMC.clear(); // the edge tree then without the truth for this TF
      }
    }
    return task.trackRefs.size() == task.tracks.size();
  }
};

/// one pass over the TFs (in the order given; a file is reopened when the next TF is in another one): this thread reads them, the fit
/// threads take chunks of their tracks, the residuals summed per voxel and charge in batches; the TFs read are appended to selected;
/// returns the tracks fitted
long runPass(const std::vector<const TFInfo*>& passTFs, const std::vector<std::string>& files, const FitContext& context, int nThreads,
             std::vector<std::array<ChargeSums, 2>>& sums, SelectedTFs& selected, const std::string& label, EdgeQA* edgeQA)
{
  std::mutex sumsMutex;
  std::array<std::atomic<long>, NCounters> counters{};
  TFQueue queue;
  auto worker = [&]() {
    if (gG4Eloss) {
      G4Eloss::registerThread();
    }
    std::vector<Contribution> batch;
    batch.reserve(SumsBatchSize);
    std::vector<Cluster> clusters;
    std::array<long, NCounters> localCounters{};
    std::unique_ptr<EdgeQA> localQA(edgeQA ? new EdgeQA(!edgeQA->centreRow.empty()) : nullptr);
    auto flush = [&]() {
      std::lock_guard<std::mutex> lock(sumsMutex);
      for (const auto& contribution : batch) {
        sums[contribution.voxel][contribution.charge].add(contribution);
        if (context.edgeMoments) {
          auto& moments = (*context.edgeMoments)[contribution.voxel];
          EdgeMoments::fill(moments.yR, moments.yRR, contribution.slopeY, contribution.residualY, contribution.weightY, contribution.edgeR);
          EdgeMoments::fill(moments.zR, moments.zRR, contribution.slopeZ, contribution.residualZ, contribution.weightZ, contribution.edgeR);
        }
        if (context.padSums && contribution.padCell >= 0) {
          context.padSums->add(contribution.padCell, contribution.weightY, contribution.padResidualY, contribution.weightZ, contribution.padResidualZ);
        }
        for (int frame = 0; frame < 2 && context.sShapeSums; ++frame) {
          if (contribution.sShapeCell[frame] >= 0) {
            context.sShapeSums->add(contribution.sShapeCell[frame], contribution.weightY, contribution.padResidualY, contribution.padResidualY - contribution.tableAddedY,
                                    contribution.padResidualY + contribution.padTableY);
          }
        }
      }
      batch.clear();
    };
    std::shared_ptr<TFTask> task;
    size_t firstTrack = 0;
    size_t lastTrack = 0;
    while (queue.next(task, firstTrack, lastTrack)) {
      // edge moments (11-20): the TF's regressors, centred on the table (u = IDC of the side, v_L, v_R per sector)
      const auto* edgeRow = context.edgeMoments && context.edgeTable ? context.edgeTable->lookup(long(task->info->timeMS)) : nullptr;
      for (size_t track = firstTrack; track < lastTrack; ++track) {
        const size_t firstNew = batch.size();
        processTrack(*task, track, context, localCounters, clusters, batch, localQA.get());
        for (size_t i = firstNew; edgeRow && i < batch.size(); ++i) {
          const int sector = int(batch[i].voxel / size_t(context.voxelsPerSector));
          auto value = [&](int column) {
            const float v = (*edgeRow)[column];
            return std::isfinite(v) ? v : 0.f;
          };
          batch[i].edgeR = {value(sector < 18 ? 0 : 1), value(2 + EdgeTable::boundaryLow(sector)), value(2 + EdgeTable::boundaryHigh(sector))};
        }
        if (batch.size() >= SumsBatchSize) {
          flush();
        }
      }
      task.reset();
      for (int counter = 0; counter < NCounters; ++counter) {
        counters[counter] += localCounters[counter];
        localCounters[counter] = 0;
      }
    }
    flush();
    if (localQA) {
      std::lock_guard<std::mutex> lock(sumsMutex);
      edgeQA->add(*localQA);
    }
  };
  std::vector<std::thread> threads;
  for (int thread = 0; thread < nThreads; ++thread) {
    threads.emplace_back(worker);
  }

  long nTFs = 0;
  long nTFsReadError = 0;
  InputFile input;
  int openFile = -1;
  bool fileOpen = false;
  for (const TFInfo* tf : passTFs) {
    if (tf->file != openFile) {
      openFile = tf->file;
      LOGP(info, "Reading {}", files[tf->file]);
      fileOpen = input.open(files[tf->file], context.itsInFit > 0,
                            context.clusterFlagMask != 0 || context.clusterBias != nullptr || context.edgeTree != nullptr || context.bestEdgeBias != nullptr || context.edgeQA ||
                              context.edgeSeries != nullptr,
                            context.edgeTree != nullptr || (context.bestEdgeBias != nullptr && context.bestEdgeBias->hasOccupancy()) || context.edgeQA);
    }
    auto task = std::make_shared<TFTask>();
    task->info = tf;
    if (!fileOpen || !input.read(tf->entry, *task)) {
      if (fileOpen) {
        LOGP(warning, "Skipping entry {} of {}: read error", tf->entry, files[tf->file]);
      }
      ++nTFsReadError;
      continue;
    }
    queue.push(std::move(task));
    ++nTFs;
    selected.timeMS.push_back(static_cast<long>(tf->timeMS));
    selected.orbits.push_back(tf->orbit);
    selected.ctpLumi.push_back(tf->ctpLumi);
    selected.idcA.push_back(tf->idcA);
    selected.idcC.push_back(tf->idcC);
    selected.lumiScale.push_back(tf->lumiScale);
    if (tf->hasIDC) {
      selected.idc.push_back(0.5f * (tf->idcA + tf->idcC));
    }
    if (nTFs % 20 == 0) {
      LOGP(info, "TF {}{}: {} tracks selected, {} fitted, {} residuals, resident memory {:.2f} GB", nTFs, label, counters[Selected].load(),
           counters[Fitted].load(), counters[Residuals].load(), residentMemoryGB());
    }
  }
  queue.setDone();
  for (auto& thread : threads) {
    thread.join();
  }
  input.close();

  const long nFitted = counters[Fitted];
  LOGP(info,
       "fineMapCreatorGBL{}: TFs {} (read errors {}); tracks selected {}, fitted {} (failed {}); clusters out of row order {}; "
       "residuals {} (of de-weighted clusters {}), unbiased pull > {} {}, edge pads {}, dead pads {}, cluster flags 0x{:x} {}, outside the grid {}, without a residual {}; "
       "without the ITS clusters / vertex for the fit {}",
       label, nTFs, nTFsReadError, counters[Selected].load(), nFitted, counters[FitFailed].load(), counters[OutOfRowOrder].load(), counters[Residuals].load(),
       counters[ResidualsExcluded].load(), OutlierSigma, counters[Outliers].load(), counters[EdgePadResiduals].load(), counters[DeadPadResiduals].load(), context.clusterFlagMask,
       counters[FlaggedResiduals].load(), counters[OutsideGrid].load(),
       counters[NoResidual].load(), counters[NoInnerPoints].load());
  if (context.kinkQA) {
    LOGP(info, "fineMapCreatorGBL{}: kink QA entries {} (skipped while busy {})", label, counters[KinkQAWritten].load(), counters[KinkQASkipped].load());
  }
  if (context.edgeTree) {
    LOGP(info, "fineMapCreatorGBL{}: edge tree: {} tracks, {} clusters; MC truth swept for {} tracks (sweep failed {})", label, counters[EdgeTreeTracks].load(),
         counters[EdgeTreeClusters].load(), counters[EdgeTreeTruth].load(), counters[EdgeTreeSweepFailed].load());
  }
  if (context.bestEdgeBias) {
    LOGP(info, "fineMapCreatorGBL{}: best-position edge bias added to {} summed residuals", label, counters[EdgeBiasCorrected].load());
  }
  if (context.edgeFit.centrePads > 0.) {
    LOGP(info, "fineMapCreatorGBL{}: centre riders (fewer than {} fit clusters only because of the centre zone, not fitted, not summed): {} tracks, {} clusters",
         label, MinFitClusters, counters[CentreRiders].load(), counters[CentreRiderClusters].load());
  }
  LOGP(info, "fineMapCreatorGBL{}: fit passes per track {:.2f} ({:.1f} % at the maximum {}), resident memory {:.2f} GB", label,
       nFitted ? double(counters[FitPasses]) / nFitted : 0., nFitted ? 100. * counters[AtMaxPasses] / nFitted : 0., MaxFitPasses, residentMemoryGB());
  return nFitted;
}

} // namespace fine_map

void fineMapCreatorGBL(std::string fileInput = "files.txt",                                          // one residual file, or a .txt file with one file per line (local or alien://)
                       int runNumber = -1,                                                           // field, material LUT, orbit reset, beam type and TPC scalers from the CCDB
                       std::string fileOutput = "fineVoxRes.root",                                   //
                       std::string corrMap = "",                                                     // base correction: "" none, a TPCFastTransform file (local or alien://), "ccdb" (TPC/Calib/CorrectionMapV2 at mid-run) or "ccdb:<path>"
                       std::string corrMapDerivative = "",                                           // its derivative map, as corrMap ("ccdb": TPC/Calib/CorrectionMapDerivativeV2), scaled per TF with the IDC; "": the map as is
                       std::string fineMapInput = "",                                                // voxResTree of a previous pass, subtracted after the base correction
                       std::string trackSources = "ITS-TPC,ITS-TPC-TRD,ITS-TPC-TOF,ITS-TPC-TRD-TOF", //
                       std::string y2xBinning = "20",                                                // single number: uniform binning; otherwise bin boundaries
                       std::string z2xBinning = "28",                                                // single number: uniform binning; otherwise bin boundaries (scaled by maxZ2X)
                       float maxZ2X = 1.4f,                                                          //
                       long firstTFTime = -1,                                                        // TF time window [ms] as staticMapCreatorCPM.C (firstTFTime <= 0: all TFs)
                       long lastTFTime = -1,                                                         //
                       long entriesPerFile = -1,                                                     // the TFs of each file from firstEntry on (-1: all)
                       long firstEntry = 0,                                                          //
                       int minEntries = 15,                                                          // residuals for a voxel to be solved
                       bool writeSums = false,                                                       // also write the per-voxel sums (tree fineSums)
                       int nThreads = 8,                                                             // fit threads; one more thread reads the input
                       int itsInFit = 0,                                                             // tests: 1 the ITS clusters in the track fit, 2 also the primary vertex; 0 TPC clusters only
                       bool fitSlopes = false,                                                       // the slopes of the voxel model from the fitted track at the cluster instead of the reference
                       int kinkQAEvery = 0,                                                          // with itsInFit: the kinks before the TPC of every n-th fitted track (per thread) to <output stem>.kinkQA.root; 0 off
                       bool addBackFineMap = false,                                                  // with fineMapInput: its correction added back to the summed residuals (an iteration: the output is the full fine map)
                       int clusterFlagMask = 0,                                                      // TPC clusters with any of these flags (UnbinnedResid::channel: 0x1 split pad, 0x2 split time, 0x4 edge,
                                                                                                     // 0x8 single pad or time, 0x10 shared) are de-weighted in the fit and not summed; 0: none. "Golden": 0x19
                       std::string clusterBiasFile = "",                                             // table of the per-cluster correction of the cluster-position biases (pad-phase S-curve,
                                                                                                     // sector-edge truncation; format in ClusterBiasCorrection.h), applied to the snapped cluster
                                                                                                     // y before the edge cut and the binning; empty: off
                       float edgeTreePads = 0.f,                                                     // > 0: the edge tree (<output stem>.edgeTree.root) with the clusters within this many pads of the
                                                                                                     // pad plane's edge (measured, best or MC true position); 0: off
                       int edgeTreeEvery = 1,                                                        // edge tree: every n-th track of a TF
                       std::string bestEdgeBiasFile = "",                                            // edge part of the cluster bias vs the BEST position (E-only ClusterBiasCorrection
                                                                                                     // table, dist = d_best), added to each summed residual; empty: off
                       float skipEdgePads = 1.f,                                                     // residuals with the best position within this many pads of the pad-plane edge not summed (= fine_map::SkipEdgePads)
                       bool edgeBiasInFit = false,                                                   // with bestEdgeBiasFile: correct the clusters inside the fit by the table at the unbiased
                                                                                                     // track position (table by d_pred) instead of the summed residuals
                       bool truthClusters = false,                                                   // test (MC, edge tree): the TPC clusters at the swept truth + Gaussian noise of their error
                       float edgeRemovePads = 0.f,                                                   // test (MC, edge tree): the clusters within this many pads of the edge (truth) out of the fit
                       bool edgeWeightByTruth = false,                                               // test (MC, edge tree): the de-weighting within EdgePads decided at the truth
                       float edgeFitPads = 0.f,                                                      // > 0: instead of that de-weighting the clusters within this many pads of the edge at the track
                                                                                                     // without the cluster out of the fit
                       bool edgeByPred = false,                                                      // the skipEdgePads cut, the y/x bin and the bestEdgeBiasFile lookup by the track without the cluster
                       std::string deadPadFile = "",                                                 // dead channel list ("sector row pad"): clusters beside a dead pad out of the fit and not summed; empty: off
                       float deadPadMargin = 2.f,                                                    // ... within this many pads of a dead pad at the track without the cluster
                       bool lastRowsInFit = false,                                                   // test (no-distortion MC, with edgeFitPads): the last rows are not de-weighted in the fit
                       bool measuredFrameBins = false,                                               // voxels and the fineMapInput lookup in the measured frame, as stage 1 and the FT, instead of after the map corrections
                       bool edgeQA = true,                                                           // the sums of EdgeQA (histograms edgeQA_* in the output file)
                       bool padSums = false,                                                         // the per-pad sums for a pad table and the S-shape sums (histograms padSums, sShapeSums, see PadSums, SShapeSums)
                       int padPhaseBins = 2,                                                         // padSums: bins of the measured position inside the pad
                       std::string padTableFile = "",                                                // per-cluster pad table applied to the measured position before the fit (see PadTable); empty: off
                       std::string sShapeTableFile = "",                                             // common data S-shape applied to the measured position before the fit, bulk (see SShapeTable); empty: off
                       int padDriftBins = 3,                                                         // padSums: drift bins over 0 - 250 cm
                       std::string injectEdge = "",                                                  // test: "A,lambda,B,u0" (um, pads, um, |u|): known edge distortion added to the TPC
                                                                                                     // clusters' y, see injectEdgeY; empty: off
                       bool injectSumOnly = false,                                                   // test, with injectEdge: clusters untouched, the injected shift summed instead of the residual
                       float centreFitPads = 0.f,                                                    // > 0 (with edgeFitPads): clusters within this many pads of the centre line at the track
                                                                                                     // without the cluster out of the fit, still summed (centre riders drop by MinFitClusters)
                       int centreFitRowFirst = 0,                                                    // centreFitPads: first row
                       int centreFitRowLast = 151,                                                   // centreFitPads: last row
                       std::string centreBiasFile = "",                                              // the spacer cross as a per-cluster table (see CentreBiasTable); empty: off
                       bool centreRowSums = false,                                                   // per-row centre sums for the one-pass table (histogram edgeQA_centreRow, see EdgeQA)
                       bool centreBiasInFit = false,                                                 // the centreBiasFile applied to the clusters inside the track fit (by the track
                                                                                                     // without the cluster, between the fit passes) instead of the summed residuals
                       float trackPtMin = 0.f,                                                       // > 0: only tracks with the ITS track's pT >= this [GeV] (collisionDcaSeries ptMin)
                       float trackTglMax = 0.f,                                                      // > 0: only tracks with |tgl| < this (collisionDcaSeries maxTgl)
                       int trackMinTPC = 0,                                                          // > 0: only tracks with at least this many TPC residuals (collisionDcaSeries minTpc)
                       std::string edgeTableFile = "",                                               // (11-20) with writeSums: regressor table of the sector-edge fluctuations per second
                                                                                                     // (o2_macros gsi/edgedipole/makeEdgeTable.C) -> per voxel the moments of the sums in
                                                                                                     // (IDC of the side, Dc of the sector's two boundaries), fineSums branches yR, yRR, zR, zRR as
                                                                                                     // staticMapCreatorCPM.C (see EdgeMoments; ~0.9 kB per voxel in memory); empty: off
                       std::string edgeShapeR = "",                                                  // (11-20, with edgeTableFile) the coarse edge term applied to the clusters after the base
                       std::string edgeShapeL = "",                                                  // correction: edge-shape maps of the high-y / low-y boundary (see EdgeTerm); empty: off
                       float edgeScaleUM = 100.f,                                                    // the shapes' unit: cm per this many um of the dipole
                       std::string rowShiftFile = "")                                               // (11-24) radial shift per side and pad row of the readout row artifacts (GEM HV-segment
                                                                                                     // gaps, spacer-cross arm; lines "side row dx_um", side 0 A / 1 C; o2_macros
                                                                                                     // gsi/fromscratch/rowShiftTable.C): cluster x -= dx before the base correction; empty: off
{
  using namespace fine_map;
  const auto startTime = std::chrono::steady_clock::now();
  // fit tests (11-26): see gKinkInner / gConvScale / gTrackDumpEvery
  if (const char* value = gSystem->Getenv("FINE_KINK_INNER")) {
    gKinkInner = std::max(0, std::atoi(value));
  }
  if (const char* value = gSystem->Getenv("FINE_CONV_SCALE")) {
    gConvScale = std::max(1e-3, std::atof(value));
  }
  if (const char* value = gSystem->Getenv("FINE_TRACK_DUMP")) {
    gTrackDumpEvery = std::max(0, std::atoi(value));
  }
  if (gKinkInner > 0 || gConvScale != 1. || gTrackDumpEvery > 0) {
    LOGP(info, "fit tests: FINE_KINK_INNER {} (refits in a pass while the kink inflation changes), FINE_CONV_SCALE {} (x the convergence thresholds), "
               "FINE_TRACK_DUMP every {}th track",
         gKinkInner, gConvScale, gTrackDumpEvery);
  }
  ROOT::EnableThreadSafety();
  if (runNumber < 0) {
    LOGP(fatal, "A run number is required");
  }
  nThreads = std::max(1, nThreads);
  if (itsInFit < 0 || itsInFit > 2) {
    LOGP(fatal, "itsInFit {}: 0, 1 or 2", itsInFit);
  }
  if (addBackFineMap && fineMapInput.empty()) {
    LOGP(fatal, "addBackFineMap needs a fineMapInput");
  }
  if (edgeTreePads > 0.f && edgeTreeEvery < 1) {
    LOGP(fatal, "edgeTreeEvery {}: at least 1", edgeTreeEvery);
  }
  // a local CCDB snapshot keeps one object per path: the time-dependent TPC scalers need the server
  if (gSystem->Getenv("ALICEO2_CCDB_LOCALCACHE")) {
    LOGP(warning, "Unsetting ALICEO2_CCDB_LOCALCACHE: its snapshot holds one TPC/Calib/Scaler object for all times");
    gSystem->Unsetenv("ALICEO2_CCDB_LOCALCACHE");
  }

  // CCDB objects at mid-run
  auto& ccdb = o2::ccdb::BasicCCDBManager::instance();
  ccdb.setCaching(true);
  ccdb.setFatalWhenNull(false);
  ccdb.setURL("http://alice-ccdb.cern.ch");
  const auto runDuration = ccdb.getRunDuration(runNumber);
  const long midRunTime = runDuration.first + (runDuration.second - runDuration.first) / 2;
  ccdb.setTimestamp(midRunTime);
  // env FINE_CCDB_ALIGN_PATH (12-02): a CCDB folder on the same server with another alignment's GLO/Config/GeometryAligned and
  // GLO/Param/MatLUT (e.g. "TestReco/MP2Validation" for residuals produced with that alignment): the ITS sensor frames of the track fit
  // and the material LUT of the propagator are then taken from there instead of the default paths
  const char* alignPathEnv = gSystem->Getenv("FINE_CCDB_ALIGN_PATH");
  const std::string alignPath = alignPathEnv ? alignPathEnv : "";
  const std::string matLutPath = alignPath.empty() ? "GLO/Param/MatLUT" : alignPath + "/GLO/Param/MatLUT";
  const std::string geometryPath = alignPath.empty() ? "GLO/Config/GeometryAligned" : alignPath + "/GLO/Config/GeometryAligned";
  const double orbitResetMS = (*ccdb.get<std::vector<int64_t>>("CTP/Calib/OrbitReset"))[0] * 1e-3;
  const auto* magField = ccdb.get<o2::parameters::GRPMagField>("GLO/Config/GRPMagField");
  auto* matLutRaw = ccdb.get<o2::base::MatLayerCylSet>(matLutPath);
  if (!matLutRaw) {
    LOGP(fatal, "No material LUT at {}", matLutPath);
  }
  const auto* matLut = o2::base::MatLayerCylSet::rectifyPtrFromFile(matLutRaw);
  LOGP(info, "material LUT from {}", matLutPath);
  o2::base::Propagator::initFieldFromGRP(magField);
  o2::base::Propagator::Instance()->setMatLUT(matLut);
  o2::base::PropagatorD::Instance()->setMatLUT(matLut);
  const auto* grpLHC = ccdb.get<o2::parameters::GRPLHCIFData>("GLO/Config/GRPLHCIF");
  const bool isPbPb = grpLHC->getBeamZ(o2::constants::lhc::BeamA) == 82 && grpLHC->getBeamZ(o2::constants::lhc::BeamC) == 82;
  const auto* scalerWeights = ccdb.get<o2::tpc::TPCScalerWeights>(o2::tpc::CDBTypeMap.at(o2::tpc::CDBType::CalScalerWeights));
  LOGP(info, "Run {}: orbit reset {:.0f} ms, L3 {} A, dipole {} A, PbPb {}, scaler weights {}", runNumber, orbitResetMS, magField->getL3Current(),
       magField->getDipoleCurrent(), isPbPb, scalerWeights && scalerWeights->isValid());

  // input files and maps may be on AliEn
  const auto files = getInputFileList(fileInput);
  auto isAlien = [](const std::string& name) { return name.rfind("alien://", 0) == 0; };
  if ((std::any_of(files.begin(), files.end(), isAlien) || isAlien(corrMap) || isAlien(corrMapDerivative) || isAlien(fineMapInput)) && !gGrid &&
      !TGrid::Connect("alien://")) {
    LOGP(fatal, "Failed to open the AliEn connection");
  }

  // base correction, previous fine map, binning
  BaseCorrection baseCorrection;
  if (!corrMap.empty()) {
    baseCorrection.map = loadTransform(corrMap, o2::tpc::CDBTypeMap.at(o2::tpc::CDBType::CalCorrMap), midRunTime);
    if (!corrMapDerivative.empty()) {
      baseCorrection.derivative = loadTransform(corrMapDerivative, o2::tpc::CDBTypeMap.at(o2::tpc::CDBType::CalCorrDerivMap), midRunTime);
    }
  } else if (!corrMapDerivative.empty()) {
    LOGP(fatal, "A derivative map needs a correction map");
  }
  // lumi scale as the reconstruction (LumiScaleMode::DerivativeMap): (IDC - IDC of the map) / IDC of the derivative
  o2::gpu::CorrectionMapsHelper lumiScaling;
  if (baseCorrection.derivative) {
    if (!(baseCorrection.map->getIDC() > 0.f) || !(baseCorrection.derivative->getIDC() > 0.f)) {
      LOGP(fatal, "The correction map and its derivative need an IDC (map {}, derivative {})", baseCorrection.map->getIDC(), baseCorrection.derivative->getIDC());
    }
    lumiScaling.setLumiScaleMode(o2::tpc::LumiScaleMode::DerivativeMap);
    lumiScaling.setMeanLumi(baseCorrection.map->getIDC(), false);
    lumiScaling.setMeanLumiRef(baseCorrection.derivative->getIDC(), false);
  }
  FineMapInput fineMap;
  if (!fineMapInput.empty() && !fineMap.load(fineMapInput)) {
    LOGP(fatal, "Cannot load the fine map {}", fineMapInput);
  }
  auto binning = makeBinning(y2xBinning, z2xBinning, maxZ2X);
  const int voxelsPerSector = binning->getNVoxelsPerSector();
  const RowGeometry geometry;
  // per-cluster correction of the cluster-position biases (empty file name: off)
  o2::tpc::cluster_bias::ClusterBiasCorrection clusterBias;
  if (!clusterBiasFile.empty()) {
    std::string error;
    if (!clusterBias.load(clusterBiasFile, &error)) {
      LOGP(fatal, "cluster-bias correction: cannot use {}: {}", clusterBiasFile, error);
    }
    const auto& mapper = o2::tpc::Mapper::instance();
    for (int row = 0; row < NRows; ++row) {
      clusterBias.setRowGeometry(row, geometry.padWidth[row], mapper.getNumberOfPadsInRowSector(row), o2::tpc::Mapper::REGION[row]);
    }
    LOGP(info, "cluster-bias correction from {}: per {}, {} drift x {} slope bins, {} phase nodes, {} distance bins", clusterBiasFile,
         clusterBias.byRegion ? "pad region" : "stack", clusterBias.nDrift(), clusterBias.nSlope(), clusterBias.nPhase, clusterBias.nDist);
  }

  // the edge part of the cluster bias vs the best position, on the summed residuals (empty file name: off)
  o2::tpc::cluster_bias::ClusterBiasCorrection bestEdgeBias;
  if (!bestEdgeBiasFile.empty()) {
    std::string error;
    if (!bestEdgeBias.load(bestEdgeBiasFile, &error)) {
      LOGP(fatal, "best-position edge bias: cannot use {}: {}", bestEdgeBiasFile, error);
    }
    const auto& mapper = o2::tpc::Mapper::instance();
    for (int row = 0; row < NRows; ++row) {
      bestEdgeBias.setRowGeometry(row, geometry.padWidth[row], mapper.getNumberOfPadsInRowSector(row), o2::tpc::Mapper::REGION[row]);
    }
    LOGP(info, "best-position edge bias from {}: per {}, {} drift x {} slope bins, {} d_best bins in [{}, {}) pads, added to the summed residuals",
         bestEdgeBiasFile, bestEdgeBias.byRegion ? "pad region" : "stack", bestEdgeBias.nDrift(), bestEdgeBias.nSlope(), bestEdgeBias.nDist,
         bestEdgeBias.distLo, bestEdgeBias.distHi);
  }
  if (skipEdgePads != SkipEdgePads) {
    LOGP(info, "Residuals with the best position within {} pads of the pad-plane edge not summed (default {})", skipEdgePads, SkipEdgePads);
  }

  // the TFs, their time and IDC (all CCDB access before the fit threads start)
  long nTFsOutsideWindow = 0;
  bool isMC = false;
  auto tfs = scanTFs(files, std::max(0L, firstEntry), entriesPerFile, orbitResetMS, firstTFTime, lastTFTime, nTFsOutsideWindow, isMC);
  if (firstTFTime > 0) {
    LOGP(info, "TF time window [{}, {}] ms: {} TFs inside, {} outside", firstTFTime, lastTFTime, tfs.size(), nTFsOutsideWindow);
  }
  fillIDCs(tfs, scalerWeights);
  // the ITS sensors' tracking frames (UnbinnedResid::getX / getAlpha), built before the fit threads start: MC is reconstructed with the ideal
  // geometry, data with the aligned one
  if (itsInFit > 0) {
    if (isMC) {
      if (!alignPath.empty()) {
        LOGP(fatal, "FINE_CCDB_ALIGN_PATH {} given for MC (reconstructed with the ideal geometry)", alignPath);
      }
      ccdb.getForTimeStamp<TGeoManager>("GLO/Config/Geometry", IdealGeometryTimeStamp);
    } else if (!alignPath.empty()) {
      ccdb.getSpecific<TGeoManager>(geometryPath, midRunTime); // sets gGeoManager: UnbinnedResid::init then keeps it
    }
    o2::tpc::UnbinnedResid::init(midRunTime);
    if (!gGeoManager) {
      LOGP(fatal, "No geometry for the ITS sensors");
    }
    o2::its::GeometryTGeo::Instance();
    LOGP(info, "ITS clusters{} in the track fit, {} geometry{}; slopes from the {}; kinks before the TPC beyond {} sigma inflated",
         itsInFit > 1 ? " and the primary vertex" : "", isMC ? "ideal (MC)" : "aligned", isMC ? "" : " from " + geometryPath,
         fitSlopes ? "fitted track" : "reference", KinkTailPull);
  }
  // env FINE_G4_DEDX=<g4EmCalculatorCheck.root> (12-07): the reference's energy loss from the GEANT4 tables (G4Eloss); the TPC-only fit loads
  // the geometry here (MC the ideal one, data the aligned one, as the ITS sensor frames above)
  if (const char* g4File = gSystem->Getenv("FINE_G4_DEDX"); g4File && *g4File) {
    if (!gGeoManager) {
      if (isMC) {
        ccdb.getForTimeStamp<TGeoManager>("GLO/Config/Geometry", IdealGeometryTimeStamp);
      } else {
        ccdb.getSpecific<TGeoManager>(geometryPath, midRunTime);
      }
    }
    gG4Eloss = G4Eloss::create(g4File, matLut, nThreads);
    if (!gG4Eloss) {
      LOGP(fatal, "FINE_G4_DEDX {}: cannot set up the GEANT4 energy loss", g4File);
    }
  }
  LOGP(info, "reference energy loss: {}", gG4Eloss ? "GEANT4 dE/dx tables per TGeo step (FINE_G4_DEDX)" : "O2 silicon Bethe-Bloch on the material LUT");
  long nTFsNoIDC = 0;
  for (auto& tf : tfs) {
    if (baseCorrection.derivative && tf.hasIDC) {
      lumiScaling.setInstLumi(0.5f * (tf.idcA + tf.idcC), false);
      lumiScaling.updateLumiScale(false);
      tf.lumiScale = lumiScaling.getLumiScale();
    }
    nTFsNoIDC += !tf.hasIDC;
  }
  const bool needIDC = baseCorrection.derivative != nullptr;
  LOGP(info, "fineMapCreatorGBL: {} files, {} TFs ({} without IDC{}); correction map {}, derivative {}, fine map {}{}; grid y/x {}, z/x {} up to {} ({} voxels per sector); {} fit threads",
       files.size(), tfs.size(), nTFsNoIDC, needIDC ? ": skipped" : "", corrMap.empty() ? "none" : corrMap, corrMapDerivative.empty() ? "none" : corrMapDerivative,
       fineMapInput.empty() ? "none" : fineMapInput, addBackFineMap ? " (added back to the residuals)" : "", y2xBinning, z2xBinning, maxZ2X, voxelsPerSector, nThreads);

  // the TFs to fit (with a derivative map those with IDC) in input order
  std::vector<const TFInfo*> fitTFs;
  for (const auto& tf : tfs) {
    if (!needIDC || tf.hasIDC) {
      fitTFs.push_back(&tf);
    }
  }
  FitContext context;
  context.sources = GID::getSourcesMask(trackSources);
  context.trackPtMin = trackPtMin;
  context.trackTglMax = trackTglMax;
  context.trackMinTPC = trackMinTPC;
  if (trackPtMin > 0.f || trackTglMax > 0.f || trackMinTPC > 0) {
    LOGP(info, "Track cuts (as collisionDcaSeries): ITS track pT >= {} GeV, |tgl| < {}, >= {} TPC residuals (0 = off)", trackPtMin, trackTglMax, trackMinTPC);
  }
  context.baseCorrection = baseCorrection.map ? &baseCorrection : nullptr;
  context.fineMap = fineMap.nodes.empty() ? nullptr : &fineMap;
  context.addBackFineMap = addBackFineMap;
  context.binning = binning.get();
  context.geometry = &geometry;
  context.maxZ2X = maxZ2X;
  context.clusterFlagMask = clusterFlagMask;
  context.clusterBias = clusterBias.isActive() ? &clusterBias : nullptr;
  context.bestEdgeBias = bestEdgeBias.isActive() ? &bestEdgeBias : nullptr;
  if (edgeBiasInFit && context.bestEdgeBias) {
    context.edgeFit.table = context.bestEdgeBias;
    context.edgeFit.geometry = &geometry;
    LOGP(info, "best-position edge bias applied to the clusters inside the track fit (table by d_pred), not to the summed residuals");
  } else if (edgeBiasInFit) {
    LOGP(fatal, "edgeBiasInFit needs a bestEdgeBiasFile");
  }
  context.skipEdgePads = skipEdgePads;
  if ((truthClusters || edgeRemovePads > 0.f || edgeWeightByTruth) && edgeTreePads <= 0.f) {
    LOGP(fatal, "truthClusters / edgeRemovePads / edgeWeightByTruth need the edge tree (the MC truth is swept only for its tracks)");
  }
  context.truthClusters = truthClusters;
  context.edgeRemovePads = edgeRemovePads;
  context.edgeWeightByTruth = edgeWeightByTruth;
  context.edgeFit.geometry = &geometry;
  context.edgeFit.pads = edgeFitPads;
  if (centreFitPads > 0.f && !(edgeFitPads > 0.f)) {
    LOGP(fatal, "centreFitPads needs edgeFitPads > 0 (the same out-of-fit mechanism)");
  }
  context.edgeFit.centrePads = centreFitPads;
  CentreBiasTable centreBias;
  if (!centreBiasFile.empty()) {
    if (!centreBias.load(centreBiasFile)) {
      LOGP(fatal, "centreBiasFile {}: no table lines", centreBiasFile);
    }
    context.centreBias = &centreBias;
    LOGP(info, "Spacer cross: per-cluster shift from {} ({} group x class, {} sector x side x row entries) subtracted from the summed residuals by the track without the cluster",
         centreBiasFile, centreBias.nGroupEntries, centreBias.nRowEntries);
  }
  context.edgeFit.centreRowFirst = centreFitRowFirst;
  context.edgeFit.centreRowLast = centreFitRowLast;
  if (centreBiasInFit) {
    if (!context.centreBias) {
      LOGP(fatal, "centreBiasInFit needs a centreBiasFile");
    }
    if (!(edgeFitPads > 0.f)) {
      LOGP(fatal, "centreBiasInFit needs edgeFitPads > 0 (the in-fit correction runs between the fit passes of the same mechanism)");
    }
    context.edgeFit.centre = context.centreBias;
    LOGP(info, "Spacer cross: the table applied to the clusters INSIDE the track fit (by the track without the cluster, between the fit passes), "
               "not to the summed residuals; centre zone out of the fit: {} pads",
         centreFitPads);
  }
  context.lastRowsInFit = lastRowsInFit;
  // env FINE_DRIFT_NORM="vD0 t00 bA bC" (dcaseries vdJointFit.C outMode 1, 11-14): every cluster's z from its file's drift reference
  // (records tree) onto the common one, z += s * ((1 - vD0 / vD_file) * L + vD0 * (t00 - t0_file) - b_side * L), L = 250 - |z|, s = +1 A,
  // -1 C: the frame of the vD/t0-cleaned coarse maps (t0 constant for the run, the window's vD slope b removed).
  // Optional 5th token "vD0 t00 bA bC <objFile>" (12-01): per-TF reference vD from the VDriftTgl object list (VDriftRefObjects), as
  // staticMapCreatorCPM.C driftNorm
  if (const char* norm = gSystem->Getenv("FINE_DRIFT_NORM")) {
    std::istringstream in(norm);
    in >> context.driftVD0 >> context.driftT00 >> context.driftSlope[0] >> context.driftSlope[1];
    context.driftNorm = !in.fail() && context.driftVD0 > 0.;
    LOGP(info, "FINE_DRIFT_NORM {}: vD0 {} cm/us, t00 {} us, window vD slope A {} C {}", context.driftNorm ? "on" : "NOT parsed", context.driftVD0, context.driftT00,
         context.driftSlope[0], context.driftSlope[1]);
    if (!context.driftNorm) {
      LOGP(fatal, "FINE_DRIFT_NORM='{}': expected 'vD0 t00 bA bC [objFile]'", norm);
    }
    std::string objFile;
    if (in >> objFile) {
      VDriftRefObjects refObjs;
      refObjs.load(objFile);
      LOGP(info, "FINE_DRIFT_NORM: per-TF reference vD from {} VDriftTgl objects of {} (stored per-file reference only outside them)", refObjs.objs.size(), objFile);
      std::vector<long> nRecovered(files.size(), 0);
      std::vector<long> nNoObject(files.size(), 0);
      std::vector<double> storedVD(files.size(), 0.);
      for (auto& tf : tfs) {
        storedVD[tf.file] = tf.refVD;
        const double objVD = refObjs.at(tf.tfTimeMS);
        if (!(objVD > 0.)) {
          ++nNoObject[tf.file];
          continue;
        }
        if (std::abs(objVD - tf.refVD) > 1.e-6) {
          ++nRecovered[tf.file];
        }
        tf.refVD = objVD;
      }
      for (size_t i = 0; i < files.size(); ++i) {
        if (storedVD[i] > 0.) {
          LOGP(info, "FINE_DRIFT_NORM objects: {} has stored vD {}; {} TFs on another object's vD, {} TFs without an object (stored vD kept)", files[i], storedVD[i],
               nRecovered[i], nNoObject[i]);
        }
      }
    }
  }
  if (lastRowsInFit) {
    LOGP(info, "The last {} rows keep their weight in the fit", EdgeRows);
  }
  if (!deadPadFile.empty()) {
    context.deadPads.load(deadPadFile, deadPadMargin, geometry);
    context.edgeFit.deadPads = &context.deadPads;
  }
  context.edgeByPred = edgeByPred;
  context.measuredFrameBins = measuredFrameBins;
  if (!injectEdge.empty()) {
    std::stringstream spec(injectEdge);
    std::string item;
    for (int i = 0; i < 4; ++i) {
      if (!std::getline(spec, item, ',')) {
        LOGP(fatal, "injectEdge \"{}\": A,lambda,B,u0", injectEdge);
      }
      context.injectEdge[i] = std::stod(item);
    }
    if (!(context.injectEdge[1] > 0.) || !(context.injectEdge[3] < 1.)) {
      LOGP(fatal, "injectEdge \"{}\": lambda > 0 and u0 < 1", injectEdge);
    }
    context.injectEdge[0] *= 1e-4;
    context.injectEdge[2] *= 1e-4;
    context.injectEdgeOn = true;
    context.injectSumOnly = injectSumOnly;
    LOGP(info, "TEST injectEdge: A {} um, lambda {} pads, B {} um, u0 {}{}", 1e4 * context.injectEdge[0], context.injectEdge[1], 1e4 * context.injectEdge[2], context.injectEdge[3],
         injectSumOnly ? ": the injected shift summed instead of the residual (truth map)" : ": added to the TPC clusters' y");
  } else if (injectSumOnly) {
    LOGP(fatal, "injectSumOnly needs injectEdge");
  }
  if (measuredFrameBins) {
    LOGP(info, "Voxels and the fine map lookup in the measured frame");
  }
  if (edgeByPred) {
    LOGP(info, "Edge cut, y/x bin and edge table by the track without the cluster instead of the best position");
  }
  if (edgeWeightByTruth) {
    LOGP(info, "TEST: de-weighting within {} pads of the edge at the MC truth", EdgePads);
  }
  if (edgeFitPads > 0.f) {
    LOGP(info, "Clusters within {} pads of the edge at the track without the cluster out of the fit (instead of the de-weighting by the measured position)", edgeFitPads);
  }
  if (centreFitPads > 0.f) {
    LOGP(info, "Clusters within {} pads of the sector centre line at the track without the cluster out of the fit, rows {}-{} (still summed)", centreFitPads,
         centreFitRowFirst, centreFitRowLast);
  }
  if (truthClusters) {
    LOGP(info, "TEST: TPC clusters of the edge-tree tracks at the MC truth + noise");
  }
  if (edgeRemovePads > 0.f) {
    LOGP(info, "TEST: clusters within {} pads of the edge (MC truth) out of the fit", edgeRemovePads);
  }
  context.voxelsPerSector = voxelsPerSector;
  context.itsInFit = itsInFit;
  context.fitSlopes = fitSlopes;
  // the kink QA: one streamer for the fit threads, <output stem>.kinkQA.root
  std::unique_ptr<o2::utils::TreeStreamRedirector> kinkQA;
  std::mutex kinkQAMutex;
  if (kinkQAEvery > 0 && itsInFit > 0) {
    const std::filesystem::path outputPath(fileOutput);
    const std::string kinkQAFile = ((outputPath.parent_path().empty() ? std::filesystem::path(".") : outputPath.parent_path()) / (outputPath.stem().string() + ".kinkQA.root")).string();
    kinkQA = std::make_unique<o2::utils::TreeStreamRedirector>(kinkQAFile.c_str(), "recreate");
    context.kinkQA = kinkQA.get();
    context.kinkQAMutex = &kinkQAMutex;
    context.kinkQAEvery = kinkQAEvery;
    LOGP(info, "Kink QA of every {}th fitted track per fit thread: {}", kinkQAEvery, kinkQAFile);
  }
  // the edge tree: one streamer for the fit threads, <output stem>.edgeTree.root
  std::unique_ptr<o2::utils::TreeStreamRedirector> edgeTree;
  std::mutex edgeTreeMutex;
  if (edgeTreePads > 0.f) {
    const std::filesystem::path outputPath(fileOutput);
    const std::string edgeTreeFile = ((outputPath.parent_path().empty() ? std::filesystem::path(".") : outputPath.parent_path()) / (outputPath.stem().string() + ".edgeTree.root")).string();
    edgeTree = std::make_unique<o2::utils::TreeStreamRedirector>(edgeTreeFile.c_str(), "recreate");
    context.edgeTree = edgeTree.get();
    context.edgeTreeMutex = &edgeTreeMutex;
    context.edgeTreePads = edgeTreePads;
    context.edgeTreeEvery = edgeTreeEvery;
    LOGP(info, "Edge tree: clusters within {} pads of the pad plane's edge of every {}th track of a TF{}: {}", edgeTreePads, edgeTreeEvery,
         isMC ? ", with the MC truth" : "", edgeTreeFile);
  }
  // (12-09) the per-step edge sums (env FINE_EDGE_SERIES), <output stem>.edgeSums.root
  std::unique_ptr<EdgeSeriesSums> edgeSeries;
  std::string edgeSeriesFile;
  if (const char* spec = gSystem->Getenv("FINE_EDGE_SERIES"); spec && *spec) {
    edgeSeries = std::make_unique<EdgeSeriesSums>();
    if (!edgeSeries->parse(spec, gSystem->Getenv("EDGE_ROWGROUPS"))) {
      LOGP(fatal, "FINE_EDGE_SERIES \"{}\" / EDGE_ROWGROUPS: need <stepOrbits>[,<clip cm>[,<flag mask>[,<window>]]] and 5 row groups lo-hi within 0-96", spec);
    }
    const std::filesystem::path outputPath(fileOutput);
    edgeSeriesFile = ((outputPath.parent_path().empty() ? std::filesystem::path(".") : outputPath.parent_path()) / (outputPath.stem().string() + ".edgeSums.root")).string();
    if (const char* out = gSystem->Getenv("FINE_EDGE_SERIES_OUT"); out && *out) {
      if (!edgeSeries->parseOut(out)) {
        LOGP(fatal, "FINE_EDGE_SERIES_OUT \"{}\": need <lo-hi,...>:<|u| min> with rows within 0-151", out);
      }
      LOGP(info, "Edge series: rows {} out of the fit (errors x {}) where the measured |u| >= {}", out, RemovedSigmaScale, edgeSeries->outUMin);
    }
    context.edgeSeries = edgeSeries.get();
    LOGP(info, "Edge series: steps of {} orbits, clip {} cm, flag mask {:#x}, window {}, row groups {} -> {}", edgeSeries->stepOrbits, edgeSeries->clip,
         edgeSeries->flagMask, edgeSeries->window, edgeSeries->rowGroups, edgeSeriesFile);
  }
  std::vector<std::array<ChargeSums, 2>> sums(size_t(NSectors) * voxelsPerSector);
  SelectedTFs selected;
  context.edgeQA = edgeQA;
  if (centreRowSums && !edgeQA) {
    LOGP(fatal, "centreRowSums needs edgeQA (the per-row centre sums are part of EdgeQA)");
  }
  std::unique_ptr<EdgeQA> edgeQASums(edgeQA ? new EdgeQA(centreRowSums) : nullptr);
  if (centreRowSums) {
    LOGP(info, "Centre row sums (one-pass spacer-cross table): per sector x side x row x 0.25-pad bin by the track without the cluster, all |z/x|, "
               "centre zone out of the fit: {} pads{}",
         centreFitPads, centreFitPads > 0.f ? "" : (centreBiasInFit ? " (none: the centre clusters stay in the fit, corrected by the table; summed before that correction)" : " (NONE: the push is pulled by the track)"));
  }
  std::unique_ptr<PadSums> padSumsData(padSums ? new PadSums(padPhaseBins, padDriftBins) : nullptr);
  std::unique_ptr<SShapeSums> sShapeData(padSums ? new SShapeSums : nullptr);
  context.padSums = padSumsData.get();
  context.sShapeSums = sShapeData.get();
  PadTable padTable;
  if (!padTableFile.empty()) {
    if (!padTable.load(padTableFile)) {
      LOGP(fatal, "pad table: cannot read {} (expected {} floats)", padTableFile, padTable.values.size());
    }
    context.padTable = &padTable;
    LOGP(info, "Pad table from {} applied to the measured cluster positions ({} drift bins, {} bins inside the pad{}{})", padTableFile, padTable.nDrift, padTable.nPhase,
         !padTable.interpolate ? ", steps" : padTable.inPadMode == 2 ? ", constant per bin inside the pad" : padTable.inPadMode == 1 ? ", linear inside the pad, not across its centre" : ", linear inside the pad",
         padTable.hasZ ? ", with z" : "");
  }
  SShapeTable sShapeTable;
  if (!sShapeTableFile.empty()) {
    if (!sShapeTable.load(sShapeTableFile)) {
      LOGP(fatal, "S-shape table: cannot read {}", sShapeTableFile);
    }
    context.sShapeTable = &sShapeTable;
    LOGP(info, "S-shape table from {} applied in the bulk: {} groups x {} classes x {} drift bins of {} cm x {} slope bins x {} phase bins{}", sShapeTableFile,
         sShapeTable.nGroup, sShapeTable.nClass, sShapeTable.nDrift, sShapeTable.driftStep, sShapeTable.nSlope, sShapeTable.nPhase,
         sShapeTable.splitCentre ? ", not interpolated across the pad centre" : "");
  }
  if (!rowShiftFile.empty()) {
    context.rowShiftX.assign(2 * NRows, 0.);
    std::ifstream in(rowShiftFile);
    int nLines = 0;
    double maxShift = 0.;
    for (std::string line; std::getline(in, line);) {
      if (line.empty() || line[0] == '#') {
        continue;
      }
      std::istringstream f(line);
      int side = -1, row = -1;
      double dxUM = 0.;
      if (f >> side >> row >> dxUM && side >= 0 && side < 2 && row >= 0 && row < NRows) {
        context.rowShiftX[side * NRows + row] = dxUM * 1e-4;
        maxShift = std::max(maxShift, std::abs(dxUM));
        ++nLines;
      }
    }
    if (nLines == 0) {
      LOGP(fatal, "rowShiftFile {}: no lines \"side row dx_um\"", rowShiftFile);
    }
    LOGP(info, "Row shift from {}: {} side x row entries (largest {:.0f} um), cluster x -= dx", rowShiftFile, nLines, maxShift);
  }
  // (11-20) sector-edge fluctuations: the regressor table, the per-voxel edge moments, optionally the coarse edge term on the clusters
  EdgeTable edgeTable;
  EdgeTerm edgeTerm;
  std::vector<EdgeMoments> edgeMoments;
  std::string edgeTermInfo;
  if (!edgeTableFile.empty()) {
    if (!writeSums || !edgeTable.load(edgeTableFile)) {
      LOGP(fatal, "edgeTableFile {}: no entries read, or writeSums is off (the moments go into fineSums)", edgeTableFile);
    }
    // env FINE_EDGE_MOMENTS=0 (11-26): no per-voxel edge / IDC moments (only gsi/binning/cbc2/idcDerivative.C reads them, smoothVoxelMap.C
    // does not merge them): saves their allocation (~0.9 kB per voxel) and 80 % of a stage-3 chunk file; the table stays for the edge term
    const char* momentsEnv = gSystem->Getenv("FINE_EDGE_MOMENTS");
    if (!(momentsEnv && std::string(momentsEnv) == "0")) {
      edgeMoments.resize(sums.size());
      context.edgeMoments = &edgeMoments;
    }
    context.edgeTable = &edgeTable;
    long nTFsWithoutEntry = 0;
    for (const auto* tf : fitTFs) {
      nTFsWithoutEntry += edgeTable.lookup(long(tf->timeMS)) == nullptr;
    }
    LOGP(info, "edge moments of the summed residuals: {} seconds from {}, mean IDC A {:.4f}, C {:.4f}; {:.1f} GB for the moments; {} of {} TFs without a table entry "
               "within {} ms (their clusters enter with r = 0)",
         edgeTable.timeMS.size(), edgeTableFile, edgeTable.mean[0], edgeTable.mean[1], edgeMoments.size() * sizeof(EdgeMoments) / 1e9, nTFsWithoutEntry, fitTFs.size(),
         edgeTable.maxGapMS);
  }
  if (!edgeShapeR.empty() || !edgeShapeL.empty()) {
    if (edgeTableFile.empty() || edgeShapeR.empty() || edgeShapeL.empty()) {
      LOGP(fatal, "the edge term needs edgeTableFile, edgeShapeR and edgeShapeL");
    }
    if (!edgeTerm.load(edgeShapeR, edgeShapeL, edgeTable, firstTFTime, lastTFTime, edgeScaleUM)) {
      LOGP(fatal, "edge term: cannot load the shapes {} / {} or no table rows in the window {} - {}", edgeShapeR, edgeShapeL, firstTFTime, lastTFTime);
    }
    context.edgeTerm = &edgeTerm;
    edgeTermInfo = fmt::format("shapes {} (R) / {} (L), {} um per unit, window mean over {} table rows", edgeShapeR, edgeShapeL, edgeScaleUM, edgeTerm.windowRows);
    LOGP(info, "edge term applied to the clusters after the base correction: {}; window means C1|C2 {:+.1f}, A2|A3 {:+.1f} um (centred)", edgeTermInfo,
         edgeTerm.windowMean[19], edgeTerm.windowMean[2]);
  }
  const long nFitted = runPass(fitTFs, files, context, nThreads, sums, selected, "", edgeQASums.get());
  std::vector<std::pair<std::string, std::string>> extraInfo;
  extraInfo.emplace_back("smoothing", "none");
  extraInfo.emplace_back("fineMapInput", fineMapInput.empty() ? std::string("none") : fineMapInput + (addBackFineMap ? " (added back)" : " (subtracted)"));
  if (kinkQA) {
    kinkQA->Close();
  }
  if (edgeTree) {
    edgeTree->Close();
  }
  if (edgeSeries) {
    edgeSeries->write(edgeSeriesFile, selected.orbits);
  }
  writeOutput(fileOutput, *binning, y2xBinning, z2xBinning, maxZ2X, sums, extraInfo, nFitted, minEntries, writeSums, runNumber,
              orbitResetMS, isPbPb, firstTFTime, lastTFTime, selected, edgeQASums.get(), padSumsData.get(), sShapeData.get(),
              edgeMoments.empty() ? nullptr : &edgeMoments, edgeTableFile.empty() ? nullptr : &edgeTable, edgeTableFile, edgeTermInfo);
  if (gTrackDumpEvery > 0) {
    const std::string dumpName = fileOutput.substr(0, fileOutput.rfind(".root")) + ".trackDump.root";
    TFile dumpFile(dumpName.c_str(), "recreate");
    TTree dumpTree("trackDump", "FINE_TRACK_DUMP: fitted tracks (every n-th of a TF)");
    TrackDumpRecord record;
    dumpTree.Branch("file", &record.file);
    dumpTree.Branch("entry", &record.entry);
    dumpTree.Branch("track", &record.track);
    dumpTree.Branch("passes", &record.passes);
    dumpTree.Branch("nActive", &record.nActive);
    dumpTree.Branch("nOutliers", &record.nOutliers);
    dumpTree.Branch("chi2", &record.chi2);
    dumpTree.Branch("ndf", &record.ndf);
    dumpTree.Branch("q2pt", &record.q2pt);
    dumpTree.Branch("first", record.first, "first[5]/F");
    dumpTree.Branch("last", record.last, "last[5]/F");
    for (const auto& dumped : gTrackDump) {
      record = dumped;
      dumpTree.Fill();
    }
    dumpTree.Write();
    LOGP(info, "FINE_TRACK_DUMP: {} tracks -> {}", gTrackDump.size(), dumpName);
  }
  LOGP(info, "fineMapCreatorGBL: {:.1f} s", std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count());
}
