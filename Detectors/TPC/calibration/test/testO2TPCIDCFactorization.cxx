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
/// \file  testO2TPCIDCFactorization.cxx
/// \brief this task tests the factorization of the IDCs in case of complete data, missing data and at the end of the run
///
/// \author  Matthias Kleiner <mkleiner@ikf.uni-frankfurt.de>

#define BOOST_TEST_MODULE Test TPC O2TPCIDCFactorization class
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>
#include "TPCCalibration/IDCFactorization.h"
#include "TPCCalibration/IDCCCDBHelper.h"
#include "TPCCalibration/IDCContainer.h"
#include "TPCCalibration/IDCGroupingParameter.h"
#include <algorithm>
#include <limits>
#include <cmath>
#include <numeric>
#include <random>
#include <vector>

namespace o2::tpc
{

static constexpr unsigned int NTFS = 6;       // number of TFs
static constexpr unsigned int NINTERVALS = 4; // number of integration intervals per TF

/// generate IDCs which are the product of a pad-by-pad and a time dependent value with fluctuations. Fractions of the IDCs are set to 0 or are not received (-1)
std::vector<float> generateIDCs(const unsigned int cru, const unsigned int tf, const float fractionZero, const float fractionMissing, std::mt19937& gen)
{
  std::uniform_real_distribution<float> rnd(0, 1);
  const unsigned int nPads = Mapper::PADSPERREGION[CRU(cru).region()];
  std::vector<float> idcs(nPads * NINTERVALS);
  for (unsigned int interval = 0; interval < NINTERVALS; ++interval) {
    const float idcOne = 1 + 0.2f * std::sin(static_cast<float>(tf * NINTERVALS + interval));
    for (unsigned int pad = 0; pad < nPads; ++pad) {
      const float idcZero = 20 + (pad * 7 + cru) % 11;
      const float val = rnd(gen);
      idcs[interval * nPads + pad] = (val < fractionZero) ? 0 : ((val < fractionZero + fractionMissing) ? -1 : (idcZero * idcOne * (0.95f + 0.1f * rnd(gen))));
    }
  }
  return idcs;
}

std::vector<uint32_t> getCRUs()
{
  std::vector<uint32_t> crus(CRU::MaxCRU);
  std::iota(crus.begin(), crus.end(), 0);
  return crus;
}

/// check IDC0 and that the original IDCs are obtained from the factorized IDCs
void checkFactorization(const IDCFactorization& factorization, const std::vector<std::vector<std::vector<float>>>& idcs)
{
  int nWrongIDC0 = 0;
  int nWrongIDCs = 0;
  for (unsigned int cru = 0; cru < CRU::MaxCRU; ++cru) {
    const CRU cruTmp(cru);
    const Side side = cruTmp.side();
    const unsigned int region = cruTmp.region();
    const unsigned int nPads = Mapper::PADSPERREGION[region];
    const unsigned int offset = (cruTmp.sector() % SECTORSPERSIDE) * Mapper::getPadsInSector() + Mapper::GLOBALPADOFFSET[region];
    const unsigned int nPadsSide = Mapper::getNumberOfPadsPerSide();
    for (unsigned int pad = 0; pad < nPads; ++pad) {
      const float idcZero = factorization.getIDCZeroVec(side)[offset + pad];
      double sum = 0;
      int nReceived = 0;
      for (unsigned int tf = 0; tf < NTFS; ++tf) {
        for (unsigned int index = pad; index < idcs[cru][tf].size(); index += nPads) {
          const float idc = idcs[cru][tf][index];
          if (idc == -1) {
            continue;
          }
          sum += idc;
          ++nReceived;
          if (idc != 0) {
            const unsigned int interval = index / nPads;
            const float idcOne = factorization.getIDCOneVec(side)[tf * NINTERVALS + interval];
            const float idcDelta = factorization.getIDCDeltaValuesUncompressed(tf, side)[interval * nPadsSide + offset + pad]; // one TF per chunk
            nWrongIDCs += !(std::abs(idcZero * idcOne * (idcDelta + 1) - idc) < 1e-4f * idc);                                  // also check for NaN
          }
        }
      }
      const double mean = nReceived ? (sum / nReceived) : 0;
      nWrongIDC0 += std::abs(idcZero - mean) > 1e-4 * mean;
    }
  }
  BOOST_CHECK_EQUAL(nWrongIDC0, 0);
  BOOST_CHECK_EQUAL(nWrongIDCs, 0);
}

/// compare IDC1 with the truncated mean of IDC / IDC0, which is calculated by sorting the values
void checkIDCOne(const IDCFactorization& factorization, const std::vector<std::vector<std::vector<float>>>& idcs)
{
  int nWrong = 0;
  for (const auto side : {Side::A, Side::C}) {
    const auto& idcOne = factorization.getIDCOneVec(side);
    BOOST_REQUIRE_EQUAL(idcOne.size(), NTFS * NINTERVALS);
    for (unsigned int index = 0; index < idcOne.size(); ++index) {
      std::vector<float> ratios;
      for (unsigned int cru = 0; cru < CRU::MaxCRU; ++cru) {
        const CRU cruTmp(cru);
        const auto& idcsTF = idcs[cru][index / NINTERVALS];
        if ((cruTmp.side() != side) || idcsTF.empty()) {
          continue;
        }
        const unsigned int nPads = Mapper::PADSPERREGION[cruTmp.region()];
        const unsigned int offset = (cruTmp.sector() % SECTORSPERSIDE) * Mapper::getPadsInSector() + Mapper::GLOBALPADOFFSET[cruTmp.region()];
        for (unsigned int pad = 0; pad < nPads; ++pad) {
          const float idc = idcsTF[(index % NINTERVALS) * nPads + pad];
          if ((idc != -1) && (idc != 0)) {
            ratios.emplace_back(idc / factorization.getIDCZeroVec(side)[offset + pad]);
          }
        }
      }
      std::sort(ratios.begin(), ratios.end());
      const auto start = ratios.begin() + static_cast<int>(0.05f * ratios.size());
      const auto end = ratios.begin() + static_cast<int>(0.95f * ratios.size());
      const double mean = std::accumulate(start, end, 0.) / (end - start);
      nWrong += !(std::abs(idcOne[index] - mean) < 1e-5); // also check for NaN
    }
  }
  BOOST_CHECK_EQUAL(nWrong, 0);
}

BOOST_AUTO_TEST_CASE(IDCFactorization_closure_test)
{
  // type=0: all IDCs received, type=1: IDCs with a value of 0, type=2: IDCs which were not received, type=3: CRUs without data for one TF or for all TFs
  std::mt19937 gen(42);
  IDCFactorization::setNThreads(4);
  for (int type = 0; type < 4; ++type) {
    std::vector<std::vector<std::vector<float>>> idcs(CRU::MaxCRU, std::vector<std::vector<float>>(NTFS));
    IDCFactorization factorization(NTFS, 1, getCRUs());
    for (unsigned int cru = 0; cru < CRU::MaxCRU; ++cru) {
      for (unsigned int tf = 0; tf < NTFS; ++tf) {
        if ((type == 3) && ((cru == 17) || ((cru % 50 == 3) && (tf == 2)))) {
          continue;
        }
        idcs[cru][tf] = generateIDCs(cru, tf, (type == 1) ? 0.3f : 0.f, (type == 2) ? 0.1f : 0.f, gen);
        factorization.setIDCs(std::vector<float>(idcs[cru][tf]), cru, tf);
      }
    }
    factorization.factorizeIDCs(false, true);
    BOOST_CHECK_EQUAL(factorization.getNIntegrationIntervals(), NTFS * NINTERVALS);
    checkFactorization(factorization, idcs);
    checkIDCOne(factorization, idcs);
  }
}

BOOST_AUTO_TEST_CASE(IDCFactorization_end_of_run_test)
{
  // only the first TFs were received (with one missing TF in between): TFs without data at the end are only used if it is not the end of the run
  std::mt19937 gen(42);
  for (const bool endOfRun : {false, true}) {
    IDCFactorization factorization(NTFS, 1, getCRUs());
    for (unsigned int cru = 0; cru < CRU::MaxCRU; ++cru) {
      for (const unsigned int tf : {0, 1, 3}) {
        factorization.setIDCs(generateIDCs(cru, tf, 0, 0, gen), cru, tf);
      }
    }
    factorization.factorizeIDCs(false, true, endOfRun);
    const unsigned int nExpected = (endOfRun ? 4 : NTFS) * NINTERVALS;
    BOOST_CHECK_EQUAL(factorization.getNIntegrationIntervals(), nExpected);
    for (const auto side : {Side::A, Side::C}) {
      BOOST_CHECK_EQUAL(factorization.getIDCOneVec(side).size(), nExpected);
      BOOST_CHECK_EQUAL(factorization.getIDCDeltaValuesUncompressed(5, side).empty(), endOfRun);
    }
  }

  // no data at all
  IDCFactorization factorization(NTFS, 1, getCRUs());
  factorization.factorizeIDCs(false, true, true);
  BOOST_CHECK_EQUAL(factorization.getNIntegrationIntervals(), 0);
}

BOOST_AUTO_TEST_CASE(IDCFactorization_missing_side_test)
{
  // no data for the C-side: the mean IDC0 has to be -1, which is used to identify sides without data
  std::mt19937 gen(42);
  IDCFactorization factorization(NTFS, 1, getCRUs());
  for (unsigned int cru = 0; cru < CRU::MaxCRU / 2; ++cru) {
    for (unsigned int tf = 0; tf < NTFS; ++tf) {
      factorization.setIDCs(generateIDCs(cru, tf, 0, 0, gen), cru, tf);
    }
  }
  factorization.factorizeIDCs(false, false);
  BOOST_CHECK(IDCCCDBHelper<float>::getMeanIDC0(Side::A, factorization.getIDCZero(Side::A), factorization.getPadStatusMapPtr()) > 20);
  BOOST_CHECK_EQUAL(IDCCCDBHelper<float>::getMeanIDC0(Side::C, factorization.getIDCZero(Side::C), factorization.getPadStatusMapPtr()), -1);
}

/// compress and decompress IDCDelta
template <typename DataT>
void checkCompression(const std::vector<float>& values)
{
  IDCDelta<float> idcDelta;
  idcDelta.getIDCDelta() = values;
  const auto compressed = IDCDeltaCompressionHelper<DataT>::getCompressedIDCs(idcDelta);
  BOOST_REQUIRE_EQUAL(compressed.getNIDCs(), values.size());

  // values outside of the accepted range are set to the minimum or maximum
  const auto& param = ParameterIDCCompression::Instance();
  const auto clamp = [&param](const float val) { return std::clamp(val, param.minIDCDeltaValue, param.maxIDCDeltaValue); };
  const auto [min, max] = std::minmax_element(values.begin(), values.end());
  const float tolerance = 0.51f * (clamp(*max) - clamp(*min)) / std::numeric_limits<DataT>::max() + 1e-6f;
  int nWrong = 0;
  for (unsigned int i = 0; i < values.size(); ++i) {
    nWrong += !(std::abs(compressed.getValue(i) - clamp(values[i])) < tolerance); // also check for NaN
  }
  BOOST_CHECK_EQUAL(nWrong, 0);
}

BOOST_AUTO_TEST_CASE(IDCDelta_compression_test)
{
  std::mt19937 gen(42);
  std::normal_distribution<float> gaus(0, 0.05);
  std::vector<float> values(10000);
  std::generate(values.begin(), values.end(), [&]() { return gaus(gen); });
  checkCompression<unsigned char>(values);
  checkCompression<unsigned short>(values);

  // outlier
  values[17] = 1000;
  values[18] = -1000;
  checkCompression<unsigned char>(values);
  checkCompression<unsigned short>(values);

  // all values are identical, e.g. no data
  for (const float val : {0.f, 0.1f, 1000.f}) {
    checkCompression<unsigned char>(std::vector<float>(100, val));
    checkCompression<unsigned short>(std::vector<float>(100, val));
  }
}

} // namespace o2::tpc
