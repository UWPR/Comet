// Copyright 2012-2026 Jimmy Eng
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.


#include "Common.h"
#include "ThreadPool.h"
#include "CometPostAnalysis.h"
#include "CometIntensityStore.h"
#include "CometMassSpecUtils.h"
#include "CometStatus.h"

#include "AScoreFactory.h"
#include "AScoreOptions.h"
#include "AScoreOutput.h"
#include "AScoreDllInterface.h"
#include "AScoreCentroid.h"
#include "AScorePeptideBuilder.h"
#include "AScoreMass.h"

#include "CometDecoys.h"  // this is where decoyIons[EXPECT_DECOY_SIZE] is initialized

#include <mutex>    // std::once_flag, std::call_once
#include <cassert>
#include <algorithm>  // std::max
#include <climits>

// --- Pre-computed decoy fragment-ion bin table ---
// Built once per process after g_staticParams is fully initialised.
// If search parameters change between runs (different ion series, bin width, etc.)
// the process must be restarted so the table is rebuilt.
//
// Flat layout: [decoy_i * s_pdNPerDecoy + j * s_pdNPerPos + ii * s_pdMaxCharge + (ctCharge-1)]
// Value: fragment bin index, or -1 to skip (zero-padded ion, negative mass, etc.)
static std::once_flag    s_preDecoyOnce;
static std::vector<int>  s_preDecoyBins;
static int s_pdNIonSeries = 0;   // iNumIonSeriesUsed at init time
static int s_pdMaxCharge  = 0;   // options.iMaxFragmentCharge at init time
static int s_pdNPerPos    = 0;   // s_pdNIonSeries * s_pdMaxCharge
static int s_pdNPerDecoy  = 0;   // MAX_DECOY_PEP_LEN * s_pdNPerPos

// Fingerprint of the params InitPrecomputedDecoyBins() actually baked the table from --
// compared against current live params on every GenerateXcorrDecoys() call (not just the
// first) so an RTS process that re-initializes with different ion-series/charge/bin-width
// params after the table was already built asserts loudly instead of silently scoring
// every decoy against stale bins (wrong E-values, no error). std::call_once itself can't
// express "rebuild if params changed" -- it only guarantees "run exactly once ever" -- so
// this check has to live outside it.
static double s_dFingerprintInvBW  = 0.0;
static double s_dFingerprintBinOff = 0.0;

// Inverted index: bin -> list of (ctCharge, decoy_i) pairs for ions at that bin.
// CSR format: s_invIdx_start[b]..s_invIdx_start[b+1] is the range in s_invIdx_data.
// Each entry packs charge (high 16 bits) and decoy index (low 16 bits) into a uint32_t.
// Entries within each bin are ordered by decoy index (ascending) -- filled in outer-decoy-
// loop order -- enabling early-exit when iLoopMax < EXPECT_DECOY_SIZE.
// Storing charge allows GenerateXcorrDecoys to honour the per-query usiMaxFragCharge limit.
static std::vector<int>      s_invIdx_start;   // size: iArraySizeGlobal + 2
static std::vector<uint32_t> s_invIdx_data;    // ~480K entries typical

static void InitPrecomputedDecoyBins()
{
   s_pdNIonSeries = g_staticParams.ionInformation.iNumIonSeriesUsed;
   s_pdMaxCharge  = g_staticParams.options.iMaxFragmentCharge;
   if (s_pdMaxCharge < 1) s_pdMaxCharge = 1;

   s_pdNPerPos   = s_pdNIonSeries * s_pdMaxCharge;
   s_pdNPerDecoy = MAX_DECOY_PEP_LEN * s_pdNPerPos;

   s_preDecoyBins.assign((size_t)EXPECT_DECOY_SIZE * s_pdNPerDecoy, -1);

   const double dInvBW  = g_staticParams.dInverseBinWidth;
   const double dBinOff = g_staticParams.dOneMinusBinOffset;

   for (int i = 0; i < EXPECT_DECOY_SIZE; ++i)
   {
      for (int j = 0; j < MAX_DECOY_PEP_LEN; ++j)
      {
         const double dBion     = decoyIons[i].pdIonsN[j];
         const double dYion     = decoyIons[i].pdIonsC[j];
         const bool   bBionZero = (dBion == 0.0);
         const bool   bYionZero = (dYion == 0.0);

         for (int ii = 0; ii < s_pdNIonSeries; ++ii)
         {
            const int iWhichIonSeries = g_staticParams.ionInformation.piSelectedIonSeries[ii];

            // Replicate the skip conditions from GenerateXcorrDecoys exactly
            if (bBionZero && (iWhichIonSeries == ION_SERIES_A || iWhichIonSeries == ION_SERIES_B || iWhichIonSeries == ION_SERIES_C))
               continue;   // entries remain -1
            if (bYionZero && (iWhichIonSeries == ION_SERIES_X || iWhichIonSeries == ION_SERIES_Y || iWhichIonSeries == ION_SERIES_Z || iWhichIonSeries == ION_SERIES_Z1))
               continue;

            double dFragmentIonMass = 0.0;
            switch (iWhichIonSeries)
            {
               case ION_SERIES_A:  dFragmentIonMass = dBion - g_staticParams.massUtility.dCO;              break;
               case ION_SERIES_B:  dFragmentIonMass = dBion;                                                break;
               case ION_SERIES_C:  dFragmentIonMass = dBion + g_staticParams.massUtility.dNH3;             break;
               case ION_SERIES_X:  dFragmentIonMass = dYion + g_staticParams.massUtility.dCOminusH2;       break;
               case ION_SERIES_Y:  dFragmentIonMass = dYion;                                                break;
               case ION_SERIES_Z:  dFragmentIonMass = dYion - g_staticParams.massUtility.dNH2;             break;
               case ION_SERIES_Z1: dFragmentIonMass = dYion - g_staticParams.massUtility.dNH2 + Hydrogen_Mono; break;
               default: continue;
            }

            const int iBase = i * s_pdNPerDecoy + j * s_pdNPerPos + ii * s_pdMaxCharge;

            // Replicate the iterative charge formula from GenerateXcorrDecoys exactly,
            // including the accumulating behaviour for ctCharge >= 3.
            for (int ctCharge = 1; ctCharge <= s_pdMaxCharge; ++ctCharge)
            {
               dFragmentIonMass = (dFragmentIonMass + (ctCharge - 1.0) * PROTON_MASS) / ctCharge;
               s_preDecoyBins[iBase + ctCharge - 1] = (dFragmentIonMass > 0.0)
                  ? (int)(dFragmentIonMass * dInvBW + dBinOff)
                  : -1;
            }
         }
      }
   }

   // Build inverted index: bin -> sorted list of decoy indices.
   // The decoy-i outer loop above fills s_preDecoyBins in ascending decoy order, so
   // entries land in the data array already sorted by decoy index within each bin.
   //
   // Any bin >= iArraySizeGlobal is unreachable by any query and is excluded.
   const int iMaxBin = g_staticParams.iArraySizeGlobal;

   // Pass 1: count how many entries each bin has.
   std::vector<int> binCount(iMaxBin, 0);
   for (int i = 0; i < EXPECT_DECOY_SIZE; ++i)
   {
      const int iBase = i * s_pdNPerDecoy;
      for (int flat = 0; flat < s_pdNPerDecoy; ++flat)
      {
         int b = s_preDecoyBins[iBase + flat];
         if (b >= 0 && b < iMaxBin)
            binCount[b]++;
      }
   }

   // Pass 2: prefix-sum to build CSR start array.
   s_invIdx_start.resize(iMaxBin + 2, 0);
   for (int b = 0; b < iMaxBin; ++b)
      s_invIdx_start[b + 1] = s_invIdx_start[b] + binCount[b];
   s_invIdx_start[iMaxBin + 1] = s_invIdx_start[iMaxBin];  // sentinel

   // Pass 3: fill data array; reuse binCount as a per-bin write cursor.
   // Each entry packs ctCharge (high 16 bits) and decoy_i (low 16 bits).
   // ctCharge is recovered from the flat index: flat % s_pdMaxCharge + 1.
   const int iTotalEntries = s_invIdx_start[iMaxBin];
   s_invIdx_data.resize(iTotalEntries);
   std::fill(binCount.begin(), binCount.end(), 0);

   for (int i = 0; i < EXPECT_DECOY_SIZE; ++i)
   {
      const int iBase = i * s_pdNPerDecoy;
      for (int flat = 0; flat < s_pdNPerDecoy; ++flat)
      {
         int b = s_preDecoyBins[iBase + flat];
         if (b >= 0 && b < iMaxBin)
         {
            const int ctCharge = flat % s_pdMaxCharge + 1;
            s_invIdx_data[s_invIdx_start[b] + binCount[b]] =
               ((uint32_t)ctCharge << 16) | (uint16_t)i;
            binCount[b]++;
         }
      }
   }

   // Record what this table was actually built from, so GenerateXcorrDecoys() can catch
   // (rather than silently score against) a later param change in the same process.
   s_dFingerprintInvBW  = dInvBW;
   s_dFingerprintBinOff = dBinOff;
}


// --- Intensity-score (cosine) e-value decoy table, Phase 3p of docs/20260903_IntensityScore_design.md ---
// The same EXPECT_DECOY_SIZE synthetic decoy peptides as the xcorr e-value (decoyIons[]), but
// scored with the shrunk cosine instead of xcorr: each decoy carries a FLAT predicted pattern
// (sqrt relative intensity 1.0 on every z1 b/y ion, 0 on z2 ions -- which still count toward
// |o| and the matched count for a 3+ spectrum, exactly as CometIntensityStore::Score() counts
// unpredicted ladder slots). The flat pattern is the baseline; a Carafe-predicted decoy set
// would replace fWeight per ion (and the per-decoy |p|^2) without changing the scoring loop.
//
// Same inverted-index trick as GenerateXcorrDecoys(): dot, |o|^2 and the matched count only
// involve ladder slots with a NONZERO observed value, so one scan of the spectrum's nonzero
// bins scattering to the decoys with an ion in that bin gives all three for every decoy.
struct IntenDecoyIon
{
   uint16_t uiDecoy;
   uint8_t  ucCharge;   // fragment charge 1 or 2
   float    fWeight;    // predicted sqrt relative intensity
};

static std::once_flag s_intenDecoyOnce;
static std::vector<int>           s_intenStart;       // CSR: bin -> s_intenData range (size iArraySizeGlobal + 1)
static std::vector<IntenDecoyIon> s_intenData;        // entries within a bin ascend by decoy index
static std::vector<double>        s_intenPredNorm2[3]; // [maxZ] per decoy: sum of fWeight^2 over ions with charge <= maxZ
static double s_dIntenInvBW  = 0.0;                   // fingerprint of the params the table was built from
static double s_dIntenBinOff = 0.0;
static double s_dIntenMinMz  = 0.0;
static double s_dIntenMaxMz  = 0.0;
static bool   s_bIntenHasB = false;
static bool   s_bIntenHasY = false;

static void InitIntensityDecoys()
{
   const double dInvBW  = g_staticParams.dInverseBinWidth;
   const double dBinOff = g_staticParams.dOneMinusBinOffset;
   const int iMaxBin    = g_staticParams.iArraySizeGlobal;
   // intensity_score_min_mz applies to the decoys exactly as to real candidates: sub-floor
   // ions are left out of the table, hence out of dot, |o|, m and |p| alike
   const int iMinBin = (g_staticParams.options.dIntensityScoreMinMz > 0.0)
      ? (int)(g_staticParams.options.dIntensityScoreMinMz * dInvBW + dBinOff) : 0;
   const int iCeilBin = (g_staticParams.options.dIntensityScoreMaxMz > 0.0)
      ? (int)(g_staticParams.options.dIntensityScoreMaxMz * dInvBW + dBinOff) : iMaxBin;

   for (int ii = 0; ii < g_staticParams.ionInformation.iNumIonSeriesUsed; ++ii)
   {
      if (g_staticParams.ionInformation.piSelectedIonSeries[ii] == ION_SERIES_B)
         s_bIntenHasB = true;
      else if (g_staticParams.ionInformation.piSelectedIonSeries[ii] == ION_SERIES_Y)
         s_bIntenHasY = true;
   }

   // visit(bin, decoy, charge, weight) for every b/y ion of every decoy with a usable bin
   auto forEachIon = [&](auto&& visit)
   {
      for (int i = 0; i < EXPECT_DECOY_SIZE; ++i)
      {
         for (int j = 0; j < MAX_DECOY_PEP_LEN; ++j)
         {
            for (int iSeries = 0; iSeries < 2; ++iSeries)
            {
               if ((iSeries == 0 && !s_bIntenHasB) || (iSeries == 1 && !s_bIntenHasY))
                  continue;
               const double dMass1 = (iSeries == 0) ? decoyIons[i].pdIonsN[j] : decoyIons[i].pdIonsC[j];
               if (dMass1 <= 0.0)
                  continue;
               for (int ctCharge = 1; ctCharge <= 2; ++ctCharge)
               {
                  const double dMz = (dMass1 + (ctCharge - 1.0) * PROTON_MASS) / ctCharge;
                  const int iBin = (int)(dMz * dInvBW + dBinOff);
                  if (iBin > 0 && iBin >= iMinBin && iBin <= iCeilBin && iBin < iMaxBin)
                     visit(iBin, i, ctCharge, ctCharge == 1 ? 1.0f : 0.0f);
               }
            }
         }
      }
   };

   std::vector<int> binCount(iMaxBin, 0);
   forEachIon([&](int iBin, int, int, float) { binCount[iBin]++; });

   s_intenStart.assign(iMaxBin + 1, 0);
   for (int b = 0; b < iMaxBin; ++b)
      s_intenStart[b + 1] = s_intenStart[b] + binCount[b];
   s_intenData.resize(s_intenStart[iMaxBin]);

   for (int z = 1; z <= 2; ++z)
      s_intenPredNorm2[z].assign(EXPECT_DECOY_SIZE, 0.0);
   std::fill(binCount.begin(), binCount.end(), 0);
   forEachIon([&](int iBin, int iDecoy, int iCharge, float fWeight)
   {
      s_intenData[s_intenStart[iBin] + binCount[iBin]++] = { (uint16_t)iDecoy, (uint8_t)iCharge, fWeight };
      for (int z = iCharge; z <= 2; ++z)
         s_intenPredNorm2[z][iDecoy] += (double)fWeight * fWeight;
   });

   s_dIntenInvBW  = dInvBW;
   s_dIntenBinOff = dBinOff;
   s_dIntenMinMz  = g_staticParams.options.dIntensityScoreMinMz;
   s_dIntenMaxMz  = g_staticParams.options.dIntensityScoreMaxMz;
}


CometPostAnalysis::CometPostAnalysis()
{
}


CometPostAnalysis::~CometPostAnalysis()
{
}


bool CometPostAnalysis::PostAnalysis(ThreadPool* tp, const vector<Query*>& queries)
{
   bool bSucceeded = true;

   //Reuse existing ThreadPool
   ThreadPool *pPostAnalysisThreadPool = tp;

   for (int i=0; i<(int)queries.size(); ++i)
   {
      if (queries.at(i)->iMatchPeptideCount > 0 || queries.at(i)->iDecoyMatchPeptideCount > 0)
      {
         PostAnalysisThreadData* pThreadData = new PostAnalysisThreadData(i, &queries);

         pPostAnalysisThreadPool->doJob(std::bind(PostAnalysisThreadProc, pThreadData, pPostAnalysisThreadPool));

         pThreadData = NULL;
         bSucceeded = !g_cometStatus.IsError() && !g_cometStatus.IsCancel();
         if (!bSucceeded)
         {
            break;
         }
      }
   }

   // Wait for active post analysis threads to complete processing.

   pPostAnalysisThreadPool->wait_on_threads();
   
   pPostAnalysisThreadPool = NULL;

   // Check for errors one more time since there might have been an error
   // while we were waiting for the threads.
   if (bSucceeded)
   {
      bSucceeded = !g_cometStatus.IsError() && !g_cometStatus.IsCancel();
   }

   return bSucceeded;
}


void CometPostAnalysis::PostAnalysisThreadProc(PostAnalysisThreadData *pThreadData,
                                               ThreadPool* tp)
{
   (void)tp; // suppress unused parameter warning

   int iQueryIndex = pThreadData->iQueryIndex;
   Query* pQuery = pThreadData->pQueries->at(iQueryIndex);

   AnalyzeSP(pQuery);

   // Calculate E-values if necessary.
   // Only time to not calculate E-values is for .out/.sqt output only and
   // user decides to not replace Sp score with E-values
   if (g_staticParams.options.bPrintExpectScore
         || g_staticParams.options.bOutputPepXMLFile
         || g_staticParams.options.bOutputPercolatorFile
         || g_staticParams.options.bOutputTxtFile)
   {
      if (pQuery->iMatchPeptideCount > 0 || pQuery->iDecoyMatchPeptideCount > 0)
         CalculateEValue(pQuery, false);
   }

   // this has to happen after AnalyzeSP as results are sorted in that fn
   CalculateDeltaCn(pQuery);

   // Calculate A-Score if specified and peptide has phospho mod
   if ((g_staticParams.options.iPrintAScoreProScore == -1 || g_staticParams.options.iPrintAScoreProScore > 0)
      && pQuery->_pResults[0].cHasVariableMod == HasVariableModType_AScorePro)
   {
      bool bHasTerminalVariableMod = false;

      // also skip AScore if peptide has a teriminal modification until I can figure out how
      // to handle that properly
      if (pQuery->_pResults[0].piVarModSites[pQuery->_pResults[0].usiLenPeptide] != 0
         || pQuery->_pResults[0].piVarModSites[pQuery->_pResults[0].usiLenPeptide + 1] != 0)
      {
         bHasTerminalVariableMod = true;
      }

      if (!bHasTerminalVariableMod)
         CalculateAScorePro(pQuery, g_AScoreInterface);
   }


   delete pThreadData;
   pThreadData = NULL;
}


void CometPostAnalysis::CalculateDeltaCnsAndRank(Results* pOutput,
                                                 int iNumPrintLines)
{
   // extend 1 past iNumPeptideOutputLines need for deltaCn calculation of last entry
   if (iNumPrintLines > g_staticParams.options.iNumPeptideOutputLines + 1)
      iNumPrintLines = g_staticParams.options.iNumPeptideOutputLines + 1;

   int iMinLength = 999;
   for (int i = 0; i < iNumPrintLines; ++i)
   {
      int iLen = (int)strlen(pOutput[i].szPeptide);
      if (iLen == 0)
         break;
      if (iLen < iMinLength)
         iMinLength = iLen;
   }

   unsigned int usiRankXcorr = 1;

   int iLastEntry = 0;
   for (int iWhichResult = 0; iWhichResult < iNumPrintLines; ++iWhichResult)
      if (PrimaryScore(pOutput[iWhichResult]) > FLOAT_ZERO)
         iLastEntry = iWhichResult;

   for (int iWhichResult = 0; iWhichResult < iNumPrintLines; ++iWhichResult)
   {
      int j;
      bool bNoDeltaCnYet = true;
      double dDeltaCn = 0.0;       // this is deltaCn between top hit and peptide in list (or next dissimilar peptide)

      for (j = iWhichResult + 1; j < iNumPrintLines + 1; ++j)
      {
         if (j < g_staticParams.options.iNumStored)
         {
            // very poor way of calculating peptide similarity but it's what we have for now
            int iDiffCt = 0;

            if (!g_staticParams.options.bExplicitDeltaCn)
            {
               for (int k = 0; k < iMinLength; ++k)
               {
                  // I-L and Q-K are same for purposes here
                  if (pOutput[iWhichResult].szPeptide[k] != pOutput[j].szPeptide[k])
                  {
                     if (!((pOutput[iWhichResult].szPeptide[k] == 'K' || pOutput[iWhichResult].szPeptide[k] == 'Q')
                        && (pOutput[j].szPeptide[k] == 'K' || pOutput[j].szPeptide[k] == 'Q'))
                        && !((pOutput[iWhichResult].szPeptide[k] == 'I' || pOutput[iWhichResult].szPeptide[k] == 'L')
                           && (pOutput[j].szPeptide[k] == 'I' || pOutput[j].szPeptide[k] == 'L')))
                     {
                        iDiffCt++;
                     }
                  }
               }
            }

            // calculate deltaCn only if sequences are less than 0.75 similar
            if (g_staticParams.options.bExplicitDeltaCn || ((double)(iMinLength - iDiffCt) / iMinLength) < 0.75)
            {
               if (PrimaryScore(pOutput[iWhichResult]) > FLOAT_ZERO && PrimaryScore(pOutput[j]) > FLOAT_ZERO)
                  dDeltaCn = 1.0 - (PrimaryScore(pOutput[j]) / PrimaryScore(pOutput[iWhichResult]));
               else if (PrimaryScore(pOutput[iWhichResult]) > 0.0 && PrimaryScore(pOutput[j]) < 0.0)
                  dDeltaCn = 0.0;
               else
                  dDeltaCn = 0.0;

               bNoDeltaCnYet = false;

               break;
            }
         }
      }

      if (bNoDeltaCnYet || iNumPrintLines == 1)
         dDeltaCn = 0.0;

      if (iWhichResult > 0 && !isEqual(PrimaryScore(pOutput[iWhichResult]), PrimaryScore(pOutput[iWhichResult - 1])))
         usiRankXcorr++;

      double dLastDeltaCn = 1.0;  // this is deltaCn between first and last peptide in output list

      if (g_staticParams.options.bExportAdditionalScoresPepXML)
      {
         if (PrimaryScore(pOutput[iWhichResult]) > FLOAT_ZERO && PrimaryScore(pOutput[iLastEntry]) > FLOAT_ZERO)
            dLastDeltaCn = 1.0 - (PrimaryScore(pOutput[iLastEntry]) / PrimaryScore(pOutput[iWhichResult]));
         else if (PrimaryScore(pOutput[iWhichResult]) > 0.0 && PrimaryScore(pOutput[iLastEntry]) < 0.0)
            dLastDeltaCn = 0.0;
         else
            dLastDeltaCn = 0.0;
      }

      pOutput[iWhichResult].fDeltaCn = (float)dDeltaCn;
      pOutput[iWhichResult].fLastDeltaCn = (float)dLastDeltaCn;
      pOutput[iWhichResult].usiRankXcorr = usiRankXcorr;
   }
}


// Thread-local overload: accepts Query* directly, no g_pvQuery access.
void CometPostAnalysis::CalculateDeltaCn(Query* pQuery)
{
   // After ProcessResults for targets
   CalculateDeltaCnsAndRank(pQuery->_pResults, pQuery->iMatchPeptideCount);

   // After ProcessResults for decoys (if any)
   if (g_staticParams.options.iDecoySearch == 2)
      CalculateDeltaCnsAndRank(pQuery->_pDecoys, pQuery->iDecoyMatchPeptideCount);
}


// Thread-local overload: accepts Query* directly, no g_pvQuery access.
void CometPostAnalysis::AnalyzeSP(Query* pQuery)
{
   // need this sort first for all iNumStored hits
   std::sort(pQuery->_pResults, pQuery->_pResults + g_staticParams.options.iNumStored, SortFnXcorr);

   int iSize = pQuery->iMatchPeptideCount;

   // Need to analyze up to iNumStored here so that Sp rank can range to this
   if (iSize > g_staticParams.options.iNumStored)
      iSize = g_staticParams.options.iNumStored;

   // Target search
   CalculateSP(pQuery->_pResults, pQuery, iSize);

   // Rank by SP score via an index permutation rather than physically sorting
   // _pResults by SP and then sorting it back to Xcorr order. isEqual() is an
   // epsilon-tolerant, non-transitive relation (a~b and b~c does not imply
   // a~c), so std::sort's result for an isEqual-tied-but-not-bitwise-identical
   // group is not actually guaranteed independent of the array's order going
   // into that sort -- a real hazard when the array has just been reordered
   // by a *different* comparator (SortFnSp) immediately beforehand. Doing the
   // rank assignment on a side index array means _pResults is sorted by
   // SortFnXcorr exactly once for this stage (matching RTS's single-pass
   // std::partial_sort(SortFnXcorr)), so there is no second Xcorr sort whose
   // outcome could depend on that intermediate SP-order detour.
   if (iSize > 0)
   {
      std::vector<int> viSpOrder(iSize);
      for (int ii = 0; ii < iSize; ++ii)
         viSpOrder[ii] = ii;

      std::sort(viSpOrder.begin(), viSpOrder.end(),
         [pQuery](int a, int b)
         {
            return SortFnSp(pQuery->_pResults[a], pQuery->_pResults[b]);
         });

      pQuery->_pResults[viSpOrder[0]].usiRankSp = 1;

      for (int ii=1; ii<iSize; ++ii)
      {
         // Determine score rankings
         if (isEqual(pQuery->_pResults[viSpOrder[ii]].fScoreSp, pQuery->_pResults[viSpOrder[ii-1]].fScoreSp))
            pQuery->_pResults[viSpOrder[ii]].usiRankSp = pQuery->_pResults[viSpOrder[ii-1]].usiRankSp;
         else
            pQuery->_pResults[viSpOrder[ii]].usiRankSp = pQuery->_pResults[viSpOrder[ii-1]].usiRankSp + 1;
      }
   }

   // _pResults is still in the Xcorr order from the sort above -- no second
   // SortFnXcorr sort needed here.

   // if mod search, now sort peptides with same score but different mod locations
   if (g_staticParams.variableModParameters.bVarModSearch)
   {
      for (int ii=0; ii<iSize; ++ii)
      {
         int j=ii+1;

         // increment j if fXcorr is same and peptide is the same; this implies multiple
         // different mod forms of this peptide
         while (j<iSize && (PrimaryScore(pQuery->_pResults[j]) == PrimaryScore(pQuery->_pResults[ii]))
               && !strcmp(pQuery->_pResults[j].szPeptide,  pQuery->_pResults[ii].szPeptide))
         {
            j++;
         }

         if (j>ii+1)
         {
            std::sort(pQuery->_pResults + ii, pQuery->_pResults + j, SortFnMod);
         }

         ii=j-1;
      }
   }

   // Repeat for decoy search
   if (g_staticParams.options.iDecoySearch == 2)
   {
      // need this sort first for all iNumStored hits
      std::sort(pQuery->_pDecoys, pQuery->_pDecoys + g_staticParams.options.iNumStored, SortFnXcorr);

      iSize = pQuery->iDecoyMatchPeptideCount;

      // Must match the target branch's cap (iNumStored, not iNumPeptideOutputLines) above --
      // iNumStored is deliberately sized larger than iNumPeptideOutputLines (see
      // CometSearchManager.cpp), so capping decoys to the smaller value here ranked them
      // over a systematically truncated pool relative to targets, compressing decoy sp_rank.
      if (iSize > g_staticParams.options.iNumStored)
         iSize = g_staticParams.options.iNumStored;

      CalculateSP(pQuery->_pDecoys, pQuery, iSize);

      // See the matching target-branch block above for why this ranks via an
      // index permutation instead of a destructive sort-by-SP-then-back-to-
      // Xcorr round trip.
      if (iSize > 0)
      {
         std::vector<int> viSpOrder(iSize);
         for (int ii = 0; ii < iSize; ++ii)
            viSpOrder[ii] = ii;

         std::sort(viSpOrder.begin(), viSpOrder.end(),
            [pQuery](int a, int b)
            {
               return SortFnSp(pQuery->_pDecoys[a], pQuery->_pDecoys[b]);
            });

         pQuery->_pDecoys[viSpOrder[0]].usiRankSp = 1;

         for (int ii=1; ii<iSize; ++ii)
         {
            // Determine score rankings
            if (isEqual(pQuery->_pDecoys[viSpOrder[ii]].fScoreSp, pQuery->_pDecoys[viSpOrder[ii-1]].fScoreSp))
               pQuery->_pDecoys[viSpOrder[ii]].usiRankSp = pQuery->_pDecoys[viSpOrder[ii-1]].usiRankSp;
            else
               pQuery->_pDecoys[viSpOrder[ii]].usiRankSp = pQuery->_pDecoys[viSpOrder[ii-1]].usiRankSp + 1;
         }
      }

      // _pDecoys is still in the Xcorr order from the sort above -- no second
      // SortFnXcorr sort needed here.

      // if mod search, now sort peptides with same score but different mod locations
      if (g_staticParams.variableModParameters.bVarModSearch)
      {
         for (int ii=0; ii<iSize; ++ii)
         {
            int j=ii+1;

            while (j<iSize && (PrimaryScore(pQuery->_pDecoys[j]) == PrimaryScore(pQuery->_pDecoys[ii]))
                  && !strcmp(pQuery->_pDecoys[j].szPeptide, pQuery->_pDecoys[ii].szPeptide))
            {
               j++;
            }

            if (j>ii+1)
            {
               std::sort(pQuery->_pDecoys + ii, pQuery->_pDecoys + j, SortFnMod);
            }

            ii=j-1;
         }
      }
   }
}


// Thread-local overload: accepts Query* directly, no g_pvQuery access.
void CometPostAnalysis::CalculateSP(Results* pOutput,
                                    Query* pQuery,
                                    int iSize)
{
   int i;
   double pdAAforward[MAX_PEPTIDE_LEN];
   double pdAAreverse[MAX_PEPTIDE_LEN];
   IonSeriesStruct ionSeries[9];

   int  _iSizepiVarModSites = sizeof(int) * MAX_PEPTIDE_LEN_P2;

   for (i = 0; i < iSize; ++i)
   {
      if (g_staticParams.iDbType == DbType::FASTA_DB)
      {
         // hijack here to make protein vector unique
         if (pOutput[i].pWhichProtein.size() > 1)
         {
            sort(pOutput[i].pWhichProtein.begin(), pOutput[i].pWhichProtein.end(), ProteinEntryCmp);

            // erase duplicate proteins in the list
            comet_fileoffset_t lPrev = 0;
            for (std::vector<ProteinEntryStruct>::iterator it = pOutput[i].pWhichProtein.begin(); it != pOutput[i].pWhichProtein.end(); )
            {
               if ((*it).lWhichProtein == lPrev)
                  it = pOutput[i].pWhichProtein.erase(it);
               else
               {
                  lPrev = (*it).lWhichProtein;
                  ++it;
               }
            }
         }

         if (g_staticParams.options.iDecoySearch && pOutput[i].pWhichDecoyProtein.size() > 1)
         {
            sort(pOutput[i].pWhichDecoyProtein.begin(), pOutput[i].pWhichDecoyProtein.end(), ProteinEntryCmp);

            comet_fileoffset_t lPrev = 0;
            for (std::vector<ProteinEntryStruct>::iterator it = pOutput[i].pWhichDecoyProtein.begin(); it != pOutput[i].pWhichDecoyProtein.end(); )
            {
               if ((*it).lWhichProtein == lPrev)
                  it = pOutput[i].pWhichDecoyProtein.erase(it);
               else
               {
                  lPrev = (*it).lWhichProtein;
                  ++it;
               }
            }
         }
      }

      if (ResultIsReportable(pOutput[i])) // take care of possible edge case
      {
         int  ii;
         int  ctCharge;
         double dFragmentIonMass = 0.0;
         double dConsec = 0.0;
         double dBion = g_staticParams.precalcMasses.dNtermProton;
         double dYion = g_staticParams.precalcMasses.dCtermOH2Proton;

         // recalculate dCalcPepMass here for deterministic mass, done only for FASTA DB 
         double dCalcPepMass = g_staticParams.precalcMasses.dNtermProton + g_staticParams.precalcMasses.dCtermOH2Proton - PROTON_MASS;

         double dTmpIntenMatch = 0.0;

         unsigned short usiMatchedFragmentIonCt = 0;
         unsigned short usiMaxFragCharge;

         // if no variable mods are used in search, clear piVarModSites here
         if (!g_staticParams.variableModParameters.bVarModSearch)
            memset(pOutput[i].piVarModSites, 0, _iSizepiVarModSites);

         usiMaxFragCharge = pQuery->_spectrumInfoInternal.usiMaxFragCharge;

         if (pOutput[i].cPrevAA == '-' || pOutput[i].bClippedM)
         {
            dBion += g_staticParams.staticModifications.dAddNterminusProtein;
            if (g_staticParams.iDbType == DbType::FASTA_DB)  // no need to recalc pepmass for indexed DBs
               dCalcPepMass += g_staticParams.staticModifications.dAddNterminusProtein;
         }
         if (pOutput[i].cNextAA == '-')
         {
            dYion += g_staticParams.staticModifications.dAddCterminusProtein;
            if (g_staticParams.iDbType == DbType::FASTA_DB)
               dCalcPepMass += g_staticParams.staticModifications.dAddCterminusProtein;
         }

         if (g_staticParams.variableModParameters.bVarModSearch
            && (pOutput[i].piVarModSites[pOutput[i].usiLenPeptide] > 0))
         {
            dBion += g_staticParams.variableModParameters.varModList[pOutput[i].piVarModSites[pOutput[i].usiLenPeptide] - 1].dVarModMass;
            if (g_staticParams.iDbType == DbType::FASTA_DB)
               dCalcPepMass += g_staticParams.variableModParameters.varModList[pOutput[i].piVarModSites[pOutput[i].usiLenPeptide] - 1].dVarModMass;
         }

         if (g_staticParams.variableModParameters.bVarModSearch
            && (pOutput[i].piVarModSites[pOutput[i].usiLenPeptide + 1] > 0))
         {
            dYion += g_staticParams.variableModParameters.varModList[pOutput[i].piVarModSites[pOutput[i].usiLenPeptide + 1] - 1].dVarModMass;
            if (g_staticParams.iDbType == DbType::FASTA_DB)
               dCalcPepMass += g_staticParams.variableModParameters.varModList[pOutput[i].piVarModSites[pOutput[i].usiLenPeptide + 1] - 1].dVarModMass;
         }

         for (ii = 0; ii < g_staticParams.ionInformation.iNumIonSeriesUsed; ++ii)
         {
            int iii;

            for (iii = 1; iii <= usiMaxFragCharge; ++iii)
               ionSeries[g_staticParams.ionInformation.piSelectedIonSeries[ii]].bPreviousMatch[iii] = 0;
         }

         int iCountNLB[VMODS][MAX_PEPTIDE_LEN];  // sum/count of # of varmods counting from n-term at each residue position
         int iCountNLY[VMODS][MAX_PEPTIDE_LEN];  // sum/count of # of varmods counting from c-term at each position

         if (g_staticParams.variableModParameters.bUseFragmentNeutralLoss)
         {
            for (int x = 0; x < VMODS; x++)
            {
               memset(iCountNLB[x], 0, sizeof(int) * MAX_PEPTIDE_LEN);
               memset(iCountNLY[x], 0, sizeof(int) * MAX_PEPTIDE_LEN);
            }
         }

         // Generate pdAAforward for _pResults[0].szPeptide.
         int iLenMinus1 = pOutput[i].usiLenPeptide - 1;
         for (ii = 0; ii < iLenMinus1; ++ii)
         {
            int iPos = iLenMinus1 - ii;

            if (g_staticParams.variableModParameters.bUseFragmentNeutralLoss)
            {
               if (ii > 0)
               {
                  for (int x = 0; x < VMODS; x++)
                  {
                     iCountNLB[x][ii] = iCountNLB[x][ii - 1]; // running sum/count of # of var mods contained at position i
                     iCountNLY[x][ii] = iCountNLY[x][ii - 1]; // running sum/count of # of var mods contained at position i (R to L in sequence)
                  }
               }
            }

            dBion += g_staticParams.massUtility.pdAAMassFragment[(int)pOutput[i].szPeptide[ii]];
            dYion += g_staticParams.massUtility.pdAAMassFragment[(int)pOutput[i].szPeptide[iPos]];
            if (g_staticParams.iDbType == DbType::FASTA_DB)
               dCalcPepMass += g_staticParams.massUtility.pdAAMassParent[(int)pOutput[i].szPeptide[ii]];

            if (g_staticParams.variableModParameters.bVarModSearch)
            {
               if (pOutput[i].piVarModSites[ii] != 0)
               {
                  dBion += pOutput[i].pdVarModSites[ii];
                  if (g_staticParams.iDbType == DbType::FASTA_DB)
                     dCalcPepMass += pOutput[i].pdVarModSites[ii];

                  int iMod = pOutput[i].piVarModSites[ii];

                  if (iMod > 0 && iMod < COMPOUNDMODS_OFFSET)
                  {
                     if (g_staticParams.options.bScaleFragmentNL)
                        iCountNLB[iMod - 1][ii] += 1;
                     else
                        iCountNLB[iMod - 1][ii] = 1;
                  }
               }

               if (pOutput[i].piVarModSites[iPos] != 0)
               {
                  dYion += pOutput[i].pdVarModSites[iPos];

                  int iMod = pOutput[i].piVarModSites[iPos];

                  if (iMod > 0 && iMod < COMPOUNDMODS_OFFSET)
                  {
                     if (g_staticParams.options.bScaleFragmentNL)
                        iCountNLY[iMod - 1][ii] += 1;
                     else
                        iCountNLY[iMod - 1][ii] = 1;
                  }
               }
            }

            pdAAforward[ii] = dBion;
            pdAAreverse[ii] = dYion;
         }

         // Add last amino acid mass as above loop stops before peptide length minus 1
         dCalcPepMass += g_staticParams.massUtility.pdAAMassParent[(int)pOutput[i].szPeptide[iLenMinus1]];
         if (g_staticParams.iDbType == DbType::FASTA_DB && g_staticParams.variableModParameters.bVarModSearch && pOutput[i].piVarModSites[iLenMinus1] != 0)
            dCalcPepMass += pOutput[i].pdVarModSites[iLenMinus1];

         int iMax = pQuery->_spectrumInfoInternal.iArraySize / SPARSE_MATRIX_SIZE;

         for (ctCharge = 1; ctCharge <= usiMaxFragCharge; ++ctCharge)
         {
            for (ii = 0; ii < g_staticParams.ionInformation.iNumIonSeriesUsed; ++ii)
            {
               int iWhichIonSeries = g_staticParams.ionInformation.piSelectedIonSeries[ii];

               // As both _pdAAforward and _pdAAreverse are increasing, loop through
               // iLenPeptide-1 to complete set of internal fragment ions.
               for (int iii = 0; iii < pOutput[i].usiLenPeptide - 1; ++iii)
               {
                  // Gets fragment ion mass.
                  dFragmentIonMass = CometMassSpecUtils::GetFragmentIonMass(iWhichIonSeries, iii, ctCharge, pdAAforward, pdAAreverse);

                  if (dFragmentIonMass > FLOAT_ZERO)
                  {
                     int iFragmentIonMass = BIN(dFragmentIonMass);
                     float fSpScore;

                     double dAddConsecutive = 0.0;
                     int iAddMatchedFragment = 0;

                     fSpScore = FindSpScore(pQuery, iFragmentIonMass, iMax);

                     if (fSpScore > FLOAT_ZERO)
                     {
                        iAddMatchedFragment = 1;

                        // Simple sum intensity.
                        dTmpIntenMatch += fSpScore;

                        // Increase score for consecutive fragment ion series matches.
                        if (ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge])
                           dAddConsecutive = 0.075;

                        ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge] = 1;
                     }
                     else
                     {
                        ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge] = 0;
                     }

                     if (g_staticParams.variableModParameters.bUseFragmentNeutralLoss)
                     {
                        for (int iMod = 0; iMod < VMODS; iMod++)
                        {
                           for (int iWhichNL = 0; iWhichNL < 2; ++iWhichNL)
                           {
                              if (iWhichIonSeries <= 2)  // abc ions
                              {
                                 if (iCountNLB[iMod][iii] > 0)
                                 {
                                    int iScaleFactor = iCountNLB[iMod][iii];
                                    double dNewMass;

                                    if (iWhichNL == 0)
                                    {
                                       if (g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss == 0.0)
                                          continue;
                                       dNewMass = dFragmentIonMass - (iScaleFactor * g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss / ctCharge);
                                    }
                                    else
                                    {
                                       if (g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss2 == 0.0)
                                          continue;
                                       dNewMass = dFragmentIonMass - (iScaleFactor * g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss2 / ctCharge);
                                    }

                                    if (dNewMass >= 0)
                                    {
                                       int iFragmentIonMass = BIN(dNewMass);

                                       fSpScore = FindSpScore(pQuery, iFragmentIonMass, iMax);

                                       if (fSpScore > FLOAT_ZERO)
                                       {
                                          iAddMatchedFragment = 1;

                                          // Simple sum intensity.
                                          dTmpIntenMatch += fSpScore;

                                          // Increase score for consecutive fragment ion series matches.
                                          if (ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge])
                                             dAddConsecutive = 0.075;

                                          ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge] = 1;
                                       }
                                       else
                                       {
                                          ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge] = 0;
                                       }
                                    }
                                 }
                              }
                              else // xyz ions
                              {
                                 if (iCountNLY[iMod][iii] > 0)
                                 {
                                    int iScaleFactor = iCountNLY[iMod][iii];
                                    double dNewMass;

                                    if (iWhichNL == 0)
                                    {
                                       if (g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss == 0.0)
                                          continue;
                                       dNewMass = dFragmentIonMass - (iScaleFactor * g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss / ctCharge);
                                    }
                                    else
                                    {
                                       if (g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss2 == 0.0)
                                          continue;
                                       dNewMass = dFragmentIonMass - (iScaleFactor * g_staticParams.variableModParameters.varModList[iMod].dNeutralLoss2 / ctCharge);
                                    }

                                    if (dNewMass >= 0)
                                    {
                                       int iFragmentIonMass = BIN(dNewMass);

                                       fSpScore = FindSpScore(pQuery, iFragmentIonMass, iMax);

                                       if (fSpScore > FLOAT_ZERO)
                                       {
                                          iAddMatchedFragment = 1;

                                          // Simple sum intensity.
                                          dTmpIntenMatch += fSpScore;

                                          // Increase score for consecutive fragment ion series matches.
                                          if (ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge])
                                             dAddConsecutive = 0.075;

                                          ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge] = 1;
                                       }
                                       else
                                       {
                                          ionSeries[iWhichIonSeries].bPreviousMatch[ctCharge] = 0;
                                       }
                                    }
                                 }
                              }
                           }
                        }
                     }

                     dConsec += dAddConsecutive;  // move this here after fragment neutral loss analysis
                     usiMatchedFragmentIonCt += iAddMatchedFragment;
                  }
               }
            }
         }

         // If searching FASTA file, recalculate peptide mass to address rounding issues
         // when adding/subtracting residues when parsing a protein sequence to get pepmass.
         if (g_staticParams.iDbType == DbType::FASTA_DB)
            pOutput[i].dPepMass = dCalcPepMass;

         pOutput[i].fScoreSp = (float)((dTmpIntenMatch * usiMatchedFragmentIonCt * (1.0 + dConsec)) /
            ((pOutput[i].usiLenPeptide - 1.0) * usiMaxFragCharge * g_staticParams.ionInformation.iNumIonSeriesUsed));
         // round Sp to 2 decimal places
         pOutput[i].fScoreSp = (float)(((int)(pOutput[i].fScoreSp * 100.0 + 0.5)) / 100.0);

         pOutput[i].usiMatchedIons = usiMatchedFragmentIonCt;
      }
   }
}


using namespace AScoreProCpp;

// Thread-local overload: accepts Query* directly, no g_pvQuery access.
void CometPostAnalysis::CalculateAScorePro(Query* pQuery,
                                           AScoreDllInterface* ascoreInterface)
{
   std::string sequence;
   double precursorMz;
   int precursorCharge;

   // Caller must have initialized the interface (CreateAScoreDllInterface()) before
   // enabling print_ascorepro_score; a null interface here means that initialization
   // was skipped for this search's iDbType/code path.
   if (ascoreInterface == nullptr)
      return;

   // sanity check here; AScorePro will segfault if peptide length is 0
   if (pQuery->_pResults[0].usiLenPeptide <= 0)
      return;

   // if specific variable mod specified, check if peptide contains that mod
   if (pQuery->_pResults[0].cHasVariableMod != HasVariableModType_AScorePro)
      return;

   precursorCharge = pQuery->_spectrumInfoInternal.usiChargeState;
   precursorMz = (pQuery->_pResults[0].dPepMass + (precursorCharge - 1) * PROTON_MASS) / precursorCharge;

   // Generate peptide sequence of format "K.M0LAES1DDSGDEES1VSQTDK.T" where the mod char is the mod #
   sequence = pQuery->_pResults[0].cPrevAA + std::string(".");
   for (int i = 0; i < pQuery->_pResults[0].usiLenPeptide; ++i)
   {
      sequence += pQuery->_pResults[0].szPeptide[i];

      if (g_staticParams.variableModParameters.bVarModSearch && pQuery->_pResults[0].piVarModSites[i] != 0)
      {
         if (pQuery->_pResults[0].piVarModSites[i] > 0)
         {
            sequence += std::to_string(pQuery->_pResults[0].piVarModSites[i]);
         }
         else
         {
            sequence += "?";    // PEFF:  no clue how to specify mod encoding
         }
      }
   }
   sequence += std::string(".") + pQuery->_pResults[0].cNextAA;

   // Calculate AScore using the DLL interface
   AScoreOutput result = ascoreInterface->CalculateScoreWithOptions(sequence,
      pQuery->vRawFragmentPeakMassIntensity, precursorMz, precursorCharge, g_AScoreOptions);

   if (!result.peptides.empty())
   {
      pQuery->_pResults[0].fAScorePro = (float)result.peptides[0].getScore();

      if (pQuery->_pResults[0].fAScorePro >= ASCORE_CUTOFF_TO_ACCEPT)
      {
         // set piVarModSites and pdVarModSites based on AScore localized peptide
         memset(pQuery->_pResults[0].piVarModSites, 0, (unsigned short)(sizeof(int) * MAX_PEPTIDE_LEN_P2));
         memset(pQuery->_pResults[0].pdVarModSites, 0, (unsigned short)(sizeof(double) * MAX_PEPTIDE_LEN_P2));

         std::string sPeptide = result.peptides[0].toString();

         // Extract the peptide portion (between the two dots)
         size_t firstDot = sPeptide.find('.');
         size_t lastDot = sPeptide.rfind('.');
         std::string peptide = sPeptide.substr(firstDot + 1, lastDot - firstDot - 1);

         int position = 0; // position within peptide
         int iPosMinus1 = 0;
         for (size_t i = 0; i < peptide.size();)
         {
            if (std::isalpha(peptide[i]))
            {
               position++;
               i++;
            }
            else if (std::isdigit(peptide[i]))
            {
               size_t j = i;
               while (j < peptide.size() && std::isdigit(peptide[j]))
               {
                  j++;
               }

               int modIndex = std::stoi(peptide.substr(i, j - i));

               if (modIndex < 0 || modIndex > VMODS)
               {
                  std::cerr << "Error: (1) AScorePro returned invalid modification index " << modIndex << " in peptide " << sPeptide << std::endl;
                  return;
               }

               iPosMinus1 = position - 1;
               if (iPosMinus1 >= 0 && iPosMinus1 < MAX_PEPTIDE_LEN)
               {
                  pQuery->_pResults[0].piVarModSites[iPosMinus1] = modIndex;
                  pQuery->_pResults[0].pdVarModSites[iPosMinus1] = g_staticParams.variableModParameters.varModList[modIndex - 1].dVarModMass;
               }
               else
               {
                  std::cerr << "Error: (2) AScorePro returned invalid modification position " << (iPosMinus1) << " in peptide " << sPeptide << std::endl;
                  return;
               }

               i = j;
            }
            else
            {
               i++;
            }
         }

         // Report site score as a string composed of space separated "position:score" pairs
         pQuery->_pResults[0].sAScoreProSiteScores.clear();
         int iPosition;
         double dScore;
         char szBuffer[32];

         for (size_t i = 0; i < result.sites.size(); ++i)
         {
            iPosition = result.sites[i].getPosition();
            dScore = result.sites[i].getScore();

            snprintf(szBuffer, sizeof(szBuffer), "%.2f", dScore);

            if (i > 0)
               pQuery->_pResults[0].sAScoreProSiteScores += " ";
            pQuery->_pResults[0].sAScoreProSiteScores += std::to_string(iPosition) + ":" + szBuffer;
         }
      }
      else
      {
         pQuery->_pResults[0].sAScoreProSiteScores = "";
      }
   }
}


bool CometPostAnalysis::ProteinEntryCmp(const struct ProteinEntryStruct& a,
   const struct ProteinEntryStruct& b)
{
   if (a.lWhichProtein == b.lWhichProtein)
      return a.iStartResidue < b.iStartResidue;
   else
      return a.lWhichProtein < b.lWhichProtein;
}


bool CometPostAnalysis::SortFnSp(const Results& a,
   const Results& b)
{
   // isEqual (not raw >) must be checked first: usiRankSp assignment groups
   // consecutive entries via isEqual, so the sort's own notion of "tied" has
   // to match or near-tied-but-not-bitwise-identical scores would be ordered
   // by the tiny float delta instead of falling through to the deterministic
   // peptide/mod-state tie-break, making sp_rank order-dependent across runs.
   if (isEqual(a.fScoreSp, b.fScoreSp))
   {
      int iCmp = strcmp(a.szPeptide, b.szPeptide);

      if (iCmp < 0)
         return true;
      else if (iCmp > 0)
         return false;
      else  // same peptide, check mod state
      {
         // Must be a.usiLenPeptide + 2 (this peptide's own length), matching
         // SortFnXcorr()/SortFnMod() below -- the configured peptideLengthRange.iEnd is
         // whatever max length the search allows, not this peptide's actual length, so
         // ties on a peptide shorter than that max compared past its real piVarModSites
         // content, and ties on one at exactly the max could still miss the C-term slot
         // depending on how iEnd was set. Either way it made max-length/terminal-mod ties
         // order nondeterministically differently from the other two sort functions.
         for (int i = 0; i < a.usiLenPeptide + 2; ++i)
         {
            if (a.piVarModSites[i] < b.piVarModSites[i])
               return true;
            else if (a.piVarModSites[i] > b.piVarModSites[i])
               return false;
         }
      }
   }
   else if (a.fScoreSp > b.fScoreSp)
      return true;

   return false;
}


bool CometPostAnalysis::SortFnXcorr(const Results& a,
   const Results& b)
{
   // isEqual (not raw >) must be checked first; see SortFnSp for why -- the
   // usiRankXcorr assignment groups consecutive entries via isEqual, so the
   // sort has to use the same tie definition or ranks become order-dependent.
   if (isEqual(PrimaryScore(a), PrimaryScore(b)))
   {
      int iCmp = strcmp(a.szPeptide, b.szPeptide);

      if (iCmp < 0)
         return true;
      else if (iCmp > 0)
         return false;
      else  // same peptide, check mod state
      {
         for (int i = 0; i < a.usiLenPeptide + 2; ++i)
         {
            if (a.piVarModSites[i] < b.piVarModSites[i])
               return true;
            else if (a.piVarModSites[i] > b.piVarModSites[i])
               return false;
         }
      }
   }
   else if (PrimaryScore(a) > PrimaryScore(b))
      return true;

   return false;
}


bool CometPostAnalysis::SortSpecLibFnXcorrMS1(const SpecLibResultsMS1& a,
   const SpecLibResultsMS1& b)
{
   if (a.fDotProduct > b.fDotProduct)
      return true;
   else
      return false;
}


bool CometPostAnalysis::SortFnMod(const Results& a,
   const Results& b)
{
   // must compare character at a time
   // actually not sure why strcmp doesn't work
   // as piVarModSites is a char array
   for (int i = 0; i < a.usiLenPeptide + 2; ++i)
   {
      if (a.piVarModSites[i] < b.piVarModSites[i])
         return true;
      else if (a.piVarModSites[i] > b.piVarModSites[i])
         return false;
   }

   return false;
}


void CometPostAnalysis::LinearRegression(int* piHistogram,
   double* slope,
   double* intercept,
   int* iMaxXcorr,
   int* iStartXcorr,
   int* iNextXcorr)
{
   double Sx, Sxy;      // Sum of square distances.
   double Mx, My;       // means
   double b, a;
   double SumX, SumY;   // Sum of X and Y values to calculate mean.

   double pdCumulative[HISTO_SIZE];  // Cummulative frequency at each xcorr value.
   memset(pdCumulative, 0, sizeof(pdCumulative));

   int i;
   int iNextCorr;    // 2nd best xcorr index
   int iMaxCorr = 0;   // max xcorr index
   int iStartCorr;
   int iNumPoints;

   // Find maximum correlation score index.
   for (i = HISTO_SIZE - 2; i >= 0; i--)
   {
      if (piHistogram[i] > 0)
         break;
   }
   iMaxCorr = i;

   iNextCorr = 0;
   bool bFoundFirstNonZeroEntry = false;

   for (i = 0; i < iMaxCorr; ++i)
   {
      if (piHistogram[i] == 0 && bFoundFirstNonZeroEntry && i >= 10)
      {
         // register iNextCorr if there's a histo value of 0 consecutively
         if (piHistogram[i + 1] == 0 || i + 1 == iMaxCorr)
         {
            if (i > 0)
               iNextCorr = i - 1;
            break;
         }
      }
      if (piHistogram[i] != 0)
         bFoundFirstNonZeroEntry = true;
   }

   if (i == iMaxCorr)
   {
      iNextCorr = iMaxCorr;

      if (iMaxCorr >= 10)
      {
         for (i = iMaxCorr; i >= iMaxCorr - 5; --i)
         {
            if (piHistogram[i] == 0)
            {
               iNextCorr = i;

               if (iMaxCorr <= 20)
                  break;
            }
         }
         if (iNextCorr == iMaxCorr)
            iNextCorr = iMaxCorr - 1;
      }
   }

   // Create cumulative distribution function from iNextCorr down, skipping the outliers.
   pdCumulative[iNextCorr] = piHistogram[iNextCorr];
   for (i = iNextCorr - 1; i >= 0; i--)
   {
      pdCumulative[i] = pdCumulative[i + 1] + piHistogram[i];
      if (piHistogram[i + 1] == 0)
         pdCumulative[i + 1] = 0.0;
   }

   // log10
   for (i = iNextCorr; i >= 0; i--)
   {
      piHistogram[i] = (int)pdCumulative[i];  // First store cumulative in histogram.
      if (pdCumulative[i] > 0.0)
         pdCumulative[i] = log10(pdCumulative[i]);
      else
      {
         if (pdCumulative[i + 1] > 0.0)
            pdCumulative[i] = log10(pdCumulative[i + 1]);
         else
            pdCumulative[i] = 0.0;
      }
   }

   iStartCorr = 0;
   if (iNextCorr >= 30)
      iStartCorr = (int)(iNextCorr - iNextCorr * 0.25);
   else if (iNextCorr >= 15)
      iStartCorr = (int)(iNextCorr - iNextCorr * 0.5);
   if (iStartCorr < 0)
      iStartCorr = 0;
   int iNumZeroes = 0;
   for (i = iStartCorr; i <= iNextCorr; ++i)
      if (pdCumulative[i] == 0)
         iNumZeroes++;

   iStartCorr -= iNumZeroes;

   if (iStartCorr < 0)
      iStartCorr = 0;

   Mx = My = a = b = 0.0;

   while (iStartCorr >= 0 && iNextCorr > iStartCorr + 2)
   {
      Sx = Sxy = SumX = SumY = 0.0;
      iNumPoints = 0;

      // Calculate means.
      for (i = iStartCorr; i <= iNextCorr; ++i)
      {
         if (piHistogram[i] > 0)
         {
            SumY += (float)pdCumulative[i];
            SumX += i;
            iNumPoints++;
         }
      }

      if (iNumPoints > 0)
      {
         Mx = SumX / iNumPoints;
         My = SumY / iNumPoints;
      }
      else
         Mx = My = 0.0;

      // Calculate sum of squares. Must select the same point subset as the means loop
      // above (piHistogram[i] > 0, the raw cumulative count) -- pdCumulative[i] > 0 tests
      // the *log10* of that count, which is false whenever the cumulative count is exactly
      // 1 (log10(1) == 0) even though that point has real data and was included in Mx/My,
      // silently skewing the slope on sparse histograms where such points are common.
      for (i = iStartCorr; i <= iNextCorr; ++i)
      {
         if (piHistogram[i] > 0)
         {
            double dX;
            double dY;

            dX = i - Mx;
            dY = pdCumulative[i] - My;

            Sx += dX * dX;
            Sxy += dX * dY;
         }
      }

      if (Sx > 0)
         b = Sxy / Sx;   // slope
      else
         b = 0;

      if (b < 0.0)
         break;
      else
         iStartCorr--;
   }

   a = My - b * Mx;  // y-intercept

   *slope = b;
   *intercept = a;
   *iMaxXcorr = iMaxCorr;
   *iStartXcorr = iStartCorr;
   *iNextXcorr = iNextCorr;
}


// Intensity-score e-value (Phase 3p). pQuery->iIntenHistogram already holds the shrunk cosine
// (intensity_score_m) of every real candidate scored for this spectrum (CometSearch.cpp
// XcorrScoreI); top it up to intensity_evalue_decoys entries with the flat-pattern synthetic
// decoys, fit the same log-linear cumulative tail as the xcorr e-value, and write
// dIntensityExpect for each stored result.
bool CometPostAnalysis::AddIntensityDecoys(Query* pQuery,
                                           int iLoopMax)
{
   std::call_once(s_intenDecoyOnce, InitIntensityDecoys);

   // same stale-table guard as GenerateXcorrDecoys(): a later param change in the same
   // process (RTS re-init) must fail loudly rather than score against stale bins
   bool bHasB = false;
   bool bHasY = false;
   for (int ii = 0; ii < g_staticParams.ionInformation.iNumIonSeriesUsed; ++ii)
   {
      bHasB = bHasB || g_staticParams.ionInformation.piSelectedIonSeries[ii] == ION_SERIES_B;
      bHasY = bHasY || g_staticParams.ionInformation.piSelectedIonSeries[ii] == ION_SERIES_Y;
   }
   if (!(bHasB == s_bIntenHasB && bHasY == s_bIntenHasY
      && isEqual(s_dIntenInvBW, g_staticParams.dInverseBinWidth)
      && isEqual(s_dIntenBinOff, g_staticParams.dOneMinusBinOffset)
      && isEqual(s_dIntenMinMz, g_staticParams.options.dIntensityScoreMinMz)
      && isEqual(s_dIntenMaxMz, g_staticParams.options.dIntensityScoreMaxMz)))
   {
      string strErrorMsg = " Error - intensity e-value decoy table is stale: ion series/bin width"
         " changed since it was first built in this process. Restart the process.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   const int iArraySize = pQuery->_spectrumInfoInternal.iArraySize;
   int iMaxZ = pQuery->_spectrumInfoInternal.usiMaxFragCharge;
   if (iMaxZ > 2)
      iMaxZ = 2;
   if (iMaxZ < 1)
      iMaxZ = 1;
   const double dM0 = g_staticParams.options.dIntensityScoreM0;

   thread_local static float tl_dot[EXPECT_DECOY_SIZE];
   thread_local static float tl_obsNorm2[EXPECT_DECOY_SIZE];
   thread_local static int   tl_matched[EXPECT_DECOY_SIZE];
   thread_local static double tl_predNorm2[EXPECT_DECOY_SIZE];
   memset(tl_dot, 0, iLoopMax * sizeof(float));
   memset(tl_obsNorm2, 0, iLoopMax * sizeof(float));
   memset(tl_matched, 0, iLoopMax * sizeof(int));

   // The window the real candidates were scored with (CometIntensityStore::ScanWindowBins);
   // the fixed knobs are already baked into the table, so only the per-spectrum part matters
   // here: ions outside it are skipped and |p| is recounted over the in-window ions.
   int iWinMinBin = 0;
   int iWinMaxBin = INT_MAX;
   CometIntensityStore::ScanWindowBins(pQuery, iWinMinBin, iWinMaxBin);
   const bool bWindow = g_staticParams.options.iIntensityScoreScanWindow
      && (pQuery->_spectrumInfoInternal.dScanWindowLow > 0.0 || pQuery->_spectrumInfoInternal.dScanWindowHigh > 0.0);
   const double* pdPredNorm2 = s_intenPredNorm2[iMaxZ].data();
   if (bWindow)
   {
      memset(tl_predNorm2, 0, iLoopMax * sizeof(double));
      const int iBins = (int)s_intenStart.size() - 1;
      const int bLo = std::max(iWinMinBin, 0);
      const int bHi = std::min(iWinMaxBin, iBins - 1);
      for (int b = bLo; b <= bHi; ++b)
      {
         const int kEnd = s_intenStart[b + 1];
         for (int k = s_intenStart[b]; k < kEnd; ++k)
         {
            const IntenDecoyIon& ion = s_intenData[k];
            if (ion.uiDecoy >= iLoopMax)
               break;
            if (ion.ucCharge <= iMaxZ)
               tl_predNorm2[ion.uiDecoy] += (double)ion.fWeight * ion.fWeight;
         }
      }
      pdPredNorm2 = tl_predNorm2;
   }

   const int iSpRows = iArraySize / SPARSE_MATRIX_SIZE + 1;
   const int iBins = (int)s_intenStart.size() - 1;
   for (int x = 0; x < iSpRows; ++x)
   {
      const float* row = pQuery->ppfSparseSpScoreData[x];
      if (row == nullptr)
         continue;
      const int iBase = x * SPARSE_MATRIX_SIZE;
      for (int y = 0; y < SPARSE_MATRIX_SIZE; ++y)
      {
         const float o = row[y];
         if (o == 0.0f)
            continue;
         const int b = iBase + y;
         if (b >= iArraySize || b >= iBins)
            break;
         if (b <= 0 || b < iWinMinBin)
            continue;
         if (b > iWinMaxBin)
            break;
         const int kEnd = s_intenStart[b + 1];
         for (int k = s_intenStart[b]; k < kEnd; ++k)
         {
            const IntenDecoyIon& ion = s_intenData[k];
            if (ion.uiDecoy >= iLoopMax)
               break;
            if (ion.ucCharge <= iMaxZ)
            {
               tl_dot[ion.uiDecoy] += ion.fWeight * o;
               tl_obsNorm2[ion.uiDecoy] += o * o;
               tl_matched[ion.uiDecoy]++;
            }
         }
      }
   }

   int *piHistogram = pQuery->iIntenHistogram;
   for (int i = 0; i < iLoopMax; ++i)
   {
      double dScore = 0.0;
      const double dPredNorm2 = pdPredNorm2[i];
      if (dPredNorm2 > 0.0 && tl_obsNorm2[i] > 0.0f && tl_dot[i] > 0.0f)
      {
         double dCos = tl_dot[i] / std::sqrt(dPredNorm2 * tl_obsNorm2[i]);
         if (dCos > 1.0)
            dCos = 1.0;
         dScore = (dM0 > 0.0) ? dCos * tl_matched[i] / (tl_matched[i] + dM0) : dCos;
      }
      int k = (int)(dScore * INTEN_HISTO_SCALE + 0.5);
      if (k >= HISTO_SIZE)
         k = HISTO_SIZE - 1;
      piHistogram[k] += 1;
   }
   pQuery->uiIntenHistogramCount += iLoopMax;
   return true;
}


bool CometPostAnalysis::CalculateIntensityEValue(Query* pQuery)
{
   const int iNumDecoys = g_staticParams.options.iIntensityEvalueDecoys;
   if (iNumDecoys <= 0)
      return true;

   if ((int)pQuery->uiIntenHistogramCount < iNumDecoys)
   {
      if (!AddIntensityDecoys(pQuery, iNumDecoys - (int)pQuery->uiIntenHistogramCount))
         return false;
   }

   int iMaxCorr, iStartCorr, iNextCorr;
   double dSlope, dIntercept;
   LinearRegression(pQuery->iIntenHistogram, &dSlope, &dIntercept, &iMaxCorr, &iStartCorr, &iNextCorr);

   dSlope *= INTEN_HISTO_SCALE;   // exp() below takes the score, not the bin
   static const double kLn10 = 2.302585092994046;

   int iLoopCount = pQuery->iMatchPeptideCount;
   if (pQuery->iDecoyMatchPeptideCount > iLoopCount)
      iLoopCount = pQuery->iDecoyMatchPeptideCount;
   if (iLoopCount > g_staticParams.options.iNumPeptideOutputLines)
      iLoopCount = g_staticParams.options.iNumPeptideOutputLines;

   auto expect = [&](float fScore) -> double
   {
      if (dSlope >= 0.0)
         return 999.0;
      double dExpect = std::exp((dSlope * fScore + dIntercept) * kLn10);
      return dExpect > 999.0 ? 999.0 : dExpect;
   };

   for (int i = 0; i < iLoopCount; ++i)
   {
      if (i < pQuery->iMatchPeptideCount)
         pQuery->_pResults[i].dIntensityExpect = expect(pQuery->_pResults[i].fIntensityScoreM);
      if (i < pQuery->iDecoyMatchPeptideCount)
         pQuery->_pDecoys[i].dIntensityExpect = expect(pQuery->_pDecoys[i].fIntensityScoreM);
   }
   return true;
}


// Make synthetic decoy spectra to fill out correlation histogram.
//
// Inverted-index approach: instead of iterating over 3000 decoys and for each
// decoy ion looking up a bin in the spectrum (~480K spectrum lookups), we scan
// the spectrum once and for each non-zero bin scatter the value to all decoys
// that have an ion there.  For a sparse spectrum with N non-zero bins this costs
// N * (avg decoys per bin) operations.  With ~480K total entries spread over
// ~iArraySize bins, the average is ~160 entries/bin; a typical spectrum with
// 100-300 non-zero bins therefore requires only 16K-48K operations instead of
// 480K -- a 10-30x reduction.
bool CometPostAnalysis::GenerateXcorrDecoys(Query* pQuery)
{
   std::call_once(s_preDecoyOnce, InitPrecomputedDecoyBins);

   // std::call_once only guarantees InitPrecomputedDecoyBins() ran exactly once ever --
   // it can't detect a later param change in the same process (RTS re-initializing with
   // a different ion series/max fragment charge/bin width via SetParam()) and rebuild.
   // Fail loudly through g_cometStatus instead of silently scoring every decoy against
   // a now-stale table. This is a real error return (not an assert()): an assert would
   // abort() an embedding RTS host outright, and would compile to nothing in any
   // NDEBUG build -- leaving the silent-wrong-E-value hazard undetected in exactly the
   // binaries users run.
   if (!(s_pdNIonSeries == g_staticParams.ionInformation.iNumIonSeriesUsed
      && s_pdMaxCharge == std::max(g_staticParams.options.iMaxFragmentCharge, 1)
      && isEqual(s_dFingerprintInvBW, g_staticParams.dInverseBinWidth)
      && isEqual(s_dFingerprintBinOff, g_staticParams.dOneMinusBinOffset)))
   {
      string strErrorMsg = " Error - precomputed decoy-bin table is stale: ion series/max"
         " fragment charge/bin width changed since it was first built in this process."
         " Decoy E-values would silently use the wrong bins -- restart the process"
         " instead of re-initializing with different search params.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   int *piHistogram = pQuery->iXcorrHistogram;
   const int iArraySize = pQuery->_spectrumInfoInternal.iArraySize;

   // EXPECT_DECOY_SIZE is the minimum # of decoys required or else this function isn't
   // called.  So need to generate iLoopMax more xcorr scores for the histogram.
   const int iLoopMax = EXPECT_DECOY_SIZE - pQuery->uiHistogramCount;

   // Per-thread score accumulator: 3000 floats = 12 KB, stays in L1 cache.
   // Zero only the entries we will use.
   thread_local static float tl_decoyScores[EXPECT_DECOY_SIZE];
   memset(tl_decoyScores, 0, iLoopMax * sizeof(float));

   // Use the per-query charge limit, not the global max, to match real xcorr scoring.
   const int iMaxFragCharge = pQuery->_spectrumInfoInternal.usiMaxFragCharge;

   // Scan the spectrum's sparse matrix.  For each non-zero bin, scatter its
   // value to every decoy that has a fragment ion at that bin for a charge
   // <= iMaxFragCharge (matching what the real xcorr scorer uses).
   const int iSparseRows = (iArraySize + SPARSE_MATRIX_SIZE - 1) / SPARSE_MATRIX_SIZE;
   const int iInvIdxBins = (int)s_invIdx_start.size() - 1;  // == iArraySizeGlobal

   for (int x = 0; x < iSparseRows; ++x)
   {
      const float* row = pQuery->ppfSparseFastXcorrData[x];
      if (row == nullptr)
         continue;

      const int bBase = x * SPARSE_MATRIX_SIZE;

      for (int y = 0; y < SPARSE_MATRIX_SIZE; ++y)
      {
         const float v = row[y];
         if (v == 0.0f)
            continue;

         const int b = bBase + y;
         if (b >= iArraySize || b >= iInvIdxBins)
            break;

         // Scatter v to decoys that have an ion at bin b with charge <= iMaxFragCharge.
         // Entries are ordered by decoy_i (low 16 bits) ascending; break when decoy_i
         // reaches iLoopMax.  Charge is in the high 16 bits; skip but don't break on
         // out-of-range charges since later entries may have the same decoy_i at a
         // lower charge.
         const int kEnd = s_invIdx_start[b + 1];
         for (int k = s_invIdx_start[b]; k < kEnd; ++k)
         {
            const uint32_t entry   = s_invIdx_data[k];
            const uint16_t decoy_i = (uint16_t)(entry & 0xFFFF);
            if (decoy_i >= (uint16_t)iLoopMax)
               break;
            const int ctCharge = (int)(entry >> 16);
            if (ctCharge <= iMaxFragCharge)
               tl_decoyScores[decoy_i] += v;
         }
      }
   }

   // Histogram-bin all decoy scores.
   for (int i = 0; i < iLoopMax; ++i)
   {
      int k = (int)(tl_decoyScores[i] * 10.0 * 0.005 + 0.5);  // 10 for histogram, 0.005=50/10000.

      if (k < 0)
         k = 0;

      if (!(i % 2) && k < pQuery->iMinXcorrHisto)  // lump some zero decoys into iMinXcorrHisto bin
         k = pQuery->iMinXcorrHisto;

      if (k >= HISTO_SIZE)
         k = HISTO_SIZE - 1;

      piHistogram[k] += 1;
   }

   return true;
}


float CometPostAnalysis::FindSpScore(Query *pQuery,
                                     int bin,
                                     int iMax)
{
   int x = bin / SPARSE_MATRIX_SIZE;

   if (x > iMax || pQuery->ppfSparseSpScoreData[x] == NULL || bin == 0) // x should never be > iMax so this is just a safety check
      return 0.0f;

   int y = bin - (x*SPARSE_MATRIX_SIZE);

   return pQuery->ppfSparseSpScoreData[x][y];
}


bool CometPostAnalysis::CalculateEValue(Query* pQuery,
                                        bool bTopHitOnly)
{
   int i;
   int *piHistogram;
   int iMaxCorr;
   int iStartCorr;
   int iNextCorr;
   double dSlope;
   double dIntercept;

   piHistogram = pQuery->iXcorrHistogram;

   if (pQuery->uiHistogramCount < EXPECT_DECOY_SIZE)
   {
      if (!GenerateXcorrDecoys(pQuery))
      {
         return false;
      }
   }

   LinearRegression(piHistogram, &dSlope, &dIntercept, &iMaxCorr, &iStartCorr, &iNextCorr);

   pQuery->fPar[0] = (float)dIntercept;  // b
   pQuery->fPar[1] = (float)dSlope    ;  // m
   pQuery->fPar[2] = (float)iStartCorr;
   pQuery->fPar[3] = (float)iNextCorr;
   pQuery->siMaxXcorr = (short)iMaxCorr;

   dSlope *= 10.0; // Used in exp() function so do multiply outside of for loop.

   // exp(x * ln10) is equivalent to pow(10, x) but avoids the overhead of pow().
   static const double kLn10 = 2.302585092994046;

   int iLoopCount;

   iLoopCount = pQuery->iMatchPeptideCount;
   if (pQuery->iDecoyMatchPeptideCount > iLoopCount)
      iLoopCount = pQuery->iDecoyMatchPeptideCount;

   if (iLoopCount > g_staticParams.options.iNumPeptideOutputLines)
      iLoopCount = g_staticParams.options.iNumPeptideOutputLines;

   for (i=0; i<iLoopCount; ++i)
   {
      if (dSlope >= 0.0)
      {
         if (i<pQuery->iMatchPeptideCount)
            pQuery->_pResults[i].dExpect = 999.0;
         if (i<pQuery->iDecoyMatchPeptideCount)
            pQuery->_pDecoys[i].dExpect = 999.0;
      }
      else
      {
         double dExpect;
         if (i<pQuery->iMatchPeptideCount)
         {
            dExpect = std::exp((dSlope * pQuery->_pResults[i].fXcorr + dIntercept) * kLn10);
            if (dExpect > 999.0)
               dExpect = 999.0;
            pQuery->_pResults[i].dExpect = dExpect;
         }

         if (i<pQuery->iDecoyMatchPeptideCount)
         {
            dExpect = std::exp((dSlope * pQuery->_pDecoys[i].fXcorr + dIntercept) * kLn10);
            if (dExpect > 999.0)
               dExpect = 999.0;
            pQuery->_pDecoys[i].dExpect = dExpect;
         }
      }

      if (bTopHitOnly)
         break;
   }

   return CalculateIntensityEValue(pQuery);
}
