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
#include "CometDataInternal.h"
#include "CometPreprocess.h"
#include "CometStatus.h"
#include "CometMassSpecUtils.h"
#include "CometSearch.h"
#include "CometPostAnalysis.h"
#include <string.h>
#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <mutex>

// remove_precursor_peak = 4: TMT (CID) precursor-related peaks, built once per spectrum. The
// precursor itself (+/- remove_precursor_tolerance m/z, as mode 1); its NH3 / H2O / 2x / CH3SOH
// neutral losses at charge z; the TMTc complement cluster -- reporter + CO leaving as a cation, so
// the complement sits 150-165 Da below the precursor at charge z-1, a range that covers every TMT
// 10/11-plex and TMTpro channel -- and whole-tag loss (the static N-terminal modification mass,
// when one is set) at charge z and z-1. The loss windows apply remove_precursor_tolerance to the
// neutral-loss mass (+/- tol/z in m/z): applying it in m/z made each window z times wider in mass,
// overlapping the fragment ladder below the precursor, and cost ~1% of the gain. On TMTpro ion-trap
// CID data the removal is worth ~4% more xcorr PSMs at 1% FDR, close to the ~4.5% an equivalent
// offline peak filter gives (docs/20260903_IntensityScore_design.md, Phase 3s addendum 3). Replaces
// the 2017 undocumented mode 4 (water / 2x water / methanesulfenic acid losses only). dMH is the
// precursor MH+ (Query::_pepMassInfo.dExpPepMass), as in the other modes.
struct PrecursorRemovalMode4
{
   int iNum;
   double dLo[16];
   double dHi[16];

   PrecursorRemovalMode4() : iNum(0) {}

   void Add(double dCenter, double dHalfWidth)
   {
      if (iNum < 16)
      {
         dLo[iNum] = dCenter - dHalfWidth;
         dHi[iNum] = dCenter + dHalfWidth;
         ++iNum;
      }
   }

   void Init(double dMH, int iCharge, double dTol)
   {
      static const double pdLoss[] = { 17.026549, 18.010565, 34.053098, 35.037114, 36.021129, 63.997737 };  // NH3, H2O, 2xNH3, NH3+H2O, 2xH2O, CH3SOH
      iNum = 0;
      if (iCharge < 1)
         return;
      // The precursor itself is removed +-dTol m/z (as mode 1).  Every loss window is a
      // neutral-loss window: dTol is applied to the loss mass, i.e. +-dTol/z in m/z, so the
      // windows do not widen (and overlap the fragment ladder) with precursor charge.
      Add((dMH + (iCharge - 1.0) * PROTON_MASS) / iCharge, dTol);
      for (size_t i = 0; i < sizeof(pdLoss) / sizeof(pdLoss[0]); ++i)
         Add((dMH - pdLoss[i] + (iCharge - 1.0) * PROTON_MASS) / iCharge, dTol / iCharge);
      double dTag = g_staticParams.staticModifications.dAddNterminusPeptide;
      if (dTag > 0.0)
         Add((dMH - dTag + (iCharge - 1.0) * PROTON_MASS) / iCharge, dTol / iCharge);
      if (iCharge > 1)
      {
         int z = iCharge - 1;
         double dLoMz = (dMH - 165.0 + (z - 1.0) * PROTON_MASS) / z;
         double dHiMz = (dMH - 150.0 + (z - 1.0) * PROTON_MASS) / z;
         Add(0.5 * (dLoMz + dHiMz), 0.5 * (dHiMz - dLoMz));
         if (dTag > 0.0)
            Add((dMH - dTag + (z - 1.0) * PROTON_MASS) / z, dTol / z);
      }
   }

   bool Remove(double dMz) const
   {
      for (int i = 0; i < iNum; ++i)
      {
         if (dMz >= dLo[i] && dMz <= dHi[i])
            return true;
      }
      return false;
   }
};
#include <queue>
#include <atomic>
#include <thread>
#include <memory>
#include <vector>

Mutex CometPreprocess::_maxChargeMutex;
bool CometPreprocess::_bDoneProcessingAllSpectra;
bool CometPreprocess::_bFirstScan;
bool *CometPreprocess::pbMemoryPool;
double **CometPreprocess::ppdTmpRawDataArr;
double **CometPreprocess::ppdTmpFastXcorrDataArr;
double **CometPreprocess::ppdTmpCorrelationDataArr;
float **CometPreprocess::ppfFastXcorrData;
float **CometPreprocess::ppfFastXcorrDataNL;
float **CometPreprocess::ppfSpScoreData;

// The zero-bound formula below (used by both PreprocessSingleSpectrumCore's RTS
// thread-local-pool path and FusedSearchSpectrum's batch scratch-buffer path -- see
// docs/20260714_EvalueJitter.md Phase 3) must zero at least as far as any peak
// LoadIons()/the peak-loading loop can accept, or a stale-buffer bug reappears. Named so
// both the zero-bound clamp and the peak-acceptance cutoffs it must cover (LoadIons()'s
// `dIon < dExpPepMass + FASTXCORR_ZERO_BOUND_CUSHION` and the precursor-removal
// dMassCutoff) can never drift apart independently.
static const double FASTXCORR_ZERO_BOUND_CUSHION = 50.0;

// Scan window for the predicted-intensity cosine (intensity_score_scan_window): the file's
// acquisition range when it is plausible (0 < low < high < 1e5), else the observed extremes.
static void SetScanWindow(Query* pScoring, double dLow, double dHigh, double dObsLow, double dObsHigh)
{
   if (!(dLow > 0.0 && dHigh > dLow && dHigh < 1.0e5))
   {
      dLow = dObsLow;
      dHigh = dObsHigh;
   }
   pScoring->_spectrumInfoInternal.dScanWindowLow = dLow;
   pScoring->_spectrumInfoInternal.dScanWindowHigh = dHigh;
}


// Shared by PreprocessSingleSpectrumCore() (RTS) and FusedSearchSpectrum() (batch): the
// highest bin MakeCorrData()/the xcorr-building loop can read or write, given a spectrum
// whose highest accepted peak may be up to FASTXCORR_ZERO_BOUND_CUSHION Da past
// dExpPepMass. Both call sites previously duplicated this formula verbatim.
static inline int ComputeZeroBound(int iArraySize, double dExpPepMass)
{
   return std::min(
      std::max(iArraySize, BIN(dExpPepMass + FASTXCORR_ZERO_BOUND_CUSHION) + 1),
      g_staticParams.iArraySizeGlobal);
}

// Shared by PreprocessSingleSpectrumCore() (RTS), PreprocessSpectrum() (batch), and
// FusedSearchSpectrum(): computes the array size a Query needs for this precursor mass,
// clamped to iArraySizeGlobal so an out-of-configured-range precursor (or the
// peptide_mass_low == 0.0 / isEqual() bypass that defeats the mass-range gate) can't drive
// downstream pool-array writes/reads past the size those pools are actually allocated to.
// All three call sites previously duplicated this compute-then-clamp pair verbatim.
static inline int ComputeClampedArraySize(double dExpPepMass)
{
   int iArraySize = (int)((dExpPepMass + CometPreprocess::GetMassCushion(dExpPepMass)) * g_staticParams.dInverseBinWidth);

   if (iArraySize > g_staticParams.iArraySizeGlobal)
      iArraySize = g_staticParams.iArraySizeGlobal;

   return iArraySize;
}


// ---------------------------------------------------------------------------
// Per-thread scratch pool for PreprocessSingleSpectrumThreadLocal.
//
// Eliminates per-spectrum heap traffic by pre-allocating:
//   - 6 large float/double scratch buffers (sized to iArraySizeGlobal)
//   - a flat slab of float[SPARSE_MATRIX_SIZE] blocks for sparse child arrays
//
// Lifecycle: allocated on first use, freed when the thread exits.
// The pool is only used by the RTS (single-spectrum) search path.
// The batch-search path continues to allocate normally.
// ---------------------------------------------------------------------------
struct RtsScratch
{
   double* pdTmpRawData;           // binned raw sqrt-intensity; also returned to caller for fragment matching
   double* pdTmpFastXcorrData;
   double* pdTmpCorrelationData;
   float*  pfFastXcorrData;
   float*  pfFastXcorrDataNL;
   float*  pfSpScoreData;

   // Flat slab of pre-zeroed float[SPARSE_MATRIX_SIZE] blocks.
   // Handed out sequentially; zeroed in bulk at ResetForNewSpectrum().
   float*  pSparseChildPool;
   int     iSparsePoolCapacity;    // total number of SPARSE_MATRIX_SIZE blocks in pool
   int     iSparsePoolUsed;        // blocks handed out during current call

   // AllocSparseChild()'s rare pool-exhausted fallback returns a plain new[] instead of a
   // pool slice. Those aren't covered by the pool's own bulk memset/free, and
   // Query::~Query() never frees them either -- it only knows "this whole Query's children
   // are pool-owned, don't touch them" (bSparseFromPool), with no per-child distinction for
   // the rare one that wasn't. Tracked here so something eventually does: freed at the start
   // of the next ResetForNewSpectrum() (the owning Query has finished scoring and been
   // destroyed by then) and before EnsureInitialized()/~RtsScratch() free/resize the pool.
   vector<float*> vFallbackSparseChildren;

   int     iAllocSize;             // 0 = not yet initialised

   // _pResults / _pDecoys pool: avoids a ~160 KB new[]/delete[] of Results[iNumStored]
   // (each Results is ~1.6 KB -- see docs/20260714_rtspostprocessing.md finding 1) plus
   // a full per-field reset loop, on every single RTS spectrum. Allocated once per
   // thread; reset in place (not reallocated) between spectra via ResetResultsForNewSpectrum().
   Results* pResults;
   Results* pDecoys;               // only allocated when iDecoySearch == 2
   int      iResultsCapacity;      // 0 = not yet initialised

   RtsScratch()
      : pdTmpRawData(nullptr), pdTmpFastXcorrData(nullptr), pdTmpCorrelationData(nullptr),
        pfFastXcorrData(nullptr), pfFastXcorrDataNL(nullptr), pfSpScoreData(nullptr),
        pSparseChildPool(nullptr), iSparsePoolCapacity(0), iSparsePoolUsed(0), iAllocSize(0),
        pResults(nullptr), pDecoys(nullptr), iResultsCapacity(0)
   {}

   ~RtsScratch()
   {
      delete[] pdTmpRawData;
      delete[] pdTmpFastXcorrData;
      delete[] pdTmpCorrelationData;
      delete[] pfFastXcorrData;
      delete[] pfFastXcorrDataNL;
      delete[] pfSpScoreData;
      delete[] pSparseChildPool;
      delete[] pResults;
      delete[] pDecoys;
      for (float* p : vFallbackSparseChildren)
         delete[] p;
   }

   // Called once on first use (or if global array size changes at re-init).
   void EnsureInitialized()
   {
      const int iSize = g_staticParams.iArraySizeGlobal;
      if (iSize == iAllocSize)
         return;

      delete[] pdTmpRawData;
      delete[] pdTmpFastXcorrData;
      delete[] pdTmpCorrelationData;
      delete[] pfFastXcorrData;
      delete[] pfFastXcorrDataNL;
      delete[] pfSpScoreData;
      delete[] pSparseChildPool;
      for (float* p : vFallbackSparseChildren)
         delete[] p;
      vFallbackSparseChildren.clear();

      const int iXcorrPad = g_staticParams.iXcorrProcessingOffset;
      pdTmpRawData         = new double[iSize + iXcorrPad];
      pdTmpFastXcorrData   = new double[iSize + iXcorrPad];
      pdTmpCorrelationData = new double[iSize + iXcorrPad];
      pfFastXcorrData      = new float[iSize];
      pfFastXcorrDataNL    = new float[iSize];
      pfSpScoreData        = new float[iSize];

      // Each spectrum uses at most (iSize/SPARSE_MATRIX_SIZE + 1) child blocks per
      // sparse matrix; there are 3 matrices.  A 2x margin covers dense spectra.
      iSparsePoolCapacity = 6 * (iSize / SPARSE_MATRIX_SIZE + 2);
      pSparseChildPool    = new float[(size_t)iSparsePoolCapacity * SPARSE_MATRIX_SIZE]();

      iSparsePoolUsed = 0;
      iAllocSize      = iSize;
   }

   // Zero out the child-array blocks used during the previous call and reset the counter.
   // Called at the start of each new spectrum so blocks are clean for reuse.
   void ResetForNewSpectrum()
   {
      if (iSparsePoolUsed > 0)
      {
         memset(pSparseChildPool, 0,
                (size_t)iSparsePoolUsed * SPARSE_MATRIX_SIZE * sizeof(float));
         iSparsePoolUsed = 0;
      }

      // Free any AllocSparseChild() fallback blocks the previous spectrum's Query used --
      // safe here (not at that Query's own destruction) because this only runs at the
      // start of the next spectrum on this thread, by which point that Query has already
      // finished scoring and been destroyed.
      if (!vFallbackSparseChildren.empty())
      {
         for (float* p : vFallbackSparseChildren)
            delete[] p;
         vFallbackSparseChildren.clear();
      }
   }

   // Return a zeroed float[SPARSE_MATRIX_SIZE] block from the pool.
   // Falls back to heap allocation only if the pool is exhausted (should not happen
   // in practice for normal spectra with iArraySizeGlobal).
   float* AllocSparseChild()
   {
      if (iSparsePoolUsed < iSparsePoolCapacity)
         return pSparseChildPool + (size_t)iSparsePoolUsed++ * SPARSE_MATRIX_SIZE;
      float* p = new float[SPARSE_MATRIX_SIZE]();   // safety fallback
      vFallbackSparseChildren.push_back(p);
      return p;
   }

   // Called once on first use (or if iNumStored / decoy-search config changes).
   void EnsureResultsInitialized()
   {
      const int  iCapacity   = g_staticParams.options.iNumStored;
      const bool bWantDecoys = (g_staticParams.options.iDecoySearch == 2);

      if (iCapacity == iResultsCapacity && (pDecoys != nullptr) == bWantDecoys)
         return;

      delete[] pResults;
      delete[] pDecoys;

      pResults = new Results[iCapacity];
      pDecoys  = bWantDecoys ? new Results[iCapacity] : nullptr;

      iResultsCapacity = iCapacity;
   }

   // Called at the start of each new spectrum so pResults/pDecoys are clean for reuse.
   void ResetResultsForNewSpectrum()
   {
      for (int j = 0; j < iResultsCapacity; ++j)
      {
         ResetOneResult(pResults[j]);
         if (g_staticParams.options.iDecoySearch)
            pResults[j].pWhichDecoyProtein.clear();
      }

      if (pDecoys != nullptr)
      {
         for (int j = 0; j < iResultsCapacity; ++j)
            ResetOneResult(pDecoys[j]);
      }
   }
};

thread_local RtsScratch g_rtsScratch;


// ---------------------------------------------------------------------------
// Bounded producer/consumer queue used by FusedLoadAndSearchSpectra.
//
// The calling thread (producer) pushes spectra one at a time as they are read
// from the raw file; iNumThreads consumer workers pop and call
// FusedSearchSpectrum concurrently.  The bound (maxDepth) prevents the
// producer from reading unboundedly ahead, keeping peak spectrum-buffer RAM
// at O(iNumThreads) regardless of file size.
// ---------------------------------------------------------------------------
struct BoundedSpectrumQueue
{
   std::queue<Spectrum>     q;
   std::mutex               mtx;
   std::condition_variable  cvNotFull;
   std::condition_variable  cvNotEmpty;
   size_t                   maxDepth;
   bool                     bDone = false;

   explicit BoundedSpectrumQueue(size_t depth) : maxDepth(depth) {}

   // Producer. Blocks when the queue is full.
   void push(Spectrum&& spec)
   {
      std::unique_lock<std::mutex> lk(mtx);
      cvNotFull.wait(lk, [&]{ return q.size() < maxDepth || bDone; });
      if (!bDone)
      {
         q.push(std::move(spec));
         cvNotEmpty.notify_one();
      }
   }

   // Consumer. Blocks when the queue is empty.
   // Returns false when the queue is both done and empty (exit signal).
   bool pop(Spectrum& spec)
   {
      std::unique_lock<std::mutex> lk(mtx);
      cvNotEmpty.wait(lk, [&]{ return !q.empty() || bDone; });
      if (q.empty())
         return false;
      spec = std::move(q.front());
      q.pop();
      cvNotFull.notify_one();
      return true;
   }

   // Producer calls this after the read loop ends (normal or early exit).
   // Wakes all blocked consumers so they can drain and exit.
   void finish()
   {
      std::unique_lock<std::mutex> lk(mtx);
      bDone = true;
      cvNotEmpty.notify_all();
      cvNotFull.notify_all();
   }
};


// Mutates mstSpectrum in place (clearMzRange zeroes cleared-range intensities)
// and returns true iff it survives the iMinPeaks/activation-method filters.
// This is the ONLY copy of this filter sequence; FilterAndEnqueueSpectrum below
// (both the synchronous and readahead loops in FusedLoadAndSearchSpectra) and
// the diagnostic FusedPreloadThenSearch's own read loop all call it so they
// cannot drift apart on a future filter change.
bool CometPreprocess::ApplySpectrumFilters(Spectrum& mstSpectrum)
{
   int iNumClearedPeaks = 0;

   if (g_staticParams.options.clearMzRange.dEnd > 0.0
         && g_staticParams.options.clearMzRange.dStart <= g_staticParams.options.clearMzRange.dEnd)
   {
      int ip = 0;
      while (true)
      {
         if (ip >= mstSpectrum.size() || mstSpectrum.at(ip).mz > g_staticParams.options.clearMzRange.dEnd)
            break;
         if (mstSpectrum.at(ip).mz >= g_staticParams.options.clearMzRange.dStart
               && mstSpectrum.at(ip).mz <= g_staticParams.options.clearMzRange.dEnd)
         {
            mstSpectrum.at(ip).intensity = 0.0;
            iNumClearedPeaks++;
         }
         ip++;
      }
   }

   if (mstSpectrum.size() - iNumClearedPeaks < g_staticParams.options.iMinPeaks)
      return false;

   if (!CometPreprocess::CheckActivationMethodFilter(mstSpectrum.getActivationMethod()))
      return false;

   return true;
}

// Moves mstSpectrum into queue if it survives ApplySpectrumFilters().  Returns
// true iff the spectrum was enqueued.
bool CometPreprocess::FilterAndEnqueueSpectrum(Spectrum& mstSpectrum, BoundedSpectrumQueue& queue)
{
   if (!ApplySpectrumFilters(mstSpectrum))
      return false;

   queue.push(std::move(mstSpectrum));
   return true;
}


// ---------------------------------------------------------------------------
// Single-thread spectrum readahead (EntireFile, spectrum_batch_size==0, mzML/
// mzXML only).  One dedicated thread is the ONLY code that touches mstReader
// while readahead is active, satisfying MSReader's single-handle thread-safety
// rule.  Parsed spectra are buffered in readyRing so a slow file read never
// stalls hand-off of an already-parsed spectrum to an idle search worker.
// ---------------------------------------------------------------------------
struct SpectrumReadahead
{
   BoundedSpectrumQueue readyRing;
   std::thread          ioThread;
   std::atomic<int>     iSnapshotLastScan{-1};
   std::atomic<bool>    bStop{false};

   explicit SpectrumReadahead(size_t depth) : readyRing(depth) {}

   // Producer loop calls this instead of PreloadIons.  false => no more spectra.
   bool next(Spectrum& out) { return readyRing.pop(out); }

   void requestStopAndJoin()
   {
      bStop.store(true, std::memory_order_relaxed);
      readyRing.finish();                       // unblock a full-queue push()
      if (ioThread.joinable()) ioThread.join();
   }
};

// Runs on the dedicated reader thread.  bFirstRead honors the cross-batch
// _bFirstScan state captured by the caller before this thread was spawned.
static void ReadaheadLoop(MSReader& mstReader, SpectrumReadahead& ra, bool bFirstRead)
{
   Spectrum spec;

   if (bFirstRead)
      CometPreprocess::PreloadIons(mstReader, spec, false, 0);   // opens the file
   else
      CometPreprocess::PreloadIons(mstReader, spec, true);

   ra.iSnapshotLastScan.store(mstReader.getLastScan(), std::memory_order_relaxed);

   while (!ra.bStop.load(std::memory_order_relaxed))
   {
      if (g_cometStatus.IsError() || g_cometStatus.IsCancel())
         break;
      if (spec.getScanNumber() == 0)            // EOF for a valid input type
         break;
      ra.readyRing.push(std::move(spec));        // move parsed spectrum to consumer
      CometPreprocess::PreloadIons(mstReader, spec, true);
   }

   ra.readyRing.finish();
}


// Generate data for both sp scoring (pfSpScoreData) and xcorr analysis (FastXcorr).
CometPreprocess::CometPreprocess()
{
}

CometPreprocess::~CometPreprocess()
{
}

void CometPreprocess::Reset()
{
    _bFirstScan = true;
    _bDoneProcessingAllSpectra = false;
}

bool CometPreprocess::ReadPrecursors(MSReader &mstReader)
{
   int iFileLastScan = -1;         // The actual last scan in the file.
   int iFirstScan = 0;
   int iLastScan = 0;
   int iTmpCount = 0;
   int iScanNumber = 0;
   int iSpectrumCharge;
   Spectrum mstSpectrum;           // For holding spectrum.

   int iMaxBin = BIN(g_staticParams.options.dPeptideMassHigh);

   if (g_staticParams.options.scanRange.iStart != 0)
      iFirstScan = g_staticParams.options.scanRange.iStart;

   if (g_staticParams.options.scanRange.iEnd != 0)
      iLastScan = g_staticParams.options.scanRange.iEnd;

   // Load all input spectra.
   while (true)
   {
      // Loads in MSMS spectrum data.
      if (_bFirstScan)
      {
         PreloadIons(mstReader, mstSpectrum, false, 0);  // Use 0 as scan num here in last argument instead of iFirstScan; must
         _bFirstScan = false;                            // be MS/MS scan else data not read by MSToolkit so safer to start at 0.
      }                                                  // Not ideal as could be reading non-relevant scans but it's fast enough.
      else
      {
         PreloadIons(mstReader, mstSpectrum, true);
      }

      if (iFileLastScan == -1)
      {
         iFileLastScan = mstReader.getLastScan();
         if (iLastScan == 0 && iFileLastScan != -1)
            iLastScan = iFileLastScan;
      }

      if ((iFileLastScan != -1) && (iFileLastScan < iFirstScan))
      {
         _bDoneProcessingAllSpectra = true;
         break;
      }

      iScanNumber = mstSpectrum.getScanNumber();

      if (iLastScan > 0 && iScanNumber > iLastScan)
         break;

      if (g_staticParams.bSkipToStartScan && iScanNumber < iFirstScan)
      {
         g_staticParams.bSkipToStartScan = false;

         PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
         iScanNumber = mstSpectrum.getScanNumber();

         // iScanNumber will equal 0 if iFirstScan is not the right scan level
         // So need to keep reading the next scan until we get a non-zero scan number
         while (iScanNumber == 0 && iFirstScan < iFileLastScan)
         {
            iFirstScan++;
            PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
            iScanNumber = mstSpectrum.getScanNumber();
         }
      }

      if (iScanNumber != 0)
      {
         if (iLastScan > 0 && iScanNumber > iLastScan)
         {
            _bDoneProcessingAllSpectra = true;
            break;
         }
         if (iFirstScan != 0 && iLastScan > 0 && !(iFirstScan <= iScanNumber && iScanNumber <= iLastScan))
            continue;
         if (iFirstScan != 0 && iLastScan == 0 && iScanNumber < iFirstScan)
            continue;

         g_staticParams.bSkipToStartScan = false;
         iTmpCount = iScanNumber;

         // To run a search, all that's needed is MH+ and Z. So need to generate
         // all combinations of these for each spectrum, whether there's a known
         // Z for each precursor or if Comet has to guess the 1+ or 2+/3+ charges.

         for (int i = 0 ; i < mstSpectrum.sizeMZ(); ++i)  // walk through all precursor m/z's; usually just one
         {
            double dMZ = 0.0;              // m/z to use for analysis
            vector<pair<int,double>> vChargeStates;   // charge, m/z

            if (mstSpectrum.sizeMZ() == mstSpectrum.sizeZ())
            {
               iSpectrumCharge = mstSpectrum.atZ(i).z;
            }
            else if (mstSpectrum.sizeMZ() == 1 && mstSpectrum.sizeMZ() < mstSpectrum.sizeZ())
            {
               // example from ms2 file with one precursor and multiple Z lines?
               // will need to include all spectrum charges below
               iSpectrumCharge = mstSpectrum.atZ(i).z;
            }
            else if (mstSpectrum.sizeMZ() > mstSpectrum.sizeZ())
            {
               // need to ignore any spectrum charge as don't know which correspond charge to which precursor
               iSpectrumCharge = 0;
            }
            else
            {
               // don't know what condition/spectrum type leads here
               iSpectrumCharge = 0;
               printf(" Warning, scan %d has %d precursors and %d precursor charges\n", iScanNumber, mstSpectrum.sizeMZ(), mstSpectrum.sizeZ());
            }

            // Thermo's monoisotopic m/z determine can fail sometimes. Assume that when
            // the mono m/z value is less than selection window, it is wrong and use the
            // selection m/z as the precursor m/z. This should
            // be invoked when searching Thermo raw files and mzML converted from those.
            // Only applied when single precursor present.
            dMZ = mstSpectrum.getMonoMZ(i);

            if (g_staticParams.options.bCorrectMass && mstSpectrum.sizeMZ() == 1)
            {
               double dSelectionLower = mstSpectrum.getSelWindowLower();
               double dSelectedMZ = mstSpectrum.getMZ(i);

               if (dMZ > 0.1 && dSelectionLower > 0.1 && dMZ+0.1 < dSelectionLower)
                  dMZ = dSelectedMZ;
            }

            if (dMZ == 0.0)
               dMZ = mstSpectrum.getMZ(i);

            if (dMZ == 0.0 && iSpectrumCharge != 0)
               dMZ = mstSpectrum.atZ(i).mh / iSpectrumCharge;

            // 1.  Have spectrum charge from file.  It may be 0.
            // 2.  If the precursor_charge range is set and override_charge is set, then do something look into charge range.
            // 3.  Else just use the spectrum charge (and possibly 1 or 2/3 rule)
            if (g_staticParams.options.iStartCharge > 0 && g_staticParams.options.iOverrideCharge > 0)
            {
               if (g_staticParams.options.iOverrideCharge == 1)
               {
                  // ignore spectrum charge and use precursor_charge range
                  for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
                  {
                     vChargeStates.push_back(make_pair(z, dMZ));
                  }
               }
               else if (g_staticParams.options.iOverrideCharge == 2)
               {
                  // only use spectrum charge if it's within the charge range
                  for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
                  {
                     if (z == iSpectrumCharge)
                        vChargeStates.push_back(make_pair(z, dMZ));
                  }
               }
               else if (g_staticParams.options.iOverrideCharge == 3)
               {
                  if (iSpectrumCharge > 0)
                  {
                     vChargeStates.push_back(make_pair(iSpectrumCharge, dMZ));
                  }
                  else // use 1+ or charge range
                  {
                     double dSumBelow = 0.0;
                     double dSumTotal = 0.0;

                     for (int i=0; i<mstSpectrum.size(); ++i)
                     {
                        dSumTotal += mstSpectrum.at(i).intensity;
                        if (mstSpectrum.at(i).mz < mstSpectrum.getMZ())
                           dSumBelow += mstSpectrum.at(i).intensity;
                     }

                     if (isEqual(dSumTotal, 0.0) || ((dSumBelow/dSumTotal) > 0.95))
                     {
                        vChargeStates.push_back(make_pair(1, dMZ));
                     }
                     else
                     {
                        for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
                        {
                           vChargeStates.push_back(make_pair(z, dMZ));
                        }
                     }
                  }
               }
            }
            else  // use spectrum charge
            {
               if (iSpectrumCharge > 0) // use charge from file
               {
                  vChargeStates.push_back(make_pair(iSpectrumCharge, dMZ));

                  // add in any other charge states for the single precursor m/z
                  if (mstSpectrum.sizeMZ() == 1 && mstSpectrum.sizeMZ() < mstSpectrum.sizeZ())
                  {
                     for (int ii = 1 ; ii < mstSpectrum.sizeZ(); ++ii)
                     {
                        vChargeStates.push_back(make_pair(mstSpectrum.atZ(ii).z, (mstSpectrum.atZ(ii).mh + PROTON_MASS * (mstSpectrum.atZ(ii).z - 1)) / mstSpectrum.atZ(ii).z));
                     }
                  }
               }
               else
               {
                  double dSumBelow = 0.0;
                  double dSumTotal = 0.0;

                  for (int i=0; i<mstSpectrum.size(); ++i)
                  {
                     dSumTotal += mstSpectrum.at(i).intensity;

                     if (mstSpectrum.at(i).mz < mstSpectrum.getMZ())
                        dSumBelow += mstSpectrum.at(i).intensity;
                  }

                  if (isEqual(dSumTotal, 0.0) || ((dSumBelow/dSumTotal) > 0.95))
                  {
                     vChargeStates.push_back(make_pair(1, dMZ));
                  }
                  else
                  {
                     vChargeStates.push_back(make_pair(2, dMZ));
                     vChargeStates.push_back(make_pair(3, dMZ));
                  }
               }
            }

            // now analyze all possible precursor charges for this spectrum
            for (vector<pair<int, double>>::iterator iter = vChargeStates.begin(); iter != vChargeStates.end(); ++iter)
            {
               int iPrecursorCharge = (*iter).first;
               double dProtonatedMass = (*iter).second * iPrecursorCharge - PROTON_MASS * (iPrecursorCharge - 1);

               double dToleranceLow = 0;
               double dToleranceHigh = 0;
   
               if (g_staticParams.tolerances.iMassToleranceUnits == 0) // amu
               {
                  dToleranceLow  = g_staticParams.tolerances.dInputToleranceMinus;
                  dToleranceHigh = g_staticParams.tolerances.dInputTolerancePlus;

                  if (g_staticParams.tolerances.iMassToleranceType == 1)  // precursor m/z tolerance
                  {
                     dToleranceLow  *= iPrecursorCharge;
                     dToleranceHigh *= iPrecursorCharge;
                  }
               }
               else if (g_staticParams.tolerances.iMassToleranceUnits == 1) // mmu
               {
                  dToleranceLow  = g_staticParams.tolerances.dInputToleranceMinus * 0.001;
                  dToleranceHigh = g_staticParams.tolerances.dInputTolerancePlus  * 0.001;

                  if (g_staticParams.tolerances.iMassToleranceType == 1)  // precursor m/z tolerance
                  {
                     dToleranceLow  *= iPrecursorCharge;
                     dToleranceHigh *= iPrecursorCharge;
                  }
               }

               // tolerances are fixed above except if ppm is specified
               else if (g_staticParams.tolerances.iMassToleranceUnits == 2) // ppm
               {
                  dToleranceLow  = g_staticParams.tolerances.dInputToleranceMinus * dProtonatedMass / 1E6;
                  dToleranceHigh = g_staticParams.tolerances.dInputTolerancePlus * dProtonatedMass / 1E6;
               }
               else
               {
                  string strErrorMsg = " Error - peptide_mass_units must be 0, 1 or 2. Value set is "
                     + std::to_string(g_staticParams.tolerances.iMassToleranceUnits) + ".\n";
                  g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                  logerr(strErrorMsg);
                  return false;
               }

               // these are the range of neutral mass bins if any theoretical peptide falls into,
               // we want to add them to the fragment index
               double dMassLow = dProtonatedMass + dToleranceLow;
               double dMassHigh = dProtonatedMass + dToleranceHigh;
               int iStart = BIN(dMassLow);  // add dToleranceLow as it will be negative number
               int iEnd   = BIN(dMassHigh);

               if (iStart < 0)
                  iStart = 0;   // real problems if we actually get here
               if (iEnd > iMaxBin)
                  iEnd = iMaxBin;

               for (int x = iStart ; x <= iEnd; ++x)
                  g_bIndexPrecursors[x] = true;

               // now go through each isotope offset
               if (g_staticParams.tolerances.iIsotopeError > 0)
               {
                  if (g_staticParams.tolerances.iIsotopeError >= 1
                        && g_staticParams.tolerances.iIsotopeError <= 6)
                  {
                     iStart = BIN(dMassLow - C13_DIFF * PROTON_MASS);     // do +1 offset
                     iEnd   = BIN(dMassHigh - C13_DIFF * PROTON_MASS);
                     if (iStart < 0)
                        iStart = 0;
                     if (iEnd > iMaxBin)
                        iEnd = iMaxBin;
                     for (int x = iStart ; x <= iEnd; ++x)
                        g_bIndexPrecursors[x] = true;

                     if (g_staticParams.tolerances.iIsotopeError >= 2
                           && g_staticParams.tolerances.iIsotopeError <= 6
                           && g_staticParams.tolerances.iIsotopeError != 5)
                     {
                        iStart = BIN(dMassLow - 2.0 * C13_DIFF * PROTON_MASS);     // do +2 offset
                        iEnd   = BIN(dMassHigh - 2.0 * C13_DIFF * PROTON_MASS);
                        if (iStart < 0)
                           iStart = 0;
                        if (iEnd > iMaxBin)
                           iEnd = iMaxBin;
                        for (int x = iStart ; x <= iEnd; ++x)
                           g_bIndexPrecursors[x] = true;

                        if (g_staticParams.tolerances.iIsotopeError >= 3
                              && g_staticParams.tolerances.iIsotopeError <= 6
                              && g_staticParams.tolerances.iIsotopeError != 5)
                        {
                           iStart = BIN(dMassLow - 3.0 * C13_DIFF * PROTON_MASS);     // do +3 offset
                           iEnd   = BIN(dMassHigh - 3.0 * C13_DIFF * PROTON_MASS);
                           if (iStart < 0)
                              iStart = 0;
                           if (iEnd > iMaxBin)
                              iEnd = iMaxBin;
                           for (int x = iStart ; x <= iEnd; ++x)
                              g_bIndexPrecursors[x] = true;
                        }
                     }
                  }

                  if (g_staticParams.tolerances.iIsotopeError == 5
                        || g_staticParams.tolerances.iIsotopeError == 6)
                  {         
                     iStart = BIN(dMassLow + C13_DIFF * PROTON_MASS);      // do -1 offset
                     iEnd   = BIN(dMassHigh + C13_DIFF * PROTON_MASS);
                     if (iStart < 0)
                        iStart = 0;
                     if (iEnd > iMaxBin)
                        iEnd = iMaxBin;
                     for (int x = iStart ; x <= iEnd; ++x)
                        g_bIndexPrecursors[x] = true;

                     if (g_staticParams.tolerances.iIsotopeError == 6)     // do -2 and -3 offsets
                     {
                        iStart = BIN(dMassLow + 2.0 * C13_DIFF * PROTON_MASS);
                        iEnd   = BIN(dMassHigh + 2.0 * C13_DIFF * PROTON_MASS);
                        if (iStart < 0)
                           iStart = 0;
                        if (iEnd > iMaxBin)
                           iEnd = iMaxBin;
                        for (int x = iStart ; x <= iEnd; ++x)
                           g_bIndexPrecursors[x] = true;

                        iStart = BIN(dMassLow + 3.0 * C13_DIFF * PROTON_MASS);
                        iEnd   = BIN(dMassHigh + 3.0 * C13_DIFF * PROTON_MASS);
                        if (iStart < 0)
                           iStart = 0;
                        if (iEnd > iMaxBin)
                           iEnd = iMaxBin;
                        for (int x = iStart ; x <= iEnd; ++x)
                           g_bIndexPrecursors[x] = true;
                     }
                  }
                  else if (g_staticParams.tolerances.iIsotopeError == 7)            // do -8, -4, +4, +8 offsets
                  {
                     iStart = BIN(dMassLow + 8.0 * C13_DIFF * PROTON_MASS);
                     iEnd   = BIN(dMassHigh + 8.0 * C13_DIFF * PROTON_MASS);
                     if (iStart < 0)
                        iStart = 0;
                     if (iEnd > iMaxBin)
                        iEnd = iMaxBin;
                     for (int x = iStart ; x <= iEnd; ++x)
                        g_bIndexPrecursors[x] = true;

                     iStart = BIN(dMassLow + 4.0 * C13_DIFF * PROTON_MASS);
                     iEnd   = BIN(dMassHigh + 4.0 * C13_DIFF * PROTON_MASS);
                     if (iStart < 0)
                        iStart = 0;
                     if (iEnd > iMaxBin)
                        iEnd = iMaxBin;
                     for (int x = iStart ; x <= iEnd; ++x)
                        g_bIndexPrecursors[x] = true;

                     iStart = BIN(dMassLow - 8.0 * C13_DIFF * PROTON_MASS);
                     iEnd   = BIN(dMassHigh - 8.0 * C13_DIFF * PROTON_MASS);
                     if (iStart < 0)
                        iStart = 0;
                     if (iEnd > iMaxBin)
                        iEnd = iMaxBin;
                     for (int x = iStart ; x <= iEnd; ++x)
                        g_bIndexPrecursors[x] = true;

                     iStart = BIN(dMassLow - 4.0 * C13_DIFF * PROTON_MASS);
                     iEnd   = BIN(dMassHigh - 4.0 * C13_DIFF * PROTON_MASS);
                     if (iStart < 0)
                        iStart = 0;
                     if (iEnd > iMaxBin)
                        iEnd = iMaxBin;
                     for (int x = iStart ; x <= iEnd; ++x)
                        g_bIndexPrecursors[x] = true;
                  }
               }
            }
         }
      }
      else
      {
         // What happens here when iScanNumber == 0 and it is an mzXML file?
         // Best way to deal with this is to keep trying to read but track each
         // attempt and break when the count goes past the mzXML's last scan.
         iTmpCount++;

         if (iTmpCount > iFileLastScan)
            break;
      }
   }

// mstReader.closeFile();

   return true;
}


bool CometPreprocess::LoadAndPreprocessSpectra(MSReader &mstReader,
                                               int iFirstScan,
                                               int iLastScan,
                                               int iAnalysisType,
                                               ThreadPool* tp,
                                               SearchSession& session)
{
   int iFileLastScan = -1;         // The actual last scan in the file.
   int iScanNumber = 0;
   int iTotalScans = 0;
   int iNumSpectraLoaded = 0;
   int iTmpCount = 0;
   Spectrum mstSpectrum;           // For holding spectrum.

   g_massRange.usiMaxFragmentCharge = 0;
   g_staticParams.precalcMasses.iMinus17 = BIN(g_staticParams.massUtility.dH2O);
   g_staticParams.precalcMasses.iMinus18 = BIN(g_staticParams.massUtility.dNH3);

   // Create the mutex we will use to protect g_massRange.iMaxFragmentCharge.
   Threading::InitMutex(&_maxChargeMutex);

   // Get the thread pool of threads that will preprocess the data.

   ThreadPool *pPreprocessThreadPool = tp;

   // Load all input spectra.
   while (true)
   {
      // Loads in MSMS spectrum data.
      if (_bFirstScan)
      {
         PreloadIons(mstReader, mstSpectrum, false, 0);  // Use 0 as scan num here in last argument instead of iFirstScan; must
         _bFirstScan = false;                            // be MS/MS scan else data not read by MSToolkit so safer to start at 0.
      }                                                  // Not ideal as could be reading non-relevant scans but it's fast enough.
      else
      {
         PreloadIons(mstReader, mstSpectrum, true);
      }

      if (iFileLastScan == -1)
         iFileLastScan = mstReader.getLastScan();

      if ((iFileLastScan != -1) && (iFileLastScan < iFirstScan))
      {
         _bDoneProcessingAllSpectra = true;
         break;
      }

      iScanNumber = mstSpectrum.getScanNumber();

      if (g_staticParams.bSkipToStartScan && iScanNumber < iFirstScan)
      {
         g_staticParams.bSkipToStartScan = false;

         PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
         iScanNumber = mstSpectrum.getScanNumber();

         // iScanNumber will equal 0 if iFirstScan is not the right scan level
         // So need to keep reading the next scan until we get a non-zero scan number.
         // Must bound on iFileLastScan (the file's actual last scan), not iLastScan
         // (the -L/scanRange.iEnd option) -- iLastScan is still 0 whenever -F is given
         // without -L, which would make this loop body unreachable and leave iScanNumber
         // stuck at 0 for the rest of the search (see ReadPrecursors()'s equivalent loop,
         // which already bounds on iFileLastScan).
         while (iScanNumber == 0 && iFirstScan < iFileLastScan)
         {
            iFirstScan++;
            PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
            iScanNumber = mstSpectrum.getScanNumber();
         }
      }

      if (iScanNumber != 0)
      {
         int iNumClearedPeaks = 0;

         iTmpCount = iScanNumber;

         // iFirstScan and iLastScan are both 0 unless scan range is specified.
         // If -L last scan specified, iFirstScan is set to 1
         // However, if -F is specified, iLastscan is still 0
         // If scan range is specified, need to enforce here.
         if (iLastScan != 0 && iScanNumber > iLastScan)
         {
            _bDoneProcessingAllSpectra = true;
            break;
         }
         if (iFirstScan != 0 && iLastScan != 0 && !(iFirstScan <= iScanNumber && iScanNumber <= iLastScan))
            continue;
         if (iFirstScan != 0 && iLastScan == 0 && iScanNumber < iFirstScan)
            continue;

         // Clear out m/z range if clear_mz_range parameter is specified
         // Accomplish this by setting corresponding intensity to 0
         if (g_staticParams.options.clearMzRange.dEnd > 0.0
               && g_staticParams.options.clearMzRange.dStart <= g_staticParams.options.clearMzRange.dEnd)
         {
            int i=0;

            while (true)
            {
                if (i >= mstSpectrum.size() || mstSpectrum.at(i).mz > g_staticParams.options.clearMzRange.dEnd)
                   break;

                if (mstSpectrum.at(i).mz >= g_staticParams.options.clearMzRange.dStart
                      && mstSpectrum.at(i).mz <= g_staticParams.options.clearMzRange.dEnd)
                {
                   mstSpectrum.at(i).intensity = 0.0;
                   iNumClearedPeaks++;
                }

               i++;
            }
         }

         if (mstSpectrum.size() - iNumClearedPeaks >= g_staticParams.options.iMinPeaks)
         {
            if (iAnalysisType == AnalysisType_SpecificScanRange && iLastScan > 0 && iScanNumber > iLastScan)
            {
               _bDoneProcessingAllSpectra = true;
               break;
            }

            if (CheckActivationMethodFilter(mstSpectrum.getActivationMethod()))
            {
               // add this hack when 1 thread is specified otherwise session.queries.size() returns 0
               if (g_staticParams.options.iNumThreads == 1)
                  pPreprocessThreadPool->wait_on_threads();

               {
                  std::lock_guard<std::mutex> lk(session.queriesMutex);
                  // this needed because processing can add multiple spectra at a time
                  iNumSpectraLoaded = (int)session.queries.size();
                  iNumSpectraLoaded++;
               }

               pPreprocessThreadPool->wait_for_available_thread();

               //-->MH
               //If there are no Z-lines, filter the spectrum for charge state
               //run filter here.

               PreprocessThreadData *pPreprocessThreadData = new PreprocessThreadData(mstSpectrum, iAnalysisType, iFileLastScan);
               pPreprocessThreadData->pSession = &session;

               pPreprocessThreadPool->doJob(std::bind(PreprocessThreadProc, pPreprocessThreadData, pPreprocessThreadPool));
            }
         }

         iTotalScans++;
      }
      else if (IsValidInputType(g_staticParams.inputFile.iInputType))
      {
         _bDoneProcessingAllSpectra = true;
         break;
      }
      else
      {
         // What happens here when iScanNumber == 0 and it is an mzXML file?
         // Best way to deal with this is to keep trying to read but track each
         // attempt and break when the count goes past the mzXML's last scan.
         iTmpCount++;

         if (iTmpCount > iFileLastScan)
         {
            _bDoneProcessingAllSpectra = true;
            break;
         }
      }

      {
         std::lock_guard<std::mutex> lk(session.queriesMutex);
         if (CheckExit(iAnalysisType,
                       iScanNumber,
                       iTotalScans,
                       iLastScan,
                       mstReader.getLastScan(),
                       iNumSpectraLoaded,
                       0))
         {
            break;
         }
      }

   }

   // Wait for active preprocess threads to complete processing.
   pPreprocessThreadPool->wait_on_threads();

   Threading::DestroyMutex(_maxChargeMutex);

   bool bSucceeded = !g_cometStatus.IsError() && !g_cometStatus.IsCancel();

   return bSucceeded;
}


void CometPreprocess::PreprocessThreadProc(PreprocessThreadData *pPreprocessThreadData,
                                           ThreadPool* /*tp*/)
{
   // This returns false if it fails, but the errors are already logged
   // so no need to check the return value here.

   int i;

   //MH: Grab available array from shared memory pool.
   // Must release the mutex between polls: a slot is only ever released by a
   // PreprocessThreadData destructor (CometPreprocess.h) that itself locks this
   // same mutex, so holding it across the whole spin would make that release
   // (and therefore this wait) unable to ever succeed -- currently unreachable
   // only because the pool is always sized to iNumThreads, so a slot is always
   // immediately free.
   auto tStartTime = std::chrono::high_resolution_clock::now();
   const auto timeout_duration = std::chrono::seconds(240);

   while (true)
   {
      Threading::LockMutex(g_preprocessMemoryPoolMutex);
      for (i = 0; i < g_staticParams.options.iNumThreads; ++i)
      {
         if (pbMemoryPool[i] == false)
         {
            pbMemoryPool[i] = true;
            break;
         }
      }
      Threading::UnlockMutex(g_preprocessMemoryPoolMutex);

      if (i < g_staticParams.options.iNumThreads
         || std::chrono::high_resolution_clock::now() - tStartTime > timeout_duration)
      {
         break;
      }

      std::this_thread::sleep_for(std::chrono::milliseconds(1));
   }

   if (i == g_staticParams.options.iNumThreads)
   {
      logerr(" Error - could not find available memory pool for MS2 preprocessing thread.\n");
      delete pPreprocessThreadData;
      pPreprocessThreadData = NULL;
      return;
   }

   //MH: Give memory manager access to the thread.
   pPreprocessThreadData->SetMemory(&pbMemoryPool[i]);

   PreprocessSpectrum(pPreprocessThreadData->mstSpectrum,
         ppdTmpRawDataArr[i],
         ppdTmpFastXcorrDataArr[i],
         ppdTmpCorrelationDataArr[i],
         ppfFastXcorrData[i],
         ppfFastXcorrDataNL[i],
         ppfSpScoreData[i],
         pPreprocessThreadData->pSession);

   delete pPreprocessThreadData;
   pPreprocessThreadData = NULL;
}


void CometPreprocess::PreprocessThreadProcMS1(PreprocessThreadData* pPreprocessThreadDataMS1,
                                              ThreadPool* /*tp*/,
                                              const double dMaxQueryRT,
                                              const double dMaxSpecLibRT)
{
   // This returns false if it fails, but the errors are already logged
   // so no need to check the return value here.

   int i;

   // See the equivalent wait in PreprocessThreadProc() above: the mutex must be
   // released between polls, not held for the whole spin, since a slot is only
   // released by a PreprocessThreadData destructor that locks this same mutex.
   auto tStartTime = std::chrono::high_resolution_clock::now();
   const auto timeout_duration = std::chrono::seconds(240);

   while (true)
   {
      Threading::LockMutex(g_preprocessMemoryPoolMutex);
      for (i = 0; i < g_staticParams.options.iNumThreads; ++i)
      {
         if (pbMemoryPool[i] == false)
         {
            pbMemoryPool[i] = true;
            break;
         }
      }
      Threading::UnlockMutex(g_preprocessMemoryPoolMutex);

      if (i < g_staticParams.options.iNumThreads
         || std::chrono::high_resolution_clock::now() - tStartTime > timeout_duration)
      {
         break;
      }

      std::this_thread::sleep_for(std::chrono::milliseconds(1));
   }

   if (i == g_staticParams.options.iNumThreads)
   {
      logerr(" Error - could not find available memory pool for MS1 preprocessing thread.\n");
      delete pPreprocessThreadDataMS1;
      pPreprocessThreadDataMS1 = NULL;
      return;
   }

   //MH: Give memory manager access to the thread.
   pPreprocessThreadDataMS1->SetMemory(&pbMemoryPool[i]);

   double* pdTmpRawData = ppdTmpRawDataArr[i];
   double* pdTmpFastXcorrData = ppdTmpFastXcorrDataArr[i];

   size_t iTmp = (size_t)(g_staticParams.iArraySizeGlobal * sizeof(double));
   memset(pdTmpRawData, 0, iTmp);
   memset(pdTmpFastXcorrData, 0, iTmp);

   // take pPreprocessThreadData->mstSpectrum and store in g_vSpecLib

   SpecLibStruct pTmp;
   pTmp.iLibEntry = pPreprocessThreadDataMS1->mstSpectrum.getScanNumber();
   pTmp.iNumPeaks = pPreprocessThreadDataMS1->mstSpectrum.size();
   pTmp.fRTime = (float)(pPreprocessThreadDataMS1->mstSpectrum.getRTime() * 60.0);  // convert from minutes to seconds
   // scale the RT to query gradient length
   pTmp.fRTime = (float)(pTmp.fRTime * dMaxQueryRT / dMaxSpecLibRT);

   if (pTmp.iNumPeaks <= 0)
   {
      // Empty MS1 spectrum -- nothing to bin/normalize; skip it rather than
      // underflowing the "iNumPeaks - 1" index into mstSpectrum below.
      delete pPreprocessThreadDataMS1;
      pPreprocessThreadDataMS1 = NULL;
      return;
   }

   double dLargestMass = pPreprocessThreadDataMS1->mstSpectrum.at(pTmp.iNumPeaks - 1).mz;
   if (dLargestMass > g_staticParams.options.dMS1MaxMass)
      dLargestMass = g_staticParams.options.dMS1MaxMass;
   int iArraySizeMS1 = BINPREC(dLargestMass) + 1;

   pTmp.uiArraySizeMS1 = (unsigned int)iArraySizeMS1;

   // allocate array to store spectrum as array

   // modify array to fast xcorr after normalizing intensities to 100

   int iBinMass;
   double dInten;

   for (int ii = 0; ii < pPreprocessThreadDataMS1->mstSpectrum.size(); ++ii)
   {
      double dMass = pPreprocessThreadDataMS1->mstSpectrum.at(ii).mz;

      if (g_staticParams.options.dMS1MinMass <= dMass && dMass <= g_staticParams.options.dMS1MaxMass)
      {
         dInten = sqrt(pPreprocessThreadDataMS1->mstSpectrum.at(ii).intensity);
         iBinMass = BINPREC(dMass);

         if (pdTmpRawData[iBinMass] < dInten)
            pdTmpRawData[iBinMass] = dInten;
      }
   }

   // For spectral processing, make the spectrum a unit vector
   double dMagnitude = 0.0;
   double dMaxInten = -1e9;
   for (int i = 0; i < iArraySizeMS1; ++i)
      dMagnitude += pdTmpRawData[i] * pdTmpRawData[i];
   dMagnitude = sqrt(dMagnitude);
   for (int i = 0; i < iArraySizeMS1; ++i)
   {
      // dMagnitude is 0 when every binned intensity is 0 (e.g. all peaks fell
      // outside [dMS1MinMass, dMS1MaxMass]) -- leave the bin at 0 rather than
      // dividing 0/0 into NaN.
      if (dMagnitude > 0.0)
         pdTmpFastXcorrData[i] = pdTmpRawData[i] / dMagnitude;

      if (pdTmpFastXcorrData[i] > dMaxInten)
         dMaxInten = pdTmpFastXcorrData[i];
   }

   pTmp.fScaleMaxInten = (float)dMaxInten;
   pTmp.fScaleMinInten = 0.0;

   pTmp.pfUnitVector = new float[iArraySizeMS1];
   memset(pTmp.pfUnitVector, 0, sizeof(float) * iArraySizeMS1);

   for (int i = 0; i < iArraySizeMS1; ++i)
   {
      pTmp.pfUnitVector[i] = (float)(pdTmpFastXcorrData[i]);
   }

   Threading::LockMutex(g_pvQueryMutex);  // use g_pvQueryMutex to protext g_vSpecLib

   g_vSpecLib.push_back(pTmp);
   Threading::UnlockMutex(g_pvQueryMutex);

   delete pPreprocessThreadDataMS1;
   pPreprocessThreadDataMS1 = NULL;
}


bool CometPreprocess::DoneProcessingAllSpectra()
{
   return _bDoneProcessingAllSpectra;
}


bool CometPreprocess::Preprocess(struct Query *pScoring,
                                 Spectrum& mstSpectrum,
                                 double *pdTmpRawData,
                                 double *pdTmpFastXcorrData,
                                 double *pdTmpCorrelationData,
                                 float *pfFastXcorrData,
                                 float *pfFastXcorrDataNL,
                                 float *pfSpScoreData,
                                 FusedSparseArena *pArena,
                                 FusedPointerArena *pPtrArena)
{
   int i;
   int x;
   int y;
   struct PreprocessStruct pPre;

   pPre.iHighestIon = 0;
   pPre.dHighestIntensity = 0;

   // P9: only zero the region MakeCorrData()/the xcorr-building loop below can actually
   // read or write, not the full iArraySizeGlobal -- these buffers are a per-thread batch
   // scratch pool reused across many spectra, so under-zeroing risks the exact stale-data
   // bug docs/20260714_EvalueJitter.md Phase 3 already found and fixed for the RTS
   // thread-local-pool path (PreprocessSingleSpectrumCore's iZeroBound): MakeCorrData()
   // reads/writes up to pPre.iHighestIon, which the peak-loading loop below can push past
   // iArraySize for any peak below dExpPepMass+50 -- not yet known at this point in the
   // function, so this mirrors iZeroBound's formula directly from dExpPepMass+50 rather
   // than depending on a value computed later.
   const int iArraySize = pScoring->_spectrumInfoInternal.iArraySize;
   const int iZeroBound = ComputeZeroBound(iArraySize, pScoring->_pepMassInfo.dExpPepMass);
   size_t iTmp = (size_t)(iZeroBound + g_staticParams.iXcorrProcessingOffset) * sizeof(double);
   memset(pdTmpRawData, 0, iTmp);
   memset(pdTmpFastXcorrData, 0, iTmp);
   memset(pdTmpCorrelationData, 0, iTmp);

   // pdTmpRawData is a binned array holding raw data
   if (!LoadIons(pScoring, pdTmpRawData, mstSpectrum, &pPre))
   {
      return false;
   }

   // get mzML nativeID
   char szNativeID[SIZE_NATIVEID];
   if (mstSpectrum.getNativeID(szNativeID, SIZE_NATIVEID))
      strcpy(pScoring->_spectrumInfoInternal.szNativeID, szNativeID);
   else
      pScoring->_spectrumInfoInternal.szNativeID[0]='\0';

   // scan window: the acquisition range when the file carries one, else the observed extremes
   SetScanWindow(pScoring, mstSpectrum.getScanWindowLower(), mstSpectrum.getScanWindowUpper(), pPre.dLowestMz, pPre.dHighestMz);

   // Create data for correlation analysis.
   // pdTmpRawData intensities are normalized to 100; pdTmpCorrelationData is windowed
   MakeCorrData(pdTmpRawData, pdTmpCorrelationData, pPre.iHighestIon, pPre.dHighestIntensity);

   // Make fast xcorr spectrum.
   double dSum = 0.0;
   int iTmpRange = 2 * g_staticParams.iXcorrProcessingOffset + 1;
   double dTmp = 1.0 / (iTmpRange - 1.0);
   double dMinXcorrInten = 0.0;

   dSum = 0.0;
   for (i = 0; i < g_staticParams.iXcorrProcessingOffset; ++i)
      dSum += pdTmpCorrelationData[i];
   for (i = g_staticParams.iXcorrProcessingOffset; i < pScoring->_spectrumInfoInternal.iArraySize + g_staticParams.iXcorrProcessingOffset; ++i)
   {
      if (dMinXcorrInten < pdTmpCorrelationData[i])
         dMinXcorrInten = pdTmpCorrelationData[i];

      if (i < pScoring->_spectrumInfoInternal.iArraySize)
         dSum += pdTmpCorrelationData[i];
      if (i >= iTmpRange)
         dSum -= pdTmpCorrelationData[i - iTmpRange];
      pdTmpFastXcorrData[i - g_staticParams.iXcorrProcessingOffset] = (dSum - pdTmpCorrelationData[i - g_staticParams.iXcorrProcessingOffset]) * dTmp;
   }

   pScoring->iMinXcorrHisto = (int)(dMinXcorrInten * 10.0 * 0.005 + 0.5);

   pfFastXcorrData[0] = 0.0;
   for (i=1; i<pScoring->_spectrumInfoInternal.iArraySize; ++i)
   {
      double dTmp = pdTmpCorrelationData[i] - pdTmpFastXcorrData[i];

      pfFastXcorrData[i] = (float)dTmp;

      // Add flanking peaks if used
      if (g_staticParams.ionInformation.iTheoreticalFragmentIons == 0)
      {
         int iTmp;

         iTmp = i-1;
         pfFastXcorrData[i] += (float) ((pdTmpCorrelationData[iTmp] - pdTmpFastXcorrData[iTmp])*0.5);

         iTmp = i+1;
         if (iTmp < pScoring->_spectrumInfoInternal.iArraySize)
            pfFastXcorrData[i] += (float) ((pdTmpCorrelationData[iTmp] - pdTmpFastXcorrData[iTmp])*0.5);
      }

      // If A, B or Y ions and their neutral loss selected, roll in -17/-18 contributions to pfFastXcorrDataNL
      if (g_staticParams.ionInformation.bUseWaterAmmoniaLoss
            && (g_staticParams.ionInformation.iIonVal[ION_SERIES_A]
               || g_staticParams.ionInformation.iIonVal[ION_SERIES_B]
               || g_staticParams.ionInformation.iIonVal[ION_SERIES_Y]))
      {
         int iTmp;

         pfFastXcorrDataNL[i] = pfFastXcorrData[i];

         iTmp = i-g_staticParams.precalcMasses.iMinus17;
         if (iTmp>= 0)
         {
            pfFastXcorrDataNL[i] += (float)((pdTmpCorrelationData[iTmp] - pdTmpFastXcorrData[iTmp]) * 0.2);
         }

         iTmp = i-g_staticParams.precalcMasses.iMinus18;
         if (iTmp>= 0)
         {
            pfFastXcorrDataNL[i] += (float)((pdTmpCorrelationData[iTmp] - pdTmpFastXcorrData[iTmp]) * 0.2);
         }
      }
   }

   pScoring->iFastXcorrDataSize = (pScoring->_spectrumInfoInternal.iArraySize / SPARSE_MATRIX_SIZE) + 1;

   // Using sparse matrix which means we free pScoring->pfFastXcorrData, ->pfFastXcorrDataNL here
   // If A, B or Y ions and their neutral loss selected, roll in -17/-18 contributions to pfFastXcorrDataNL.
   if (g_staticParams.ionInformation.bUseWaterAmmoniaLoss
         && (g_staticParams.ionInformation.iIonVal[ION_SERIES_A]
            || g_staticParams.ionInformation.iIonVal[ION_SERIES_B]
            || g_staticParams.ionInformation.iIonVal[ION_SERIES_Y]))
   {

      if (pPtrArena != nullptr)
      {
         try
         {
            pScoring->ppfSparseFastXcorrDataNL = pPtrArena->AllocSpan(pScoring->iFastXcorrDataSize);
            pScoring->bSparsePointerArraysFromPool = true;
         }
         catch (std::bad_alloc& ba)
         {
            string strErrorMsg =" Error - AllocSpan(pScoring->ppfSparseFastXcorrDataNL["
               + std::to_string(pScoring->iFastXcorrDataSize) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
               + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
               + "parameters to address mitigate memory use.\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }
      }
      else
      {
         try
         {
            pScoring->ppfSparseFastXcorrDataNL = new float*[pScoring->iFastXcorrDataSize]();
         }
         catch (std::bad_alloc& ba)
         {
            string strErrorMsg =" Error - new(pScoring->ppfSparseFastXcorrDataNL["
               + std::to_string(pScoring->iFastXcorrDataSize) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
               + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
               + "parameters to address mitigate memory use.\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }
      }

      for (i=1; i<pScoring->_spectrumInfoInternal.iArraySize; ++i)
      {
         if (pfFastXcorrDataNL[i]>FLOAT_ZERO || pfFastXcorrDataNL[i]<-FLOAT_ZERO)
         {
            x=i/SPARSE_MATRIX_SIZE;
            if (pScoring->ppfSparseFastXcorrDataNL[x]==NULL)
            {
               if (pArena != nullptr)
               {
                  try
                  {
                     pScoring->ppfSparseFastXcorrDataNL[x] = pArena->AllocBlock();
                     pScoring->bSparseFromPool = true;
                  }
                  catch (std::bad_alloc& ba)
                  {
                     string strErrorMsg =" Error - AllocBlock(pScoring->ppfSparseFastXcorrDataNL["
                        + std::to_string(x) + "][" + std::to_string(SPARSE_MATRIX_SIZE) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
                        + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
                        + "parameters to address mitigate memory use.\n";
                     g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                     logerr(strErrorMsg);
                     return false;
                  }
               }
               else
               {
                  try
                  {
                     pScoring->ppfSparseFastXcorrDataNL[x] = new float[SPARSE_MATRIX_SIZE]();
                  }
                  catch (std::bad_alloc& ba)
                  {
                     string strErrorMsg =" Error - new(pScoring->ppfSparseFastXcorrDataNL["
                        + std::to_string(x) + "][" + std::to_string(SPARSE_MATRIX_SIZE) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
                        + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
                        + "parameters to address mitigate memory use.\n";
                     g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                     logerr(strErrorMsg);
                     return false;
                  }
                  for (y=0; y<SPARSE_MATRIX_SIZE; ++y)
                     pScoring->ppfSparseFastXcorrDataNL[x][y]=0;
               }
            }
            y=i-(x*SPARSE_MATRIX_SIZE);
            pScoring->ppfSparseFastXcorrDataNL[x][y] = pfFastXcorrDataNL[i];
         }
      }
   }

   //MH: Fill sparse matrix
   if (pPtrArena != nullptr)
   {
      try
      {
         pScoring->ppfSparseFastXcorrData = pPtrArena->AllocSpan(pScoring->iFastXcorrDataSize);
         pScoring->bSparsePointerArraysFromPool = true;
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg =" Error - AllocSpan(pScoring->ppfSparseFastXcorrData["
            + std::to_string(pScoring->iFastXcorrDataSize) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }
   else
   {
      try
      {
         pScoring->ppfSparseFastXcorrData = new float*[pScoring->iFastXcorrDataSize]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg =" Error - new(pScoring->ppfSparseFastXcorrData["
            + std::to_string(pScoring->iFastXcorrDataSize) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   for (i=1; i<pScoring->_spectrumInfoInternal.iArraySize; ++i)
   {
      if (pfFastXcorrData[i]>FLOAT_ZERO || pfFastXcorrData[i]<-FLOAT_ZERO)
      {
         x=i/SPARSE_MATRIX_SIZE;
         if (pScoring->ppfSparseFastXcorrData[x]==NULL)
         {
            if (pArena != nullptr)
            {
               try
               {
                  pScoring->ppfSparseFastXcorrData[x] = pArena->AllocBlock();
                  pScoring->bSparseFromPool = true;
               }
               catch (std::bad_alloc& ba)
               {
                  string strErrorMsg =" Error - AllocBlock(pScoring->ppfSparseFastXcorrData["
                     + std::to_string(x) + "][" + std::to_string(SPARSE_MATRIX_SIZE) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
                     + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
                     + "parameters to address mitigate memory use.\n";
                  g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                  logerr(strErrorMsg);
                  return false;
               }
            }
            else
            {
               try
               {
                  pScoring->ppfSparseFastXcorrData[x] = new float[SPARSE_MATRIX_SIZE]();
               }
               catch (std::bad_alloc& ba)
               {
                  string strErrorMsg =" Error - new(pScoring->ppfSparseFastXcorrData["
                     + std::to_string(x) + "][" + std::to_string(SPARSE_MATRIX_SIZE) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
                     + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
                     + "parameters to address mitigate memory use.\n";
                  g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                  logerr(strErrorMsg);
                  return false;
               }
               for (y=0; y<SPARSE_MATRIX_SIZE; ++y)
                  pScoring->ppfSparseFastXcorrData[x][y]=0;
            }
         }
         y=i-(x*SPARSE_MATRIX_SIZE);
         pScoring->ppfSparseFastXcorrData[x][y] = pfFastXcorrData[i];
      }
   }

   // Create data for sp scoring which is just the binned peaks normalized to max inten 100
   for (i = 0; i < pScoring->_spectrumInfoInternal.iArraySize; ++i)
   {
      pfSpScoreData[i] = (float)(100.0 * pdTmpRawData[i] / pPre.dHighestIntensity);
   }
   BuildNormGrid(pScoring, pfSpScoreData, pScoring->_spectrumInfoInternal.iArraySize, pPre.iHighestIon);

   // MH: Fill sparse matrix for SpScore
   pScoring->iSpScoreData = pScoring->_spectrumInfoInternal.iArraySize / SPARSE_MATRIX_SIZE + 1;

   if (pPtrArena != nullptr)
   {
      try
      {
         pScoring->ppfSparseSpScoreData = pPtrArena->AllocSpan(pScoring->iSpScoreData);
         pScoring->bSparsePointerArraysFromPool = true;
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg =" Error - AllocSpan(pScoring->ppfSparseSpScoreData["
            + std::to_string(pScoring->iSpScoreData) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }
   else
   {
      try
      {
         pScoring->ppfSparseSpScoreData = new float*[pScoring->iSpScoreData]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg =" Error - new(pScoring->ppfSparseSpScoreData["
            + std::to_string(pScoring->iSpScoreData) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   for (i=0; i<pScoring->_spectrumInfoInternal.iArraySize; ++i)
   {
      if (pfSpScoreData[i] > FLOAT_ZERO)
      {
         x=i/SPARSE_MATRIX_SIZE;
         if (pScoring->ppfSparseSpScoreData[x]==NULL)
         {
            if (pArena != nullptr)
            {
               try
               {
                  pScoring->ppfSparseSpScoreData[x] = pArena->AllocBlock();
                  pScoring->bSparseFromPool = true;
               }
               catch (std::bad_alloc& ba)
               {
                  string strErrorMsg =" Error - AllocBlock(pScoring->ppfSparseSpScoreData["
                     + std::to_string(x) + "][" + std::to_string(SPARSE_MATRIX_SIZE) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
                     + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
                     + "parameters to address mitigate memory use.\n";
                  g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                  logerr(strErrorMsg);
                  return false;
               }
            }
            else
            {
               try
               {
                  pScoring->ppfSparseSpScoreData[x] = new float[SPARSE_MATRIX_SIZE]();
               }
               catch (std::bad_alloc& ba)
               {
                  string strErrorMsg =" Error - new(pScoring->ppfSparseSpScoreData["
                     + std::to_string(x) + "][" + std::to_string(SPARSE_MATRIX_SIZE) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
                     + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
                     + "parameters to address mitigate memory use.\n";
                  g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                  logerr(strErrorMsg);
                  return false;
               }
               for (y=0; y<SPARSE_MATRIX_SIZE; ++y)
                  pScoring->ppfSparseSpScoreData[x][y]=0;
            }
         }
         y=i-(x*SPARSE_MATRIX_SIZE);
         pScoring->ppfSparseSpScoreData[x][y] = pfSpScoreData[i];
      }
   }

   return true;
}

// Shared core: builds a fully preprocessed Query* from the input spectrum data.
// Does NOT push the Query* into g_pvQuery.  Returns nullptr on failure.
//
// When bUseThreadLocalPool=true (RTS path only):
//   - The 5 scratch buffers are taken from the per-thread RtsScratch pool instead
//     of being heap-allocated, eliminating 5 new[]/delete[] pairs per spectrum.
//   - pdTmpSpectrum is ignored; g_rtsScratch.pdTmpRawData is used instead.
//   - Sparse matrix child arrays come from the pool (Query::bSparseFromPool=true).
//   - Only the region [0, iArraySize + iXcorrOffset) is zeroed rather than
//     the full iArraySizeGlobal, saving significant memset time.
Query* CometPreprocess::PreprocessSingleSpectrumCore(int iPrecursorCharge,
                                                     double dMZ,
                                                     double *pdMass,
                                                     double *pdInten,
                                                     int iNumPeaks,
                                                     double *pdTmpSpectrum,
                                                     bool bUseThreadLocalPool)
{
   // Unlike the batch/fused charge-guessing loops (which only ever generate charges already
   // bounded by iMaxPrecursorCharge before creating a Query), this RTS single-spectrum entry
   // takes iPrecursorCharge straight from the caller (e.g. a C# RTS host) with no bounds check
   // of its own. usiChargeState drives loop bounds and array indices sized up to
   // MAX_PRECURSOR_CHARGE (uiBinnedPrecursorNL et al.) further downstream, so an unclamped
   // charge >= that limit -- or <= 0, which would wrap huge when stored into the unsigned
   // usiChargeState -- would index past those arrays. REJECT out-of-range charges rather
   // than clamping them: RTS hosts pass 0 for "charge unknown" (SearchMS1MS2.cs does this
   // whenever a scan's trailer lacks a Charge State entry), and clamping 0 to 1 would
   // silently search the spectrum as a 1+ precursor at m/z-as-mass, confidently returning
   // wrong-mass PSMs where the pre-clamp behavior (dMass ~= a proton) found nothing.
   if (iPrecursorCharge < 1 || iPrecursorCharge > MAX_PRECURSOR_CHARGE)
      return nullptr;

   double dMass = dMZ * iPrecursorCharge - PROTON_MASS * (iPrecursorCharge - 1);

   Query *pScoring = new Query();

   pScoring->_pepMassInfo.dExpPepMass = dMass;
   pScoring->_spectrumInfoInternal.usiChargeState = iPrecursorCharge;
   pScoring->_spectrumInfoInternal.dTotalIntensity = 0.0;
   pScoring->_spectrumInfoInternal.iScanNumber = 0;
   pScoring->_spectrumInfoInternal.fRTime = 0.0;
   pScoring->_spectrumInfoInternal.szNativeID[0] = '\0';
   // no acquisition range on this path: use the observed extremes of the caller's peak list
   pScoring->_spectrumInfoInternal.dScanWindowLow = 0.0;
   pScoring->_spectrumInfoInternal.dScanWindowHigh = 0.0;
   for (int i = 0; i < iNumPeaks; ++i)
   {
      if (pdMass[i] <= 0.0)
         continue;
      if (pScoring->_spectrumInfoInternal.dScanWindowLow == 0.0 || pdMass[i] < pScoring->_spectrumInfoInternal.dScanWindowLow)
         pScoring->_spectrumInfoInternal.dScanWindowLow = pdMass[i];
      if (pdMass[i] > pScoring->_spectrumInfoInternal.dScanWindowHigh)
         pScoring->_spectrumInfoInternal.dScanWindowHigh = pdMass[i];
   }

   if (iPrecursorCharge == 1)
      pScoring->_spectrumInfoInternal.usiMaxFragCharge = 1;
   else
   {
      pScoring->_spectrumInfoInternal.usiMaxFragCharge = iPrecursorCharge - 1;

      if (pScoring->_spectrumInfoInternal.usiMaxFragCharge > g_staticParams.options.iMaxFragmentCharge)
         pScoring->_spectrumInfoInternal.usiMaxFragCharge = g_staticParams.options.iMaxFragmentCharge;
   }

   // Enforce the same clear_mz_range + minimum_peaks filters batch applies via
   // ApplySpectrumFilters() (this file, ~line 259) before a spectrum is even
   // turned into a Query, so RTS and batch consider the same set of spectra
   // searchable. Confirmed missing here by a full-proteome batch-vs-RTS
   // comparison: batch silently dropped ~1728/42030 real spectra (below
   // minimum_peaks) that RTS went on to weakly "identify" since it had no
   // equivalent gate. clear_mz_range peaks are treated as zero-intensity
   // inline below (via bInClearRange) rather than mutating the caller-owned
   // pdMass/pdInten arrays, matching batch's zeroed-in-place end result
   // without the side effect on caller memory.
   const bool bClearMzRangeActive = (g_staticParams.options.clearMzRange.dEnd > 0.0
         && g_staticParams.options.clearMzRange.dStart <= g_staticParams.options.clearMzRange.dEnd);

   auto bInClearRange = [bClearMzRangeActive, pdMass](int i) -> bool
   {
      return bClearMzRangeActive
         && pdMass[i] >= g_staticParams.options.clearMzRange.dStart
         && pdMass[i] <= g_staticParams.options.clearMzRange.dEnd;
   };

   int iNumClearedPeaks = 0;
   if (bClearMzRangeActive)
   {
      for (int i = 0; i < iNumPeaks; ++i)
      {
         if (bInClearRange(i))
            ++iNumClearedPeaks;
      }
   }

   if (iNumPeaks - iNumClearedPeaks < g_staticParams.options.iMinPeaks)
   {
      delete pScoring;
      return nullptr;
   }

   // This RTS single-spectrum path takes dMZ/iPrecursorCharge straight from the caller with
   // no mass-range check of its own (see CometSearchManager.cpp's DoSingleSpectrumSearch...()
   // entry gate, which checks the upper bound before ever reaching here but isn't a substitute
   // for clamping the array this function itself allocates against) -- ComputeClampedArraySize
   // clamps defensively so an out-of-configured-range precursor can't drive downstream
   // pool-array writes/reads past iArraySizeGlobal, the size those pools are actually
   // allocated to.
   pScoring->_spectrumInfoInternal.iArraySize = ComputeClampedArraySize(pScoring->_pepMassInfo.dExpPepMass);

   if (!AdjustMassTol(pScoring))
   {
      delete pScoring;
      return nullptr;
   }

#ifdef RTS_TIMING
   using hrc = std::chrono::high_resolution_clock;
   using chus = std::chrono::microseconds;
   hrc::time_point tP0 = {}, tP1 = {}, tP2 = {}, tP3 = {}, tP4 = {}, tP5 = {};
   if (bUseThreadLocalPool)
      tP0 = hrc::now();
#endif

   // --- Scratch buffer setup ---
   //
   // RTS path  (bUseThreadLocalPool=true): use pre-allocated per-thread buffers.
   //   - Zero only [0, iZeroBound + iXcorrProcessingOffset) -- the region actually
   //     read/written -- instead of the full iArraySizeGlobal.
   //
   // Batch path (bUseThreadLocalPool=false): allocate on heap as before.

   const int    iArraySize   = pScoring->_spectrumInfoInternal.iArraySize;
   const int    iXcorrOffset = g_staticParams.iXcorrProcessingOffset;
   size_t iGlobalBytes = (size_t)g_staticParams.iArraySizeGlobal;

   // pPre.iHighestIon (set below) can exceed iArraySize: the peak-loading loop
   // updates it for every peak below dExpPepMass+50 unconditionally, even peaks
   // whose bin is >= iArraySize and therefore never written into pdTmpRawData
   // (guarded by "iBinIon < iArraySize" below). MakeCorrData()'s window-size
   // calculation uses the real iHighestIon, so on the RTS thread-local-pool path
   // the zeroed region must cover that same worst case -- not just iArraySize --
   // or MakeCorrData reads stale pdTmpRawData left behind by a larger spectrum
   // previously processed on this thread (see docs/20260714_EvalueJitter.md Phase 3).
   // An earlier fix instead clamped the iHighestIon *value* passed to MakeCorrData()
   // to iArraySize-1, which avoided the stale read but made MakeCorrData compute a
   // different (smaller) window size than the batch path -- which never clamps,
   // since its buffers are always freshly zeroed to the full iArraySizeGlobal --
   // producing genuinely different XCorr/E-value results between RTS and batch for
   // any spectrum with a real peak in the dExpPepMass+cushion..dExpPepMass+50 gap
   // (confirmed via tests/rts_repro against a full human-proteome FI_DB search: 21
   // peptide-ID and ~1500 XCorr/E-value mismatches out of 27,862 shared PSMs,
   // thread-count-independent, absent from small synthetic fixtures whose peaks
   // never reach the gap). Zeroing up to the true worst case instead lets RTS pass
   // the unclamped iHighestIon to MakeCorrData(), matching batch exactly.
   const int iZeroBound = ComputeZeroBound(iArraySize, pScoring->_pepMassInfo.dExpPepMass);

   double *pdTmpRawData;
   double *pdTmpFastXcorrData;
   double *pdTmpCorrelationData;
   float  *pfFastXcorrData;
   float  *pfFastXcorrDataNL;
   float  *pfSpScoreData;

   if (bUseThreadLocalPool)
   {
      g_rtsScratch.EnsureInitialized();
      g_rtsScratch.ResetForNewSpectrum();

      pdTmpRawData         = g_rtsScratch.pdTmpRawData;
      pdTmpFastXcorrData   = g_rtsScratch.pdTmpFastXcorrData;
      pdTmpCorrelationData = g_rtsScratch.pdTmpCorrelationData;
      pfFastXcorrData      = g_rtsScratch.pfFastXcorrData;
      pfFastXcorrDataNL    = g_rtsScratch.pfFastXcorrDataNL;
      pfSpScoreData        = g_rtsScratch.pfSpScoreData;

      pScoring->bSparseFromPool = true;

      // Zero only the region that will be accessed. pdTmpCorrelationData and
      // pdTmpFastXcorrData are read up to iZeroBound + iXcorrOffset by
      // MakeCorrData()/the sliding-window loop (see iZeroBound comment above);
      // pfFastXcorrData/pfFastXcorrDataNL/pfSpScoreData are only ever indexed
      // up to iArraySize, so they don't need the wider bound.
      const size_t nD = (size_t)(iZeroBound + iXcorrOffset);
      const size_t nF = (size_t)iArraySize;
      memset(pdTmpRawData,         0, nD * sizeof(double));
      memset(pdTmpFastXcorrData,   0, nD * sizeof(double));
      memset(pdTmpCorrelationData, 0, nD * sizeof(double));
      memset(pfFastXcorrData,      0, nF * sizeof(float));
      memset(pfFastXcorrDataNL,    0, nF * sizeof(float));
      memset(pfSpScoreData,        0, nF * sizeof(float));
   }
   else
   {
      pdTmpRawData         = pdTmpSpectrum;          // reuse caller-provided buffer
      pdTmpFastXcorrData   = new double[iGlobalBytes]();
      pdTmpCorrelationData = new double[iGlobalBytes]();
      pfFastXcorrData      = new float[iGlobalBytes]();
      pfFastXcorrDataNL    = new float[iGlobalBytes]();
      pfSpScoreData        = new float[iGlobalBytes]();

      // Zero the raw data buffer (caller may not have cleared it)
      memset(pdTmpRawData, 0, iGlobalBytes * sizeof(double));
   }

#ifdef RTS_TIMING
   if (bUseThreadLocalPool)
      tP1 = hrc::now();
#endif

   struct PreprocessStruct pPre;
   pPre.iHighestIon = 0;
   pPre.dHighestIntensity = 0;

   // remove_precursor_peak = 4 windows, needed before the fragment-index peak selection below
   PrecursorRemovalMode4 prm4Early;
   if (g_staticParams.options.iRemovePrecursor == 4)
      prm4Early.Init(pScoring->_pepMassInfo.dExpPepMass, pScoring->_spectrumInfoInternal.usiChargeState, g_staticParams.options.dRemovePrecursorTol);

   // --- Inline LoadIons logic for raw arrays instead of Spectrum object ---

   // Compute base-peak intensity so we can apply both absolute and percentage cutoffs.
   // Peaks in clear_mz_range are treated as zero-intensity (see bInClearRange above),
   // matching batch's in-place zeroing.
   double dBasePeakIntensity = 0.0;
   for (int i = 0; i < iNumPeaks; ++i)
   {
      if (!bInClearRange(i) && pdInten[i] > dBasePeakIntensity)
         dBasePeakIntensity = pdInten[i];
   }
   // Start with the configured absolute minimum intensity
   double dIntensityCutoff = g_staticParams.options.dMinIntensity;
   // If a minimum percentage of the base-peak intensity is configured, apply it as well
   if (g_staticParams.options.dMinPercentageIntensity > 0.0 && dBasePeakIntensity > 0.0)
   {
      double dPctCutoff = dBasePeakIntensity * g_staticParams.options.dMinPercentageIntensity;
      if (dPctCutoff > dIntensityCutoff)
         dIntensityCutoff = dPctCutoff;
   }

   // Select the top iFragIndexNumSpectrumPeaks peaks BY INTENSITY for
   // vfRawFragmentPeakMass, matching LoadIons()'s explicit mstSpectrum.sortIntensity()
   // call before its equivalent reverse-iteration loop below. Without this, taking
   // the last iFragIndexNumSpectrumPeaks entries of pdMass[]/pdInten[] in their raw
   // input order (native mass-ascending order for a centroided peak list) silently
   // selects the iFragIndexNumSpectrumPeaks HIGHEST-MASS peaks instead of the
   // highest-INTENSITY ones whenever a spectrum has more peaks than that cap -- a
   // scientifically wrong peak selection for FI_DB fragment-ion-index matching (mass
   // has no bearing on how informative a peak is), and a real source of candidate-
   // coverage divergence between this path (RTS single-spectrum search) and
   // LoadIons() (batch search), confirmed by comparing the two paths' raw peak lists
   // for the same spectrum: RTS's list excluded every peak below ~240 Da while
   // batch's included several low-mass, high-intensity peaks (e.g. immonium ions).
   if (g_staticParams.iDbType == DbType::FI_DB)
   {
      std::vector<int> viIntensityOrder;
      viIntensityOrder.reserve(iNumPeaks);
      for (int i = 0; i < iNumPeaks; ++i)
      {
         // Only peaks within the fragindex_min_fragmentmass/fragindex_max_fragmentmass
         // bounds are eligible since peaks outside that range can never match an
         // indexed fragment; matches the bound convention used when building the
         // fragment index in CometFragmentIndex.cpp. Peaks in clear_mz_range are
         // excluded, matching batch's in-place zeroing (see bInClearRange above).
         if (!bInClearRange(i) && pdInten[i] >= dIntensityCutoff && pdInten[i] > 0.0
               && pdMass[i] > g_staticParams.options.dFragIndexMinMass && pdMass[i] < g_staticParams.options.dFragIndexMaxMass)
            viIntensityOrder.push_back(i);
      }

      std::sort(viIntensityOrder.begin(), viIntensityOrder.end(),
         [pdMass, pdInten](int a, int b)
         {
            if (pdInten[a] != pdInten[b])
               return pdInten[a] > pdInten[b];
            return pdMass[a] < pdMass[b];   // deterministic tie-break on an intensity tie
         });

      size_t iCap = (size_t)g_staticParams.options.iFragIndexNumSpectrumPeaks;
      if (viIntensityOrder.size() < iCap)
         iCap = viIntensityOrder.size();

      // remove_precursor_peak = 4: the removed peaks must not seed fragment-index candidates either
      // (same rule as LoadIons()); take the iCap most intense peaks that survive the removal
      pScoring->vfRawFragmentPeakMass.reserve(iCap);
      for (size_t k = 0; k < viIntensityOrder.size() && pScoring->vfRawFragmentPeakMass.size() < iCap; ++k)
      {
         if (prm4Early.iNum == 0 || !prm4Early.Remove(pdMass[viIntensityOrder[k]]))
            pScoring->vfRawFragmentPeakMass.push_back((float)pdMass[viIntensityOrder[k]]);
      }
   }

   // Pre-compute per-spectrum constant values used inside the peak loop.
   // For iRemovePrecursor modes 1/3/4 these m/z values (mode 4: windows) are identical for
   // every peak, so computing them once avoids repeated floating-point divisions.
   const double dExpPepMass  = pScoring->_pepMassInfo.dExpPepMass;
   const int    iCharge      = pScoring->_spectrumInfoInternal.usiChargeState;
   const double dRemTol      = g_staticParams.options.dRemovePrecursorTol;
   const int    iRemovePrec  = g_staticParams.options.iRemovePrecursor;
   const double dMassCutoff  = dExpPepMass + FASTXCORR_ZERO_BOUND_CUSHION;

   double dPrecMZ_mode1 = 0.0;
   double dMZ1_mode3 = 0.0, dMZ2_mode3 = 0.0;
   const PrecursorRemovalMode4& prm4 = prm4Early;

   if (iRemovePrec == 1)
   {
      dPrecMZ_mode1 = (dExpPepMass + (iCharge - 1.0) * PROTON_MASS) / (double)iCharge;
   }
   else if (iRemovePrec == 3)
   {
      dMZ1_mode3 = (dExpPepMass - 79.9799  + (iCharge - 1.0) * PROTON_MASS) / (double)iCharge;
      dMZ2_mode3 = (dExpPepMass - 97.9952  + (iCharge - 1.0) * PROTON_MASS) / (double)iCharge;
   }
   // (mode 4: prm4Early, built above before the fragment-index peak selection)

   for (int i = iNumPeaks - 1; i >= 0; --i)
   {
      double dIon = pdMass[i];
      double dIntensity = bInClearRange(i) ? 0.0 : pdInten[i];

      pScoring->_spectrumInfoInternal.dTotalIntensity += dIntensity;

      if (dIntensity >= dIntensityCutoff && dIntensity > 0.0)
      {
         if (g_staticParams.options.iPrintAScoreProScore)
         {
            pScoring->vRawFragmentPeakMassIntensity.emplace_back(dIon, dIntensity);
         }

         if (dIon < dMassCutoff)
         {
            int iBinIon = BIN(dIon);

            double dSqrtInten = sqrt(dIntensity);

            if (iBinIon > pPre.iHighestIon)
               pPre.iHighestIon = iBinIon;

            if ((iBinIon < iArraySize) && (dSqrtInten > pdTmpRawData[iBinIon]))
            {
               if (iRemovePrec == 1)
               {
                  if (fabs(dIon - dPrecMZ_mode1) > dRemTol)
                  {
                     pdTmpRawData[iBinIon] = dSqrtInten;
                     if (dSqrtInten > pPre.dHighestIntensity)
                        pPre.dHighestIntensity = dSqrtInten;
                  }
               }
               else if (iRemovePrec == 2)
               {
                  int bNotPrec = 1;
                  for (int j = 1; j <= iCharge; ++j)
                  {
                     double dPrecMZ = (dExpPepMass + (j - 1.0) * PROTON_MASS) / (double)(j);
                     if (fabs(dIon - dPrecMZ) < dRemTol)
                     {
                        bNotPrec = 0;
                        break;
                     }
                  }
                  if (bNotPrec)
                  {
                     pdTmpRawData[iBinIon] = dSqrtInten;
                     if (dSqrtInten > pPre.dHighestIntensity)
                        pPre.dHighestIntensity = dSqrtInten;
                  }
               }
               else if (iRemovePrec == 3)
               {
                  if (fabs(dIon - dMZ1_mode3) > dRemTol && fabs(dIon - dMZ2_mode3) > dRemTol)
                  {
                     pdTmpRawData[iBinIon] = dSqrtInten;
                     if (dSqrtInten > pPre.dHighestIntensity)
                        pPre.dHighestIntensity = dSqrtInten;
                  }
               }
               else if (iRemovePrec == 4)  // TMT (CID) precursor-related peaks, see PrecursorRemovalMode4
               {
                  if (!prm4.Remove(dIon))
                  {
                     pdTmpRawData[iBinIon] = dSqrtInten;
                     if (dSqrtInten > pPre.dHighestIntensity)
                        pPre.dHighestIntensity = dSqrtInten;
                  }
               }
               else // iRemovePrecursor==0
               {
                  pdTmpRawData[iBinIon] = dSqrtInten;
                  if (dSqrtInten > pPre.dHighestIntensity)
                     pPre.dHighestIntensity = dSqrtInten;
               }
            }
         }
      }
   }

#ifdef RTS_TIMING
   if (bUseThreadLocalPool)
      tP2 = hrc::now();
#endif

   if (pPre.dHighestIntensity <= 0.0)
   {
      // No usable peaks - clean up and return null
      if (!bUseThreadLocalPool)
      {
         delete[] pdTmpFastXcorrData;
         delete[] pdTmpCorrelationData;
         delete[] pfFastXcorrData;
         delete[] pfFastXcorrDataNL;
         delete[] pfSpScoreData;
      }
      delete pScoring;
      return nullptr;
   }

   // pPre.iHighestIon is updated from every peak's bin above, unconditionally --
   // including peaks whose bin is >= iArraySize, which the ion-loading loop above
   // deliberately never writes into pdTmpRawData for (guarded by "iBinIon < iArraySize").
   // MakeCorrData() below reads/writes pdTmpRawData/pdTmpCorrelationData up to
   // iHighestIon (internally capped by iArraySizeGlobal, not iArraySize -- see the
   // "FIX: need to check why both iArraySize and iHighestIons are used" comment on
   // MakeCorrData() itself), so it is passed through unclamped here, matching the
   // batch path exactly (CometPreprocess::Preprocess() never clamps it either). The
   // RTS thread-local-pool buffers are zeroed up to iZeroBound (see its definition
   // above), which covers this same worst case, so there is no stale-data risk from
   // skipping the clamp -- a previous version of this code instead clamped the value
   // passed to MakeCorrData() to iArraySize-1, which avoided a stale read but made
   // MakeCorrData compute a different (smaller) window size than batch, producing
   // genuinely different XCorr/E-value results for real spectra with a peak in the
   // dExpPepMass+cushion..dExpPepMass+50 gap (see docs/20260714_EvalueJitter.md and
   // the iZeroBound comment above for the full history).
   // --- MakeCorrData: normalize to 100, windowed ---
   MakeCorrData(pdTmpRawData, pdTmpCorrelationData, pPre.iHighestIon, pPre.dHighestIntensity);

#ifdef RTS_TIMING
   if (bUseThreadLocalPool)
      tP3 = hrc::now();
#endif

   // --- Make fast xcorr spectrum ---
   int i;
   double dSum = 0.0;
   int iTmpRange = 2 * g_staticParams.iXcorrProcessingOffset + 1;
   double dTmp = 1.0 / (iTmpRange - 1.0);
   double dMinXcorrInten = 0.0;

   for (i = 0; i < g_staticParams.iXcorrProcessingOffset; ++i)
      dSum += pdTmpCorrelationData[i];
   for (i = iXcorrOffset; i < iArraySize + iXcorrOffset; ++i)
   {
      if (dMinXcorrInten < pdTmpCorrelationData[i])
         dMinXcorrInten = pdTmpCorrelationData[i];

      if (i < iArraySize)
         dSum += pdTmpCorrelationData[i];
      if (i >= iTmpRange)
         dSum -= pdTmpCorrelationData[i - iTmpRange];
      pdTmpFastXcorrData[i - iXcorrOffset] = (dSum - pdTmpCorrelationData[i - iXcorrOffset]) * dTmp;
   }

   pScoring->iMinXcorrHisto = (int)(dMinXcorrInten * 10.0 * 0.005 + 0.5);

   pfFastXcorrData[0] = 0.0;
   for (i = 1; i < iArraySize; ++i)
   {
      double dVal = pdTmpCorrelationData[i] - pdTmpFastXcorrData[i];

      pfFastXcorrData[i] = (float)dVal;

      if (g_staticParams.ionInformation.iTheoreticalFragmentIons == 0)
      {
         int iTmpIdx;
         iTmpIdx = i - 1;
         pfFastXcorrData[i] += (float)((pdTmpCorrelationData[iTmpIdx] - pdTmpFastXcorrData[iTmpIdx]) * 0.5);
         iTmpIdx = i + 1;
         if (iTmpIdx < iArraySize)
            pfFastXcorrData[i] += (float)((pdTmpCorrelationData[iTmpIdx] - pdTmpFastXcorrData[iTmpIdx]) * 0.5);
      }

      if (g_staticParams.ionInformation.bUseWaterAmmoniaLoss
            && (g_staticParams.ionInformation.iIonVal[ION_SERIES_A]
               || g_staticParams.ionInformation.iIonVal[ION_SERIES_B]
               || g_staticParams.ionInformation.iIonVal[ION_SERIES_Y]))
      {
         int iTmpIdx;
         pfFastXcorrDataNL[i] = pfFastXcorrData[i];

         iTmpIdx = i - g_staticParams.precalcMasses.iMinus17;
         if (iTmpIdx >= 0)
            pfFastXcorrDataNL[i] += (float)((pdTmpCorrelationData[iTmpIdx] - pdTmpFastXcorrData[iTmpIdx]) * 0.2);

         iTmpIdx = i - g_staticParams.precalcMasses.iMinus18;
         if (iTmpIdx >= 0)
            pfFastXcorrDataNL[i] += (float)((pdTmpCorrelationData[iTmpIdx] - pdTmpFastXcorrData[iTmpIdx]) * 0.2);
      }
   }

#ifdef RTS_TIMING
   if (bUseThreadLocalPool)
      tP4 = hrc::now();
#endif

   // --- Build sparse matrices on the Query ---
   int x, y;
   pScoring->iFastXcorrDataSize = (iArraySize / SPARSE_MATRIX_SIZE) + 1;

   // Sparse NL matrix
   if (g_staticParams.ionInformation.bUseWaterAmmoniaLoss
         && (g_staticParams.ionInformation.iIonVal[ION_SERIES_A]
            || g_staticParams.ionInformation.iIonVal[ION_SERIES_B]
            || g_staticParams.ionInformation.iIonVal[ION_SERIES_Y]))
   {
      try
      {
         pScoring->ppfSparseFastXcorrDataNL = new float*[pScoring->iFastXcorrDataSize]();
      }
      catch (std::bad_alloc&)
      {
         if (!bUseThreadLocalPool)
         {
            delete[] pdTmpFastXcorrData;
            delete[] pdTmpCorrelationData;
            delete[] pfFastXcorrData;
            delete[] pfFastXcorrDataNL;
            delete[] pfSpScoreData;
         }
         delete pScoring;
         return nullptr;
      }

      for (i = 1; i < iArraySize; ++i)
      {
         if (pfFastXcorrDataNL[i] > FLOAT_ZERO || pfFastXcorrDataNL[i] < -FLOAT_ZERO)
         {
            x = i / SPARSE_MATRIX_SIZE;
            if (pScoring->ppfSparseFastXcorrDataNL[x] == NULL)
            {
               pScoring->ppfSparseFastXcorrDataNL[x] = bUseThreadLocalPool
                  ? g_rtsScratch.AllocSparseChild()
                  : new float[SPARSE_MATRIX_SIZE]();
            }
            y = i - (x * SPARSE_MATRIX_SIZE);
            pScoring->ppfSparseFastXcorrDataNL[x][y] = pfFastXcorrDataNL[i];
         }
      }
   }

   // Sparse fast xcorr matrix
   try
   {
      pScoring->ppfSparseFastXcorrData = new float*[pScoring->iFastXcorrDataSize]();
   }
   catch (std::bad_alloc&)
   {
      if (!bUseThreadLocalPool)
      {
         delete[] pdTmpFastXcorrData;
         delete[] pdTmpCorrelationData;
         delete[] pfFastXcorrData;
         delete[] pfFastXcorrDataNL;
         delete[] pfSpScoreData;
      }
      delete pScoring;
      return nullptr;
   }

   for (i = 1; i < iArraySize; ++i)
   {
      if (pfFastXcorrData[i] > FLOAT_ZERO || pfFastXcorrData[i] < -FLOAT_ZERO)
      {
         x = i / SPARSE_MATRIX_SIZE;
         if (pScoring->ppfSparseFastXcorrData[x] == NULL)
         {
            pScoring->ppfSparseFastXcorrData[x] = bUseThreadLocalPool
               ? g_rtsScratch.AllocSparseChild()
               : new float[SPARSE_MATRIX_SIZE]();
         }
         y = i - (x * SPARSE_MATRIX_SIZE);
         pScoring->ppfSparseFastXcorrData[x][y] = pfFastXcorrData[i];
      }
   }

   // Sparse Sp score matrix
   pScoring->iSpScoreData = iArraySize / SPARSE_MATRIX_SIZE + 1;

   try
   {
      pScoring->ppfSparseSpScoreData = new float*[pScoring->iSpScoreData]();
   }
   catch (std::bad_alloc&)
   {
      if (!bUseThreadLocalPool)
      {
         delete[] pdTmpFastXcorrData;
         delete[] pdTmpCorrelationData;
         delete[] pfFastXcorrData;
         delete[] pfFastXcorrDataNL;
         delete[] pfSpScoreData;
      }
      delete pScoring;
      return nullptr;
   }

   for (i = 0; i < iArraySize; ++i)
   {
      pfSpScoreData[i] = (float)(100.0 * pdTmpRawData[i] / pPre.dHighestIntensity);
   }
   BuildNormGrid(pScoring, pfSpScoreData, iArraySize, pPre.iHighestIon);

   for (i = 0; i < iArraySize; ++i)
   {
      if (pfSpScoreData[i] > FLOAT_ZERO)
      {
         x = i / SPARSE_MATRIX_SIZE;
         if (pScoring->ppfSparseSpScoreData[x] == NULL)
         {
            pScoring->ppfSparseSpScoreData[x] = bUseThreadLocalPool
               ? g_rtsScratch.AllocSparseChild()
               : new float[SPARSE_MATRIX_SIZE]();
         }
         y = i - (x * SPARSE_MATRIX_SIZE);
         pScoring->ppfSparseSpScoreData[x][y] = pfSpScoreData[i];
      }
   }

   // Free heap-allocated scratch buffers.
   // Pool path: buffers are thread-local; nothing to free.
   // Batch path: pdTmpRawData is caller-owned (pdTmpSpectrum), so skip it.
   if (!bUseThreadLocalPool)
   {
      delete[] pdTmpFastXcorrData;
      delete[] pdTmpCorrelationData;
      delete[] pfFastXcorrData;
      delete[] pfFastXcorrDataNL;
      delete[] pfSpScoreData;
   }

#ifdef RTS_TIMING
   if (bUseThreadLocalPool)
      tP5 = hrc::now();
#endif

   // Allocate _pResults (and _pDecoys if needed) so the Query is ready for search.
   // This mirrors what AllocateResultsMem() does for batch-search g_pvQuery entries.
   //
   // RTS path (bUseThreadLocalPool=true): pull from the thread-local pool instead of
   // new[]/delete[]-ing ~160 KB (Results[iNumStored], ~1.6 KB each) every spectrum --
   // see docs/20260714_rtspostprocessing.md finding 1. Query::bResultsFromPool tells
   // the destructor not to free this thread-owned memory.
   //
   // Batch path (bUseThreadLocalPool=false): allocate on heap as before.
   pScoring->iMatchPeptideCount = 0;
   pScoring->iDecoyMatchPeptideCount = 0;
   memset(pScoring->iXcorrHistogram, 0, sizeof(pScoring->iXcorrHistogram));
   memset(pScoring->iIntenHistogram, 0, sizeof(pScoring->iIntenHistogram));
   pScoring->uiIntenHistogramCount = 0;

   if (bUseThreadLocalPool)
   {
      g_rtsScratch.EnsureResultsInitialized();
      g_rtsScratch.ResetResultsForNewSpectrum();

      pScoring->_pResults = g_rtsScratch.pResults;
      pScoring->_pDecoys  = g_rtsScratch.pDecoys;
      pScoring->bResultsFromPool = true;
   }
   else
   {
      pScoring->_pResults = new Results[g_staticParams.options.iNumStored];

      for (int j = 0; j < g_staticParams.options.iNumStored; ++j)
      {
         ResetOneResult(pScoring->_pResults[j]);

         if (g_staticParams.options.iDecoySearch)
            pScoring->_pResults[j].pWhichDecoyProtein.clear();
      }

      if (g_staticParams.options.iDecoySearch == 2)
      {
         pScoring->_pDecoys = new Results[g_staticParams.options.iNumStored];

         for (int j = 0; j < g_staticParams.options.iNumStored; ++j)
            ResetOneResult(pScoring->_pDecoys[j]);
      }
   }

#ifdef RTS_TIMING
   if (bUseThreadLocalPool)
   {
      auto tP6 = hrc::now();
      auto us = [](hrc::time_point a, hrc::time_point b)
         { return std::chrono::duration_cast<chus>(b - a).count(); };
      // Columns: mz | bufsetup | peakloop | makecorrdata | xcorrcomp | sparsebuild | resultsalloc
      printf("PREPROCESS\t%.4f\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\n",
             dMZ, us(tP0,tP1), us(tP1,tP2), us(tP2,tP3), us(tP3,tP4), us(tP4,tP5), us(tP5,tP6));
   }
#endif

   return pScoring;
}


// Thread-local public wrapper: returns Query* without touching g_pvQuery.
// Uses the per-thread RtsScratch pool for all scratch and sparse allocations.
// Caller owns the returned Query* and must delete it when done.
Query* CometPreprocess::PreprocessSingleSpectrumThreadLocal(int iPrecursorCharge,
                                                            double dMZ,
                                                            double *pdMass,
                                                            double *pdInten,
                                                            int iNumPeaks,
                                                            double* /*pdTmpSpectrum*/)
{
   // pdTmpSpectrum is ignored: the thread-local g_rtsScratch.pdTmpRawData is used
   // instead, and the caller should obtain that pointer via GetRtsRawDataBuffer()
   // before calling this function.
   return PreprocessSingleSpectrumCore(iPrecursorCharge, dMZ, pdMass, pdInten, iNumPeaks,
                                       nullptr, /*bUseThreadLocalPool=*/true);
}


// Returns the thread-local raw-data buffer used by PreprocessSingleSpectrumThreadLocal.
// Initialises the RtsScratch pool for this thread on first call.
double* CometPreprocess::GetRtsRawDataBuffer()
{
   g_rtsScratch.EnsureInitialized();
   return g_rtsScratch.pdTmpRawData;
}


//-->MH
// Loads spectrum into spectrum object.
void CometPreprocess::PreloadIons(MSReader &mstReader,
                                  Spectrum &spec,
                                  bool bNext,
                                  int scNum)
{
   if (!bNext)
   {
      mstReader.readFile(g_staticParams.inputFile.szFileName, spec, scNum);
   }
   else
   {
      mstReader.readFile(NULL, spec);
   }
}


bool CometPreprocess::CheckActivationMethodFilter(MSActivation act)
{
   bool bSearchSpectrum = true;

   // Check possible activation method filter.
   if (strcmp(g_staticParams.options.szActivationMethod, "ALL")!=0 && (act != mstNA))
   {
      if (!strcmp(g_staticParams.options.szActivationMethod, "CID") && (act != mstCID))
      {
         bSearchSpectrum = 0;
      }
      else if (!strcmp(g_staticParams.options.szActivationMethod, "HCD") && (act != mstHCD))
      {
         bSearchSpectrum = 0;
      }
      else if (!strcmp(g_staticParams.options.szActivationMethod, "ETD+SA") && (act != mstETDSA))
      {
         bSearchSpectrum = 0;
      }
      else if (!strcmp(g_staticParams.options.szActivationMethod, "ETD") && (act != mstETD))
      {
         bSearchSpectrum = 0;
      }
      else if (!strcmp(g_staticParams.options.szActivationMethod, "ECD") && (act != mstECD))
      {
         bSearchSpectrum = 0;
      }
      else if (!strcmp(g_staticParams.options.szActivationMethod, "PQD") && (act != mstPQD))
      {
         bSearchSpectrum = 0;
      }
      else if (!strcmp(g_staticParams.options.szActivationMethod, "IRMPD") && (act != mstIRMPD))
      {
         bSearchSpectrum = 0;
      }
      else if (!strcmp(g_staticParams.options.szActivationMethod, "SID") && (act != mstSID))
      {
         bSearchSpectrum = 0;
      }
   }

   return bSearchSpectrum;
}


bool CometPreprocess::CheckExit(int iAnalysisType,
                                int iScanNum,
                                int iTotalScans,
                                int iLastScan,
                                int iReaderLastScan,
                                int iNumSpectraLoaded,
                                bool bIgnoreSpectrumBatchSize)
{
   if (g_cometStatus.IsError())
   {
      return true;
   }

   if (g_cometStatus.IsCancel())
   {
      return true;
   }

   if (iAnalysisType == AnalysisType_SpecificScan)
   {
      _bDoneProcessingAllSpectra = true;
      return true;
   }

   if (iAnalysisType == AnalysisType_SpecificScanRange)
   {
      if (iLastScan > 0)
      {
         if (iScanNum >= iLastScan)
         {
            _bDoneProcessingAllSpectra = true;
            return true;
         }
      }
   }

   if (iAnalysisType == AnalysisType_EntireFile
         && IsValidInputType(g_staticParams.inputFile.iInputType)
         && iScanNum == 0)
   {
      _bDoneProcessingAllSpectra = true;
      return true;
   }

   // Horrible way to exit as this typically requires a quick cycle through
   // while loop but not sure what else to do when getScanNumber() returns 0
   // for non MS/MS scans.
   if (IsValidInputType(g_staticParams.inputFile.iInputType)
         && iTotalScans > iReaderLastScan)
   {
      _bDoneProcessingAllSpectra = true;
      return true;
   }

   // had to add bIgnoreSpectrumBatchSize for mixed MS1, MS/MS queries
   // in order to load all MS1 spectra in to memory
   if (!bIgnoreSpectrumBatchSize
      && (g_staticParams.options.iSpectrumBatchSize != 0)
      && (iNumSpectraLoaded >= g_staticParams.options.iSpectrumBatchSize))
   {
      return true;
   }

   return false;
}


bool CometPreprocess::PreprocessSpectrum(Spectrum &spec,
                                         double *pdTmpRawData,
                                         double *pdTmpFastXcorrData,
                                         double *pdTmpCorrelationData,
                                         float *pfFastXcorrData,
                                         float *pfFastXcorrDataNL,
                                         float *pfSpScoreData,
                                         SearchSession* pSession)
{
   int iScanNumber = spec.getScanNumber();
   int iSpectrumCharge = 0;

   // To run a search, all that's needed is MH+ and Z. So need to generate
   // all combinations of these for each spectrum, whether there's a known
   // Z for each precursor or if Comet has to guess the 1+ or 2+/3+ charges.

   for (int i = 0 ; i < spec.sizeMZ(); ++i)  // walk through all precursor m/z's; usually just one
   {
      double dMZ = 0.0;              // m/z to use for analysis
      vector<pair<int,double>> vChargeStates;   // charge, m/z

      if (spec.sizeMZ() == spec.sizeZ())
      {
         iSpectrumCharge = spec.atZ(i).z;
      }
      else if (spec.sizeMZ() == 1 && spec.sizeMZ() < spec.sizeZ())
      {
         // example from ms2 file with one precursor and multiple Z lines?
         // will need to include all spectrum charges below
         iSpectrumCharge = spec.atZ(i).z;
      }
      else if (spec.sizeMZ() > spec.sizeZ())
      {
         // need to ignore any spectrum charge as don't know which correspond charge to which precursor
         iSpectrumCharge = 0;
      }
      else
      {
         // don't know what condition/spectrum type leads here
         iSpectrumCharge = 0;
         printf(" Warning, scan %d has %d precursors and %d precursor charges\n", iScanNumber, spec.sizeMZ(), spec.sizeZ());
      }

      // Thermo's monoisotopic m/z determine can fail sometimes. Assume that when
      // the mono m/z value is less than selection window, it is wrong and use the
      // selection m/z as the precursor m/z. This should
      // be invoked when searching Thermo raw files and mzML converted from those.
      // Only applied when single precursor present.
      dMZ = spec.getMonoMZ(i);

      if (g_staticParams.options.bCorrectMass && spec.sizeMZ() == 1)
      {
         double dSelectionLower = spec.getSelWindowLower();
         double dSelectedMZ = spec.getMZ(i);

         if (dMZ > 0.1 && dSelectionLower > 0.1 && dMZ+0.1 < dSelectionLower)
            dMZ = dSelectedMZ;
      }

      if (dMZ == 0.0)
         dMZ = spec.getMZ(i);

      if (dMZ == 0.0 && iSpectrumCharge != 0)
         dMZ = spec.atZ(i).mh / iSpectrumCharge;

      // 1.  Have spectrum charge from file.  It may be 0.
      // 2.  If the precursor_charge range is set and override_charge is set, then do something look into charge range.
      // 3.  Else just use the spectrum charge (and possibly 1 or 2/3 rule)
      if (g_staticParams.options.iStartCharge > 0 && g_staticParams.options.iOverrideCharge > 0)
      {
         if (g_staticParams.options.iOverrideCharge == 1)
         {
            // ignore spectrum charge and use precursor_charge range
            for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
            {
               vChargeStates.push_back(make_pair(z, dMZ));
            }
         }
         else if (g_staticParams.options.iOverrideCharge == 2)
         {
            // only use spectrum charge if it's within the charge range
            for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
            {
               if (z == iSpectrumCharge)
                  vChargeStates.push_back(make_pair(z, dMZ));
            }
         }
         else if (g_staticParams.options.iOverrideCharge == 3)
         {
            if (iSpectrumCharge > 0)
            {
               vChargeStates.push_back(make_pair(iSpectrumCharge, dMZ));
            }
            else // use 1+ or charge range
            {
               double dSumBelow = 0.0;
               double dSumTotal = 0.0;

               for (int i=0; i<spec.size(); ++i)
               {
                  dSumTotal += spec.at(i).intensity;
                  if (spec.at(i).mz < spec.getMZ())
                     dSumBelow += spec.at(i).intensity;
               }

               if (isEqual(dSumTotal, 0.0) || ((dSumBelow/dSumTotal) > 0.95))
               {
                  vChargeStates.push_back(make_pair(1, dMZ));
               }
               else
               {
                  for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
                  {
                     vChargeStates.push_back(make_pair(z, dMZ));
                  }
               }
            }
         }
      }
      else  // use spectrum charge
      {
         if (iSpectrumCharge > 0) // use charge from file
         {
            vChargeStates.push_back(make_pair(iSpectrumCharge, dMZ));

            // add in any other charge states for the single precursor m/z
            if (spec.sizeMZ() == 1 && spec.sizeMZ() < spec.sizeZ())
            {
               for (int ii = 1 ; ii < spec.sizeZ(); ++ii)
               {
                  vChargeStates.push_back(make_pair(spec.atZ(ii).z, (spec.atZ(ii).mh + PROTON_MASS * (spec.atZ(ii).z - 1)) / spec.atZ(ii).z ));
               }
            }
         }
         else
         {
            double dSumBelow = 0.0;
            double dSumTotal = 0.0;

            for (int i=0; i<spec.size(); ++i)
            {
               dSumTotal += spec.at(i).intensity;

               if (spec.at(i).mz < spec.getMZ())
                  dSumBelow += spec.at(i).intensity;
            }

            if (isEqual(dSumTotal, 0.0) || ((dSumBelow/dSumTotal) > 0.95))
            {
               vChargeStates.push_back(make_pair(1, dMZ));
            }
            else
            {
               vChargeStates.push_back(make_pair(2, dMZ));
               vChargeStates.push_back(make_pair(3, dMZ));
            }
         }
      }

      // now analyze all possible precursor charges for this spectrum
      for (vector<pair<int, double>>::iterator iter = vChargeStates.begin(); iter != vChargeStates.end(); ++iter)
      {
         int iPrecursorCharge = (*iter).first;
         double dMass = (*iter).second * iPrecursorCharge - PROTON_MASS * (iPrecursorCharge - 1);

         if ((isEqual(g_staticParams.options.dPeptideMassLow, 0.0)
                  || ((dMass >= g_staticParams.options.dPeptideMassLow)
                     && (dMass <= g_staticParams.options.dPeptideMassHigh)))
               && iPrecursorCharge <= g_staticParams.options.iMaxPrecursorCharge
               && iPrecursorCharge >= g_staticParams.options.iMinPrecursorCharge)
         {
            Query *pScoring = new Query();

            pScoring->dMangoIndex = iScanNumber + 0.0001 * distance(vChargeStates.begin(),iter);  // for Mango; used to sort by this value to get original file order

            pScoring->_pepMassInfo.dExpPepMass = dMass;
            pScoring->_spectrumInfoInternal.usiChargeState = iPrecursorCharge;
            pScoring->_spectrumInfoInternal.dTotalIntensity = 0.0;
            pScoring->_spectrumInfoInternal.iScanNumber = iScanNumber;
            pScoring->_spectrumInfoInternal.fRTime = (float)(60.0 * spec.getRTime());  // convert from minutes to seconds
            pScoring->_spectrumInfoInternal.szNativeID[0] = '\0';
            SetScanWindow(pScoring, spec.getScanWindowLower(), spec.getScanWindowUpper(),
                          spec.size() ? spec.at(0).mz : 0.0, spec.size() ? spec.at(spec.size() - 1).mz : 0.0);

            if (iPrecursorCharge == 1)
               pScoring->_spectrumInfoInternal.usiMaxFragCharge = 1;
            else
            {
               pScoring->_spectrumInfoInternal.usiMaxFragCharge = iPrecursorCharge - 1;

               if (pScoring->_spectrumInfoInternal.usiMaxFragCharge > g_staticParams.options.iMaxFragmentCharge)
                  pScoring->_spectrumInfoInternal.usiMaxFragCharge = g_staticParams.options.iMaxFragmentCharge;
            }

            //MH: Find appropriately sized array cushion based on user parameters. Fixes error found by Patrick Pedrioli for
            // very wide mass tolerance searches (i.e. 500 Da).
            //
            // peptide_mass_low = 0.0 makes the mass-range check above an unconditional pass
            // (isEqual(dPeptideMassLow, 0.0) short-circuits the "<= dPeptideMassHigh" test
            // entirely), so a precursor mass far above dPeptideMassHigh would otherwise
            // compute an iArraySize larger than the iArraySizeGlobal-sized pool arrays
            // LoadIons() and friends write into. ComputeClampedArraySize clamps directly
            // rather than trying to patch the isEqual() bypass, since it's the array size --
            // not just this one gate -- that has to stay in bounds.
            pScoring->_spectrumInfoInternal.iArraySize = ComputeClampedArraySize(pScoring->_pepMassInfo.dExpPepMass);

            Threading::LockMutex(_maxChargeMutex);
            // g_massRange.iMaxFragmentCharge is global maximum fragment ion charge across all spectra.
            if (pScoring->_spectrumInfoInternal.usiMaxFragCharge > g_massRange.usiMaxFragmentCharge)
            {
               g_massRange.usiMaxFragmentCharge = pScoring->_spectrumInfoInternal.usiMaxFragCharge;
            }
            Threading::UnlockMutex(_maxChargeMutex);

            if (!AdjustMassTol(pScoring))
            {
               delete pScoring;
               return false;
            }

            // Populate pdCorrelation data.
            // NOTE: there must be a good way of doing this just once per spectrum instead
            //       of repeating for each charge state.
            if (!Preprocess(pScoring, spec, pdTmpRawData, pdTmpFastXcorrData, pdTmpCorrelationData, pfFastXcorrData, pfFastXcorrDataNL, pfSpScoreData))
            {
               delete pScoring;
               return false;
            }

            std::lock_guard<std::mutex> lk(pSession->queriesMutex);
            pSession->queries.push_back(pScoring);
         }
      }
   }

   return true;
}


bool CometPreprocess::AdjustMassTol(struct Query *pScoring)
{
   if (g_staticParams.tolerances.iMassToleranceUnits == 0) // amu
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceLow  = g_staticParams.tolerances.dInputToleranceMinus;
      pScoring->_pepMassInfo.dPeptideMassToleranceHigh = g_staticParams.tolerances.dInputTolerancePlus;

      if (g_staticParams.tolerances.iMassToleranceType == 1)  // precursor m/z tolerance
      {
         pScoring->_pepMassInfo.dPeptideMassToleranceLow  *= pScoring->_spectrumInfoInternal.usiChargeState;
         pScoring->_pepMassInfo.dPeptideMassToleranceHigh *= pScoring->_spectrumInfoInternal.usiChargeState;
      }
   }
   else if (g_staticParams.tolerances.iMassToleranceUnits == 1) // mmu
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceLow  = g_staticParams.tolerances.dInputToleranceMinus * 0.001;
      pScoring->_pepMassInfo.dPeptideMassToleranceHigh = g_staticParams.tolerances.dInputTolerancePlus  * 0.001;

      if (g_staticParams.tolerances.iMassToleranceType == 1)  // precursor m/z tolerance
      {
         pScoring->_pepMassInfo.dPeptideMassToleranceLow  *= pScoring->_spectrumInfoInternal.usiChargeState;
         pScoring->_pepMassInfo.dPeptideMassToleranceHigh *= pScoring->_spectrumInfoInternal.usiChargeState;
      }
   }
   else // ppm
   {
      int iCharge = pScoring->_spectrumInfoInternal.usiChargeState;

      double dMZ = (pScoring->_pepMassInfo.dExpPepMass + (iCharge - 1) * PROTON_MASS) / iCharge;

      // calculate lower/upper ppm bounds in m/z
      double dBoundLower = dMZ + (dMZ * g_staticParams.tolerances.dInputToleranceMinus / 1E6); // dInputToleranceMinus typically has negative sign
      double dBoundUpper = dMZ + (dMZ * g_staticParams.tolerances.dInputTolerancePlus  / 1E6);

      // convert m/z bounds to neutral mass then add a proton as Comet uses protonated ranges
      double dProtonatedLower = (dBoundLower * iCharge) - (iCharge * PROTON_MASS) + PROTON_MASS;
      double dProtonatedUpper = (dBoundUpper * iCharge) - (iCharge * PROTON_MASS) + PROTON_MASS;

      // these are now the mass difference from exp mass (experimental MH+ mass) to lower/upper bounds
      pScoring->_pepMassInfo.dPeptideMassToleranceLow  = dProtonatedLower - pScoring->_pepMassInfo.dExpPepMass; // usually negative
      pScoring->_pepMassInfo.dPeptideMassToleranceHigh = dProtonatedUpper - pScoring->_pepMassInfo.dExpPepMass; // usually positive
   }

   if (g_staticParams.tolerances.iIsotopeError == 0)
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh;
   }
   else if (g_staticParams.tolerances.iIsotopeError == 1) // search 0, +1 isotope windows
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow - C13_DIFF * PROTON_MASS;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh;
   }
   else if (g_staticParams.tolerances.iIsotopeError == 2) // search 0, +1, +2 isotope windows
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow - 2.0 * C13_DIFF * PROTON_MASS;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh;
   }
   else if (g_staticParams.tolerances.iIsotopeError == 3) // search 0, +1, +2, +3 isotope windows
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow - 3.0 * C13_DIFF * PROTON_MASS;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh;
   }
   else if (g_staticParams.tolerances.iIsotopeError == 4) // search -1, 0, +1, +2, +3 isotope windows
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow - 3.0 * C13_DIFF * PROTON_MASS;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh + 1.0 * C13_DIFF * PROTON_MASS;
   }
   else if (g_staticParams.tolerances.iIsotopeError == 5) // search -1, 0, +1 isotope windows
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow - C13_DIFF * PROTON_MASS;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh + C13_DIFF * PROTON_MASS;
   }
   else if (g_staticParams.tolerances.iIsotopeError == 6) // search -3, -2, -1, 0, +1, +2, +3 isotope windows
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow - 3.0 * C13_DIFF * PROTON_MASS;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh + 3.0 * C13_DIFF * PROTON_MASS;
   }
   else if (g_staticParams.tolerances.iIsotopeError == 7) // search -8, -4, 0, 4, 8 windows
   {
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow - 8.1;
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh + 8.1;
   }
   else  // Should not get here.
   {
      string strErrorMsg = " Error - iIsotopeError=" + std::to_string(g_staticParams.tolerances.iIsotopeError) + "\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   if (g_staticParams.vectorMassOffsets.size() > 0)
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus -= g_staticParams.vectorMassOffsets[g_staticParams.vectorMassOffsets.size()-1];

   if (pScoring->_pepMassInfo.dPeptideMassTolerancePlus > g_staticParams.options.dPeptideMassHigh)
      pScoring->_pepMassInfo.dPeptideMassTolerancePlus = g_staticParams.options.dPeptideMassHigh;

   if (pScoring->_pepMassInfo.dPeptideMassToleranceMinus < g_staticParams.options.dPeptideMassLow)
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = g_staticParams.options.dPeptideMassLow;

   if (pScoring->_pepMassInfo.dPeptideMassToleranceMinus < 100.0)   // there should be no reason to have a peptide mass smaller than this
      pScoring->_pepMassInfo.dPeptideMassToleranceMinus = 100.0;    // why not a much larger cutoff??

   // now set Low/High to mass range around ExpMass
   pScoring->_pepMassInfo.dPeptideMassToleranceLow = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceLow;
   pScoring->_pepMassInfo.dPeptideMassToleranceHigh = pScoring->_pepMassInfo.dExpPepMass + pScoring->_pepMassInfo.dPeptideMassToleranceHigh;

   return true;
}


double CometPreprocess::GetMassCushion(double dMass)
{
   // MH: Find appropriately sized array cushion based on user parameters.
   // Fixes error found by Patrick Pedrioli for very wide mass tolerance
   //  searches (i.e. 500 Da).

   double dCushion = 0.0;

   if (g_staticParams.tolerances.iMassToleranceUnits == 0) // amu
   {
      dCushion = g_staticParams.tolerances.dInputTolerancePlus;

      if (g_staticParams.tolerances.iMassToleranceType == 1)  // precursor m/z tolerance
         dCushion *= 8; //MH: hope +8 is large enough charge because g_staticParams.options.iEndCharge can be overridden.
   }
   else if (g_staticParams.tolerances.iMassToleranceUnits == 1) // mmu
   {
      dCushion = g_staticParams.tolerances.dInputTolerancePlus * 0.001;

      if (g_staticParams.tolerances.iMassToleranceType == 1)  // precursor m/z tolerance
         dCushion *= 8; //MH: hope +8 is large enough charge because g_staticParams.options.iEndCharge can be overridden.
   }
   else // ppm
   {
      dCushion = g_staticParams.tolerances.dInputTolerancePlus * dMass / 1E6;
   }

   dCushion += 5.0;

   return dCushion;
}


//  Reads MSMS data file as ASCII mass/intensity pairs.
bool CometPreprocess::LoadIons(struct Query *pScoring,
                               double *pdTmpRawData,
                               Spectrum& mstSpectrum,
                               struct PreprocessStruct *pPre)
{
   int  i;
   double dIon,
          dIntensity;

   // set dIntensityCutoff based on either minimum intensity or % of base peak
   double dIntensityCutoff = g_staticParams.options.dMinIntensity;

   if (g_staticParams.options.dMinPercentageIntensity > 0.0 && g_staticParams.options.dMinPercentageIntensity <= 1.0)
   {
      double dBasePeakIntensity = 0.0;

      for (i = 0; i < mstSpectrum.size(); ++i)
      {
         if (mstSpectrum.at(i).intensity > dBasePeakIntensity)
            dBasePeakIntensity = mstSpectrum.at(i).intensity;
      }

      dIntensityCutoff = g_staticParams.options.dMinPercentageIntensity * dBasePeakIntensity;

      if (dIntensityCutoff < g_staticParams.options.dMinIntensity)
         dIntensityCutoff = g_staticParams.options.dMinIntensity;
   }

   int iNumFragmentPeaks = 0;

   // P4: mstSpectrum is now the caller's own spectrum object (a reference, not a copy),
   // reused across every charge-state guess for this scan -- sortIntensity() below must
   // not reorder it in place, or the next charge guess's LoadIons() call would see an
   // already-sorted spectrum instead of the original order it expects to sort itself.
   // Only make a local copy (and only sort that copy) when this branch actually needs
   // sorted order; read through pSpec (whichever one is current) from here on.
   Spectrum mstSpectrumSorted;
   Spectrum* pSpec = &mstSpectrum;

   if (g_staticParams.iDbType != DbType::FASTA_DB && mstSpectrum.size() > g_staticParams.options.iFragIndexNumSpectrumPeaks)
   {
      // sorts spectrum in ascending order by intensity
      mstSpectrumSorted = mstSpectrum;
      mstSpectrumSorted.sortIntensity();
      pSpec = &mstSpectrumSorted;
   }

   pPre->iHighestIon = 0;
   pPre->dHighestIntensity = 0.0;
   pPre->dLowestMz = 0.0;
   pPre->dHighestMz = 0.0;

   PrecursorRemovalMode4 prm4;
   if (g_staticParams.options.iRemovePrecursor == 4)
      prm4.Init(pScoring->_pepMassInfo.dExpPepMass, pScoring->_spectrumInfoInternal.usiChargeState, g_staticParams.options.dRemovePrecursorTol);

   // read peaks in reverse order as they're possibly sorted in ascending order by
   // intensity and vfRawFragmentPeakMass needs most intense peaks
   for (i = pSpec->size() - 1; i >= 0; --i)
   {
      dIon = pSpec->at(i).mz;
      dIntensity = pSpec->at(i).intensity;

      if (pPre->dLowestMz == 0.0 || dIon < pPre->dLowestMz)
         pPre->dLowestMz = dIon;
      if (dIon > pPre->dHighestMz)
         pPre->dHighestMz = dIon;

      pScoring->_spectrumInfoInternal.dTotalIntensity += dIntensity;

      if (dIntensity >= dIntensityCutoff && dIntensity > 0.0)
      {
         if (g_staticParams.iDbType == DbType::FI_DB && iNumFragmentPeaks < g_staticParams.options.iFragIndexNumSpectrumPeaks
               && dIon > g_staticParams.options.dFragIndexMinMass && dIon < g_staticParams.options.dFragIndexMaxMass
               && !(g_staticParams.options.iRemovePrecursor == 4 && prm4.Remove(dIon)))   // a removed peak must not seed FI candidates either
         {
            // Store list of fragment masses for fragment index search
            // Intensities don't matter here. Note that peaks are sorted in
            // ascending order by intensity so that the most intense peaks
            // are stored in vfRawFragmentPeakMass. Only peaks within the
            // fragindex_min_fragmentmass/fragindex_max_fragmentmass bounds
            // are eligible since peaks outside that range can never match
            // an indexed fragment.
            pScoring->vfRawFragmentPeakMass.push_back((float)dIon);

            iNumFragmentPeaks++;
         }
         if (g_staticParams.options.iPrintAScoreProScore)
         {
            // Store list of fragment masses and intensities for AScore and ProScore
            pScoring->vRawFragmentPeakMassIntensity.emplace_back(dIon, dIntensity);
         }

         if (dIon < (pScoring->_pepMassInfo.dExpPepMass + FASTXCORR_ZERO_BOUND_CUSHION))
         {
            int iBinIon = BIN(dIon);

            dIntensity = sqrt(dIntensity);

            if (iBinIon > pPre->iHighestIon)
               pPre->iHighestIon = iBinIon;

            if ((iBinIon < pScoring->_spectrumInfoInternal.iArraySize)
                  && (dIntensity > pdTmpRawData[iBinIon]))
            {
               if (g_staticParams.options.iRemovePrecursor == 1)
               {
                  double dMZ = (pScoring->_pepMassInfo.dExpPepMass
                        + (pScoring->_spectrumInfoInternal.usiChargeState - 1.0) * PROTON_MASS)
                     / (double)(pScoring->_spectrumInfoInternal.usiChargeState);

                  if (fabs(dIon - dMZ) > g_staticParams.options.dRemovePrecursorTol)
                  {
                     if (dIntensity > pdTmpRawData[iBinIon])
                        pdTmpRawData[iBinIon] = dIntensity;

                     if (pdTmpRawData[iBinIon] > pPre->dHighestIntensity)
                        pPre->dHighestIntensity = pdTmpRawData[iBinIon];
                  }
               }
               else if (g_staticParams.options.iRemovePrecursor == 2)
               {
                  int j;
                  int bNotPrec = 1;

                  for (j=1; j <= pScoring->_spectrumInfoInternal.usiChargeState; ++j)
                  {
                     double dMZ;

                     dMZ = (pScoring->_pepMassInfo.dExpPepMass + (j - 1.0) * PROTON_MASS) / (double)(j);
                     if (fabs(dIon - dMZ) < g_staticParams.options.dRemovePrecursorTol)
                     {
                        bNotPrec = 0;
                        break;
                     }
                  }
                  if (bNotPrec)
                  {
                     if (dIntensity > pdTmpRawData[iBinIon])
                        pdTmpRawData[iBinIon] = dIntensity;

                     if (pdTmpRawData[iBinIon] > pPre->dHighestIntensity)
                        pPre->dHighestIntensity = pdTmpRawData[iBinIon];
                  }
               }
               else if (g_staticParams.options.iRemovePrecursor == 3)  //phosphate neutral loss
               {
                  double dMZ1 = (pScoring->_pepMassInfo.dExpPepMass - 79.9799
                        + (pScoring->_spectrumInfoInternal.usiChargeState - 1.0) * PROTON_MASS)
                     / (double)(pScoring->_spectrumInfoInternal.usiChargeState);
                  double dMZ2 = (pScoring->_pepMassInfo.dExpPepMass - 97.9952
                        + (pScoring->_spectrumInfoInternal.usiChargeState - 1.0) * PROTON_MASS)
                     / (double)(pScoring->_spectrumInfoInternal.usiChargeState);

                  if (fabs(dIon - dMZ1) > g_staticParams.options.dRemovePrecursorTol
                        && fabs(dIon - dMZ2) > g_staticParams.options.dRemovePrecursorTol)
                  {
                     if (dIntensity > pdTmpRawData[iBinIon])
                        pdTmpRawData[iBinIon] = dIntensity;

                     if (pdTmpRawData[iBinIon] > pPre->dHighestIntensity)
                        pPre->dHighestIntensity = pdTmpRawData[iBinIon];
                  }
               }
               else if (g_staticParams.options.iRemovePrecursor == 4)  // TMT (CID) precursor-related peaks, see PrecursorRemovalMode4
               {
                  if (!prm4.Remove(dIon))
                  {
                     if (dIntensity > pdTmpRawData[iBinIon])
                        pdTmpRawData[iBinIon] = dIntensity;

                     if (pdTmpRawData[iBinIon] > pPre->dHighestIntensity)
                        pPre->dHighestIntensity = pdTmpRawData[iBinIon];
                  }
               }
               else // iRemovePrecursor==0
               {
                  if (dIntensity > pdTmpRawData[iBinIon])
                     pdTmpRawData[iBinIon] = dIntensity;

                  if (pdTmpRawData[iBinIon] > pPre->dHighestIntensity)
                     pPre->dHighestIntensity = pdTmpRawData[iBinIon];
               }
            }
         }
      }
   }

   return true;
}




// pdTmpRawData now holds raw data, pdTmpCorrelationData is windowed data after this function
// FIX: need to check why both iArraySize and iHighestIons are used
void CometPreprocess::BuildNormGrid(Query* pScoring, const float* pfSpScoreData, int iArraySize, int iHighestIon)
{
   int iMode = g_staticParams.options.iXcorrPredNormMode;
   pScoring->iNormMode = iMode;
   pScoring->vfNormGridMax.clear();
   pScoring->iNormCellBins = 1;
   if (iMode == 0 || iArraySize <= 0)
      return;

   double dParam = g_staticParams.options.dXcorrPredNormParam;
   int iCell;
   if (iMode == 1)
   {
      // MakeCorrData()'s construction with N windows: equal cells over [0, highest ion]
      int iN = (int)dParam;
      if (iN < 1)
         iN = 1;
      int iHi = iHighestIon;
      if (iHi > iArraySize - 1)
         iHi = iArraySize - 1;
      if (iHi < 0)
         iHi = 0;
      iCell = iHi / iN + 1;
   }
   else
   {
      // fixed-mass windows of W Da (mode 2); W/4-Da cells for the sliding +/-W max (mode 3)
      double dW = (iMode == 3) ? dParam / 4.0 : dParam;
      iCell = (int)(dW * g_staticParams.dInverseBinWidth);
      if (iCell < 1)
         iCell = 1;
   }
   pScoring->iNormCellBins = iCell;
   pScoring->vfNormGridMax.assign((size_t)iArraySize / iCell + 1, 0.0f);
   for (int i = 0; i < iArraySize; ++i)
   {
      float v = pfSpScoreData[i];
      if (v > pScoring->vfNormGridMax[i / iCell])
         pScoring->vfNormGridMax[i / iCell] = v;
   }
}


void CometPreprocess::MakeCorrData(double* pdTmpRawData,
   double* pdTmpCorrelationData,
   int iHighestIon,
   double dHighestIntensity)
{
   int  i,
      ii,
      iBin,
      iWindowSize,
      iNumWindows = 10;
   double dMaxWindowInten,
      dTmp1,
      dTmp2;

   // Phase 3e (docs/20260903_IntensityScore_design.md): xcorr_norm_mode selects the window
   // construction. 0 = classic (10 equal windows over [0, highest ion]); 1 = N equal windows;
   // 2 = fixed W-Da windows; 3 = sliding +/-W Da local maximum (on a W/4-Da grid, like
   // xcorr_pred_n's). The 5%-of-base-peak floor and the 50 scale are unchanged in every mode.
   const int iMode = g_staticParams.options.iXcorrNormMode;
   const double dParam = g_staticParams.options.dXcorrNormParam;
   if (iMode == 3)
   {
      int iCell = (int)((dParam / 4.0) * g_staticParams.dInverseBinWidth);
      if (iCell < 1)
         iCell = 1;
      int iHi = iHighestIon;
      if (iHi > g_staticParams.iArraySizeGlobal - 1)
         iHi = g_staticParams.iArraySizeGlobal - 1;
      int nCells = iHi / iCell + 1;
      std::vector<double> vGrid(nCells, 0.0);
      for (iBin = 0; iBin <= iHi; ++iBin)
         if (pdTmpRawData[iBin] > vGrid[iBin / iCell])
            vGrid[iBin / iCell] = pdTmpRawData[iBin];
      dTmp2 = 0.05 * dHighestIntensity;
      for (iBin = 0; iBin <= iHi; ++iBin)
      {
         if (pdTmpRawData[iBin] <= dTmp2)
            continue;
         int c = iBin / iCell, c0 = c - 4, c1 = c + 4;
         if (c0 < 0) c0 = 0;
         if (c1 > nCells - 1) c1 = nCells - 1;
         double dLocalMax = 0.0;
         for (int cc = c0; cc <= c1; ++cc)
            if (vGrid[cc] > dLocalMax) dLocalMax = vGrid[cc];
         if (dLocalMax > 0.0)
            pdTmpCorrelationData[iBin] = pdTmpRawData[iBin] * 50.0 / dLocalMax;
      }
      return;
   }
   if (iMode == 1)
   {
      iNumWindows = (int)dParam;
      if (iNumWindows < 1)
         iNumWindows = 1;
      iWindowSize = (int)((iHighestIon) / iNumWindows) + 1;
   }
   else if (iMode == 2)
   {
      iWindowSize = (int)(dParam * g_staticParams.dInverseBinWidth);
      if (iWindowSize < 1)
         iWindowSize = 1;
      iNumWindows = iHighestIon / iWindowSize + 1;
   }
   else
      iWindowSize = (int)((iHighestIon) / iNumWindows) + 1;

   for (i = 0; i < iNumWindows; ++i)
   {
      dMaxWindowInten = 0.0;

      for (ii = 0; ii < iWindowSize; ++ii)    // Find max inten. in window.
      {
         iBin = i * iWindowSize + ii;
         if (iBin <= iHighestIon && iBin < g_staticParams.iArraySizeGlobal)
         {
            if (pdTmpRawData[iBin] > dMaxWindowInten)
               dMaxWindowInten = pdTmpRawData[iBin];
         }
      }

      if (dMaxWindowInten > 0.0)
      {
         dTmp1 = 50.0 / dMaxWindowInten;
         dTmp2 = 0.05 * dHighestIntensity;

         for (ii = 0; ii < iWindowSize; ++ii)    // Normalize to max inten. in window.
         {
            iBin = i * iWindowSize + ii;
            if (iBin <= iHighestIon && iBin < g_staticParams.iArraySizeGlobal)
            {
               if (pdTmpRawData[iBin] > dTmp2)
                  pdTmpCorrelationData[iBin] = pdTmpRawData[iBin] * dTmp1;
            }
         }
      }
   }
}


//MH: This function allocates memory to be shared by threads for spectral processing
bool CometPreprocess::AllocateMemory(int maxNumThreads)
{
   if (g_bCometPreprocessMemoryAllocated)  // already allocated
      return true;

   int i;

   //MH: Initally mark all arrays as available (i.e. false=not inuse).
   pbMemoryPool = new bool[maxNumThreads];
   for (i = 0; i < maxNumThreads; ++i)
   {
      pbMemoryPool[i] = false;
   }

   // Preprocess()'s sliding-window XCorr loop reads pdTmpRawData/pdTmpFastXcorrData/
   // pdTmpCorrelationData up to iArraySize + iXcorrProcessingOffset - 1 (default offset 75),
   // but iArraySize can equal iArraySizeGlobal for a precursor at peptide_mass_high -- so
   // these three pool arrays need the same "+ iXcorrProcessingOffset" pad the RTS thread-local
   // pool already uses for the identical reason (CometPreprocess.cpp's RtsScratch::
   // EnsureInitialized(), iXcorrPad), or any such precursor reads past the end of the heap
   // allocation.
   const int iArraySizePadded = g_staticParams.iArraySizeGlobal + g_staticParams.iXcorrProcessingOffset;

   //MH: Allocate arrays
   ppdTmpRawDataArr = new double* [maxNumThreads]();
   for (i = 0; i < maxNumThreads; ++i)
   {
      try
      {
         ppdTmpRawDataArr[i] = new double[iArraySizePadded]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg = " Error - new(ppdTmpRawDataArr["
            + std::to_string(iArraySizePadded) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   //MH: Allocate arrays
   ppdTmpFastXcorrDataArr = new double* [maxNumThreads]();
   for (i = 0; i < maxNumThreads; ++i)
   {
      try
      {
         ppdTmpFastXcorrDataArr[i] = new double[iArraySizePadded]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg = " Error - new(ppdTmpFastXcorrDataArr["
            + std::to_string(iArraySizePadded) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   //MH: Allocate arrays
   ppdTmpCorrelationDataArr = new double* [maxNumThreads]();
   for (i = 0; i < maxNumThreads; ++i)
   {
      try
      {
         ppdTmpCorrelationDataArr[i] = new double[iArraySizePadded]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg = " Error - new(ppdTmpCorrelationDataArr["
            + std::to_string(iArraySizePadded) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   //MH: Allocate arrays
   ppfFastXcorrData = new float* [maxNumThreads]();
   for (i = 0; i < maxNumThreads; ++i)
   {
      try
      {
         ppfFastXcorrData[i] = new float[g_staticParams.iArraySizeGlobal]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg = " Error - new(ppfFastXcorrData["
            + std::to_string(g_staticParams.iArraySizeGlobal) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   //MH: Allocate arrays
   ppfFastXcorrDataNL = new float* [maxNumThreads]();
   for (i = 0; i < maxNumThreads; ++i)
   {
      try
      {
         ppfFastXcorrDataNL[i] = new float[g_staticParams.iArraySizeGlobal]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg = " Error - new(ppfFastXcorrDataNL["
            + std::to_string(g_staticParams.iArraySizeGlobal) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   //MH: Allocate arrays
   ppfSpScoreData = new float* [maxNumThreads]();
   for (i = 0; i < maxNumThreads; ++i)
   {
      try
      {
         ppfSpScoreData[i] = new float[g_staticParams.iArraySizeGlobal]();
      }
      catch (std::bad_alloc& ba)
      {
         string strErrorMsg = " Error - new(ppfSpScoreData["
            + std::to_string(g_staticParams.iArraySizeGlobal) + "]). bad_alloc: " + std::string(ba.what()) + ".\n"
            + "Comet ran out of memory. Look into \"spectrum_batch_size\"\n"
            + "parameters to address mitigate memory use.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   g_bCometPreprocessMemoryAllocated = true;
   return true;
}


//MH: Deallocates memory shared by threads during spectral processing.
bool CometPreprocess::DeallocateMemory(int maxNumThreads)
{
   int i;

   if (!g_bCometPreprocessMemoryAllocated)
      return true;

   delete[] pbMemoryPool;

   for (i = 0; i < maxNumThreads; ++i)
   {
      delete[] ppdTmpRawDataArr[i];
      delete[] ppdTmpFastXcorrDataArr[i];
      delete[] ppdTmpCorrelationDataArr[i];
      delete[] ppfFastXcorrData[i];
      delete[] ppfFastXcorrDataNL[i];
      delete[] ppfSpScoreData[i];
   }

   delete[] ppdTmpRawDataArr;
   delete[] ppdTmpFastXcorrDataArr;
   delete[] ppdTmpCorrelationDataArr;
   delete[] ppfFastXcorrData;
   delete[] ppfFastXcorrDataNL;
   delete[] ppfSpScoreData;

   g_bCometPreprocessMemoryAllocated = false;

   return true;
}

bool CometPreprocess::IsValidInputType(int inputType)
{
   return (inputType == InputType_MZXML || inputType == InputType_RAW);
}


// Thread-local version of the retired PreprocessMS1SingleSpectrum (deleted -- it had no
// callers anywhere in the repo, and its unguarded dMagnitude==0.0 division carried the same
// NaN-unit-vector risk fixed below for the thread-local path it duplicated).
// Returns a heap-allocated QueryMS1* with pfFastXcorrData filled as a unit vector.
// Caller owns the returned object and must free pfFastXcorrData and delete pQueryMS1.
// Does NOT touch g_pvQueryMS1 or any other global mutable state.
QueryMS1* CometPreprocess::PreprocessMS1SingleSpectrumThreadLocal(double* pdMass,
                                                                  double* pdInten,
                                                                  int iNumPeaks)
{
   if (iNumPeaks <= 0)
      return nullptr;

   // Match the original PreprocessMS1SingleSpectrum: use the largest mass
   // actually present in the spectrum (capped at dMS1MaxMass) to size the array,
   // exactly as PreprocessThreadProcMS1 does for library entries.
   double dLargestMass = pdMass[iNumPeaks - 1];  // expect pdMass array in ascending order
   if (dLargestMass > g_staticParams.options.dMS1MaxMass)
      dLargestMass = g_staticParams.options.dMS1MaxMass;
   int iArraySizeMS1 = BINPREC(dLargestMass) + 1;

   QueryMS1* pQueryMS1 = new QueryMS1();
   pQueryMS1->iArraySizeMS1 = iArraySizeMS1;

   try
   {
      pQueryMS1->pfFastXcorrData = new float[iArraySizeMS1]();
   }
   catch (std::bad_alloc&)
   {
      delete pQueryMS1;
      return nullptr;
   }

   // Bin peaks into the array using sqrt(intensity), matching library preprocessing
   for (int i = 0; i < iNumPeaks; ++i)
   {
      double dMass = pdMass[i];

      if (dMass < g_staticParams.options.dMS1MinMass || dMass > g_staticParams.options.dMS1MaxMass)
         continue;

      int iBin = BINPREC(dMass);
      if (iBin >= 0 && iBin < iArraySizeMS1)
      {
         float fInten = (float)sqrt(pdInten[i]);
         if (fInten > pQueryMS1->pfFastXcorrData[iBin])
            pQueryMS1->pfFastXcorrData[iBin] = fInten;  // keep max intensity per bin
      }
   }

   // Normalize to unit vector - must match library normalization
   double dSumSquares = 0.0;
   for (int i = 0; i < iArraySizeMS1; ++i)
   {
      dSumSquares += (double)pQueryMS1->pfFastXcorrData[i] * (double)pQueryMS1->pfFastXcorrData[i];
   }

   if (dSumSquares > 0.0)
   {
      float fNorm = (float)sqrt(dSumSquares);
      for (int i = 0; i < iArraySizeMS1; ++i)
      {
         pQueryMS1->pfFastXcorrData[i] /= fNorm;
      }
   }
   else
   {
      // Empty spectrum after filtering - return null
      delete[] pQueryMS1->pfFastXcorrData;
      pQueryMS1->pfFastXcorrData = nullptr;
      delete pQueryMS1;
      return nullptr;
   }

   return pQueryMS1;
}


// Fused FI_DB/PI_DB batch worker: preprocess + RunSearch + post-analysis for one
// spectrum. Uses per-thread g_rtsScratch scratch buffers (no shared batch pool
// contention). iSlot is this worker thread's pre-assigned _ppbDuplFragmentArr index.
void CometPreprocess::FusedSearchSpectrum(Spectrum spec,
                                          int iSlot,
                                          std::vector<Query*>& outQueries,
                                          std::atomic<size_t>& outCount,
                                          FusedSparseArena* pArena,
                                          FusedResultsArena* pResultsArena,
                                          FusedPointerArena* pPtrArena)
{
   int iScanNumber = spec.getScanNumber();
   int iSpectrumCharge = 0;

   g_rtsScratch.EnsureInitialized();

   for (int i = 0; i < spec.sizeMZ(); ++i)
   {
      double dMZ = 0.0;
      vector<pair<int,double>> vChargeStates;

      if (spec.sizeMZ() == spec.sizeZ())
         iSpectrumCharge = spec.atZ(i).z;
      else if (spec.sizeMZ() == 1 && spec.sizeMZ() < spec.sizeZ())
         iSpectrumCharge = spec.atZ(i).z;
      else if (spec.sizeMZ() > spec.sizeZ())
         iSpectrumCharge = 0;
      else
      {
         iSpectrumCharge = 0;
         printf(" Warning, scan %d has %d precursors and %d precursor charges\n",
                iScanNumber, spec.sizeMZ(), spec.sizeZ());
      }

      dMZ = spec.getMonoMZ(i);

      if (g_staticParams.options.bCorrectMass && spec.sizeMZ() == 1)
      {
         double dSelectionLower = spec.getSelWindowLower();
         double dSelectedMZ = spec.getMZ(i);

         if (dMZ > 0.1 && dSelectionLower > 0.1 && dMZ + 0.1 < dSelectionLower)
            dMZ = dSelectedMZ;
      }

      if (dMZ == 0.0)
         dMZ = spec.getMZ(i);

      if (dMZ == 0.0 && iSpectrumCharge != 0)
         dMZ = spec.atZ(i).mh / iSpectrumCharge;

      if (g_staticParams.options.iStartCharge > 0 && g_staticParams.options.iOverrideCharge > 0)
      {
         if (g_staticParams.options.iOverrideCharge == 1)
         {
            for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
               vChargeStates.push_back(make_pair(z, dMZ));
         }
         else if (g_staticParams.options.iOverrideCharge == 2)
         {
            for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
            {
               if (z == iSpectrumCharge)
                  vChargeStates.push_back(make_pair(z, dMZ));
            }
         }
         else if (g_staticParams.options.iOverrideCharge == 3)
         {
            if (iSpectrumCharge > 0)
            {
               vChargeStates.push_back(make_pair(iSpectrumCharge, dMZ));
            }
            else
            {
               double dSumBelow = 0.0;
               double dSumTotal = 0.0;

               for (int ii = 0; ii < spec.size(); ++ii)
               {
                  dSumTotal += spec.at(ii).intensity;
                  if (spec.at(ii).mz < spec.getMZ())
                     dSumBelow += spec.at(ii).intensity;
               }

               if (isEqual(dSumTotal, 0.0) || ((dSumBelow / dSumTotal) > 0.95))
                  vChargeStates.push_back(make_pair(1, dMZ));
               else
               {
                  for (int z = g_staticParams.options.iStartCharge; z <= g_staticParams.options.iEndCharge; ++z)
                     vChargeStates.push_back(make_pair(z, dMZ));
               }
            }
         }
      }
      else
      {
         if (iSpectrumCharge > 0)
         {
            vChargeStates.push_back(make_pair(iSpectrumCharge, dMZ));

            if (spec.sizeMZ() == 1 && spec.sizeMZ() < spec.sizeZ())
            {
               for (int ii = 1; ii < spec.sizeZ(); ++ii)
               {
                  vChargeStates.push_back(make_pair(spec.atZ(ii).z,
                     (spec.atZ(ii).mh + PROTON_MASS * (spec.atZ(ii).z - 1)) / spec.atZ(ii).z));
               }
            }
         }
         else
         {
            double dSumBelow = 0.0;
            double dSumTotal = 0.0;

            for (int ii = 0; ii < spec.size(); ++ii)
            {
               dSumTotal += spec.at(ii).intensity;
               if (spec.at(ii).mz < spec.getMZ())
                  dSumBelow += spec.at(ii).intensity;
            }

            if (isEqual(dSumTotal, 0.0) || ((dSumBelow / dSumTotal) > 0.95))
               vChargeStates.push_back(make_pair(1, dMZ));
            else
            {
               vChargeStates.push_back(make_pair(2, dMZ));
               vChargeStates.push_back(make_pair(3, dMZ));
            }
         }
      }

      for (auto iter = vChargeStates.begin(); iter != vChargeStates.end(); ++iter)
      {
         int iPrecursorCharge = (*iter).first;
         double dMass = (*iter).second * iPrecursorCharge - PROTON_MASS * (iPrecursorCharge - 1);

         if ((isEqual(g_staticParams.options.dPeptideMassLow, 0.0)
                  || (dMass >= g_staticParams.options.dPeptideMassLow
                     && dMass <= g_staticParams.options.dPeptideMassHigh))
               && iPrecursorCharge <= g_staticParams.options.iMaxPrecursorCharge
               && iPrecursorCharge >= g_staticParams.options.iMinPrecursorCharge)
         {
            Query* pScoring = new Query();

            pScoring->dMangoIndex = iScanNumber + 0.0001 * distance(vChargeStates.begin(), iter);
            pScoring->_pepMassInfo.dExpPepMass = dMass;
            pScoring->_spectrumInfoInternal.usiChargeState = iPrecursorCharge;
            pScoring->_spectrumInfoInternal.dTotalIntensity = 0.0;
            pScoring->_spectrumInfoInternal.iScanNumber = iScanNumber;
            pScoring->_spectrumInfoInternal.fRTime = (float)(60.0 * spec.getRTime());
            pScoring->_spectrumInfoInternal.szNativeID[0] = '\0';
            SetScanWindow(pScoring, spec.getScanWindowLower(), spec.getScanWindowUpper(),
                          spec.size() ? spec.at(0).mz : 0.0, spec.size() ? spec.at(spec.size() - 1).mz : 0.0);

            if (iPrecursorCharge == 1)
               pScoring->_spectrumInfoInternal.usiMaxFragCharge = 1;
            else
            {
               pScoring->_spectrumInfoInternal.usiMaxFragCharge = iPrecursorCharge - 1;
               if (pScoring->_spectrumInfoInternal.usiMaxFragCharge > g_staticParams.options.iMaxFragmentCharge)
                  pScoring->_spectrumInfoInternal.usiMaxFragCharge = g_staticParams.options.iMaxFragmentCharge;
            }

            // Same peptide_mass_low = 0.0 / isEqual() bypass and same clamp as the batch path
            // above.
            pScoring->_spectrumInfoInternal.iArraySize = ComputeClampedArraySize(pScoring->_pepMassInfo.dExpPepMass);

            if (!AdjustMassTol(pScoring))
            {
               delete pScoring;
               continue;
            }

            if (pResultsArena != nullptr)
            {
               FusedResultsArena::ResultsPair pair = pResultsArena->AllocResultsPair();
               pScoring->_pResults = pair.pResults;
               pScoring->_pDecoys  = pair.pDecoys;
               pScoring->bResultsFromPool = true;
            }
            else
            {
               try
               {
                  pScoring->_pResults = new Results[g_staticParams.options.iNumStored];
               }
               catch (std::bad_alloc& ba)
               {
                  string strErrorMsg = " Error - new(_pResults[]). bad_alloc: " + std::string(ba.what()) + "\n";
                  g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                  logerr(strErrorMsg);
                  delete pScoring;
                  return;
               }

               if (g_staticParams.options.iDecoySearch == 2)
               {
                  try
                  {
                     pScoring->_pDecoys = new Results[g_staticParams.options.iNumStored];
                  }
                  catch (std::bad_alloc& ba)
                  {
                     string strErrorMsg = " Error - new(_pDecoys[]). bad_alloc: " + std::string(ba.what()) + "\n";
                     g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
                     logerr(strErrorMsg);
                     delete pScoring;
                     return;
                  }
               }

               // Arena-issued Results (above) are already reset by AllocResultsPair();
               // freshly new[]'d Results here still need it.
               for (int j = 0; j < g_staticParams.options.iNumStored; ++j)
               {
                  ResetOneResult(pScoring->_pResults[j]);
                  if (g_staticParams.options.iDecoySearch == 2)
                     ResetOneResult(pScoring->_pDecoys[j]);
               }
            }

            pScoring->iMatchPeptideCount = 0;
            pScoring->iDecoyMatchPeptideCount = 0;

            memset(pScoring->iXcorrHistogram, 0, sizeof(pScoring->iXcorrHistogram));
            memset(pScoring->iIntenHistogram, 0, sizeof(pScoring->iIntenHistogram));
            pScoring->uiIntenHistogramCount = 0;

            // ResetOneResult() deliberately never touches pWhichDecoyProtein (see its
            // comment in core/Types.h) -- clear it here regardless of whether _pResults
            // came from the arena or a fresh new[], same as before this pool existed.
            if (g_staticParams.options.iDecoySearch)
            {
               for (int j = 0; j < g_staticParams.options.iNumStored; ++j)
                  pScoring->_pResults[j].pWhichDecoyProtein.clear();
            }

            // Preprocess using thread-local scratch buffers; Preprocess() memsets
            // them before use so they are safe to share across charge states.
            if (!Preprocess(pScoring, spec,
                            g_rtsScratch.pdTmpRawData,
                            g_rtsScratch.pdTmpFastXcorrData,
                            g_rtsScratch.pdTmpCorrelationData,
                            g_rtsScratch.pfFastXcorrData,
                            g_rtsScratch.pfFastXcorrDataNL,
                            g_rtsScratch.pfSpScoreData,
                            pArena, pPtrArena))
            {
               delete pScoring;
               continue;
            }

            CometSearch::RunSearch(pScoring, iSlot);

            // Batch post-analysis sequence (matches PostAnalysisThreadProc).
            CometPostAnalysis::AnalyzeSP(pScoring);

            if (g_staticParams.options.bPrintExpectScore
                  || g_staticParams.options.bOutputPepXMLFile
                  || g_staticParams.options.bOutputPercolatorFile
                  || g_staticParams.options.bOutputTxtFile)
            {
               if (pScoring->iMatchPeptideCount > 0 || pScoring->iDecoyMatchPeptideCount > 0)
                  CometPostAnalysis::CalculateEValue(pScoring, false);
            }

            CometPostAnalysis::CalculateDeltaCn(pScoring);

            if ((g_staticParams.options.iPrintAScoreProScore == -1 || g_staticParams.options.iPrintAScoreProScore > 0)
               && pScoring->_pResults[0].cHasVariableMod == HasVariableModType_AScorePro)
            {
               bool bHasTerminalVariableMod = false;

               if (pScoring->_pResults[0].piVarModSites[pScoring->_pResults[0].usiLenPeptide] != 0
                  || pScoring->_pResults[0].piVarModSites[pScoring->_pResults[0].usiLenPeptide + 1] != 0)
               {
                  bHasTerminalVariableMod = true;
               }

               if (!bHasTerminalVariableMod)
                  CometPostAnalysis::CalculateAScorePro(pScoring, g_AScoreInterface);
            }

            pScoring->vfRawFragmentPeakMass.clear();
            pScoring->vfRawFragmentPeakMass.shrink_to_fit();

            outQueries.push_back(pScoring);
            outCount.fetch_add(1, std::memory_order_relaxed);
         }
      }
   }
}


// Fused FI_DB/PI_DB batch loader: streams spectra from the raw file through a
// bounded producer/consumer queue into FusedSearchSpectrum workers.  On return
// g_pvQuery holds fully scored and post-analysed Query* objects ready for output.
bool CometPreprocess::FusedLoadAndSearchSpectra(MSReader& mstReader,
                                                  int iFirstScan,
                                                  int iLastScan,
                                                  int iAnalysisType,
                                                  ThreadPool* tp,
                                                  SearchSession& session)
{
   int iFileLastScan = -1;
   int iScanNumber = 0;
   int iTotalScans = 0;
   int iTmpCount = 0;
   Spectrum mstSpectrum;

   g_massRange.usiMaxFragmentCharge = 0;
   g_staticParams.precalcMasses.iMinus17 = BIN(g_staticParams.massUtility.dH2O);
   g_staticParams.precalcMasses.iMinus18 = BIN(g_staticParams.massUtility.dNH3);

   Threading::InitMutex(&_maxChargeMutex);

   // Launch consumer workers BEFORE the read loop so the first pushed
   // spectrum is consumed immediately with no dead time.
   const int iNumSlots = g_staticParams.options.iNumThreads;

   // Per-worker result vectors: each worker owns vSlotQueries[t] exclusively,
   // so no lock is needed on the append hot path.  alignas(64) prevents false
   // sharing of adjacent vector control blocks (ptr/size/capacity) during the
   // concurrent push_back storm.
   struct alignas(64) SlotVec { std::vector<Query*> v; };
   std::vector<SlotVec> vSlotQueries(iNumSlots);

   // Per-slot sparse-XCorr-matrix arenas: sized once (first call for this session),
   // then reused/reset across every subsequent flush round -- see
   // docs/20260723_ExtendFusedBatchPath.md. Not resized on later calls even if
   // iNumThreads could theoretically change mid-run (it can't -- iNumThreads is
   // fixed at InitializeStaticParams() time), mirroring how vSlotQueries above is
   // freshly sized every round but sparseArenas deliberately is not (its whole
   // point is to persist across rounds).
   if (session.sparseArenas.empty())
      session.sparseArenas.resize(iNumSlots);

   // Per-slot pool for the outer sparse pointer arrays: same first-use sizing/
   // persistence pattern as sparseArenas above -- see
   // docs/20260723_ExtendFusedBatchPath.md Phase 2a.
   if (session.pointerArenas.empty())
      session.pointerArenas.resize(iNumSlots);

   // Per-slot _pResults/_pDecoys pool: same first-use sizing/persistence pattern
   // as sparseArenas above -- see docs/20260723_ExtendFusedBatchPath.md Phase 2b.
   // EnsureInitialized() captures iNumStored/decoy-search config once; both are
   // assumed constant for the SearchSession's lifetime (comet.params is not
   // re-read mid-run), the same assumption sparseArenas already makes about
   // iNumThreads.
   if (session.resultsArenas.empty())
   {
      session.resultsArenas.resize(iNumSlots);
      for (auto& arena : session.resultsArenas)
         arena.EnsureInitialized(g_staticParams.options.iNumStored,
                                 g_staticParams.options.iDecoySearch == 2);
   }

   // Running count of accumulated Query* across all workers.  Only read by the
   // producer, and only when iSpectrumBatchSize != 0 (batch-size cap feature).
   std::atomic<size_t> aQueryCount{0};

   // Scaled by thread count -- see FUSED_FLUSH_PER_THREAD's comment in
   // core/Constants.h for why a flat constant under-flushes at high thread counts.
   const size_t iFlushBatchSize = std::max(static_cast<size_t>(FUSED_FLUSH_MIN_BATCH_SIZE),
                                           static_cast<size_t>(iNumSlots) * FUSED_FLUSH_PER_THREAD);

   BoundedSpectrumQueue queue(static_cast<size_t>(iNumSlots) * 4);

   for (int t = 0; t < iNumSlots; ++t)
   {
      tp->doJob([&queue, t, &vSlotQueries, &aQueryCount, &session]()
      {
         Spectrum spec;
         while (queue.pop(spec))
            FusedSearchSpectrum(std::move(spec), t, vSlotQueries[t].v, aQueryCount,
                                &session.sparseArenas[t], &session.resultsArenas[t],
                                &session.pointerArenas[t]);
      });
   }

   // Readahead is only provably correct for pure sequential EntireFile
   // streaming of a single batch on the mzML/mzXML family: EntireFile means
   // iFirstScan/iLastScan are always 0 (Comet.cpp only sets them on the
   // SpecificScan/SpecificScanRange branches), so the scan-range and
   // bSkipToStartScan seek branches below never fire; iSpectrumBatchSize==0
   // means this call reads the whole file so the reader thread's lifetime
   // nests cleanly inside it; InputType_MZXML excludes RAW, whose Thermo
   // path runs managed /clr code that a plain std::thread cannot safely
   // drive.
   const bool bUseReadahead =
         (iAnalysisType == AnalysisType_EntireFile)
      && (g_staticParams.options.iSpectrumBatchSize == 0)
      && (g_staticParams.inputFile.iInputType == InputType_MZXML);

   // Modest fixed depth: one reader cannot usefully run far ahead, and this
   // bounds extra in-flight Spectrum RAM independently of thread count.
   const size_t iReadDepth = 16;
   std::unique_ptr<SpectrumReadahead> pRA;

   if (bUseReadahead)
   {
      bool bFirstRead = _bFirstScan;
      _bFirstScan = false;                       // reader thread now owns the reads
      pRA.reset(new SpectrumReadahead(iReadDepth));
      pRA->ioThread = std::thread(ReadaheadLoop, std::ref(mstReader), std::ref(*pRA), bFirstRead);
   }

   if (bUseReadahead)
   {
      iFileLastScan = pRA->iSnapshotLastScan.load(std::memory_order_relaxed);
      bool bAborted = false;
      bool bFlushLimitHit = false;

      while (pRA->next(mstSpectrum))              // false at EOF/error/stop
      {
         if (g_cometStatus.IsError() || g_cometStatus.IsCancel())
         {
            bAborted = true;
            break;
         }

         // mstSpectrum.getScanNumber() is guaranteed != 0 here: EOF is
         // consumed by the reader thread and surfaces only as next()
         // returning false, above.
         FilterAndEnqueueSpectrum(mstSpectrum, queue);

         iTotalScans++;

         // Same defensive safety net as CheckExit's third branch (see the
         // synchronous loop below): bail out if the producer has consumed
         // more matching-level spectra than the file's own scan index
         // reports.  Unreachable in practice -- readMZPFile's own EOF bound
         // already prevents it -- but free to keep given iTotalScans and
         // iFileLastScan are already in hand.
         if (iTotalScans > iFileLastScan)
            break;

         // Fused flush cap: stop pulling from the readahead ring once enough
         // spectra have finished searching, so Pipeline::run() can write and
         // free them and the held Query pool (each carrying its own sparse
         // XCorr matrices) stays bounded independent of file size.  Unlike the
         // other two breaks above, this does NOT mean EntireFile is done --
         // requestStopAndJoin() below cleanly tears down this call's readahead
         // thread, and the next executeBatch() call creates a fresh one to
         // resume exactly where mstReader left off.
         if (aQueryCount.load(std::memory_order_relaxed) >= iFlushBatchSize)
         {
            bFlushLimitHit = true;
            break;
         }
      }

      // Mirror CheckExit: error/cancel return true WITHOUT setting
      // _bDoneProcessingAllSpectra (see below); only a clean EOF or the
      // safety net above means EntireFile is actually done.
      if (!bAborted && !bFlushLimitHit)
         _bDoneProcessingAllSpectra = true;
   }
   else
   {
      while (true)
      {
         if (_bFirstScan)
         {
            PreloadIons(mstReader, mstSpectrum, false, 0);
            _bFirstScan = false;
         }
         else
         {
            PreloadIons(mstReader, mstSpectrum, true);
         }

         if (iFileLastScan == -1)
            iFileLastScan = mstReader.getLastScan();

         if ((iFileLastScan != -1) && (iFileLastScan < iFirstScan))
         {
            _bDoneProcessingAllSpectra = true;
            break;
         }

         iScanNumber = mstSpectrum.getScanNumber();

         if (g_staticParams.bSkipToStartScan && iScanNumber < iFirstScan)
         {
            g_staticParams.bSkipToStartScan = false;

            PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
            iScanNumber = mstSpectrum.getScanNumber();

            // Bound on iFileLastScan, not iLastScan -- see the equivalent loop
            // in LoadAndPreprocessSpectra() above for why.
            while (iScanNumber == 0 && iFirstScan < iFileLastScan)
            {
               iFirstScan++;
               PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
               iScanNumber = mstSpectrum.getScanNumber();
            }
         }

         if (iScanNumber != 0)
         {
            iTmpCount = iScanNumber;

            if (iLastScan != 0 && iScanNumber > iLastScan)
            {
               _bDoneProcessingAllSpectra = true;
               break;
            }
            if (iFirstScan != 0 && iLastScan != 0 && !(iFirstScan <= iScanNumber && iScanNumber <= iLastScan))
               continue;
            if (iFirstScan != 0 && iLastScan == 0 && iScanNumber < iFirstScan)
               continue;

            // Unreachable as true here: the iLastScan!=0 && iScanNumber>iLastScan
            // check above already breaks out for any analysis type before this
            // point is reached. Kept only to preserve the exact pre-existing
            // control flow rather than removing dead code as a side effect of
            // this refactor.
            if (iAnalysisType == AnalysisType_SpecificScanRange && iLastScan > 0 && iScanNumber > iLastScan)
            {
               _bDoneProcessingAllSpectra = true;
               break;
            }

            FilterAndEnqueueSpectrum(mstSpectrum, queue);

            iTotalScans++;
         }
         else if (IsValidInputType(g_staticParams.inputFile.iInputType))
         {
            _bDoneProcessingAllSpectra = true;
            break;
         }
         else
         {
            iTmpCount++;
            if (iTmpCount > iFileLastScan)
            {
               _bDoneProcessingAllSpectra = true;
               break;
            }
         }

         // legacy iSpectrumBatchSize/FRAGINDEX_MAX_BATCHSIZE governs the load-all-
         // then-search-all path only; ignore it here (bIgnoreSpectrumBatchSize=true)
         // in favor of the fused-specific flush check below (iFlushBatchSize, scaled
         // by thread count -- see FUSED_FLUSH_PER_THREAD in core/Constants.h), which
         // is entirely independent of the legacy batch-size concept.
         if (CheckExit(iAnalysisType, iScanNumber, iTotalScans, iLastScan,
                       mstReader.getLastScan(), 0, true))
         {
            break;
         }

         // No lock: this value is inherently approximate under concurrency (the old
         // locked read was too -- workers appended while the producer held the
         // lock), so relaxed ordering preserves existing behavior. Not treated as
         // "done" -- the next executeBatch() call resumes reading where this one
         // left off.
         if (aQueryCount.load(std::memory_order_relaxed) >= iFlushBatchSize)
         {
            break;
         }
      }
   }

   Threading::DestroyMutex(_maxChargeMutex);

   // Signal consumers that no more spectra are coming, then wait for them
   // to drain the queue and finish.  finish() is called unconditionally so
   // that consumers exit cleanly whether the read loop ended normally or via
   // an early break (error/cancel/batch-size limit).
   queue.finish();
   tp->wait_on_threads();

   // requestStopAndJoin() sets stop + finish() (both idempotent) then joins,
   // so it is correct whether the reader already exited on EOF or is still
   // blocked on a full readyRing.push().
   if (pRA)
      pRA->requestStopAndJoin();

   // All workers are now joined; their per-slot vectors are complete and no longer
   // mutated.  Concatenate into session.queries (ownership of the raw Query* moves
   // by value; they are freed later in Pipeline cleanupBatch).  Push order is
   // irrelevant: Pipeline.cpp sorts by scan number before writing.
   size_t iTotalQueries = 0;
   for (auto& slot : vSlotQueries)
      iTotalQueries += slot.v.size();

   session.queries.reserve(session.queries.size() + iTotalQueries);
   for (auto& slot : vSlotQueries)
   {
      session.queries.insert(session.queries.end(), slot.v.begin(), slot.v.end());
      slot.v.clear();
   }

   return !g_cometStatus.IsError() && !g_cometStatus.IsCancel();
}


// DIAGNOSTIC / BENCHMARK ONLY -- not part of the normal search pipeline.
// Opt-in via the COMET_PRELOAD_BENCHMARK environment variable (see
// FiStrategy::executeBatch / PiStrategy::executeBatch). Reads every matching
// spectrum for the current input file into memory FIRST (single-threaded, same
// filters as the normal fused path), then dispatches the whole in-memory set
// across the thread pool for search -- separately timed and memory-snapshotted
// at each phase boundary. This exists to answer one specific question: how much
// of the normal fused path's measured Hz is raw-file read/parse time vs. actual
// search, by reproducing RTS's own preload-then-search-only-timed methodology
// (RealtimeSearch/SearchMS1MS2.cs) inside the batch path for a fair comparison.
// See docs/20260724_PreloadBenchmark.md.
//
// Unlike FusedLoadAndSearchSpectra, this always consumes the ENTIRE remaining
// scan range in one call (no FUSED_FLUSH_MIN_BATCH_SIZE flush cap) -- the whole
// point is to measure one uninterrupted preload phase and one uninterrupted
// search phase, not to bound peak memory the way normal batch search does.
bool CometPreprocess::FusedPreloadThenSearch(MSReader& mstReader,
                                             int iFirstScan,
                                             int iLastScan,
                                             int iAnalysisType,
                                             ThreadPool* tp,
                                             SearchSession& session)
{
   int iFileLastScan = -1;
   int iScanNumber = 0;
   int iTotalScans = 0;
   int iTmpCount = 0;
   Spectrum mstSpectrum;

   g_massRange.usiMaxFragmentCharge = 0;
   g_staticParams.precalcMasses.iMinus17 = BIN(g_staticParams.massUtility.dH2O);
   g_staticParams.precalcMasses.iMinus18 = BIN(g_staticParams.massUtility.dNH3);

   Threading::InitMutex(&_maxChargeMutex);

   const int iNumSlots = g_staticParams.options.iNumThreads;

   struct alignas(64) SlotVec { std::vector<Query*> v; };
   std::vector<SlotVec> vSlotQueries(iNumSlots);

   if (session.sparseArenas.empty())
      session.sparseArenas.resize(iNumSlots);
   if (session.pointerArenas.empty())
      session.pointerArenas.resize(iNumSlots);
   if (session.resultsArenas.empty())
   {
      session.resultsArenas.resize(iNumSlots);
      for (auto& arena : session.resultsArenas)
         arena.EnsureInitialized(g_staticParams.options.iNumStored,
                                 g_staticParams.options.iDecoySearch == 2);
   }

   std::atomic<size_t> aQueryCount{0};   // unused for flow control here (no flush cap); FusedSearchSpectrum's signature still requires it

   // ---- Phase 1: preload every matching spectrum into memory ----
   const size_t memBeforePreloadKB = CometMassSpecUtils::GetCurrentWorkingSetKB();
   const auto tPreloadStart = chrono::steady_clock::now();

   std::vector<Spectrum> vAllSpectra;
   vAllSpectra.reserve(200000);   // generous upfront guess to avoid most reallocation churn; grows if needed

   while (true)
   {
      if (_bFirstScan)
      {
         PreloadIons(mstReader, mstSpectrum, false, 0);
         _bFirstScan = false;
      }
      else
      {
         PreloadIons(mstReader, mstSpectrum, true);
      }

      if (iFileLastScan == -1)
         iFileLastScan = mstReader.getLastScan();

      if ((iFileLastScan != -1) && (iFileLastScan < iFirstScan))
      {
         _bDoneProcessingAllSpectra = true;
         break;
      }

      iScanNumber = mstSpectrum.getScanNumber();

      if (g_staticParams.bSkipToStartScan && iScanNumber < iFirstScan)
      {
         g_staticParams.bSkipToStartScan = false;

         PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
         iScanNumber = mstSpectrum.getScanNumber();

         // Bound on iFileLastScan, not iLastScan -- see the equivalent loop
         // in LoadAndPreprocessSpectra() above for why.
         while (iScanNumber == 0 && iFirstScan < iFileLastScan)
         {
            iFirstScan++;
            PreloadIons(mstReader, mstSpectrum, false, iFirstScan);
            iScanNumber = mstSpectrum.getScanNumber();
         }
      }

      if (iScanNumber != 0)
      {
         iTmpCount = iScanNumber;

         if (iLastScan != 0 && iScanNumber > iLastScan)
         {
            _bDoneProcessingAllSpectra = true;
            break;
         }
         if (iFirstScan != 0 && iLastScan != 0 && !(iFirstScan <= iScanNumber && iScanNumber <= iLastScan))
            continue;
         if (iFirstScan != 0 && iLastScan == 0 && iScanNumber < iFirstScan)
            continue;

         if (ApplySpectrumFilters(mstSpectrum))
            vAllSpectra.push_back(std::move(mstSpectrum));

         iTotalScans++;
      }
      else if (IsValidInputType(g_staticParams.inputFile.iInputType))
      {
         _bDoneProcessingAllSpectra = true;
         break;
      }
      else
      {
         iTmpCount++;
         if (iTmpCount > iFileLastScan)
         {
            _bDoneProcessingAllSpectra = true;
            break;
         }
      }

      // bIgnoreSpectrumBatchSize=true: read the ENTIRE remaining range in this
      // one preload phase, deliberately ignoring both the legacy spectrum_batch_size
      // concept and the fused path's FUSED_FLUSH_MIN_BATCH_SIZE flush cap.
      if (CheckExit(iAnalysisType, iScanNumber, iTotalScans, iLastScan,
                    mstReader.getLastScan(), 0, true))
      {
         _bDoneProcessingAllSpectra = true;
         break;
      }
   }

   const double dPreloadSeconds = chrono::duration<double>(chrono::steady_clock::now() - tPreloadStart).count();
   const size_t memAfterPreloadKB = CometMassSpecUtils::GetCurrentWorkingSetKB();

   if (!g_staticParams.options.bOutputSqtStream)
   {
      // Signed double delta -- GetCurrentWorkingSetKB() is a point-in-time snapshot,
      // not a monotonic counter, so it CAN legitimately decrease. This was not just
      // theoretical: a large-file run (326,696 spectra) showed working set drop from
      // 37.42GB to 4.31GB across the search phase, consistent with the OS trimming
      // this process's working set under real memory pressure -- see
      // docs/20260724_PreloadBenchmark.md's "Follow-up" section. An unsigned (size_t)
      // subtraction here would silently underflow to a huge bogus value instead of
      // showing that negative delta (this bug was hit and fixed during that run).
      printf(" [PRELOAD] %zu spectra in %.3fs (%.1f Hz) -- memory %.2fGB -> %.2fGB (%+.2fGB)\n",
             vAllSpectra.size(), dPreloadSeconds,
             (dPreloadSeconds > 0.0) ? (vAllSpectra.size() / dPreloadSeconds) : 0.0,
             memBeforePreloadKB / (1024.0 * 1024.0), memAfterPreloadKB / (1024.0 * 1024.0),
             ((double)memAfterPreloadKB - (double)memBeforePreloadKB) / (1024.0 * 1024.0));
      fflush(stdout);
   }

   // ---- Phase 2: search every preloaded spectrum across the thread pool ----
   const auto tSearchStart = chrono::steady_clock::now();

   std::atomic<size_t> iNextIndex{0};
   const size_t iTotalSpectra = vAllSpectra.size();

   for (int t = 0; t < iNumSlots; ++t)
   {
      tp->doJob([&vAllSpectra, &iNextIndex, iTotalSpectra, t, &vSlotQueries, &aQueryCount, &session]()
      {
         size_t i;
         while ((i = iNextIndex.fetch_add(1, std::memory_order_relaxed)) < iTotalSpectra)
         {
            FusedSearchSpectrum(std::move(vAllSpectra[i]), t, vSlotQueries[t].v, aQueryCount,
                                &session.sparseArenas[t], &session.resultsArenas[t],
                                &session.pointerArenas[t]);
         }
      });
   }

   tp->wait_on_threads();

   const double dSearchSeconds = chrono::duration<double>(chrono::steady_clock::now() - tSearchStart).count();
   const size_t memAfterSearchKB = CometMassSpecUtils::GetCurrentWorkingSetKB();

   if (!g_staticParams.options.bOutputSqtStream)
   {
      // See the [PRELOAD] print above for why this must be a signed double delta.
      printf(" [SEARCH] %zu spectra in %.3fs (%.1f Hz) -- memory %.2fGB -> %.2fGB (%+.2fGB)\n",
             iTotalSpectra, dSearchSeconds,
             (dSearchSeconds > 0.0) ? (iTotalSpectra / dSearchSeconds) : 0.0,
             memAfterPreloadKB / (1024.0 * 1024.0), memAfterSearchKB / (1024.0 * 1024.0),
             ((double)memAfterSearchKB - (double)memAfterPreloadKB) / (1024.0 * 1024.0));
      fflush(stdout);
   }

   Threading::DestroyMutex(_maxChargeMutex);

   size_t iTotalQueries = 0;
   for (auto& slot : vSlotQueries)
      iTotalQueries += slot.v.size();

   session.queries.reserve(session.queries.size() + iTotalQueries);
   for (auto& slot : vSlotQueries)
   {
      session.queries.insert(session.queries.end(), slot.v.begin(), slot.v.end());
      slot.v.clear();
   }

   return !g_cometStatus.IsError() && !g_cometStatus.IsCancel();
}