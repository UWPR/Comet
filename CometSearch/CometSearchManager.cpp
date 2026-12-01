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


#include <cstdarg>
#include "Common.h"
#include "CometMassSpecUtils.h"
#include "CometSearch.h"
#include "RtsProfile.h"
#include "CometPostAnalysis.h"
#include "CometPreprocess.h"
#include "CometWriteSqt.h"
#include "CometWriteTxt.h"
#include "CometWritePepXML.h"
#include "CometWriteMzIdentML.h"
#include "CometWritePercolator.h"
#include "output/IResultWriter.h"
#include "output/SqtWriter.h"
#include "output/TxtWriter.h"
#include "output/PepXmlWriter.h"
#include "output/MzIdentMlWriter.h"
#include "output/PercolatorWriter.h"
#include "CometDataInternal.h"
#include "CometSearchManager.h"
#include "CometStatus.h"
#include "CometFragmentIndex.h"
#include "CometPeptideIndex.h"
#include "CometSpecLib.h"
#include "CometAlignment.h"
#include "AScoreOptions.h"
#include "AScoreFactory.h"
#include "search/SearchSession.h"
#include "search/SearchUtils.h"
#include "search/ISearchStrategy.h"
#include "search/FiStrategy.h"
#include "search/FastaStrategy.h"
#include "search/PiStrategy.h"
#include "search/Pipeline.h"

#include <sstream>
#include <cstdio>
#include <cstdlib>    // _exit()
#include <algorithm>
#include <limits>
#include <unordered_map>


extern comet_fileoffset_t clSizeCometFileOffset;

std::vector<InputFileInfo *>  g_pvInputFiles;
StaticParams                  g_staticParams;
vector<DBIndex>                                  g_pvDBIndex;
vector<vector<vector<PepGenTupleShort>>>         g_vvvPepGenShort;
vector<vector<vector<PepGenTuple>>>              g_vvvPepGenLong;
MassRange                     g_massRange;
Mutex                         g_pvQueryMutex;
Mutex                         g_pvDBIndexMutex;
Mutex                         g_preprocessMemoryPoolMutex;
Mutex                         g_ms1AlignerMutex;
CometStatus                   g_cometStatus;
string                        g_sCometVersion;
map<long long, IndexProteinStruct>    g_pvProteinNames;  // for either db index

vector<string> g_pvProteinNameCache;  // populated at index load; eliminates per-spectrum fopen in RTS path

AScoreProCpp::AScoreOptions   g_AScoreOptions;  // AScore options
bool                          g_bAScoreRestrictedSlots = false;       // see core/Types.h
std::atomic<unsigned int>     g_uiAScoreOptionsGeneration{0};         // see core/Types.h
// Thread-safety note - g_AScoreInterface is shared across PostAnalysis threads.
// AScoreDllInterface::CalculateScoreWithOptions() is assumed to be thread-safe because
// it does not modify any mutable member state; all intermediate computation uses local
// variables. If AScorePro is ever changed to use internal mutable state, this must be
// protected with a mutex or made thread-local.
AScoreProCpp::AScoreDllInterface* g_AScoreInterface;

ProteinsListCSR g_pvProteinsList;

// Fragment index globals - INITIALIZED ONCE, READ-ONLY DURING SEARCH
unsigned int* g_iFragmentIndex;                             // CSR flat data: concatenated posting lists
uint64_t*     g_iFragmentIndexOffset;                       // CSR offsets [uiMaxFragmentArrayIndex+1]
bool* g_bIndexPrecursors;                                   // array for BIN(precursors), set to true if precursor present in file
VariantArray g_fragmentPeptides;  // FI_DB's per-variant SoA (13B/entry): iWhichPeptide, which mod if any, fixed-point mass key (docs/20260827_PI_memory.md Section 7.1); see core/Types.h
RawPeptideTable g_vRawPeptides;             // list of unmodified peptides and their protein references, pooled (docs/20260827_PI_memory.md Phase 3); see core/Types.h
VariantArray g_dbIndexVariants;   // PI_DB's compact per-variant SoA (13B/entry), regenerated once per session (docs/20260730_PI_reduction.md Phase 0.5, docs/20260827_PI_memory.md Phase 2); see core/Types.h
vector<vector<unsigned int>> g_vulSpecLibPrecursorIndex;    // mass index for SpecLib
vector<SpecLibStruct> g_vSpecLib;                           // stores the SpecLib

std::atomic<bool> g_bPlainPeptideIndexRead = false;
std::atomic<bool> g_bPeptideIndexRead = false;
// Separate from g_bPeptideIndexRead: CometPeptideIndex::ReadPeptideIndex() sets that flag
// at its own end, before EnsurePeptideIndexLoaded() (CometSearch.cpp) goes on to also run
// InitializeMassesFromPeptideIndex() and (if enabled) create the AScorePro interface --
// this flag is set only once ALL of that has completed, so EnsurePeptideIndexLoaded()'s
// unlocked fast-path check can't observe "read" as true while masses/AScorePro are still
// being set up on another thread. See EnsurePeptideIndexLoaded()'s own comment for detail.
std::atomic<bool> g_bPeptideIndexFullyInitialized = false;
std::atomic<bool> g_bSpecLibRead = false;
bool g_bPerformSpecLibSearch = false;
bool g_bPerformDatabaseSearch = false;
bool g_bCometPreprocessMemoryAllocated = false;
bool g_bCometSearchMemoryAllocated = false;

bool g_bIdxNoFasta = false;  // if true, .idx file has no associated .fasta file

// FI Thread-safety notes:
// - Index is created once in InitializeSingleSpectrumSearch() under mutex protection
// - All search threads access index READ-ONLY
// - No modifications after g_bPlainPeptideIndexRead = true

double dMaxSpecLibRT = 0.0;

// Reset the MS1 run alignment for new run
// Keep past MS1_RT_HISTORY_SIZE RTs and set outlier threshold to MS1_RT_OUTLIER_THRESHOLD stdevs
CometMassSpecAligner pMS1Aligner(MS1_RT_HISTORY_SIZE, MS1_RT_OUTLIER_THRESHOLD);
std::deque<RetentionMatch> RetentionMatchHistory;

/******************************************************************************
*
* Static helper functions
*
******************************************************************************/
static std::string GetHostName()
{
   char hostname[128] = { 0 };

#ifdef _WIN32
   WSADATA wsaData;
   if (WSAStartup(MAKEWORD(2, 2), &wsaData) == 0)
   {
      if (gethostname(hostname, sizeof(hostname)) == 0)
      {
         WSACleanup();
         std::string fullHost(hostname);
         size_t pos = fullHost.find('.');
         if (pos != std::string::npos)
            return fullHost.substr(0, pos);
         else
            return fullHost;
      }
      WSACleanup();
   }
#else
   if (gethostname(hostname, sizeof(hostname)) == 0)
   {
      std::string fullHost(hostname);
      size_t pos = fullHost.find('.');
      if (pos != std::string::npos)
         return fullHost.substr(0, pos);
      else
         return fullHost;
   }
#endif
   return {};
}

static bool ValidateOutputFormat()
{
   if (!g_staticParams.options.bOutputSqtStream
         && !g_staticParams.options.bOutputSqtFile
         && !g_staticParams.options.bOutputTxtFile
         && !g_staticParams.options.bOutputPepXMLFile
         && !g_staticParams.options.iOutputMzIdentMLFile
         && !g_staticParams.options.bOutputPercolatorFile)
   {
      string strErrorMsg = " Please specify at least one output format.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   return true;
}

static bool ValidateSequenceDatabaseFile()
{
   FILE *fpcheck;

   // open FASTA for retrieving protein names
   string sTmpDB = g_staticParams.databaseInfo.szDatabase;

   size_t databaseLen = strlen(g_staticParams.databaseInfo.szDatabase);
   // strcmp returns 0 (falsy) when the suffix IS ".idx" -- negate it so the erase actually
   // runs on an .idx input (stripping the extension to get the plain FASTA name) instead of
   // on every non-.idx input, which truncated a real FASTA path's last 4 characters. Inert
   // today: sTmpDB only ever feeds g_bIdxNoFasta below, which has no readers.
   if (databaseLen >= 4 && !strcmp(g_staticParams.databaseInfo.szDatabase + strlen(g_staticParams.databaseInfo.szDatabase) - 4, ".idx"))
      sTmpDB = sTmpDB.erase(sTmpDB.size() - 4); // need plain fasta if indexdb input

   if ((fpcheck = fopen(sTmpDB.c_str(), "r")) == NULL)
   {
      g_bIdxNoFasta = true;  // .idx database but corresponding fasta not found
   }
   else
   {
      fclose(fpcheck);
      g_bIdxNoFasta = false;
   }

   // if .idx database specified but does not exist, first see if corresponding
   // fasta exists and if it does, create the .idx file
   if (databaseLen >= 4 &&  strstr(g_staticParams.databaseInfo.szDatabase + strlen(g_staticParams.databaseInfo.szDatabase) - 4, ".idx"))
   {
      if ((fpcheck=fopen(g_staticParams.databaseInfo.szDatabase, "r")) == NULL)
      {
         string strFasta = g_staticParams.databaseInfo.szDatabase;
         strFasta.erase(strFasta.length() - 4);  // remove .idx extension

         if ((fpcheck=fopen(strFasta.c_str(), "r")) == NULL)
         {
            string strErrorMsg = " Error - peptide index file \"" + std::string(g_staticParams.databaseInfo.szDatabase)
               + "\" and corresponding FASTA file are both missing.\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }
         else
         {
            fclose(fpcheck);

            // The .idx doesn't exist yet, so there's nothing to read a mode from --
            // index_search_type is the only remaining consumer of that parameter
            // (docs/20260811_restore_idx_header_mods.md): it picks which format to
            // auto-build here. Once written, the file records its own mode in its
            // IndexSearchType: header line and no parameter is needed to search it
            // (see the "file already exists" branch below).
            if (g_staticParams.options.iIndexSearchType == 0)
            {
               g_staticParams.options.bCreatePeptideIndex = true;
               g_staticParams.iDbType = DbType::PI_DB;
            }
            else
            {
               g_staticParams.options.bCreateFragmentIndex = true;  // set to true to make the index
               g_staticParams.iDbType = DbType::FI_DB;
            }
            return true;
         }
      }
      else
      {
         // The file already exists, so it's self-describing: g_staticParams.iDbType was
         // already set from its own IndexSearchType: header line by InitializeStaticParams()
         // (which always runs before this function -- see its ".idx extension" block), via
         // CometPeptideIndex::ParsePeptideIndexHeader(). No index_search_type parameter is
         // consulted here.
         fclose(fpcheck);
         g_staticParams.options.bCreateFragmentIndex = false;
         g_staticParams.options.bCreatePeptideIndex = false;
         return true;
      }
   }

#ifndef WIN32
   // do a quick test if specified file is a directory
   struct stat st;
   stat(g_staticParams.databaseInfo.szDatabase, &st );

   if (S_ISDIR( st.st_mode )) 
   {
      string strErrorMsg = " Error - specified database file is a directory: \""
         + std::string(g_staticParams.databaseInfo.szDatabase) + "\".\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }
   if (!(S_ISREG( st.st_mode ) || S_ISLNK( st.st_mode )))
   {
      string strErrorMsg = " Error - specified database file is not a regular file or symlink: \""
         + std::string(g_staticParams.databaseInfo.szDatabase) + "\".\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }
#endif

   // Quick sanity check to make sure sequence db file is present before spending
   // time reading & processing spectra and then reporting this error.
   if ((fpcheck = fopen(g_staticParams.databaseInfo.szDatabase, "r")) == NULL)
   {
      string strErrorMsg = " Error (2) - cannot read FASTA sequence database file \""
         + std::string(g_staticParams.databaseInfo.szDatabase) + "\".\n Check that the file exists and is readable.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   fclose(fpcheck);

   return true;
}

static bool ValidateSpecLibFile()  // just check if file is readable for now
{
   FILE* fpcheck;

   // open speclib file
   if ((fpcheck = fopen(g_staticParams.speclibInfo.strSpecLibFile.c_str(), "r")) == NULL)
   {
      string strErrorMsg = " Error (5) - cannot read spectral library file \""
         + g_staticParams.speclibInfo.strSpecLibFile + "\".\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   fclose(fpcheck);

   return true;
}

static bool ValidateScanRange()
{
   if (g_staticParams.options.scanRange.iEnd < g_staticParams.options.scanRange.iStart
         && g_staticParams.options.scanRange.iEnd != 0)
   {
      string strErrorMsg = " Error - start scan is "
         + std::to_string(g_staticParams.options.scanRange.iStart)
         + "but end scan is " + std::to_string(g_staticParams.options.scanRange.iEnd)
         + ".\n The end scan must be >= to the start scan.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   return true;
}

// A Mango scan has one S line and several Z lines, and each Z line is a different precursor
// (the A and B peptides of a pair), not an alternative charge state. override_charge > 0
// replaces the file's charge(s) with the precursor_charge range, which only walks the
// first Z line and silently drops every later one (and labels every charge variant 000_A).
// There is no meaningful way to apply it per Z line, so refuse the combination.
static bool ValidateMangoOverrideCharge()
{
   if (g_staticParams.options.bMango && g_staticParams.options.iOverrideCharge > 0)
   {
      string strErrorMsg = " Error - override_charge = "
         + std::to_string(g_staticParams.options.iOverrideCharge)
         + " is not supported with mango_search = 1.\n"
         + " Each Z line of a Mango scan is a separate precursor, so override_charge would"
         + " silently drop all but the first.\n Set override_charge = 0.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   return true;
}

static bool ValidatePeptideLengthRange()
{
   if (g_staticParams.options.peptideLengthRange.iEnd < g_staticParams.options.peptideLengthRange.iStart
         && g_staticParams.options.peptideLengthRange.iEnd != 0)
   {
      string strErrorMsg = " Error - peptide length range set as "
         + std::to_string(g_staticParams.options.peptideLengthRange.iStart) + " to "
         + std::to_string(g_staticParams.options.peptideLengthRange.iEnd)
         + ".\n The maximum length must be >= to the minimum length.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   return true;
}

/******************************************************************************
*
* CometSearchManager class implementation.
*
******************************************************************************/

CometSearchManager::CometSearchManager() :
   singleSearchInitializationComplete(false),
   singleSearchMS1InitializationComplete(false),
   staticParamsInitializationComplete(false),
   m_bRTSIndexBuild(false)
{
   // Initialize the mutexes we'll use to protect global data.
   Threading::InitMutex(&g_pvQueryMutex);

   // Initialize the mutexes we'll use to protect DBIndex.
   Threading::InitMutex(&g_pvDBIndexMutex);

   // Initialize the mutex we'll use to protect the preprocess memory pool
   Threading::InitMutex(&g_preprocessMemoryPoolMutex);

   // Initialize the mutex we'll use to protect the MS1 RT aligner
   Threading::InitMutex(&g_ms1AlignerMutex);

   // Initialize the Comet version
   SetParam("# comet_version", comet_version, comet_version);
   _tp = new ThreadPool();

   // Wire up the error handler so that uncaught exceptions in thread pool
   // tasks are propagated to g_cometStatus for the main thread to detect.
   _tp->setErrorHandler([](const std::string& strErrorMsg) {
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      });
}

CometSearchManager::~CometSearchManager()
{
   // Destroy the mutex we used to protect g_pvQueryMutex.
   Threading::DestroyMutex(g_pvQueryMutex);

   // Destroy the mutex we used to protect g_pvDBIndex.
   Threading::DestroyMutex(g_pvDBIndexMutex);

   // Destroy the mutex we used to protect the preprocess memory pool
   Threading::DestroyMutex(g_preprocessMemoryPoolMutex);

   // Destroy the mutex we used to protect the MS1 RT aligner
   Threading::DestroyMutex(g_ms1AlignerMutex);

   // g_pvInputFiles/_mapStaticParams are containers OF POINTERS (vector<InputFileInfo*>,
   // map<string, CometParam*>) -- clear() destroys the pointers themselves, not what they
   // point to (unlike a container of by-value objects, where the comment this replaces
   // would have been correct). AddInputFiles()/SetParam() are the only places these
   // pointers are ever created (Comet.cpp's ParseCmdLine() new's the InputFileInfo but
   // never deletes it, handing ownership to whichever CometSearchManager it's added to;
   // CometWrapper's AddInputFiles() likewise hands over deep copies it makes purely for
   // this container -- it must NEVER pass the InputFileInfoWrapper-owned pointers
   // themselves, which their managed wrappers also delete), so freeing them here
   // doesn't risk a double-free.
   for (InputFileInfo* p : g_pvInputFiles)
      delete p;
   g_pvInputFiles.clear();

   for (auto& kv : _mapStaticParams)
      delete kv.second;
   _mapStaticParams.clear();

   if (_tp != NULL)
      delete _tp;
   _tp = NULL;
}

// Appends to g_staticParams.szMod[512], bounded by its remaining space. The chain of
// sprintf(szMod + strlen(szMod), ...) calls this replaces below had no such bound: with a
// fully-populated 15-variable-mod (some with multi-character szVarModChar) + several
// static-mod + long-enzyme-name config, the cumulative appended length can exceed 512 bytes,
// overflowing this fixed global buffer. Truncates rather than errors, matching szMod's
// existing role as a display/output string (sqt header), not search-correctness state.
static void AppendSzMod(const char* fmt, ...)
{
   size_t len = strlen(g_staticParams.szMod);
   if (len >= sizeof(g_staticParams.szMod) - 1)
      return;

   va_list args;
   va_start(args, fmt);
   vsnprintf(g_staticParams.szMod + len, sizeof(g_staticParams.szMod) - len, fmt, args);
   va_end(args);
}

// Shared by InitializeStaticParams() (FiStrategy::finalize()'s free-then-reinit path on a
// second FI_DB search in the same process) and CreateFragmentIndex() (the first-run path):
// both need this exact allocation. +1: ReadPrecursors() clamps its fill range to
// BIN(dPeptideMassHigh) inclusive, so the array needs a valid slot at that top index, not
// just 0..BIN(...)-1.
static bool AllocateIndexPrecursors()
{
   int iNumBins = BIN(g_staticParams.options.dPeptideMassHigh) + 1;

   g_bIndexPrecursors = (bool*)malloc(iNumBins * sizeof(bool));
   if (g_bIndexPrecursors == NULL)
   {
      printf("\n Error cannot allocate memory for g_bIndexPrecursors(%d)\n", iNumBins);
      return false;
   }

   for (int x = 0; x < iNumBins; ++x)
   {
      if (g_pvInputFiles.size() == 0 || g_staticParams.options.iFragIndexSkipReadPrecursors)
         g_bIndexPrecursors[x] = true;  // if RTS search, no input file to read precursors from so all precursors are valid
      else
         g_bIndexPrecursors[x] = false; // set all precursors as invalid; valid precursors will be determined in ReadPrecursors
   }

   return true;
}

bool CometSearchManager::InitializeStaticParams()
{
   int iIntData;
   double dDoubleData;
   string strData;
   IntRange intRangeData;
   DoubleRange doubleRangeData;

   if (staticParamsInitializationComplete)
   {
      // FiStrategy::finalize() frees g_bIndexPrecursors and nulls it out at the end of
      // every FI_DB search specifically so a subsequent search in the same process
      // rebuilds it -- but staticParamsInitializationComplete is intentionally never
      // reset (re-running the rest of this function on a second call risks double-
      // applying cumulative state such as static-mod residue-mass deltas), so the
      // one-time allocation block below never gets a second chance to run and the
      // second FI_DB search null-derefs on g_bIndexPrecursors. Re-run just that
      // allocation here, using whatever param values are already live in
      // g_staticParams (a second SetParam("peptide_mass_high", ...) between searches
      // is silently ignored either way, same as every other post-first-search param
      // change under this one-shot design).
      if (g_staticParams.iDbType == DbType::FI_DB && g_bIndexPrecursors == NULL)
      {
         if (!AllocateIndexPrecursors())
            return false;
      }

      return true;
   }

   if (GetParamValue("database_name", strData))
      strcpy(g_staticParams.databaseInfo.szDatabase, strData.c_str());

   if (GetParamValue("decoy_prefix", strData))
   {
      strcpy(g_staticParams.szDecoyPrefix, strData.c_str());
      g_staticParams.sDecoyPrefix = g_staticParams.szDecoyPrefix;
      CometMassSpecUtils::EscapeString(g_staticParams.sDecoyPrefix);
   }

   if (GetParamValue("spectral_library_name", strData))
      g_staticParams.speclibInfo.strSpecLibFile = strData;

   if (GetParamValue("spectral_library_ms_level", iIntData))
   {
      // range (1-3) is validated where the library is loaded, which fails with an error
      g_staticParams.options.iSpecLibMSLevel = iIntData;
   }

   if (GetParamValue("output_suffix", strData))
      strcpy(g_staticParams.szOutputSuffix, strData.c_str());

   if (GetParamValue("text_file_extension", strData))
   {
      if (strData.length() > 0)
         strcpy(g_staticParams.szTxtFileExt, strData.c_str());
   }

   if (GetParamValue("protein_modslist_file", strData))
      g_staticParams.variableModParameters.sProteinLModsListFile = strData;

   if (GetParamValue("peff_obo", strData))
      strcpy(g_staticParams.peffInfo.szPeffOBO, strData.c_str());

   if (GetParamValue("compoundmods_file", strData))
      g_staticParams.variableModParameters.sCompoundModsFile = strData;

   GetParamValue("peff_format", g_staticParams.peffInfo.iPeffSearch);

   GetParamValue("mass_offsets", g_staticParams.vectorMassOffsets);

   GetParamValue("precursor_NL_ions", g_staticParams.precursorNLIons);

   GetParamValue("old_mods_encoding", g_staticParams.iOldModsEncoding);

   GetParamValue("xcorr_processing_offset", g_staticParams.iXcorrProcessingOffset);

   GetParamValue("nucleotide_reading_frame", g_staticParams.options.iWhichReadingFrame);

   GetParamValue("mass_type_parent", g_staticParams.massUtility.bMonoMassesParent);

   GetParamValue("mass_type_fragment", g_staticParams.massUtility.bMonoMassesFragment);

   if (GetParamValue("explicit_deltacn", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bExplicitDeltaCn = false;
      else
         g_staticParams.options.bExplicitDeltaCn = true;
   }

   GetParamValue("num_threads", g_staticParams.options.iNumThreads);

   if (GetParamValue("clip_nterm_methionine", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bClipNtermMet = false;
      else
         g_staticParams.options.bClipNtermMet = true;
   }

   if (GetParamValue("clip_nterm_aa", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bClipNtermAA = false;
      else
         g_staticParams.options.bClipNtermAA = true;
   }

   GetParamValue("minimum_xcorr", g_staticParams.options.dMinimumXcorr);

   GetParamValue("theoretical_fragment_ions", g_staticParams.ionInformation.iTheoreticalFragmentIons);
   if ((g_staticParams.ionInformation.iTheoreticalFragmentIons < 0)
         || (g_staticParams.ionInformation.iTheoreticalFragmentIons > 1))
   {
      g_staticParams.ionInformation.iTheoreticalFragmentIons = 0;
   }

   GetParamValue("use_A_ions", g_staticParams.ionInformation.iIonVal[ION_SERIES_A]);

   GetParamValue("use_B_ions", g_staticParams.ionInformation.iIonVal[ION_SERIES_B]);

   GetParamValue("use_C_ions", g_staticParams.ionInformation.iIonVal[ION_SERIES_C]);

   GetParamValue("use_X_ions", g_staticParams.ionInformation.iIonVal[ION_SERIES_X]);

   GetParamValue("use_Y_ions", g_staticParams.ionInformation.iIonVal[ION_SERIES_Y]);

   GetParamValue("use_Z_ions", g_staticParams.ionInformation.iIonVal[ION_SERIES_Z]);

   GetParamValue("use_Z1_ions", g_staticParams.ionInformation.iIonVal[ION_SERIES_Z1]);

   if (GetParamValue("use_NL_ions", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.ionInformation.bUseWaterAmmoniaLoss = false;
      else
         g_staticParams.ionInformation.bUseWaterAmmoniaLoss = true;
   }

   GetParamValue("variable_mod01", g_staticParams.variableModParameters.varModList[VMOD_1_INDEX]);
   GetParamValue("variable_mod02", g_staticParams.variableModParameters.varModList[VMOD_2_INDEX]);
   GetParamValue("variable_mod03", g_staticParams.variableModParameters.varModList[VMOD_3_INDEX]);
   GetParamValue("variable_mod04", g_staticParams.variableModParameters.varModList[VMOD_4_INDEX]);
   GetParamValue("variable_mod05", g_staticParams.variableModParameters.varModList[VMOD_5_INDEX]);
   GetParamValue("variable_mod06", g_staticParams.variableModParameters.varModList[VMOD_6_INDEX]);
   GetParamValue("variable_mod07", g_staticParams.variableModParameters.varModList[VMOD_7_INDEX]);
   GetParamValue("variable_mod08", g_staticParams.variableModParameters.varModList[VMOD_8_INDEX]);
   GetParamValue("variable_mod09", g_staticParams.variableModParameters.varModList[VMOD_9_INDEX]);
   GetParamValue("variable_mod10", g_staticParams.variableModParameters.varModList[VMOD_10_INDEX]);
   GetParamValue("variable_mod11", g_staticParams.variableModParameters.varModList[VMOD_11_INDEX]);
   GetParamValue("variable_mod12", g_staticParams.variableModParameters.varModList[VMOD_12_INDEX]);
   GetParamValue("variable_mod13", g_staticParams.variableModParameters.varModList[VMOD_13_INDEX]);
   GetParamValue("variable_mod14", g_staticParams.variableModParameters.varModList[VMOD_14_INDEX]);
   GetParamValue("variable_mod15", g_staticParams.variableModParameters.varModList[VMOD_15_INDEX]);

   if (GetParamValue("max_variable_mods_in_peptide", iIntData))
   {
      if (iIntData >= 0)
         g_staticParams.variableModParameters.iMaxVarModPerPeptide = iIntData;
   }

   // Note that g_staticParams.variableModParameters.iRequireVarMod could also
   // be set by each mod's iRequireThisMod later on in this function.  The 0th bit
   // is used to require any varmod; each ith bit will require that ith varmod.
   if (GetParamValue("require_variable_mod", iIntData))
   {
      if (iIntData > 0)
         g_staticParams.variableModParameters.iRequireVarMod |= 1UL << 0;
      else
         g_staticParams.variableModParameters.iRequireVarMod = 0;
   }

   GetParamValue("fragment_bin_tol", g_staticParams.tolerances.dFragmentBinSize);

   GetParamValue("fragment_bin_offset", g_staticParams.tolerances.dFragmentBinStartOffset);

   GetParamValue("ms1_bin_tol", g_staticParams.tolerances.dMS1BinSize);

   GetParamValue("ms1_bin_offset", g_staticParams.tolerances.dMS1BinStartOffset);

   if (GetParamValue("ms1_mass_range", doubleRangeData))
   {
      if ((doubleRangeData.dEnd >= doubleRangeData.dStart) && (doubleRangeData.dStart >= 0.0))
      {
         g_staticParams.options.dMS1MinMass = doubleRangeData.dStart;
         g_staticParams.options.dMS1MaxMass = doubleRangeData.dEnd;
      }
   }

   // this parameter superseded by _upper/_lower; will still apply if the other params are missing
   GetParamValue("peptide_mass_tolerance", g_staticParams.tolerances.dInputTolerancePlus);
   g_staticParams.tolerances.dInputToleranceMinus = -1.0 * g_staticParams.tolerances.dInputTolerancePlus;

   if (GetParamValue("peptide_mass_tolerance_upper", g_staticParams.tolerances.dInputToleranceMinus))
      g_staticParams.tolerances.dInputToleranceMinus *= -1.0;

   if (GetParamValue("peptide_mass_tolerance_lower", g_staticParams.tolerances.dInputTolerancePlus))
      g_staticParams.tolerances.dInputTolerancePlus *= -1.0;

   GetParamValue("precursor_tolerance_type", g_staticParams.tolerances.iMassToleranceType);
   if ((g_staticParams.tolerances.iMassToleranceType < 0) || (g_staticParams.tolerances.iMassToleranceType > 1))
   {
      g_staticParams.tolerances.iMassToleranceType = 0;
   }

   GetParamValue("peptide_mass_units", g_staticParams.tolerances.iMassToleranceUnits);
   if ((g_staticParams.tolerances.iMassToleranceUnits < 0) || (g_staticParams.tolerances.iMassToleranceUnits > 2))
   {
      g_staticParams.tolerances.iMassToleranceUnits = 0;  // 0=amu, 1=mmu, 2=ppm
   }

   GetParamValue("isotope_error", g_staticParams.tolerances.iIsotopeError);
   if ((g_staticParams.tolerances.iIsotopeError < 0) || (g_staticParams.tolerances.iIsotopeError > 7))
   {
      g_staticParams.tolerances.iIsotopeError = 0;
   }

   GetParamValue("num_output_lines", g_staticParams.options.iNumPeptideOutputLines);

   GetParamValue("num_results", g_staticParams.options.iNumStored);

   GetParamValue("max_duplicate_proteins", g_staticParams.options.iMaxDuplicateProteins);

   GetParamValue("remove_precursor_peak", g_staticParams.options.iRemovePrecursor);

   GetParamValue("remove_precursor_tolerance", g_staticParams.options.dRemovePrecursorTol);

   if (GetParamValue("clear_mz_range", doubleRangeData))
   {
      if ((doubleRangeData.dEnd >= doubleRangeData.dStart) && (doubleRangeData.dStart >= 0.0))
      {
         g_staticParams.options.clearMzRange.dStart = doubleRangeData.dStart;
         g_staticParams.options.clearMzRange.dEnd = doubleRangeData.dEnd;
      }
   }

   if (GetParamValue("print_expect_score", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bPrintExpectScore = false;
      else
         g_staticParams.options.bPrintExpectScore = true;
   }

   GetParamValue("print_ascorepro_score", g_staticParams.options.iPrintAScoreProScore);

   if (GetParamValue("export_additional_pepxml_scores", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bExportAdditionalScoresPepXML = false;
      else
         g_staticParams.options.bExportAdditionalScoresPepXML = true;
   }

   if (GetParamValue("resolve_fullpaths", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bResolveFullPaths = false;
      else
         g_staticParams.options.bResolveFullPaths = true;
   }

   if (GetParamValue("output_sqtstream", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bOutputSqtStream = false;
      else
         g_staticParams.options.bOutputSqtStream = true;
   }

   if (GetParamValue("output_sqtfile", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bOutputSqtFile = false;
      else
         g_staticParams.options.bOutputSqtFile = true;
   }

   if (GetParamValue("output_txtfile", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bOutputTxtFile = false;
      else
         g_staticParams.options.bOutputTxtFile = true;
   }

   if (GetParamValue("output_pepxmlfile", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bOutputPepXMLFile = false;
      else
         g_staticParams.options.bOutputPepXMLFile = true;
   }

   GetParamValue("output_mzidentmlfile", g_staticParams.options.iOutputMzIdentMLFile);

   if (GetParamValue("output_percolatorfile", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bOutputPercolatorFile = false;
      else
         g_staticParams.options.bOutputPercolatorFile = true;
   }

   if (GetParamValue("mango_search", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bMango = false;
      else
         g_staticParams.options.bMango = true;
   }

   if (GetParamValue("scale_fragmentNL", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bScaleFragmentNL = false;
      else
         g_staticParams.options.bScaleFragmentNL = true;
   }

   if (GetParamValue("create_fragment_index", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bCreateFragmentIndex = false;
      else
         g_staticParams.options.bCreateFragmentIndex = true;
   }

   if (GetParamValue("create_peptide_index", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bCreatePeptideIndex = false;
      else
         g_staticParams.options.bCreatePeptideIndex = true;
   }

   // docs/20260730_PI_reduction.md Phase 0: which search mode (PI_DB or FI_DB) to run
   // against an existing unified .idx file. 0=PI_DB, 1=FI_DB; unset (-1) defaults to FI_DB
   // at the point of use, matching the pre-unification default for a plain ".idx specified
   // but ambiguous" case. RTS sets this via the corresponding RealtimeSearch.exe CLI
   // argument, since it never loads comet.params.
   if (GetParamValue("index_search_type", iIntData))
   {
      // -1 = not set (what comet -q writes): the default, a fragment ion index for an
      // auto-build and never a warning. 0/1 express intent.
      if (iIntData != -1 && iIntData != 0 && iIntData != 1)
      {
         char szMsg[256];
         snprintf(szMsg, sizeof(szMsg), " Warning - index_search_type = %d is not -1, 0 or 1; using the default (-1, not set).\n", iIntData);
         logout(szMsg);
         iIntData = -1;
      }
      g_staticParams.options.iIndexSearchType = iIntData;
   }

   GetParamValue("max_iterations", g_staticParams.options.lMaxIterations);

   GetParamValue("max_index_runtime", g_staticParams.options.iMaxIndexRunTime);

   if (GetParamValue("peff_verbose_output", iIntData))
   {
      if (iIntData == 0)
         g_staticParams.options.bVerboseOutput = false;
      else
         g_staticParams.options.bVerboseOutput = true;
   }

   GetParamValue("add_Cterm_peptide", g_staticParams.staticModifications.dAddCterminusPeptide);

   GetParamValue("add_Nterm_peptide", g_staticParams.staticModifications.dAddNterminusPeptide);

   GetParamValue("add_Cterm_protein", g_staticParams.staticModifications.dAddCterminusProtein);

   GetParamValue("add_Nterm_protein", g_staticParams.staticModifications.dAddNterminusProtein);

   if (GetParamValue("add_G_glycine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'G'] = dDoubleData;

   if (GetParamValue("add_A_alanine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'A'] = dDoubleData;

   if (GetParamValue("add_S_serine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'S'] = dDoubleData;

   if (GetParamValue("add_P_proline", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'P'] = dDoubleData;

   if (GetParamValue("add_V_valine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'V'] = dDoubleData;

   if (GetParamValue("add_T_threonine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'T'] = dDoubleData;

   if (GetParamValue("add_C_cysteine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'C'] = dDoubleData;

   if (GetParamValue("add_L_leucine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'L'] = dDoubleData;

   if (GetParamValue("add_I_isoleucine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'I'] = dDoubleData;

   if (GetParamValue("add_N_asparagine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'N'] = dDoubleData;

   if (GetParamValue("add_O_pyrrolysine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'O'] = dDoubleData;

   if (GetParamValue("add_D_aspartic_acid", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'D'] = dDoubleData;

   if (GetParamValue("add_Q_glutamine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'Q'] = dDoubleData;

   if (GetParamValue("add_K_lysine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'K'] = dDoubleData;

   if (GetParamValue("add_E_glutamic_acid", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'E'] = dDoubleData;

   if (GetParamValue("add_M_methionine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'M'] = dDoubleData;

   if (GetParamValue("add_H_histidine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'H'] = dDoubleData;

   if (GetParamValue("add_F_phenylalanine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'F'] = dDoubleData;

   if (GetParamValue("add_R_arginine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'R'] = dDoubleData;

   if (GetParamValue("add_Y_tyrosine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'Y'] = dDoubleData;

   if (GetParamValue("add_W_tryptophan", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'W'] = dDoubleData;

   if (GetParamValue("add_B_user_amino_acid", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'B'] = dDoubleData;

   if (GetParamValue("add_J_user_amino_acid", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'J'] = dDoubleData;

   if (GetParamValue("add_U_selenocysteine", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'U'] = dDoubleData;

   if (GetParamValue("add_X_user_amino_acid", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'X'] = dDoubleData;

   if (GetParamValue("add_Z_user_amino_acid", dDoubleData))
      g_staticParams.staticModifications.pdStaticMods[(int)'Z'] = dDoubleData;

   if (GetParamValue("set_G_glycine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'G'] = dDoubleData;
   }

   if (GetParamValue("set_A_alanine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'A'] = dDoubleData;
   }

   if (GetParamValue("set_S_serine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'S'] = dDoubleData;
   }

   if (GetParamValue("set_P_proline", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'P'] = dDoubleData;
   }

   if (GetParamValue("set_V_valine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'V'] = dDoubleData;
   }

   if (GetParamValue("set_T_threonine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'T'] = dDoubleData;
   }

   if (GetParamValue("set_C_cysteine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'C'] = dDoubleData;
   }

   if (GetParamValue("set_L_leucine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'L'] = dDoubleData;
   }

   if (GetParamValue("set_I_isoleucine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'I'] = dDoubleData;
   }

   if (GetParamValue("set_N_asparagine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'N'] = dDoubleData;
   }

   if (GetParamValue("set_O_pyrrolysine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'O'] = dDoubleData;
   }

   if (GetParamValue("set_D_aspartic_acid", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'D'] = dDoubleData;
   }

   if (GetParamValue("set_Q_glutamine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'Q'] = dDoubleData;
   }

   if (GetParamValue("set_K_lysine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'K'] = dDoubleData;
   }

   if (GetParamValue("set_E_glutamic_acid", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'E'] = dDoubleData;
   }

   if (GetParamValue("set_M_methionine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'M'] = dDoubleData;
   }

   if (GetParamValue("set_H_histidine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'H'] = dDoubleData;
   }

   if (GetParamValue("set_F_phenylalanine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'F'] = dDoubleData;
   }

   if (GetParamValue("set_R_arginine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'R'] = dDoubleData;
   }

   if (GetParamValue("set_Y_tyrosine", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'Y'] = dDoubleData;
   }

   if (GetParamValue("set_W_tryptophan", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'W'] = dDoubleData;
   }

   if (GetParamValue("set_B_user_amino_acid", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'B'] = dDoubleData;
   }

   if (GetParamValue("set_J_user_amino_acid", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'J'] = dDoubleData;
   }

   if (GetParamValue("set_U_user_amino_acid", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'U'] = dDoubleData;
   }

   if (GetParamValue("set_X_user_amino_acid", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'X'] = dDoubleData;
   }

   if (GetParamValue("set_Z_user_amino_acid", dDoubleData))
   {
      if (dDoubleData != 0.0)
         g_staticParams.massUtility.pdAAMassUser[(int)'Z'] = dDoubleData;
   }

   if (GetParamValue("fragindex_min_fragmentmass", dDoubleData))
   {
      if (dDoubleData >= FRAGINDEX_MIN_MASS && dDoubleData <= FRAGINDEX_MAX_MASS)
         g_staticParams.options.dFragIndexMinMass = dDoubleData;
   }
   if (GetParamValue("fragindex_max_fragmentmass", dDoubleData))
   {
      if (dDoubleData >= FRAGINDEX_MIN_MASS && dDoubleData <= FRAGINDEX_MAX_MASS)
         g_staticParams.options.dFragIndexMaxMass = dDoubleData;
   }
   GetParamValue("fragindex_num_spectrumpeaks", g_staticParams.options.iFragIndexNumSpectrumPeaks);
   GetParamValue("fragindex_min_ions_score", g_staticParams.options.iFragIndexMinIonsScore);
   GetParamValue("fragindex_min_ions_report", g_staticParams.options.iFragIndexMinIonsReport);
   // (The warning for a report floor below the score floor is issued once the database type is
   // known, further down: it is meaningless for FASTA_DB and PI_DB searches.)
   GetParamValue("fragindex_histogram_fill", g_staticParams.options.iFragIndexHistogramFill);
   if (g_staticParams.options.iFragIndexHistogramFill < 0)
      g_staticParams.options.iFragIndexHistogramFill = 0;
   if (g_staticParams.options.iFragIndexHistogramFill > FRAGINDEX_MAX_NUMSCORED)
      g_staticParams.options.iFragIndexHistogramFill = FRAGINDEX_MAX_NUMSCORED;

   // RTS chimeric search knob (docs/20261105_RTSchimeric.md sections 4.5-4.6), clamped to 0..3
   // (2026-11-08): the number of 13C isotope peaks of each observed fragment peak the removal also
   // clears (2, the default, is what the removal validation found matters; a fragment's +4 and
   // beyond are negligible). It is a loop bound in AddChimericBinsAround(): INT_MAX looped ~2
   // billion times per observed peak (bad_alloc on Linux, hours on Windows, an int overflow in the
   // isotope m/z). The removal flank has no knob: it follows theoretical_fragment_ions (see
   // SearchSingleSpectrumCore(); a chimeric_remove_flank_bins knob existed until 2026-11-08).
   GetParamValue("chimeric_remove_isotopes", g_staticParams.options.iChimericRemoveIsotopes);
   {
      const int iIsotopesIn = g_staticParams.options.iChimericRemoveIsotopes;
      if (iIsotopesIn < 0)
         g_staticParams.options.iChimericRemoveIsotopes = 0;
      else if (iIsotopesIn > 3)
         g_staticParams.options.iChimericRemoveIsotopes = 3;

      if (g_staticParams.options.iChimericRemoveIsotopes != iIsotopesIn)
      {
         char szMsg[256];
         snprintf(szMsg, sizeof(szMsg), " Warning - chimeric_remove_isotopes = %d is outside 0..3; using %d.\n",
               iIsotopesIn, g_staticParams.options.iChimericRemoveIsotopes);
         // stdout carries the SQT stream when output_sqtstream is on: warn on stderr then
         if (g_staticParams.options.bOutputSqtStream)
            logerr(szMsg);
         else
            logout(szMsg);
      }
   }
   GetParamValue("fragindex_skipreadprecursors", g_staticParams.options.iFragIndexSkipReadPrecursors);

   GetParamValue("num_enzyme_termini", g_staticParams.options.iEnzymeTermini);
   if ((g_staticParams.options.iEnzymeTermini != 1)
         && (g_staticParams.options.iEnzymeTermini != 8)
         && (g_staticParams.options.iEnzymeTermini != 9))
   {
      g_staticParams.options.iEnzymeTermini = 2;
   }

   if (GetParamValue("scan_range", intRangeData))
   {
      if ((intRangeData.iEnd >= intRangeData.iStart) && (intRangeData.iStart > 0))
      {
         g_staticParams.options.scanRange.iStart = intRangeData.iStart;
         g_staticParams.options.scanRange.iEnd = intRangeData.iEnd;
      }
   }

   if (GetParamValue("peptide_length_range", intRangeData))
   {
      if ((intRangeData.iEnd >= intRangeData.iStart) && (intRangeData.iStart > 0))
      {
         g_staticParams.options.peptideLengthRange.iStart = intRangeData.iStart;
         g_staticParams.options.peptideLengthRange.iEnd = intRangeData.iEnd;

         if (g_staticParams.options.peptideLengthRange.iStart < MIN_PEPTIDE_LEN)
            g_staticParams.options.peptideLengthRange.iStart = MIN_PEPTIDE_LEN;

         if (g_staticParams.options.peptideLengthRange.iEnd >= MAX_PEPTIDE_LEN)
            g_staticParams.options.peptideLengthRange.iEnd = MAX_PEPTIDE_LEN - 1;
      }
   }

   if (GetParamValue("spectrum_batch_size", iIntData))
   {
      if (iIntData >= 0)
         g_staticParams.options.iSpectrumBatchSize = iIntData;
   }

   if (GetParamValue("minimum_peaks", iIntData))
   {
      if (iIntData >= 0)
         g_staticParams.options.iMinPeaks = iIntData;
   }

   GetParamValue("override_charge", g_staticParams.options.iOverrideCharge);

   if (GetParamValue("correct_mass", iIntData))
   {
      if (iIntData > 0)
         g_staticParams.options.bCorrectMass = iIntData;
   }

   if (GetParamValue("equal_I_and_L", iIntData))
   {
      g_staticParams.options.bTreatSameIL = iIntData;
   }

   if (GetParamValue("max_index_runtime", iIntData))
   {
      g_staticParams.options.iMaxIndexRunTime = iIntData;
   }

   if (GetParamValue("precursor_charge", intRangeData))
   {
      if ((intRangeData.iStart > 0) && (intRangeData.iEnd >= intRangeData.iStart))
      {
         g_staticParams.options.iStartCharge = intRangeData.iStart;
         g_staticParams.options.iEndCharge = intRangeData.iEnd;
      }
   }

   if (GetParamValue("max_fragment_charge", iIntData))
   {
      if (iIntData > MAX_FRAGMENT_CHARGE)
         iIntData = MAX_FRAGMENT_CHARGE;

      if (iIntData > 0)
         g_staticParams.options.iMaxFragmentCharge = iIntData;

      // else will go to default value (3)
   }

   if (GetParamValue("min_precursor_charge", iIntData))
   {
      if (iIntData < 1)
         iIntData = 1;
      else if (iIntData > MAX_PRECURSOR_CHARGE)
         iIntData = MAX_PRECURSOR_CHARGE;

      g_staticParams.options.iMinPrecursorCharge = iIntData;
   }

   if (GetParamValue("max_precursor_charge", iIntData))
   {
      if (iIntData > MAX_PRECURSOR_CHARGE)
         iIntData = MAX_PRECURSOR_CHARGE;

      if (iIntData > 0)
         g_staticParams.options.iMaxPrecursorCharge = iIntData;
   }

   if (GetParamValue("digest_mass_range", doubleRangeData))
   {
      if ((doubleRangeData.dEnd >= doubleRangeData.dStart) && (doubleRangeData.dStart >= 0.0))
      {
         g_staticParams.options.dPeptideMassLow = doubleRangeData.dStart;
         g_staticParams.options.dPeptideMassHigh = doubleRangeData.dEnd;
      }
   }

   if (GetParamValue("ms_level", iIntData))  // default 2, only supports 2 or 3
   {
      if (iIntData == 3)
         g_staticParams.options.iMSLevel = 3;
   }

   if (GetParamValue("activation_method", strData))
      strcpy(g_staticParams.options.szActivationMethod, strData.c_str());

   if (GetParamValue("pinfile_protein_delimiter", strData))
   {
      if (strData.length() > 0)
         g_staticParams.options.sPinProteinDelimiter = strData;
   }

   GetParamValue("minimum_intensity", g_staticParams.options.dMinIntensity);
   if (g_staticParams.options.dMinIntensity < 0.0)
      g_staticParams.options.dMinIntensity = 0.0;

   GetParamValue("percentage_base_peak", g_staticParams.options.dMinPercentageIntensity);
   if (g_staticParams.options.dMinPercentageIntensity < 0.0)
      g_staticParams.options.dMinPercentageIntensity = 0.0;

   GetParamValue("decoy_search", g_staticParams.options.iDecoySearch);
   if ((g_staticParams.options.iDecoySearch < 0) || (g_staticParams.options.iDecoySearch > 2))
      g_staticParams.options.iDecoySearch = 0;

   // Set dInverseBinWidth to its inverse in order to use a multiply instead of divide in BIN macro.
   // Safe to divide by dFragmentBinSize because of check earlier where minimum value is 0.01.
   g_staticParams.dInverseBinWidth = 1.0 /g_staticParams.tolerances.dFragmentBinSize;
   g_staticParams.dOneMinusBinOffset = 1.0 - g_staticParams.tolerances.dFragmentBinStartOffset;

   // Set masses to either average or monoisotopic.
   CometMassSpecUtils::AssignMass(g_staticParams.massUtility.pdAAMassParent,
                                  g_staticParams.massUtility.bMonoMassesParent,
                                  &g_staticParams.massUtility.dOH2parent);

   CometMassSpecUtils::AssignMass(g_staticParams.massUtility.pdAAMassFragment,
                                  g_staticParams.massUtility.bMonoMassesFragment,
                                  &g_staticParams.massUtility.dOH2fragment);

   g_staticParams.massUtility.dCO = g_staticParams.massUtility.pdAAMassFragment[(int)'c']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'o'];

   g_staticParams.massUtility.dH2O = g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'o'];

   g_staticParams.massUtility.dNH3 = g_staticParams.massUtility.pdAAMassFragment[(int)'n']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h'];

   g_staticParams.massUtility.dNH2 = g_staticParams.massUtility.pdAAMassFragment[(int)'n']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h'];

   g_staticParams.massUtility.dCOminusH2 = g_staticParams.massUtility.dCO
            - g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            - g_staticParams.massUtility.pdAAMassFragment[(int)'h'];

   g_staticParams.sHostName = GetHostName();

   // If # threads not specified, poll system to get # threads to launch.
   if (g_staticParams.options.iNumThreads <= 0)
   {
      int iNumCPUCores;
#ifdef _WIN32
      SYSTEM_INFO sysinfo;
      GetSystemInfo( &sysinfo );
      iNumCPUCores = sysinfo.dwNumberOfProcessors;

      // if user specifies a negative # threads, subtract this from # cores
      if (g_staticParams.options.iNumThreads < 0 && iNumCPUCores + g_staticParams.options.iNumThreads > 0)
         g_staticParams.options.iNumThreads = iNumCPUCores + g_staticParams.options.iNumThreads;
      else
         g_staticParams.options.iNumThreads = iNumCPUCores;
#else
      iNumCPUCores = sysconf( _SC_NPROCESSORS_ONLN );

      if (g_staticParams.options.iNumThreads < 0 && iNumCPUCores + g_staticParams.options.iNumThreads > 0)
         g_staticParams.options.iNumThreads = iNumCPUCores + g_staticParams.options.iNumThreads;
      else
         g_staticParams.options.iNumThreads = iNumCPUCores;

      // if set, use the environment variable NSLOTS which is defined in the qsub command
      const char * nSlots = ::getenv("NSLOTS");
      if (nSlots != NULL)
      {
         int detectedThreads = atoi(nSlots);
         if (detectedThreads > 0)
            g_staticParams.options.iNumThreads = detectedThreads;
      }
#endif

      if (g_staticParams.options.iNumThreads > MAX_THREADS)
      {
         g_staticParams.options.iNumThreads = MAX_THREADS;
         string strOut = " Setting number of threads to " + std::to_string(MAX_THREADS);
         logout(strOut);
      }
   }

   // Set masses to either average or monoisotopic.
   CometMassSpecUtils::AssignMass(g_staticParams.massUtility.pdAAMassParent,
                                  g_staticParams.massUtility.bMonoMassesParent,
                                  &g_staticParams.massUtility.dOH2parent);

   CometMassSpecUtils::AssignMass(g_staticParams.massUtility.pdAAMassFragment,
                                  g_staticParams.massUtility.bMonoMassesFragment,
                                  &g_staticParams.massUtility.dOH2fragment);

   // Now that amino acid masses are assigned, see if they are possibly overriden by
   // the user define amino acid masses
   for (int x = 65 ; x <= 90; ++x)
   {
      if (g_staticParams.massUtility.pdAAMassUser[x] > 0.0)
      {
         g_staticParams.massUtility.pdAAMassParent[x] = g_staticParams.massUtility.pdAAMassUser[x];
         g_staticParams.massUtility.pdAAMassFragment[x] = g_staticParams.massUtility.pdAAMassUser[x];
      }
   }

   g_staticParams.massUtility.dCO = g_staticParams.massUtility.pdAAMassFragment[(int)'c']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'o'];

   g_staticParams.massUtility.dH2O = g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'o'];

   g_staticParams.massUtility.dNH3 = g_staticParams.massUtility.pdAAMassFragment[(int)'n']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h'];

   g_staticParams.massUtility.dNH2 = g_staticParams.massUtility.pdAAMassFragment[(int)'n']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            + g_staticParams.massUtility.pdAAMassFragment[(int)'h'];

   g_staticParams.massUtility.dCOminusH2 = g_staticParams.massUtility.dCO
            - g_staticParams.massUtility.pdAAMassFragment[(int)'h']
            - g_staticParams.massUtility.pdAAMassFragment[(int)'h'];

   GetParamValue("[COMET_ENZYME_INFO]", g_staticParams.enzymeInformation);

   if (!strncmp(g_staticParams.enzymeInformation.szSearchEnzymeBreakAA, "-", 1)
         && !strncmp(g_staticParams.enzymeInformation.szSearchEnzymeNoBreakAA, "-", 1))
   {
      g_staticParams.enzymeInformation.bNoEnzymeSelected = 1;
   }
   else
   {
      g_staticParams.enzymeInformation.bNoEnzymeSelected = 0;
   }

   if (!strncmp(g_staticParams.enzymeInformation.szSearchEnzyme2BreakAA, "-", 1)
         && !strncmp(g_staticParams.enzymeInformation.szSearchEnzyme2NoBreakAA, "-", 1))
   {
      g_staticParams.enzymeInformation.bNoEnzyme2Selected = 1;
   }
   else
   {
      g_staticParams.enzymeInformation.bNoEnzyme2Selected = 0;
   }

   GetParamValue("allowed_missed_cleavage", g_staticParams.enzymeInformation.iAllowedMissedCleavage);
   if (g_staticParams.enzymeInformation.iAllowedMissedCleavage < 0)
      g_staticParams.enzymeInformation.iAllowedMissedCleavage = 0;

   // Load ion series to consider, useA, useB, useY are for neutral losses.
   g_staticParams.ionInformation.iNumIonSeriesUsed = 0;
   for (int i=0; i<NUM_ION_SERIES; ++i)
   {
      if (g_staticParams.ionInformation.iIonVal[i] > 0)
         g_staticParams.ionInformation.piSelectedIonSeries[g_staticParams.ionInformation.iNumIonSeriesUsed++] = i;
   }

   // Variable mod search for AAs listed in szVarModChar.
   g_staticParams.szMod[0] = '\0';
   g_staticParams.variableModParameters.bVarModSearch = false;
   g_staticParams.variableModParameters.bVarTermModSearch = false;
   g_staticParams.variableModParameters.bBinaryModSearch = false;
   g_staticParams.variableModParameters.bUseFragmentNeutralLoss = false;
   g_staticParams.variableModParameters.bVarProteinNTermMod = false;
   g_staticParams.variableModParameters.bVarProteinCTermMod = false;
   g_staticParams.variableModParameters.bVarModProteinFilter = false;
   g_staticParams.variableModParameters.bRareVarModPresent = false;

   if (g_staticParams.peffInfo.iPeffSearch)
      g_staticParams.variableModParameters.bVarModSearch = true;

   for (int i=0; i<VMODS; ++i)
   {
      // Crux has been using "null" as its default modification character string which
      // sadly didn't behave as they might have thought. To address that, this will
      // zero out the modification mass if "null" is the amino acid string.
      if (!strcmp(g_staticParams.variableModParameters.varModList[i].szVarModChar, "null"))
         g_staticParams.variableModParameters.varModList[i].dVarModMass = 0.0;

      if (!isEqual(g_staticParams.variableModParameters.varModList[i].dVarModMass, 0.0)
            && (g_staticParams.variableModParameters.varModList[i].szVarModChar[0]!='-'))
      {
         if (g_staticParams.variableModParameters.varModList[i].iMaxNumVarModAAPerMod > g_staticParams.variableModParameters.iMaxVarModPerPeptide)
            g_staticParams.variableModParameters.varModList[i].iMaxNumVarModAAPerMod = g_staticParams.variableModParameters.iMaxVarModPerPeptide;

         if (g_staticParams.options.bCreateFragmentIndex)
         {  // limit any user specified modification limits to the max supported by fragment ion indexing
            if (g_staticParams.variableModParameters.varModList[i].iMaxNumVarModAAPerMod > FRAGINDEX_MAX_MODS_PER_MOD)
               g_staticParams.variableModParameters.varModList[i].iMaxNumVarModAAPerMod = FRAGINDEX_MAX_MODS_PER_MOD;
         }
      }
   }

   // variable_modNN fields 5 (term_distance) and 6 (which_term) restrict where a mod may go
   // (CometData.h VarMods).  The one idiom with an exact terminal-code equivalent -- 'n' with
   // distance 0 from the protein N-terminus, or 'c' with distance 0 from the protein
   // C-terminus -- is rewritten to '^' / '$' here: identical on the plain-FASTA path, and on
   // the FI/PI path the terminal-code form is what the permuter places exactly.  A slot that
   // is only that terminal code then has nothing left to restrict and gets the default
   // fields back; a slot that also lists residues keeps them, since they restrict the
   // residues too.  Other restrictions are left in place for the search paths to apply.
   for (int i=0; i<VMODS; ++i)
   {
      VarMods& vm = g_staticParams.variableModParameters.varModList[i];

      if (isEqual(vm.dVarModMass, 0.0) || vm.szVarModChar[0] == '-' || vm.szVarModChar[0] == '\0')
      {
         vm.iVarModTermDistance = -1;
         vm.iWhichTerm = 0;
         continue;
      }

      // Reject values no search path defines: term_distance below -2, or a distance rule
      // (term_distance >= 0) naming a terminus other than 0-3. Accepting them silently
      // gave different results on FASTA, FI/PI and AScorePro.
      if (vm.iVarModTermDistance < -2 || (vm.iVarModTermDistance >= 0 && (vm.iWhichTerm < 0 || vm.iWhichTerm > 3)))
      {
         char szErr[256];
         snprintf(szErr, sizeof(szErr), " Error - variable_mod%02d (%s): invalid term_distance/which_term \"%d %d\";"
               " term_distance must be -2, -1 or >= 0, and which_term 0-3 (0 = protein N,"
               " 1 = protein C, 2 = peptide N, 3 = peptide C).\n",
               i + 1, vm.szVarModChar, vm.iVarModTermDistance, vm.iWhichTerm);
         string strErrorMsg = szErr;
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }

      if (vm.iVarModTermDistance == 0 && (vm.iWhichTerm == 0 || vm.iWhichTerm == 1))
      {
         const char cFrom = (vm.iWhichTerm == 0) ? 'n' : 'c';
         const char cTo   = (vm.iWhichTerm == 0) ? '^' : '$';
         bool bOtherChars = false;   // residues, or the other terminus' code, still use the fields

         for (char* p = vm.szVarModChar; *p; ++p)
         {
            if (*p == cFrom)
               *p = cTo;
            else if (*p != cTo)
               bOtherChars = true;
         }

         if (!bOtherChars)
         {
            vm.iVarModTermDistance = -1;
            vm.iWhichTerm = 0;
         }
      }
   }


   // reduce variable modifications if entries are the same
   for (int i=0; i<VMODS; ++i)
   {
      if (!isEqual(g_staticParams.variableModParameters.varModList[i].dVarModMass, 0.0))
      {
         g_staticParams.variableModParameters.bRareVarModPresent = true;
      }

      if (!isEqual(g_staticParams.variableModParameters.varModList[i].dVarModMass, 0.0)
            && (g_staticParams.variableModParameters.varModList[i].szVarModChar[0]!='-'))
      {
         for (int ii=i+1; ii<VMODS; ++ii)
         {
            if (!isEqual(g_staticParams.variableModParameters.varModList[ii].dVarModMass, 0.0)
                  && (g_staticParams.variableModParameters.varModList[ii].szVarModChar[0]!='-'))
            {
               // Merge the modifications (for better performance) if everything else is equal.
               // There are cases where the mods should be merged even if the neutral loss value is 0.0
               // in one entry and non-zero in another but it depends on the list of residues. I'll
               // ignore that case is this will cover 99% of the utility.
               if (     (g_staticParams.variableModParameters.varModList[i].dVarModMass== g_staticParams.variableModParameters.varModList[ii].dVarModMass)
                     && (g_staticParams.variableModParameters.varModList[i].dNeutralLoss == g_staticParams.variableModParameters.varModList[ii].dNeutralLoss)
                     && (g_staticParams.variableModParameters.varModList[i].dNeutralLoss2 == g_staticParams.variableModParameters.varModList[ii].dNeutralLoss2)
                     && (g_staticParams.variableModParameters.varModList[i].iBinaryMod == g_staticParams.variableModParameters.varModList[ii].iBinaryMod)
                     && (g_staticParams.variableModParameters.varModList[i].iMaxNumVarModAAPerMod == g_staticParams.variableModParameters.varModList[ii].iMaxNumVarModAAPerMod)
                     && (g_staticParams.variableModParameters.varModList[i].iMinNumVarModAAPerMod == g_staticParams.variableModParameters.varModList[ii].iMinNumVarModAAPerMod)
                     && (g_staticParams.variableModParameters.varModList[i].iRequireThisMod == g_staticParams.variableModParameters.varModList[ii].iRequireThisMod)
                     && (g_staticParams.variableModParameters.varModList[i].iVarModTermDistance == g_staticParams.variableModParameters.varModList[ii].iVarModTermDistance)
                     && (g_staticParams.variableModParameters.varModList[i].iWhichTerm == g_staticParams.variableModParameters.varModList[ii].iWhichTerm)
                     &&  g_staticParams.variableModParameters.varModList[i].iRequireThisMod != -1)
               {
                  // everything the same merge the modifications
                  strcat(g_staticParams.variableModParameters.varModList[i].szVarModChar, g_staticParams.variableModParameters.varModList[ii].szVarModChar);
                  sprintf(g_staticParams.variableModParameters.varModList[ii].szVarModChar, "-");
                  g_staticParams.variableModParameters.varModList[ii].dVarModMass = 0.0;
               }
            }
         }

         // quick check  to make sure a residue isn't repeated in szVarModChar
         if (strlen(g_staticParams.variableModParameters.varModList[i].szVarModChar) > 1)
         {
            string sTmp = g_staticParams.variableModParameters.varModList[i].szVarModChar;
            std::sort(sTmp.begin(), sTmp.end());
            sTmp.erase(std::unique(sTmp.begin(), sTmp.end()), sTmp.end());
            strcpy(g_staticParams.variableModParameters.varModList[i].szVarModChar, sTmp.c_str());
         }
      }
   }

   for (int i = 0; i < VMODS; ++i)
   {
      if (!isEqual(g_staticParams.variableModParameters.varModList[i].dVarModMass, 0.0)
            && (g_staticParams.variableModParameters.varModList[i].szVarModChar[0]!='-'))
      {
         AppendSzMod("(%s%c %+0.6f) ",
               g_staticParams.variableModParameters.varModList[i].szVarModChar,
               g_staticParams.variableModParameters.cModCode[i],
               g_staticParams.variableModParameters.varModList[i].dVarModMass);

         g_staticParams.variableModParameters.bVarModSearch = true;

         g_staticParams.variableModParameters.varModList[i].bUseMod = true;

         // Terminal codes in the residue string: 'n'/'c' = any peptide terminus,
         // '^'/'$' = protein N-/C-terminus only.  'n' together with '^' is just 'n'.
         {
            bool bPepN  = strchr(g_staticParams.variableModParameters.varModList[i].szVarModChar, 'n') != NULL;
            bool bProtN = strchr(g_staticParams.variableModParameters.varModList[i].szVarModChar, '^') != NULL;
            bool bPepC  = strchr(g_staticParams.variableModParameters.varModList[i].szVarModChar, 'c') != NULL;
            bool bProtC = strchr(g_staticParams.variableModParameters.varModList[i].szVarModChar, '$') != NULL;

            if (bPepN || bProtN)
            {
               g_staticParams.variableModParameters.varModList[i].bNtermMod = true;
               g_staticParams.variableModParameters.varModList[i].bProteinNtermOnly = (bProtN && !bPepN);
               g_staticParams.variableModParameters.bVarTermModSearch = true;
               if (bProtN && !bPepN)
                  g_staticParams.variableModParameters.bVarProteinNTermMod = true;
            }

            if (bPepC || bProtC)
            {
               g_staticParams.variableModParameters.varModList[i].bCtermMod = true;
               g_staticParams.variableModParameters.varModList[i].bProteinCtermOnly = (bProtC && !bPepC);
               g_staticParams.variableModParameters.bVarTermModSearch = true;
               if (bProtC && !bPepC)
                  g_staticParams.variableModParameters.bVarProteinCTermMod = true;
            }
         }

         if (g_staticParams.variableModParameters.varModList[i].iBinaryMod)
            g_staticParams.variableModParameters.bBinaryModSearch = true;

         if (g_staticParams.variableModParameters.varModList[i].iRequireThisMod > 0)
            g_staticParams.variableModParameters.iRequireVarMod |= 1UL << (i+1);  // set i+1 bit variable mods

         if (g_staticParams.variableModParameters.varModList[i].dNeutralLoss != 0.0)
            g_staticParams.variableModParameters.bUseFragmentNeutralLoss = true;
      }
   }

   // CometPostAnalysis.cpp's sequence handoff to AScorePro
   // (`std::to_string(piVarModSites[i])`) embeds a raw mod-slot number (1-15) per
   // modified residue directly into the peptide-string encoding it hands over, and
   // AScorePro's single-char-per-position parser can't distinguish a two-digit slot
   // number (e.g. "12") from two consecutive single-digit ones -- silently
   // mis-localizing/corrupting mod sites onto the wrong slot's mass (see the review
   // write-up this guard was added for). The ambiguity only exists for two-digit slot
   // numbers: slots 1-9 encode as a single digit that round-trips exactly against
   // SetAScoreOptions()'s registered symbols, so only variable_mod10-15 are refused.
   // Loudly refuse that combination instead of letting it silently corrupt results.
   if (g_staticParams.options.iPrintAScoreProScore != 0)
   {
      for (int i = 9; i < VMODS; ++i)   // variable_mod10 (index 9) .. variable_mod15 (index 14)
      {
         if (!isEqual(g_staticParams.variableModParameters.varModList[i].dVarModMass, 0.0)
               && (g_staticParams.variableModParameters.varModList[i].szVarModChar[0] != '-'))
         {
            string strErrorMsg = " Error - print_ascorepro_score is enabled but variable_mod"
               + to_string(i + 1)
               + " is active; AScorePro localization is only supported for variable_mod01"
               + " through variable_mod09. Disable print_ascorepro_score or remove/renumber"
               + " the higher-numbered variable mod(s).\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }
      }
   }

   if (g_staticParams.options.iNumPeptideOutputLines < 1)
      g_staticParams.options.iNumPeptideOutputLines = 1;

   // set iNumStored to be at least 1 bigger than iNumPeptideOutputLines for post processing code
   if (g_staticParams.options.iNumStored <= g_staticParams.options.iNumPeptideOutputLines)
      g_staticParams.options.iNumStored = g_staticParams.options.iNumPeptideOutputLines + 1;

   if (!isEqual(g_staticParams.staticModifications.dAddCterminusPeptide, 0.0))
   {
      AppendSzMod("+ct=%0.6f ",
            g_staticParams.staticModifications.dAddCterminusPeptide);
   }

   if (!isEqual(g_staticParams.staticModifications.dAddNterminusPeptide, 0.0))
   {
      AppendSzMod("+nt=%0.6f ",
            g_staticParams.staticModifications.dAddNterminusPeptide);
   }

   if (!isEqual(g_staticParams.staticModifications.dAddCterminusProtein, 0.0))
   {
      AppendSzMod("+ctprot=%0.6f ",
            g_staticParams.staticModifications.dAddCterminusProtein);
   }

   if (!isEqual(g_staticParams.staticModifications.dAddNterminusProtein, 0.0))
   {
      AppendSzMod("+ntprot=%0.6f ",
            g_staticParams.staticModifications.dAddNterminusProtein);
   }

   for (int i=65; i<=90; ++i)  // 65-90 represents upper case letters in ASCII
   {
      if (!isEqual(g_staticParams.staticModifications.pdStaticMods[i], 0.0))
      {
         AppendSzMod("%c=%0.6f ", i,
               g_staticParams.massUtility.pdAAMassParent[i] += g_staticParams.staticModifications.pdStaticMods[i]);
         g_staticParams.massUtility.pdAAMassFragment[i] += g_staticParams.staticModifications.pdStaticMods[i];
      }
      else if (i=='B' || i=='J' || i=='X' || i=='Z')
      {
         g_staticParams.massUtility.pdAAMassParent[i] = 999999.;
         g_staticParams.massUtility.pdAAMassFragment[i] = 999999.;
      }
   }

   // Print out enzyme name to g_staticParams.szMod.
   if (!g_staticParams.enzymeInformation.bNoEnzymeSelected)
   {
      char szTmp[4];

      szTmp[0]='\0';
      if (g_staticParams.options.iEnzymeTermini != 2)
         sprintf(szTmp, ":%d", g_staticParams.options.iEnzymeTermini);

      AppendSzMod("Enzyme:%s (%d%s)",
            g_staticParams.enzymeInformation.szSearchEnzymeName,
            g_staticParams.enzymeInformation.iAllowedMissedCleavage,
            szTmp);
   }
   else
   {
      AppendSzMod("Enzyme:%s",
            g_staticParams.enzymeInformation.szSearchEnzymeName);
   }

   if (g_staticParams.tolerances.dFragmentBinStartOffset < 0.0
         || g_staticParams.tolerances.dFragmentBinStartOffset >1.0)
   {
      string strErrorMsg = " Error - bin offset " + std::to_string(g_staticParams.tolerances.dFragmentBinStartOffset) + " must between 0.0 and 1.0\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   g_staticParams.precalcMasses.dNtermProton = g_staticParams.staticModifications.dAddNterminusPeptide
      + PROTON_MASS;

   g_staticParams.precalcMasses.dCtermOH2Proton = g_staticParams.staticModifications.dAddCterminusPeptide
      + g_staticParams.massUtility.dOH2fragment
      + PROTON_MASS;

   g_staticParams.precalcMasses.dOH2ProtonCtermNterm = g_staticParams.massUtility.dOH2parent
      + PROTON_MASS
      + g_staticParams.staticModifications.dAddCterminusPeptide
      + g_staticParams.staticModifications.dAddNterminusPeptide;

   if (g_staticParams.options.iMaxDuplicateProteins == -1)
      g_staticParams.options.iMaxDuplicateProteins = INT_MAX;

   g_staticParams.iPrecursorNLSize = (int)g_staticParams.precursorNLIons.size();

   if (g_staticParams.iPrecursorNLSize > MAX_PRECURSOR_NL_SIZE)
      g_staticParams.iPrecursorNLSize = MAX_PRECURSOR_NL_SIZE;

// for (int x=1; x<=9; ++x)
//    printf("OK bit %d: %d\n", x, (g_staticParams.variableModParameters.iRequireVarMod >> x) & 1U);

   g_massRange.uiMaxFragmentArrayIndex = BIN(g_staticParams.options.dFragIndexMaxMass) + 1;

   // At this point, check extension to set whether index database or not
   size_t databaseLen = strlen(g_staticParams.databaseInfo.szDatabase);
   if (databaseLen >= 4 && !strcmp(g_staticParams.databaseInfo.szDatabase + strlen(g_staticParams.databaseInfo.szDatabase) - 4, ".idx"))
   {
      // Has .idx extension. If the file doesn't exist yet, index_search_type
      // (docs/20260811_restore_idx_header_mods.md) picks which format to auto-build; if it
      // does exist, the file is self-describing -- ParsePeptideIndexHeader() below reads
      // its IndexSearchType: line (and static/variable mod settings) directly, no parameter
      // needed.
      FILE *fp;

      // If .idx specified but does not exist, Comet will generate the index for the search
      // (both -i and -j build the same unified format; see CometPeptideIndex::WritePeptideIndex()).
      if ( (fp=fopen(g_staticParams.databaseInfo.szDatabase, "r")) == NULL)
      {
         g_staticParams.iDbType = (g_staticParams.options.iIndexSearchType == 0) ? DbType::PI_DB : DbType::FI_DB;

         if (g_staticParams.options.iSpectrumBatchSize > FRAGINDEX_MAX_BATCHSIZE || g_staticParams.options.iSpectrumBatchSize == 0)
            g_staticParams.options.iSpectrumBatchSize = FRAGINDEX_MAX_BATCHSIZE;
      }
      else
      {
         // Validates the magic string/version and sets g_staticParams.iDbType (plus static/
         // variable mods) from the file's own header -- see ParsePeptideIndexHeader()'s
         // doc comment.
         if (!CometPeptideIndex::ParsePeptideIndexHeader(fp))
         {
            fclose(fp);
            return false;
         }
         fclose(fp);

         // An explicit index_search_type that disagrees with the file's own type is ignored;
         // say so, since the parameter reads like a search-mode switch (issue #132 comment).
         // The comet -p template does not set the parameter, and RealtimeSearch sends it only
         // when its argument was given, so a value here always expresses intent.
         if (g_staticParams.options.iIndexSearchType != -1
               && (g_staticParams.options.iIndexSearchType == 0) != (g_staticParams.iDbType == DbType::PI_DB))
         {
            const bool bPI = (g_staticParams.iDbType == DbType::PI_DB);
            char szMsg[SIZE_FILE + 256];
            snprintf(szMsg, sizeof(szMsg), " Warning - index_search_type = %d is ignored: \"%s\" is a %s and its own"
                  " IndexSearchType: header line decides. Delete the file or rebuild it with %s to change the type.\n",
                  g_staticParams.options.iIndexSearchType, g_staticParams.databaseInfo.szDatabase,
                  bPI ? "peptide index" : "fragment ion index", bPI ? "-i" : "-j");
            logout(szMsg);
         }

         // This clamp only matters for the legacy load-all-then-search-all path
         // (PiStrategy falls back to it for speclib runs; see
         // PiStrategy::executeBatch()) -- the fused path ignores iSpectrumBatchSize
         // entirely in favor of its own thread-scaled flush threshold. Applies to both
         // modes identically; no need to load all spectra into memory for either, since
         // both query the index sequentially.
         if (g_staticParams.options.iSpectrumBatchSize > FRAGINDEX_MAX_BATCHSIZE || g_staticParams.options.iSpectrumBatchSize == 0)
            g_staticParams.options.iSpectrumBatchSize = FRAGINDEX_MAX_BATCHSIZE;
      }
   }
   else if (g_staticParams.options.iIndexSearchType != -1
         && !g_staticParams.options.bCreateFragmentIndex && !g_staticParams.options.bCreatePeptideIndex)
   {
      // Plain FASTA (or PEFF) search: the parameter has no effect here (it is never set by the
      // comet -p template, so its presence expresses intent). A -i/-j build that agrees with
      // the value stays quiet; one that disagrees warns in the branch below.
      char szMsg[SIZE_FILE + 256];
      snprintf(szMsg, sizeof(szMsg), " Warning - index_search_type = %d is ignored: \"%s\" is not an .idx file (plain FASTA"
            " search). It only selects the index type to auto-build when database_name names an .idx file that does not exist yet.\n",
            g_staticParams.options.iIndexSearchType, g_staticParams.databaseInfo.szDatabase);
      logout(szMsg);
   }
   else if ((g_staticParams.options.bCreateFragmentIndex && g_staticParams.options.iIndexSearchType == 0)
         || (g_staticParams.options.bCreatePeptideIndex && g_staticParams.options.iIndexSearchType == 1))
   {
      // Explicit -i/-j disagreeing with the parameter: the flag wins; say so now rather than at
      // the first search of the resulting .idx.
      const bool bFI = g_staticParams.options.bCreateFragmentIndex;
      char szMsg[256];
      snprintf(szMsg, sizeof(szMsg), " Warning - index_search_type = %d is overridden by %s: building a %s.\n",
            g_staticParams.options.iIndexSearchType, bFI ? "-i" : "-j", bFI ? "fragment ion index" : "peptide index");
      logout(szMsg);
   }

   if (g_staticParams.options.bCreateFragmentIndex && g_staticParams.iDbType != DbType::FASTA_DB)
   {
      string strErrorMsg = " Error - input database already indexed: \"" + std::string(g_staticParams.databaseInfo.szDatabase) + "\".\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   // Only candidates that clear the score floor can be reported (a candidate scored only to
   // fill the E-value histogram is never stored; XcorrScoreI()), so a report floor below the
   // score floor has no effect. The value is left as set; this says so. Fragment ion index
   // searches only; on stderr when stdout carries the SQT stream.
   if ((g_staticParams.iDbType == DbType::FI_DB || g_staticParams.options.bCreateFragmentIndex)
         && g_staticParams.options.iFragIndexMinIonsReport < g_staticParams.options.iFragIndexMinIonsScore)
   {
      char szMsg[256];
      snprintf(szMsg, sizeof(szMsg), " Warning - fragindex_min_ions_report = %d is below fragindex_min_ions_score = %d;"
            " fragment ion index searches report only candidates with at least %d matched fragment ions.\n",
            g_staticParams.options.iFragIndexMinIonsReport, g_staticParams.options.iFragIndexMinIonsScore,
            g_staticParams.options.iFragIndexMinIonsScore);
      if (g_staticParams.options.bOutputSqtStream)
         logerr(szMsg);
      else
         logout(szMsg);
   }

   if (g_staticParams.iDbType == DbType::FI_DB)
   {
      if (!AllocateIndexPrecursors())
         return false;
   }

   if (g_staticParams.speclibInfo.strSpecLibFile.length() > 0)
   {
      // set this such that can access all SpecLib entries at specific precursor mass bin
      // by accessing g_vulSpecLibPrecursorIndex.at(massbin)
      // +1: SetSpecLibPrecursorIndex() clamps its fill range to BINPREC(dPeptideMassHigh)
      // inclusive (iMaxBin), so index iMaxBin itself must be valid -- without the +1 this
      // sized only 0..iMaxBin-1, and .at(iMaxBin) threw std::out_of_range during LoadSpecLib()
      // for any library entry whose tolerance window reached the configured mass ceiling
      // (this runs for every entry regardless of MS level, so it could throw even in an
      // MS1-only run). Matches the +1 convention used elsewhere, e.g.
      // uiMaxFragmentArrayIndex = BIN(dFragIndexMaxMass) + 1 above.
      g_vulSpecLibPrecursorIndex.resize(BINPREC(g_staticParams.options.dPeptideMassHigh) + 1);
   }

   if (g_staticParams.tolerances.dInputToleranceMinus > g_staticParams.tolerances.dInputTolerancePlus)
   {
      printf("\n Error: mass_tolerance_lower is greater than mass_tolerance_upper so no peptides will be analyzed.\n");
      return false;
   }

   // Since g_staticParams.iArraySizeGlobal is used to define the size of the reused memory pool which
   // are shared between MS1 and MS2 queries, make sure to define its size based on the larger of the two.
   double dCushion = CometPreprocess::GetMassCushion(g_staticParams.options.dPeptideMassHigh);
   double dUseBinSize = (g_staticParams.tolerances.dMS1BinSize < g_staticParams.tolerances.dFragmentBinSize ?
      g_staticParams.tolerances.dMS1BinSize : g_staticParams.tolerances.dFragmentBinSize);
   double dUseMaxMass = (g_staticParams.options.dPeptideMassHigh > g_staticParams.options.dMS1MaxMass ?
      g_staticParams.options.dPeptideMassHigh : g_staticParams.options.dMS1MaxMass);

   g_staticParams.iArraySizeGlobal = (int)((dUseMaxMass + dCushion) / dUseBinSize);

   // Ensure pool buffers are large enough for MS1 binning (BINPREC) as well.
   // BINPREC uses dMS1BinSize which can produce larger indices than BIN.
   int iArraySizeMS1 = BINPREC(g_staticParams.options.dMS1MaxMass) + 1;
   if (iArraySizeMS1 > g_staticParams.iArraySizeGlobal)
      g_staticParams.iArraySizeGlobal = iArraySizeMS1;

   staticParamsInitializationComplete = true;

/*
   // Print out all variable modifications being used.
   for (int i = 0; i < VMODS; ++i)
   {
      if (g_staticParams.variableModParameters.varModList[i].bUseMod)
      {
         printf("OK variable modification %d\n", i);
         printf("mass %lf\n", g_staticParams.variableModParameters.varModList[i].dVarModMass);
         printf("chars %s\n", g_staticParams.variableModParameters.varModList[i].szVarModChar);
         printf("max per mod %d\n", g_staticParams.variableModParameters.varModList[i].iMaxNumVarModAAPerMod);
         printf("min per mod %d\n", g_staticParams.variableModParameters.varModList[i].iMinNumVarModAAPerMod);
         printf("term distance %d\n", g_staticParams.variableModParameters.varModList[i].iVarModTermDistance);
         printf("which term %d\n", g_staticParams.variableModParameters.varModList[i].iWhichTerm);
         printf("require this mod %d\n", g_staticParams.variableModParameters.varModList[i].iRequireThisMod);
         printf("binary mod %d\n", g_staticParams.variableModParameters.varModList[i].iBinaryMod);
         printf("neutral loss %lf\n", g_staticParams.variableModParameters.varModList[i].dNeutralLoss);
         printf("neutral loss2 %lf\n", g_staticParams.variableModParameters.varModList[i].dNeutralLoss2);
         printf("\n");
      }
   }
*/

   return true;
}

void CometSearchManager::AddInputFiles(vector<InputFileInfo*> &pvInputFiles)
{
   int numInputFiles = (int)pvInputFiles.size();

   for (int i = 0; i < numInputFiles; ++i)
      g_pvInputFiles.push_back(pvInputFiles.at(i));
}

void CometSearchManager::SetOutputFileBaseName(const char *pszBaseName)
{
   strcpy(g_staticParams.inputFile.szBaseName, pszBaseName);
}

std::map<std::string, CometParam*>& CometSearchManager::GetParamsMap()
{
   return _mapStaticParams;
}

void CometSearchManager::SetParam(const string &name, const string &strValue, const string& value)
{
   CometParam *pParam = new TypedCometParam<string>(CometParamType_String, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, string& value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<string> *pParam = static_cast<TypedCometParam<string>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const std::string &name, const string &strValue, const bool &value)
{
   CometParam *pParam = new TypedCometParam<int>(CometParamType_Bool, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, bool& value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<int> *pParam = static_cast<TypedCometParam<int>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const std::string &name, const string &strValue, const int &value)
{
   CometParam *pParam = new TypedCometParam<int>(CometParamType_Int, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, int& value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<int> *pParam = dynamic_cast<TypedCometParam<int>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const std::string &name, const string &strValue, const long &value)
{
   CometParam *pParam = new TypedCometParam<long>(CometParamType_Long, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, long& value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<long> *pParam = dynamic_cast<TypedCometParam<long>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const string &name, const string &strValue, const double &value)
{
   CometParam *pParam = new TypedCometParam<double>(CometParamType_Double, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, double& value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<double> *pParam = dynamic_cast<TypedCometParam<double>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const string &name, const string &strValue, const VarMods &value)
{
   CometParam *pParam = new TypedCometParam<VarMods>(CometParamType_VarMods, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, VarMods & value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<VarMods> *pParam = dynamic_cast<TypedCometParam<VarMods>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const string &name, const string &strValue, const DoubleRange &value)
{
   CometParam *pParam = new TypedCometParam<DoubleRange>(CometParamType_DoubleRange, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, DoubleRange &value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<DoubleRange> *pParam = dynamic_cast<TypedCometParam<DoubleRange>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const string &name, const string &strValue, const IntRange &value)
{
   CometParam *pParam = new TypedCometParam<IntRange>(CometParamType_IntRange, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, IntRange &value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<IntRange> *pParam = dynamic_cast<TypedCometParam<IntRange>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const string &name, const string &strValue, const EnzymeInfo &value)
{
   CometParam *pParam = new TypedCometParam<EnzymeInfo>(CometParamType_EnzymeInfo, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name, EnzymeInfo &value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam<EnzymeInfo> *pParam = dynamic_cast<TypedCometParam<EnzymeInfo>*>(it->second);
   value = pParam->GetValue();
   return true;
}

void CometSearchManager::SetParam(const string &name, const string &strValue, const vector<double> &value)
{
   CometParam *pParam = new TypedCometParam< vector<double> >(CometParamType_DoubleVector, strValue, value);
   pair<map<string, CometParam*>::iterator,bool> ret = _mapStaticParams.insert(std::pair<std::string, CometParam*>(name, pParam));
   if (false == ret.second)
   {
      // insert() left the existing entry unchanged on failure -- ret.first points at it.
      // Free the CometParam* being replaced before overwriting it, instead of erase()+
      // insert(), which drops the map entry but leaks the heap object it pointed to.
      delete ret.first->second;
      ret.first->second = pParam;
   }
}

bool CometSearchManager::GetParamValue(const string &name,  vector<double> &value)
{
   std::map<string, CometParam*>::iterator it;
   it = _mapStaticParams.find(name);
   if (it == _mapStaticParams.end())
      return false;

   TypedCometParam< vector<double> > *pParam = dynamic_cast<TypedCometParam< vector<double> >*>(it->second);
   value = pParam->GetValue();

   return true;
}

bool CometSearchManager::IsSearchError()
{
    return g_cometStatus.IsError();
}

void CometSearchManager::GetStatusMessage(string &strStatusMsg)
{
   g_cometStatus.GetStatusMsg(strStatusMsg);
}

bool CometSearchManager::IsValidCometVersion(const string &version)
{
    // Major version number must match to current binary
    if (strstr(comet_version, version.c_str())
          || strstr(version.c_str(), "2026.0")
          || strstr(version.c_str(), "2025.0")
          || strstr(version.c_str(), "2024.0"))
    {
       return true;
    }
    else
       return false;
}

void CometSearchManager::CancelSearch()
{
    g_cometStatus.SetStatus(CometResult_Cancelled, string("Search was cancelled."));
}

bool CometSearchManager::IsCancelSearch()
{
    return g_cometStatus.IsCancel();
}

void CometSearchManager::ResetSearchStatus()
{
    g_cometStatus.ResetStatus();
}

bool CometSearchManager::CreateFragmentIndex()
{
   g_cometStatus.ResetStatus();

   // Override the Create Index flag to force it to create
   g_staticParams.options.bCreateFragmentIndex = true;

   // Signal DoSearch() that we are building the index for an RTS caller, so
   // it must NOT call _exit(0) after writing the .idx file -- the caller
   // (InitializeSingleSpectrumSearch) still needs to load and use the index.
   m_bRTSIndexBuild = true;
   bool bRet = DoSearch();
   m_bRTSIndexBuild = false;
   return bRet;
}

bool CometSearchManager::CreatePeptideIndex()
{
   g_cometStatus.ResetStatus();

   // Override the Create Index flag to force it to create
   g_staticParams.options.bCreatePeptideIndex = true;

   m_bRTSIndexBuild = true;
   bool bRet = DoSearch();
   m_bRTSIndexBuild = false;
   return bRet;
}

bool CometSearchManager::DoSearch()
{
   string strOut;

   ThreadPool *tp = _tp;

   if (!InitializeStaticParams())
      return false;

   if (!ValidateOutputFormat())
      return false;

   // The FI histogram fill (fragindex_histogram_fill) scores extra sub-floor candidates only to
   // fill the xcorr histogram the E-value fit uses. A batch search whose outputs report no
   // E-values never collects that histogram, so the fill would be pure cost (+11-17% per FI
   // query single-threaded): run it at 0. Output is unchanged -- fill candidates are never
   // stored, reported or counted. RTS is unaffected: InitializeSingleSpectrumSearch() forces
   // bPrintExpectScore on, so OutputsNeedEValues() is always true there.
   if (!g_staticParams.options.OutputsNeedEValues())
      g_staticParams.options.iFragIndexHistogramFill = 0;

   if (strlen(g_staticParams.databaseInfo.szDatabase) == 0 || !ValidateSequenceDatabaseFile())
      g_bPerformDatabaseSearch = false;
   else
      g_bPerformDatabaseSearch = true;

   if (g_staticParams.speclibInfo.strSpecLibFile.size() == 0 || !ValidateSpecLibFile())
      g_bPerformSpecLibSearch = false;
   else
      g_bPerformSpecLibSearch = true;

   if (g_bPerformDatabaseSearch == false && g_bPerformSpecLibSearch == false)
      return false;

   if (!ValidateScanRange())
      return false;

   if (!ValidatePeptideLengthRange())
      return false;

   if (!ValidateMangoOverrideCharge())
      return false;

   bool bSucceeded = true;

   // repeated here from Comet main() as main() is skipped when search invoked via DLL
   g_sCometVersion = BuildCometVersionString();

   if (!g_staticParams.options.bOutputSqtStream)
   {
      strOut = "\n Comet version \"" + g_sCometVersion + "\"\n\n";
      logout(strOut);
      fflush(stdout);
   }

   try
   {
      tp->fillPool(g_staticParams.options.iNumThreads);
   }
   catch (const std::exception& e)
   {
      string strErrorMsg = " Error - thread pool initialization failed: " + std::string(e.what()) + "\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   // -i and -j are now synonyms (docs/20260730_PI_reduction.md Phase 0): both flags build the
   // same unified index format via CometPeptideIndex::WritePeptideIndex() further below, so
   // there's no separate early-return path here any more -- a -j build now goes through the
   // same protein-var-mod-filter-file/compound-mods-file setup a -i build always did.
   //
   // This used to be gated to bCreateFragmentIndex/FASTA_DB only, on the theory that a PI_DB/
   // FI_DB search against an existing .idx got its ProteinModList:/bVarModProteinFilter
   // setting from the index header instead. Phase 0.5 (docs/20260730_PI_reduction.md) removed
   // ProteinModList: from the header entirely -- variable-mod settings are search-time-only
   // now, the same as a non-indexed FASTA search -- but left this gate unwidened, which
   // silently disabled protein_modslist_file filtering for every indexed search: iDbType is
   // never FASTA_DB there and bCreateFragmentIndex is false once the .idx already exists, so
   // ReadProteinVarModFilterFile() never ran and bVarModProteinFilter stayed at its default
   // (false) regardless of what the search-time comet.params specified. ValidateSequenceDatabaseFile()
   // above has already set iDbType by this point (PI_DB/FI_DB/FASTA_DB, whether the .idx
   // exists yet or needs building), so this now runs unconditionally: the per-peptide
   // siVarModProteinFilter bitmask each raw peptide carries was computed once at build time
   // from whatever protein_modslist_file was active then and is unaffected by this change
   // (see g_vRawPeptides in core/Types.h) -- a build/search protein_modslist_file mismatch is
   // the same category of caveat as MassRange:/LengthRange:/mod-mass mismatches already are
   // for this format, not something this fix introduces.

   // If specified, read in the protein variable mod filter file content.
   if (g_staticParams.variableModParameters.sProteinLModsListFile.length() > 0)
   {
      bool bVarModUsed = false;

      // Do a quick check to confirm there's a variable mod specified,
      // otherwise there's no point in parsing the file.
      for (int iMod = 0; iMod < VMODS; ++iMod)
      {
         if (g_staticParams.variableModParameters.varModList[iMod].dVarModMass != 0.0)
         {
            bVarModUsed = true;
            break;
         }
      }

      if (bVarModUsed)
      {
         bSucceeded = ReadProteinVarModFilterFile();
         if (!bSucceeded)
            return bSucceeded;
      }
   }

   // Load compound mods mass file if specified (B4 fix: only if parameter is explicitly set)
   if (g_staticParams.variableModParameters.sCompoundModsFile.length() > 0)
   {
      FILE *fpCM;
      if ((fpCM = fopen(g_staticParams.variableModParameters.sCompoundModsFile.c_str(), "r")) != NULL)
      {
         char szBuf[512];
         double dTmp;

         printf(" Parsing compoundmods file: %s\n", g_staticParams.variableModParameters.sCompoundModsFile.c_str());

         while (fgets(szBuf, sizeof(szBuf), fpCM))
         {
            if (sscanf(szBuf, "%lf", &dTmp) == 1)
               g_staticParams.variableModParameters.vdCompoundMasses.push_back(dTmp);
         }
         fclose(fpCM);

         sort(g_staticParams.variableModParameters.vdCompoundMasses.begin(),
              g_staticParams.variableModParameters.vdCompoundMasses.end());
         g_staticParams.variableModParameters.vdCompoundMasses.erase(
            unique(g_staticParams.variableModParameters.vdCompoundMasses.begin(),
                   g_staticParams.variableModParameters.vdCompoundMasses.end()),
            g_staticParams.variableModParameters.vdCompoundMasses.end());

         g_staticParams.variableModParameters.uiNumCompoundMasses = (unsigned int)g_staticParams.variableModParameters.vdCompoundMasses.size();

         if (g_staticParams.variableModParameters.uiNumCompoundMasses > 0)
            g_staticParams.variableModParameters.bVarModSearch = true;  // B6: drives WithVariableMods path; see docs for trade-off
      }
      else
      {
         string strErrorMsg = " Error - could not open compoundmods_file \"" + g_staticParams.variableModParameters.sCompoundModsFile + "\"\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }
   }

   g_staticParams.precalcMasses.iMinus17 = BIN(g_staticParams.massUtility.dH2O);
   g_staticParams.precalcMasses.iMinus18 = BIN(g_staticParams.massUtility.dNH3);
   g_massRange.dMinMass = g_staticParams.options.dPeptideMassLow;
   g_massRange.dMaxMass = g_staticParams.options.dPeptideMassHigh;

   if (g_bPerformDatabaseSearch
      && (g_staticParams.options.bCreateFragmentIndex || g_staticParams.options.bCreatePeptideIndex)) //index
   {
       // write out the unified .idx file (docs/20260730_PI_reduction.md Phase 0; -i and -j
       // are now synonyms, both handled by this one builder); this calls RunSearch just to
       // query fasta and generate uniq peptide list
       bSucceeded = CometPeptideIndex::WritePeptideIndex(tp);
       if (!bSucceeded)
          return bSucceeded;

       CometSearch::DeallocateMemory(g_staticParams.options.iNumThreads);

       if (g_pvInputFiles.size() == 0 && !m_bRTSIndexBuild)
       {
          // Standalone index-only run: the .idx file is written and fclose()
          // has already been called.  Skip all C++ static-duration destructors
          // -- the OS reclaims every page instantly.  g_pvDBIndex's pcVarModSites
          // is now an inline VarModSites (core/Types.h, no per-entry heap
          // allocation), so this mainly just avoids the O(n) vector<DBIndex>
          // teardown itself at ~80-90M entries rather than per-entry free() calls.
          fflush(stdout);
          fflush(stderr);
          _exit(0);
       }

       if (m_bRTSIndexBuild)
          return bSucceeded;  // index written; caller (InitializeSingleSpectrumSearch) will load it
   }

   // AScore initialization happens inside Pipeline::run(), after the strategy has
   // loaded its database/index -- see the comment there for why the ordering matters.

   if (g_bPerformSpecLibSearch)
      CometSpecLib::LoadSpecLib(g_staticParams.speclibInfo.strSpecLibFile);

   // Build search session with run-level flags.
   SearchSession session(g_cometStatus);
   session.bPerformDatabaseSearch = g_bPerformDatabaseSearch;
   session.bPerformSpecLibSearch  = g_bPerformSpecLibSearch;

   // Select strategy and create writers, then run the pipeline.
   std::unique_ptr<ISearchStrategy> pStrategy;
   if (g_staticParams.iDbType == DbType::FI_DB)
      pStrategy = std::make_unique<FiStrategy>();
   else if (g_staticParams.iDbType == DbType::PI_DB)
      pStrategy = std::make_unique<PiStrategy>();
   else
      pStrategy = std::make_unique<FastaStrategy>();

   // PepXML, mzIdentML, Percolator, Txt first; SQT last (WriteSqt modifies szMod).
   std::vector<std::unique_ptr<IResultWriter>> vWriters;
   if (g_staticParams.options.bOutputPepXMLFile)
      vWriters.push_back(std::make_unique<PepXmlWriter>());
   if (g_staticParams.options.iOutputMzIdentMLFile)
      vWriters.push_back(std::make_unique<MzIdentMlWriter>(this));
   if (g_staticParams.options.bOutputPercolatorFile)
      vWriters.push_back(std::make_unique<PercolatorWriter>());
   if (g_staticParams.options.bOutputTxtFile)
      vWriters.push_back(std::make_unique<TxtWriter>());
   if (g_staticParams.options.bOutputSqtFile || g_staticParams.options.bOutputSqtStream)
      vWriters.push_back(std::make_unique<SqtWriter>());

   // Build the E-value decoy tables (once per process) and check them against these parameters now, so a
   // same-process re-initialization with different ion parameters fails here whether or not any query in
   // this run happens to need decoys.
   if (g_staticParams.options.OutputsNeedEValues() && !CometPostAnalysis::PrepareDecoyTables())
      return false;

   Pipeline pipeline(std::move(pStrategy), std::move(vWriters), this);
   bSucceeded = pipeline.run(session, g_pvInputFiles, *tp);

   return bSucceeded;
}


// Shared by InitializeSingleSpectrumSearch() and InitializeSingleSpectrumMS1Search() --
// previously each had its own separate mutex, so concurrent first-time MS1+MS2 init from
// two C# Tasks (which the API permits; only the shipped driver happens to init
// sequentially) could run both functions' bodies at once. Both call the same
// InitializeStaticParams() (guarded only by a plain, non-atomic bool -- safe only because
// nothing else races it) and both fillPool() the same ThreadPool (no internal lock of its
// own) -- one shared mutex serializes the two init paths against each other, closing both
// races at once.
static std::mutex g_initSingleSpectrumMutex;

bool CometSearchManager::InitializeSingleSpectrumSearch()
{
   // Fast path: atomic acquire-load avoids data race while bypassing the mutex
   // when initialization is already complete.
   if (singleSearchInitializationComplete.load(std::memory_order_acquire))
      return true;

   std::lock_guard<std::mutex> lock(g_initSingleSpectrumMutex);

   // Double-check under the lock (relaxed is sufficient: the mutex provides
   // the required happens-before relationship).
   if (singleSearchInitializationComplete.load(std::memory_order_relaxed))
      return true;

   // Initialization code (no manual unlock needed!)
   if (!InitializeStaticParams())
      return false;

   // The RTS entry points always compute E-values (and the chimeric loop ranks and cuts on
   // them), but the scorers fill the xcorr histogram, and the FI histogram fill runs, only
   // when OutputsNeedEValues(). An RTS host that switched every file output off would get
   // decoy-only, ~100x too optimistic E-values (review 2026-11-10), so make the predicate true.
   g_staticParams.options.bPrintExpectScore = true;

   if (!ValidateSequenceDatabaseFile())
      return false;

   // g_staticParams.iDbType is already set by this point: InitializeStaticParams() (called
   // just above) reads an existing .idx file's own IndexSearchType: header line via
   // CometPeptideIndex::ParsePeptideIndexHeader(), or ValidateSequenceDatabaseFile() (also
   // already called) set it from index_search_type for the "auto-build a missing .idx"
   // case -- see docs/20260811_restore_idx_header_mods.md. Nothing here re-derives the mode;
   // this block only clears the build-request flags once the mode is known, for the "file
   // already exists" case (an auto-build still in progress has no file yet, so fpCheck below
   // fails to open and this is a no-op, leaving bCreate*Index as ValidateSequenceDatabaseFile()
   // set them).
   size_t databaseLen = strlen(g_staticParams.databaseInfo.szDatabase);
   if (databaseLen >= 4 && strstr(g_staticParams.databaseInfo.szDatabase + databaseLen - 4, ".idx"))
   {
      FILE* fpCheck = fopen(g_staticParams.databaseInfo.szDatabase, "rb");
      if (fpCheck)
      {
         fclose(fpCheck);

         if (g_staticParams.iDbType == DbType::PI_DB)
         {
            g_staticParams.options.bCreatePeptideIndex = false;
            g_bPeptideIndexRead = false;
         }
         else if (g_staticParams.iDbType == DbType::FI_DB)
         {
            g_staticParams.options.bCreateFragmentIndex = false;
         }
      }
   }

   g_sCometVersion = BuildCometVersionString();

   g_staticParams.precalcMasses.iMinus17 = BIN(g_staticParams.massUtility.dH2O);
   g_staticParams.precalcMasses.iMinus18 = BIN(g_staticParams.massUtility.dNH3);
   g_massRange.dMinMass = g_staticParams.options.dPeptideMassLow;
   g_massRange.dMaxMass = g_staticParams.options.dPeptideMassHigh;

   //MH: Allocate memory shared by threads during spectral processing.
   bool bSucceeded = CometPreprocess::AllocateMemory(g_staticParams.options.iNumThreads);
   if (!bSucceeded)
      return false;

   // Allocate memory shared by threads during search
   bSucceeded = CometSearch::AllocateMemory(g_staticParams.options.iNumThreads);
   if (!bSucceeded)
      return false;

   ThreadPool* tp = _tp;

   try
   {
      tp->fillPool(g_staticParams.options.iNumThreads);
   }
   catch (const std::exception& e)
   {
      string strErrorMsg = " Error - thread pool initialization failed: " + std::string(e.what()) + "\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   if (g_staticParams.iDbType == DbType::FI_DB)
   {
      // Load databases
      CometFragmentIndex sqSearch;

      if (g_staticParams.options.bCreateFragmentIndex)
      {
         bSucceeded = CreateFragmentIndex();
         if (!bSucceeded)
            return false;

         // DoSearch() (called inside CreateFragmentIndex) calls DeallocateMemory()
         // after writing the .idx file. Re-allocate here so AcquirePoolSlot() has
         // a valid _pbSearchMemoryPool when worker threads start searching.
         bSucceeded = CometSearch::AllocateMemory(g_staticParams.options.iNumThreads);
         if (!bSucceeded)
            return false;
      }

      if (g_staticParams.iDbType == DbType::FI_DB && !g_bPlainPeptideIndexRead)
      {
         if (!CometPeptideIndex::ReadPeptideIndex(true))   // RTS: InitializeSingleSpectrumSearch()
         {
            string strErrorMsg = " Error - failed to read fragment index in InitializeSingleSpectrumSearch().\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }
         if (!sqSearch.CreateFragmentIndex(tp, true))
         {
            string strErrorMsg = " Error - failed to build in-memory fragment index in InitializeSingleSpectrumSearch().\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }

         if (g_staticParams.options.iPrintAScoreProScore)
         {
            // normally set at end of InitializeStaticParams; must do here again after
            // CometPeptideIndex::ReadPeptideIndex() for single spectrum search
            SetAScoreOptions(g_AScoreOptions);
            //       PrintAScoreOptions(g_AScoreOptions);

                     // Create the AScoreDllInterface using the factory function
            g_AScoreInterface = CreateAScoreDllInterface();
            if (!g_AScoreInterface)
            {
               std::cerr << "Failed to create AScore interface." << std::endl;
               return false;
            }
         }
      }

      // Freeze index (make immutable); already set in CometPeptideIndex::ReadPeptideIndex()
      // but doing here again to be safe for no good reason.
      g_bPlainPeptideIndexRead = true;
   }

   // Detect peptide index from .idx file header and load into memory.
   // This runs once under the singleSearchInitializationComplete atomic guard.
   if (g_staticParams.iDbType == DbType::PI_DB && !g_bPeptideIndexRead)
   {
      // Mirrors the FI_DB branch above: if the requested .idx doesn't exist yet,
      // ValidateSequenceDatabaseFile() already set bCreatePeptideIndex=true (and left
      // database_name pointing at the .idx path CometPeptideIndex::WritePeptideIndex()
      // needs to strip/restore -- see its own comment). Before index_search_type existed,
      // RTS could never reach PI_DB mode without an existing PI-format .idx already on
      // disk (dispatch was header-sniffed), so this auto-build path was previously
      // unreachable for PI_DB, not merely untested.
      if (g_staticParams.options.bCreatePeptideIndex)
      {
         if (!CometPeptideIndex::WritePeptideIndex(tp))
         {
            string strErrorMsg = " Error - failed to build peptide index in InitializeSingleSpectrumSearch().\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }

         // WritePeptideIndex() calls RunSearch internally to digest the FASTA, which
         // calls CometSearch::DeallocateMemory() before returning. Re-allocate here so
         // AcquirePoolSlot() has a valid _pbSearchMemoryPool when worker threads start
         // searching (mirrors the FI_DB branch's identical re-allocation above).
         bSucceeded = CometSearch::AllocateMemory(g_staticParams.options.iNumThreads);
         if (!bSucceeded)
            return false;
      }

      if (!CometPeptideIndex::ReadPeptideIndex(true))   // RTS: InitializeSingleSpectrumSearch()
      {
         string strErrorMsg = " Error - failed to read peptide index in InitializeSingleSpectrumSearch().\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }

      // Re-initialize fragment masses from .idx header so they match
      // the static/variable mods used when building the index.
      // Without this, pdAAMassFragment retains values from
      // InitializeStaticParams() which may have double-applied static mods.
      if (!CometSearch::InitializeMassesFromPeptideIndex())
      {
         string strErrorMsg = " Error - failed to parse .idx header for mass initialization.\n";
         g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
         logerr(strErrorMsg);
         return false;
      }

      // Search memory (pbDuplFragment arrays) is already allocated by the
      // unconditional CometSearch::AllocateMemory() call earlier in this function;
      // nothing deallocates it on the PI_DB path before here.

      if (g_staticParams.options.iPrintAScoreProScore)
      {
         // Mirrors the FI_DB branch above -- without this, g_AScoreInterface stays
         // NULL for the entire session (CometSearch::EnsurePeptideIndexLoaded()'s own
         // AScoreInterface-creation code never runs for RTS PI_DB, since it's gated on
         // g_bPeptideIndexFullyInitialized being false, and this function already set
         // it to true above before that code path is ever reached).
         SetAScoreOptions(g_AScoreOptions);

         g_AScoreInterface = CreateAScoreDllInterface();
         if (!g_AScoreInterface)
         {
            string strErrorMsg = " Error - failed to create AScore interface.\n";
            g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
            logerr(strErrorMsg);
            return false;
         }
      }

      g_bPeptideIndexRead = true;

      // Mass-init and (if enabled) AScorePro setup above are both done, so
      // EnsurePeptideIndexLoaded()'s unlocked fast-path check can safely treat the
      // index as fully ready from here on -- without this, every RTS query would take
      // EnsurePeptideIndexLoaded()'s locked slow path forever, since nothing else in
      // this exclusively-mutexed one-time init ever sets that flag.
      g_bPeptideIndexFullyInitialized = true;
   }

   // --- End: peptide index initialization for iDbType == 2 ---

   // Build the E-value decoy tables now, so the first spectrum's max_index_runtime budget does
   // not pay for it (and a same-process re-init with different params fails here, not mid-search).
   if (!CometPostAnalysis::PrepareDecoyTables())
      return false;

   // Release-store ensures all initialization writes above are visible to any
   // thread that subsequently observes this flag as true.
   singleSearchInitializationComplete.store(true, std::memory_order_release);


   return true;
}


// Does NOT reset g_bPeptideIndexRead/g_bPlainPeptideIndexRead or free
// g_vRawPeptides/MOD_SEQS_POOL/MOD_NUMBERS_POOL/g_dbIndexVariants/CometPeptideIndex::
// GetVModSlotForAllModsIdx()'s cached slot map -- see the PROCESS-LIFETIME note above
// CometPeptideIndex::ReadPeptideIndex()'s PermuteIndexPeptideMods() call for why a partial
// reset here (clearing just the two guard bools) would be actively worse than the current
// behavior, not better. Every current caller (RealtimeSearch.exe, rts_repro.cpp, batch
// comet.exe) calls Initialize.../Finalize... exactly once, immediately before the process
// exits, so this is a documented process-lifetime limitation, not a live bug.
void CometSearchManager::FinalizeSingleSpectrumSearch()
{
   if (singleSearchInitializationComplete.load(std::memory_order_acquire))
   {
      RtsProfile::Print();   // COMET_RTS_PROFILE totals; prints nothing when off

      // Deallocate search memory
      CometSearch::DeallocateMemory(g_staticParams.options.iNumThreads);

      // Deallocate preprocessing memory allocated in InitializeSingleSpectrumSearch()
      CometPreprocess::DeallocateMemory(g_staticParams.options.iNumThreads);

      if (g_staticParams.options.iPrintAScoreProScore)
         DeleteAScoreDllInterface(g_AScoreInterface);

      singleSearchInitializationComplete.store(false, std::memory_order_release);
   }
}


// Task 1.1 + 1.2: Load reference library once during init; fix thread pool deadlock
bool CometSearchManager::InitializeSingleSpectrumMS1Search(const double dMaxQueryRT)
{
   if (singleSearchMS1InitializationComplete.load(std::memory_order_acquire))
      return true;

   std::lock_guard<std::mutex> lock(g_initSingleSpectrumMutex);

   if (singleSearchMS1InitializationComplete.load(std::memory_order_relaxed))
      return true;

   if (!InitializeStaticParams())
      return false;

   // _tp may already be created by InitializeSingleSpectrumSearch(); if so, reuse it.
   // If not, create it here.
   if (_tp == nullptr)
      _tp = new ThreadPool();

   try
   {
      _tp->fillPool(g_staticParams.options.iNumThreads);
   }
   catch (const std::exception& e)
   {
      string strErrorMsg = " Error - thread pool initialization failed: " + std::string(e.what()) + "\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   // Task 1.1: Load reference library ONCE, here in init (single-threaded context).
   // After this call, g_vSpecLib is populated and g_bSpecLibRead == true.
   if (!CometSpecLib::LoadSpecLibMS1Raw(_tp, dMaxQueryRT, &dMaxSpecLibRT))
      return false;

   singleSearchMS1InitializationComplete.store(true, std::memory_order_release);
   return true;
}


void CometSearchManager::FinalizeSingleSpectrumMS1Search()
{
   if (singleSearchMS1InitializationComplete.load(std::memory_order_acquire))
   {
      // MS1 init (InitializeSingleSpectrumMS1Search) never allocates the CometSearch
      // pool -- it only loads g_vSpecLib. Do not deallocate it here; that pool belongs
      // to the independent MS2 lifecycle (InitializeSingleSpectrumSearch /
      // FinalizeSingleSpectrumSearch) and may still be in use by MS2 search threads.
      singleSearchMS1InitializationComplete.store(false, std::memory_order_release);
   }
}


bool CometSearchManager::DoSingleSpectrumSearchMultiResults(const int topN,
                                                            int iPrecursorCharge,
                                                            double dMZ,
                                                            double* pdMass,
                                                            double* pdInten,
                                                            int iNumPeaks,
                                                            vector<string>& strReturnPeptide,
                                                            vector<string>& strReturnProtein,
                                                            vector<vector<Fragment>>& matchedFragments,
                                                            vector<CometScores>& scores)
{
   // max_index_runtime is measured from call entry, like the chimeric search's one budget
   // (before 2026-11-11 this call started the clock after preprocessing).
   const auto tCallStart = std::chrono::high_resolution_clock::now();

   // topN < 1 is an invalid argument: before 2026-11-09 a negative value reached
   // reserve(size + topN) in SearchSingleSpectrumCore(), threw std::length_error and leaked
   // the call's Query.
   if (iNumPeaks <= 0 || topN < 1)
      return false;

   // Explicit isnan: the Release projects build with /fp:fast, where MSVC folds "!(x <= y)" into
   // "x > y" and lets a NaN through, so the negated-comparison idiom is not NaN-safe there.
   // A NaN m/z is rejected here; the preprocess core also rejects a non-finite or non-positive
   // precursor mass.
   const double dMHGate = MzToMh(dMZ, iPrecursorCharge);
   if (std::isnan(dMHGate) || dMHGate > g_staticParams.options.dPeptideMassHigh)
      return false;    // this assumes dPeptideMassHigh is set correctly in the calling program

   if (!InitializeSingleSpectrumSearch())
      return false;

   // The plain search is the chimeric search with one candidate, one iteration, no E-value cutoff
   // and the caller's topN (docs/20261105_RTSchimeric.md section 12): the same
   // SearchSingleSpectrumCore() search of the caller's own arrays, 0.0 = the configured precursor
   // tolerance, the max_index_runtime clock from call entry. Return value as it always was: false when the
   // spectrum or precursor was rejected (mass above the index range, no Query built) or the search was
   // cancelled or failed; true otherwise, with no rows when nothing scored. A rank 0 at or below
   // minimum_xcorr is no PSM: no rows, not the empty placeholder row this call once returned.
   const PrecursorCandidate cand(dMZ, iPrecursorCharge, 0.0);
   bool bIncomplete = false;
   bool bAllRejected = false;
   const bool bOk = RunChimericLoop(&cand, 1, std::numeric_limits<double>::infinity(), 1, topN,
      pdMass, pdInten, iNumPeaks, tCallStart,
      strReturnPeptide, strReturnProtein, matchedFragments, scores, bIncomplete, bAllRejected);
   return bOk && !bAllRejected;
}


static int ChimericDebugLevel();   // defined with the chimeric search below

// bin -> (m/z, intensity) of the most intense raw peak in that bin; built per call by
// SearchSingleSpectrumCore() when a caller asks for removal bins.
typedef std::unordered_map<int, std::pair<double, double>> ChimericObservedPeakMap;

// Adds iBin +/- iFlank and, for each of those bins that holds an observed peak, the bins of
// that peak's +1..+iIsotopes 13C isotopes (+/- iFlank), computed from the observed m/z.
static void AddChimericBinsAround(std::vector<int>& vBins,
                                  const int iBin,
                                  const int iIonCharge,
                                  const int iFlank,
                                  const int iIsotopes,
                                  const ChimericObservedPeakMap& mObserved)
{
   for (int iOffset = -iFlank; iOffset <= iFlank; ++iOffset)
   {
      const int iB = iBin + iOffset;
      if (iB < 0)
         continue;
      vBins.push_back(iB);

      if (iIsotopes > 0)
      {
         auto it = mObserved.find(iB);
         if (it == mObserved.end())
            continue;
         for (int k = 1; k <= iIsotopes; ++k)
         {
            const int iIso = BIN(it->second.first + k * C13_DIFF / iIonCharge);
            for (int iOffsetIso = -iFlank; iOffsetIso <= iFlank; ++iOffsetIso)
            {
               if (iIso + iOffsetIso >= 0)
                  vBins.push_back(iIso + iOffsetIso);
            }
         }
      }
   }
}


// Appends to vBins the bins the chimeric loop must clear for one theoretical ion at m/z
// dIonMz and fragment charge iIonCharge (docs/20261105_RTSchimeric.md section 4.5): the
// ion's bin +/- iFlank, and for each of those bins that holds an observed peak, the bins
// of that peak's +1..+iIsotopes 13C isotopes (+/- iFlank), computed from the observed
// m/z -- never from a theoretical m/z that matched nothing. When bWaterAmmoniaNL is set
// (use_NL_ions on a PI_DB search, 1+ a/b/y ions -- exactly when XcorrScoreI() scores the
// ion against ppfSparseFastXcorrDataNL, which credits the peaks at ion - H2O and
// ion - NH3 at 0.2 weight), those two loss positions get the same treatment. Bins may
// repeat; the caller sorts and de-duplicates once at the end.
static void AddChimericRemovalBins(std::vector<int>& vBins,
                                   const double dIonMz,
                                   const int iIonCharge,
                                   const int iFlank,
                                   const int iIsotopes,
                                   const ChimericObservedPeakMap& mObserved,
                                   const bool bWaterAmmoniaNL)
{
   const int iBin = BIN(dIonMz);
   AddChimericBinsAround(vBins, iBin, iIonCharge, iFlank, iIsotopes, mObserved);

   if (bWaterAmmoniaNL)
   {
      // precalcMasses.iMinus17 / iMinus18 hold BIN(H2O) / BIN(NH3); the NL matrix is built
      // as pfFastXcorrDataNL[i] += 0.2 * data[i - iMinus17] + 0.2 * data[i - iMinus18].
      const int iWater = iBin - g_staticParams.precalcMasses.iMinus17;
      const int iAmmonia = iBin - g_staticParams.precalcMasses.iMinus18;
      if (iWater >= 0)
         AddChimericBinsAround(vBins, iWater, iIonCharge, iFlank, iIsotopes, mObserved);
      if (iAmmonia >= 0)
         AddChimericBinsAround(vBins, iAmmonia, iIonCharge, iFlank, iIsotopes, mObserved);
   }
}


// Result extraction (SearchSingleSpectrumCore()): CometSearch::BuildBinnedIons() calls this
// for every bin XcorrScoreI() credits for the result -- the same ladder, rules and dedup the
// scorer used (docs/20261108_shared_bin_builder.md step 2), so the reported matched fragments
// and the chimeric removal bins cannot drift from the scored ions. A fragment-ion bin with an
// observed peak becomes a matched Fragment; with pvRemovalBins set (the chimeric winner) every
// bin, fragment ions, their neutral losses and the precursor neutral-loss peaks alike, adds
// its removal bins (flanks, observed 13C isotopes, and the water/ammonia-loss positions
// XcorrScoreI() credits through ppfSparseFastXcorrDataNL on PI_DB).
struct ResultIonVisitContext
{
   vector<Fragment>* pvFragments;
   const double* pdTmpSpectrum;
   std::vector<int>* pvRemovalBins;       // nullptr: matched fragments only
   int iRemoveFlank;
   int iRemoveIsotopes;
   const ChimericObservedPeakMap* pmObserved;
};

static void VisitResultIon(void* pContext,
                           int iCharge,
                           int iWhichIonSeries,
                           int iLen,
                           int iBin,
                           double dMZ,
                           double dNeutralLoss)
{
   ResultIonVisitContext* pCtx = static_cast<ResultIonVisitContext*>(pContext);

   if (pCtx->pvRemovalBins != nullptr)
   {
      // The water/ammonia-loss matrix is used only on PI_DB, for 1+ a/b/y ions, when use_NL_ions
      // is on. A mod-neutral-loss ion reads the same matrix (XcorrScoreI() credits its bin as
      // base + the -H2O/-NH3 positions), so those positions are removed for it too.
      const bool bWaterAmmoniaNL = g_staticParams.ionInformation.bUseWaterAmmoniaLoss
         && g_staticParams.iDbType == DbType::PI_DB
         && iCharge == 1
         && (iWhichIonSeries == ION_SERIES_A || iWhichIonSeries == ION_SERIES_B || iWhichIonSeries == ION_SERIES_Y);
      AddChimericRemovalBins(*pCtx->pvRemovalBins, dMZ, iCharge, pCtx->iRemoveFlank, pCtx->iRemoveIsotopes,
         *pCtx->pmObserved, bWaterAmmoniaNL);
   }

   // Precursor neutral-loss peaks (iWhichIonSeries -1) have no Fragment representation.
   if (iWhichIonSeries >= 0 && iBin < g_staticParams.iArraySizeGlobal && pCtx->pdTmpSpectrum[iBin] > 0.0)
   {
      Fragment frag;
      frag.intensity = pCtx->pdTmpSpectrum[iBin];
      frag.mass = MzToMh(dMZ, iCharge);   // the fragment's 1+ mass (after any loss)
      frag.type = iWhichIonSeries;
      frag.number = iLen + 1;
      frag.charge = iCharge;
      frag.neutralLoss = (dNeutralLoss != 0.0);
      frag.neutralLossMass = dNeutralLoss;
      pCtx->pvFragments->push_back(frag);
   }
}


// One (spectrum, precursor m/z, charge) search on the thread-local RTS path: the
// body of DoSingleSpectrumSearchMultiResults() before the chimeric search was added.
// Appends up to takeN rows (peptide, protein, matched fragments, scores -- one row per
// rank, including the empty "below minimum xcorr" rows the original always produced)
// to the four output vectors and returns how many it appended; 0 when nothing scored,
// the spectrum was filtered out, or max_index_runtime expired; -1 when preprocessing
// produced no Query (out-of-range charge, too few peaks); -2 when the index search
// failed or was cancelled. The original returned false for both negative cases.
// Never touches SearchSession.
//
// dToleranceMZ > 0 overrides the configured precursor tolerance for this search only
// (CometPreprocess::AdjustMassTol). tStart is the origin of the
// max_index_runtime budget; a default-constructed time_point means "now, after
// preprocessing" (the original behaviour), while the chimeric loop passes its own call
// start so the budget spans every candidate and iteration. pvRemovalBins, when
// non-null, receives the sorted, unique fragment-ion bins of the rank-1 PSM (every
// theoretical ion, flanks, observed-peak isotopes -- section 4.5 of the plan).
int CometSearchManager::SearchSingleSpectrumCore(const int takeN,
                                                 const int iPrecursorCharge,
                                                 const double dMZ,
                                                 const double dToleranceMZ,
                                                 double* pdMass,
                                                 double* pdInten,
                                                 const int iNumPeaks,
                                                 const std::chrono::high_resolution_clock::time_point tStart,
                                                 vector<string>& strReturnPeptide,
                                                 vector<string>& strReturnProtein,
                                                 vector<vector<Fragment>>& matchedFragments,
                                                 vector<CometScores>& scores,
                                                 std::vector<int>* pvRemovalBins)
{
   bool bSucceeded = true;
   const size_t uiRowsBefore = scores.size();

   if (pvRemovalBins != nullptr)
      pvRemovalBins->clear();

#ifdef RTS_TIMING
   using hrc = std::chrono::high_resolution_clock;
   using chus = std::chrono::microseconds;
   auto   tTimingStart     = hrc::now();
   auto   tTimingMark      = tTimingStart;
   long long llPreprocess  = 0;
   long long llRunSearch   = 0;
   long long llSort        = 0;
   long long llCalcSP      = 0;
   long long llCalcEValue  = 0;
   long long llCalcDeltaCn = 0;
   long long llCalcAScore  = 0;
   long long llResults     = 0;
#endif

   // Obtain the thread-local raw-data buffer managed by RtsScratch.
   // This avoids a per-spectrum new[]/delete[] of iArraySizeGlobal doubles
   // (~40 KB) while also ensuring the pool is initialised for this thread.
   // After PreprocessSingleSpectrumThreadLocal returns, the buffer holds
   // the binned sqrt-intensity spectrum needed for fragment-ion matching below.
   double* pdTmpSpectrum = CometPreprocess::GetRtsRawDataBuffer();

   // COMET_RTS_PROFILE (RtsProfile.h): this search's category and phase timer; no-ops when off.
   RtsProfile::Category() = (dToleranceMZ > 0.0) ? 1 : 0;
   if (RtsProfile::Enabled())
      RtsProfile::Add(RtsProfile::CALLS, 1);
   RtsProfile::Timer profileTotal(RtsProfile::TOTAL);
   RtsProfile::Timer profilePhase(RtsProfile::PREPROCESS);

   // Step 1: Preprocess into a thread-local Query* (does NOT touch session.queries)
#ifdef RTS_TIMING
   tTimingMark = hrc::now();
#endif
   Query* pQuery = CometPreprocess::PreprocessSingleSpectrumThreadLocal(
      iPrecursorCharge, dMZ, pdMass, pdInten, iNumPeaks, pdTmpSpectrum, dToleranceMZ);
   profilePhase.Next(RtsProfile::UNATTRIBUTED);   // preprocessing ends here; the phases after it have their own timers
#ifdef RTS_TIMING
   llPreprocess = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
#endif

   if (pQuery == nullptr)
   {
      return -1;
   }

/*
   // Validate the sparse matrix spectrum for pQuery is valid and not empty after preprocessing (e.g. all peaks filtered out).
   // first check if first dimension of ppSparseFastXcorrData is non-null
   bool bEmpty = true;
   int iMax = pQuery->_spectrumInfoInternal.iArraySize / SPARSE_MATRIX_SIZE;
   for (int i = 0; i < iMax; ++i)
   {
      if (pQuery->ppfSparseFastXcorrData[i] != nullptr)
      {
         bEmpty = false;
         break;
      }
   }
   if (!bEmpty)
   {
      printf("OK this spectrum is not empty\n");
   }
   else
      return false;
*/

   // Record per-query start time for iMaxIndexRunTime timeout (thread-safe; avoids writing to global).
   // The origin is the caller's call entry (one budget across all of a chimeric call's searches).
   pQuery->tSearchStart = tStart;

   // Step 3: Run the fragment index search on the thread-local Query*
   // This uses the new RunSearch(Query*) overload that allocates its own
   // pbDuplFragment and never touches session.queries or _ppbDuplFragmentArr.
#ifdef RTS_TIMING
   tTimingMark = hrc::now();
#endif
   {
      RtsProfile::Timer profileRun(RtsProfile::RUNSEARCH);
      bSucceeded = CometSearch::RunSearch(pQuery);
   }
   RtsProfile::Timer profileAfter(RtsProfile::UNATTRIBUTED);   // the phases after the search
#ifdef RTS_TIMING
   llRunSearch = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
#endif

   // RTS_CHIMERIC_DEBUG >= 2 (chimeric callers only): how many real candidates this search
   // scored, i.e. the real entries in the E-value histogram before GenerateXcorrDecoys()
   // pads it -- the quantity fragindex_histogram_fill raises (docs/20261106_FI_evalue_histogram_fill.md).
   if (pvRemovalBins != nullptr && ChimericDebugLevel() >= 2)
   {
      fprintf(stderr, "RTS_CHIMERIC_CAND z=%d scored=%d hist=%u\n",
         iPrecursorCharge, pQuery->iMatchPeptideCount, pQuery->uiHistogramCount);
   }

   FILE* fp = NULL;
   int iSize;
   int takeSearchResultsN;
   int iRemoveFlank = 0;      // chimeric removal-bin collection (Step 6); declared here, before
   int iRemoveIsotopes = 0;   // the first goto, so the jumps to cleanup_results cross no initializer

   if (!bSucceeded)
      goto cleanup_results;

   iSize = pQuery->iMatchPeptideCount;
   if (iSize > g_staticParams.options.iNumStored)
      iSize = g_staticParams.options.iNumStored;

   takeSearchResultsN = takeN;
   if (takeSearchResultsN > iSize)
      takeSearchResultsN = iSize;
   if (takeSearchResultsN < 0)
      takeSearchResultsN = 0;   // defensive: the public entry points reject topN < 1

   if (g_staticParams.options.iMaxIndexRunTime > 0)
   {
      auto tNow = std::chrono::high_resolution_clock::now();
      auto tElapsedTime = std::chrono::duration_cast<std::chrono::milliseconds>(tNow - pQuery->tSearchStart).count();
      if (tElapsedTime >= g_staticParams.options.iMaxIndexRunTime)
         goto cleanup_results;
   }

   profileAfter.Next(RtsProfile::AFTER_SORT);
#ifdef RTS_TIMING
   tTimingMark = hrc::now();
#endif
   if (iSize > 1)
   {
      // Only a prefix needs to be fully, correctly sorted -- the rest of
      // _pResults[0, iSize) never gets read again this call:
      //  - the output-extraction loop below only reads [0, takeSearchResultsN)
      //  - CalculateSP() only reads [0, takeSearchResultsN) (CometPostAnalysis.cpp:498)
      //  - CalculateEValue() does not depend on sort order at all -- dExpect is a
      //    pure function of each entry's own fXcorr (CometPostAnalysis.cpp:1403-1430)
      //  - CalculateDeltaCn() -> CalculateDeltaCnsAndRank() walks up to
      //    iNumPeptideOutputLines + 1 entries and DOES depend on adjacency-based
      //    sort order to compute delta-Cn/rank correctly for the entries actually
      //    returned (CometPostAnalysis.cpp:269-363) -- this is the binding
      //    constraint whenever it exceeds takeSearchResultsN.
      // iNumStored is already >= iNumPeptideOutputLines + 1 (enforced at
      // CometSearchManager.cpp:1393-1395), so clamping to iSize (<= iNumStored)
      // can only shrink the bound when the search itself found fewer than
      // iNumPeptideOutputLines + 1 candidates -- never invalidate it.
      int iSortBound = takeSearchResultsN;
      if (g_staticParams.options.iNumPeptideOutputLines + 1 > iSortBound)
         iSortBound = g_staticParams.options.iNumPeptideOutputLines + 1;
      if (iSortBound > iSize)
         iSortBound = iSize;

      std::partial_sort(pQuery->_pResults, pQuery->_pResults + iSortBound,
         pQuery->_pResults + iSize, CometPostAnalysis::SortFnXcorr);
   }
#ifdef RTS_TIMING
   llSort = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
#endif

   // Step 4: Post-analysis using Query* overloads (no session.queries access)
   if (pQuery->iMatchPeptideCount > 0)
   {
      if (g_staticParams.options.iMaxIndexRunTime > 0)
      {
         auto tNow = std::chrono::high_resolution_clock::now();
         auto tElapsedTime = std::chrono::duration_cast<std::chrono::milliseconds>(tNow - pQuery->tSearchStart).count();
         if (tElapsedTime >= g_staticParams.options.iMaxIndexRunTime)
            goto cleanup_results;
      }

#ifdef RTS_TIMING
      tTimingMark = hrc::now();
#endif
      profileAfter.Next(RtsProfile::AFTER_SP);
      CometPostAnalysis::CalculateSP(pQuery->_pResults, pQuery, takeSearchResultsN);
      profileAfter.Next(RtsProfile::AFTER_EVALUE);
#ifdef RTS_TIMING
      llCalcSP = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
      tTimingMark = hrc::now();
#endif

      if (g_staticParams.options.iMaxIndexRunTime > 0)
      {
         auto tNow = std::chrono::high_resolution_clock::now();
         auto tElapsedTime = std::chrono::duration_cast<std::chrono::milliseconds>(tNow - pQuery->tSearchStart).count();
         if (tElapsedTime >= g_staticParams.options.iMaxIndexRunTime)
            goto cleanup_results;
      }

      CometPostAnalysis::CalculateEValue(pQuery, false);
      profileAfter.Next(RtsProfile::AFTER_DELTACN);
#ifdef RTS_TIMING
      llCalcEValue = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
      tTimingMark = hrc::now();
#endif

      if (g_staticParams.options.iMaxIndexRunTime > 0)
      {
         auto tNow = std::chrono::high_resolution_clock::now();
         auto tElapsedTime = std::chrono::duration_cast<std::chrono::milliseconds>(tNow - pQuery->tSearchStart).count();
         if (tElapsedTime >= g_staticParams.options.iMaxIndexRunTime)
            goto cleanup_results;
      }

      CometPostAnalysis::CalculateDeltaCn(pQuery);
      profileAfter.Next(RtsProfile::UNATTRIBUTED);
#ifdef RTS_TIMING
      llCalcDeltaCn = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
#endif

      if ((g_staticParams.options.iPrintAScoreProScore == -1 || g_staticParams.options.iPrintAScoreProScore > 0)
         && pQuery->_pResults[0].cHasVariableMod == HasVariableModType_AScorePro)
      {
         bool bHasTerminalVariableMod = false;
         if (pQuery->_pResults[0].piVarModSites[pQuery->_pResults[0].usiLenPeptide] != 0
            || pQuery->_pResults[0].piVarModSites[pQuery->_pResults[0].usiLenPeptide + 1] != 0)
         {
            bHasTerminalVariableMod = true;
         }
         if (!bHasTerminalVariableMod)
         {
            if (g_staticParams.options.iMaxIndexRunTime > 0)
            {
               auto tNow = std::chrono::high_resolution_clock::now();
               auto tElapsedTime = std::chrono::duration_cast<std::chrono::milliseconds>(tNow - pQuery->tSearchStart).count();
               if (tElapsedTime >= g_staticParams.options.iMaxIndexRunTime)
                  goto cleanup_results;
            }

#ifdef RTS_TIMING
            tTimingMark = hrc::now();
#endif
            CometPostAnalysis::CalculateAScorePro(pQuery, g_AScoreInterface);
#ifdef RTS_TIMING
            llCalcAScore = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
#endif
         }
      }
   }
   else
   {
      goto cleanup_results;
   }

   if (g_cometStatus.IsCancel())
   {
      bSucceeded = false;
      goto cleanup_results;
   }

   if (g_staticParams.options.iMaxIndexRunTime > 0)
   {
      auto tNow = std::chrono::high_resolution_clock::now();
      auto tElapsedTime = std::chrono::duration_cast<std::chrono::milliseconds>(tNow - pQuery->tSearchStart).count();
      if (tElapsedTime >= g_staticParams.options.iMaxIndexRunTime)
         goto cleanup_results;
   }

   // Step 5: Open database file for protein name retrieval.
   // For indexed databases (FI_DB, PI_DB), names are served from the in-memory
   // g_pvProteinNameCache populated at init -- no file I/O per spectrum.
   // For FASTA_DB, we still need to open the file.
   //
   // In practice this FASTA_DB branch (and the matching one in Step 6 below) never
   // executes: RTS single-spectrum search doesn't support FASTA_DB at all, by design --
   // CometSearch::RunSearch(Query*) only handles FI_DB/PI_DB and returns false for
   // anything else, and this function's own bSucceeded check right after the RunSearch()
   // call above goes to cleanup_results before ever reaching here. Confirmed with Jimmy
   // 2026-08-22; see docs/20260819_fablereview.md's P5 write-up and
   // docs/RealTimeSearch.md's supported-DB-types summary. Left as dead code rather than
   // removed, since it costs nothing to keep and documents what *would* be needed if
   // FASTA_DB RTS support were ever added.
   profileAfter.Next(RtsProfile::AFTER_RESULTS);
#ifdef RTS_TIMING
   tTimingMark = hrc::now();
#endif
   if (g_staticParams.iDbType == DbType::FASTA_DB)
   {
      if ((fp = fopen(g_staticParams.databaseInfo.szDatabase, "rb")) == NULL)
      {
         string strErrorMsg = " Error - cannot read database file \"" + std::string(g_staticParams.databaseInfo.szDatabase)
            + "\" " + std::strerror(errno) + "\n.";
         logerr(strErrorMsg);
         bSucceeded = false;
         goto cleanup_results;
      }
   }

   // Step 6: Extract results from thread-local Query*
   strReturnPeptide.reserve(strReturnPeptide.size() + takeSearchResultsN);
   strReturnProtein.reserve(strReturnProtein.size() + takeSearchResultsN);
   matchedFragments.reserve(matchedFragments.size() + takeSearchResultsN);
   scores.reserve(scores.size() + takeSearchResultsN);

   // Reused across results (this call) and across spectra (this thread) instead of
   // being declared fresh per result -- see docs/20260714_rtspostprocessing.md
   // finding 5. This function is the RTS single-spectrum entry point only (never
   // called from the batch multi-threaded path), so thread_local is safe here.
   thread_local std::vector<string> tl_vProteinTargets;
   thread_local std::vector<string> tl_vProteinDecoys;

   // Removal-bin collection for the chimeric loop (docs/20261105_RTSchimeric.md section
   // 4.5), rank-1 row only: the bin of EVERY theoretical ion the loop below enumerates
   // (matched or not -- an unmatched bin is a no-op to remove and the complete set is what
   // mango_search_wrapper.py validated), +/- iRemoveFlank bins (xcorr credits flanking
   // bins at half weight when theoretical_fragment_ions = 0), plus the +1..+N 13C bins of
   // ions that have an observed peak, computed from that peak's m/z (never from the
   // theoretical m/z of an ion that matched nothing). tl_mBinObservedMz maps a bin to the
   // most intense raw peak in it; built once per call, only when a caller asked for bins.
   thread_local ChimericObservedPeakMap tl_mBinObservedMz;   // bin -> (m/z, intensity)
   if (pvRemovalBins != nullptr)
   {
      // Remove what the scorer credited: with theoretical_fragment_ions = 0 the xcorr array gives
      // each bin half the signal of its two neighbours (CometPreprocess's flanking-peaks step), so
      // a matched ion is also credited for peaks one bin either side; with 1 it is not.
      iRemoveFlank = (g_staticParams.ionInformation.iTheoreticalFragmentIons == 0) ? 1 : 0;
      iRemoveIsotopes = g_staticParams.options.iChimericRemoveIsotopes;

      tl_mBinObservedMz.clear();
      for (int i = 0; i < iNumPeaks; ++i)
      {
         // Same validity test preprocessing applies (a peak with a non-positive/non-finite m/z or a
         // non-finite intensity is absent): the first chimeric iteration hands this the caller's
         // own arrays, not a filtered copy, so a NaN m/z must not reach BIN() here.
         if (!(std::isfinite(pdMass[i]) && pdMass[i] > 0.0 && std::isfinite(pdInten[i])) || pdInten[i] <= 0.0)
            continue;
         const int iBin = BIN(pdMass[i]);
         auto it = tl_mBinObservedMz.find(iBin);
         if (it == tl_mBinObservedMz.end())
            tl_mBinObservedMz.emplace(iBin, std::make_pair(pdMass[i], pdInten[i]));
         else if (pdInten[i] > it->second.second)
            it->second = std::make_pair(pdMass[i], pdInten[i]);
      }
   }
   for (int iWhichResult = 0; iWhichResult < takeSearchResultsN; ++iWhichResult)
   {
      CometScores score;
      score.iCharge = iPrecursorCharge;
      score.iIteration = 0;   // the chimeric loop overwrites this on the rows it keeps
      score.iRank = iWhichResult;
      score.dCn = 0;
      score.xCorr = g_staticParams.options.dMinimumXcorr;
      score.matchedIons = 0;
      score.totalIons = 0;
      score.dAScorePro = 0;
      score.sAScoreProSiteScores.clear();
      std::string eachStrReturnPeptide;
      std::string eachStrReturnProtein;
      vector<Fragment> eachMatchedFragments;

      if (iSize > 0 && pQuery->_pResults[iWhichResult].fXcorr > g_staticParams.options.dMinimumXcorr
         && pQuery->_pResults[iWhichResult].usiLenPeptide > 0)
      {
         Results* pOutput = pQuery->_pResults;

         // Set return values for peptide sequence, protein, xcorr and E-value
         eachStrReturnPeptide = std::string(1, pOutput[iWhichResult].cPrevAA) + ".";

         // n-term variable mod
         if (pOutput[iWhichResult].piVarModSites[pOutput[iWhichResult].usiLenPeptide] != 0)
         {
            char szMod[32];
            snprintf(szMod, sizeof(szMod), "n[%.4f]", pOutput[iWhichResult].pdVarModSites[pOutput[iWhichResult].usiLenPeptide]);
            eachStrReturnPeptide += szMod;
         }

         for (int i = 0; i < pOutput[iWhichResult].usiLenPeptide; ++i)
         {
            eachStrReturnPeptide += pOutput[iWhichResult].szPeptide[i];

            if (pOutput[iWhichResult].piVarModSites[i] != 0)
            {
               char szMod[32];
               snprintf(szMod, sizeof(szMod), "[%.4f]", pOutput[iWhichResult].pdVarModSites[i]);
               eachStrReturnPeptide += szMod;
            }
         }

         // c-term variable mod
         if (pOutput[iWhichResult].piVarModSites[pOutput[iWhichResult].usiLenPeptide + 1] != 0)
         {
            char szMod[32];
            snprintf(szMod, sizeof(szMod), "c[%.4f]", pOutput[iWhichResult].pdVarModSites[pOutput[iWhichResult].usiLenPeptide + 1]);
            eachStrReturnPeptide += szMod;
         }
         eachStrReturnPeptide += "." + std::string(1, pOutput[iWhichResult].cNextAA);

         // Protein name retrieval.
         // Indexed DB (FI_DB, PI_DB): look up the in-memory cache built at init time.
         // FASTA_DB: seek and read from the file handle opened above.
         int iLenDecoyPrefix = (int)strlen(g_staticParams.szDecoyPrefix);

         tl_vProteinTargets.clear();
         tl_vProteinDecoys.clear();
         std::vector<string>& vProteinTargets = tl_vProteinTargets;
         std::vector<string>& vProteinDecoys = tl_vProteinDecoys;

         if (g_staticParams.iDbType != DbType::FASTA_DB)
         {
            comet_fileoffset_t lEntry = pOutput[iWhichResult].lProteinFilePosition;
            int iPrintDuplicateProteinCt = 0;

            // An internal (pseudo-reverse) decoy hit -- decoy_search = 1, PI_DB's
            // AnalyzePeptideIndex() reversal and, once supported, FI_DB's too -- carries
            // the TARGET's protein-list row (StorePeptideI() routes it to
            // pWhichDecoyProtein with the same lProteinFilePosition; see also
            // docs/20260914_FI_internal_decoys.md Section 4.5). Its protein names
            // therefore never carry the decoy prefix, so classifying by name alone
            // (the only test here before this fix) reported every internal decoy as a
            // target -- the reversed peptide reached the C# layer indistinguishable from
            // a real identification. The decoy-string loop below prepends the prefix only
            // when it isn't already present, so FASTA-level decoy names from a
            // target-decoy index are not double-prefixed.
            //
            // Walk the two per-result protein-bucket lists separately, exactly as
            // GetProteinNameString() does: a row can carry BOTH (CheckDuplicateI() merges a
            // self-palindromic internal decoy into its identical target, attaching the
            // decoy bucket to pWhichDecoyProtein while pWhichProtein keeps the target's),
            // and that row must report the target names bare and the decoy names prefixed.
            // Within each bucket a name that already carries the prefix (a FASTA-level decoy
            // from a target-decoy index) still goes to the decoy list. The legacy single
            // lProteinFilePosition row is used only when both lists are empty.
            // max_duplicate_proteins caps the ADDITIONAL names: the first resolved name is
            // always reported (max_duplicate_proteins = 0 -> exactly one protein), then the cap
            // applies across both lists -- same count/break semantics as the single loop this
            // replaced, which appended a name before testing the cap.
            // protein-scoped terminal mod on this PSM -> only proteins where the peptide is at that terminus
            const unsigned char ucTermMask = CometMassSpecUtils::ProteinTermContextMask(
               pOutput[iWhichResult].piVarModSites, pOutput[iWhichResult].usiLenPeptide);

            auto resolveBucket = [&](comet_fileoffset_t lBucket, bool bDecoyList)
            {
               if (lBucket < 0 || (size_t)lBucket >= g_pvProteinsList.size())
                  return;

               ProteinsListCSR::Row row = g_pvProteinsList.at(lBucket);
               for (size_t j = 0; j < row.size(); ++j)
               {
                  if (iPrintDuplicateProteinCt > 0
                     && iPrintDuplicateProteinCt >= g_staticParams.options.iMaxDuplicateProteins)
                  {
                     break;
                  }

                  if (!ProteinsListCSR::flagsSatisfy(row.flags(j), ucTermMask))
                     continue;

                  const unsigned int* itProt = &row[j];
                  if (*itProt >= g_pvProteinNameCache.size())   // rows hold name-section ordinals (Phase 4)
                     continue;

                  const string& sName = g_pvProteinNameCache[*itProt];
                  if (bDecoyList || !strncmp(sName.c_str(), g_staticParams.szDecoyPrefix, iLenDecoyPrefix))
                     vProteinDecoys.push_back(sName);
                  else
                     vProteinTargets.push_back(sName);

                  iPrintDuplicateProteinCt++;
               }
            };

            if (pOutput[iWhichResult].pWhichProtein.empty() && pOutput[iWhichResult].pWhichDecoyProtein.empty())
            {
               resolveBucket(lEntry, false);
            }
            else
            {
               for (const auto& protEntry : pOutput[iWhichResult].pWhichProtein)
                  resolveBucket(protEntry.lWhichProtein, false);
               for (const auto& protEntry : pOutput[iWhichResult].pWhichDecoyProtein)
                  resolveBucket(protEntry.lWhichProtein, true);
            }
         }
         else
         {
            // Non-indexed (FASTA) path: read protein names from the open file handle.
            // Dead in practice -- see Step 5's comment above for why FASTA_DB never
            // reaches this function's body at all.
            char szProteinName[WIDTH_REFERENCE];
            int iPrintDuplicateProteinCt = 0;

            if (pOutput[iWhichResult].pWhichProtein.size() > 0)
            {
               for (auto itProt = pOutput[iWhichResult].pWhichProtein.begin(); itProt != pOutput[iWhichResult].pWhichProtein.end(); ++itProt)
               {
                  comet_fseek(fp, (*itProt).lWhichProtein, SEEK_SET);
                  if (fgets(szProteinName, WIDTH_REFERENCE, fp) == NULL)
                  {
                     // error
                  }
                  szProteinName[WIDTH_REFERENCE - 1] = '\0';
                  while (strlen(szProteinName) > 0
                     && (szProteinName[strlen(szProteinName) - 1] == '\n'
                        || szProteinName[strlen(szProteinName) - 1] == '\r'))
                  {
                     szProteinName[strlen(szProteinName) - 1] = '\0';
                  }
                  vProteinTargets.push_back(szProteinName);
                  iPrintDuplicateProteinCt++;
                  if (iPrintDuplicateProteinCt > g_staticParams.options.iMaxDuplicateProteins)
                     break;
               }
            }

            if (pOutput[iWhichResult].pWhichDecoyProtein.size() > 0)
            {
               for (auto itProt = pOutput[iWhichResult].pWhichDecoyProtein.begin(); itProt != pOutput[iWhichResult].pWhichDecoyProtein.end(); ++itProt)
               {
                  if (iPrintDuplicateProteinCt >= g_staticParams.options.iMaxDuplicateProteins)
                     break;
                  comet_fseek(fp, (*itProt).lWhichProtein, SEEK_SET);
                  if (fgets(szProteinName, WIDTH_REFERENCE, fp) == NULL)
                  {
                     // error
                  }
                  szProteinName[WIDTH_REFERENCE - 1] = '\0';
                  while (strlen(szProteinName) > 0
                     && (szProteinName[strlen(szProteinName) - 1] == '\n'
                        || szProteinName[strlen(szProteinName) - 1] == '\r'))
                  {
                     szProteinName[strlen(szProteinName) - 1] = '\0';
                  }
                  vProteinDecoys.push_back(szProteinName);
                  iPrintDuplicateProteinCt++;
               }
            }
         }

         // Build the protein string from targets and decoys
         bool bPrintDelim = false;
         for (auto itProt = vProteinTargets.begin(); itProt != vProteinTargets.end(); ++itProt)
         {
            if (bPrintDelim)
               eachStrReturnProtein += " ; ";
            else
               bPrintDelim = true;

            string sTmp = *itProt;
            std::replace(sTmp.begin(), sTmp.end(), ';', ',');
            eachStrReturnProtein += sTmp;
         }

         for (auto itProt = vProteinDecoys.begin(); itProt != vProteinDecoys.end(); ++itProt)
         {
            if (bPrintDelim)
               eachStrReturnProtein += " ; ";
            else
               bPrintDelim = true;

            string sTmp;
            if ((*itProt).compare(0, strlen(g_staticParams.szDecoyPrefix), g_staticParams.szDecoyPrefix) == 0)
               sTmp = *itProt;
            else
            {
               sTmp = g_staticParams.szDecoyPrefix;
               sTmp += *itProt;
            }

            std::replace(sTmp.begin(), sTmp.end(), ';', ',');
            eachStrReturnProtein += sTmp;
         }

         score.xCorr = pOutput[iWhichResult].fXcorr;
         score.dCn = pOutput[iWhichResult].fDeltaCn;
         score.dSp = pOutput[iWhichResult].fScoreSp;
         score.dExpect = pOutput[iWhichResult].dExpect;
         score.mass = pOutput[iWhichResult].dPepMass - PROTON_MASS;
         score.matchedIons = pOutput[iWhichResult].usiMatchedIons;
         score.totalIons = pOutput[iWhichResult].usiTotalIons;
         score.dAScorePro = pOutput[iWhichResult].fAScorePro;
         score.sAScoreProSiteScores = pOutput[iWhichResult].sAScoreProSiteScores;

         // Matched fragments and (result 0 of a chimeric call) the removal bins come from the
         // shared builder: the result's ladder and credited bins are rebuilt exactly as the
         // index path that scored it built them (docs/20261108_shared_bin_builder.md step 2).
         // This replaced a hand-maintained b/y conversion table and neutral-loss loop that had
         // drifted from the scorer: no scale_fragmentNL multi-loss peaks, no precursor
         // neutral-loss peaks, and earlier the z+1 offset and the use_NL_ions peaks.
         {
            const Results& res = pOutput[iWhichResult];
            const int iLenPeptide = res.usiLenPeptide;
            const CometSearch::IonRules eRules = (g_staticParams.iDbType == DbType::FI_DB)
               ? CometSearch::IonRules::FragmentIndex : CometSearch::IonRules::PeptideIndex;

            double pdAAforward[MAX_PEPTIDE_LEN];
            double pdAAreverse[MAX_PEPTIDE_LEN];
            int piPositionNLB[VMODS];
            int piPositionNLY[VMODS];
            int piCountNLB[VMODS][MAX_PEPTIDE_LEN];   // VMODS rows: PeptideIndex rules consider every mod
            int piCountNLY[VMODS][MAX_PEPTIDE_LEN];
            int piSites[MAX_PEPTIDE_LEN_P2];
            for (int i = 0; i < iLenPeptide + 2; ++i)
               piSites[i] = g_staticParams.variableModParameters.bVarModSearch ? res.piVarModSites[i] : 0;

            // Static protein-terminal masses follow the stored flanks: FI_DB and a PI_DB decoy
            // always added them, a PI_DB target on PI_DB -- the only PI type RTS searches.
            int iFoundVariableMod = CometSearch::BuildIonLadder(eRules, res.szPeptide, iLenPeptide, piSites,
               res.cPrevAA == '-', res.cNextAA == '-', pdAAforward, pdAAreverse,
               piPositionNLB, piPositionNLY, piCountNLB, piCountNLY, 0);

            // Thread-local scratch: the binned arrays (as XcorrScoreI() reads them) and the
            // dedup buffer, sized like the search's own pools.
            thread_local std::vector<unsigned int> tl_vBinnedIons;
            thread_local std::vector<unsigned int> tl_vBinnedPrecursorNL;
            thread_local std::unique_ptr<bool[]> tl_pbDuplFragment;
            thread_local size_t tl_uiDuplFragmentSize = 0;
            tl_vBinnedIons.resize((size_t)(MAX_FRAGMENT_CHARGE + 1) * NUM_ION_SERIES * MAX_PEPTIDE_LEN * (VMODS + 2));
            tl_vBinnedPrecursorNL.resize((size_t)MAX_PRECURSOR_NL_SIZE * (MAX_PRECURSOR_CHARGE + 1));
            if (tl_uiDuplFragmentSize < (size_t)g_staticParams.iArraySizeGlobal)
            {
               tl_pbDuplFragment.reset(new bool[(size_t)g_staticParams.iArraySizeGlobal]());
               tl_uiDuplFragmentSize = (size_t)g_staticParams.iArraySizeGlobal;
            }

            auto puiBinnedIons = reinterpret_cast<unsigned int(*)[NUM_ION_SERIES][MAX_PEPTIDE_LEN][VMODS + 2]>(tl_vBinnedIons.data());
            auto puiBinnedPrecursorNL = reinterpret_cast<unsigned int(*)[MAX_PRECURSOR_CHARGE + 1]>(tl_vBinnedPrecursorNL.data());

            eachMatchedFragments.reserve((size_t)(iLenPeptide - 1)
               * pQuery->_spectrumInfoInternal.usiMaxFragCharge
               * g_staticParams.ionInformation.iNumIonSeriesUsed);

            ResultIonVisitContext ctx;
            ctx.pvFragments = &eachMatchedFragments;
            ctx.pdTmpSpectrum = pdTmpSpectrum;
            ctx.pvRemovalBins = (pvRemovalBins != nullptr && iWhichResult == 0) ? pvRemovalBins : nullptr;
            ctx.iRemoveFlank = iRemoveFlank;
            ctx.iRemoveIsotopes = iRemoveIsotopes;
            ctx.pmObserved = &tl_mBinObservedMz;

            CometSearch::BuildBinnedIons(eRules, pQuery, iLenPeptide, pdAAforward, pdAAreverse,
               piPositionNLB, piPositionNLY, piCountNLB, piCountNLY, res.dPepMass,
               tl_pbDuplFragment.get(), puiBinnedIons, puiBinnedPrecursorNL,
               iFoundVariableMod, VisitResultIon, &ctx);
         }
      }
      else
      {
         eachStrReturnPeptide = "";
         eachStrReturnProtein = "";
         score.xCorr = -999;
         score.dSp = 0;
         score.dExpect = 999;
         score.mass = 0;
         score.matchedIons = 0;
         score.totalIons = 0;
         score.dAScorePro = 0;
         score.dCn = 0;
         score.sAScoreProSiteScores.clear();
      }

      if (false)  // set to true to enable debug mass check
      {
         // Compare peptide against input mz/charge mass
         double dCalcPepMass = g_staticParams.precalcMasses.dNtermProton + g_staticParams.precalcMasses.dCtermOH2Proton - PROTON_MASS;
         for (int i = 0; i < pQuery->_pResults[0].usiLenPeptide; ++i)
         {
            dCalcPepMass += g_staticParams.massUtility.pdAAMassParent[pQuery->_pResults[0].szPeptide[i]];
            if (g_staticParams.variableModParameters.bVarModSearch)
               if (pQuery->_pResults[0].piVarModSites[i] != 0)
                  dCalcPepMass += pQuery->_pResults[0].pdVarModSites[i];
         }
         if (g_staticParams.variableModParameters.bVarModSearch)
         {
            // n-term mod
            if (pQuery->_pResults[0].piVarModSites[pQuery->_pResults[0].usiLenPeptide] != 0)
               dCalcPepMass += pQuery->_pResults[0].pdVarModSites[pQuery->_pResults[0].usiLenPeptide];
            // c-term mod
            if (pQuery->_pResults[0].piVarModSites[pQuery->_pResults[0].usiLenPeptide + 1] != 0)
               dCalcPepMass += pQuery->_pResults[0].pdVarModSites[pQuery->_pResults[0].usiLenPeptide + 1];
         }
      }

      strReturnPeptide.push_back(eachStrReturnPeptide);
      strReturnProtein.push_back(eachStrReturnProtein);
      matchedFragments.push_back(eachMatchedFragments);
      scores.push_back(score);
   }

   if (pvRemovalBins != nullptr && !pvRemovalBins->empty())
   {
      std::sort(pvRemovalBins->begin(), pvRemovalBins->end());
      pvRemovalBins->erase(std::unique(pvRemovalBins->begin(), pvRemovalBins->end()), pvRemovalBins->end());
   }
#ifdef RTS_TIMING
   llResults = std::chrono::duration_cast<chus>(hrc::now() - tTimingMark).count();
#endif

cleanup_results:

#ifdef RTS_TIMING
   {
      long long llTotal = std::chrono::duration_cast<chus>(hrc::now() - tTimingStart).count();
      printf("TIMING\t%.4f\t%d\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\n",
             dMZ, iPrecursorCharge,
             llPreprocess, llRunSearch, llSort, llCalcSP, llCalcEValue, llCalcDeltaCn, llCalcAScore, llResults, llTotal);
   }
#endif

   // Clean up the thread-local Query* - its destructor frees spectral memory
   // (pfFastXcorrData, pfFastXcorrDataNL, etc.)
   // The _pResults and _pDecoys arrays were allocated by PreprocessSingleSpectrumCore.
   if (fp != NULL)
      fclose(fp);

   delete pQuery;
   // pdTmpSpectrum is owned by the thread-local RtsScratch pool; do not delete.

   return bSucceeded ? (int)(scores.size() - uiRowsBefore) : -2;
}


// Drops from the parallel (vMass, vInten) peak arrays every peak whose BIN() is in
// vBins (sorted, unique). Peaks are removed, not zeroed, so minimum_peaks and AScorePro
// see the true remaining spectrum (docs/20261105_RTSchimeric.md section 4.5).
static void RemovePeaksInBins(std::vector<double>& vMass,
                              std::vector<double>& vInten,
                              const std::vector<int>& vBins)
{
   size_t uiOut = 0;
   for (size_t i = 0; i < vMass.size(); ++i)
   {
      if (!std::binary_search(vBins.begin(), vBins.end(), BIN(vMass[i])))
      {
         vMass[uiOut] = vMass[i];
         vInten[uiOut] = vInten[i];
         ++uiOut;
      }
   }
   vMass.resize(uiOut);
   vInten.resize(uiOut);
}


// Opt-in trace of the chimeric loop on stderr, the same env-var pattern as
// COMET_PRELOAD_BENCHMARK; read once per process. RTS_CHIMERIC_DEBUG=1: one line per
// iteration (best PSM, decision, peaks removed). 2: additionally an "RTS_CHIMERIC_ITER"
// marker per iteration, per candidate search its real-candidate count ("RTS_CHIMERIC_CAND")
// and, for every kept PSM, its matched-fragment bins and the full removal-bin set
// ("RTS_CHIMERIC_DETAIL"), which the removal-validation analysis
// (docs/20261105_RTSchimeric.md section 7.3) pairs across iterations; run single-threaded
// so the lines of one call stay together. The E-value fit / histogram of each search is
// COMET_EVALUE_TRACE (CometPostAnalysis.cpp), which works on every search path.
static int ChimericDebugLevel()
{
   static const int iLevel = (getenv("RTS_CHIMERIC_DEBUG") != nullptr) ? atoi(getenv("RTS_CHIMERIC_DEBUG")) : 0;
   return iLevel;
}


// The validated candidate list of a chimeric call: vCand receives vPrecursors without its
// invalid entries and exact duplicates, in the caller's order, each with its effective
// tolerance (its own, else dPrecursorToleranceMZ, else 0 = the configured tolerance).
static void NormalizeChimericCandidates(const std::vector<PrecursorCandidate>& vPrecursors,
                                        const double dPrecursorToleranceMZ,
                                        std::vector<PrecursorCandidate>& vCand)
{
   // Candidate list: drop invalid candidates and exact duplicates, keep everything else in
   // the caller's order. Candidates whose mass lies above the index's range are skipped
   // per iteration below (decision 8) rather than here, so the trace can report them.
   //
   // Precursor merging is left to the caller (2026-11-08): only a candidate identical to an
   // earlier one -- same charge, same m/z, same effective tolerance, so the same search -- is
   // dropped. The earlier rule merged same-charge candidates whose m/z lay within the incoming
   // candidate's search tolerance: it depended on list order (a kept candidate's window need
   // not cover a dropped one's precursor) and merged genuinely different precursors under a
   // wide tolerance. Whatever builds the list knows the instrument's mass accuracy; a near-
   // duplicate costs one extra search and cannot cause a duplicate row (one row per iteration).
   std::vector<PrecursorCandidate> vValid;
   vValid.reserve(vPrecursors.size());
   for (const PrecursorCandidate& cand : vPrecursors)
   {
      // Invalid candidates are dropped, not fatal: one bad entry from a mixed candidate source
      // must not sink the rest. A non-finite or non-positive m/z would otherwise reach
      // preprocessing (the mass gate below is NaN-safe too, and so is the preprocess core).
      if (cand.iCharge < 1 || !(std::isfinite(cand.dMZ) && cand.dMZ > 0.0))
         continue;
      PrecursorCandidate candKept = cand;
      candKept.dToleranceMZ = (cand.dToleranceMZ > 0.0) ? cand.dToleranceMZ : dPrecursorToleranceMZ;
      if (!(candKept.dToleranceMZ > 0.0))
         candKept.dToleranceMZ = 0.0;   // the configured tolerance (NaN / negative / -0.0 normalized)
      vValid.push_back(candKept);
   }

   // Exact duplicates by sorting indices on (charge, m/z, tolerance), then (index) so the
   // first occurrence is the one kept: O(n log n) for any list size.
   std::vector<size_t> vOrder(vValid.size());
   for (size_t i = 0; i < vOrder.size(); ++i)
      vOrder[i] = i;
   std::sort(vOrder.begin(), vOrder.end(), [&vValid](size_t a, size_t b)
   {
      const PrecursorCandidate& x = vValid[a];
      const PrecursorCandidate& y = vValid[b];
      if (x.iCharge != y.iCharge) return x.iCharge < y.iCharge;
      if (x.dMZ != y.dMZ) return x.dMZ < y.dMZ;
      if (x.dToleranceMZ != y.dToleranceMZ) return x.dToleranceMZ < y.dToleranceMZ;
      return a < b;
   });
   std::vector<char> vbDuplicate(vValid.size(), 0);
   for (size_t k = 1; k < vOrder.size(); ++k)
   {
      const PrecursorCandidate& prev = vValid[vOrder[k - 1]];
      const PrecursorCandidate& cur = vValid[vOrder[k]];
      if (cur.iCharge == prev.iCharge && cur.dMZ == prev.dMZ && cur.dToleranceMZ == prev.dToleranceMZ)
         vbDuplicate[vOrder[k]] = 1;
   }

   vCand.clear();
   vCand.reserve(vValid.size());
   for (size_t i = 0; i < vValid.size(); ++i)
   {
      if (!vbDuplicate[i])
         vCand.push_back(vValid[i]);
   }
}


// Chimeric-spectrum search over an explicit precursor-candidate list. See
// docs/20261105_RTSchimeric.md sections 4.4-4.8 for the design; ICometSearchManager for
// the contract. Each iteration searches the current (reduced) peak list once per
// candidate through SearchSingleSpectrumCore(), keeps the best rank-1 PSM (lowest
// E-value, ties by xcorr), reports it if it passes dMaxExpect, removes its fragment bins
// and goes again. Everything mutable is per call / per thread; g_staticParams is only read.
bool CometSearchManager::DoSingleSpectrumSearchChimeric(const std::vector<PrecursorCandidate>& vPrecursors,
                                                        const double dPrecursorToleranceMZ,
                                                        const double dMaxExpect,
                                                        const int iMaxPeptidesPerSpectrum,
                                                        const int iTopN,
                                                        double* pdMass,
                                                        double* pdInten,
                                                        const int iNumPeaks,
                                                        vector<string>& strReturnPeptide,
                                                        vector<string>& strReturnProtein,
                                                        vector<vector<Fragment>>& matchedFragments,
                                                        vector<CometScores>& scores,
                                                        bool& bIncomplete)
{
   // bIncomplete (CometInterfaces.h): set when the call stops before its normal end -- the
   // max_index_runtime budget ran out (return true), or the search was cancelled / an index
   // search failed (return false). Rows already appended are complete iterations and are kept.
   bIncomplete = false;

   // A NaN dMaxExpect would pass every E-value (each "dExpect > dMaxExpect" is false), so it
   // is rejected like the other invalid arguments; +inf is allowed and means no cutoff.
   if (iNumPeaks <= 0 || vPrecursors.empty() || iMaxPeptidesPerSpectrum <= 0 || iTopN < 1 || std::isnan(dMaxExpect))
      return false;

   if (!InitializeSingleSpectrumSearch())
      return false;

   const auto tStart = std::chrono::high_resolution_clock::now();

   std::vector<PrecursorCandidate> vCand;
   NormalizeChimericCandidates(vPrecursors, dPrecursorToleranceMZ, vCand);
   if (vCand.empty())
      return false;

   bool bAllRejected = false;   // (the plain search's false for a rejected spectrum; this entry point reports true)
   return RunChimericLoop(vCand.data(), vCand.size(), dMaxExpect, iMaxPeptidesPerSpectrum, iTopN,
      pdMass, pdInten, iNumPeaks, tStart,
      strReturnPeptide, strReturnProtein, matchedFragments, scores, bIncomplete, bAllRejected);
}


// Two-stage chimeric search (after reSpect, Shteynberg et al., J Am Soc Mass Spectrom 2015,
// 26:1837): iteration 0 searches vPrimary -- normally the instrument's precursor m/z and charge
// at the configured tolerance -- and, when its best PSM passes dMaxExpect, removes that
// peptide's fragment bins. Every later iteration searches vSecondary instead: what else was
// co-isolated has no known precursor m/z or charge, so the caller passes the isolation window
// (its center m/z, each charge to try, the half-width as the tolerance). Later iterations are
// held to dMaxExpectSecondary. When iteration 0 reports nothing the call ends, unless
// bSearchSecondaryWithoutPrimary is set: then vSecondary is searched on the unchanged spectrum
// (that still counts as iteration 1, so CometScores::iIteration always tells the two stages
// apart, and at most iMaxPeptidesPerSpectrum - 1 peptides can then be reported).
bool CometSearchManager::DoSingleSpectrumSearchChimericTwoStage(const std::vector<PrecursorCandidate>& vPrimary,
                                                                const std::vector<PrecursorCandidate>& vSecondary,
                                                                const double dPrecursorToleranceMZ,
                                                                const double dMaxExpect,
                                                                const double dMaxExpectSecondary,
                                                                const bool bSearchSecondaryWithoutPrimary,
                                                                const int iMaxPeptidesPerSpectrum,
                                                                const int iTopN,
                                                                double* pdMass,
                                                                double* pdInten,
                                                                const int iNumPeaks,
                                                                vector<string>& strReturnPeptide,
                                                                vector<string>& strReturnProtein,
                                                                vector<vector<Fragment>>& matchedFragments,
                                                                vector<CometScores>& scores,
                                                                bool& bIncomplete)
{
   bIncomplete = false;

   if (iNumPeaks <= 0 || vPrimary.empty() || iMaxPeptidesPerSpectrum <= 0 || iTopN < 1
      || std::isnan(dMaxExpect) || std::isnan(dMaxExpectSecondary))
   {
      return false;
   }

   if (!InitializeSingleSpectrumSearch())
      return false;

   const auto tStart = std::chrono::high_resolution_clock::now();

   std::vector<PrecursorCandidate> vCandPrimary;
   std::vector<PrecursorCandidate> vCandSecondary;
   NormalizeChimericCandidates(vPrimary, dPrecursorToleranceMZ, vCandPrimary);
   NormalizeChimericCandidates(vSecondary, dPrecursorToleranceMZ, vCandSecondary);
   if (vCandPrimary.empty())
      return false;

   // No usable secondary candidate: only the primary stage can run.
   const int iMaxIterations = vCandSecondary.empty() ? 1 : iMaxPeptidesPerSpectrum;

   bool bAllRejected = false;
   return RunChimericLoop(vCandPrimary.data(), vCandPrimary.size(), dMaxExpect, iMaxIterations, iTopN,
      pdMass, pdInten, iNumPeaks, tStart,
      strReturnPeptide, strReturnProtein, matchedFragments, scores, bIncomplete, bAllRejected,
      vCandSecondary.empty() ? nullptr : vCandSecondary.data(), vCandSecondary.size(),
      dMaxExpectSecondary, bSearchSecondaryWithoutPrimary);
}


// The iteration loop shared by both public searches (docs/20261105_RTSchimeric.md section 12):
// DoSingleSpectrumSearchChimeric() calls it with its validated candidate list, and
// DoSingleSpectrumSearchMultiResults() -- the plain search -- with one candidate, one iteration,
// no E-value cutoff and its topN. vCand is already validated and free of duplicates; tStart is the
// call-entry origin of the max_index_runtime budget. Returns the public chimeric return value;
// bAllRejected is set when iteration 0 searched nothing because every candidate was rejected (mass
// above the index range, or preprocessing built no Query), which the plain search reports as false
// and the chimeric one as true with no rows.
//
// Two-stage form (DoSingleSpectrumSearchChimericTwoStage()): with pCandLater set, iteration 0
// searches pCand against dMaxExpect and every later iteration searches pCandLater against
// dMaxExpectLater; bContinueWithoutFirst lets the later list be searched, on the unchanged
// spectrum, when iteration 0 reported nothing.
bool CometSearchManager::RunChimericLoop(const PrecursorCandidate* pCand,
                                         const size_t uiNumCand,
                                         const double dMaxExpect,
                                         const int iMaxPeptidesPerSpectrum,
                                         const int iTopN,
                                         double* pdMass,
                                         double* pdInten,
                                         const int iNumPeaks,
                                         const std::chrono::high_resolution_clock::time_point tStart,
                                         vector<string>& strReturnPeptide,
                                         vector<string>& strReturnProtein,
                                         vector<vector<Fragment>>& matchedFragments,
                                         vector<CometScores>& scores,
                                         bool& bIncomplete,
                                         bool& bAllRejected,
                                         const PrecursorCandidate* pCandLater,
                                         const size_t uiNumCandLater,
                                         const double dMaxExpectLater,
                                         const bool bContinueWithoutFirst)
{
   bAllRejected = false;
   const int iDebug = ChimericDebugLevel();
   const bool bDebug = (iDebug >= 1);

   // The peak list each iteration searches. Iteration 0 searches the caller's own arrays,
   // exactly as DoSingleSpectrumSearchMultiResults() does: the search never writes to them
   // (the C# host pins them), and preprocessing itself skips invalid peaks. Only peak removal
   // changes a list, so a working copy is built lazily -- after iteration 0 has a winner and
   // only if another iteration will run -- and not at all for a call that stops after one
   // iteration (maxPeptides 1, or nothing found). Thread-local so the buffers are reused
   // across spectra on this thread. The copy leaves out peaks whose m/z is not a positive
   // finite number or whose intensity is not finite (exactly the peaks preprocessing treats
   // as absent), so RemovePeaksInBins() never converts a NaN or infinite mass to a bin.
   // Zero-intensity peaks stay: they count toward minimum_peaks in preprocessing.
   thread_local std::vector<double> tl_vMass;
   thread_local std::vector<double> tl_vInten;
   bool bWorkingCopy = false;
   double* pdSearchMass = pdMass;
   double* pdSearchInten = pdInten;
   int iSearchPeaks = iNumPeaks;
   auto BuildWorkingCopy = [&]()
   {
      tl_vMass.clear();
      tl_vInten.clear();
      tl_vMass.reserve(iNumPeaks);
      tl_vInten.reserve(iNumPeaks);
      for (int i = 0; i < iNumPeaks; ++i)
      {
         if (std::isfinite(pdMass[i]) && pdMass[i] > 0.0 && std::isfinite(pdInten[i]))
         {
            tl_vMass.push_back(pdMass[i]);
            tl_vInten.push_back(pdInten[i]);
         }
      }
      bWorkingCopy = true;
   };

   // Per-candidate outputs and the best-of-iteration they are moved into.
   vector<string> vPep;
   vector<string> vProt;
   vector<vector<Fragment>> vFrag;
   vector<CometScores> vSc;
   std::vector<int> vBins;

   // max_index_runtime is one budget for the whole call, measured from tStart -- the same
   // origin and clock the core's own checks use. An expired core search returns 0 rows,
   // indistinguishable from "nothing scored", so the loop checks the budget itself: before
   // each candidate (nothing is preprocessed after expiry) and after each core call, ahead
   // of the 0-row skip. Before 2026-11-08 the only check sat after that skip, so an
   // expired budget never ended the loop: every remaining candidate was still searched and
   // a whole extra iteration ran.
   auto BudgetExpired = [&]() -> bool
   {
      if (g_staticParams.options.iMaxIndexRunTime <= 0)
         return false;
      auto tElapsed = std::chrono::duration_cast<std::chrono::milliseconds>(
         std::chrono::high_resolution_clock::now() - tStart).count();
      return tElapsed >= g_staticParams.options.iMaxIndexRunTime;
   };

   for (int iIteration = 0; iIteration < iMaxPeptidesPerSpectrum; ++iIteration)
   {
      bool bHaveBest = false;
      bool bBudgetExhausted = false;
      // The best candidate's whole block of rows (up to iTopN: its ranks 0..), not just rank 0.
      vector<string> vBestPep;
      vector<string> vBestProt;
      vector<vector<Fragment>> vBestFrag;
      vector<CometScores> vBestSc;
      CometScores scBest;          // vBestSc[0]: what the candidates compete on
      std::vector<int> vBestBins;
      int iCandidatesSearched = 0;
      // The last iteration needs no removal bins: nothing is searched after it.
      const bool bLastIteration = (iIteration + 1 >= iMaxPeptidesPerSpectrum);

      if (iDebug >= 2)
         fprintf(stderr, "RTS_CHIMERIC_ITER %d\n", iIteration);

      // Two-stage form: the later list and its cutoff from iteration 1 on.
      const bool bLaterStage = (iIteration > 0 && pCandLater != nullptr);
      const PrecursorCandidate* pIterCand = bLaterStage ? pCandLater : pCand;
      const size_t uiIterNumCand = bLaterStage ? uiNumCandLater : uiNumCand;
      const double dIterMaxExpect = bLaterStage ? dMaxExpectLater : dMaxExpect;

      size_t uiRejected = 0;      // candidates this iteration that were rejected rather than searched
      for (size_t uiCand = 0; uiCand < uiIterNumCand; ++uiCand)
      {
         const PrecursorCandidate& cand = pIterCand[uiCand];
         if (BudgetExpired())
         {
            bBudgetExhausted = true;
            bIncomplete = true;
            break;
         }

         // Protonated mass, gated exactly as DoSingleSpectrumSearchMultiResults() gates it: only
         // above dPeptideMassHigh (decision 8). There is no lower bound: with an isotope error or
         // a wide m/z tolerance a precursor just below dPeptideMassLow can still match a peptide
         // inside the range, and one that cannot simply finds nothing.
         const double dMH = MzToMh(cand.dMZ, cand.iCharge);
         if (std::isnan(dMH) || dMH > g_staticParams.options.dPeptideMassHigh)
         {
            ++uiRejected;
            continue;   // decision 8: silently skipped (a NaN mass too; explicit isnan, see 2849)
         }

         // candidates arrive normalized: dToleranceMZ is already the effective per-candidate tolerance (0 = configured)
         const double dTol = (cand.dToleranceMZ > 0.0) ? cand.dToleranceMZ : 0.0;

         vPep.clear();
         vProt.clear();
         vFrag.clear();
         vSc.clear();
         const int iRows = SearchSingleSpectrumCore(iTopN, cand.iCharge, cand.dMZ, dTol,
            pdSearchMass, pdSearchInten, iSearchPeaks, tStart,
            vPep, vProt, vFrag, vSc, bLastIteration ? nullptr : &vBins);
         ++iCandidatesSearched;

         if (iRows == -2)
         {
            bIncomplete = true;        // index search cancelled or failed: earlier rows are kept
            return false;
         }

         if (iRows == -1)
            ++uiRejected;   // preprocessing built no Query (charge out of range, too few peaks, ...)

         // 0 rows: rejected input, nothing scored, below minimum xcorr -- or the budget ran
         // out inside the core, which then discards the truncated search (plan 4.8).
         if (iRows > 0 && !vPep[0].empty()
            && !std::isnan(vSc[0].dExpect)
            && (!bHaveBest
               || vSc[0].dExpect < scBest.dExpect
               || (vSc[0].dExpect == scBest.dExpect && vSc[0].xCorr > scBest.xCorr)))
         {
            bHaveBest = true;
            vBestPep.swap(vPep);
            vBestProt.swap(vProt);
            vBestFrag.swap(vFrag);
            vBestSc.swap(vSc);
            scBest = vBestSc[0];
            vBestBins.swap(vBins);
         }

         if (BudgetExpired())
         {
            bBudgetExhausted = true;
            bIncomplete = true;
            break;
         }
      }

      if (g_cometStatus.IsCancel())
      {
         bIncomplete = true;           // cancelled: earlier iterations' rows are kept
         return false;
      }

      if (iIteration == 0 && uiRejected == uiIterNumCand)
         bAllRejected = true;          // nothing was searched: the spectrum / precursors were rejected

      if (bDebug)
      {
         fprintf(stderr, "RTS_CHIMERIC iter=%d candidates=%d peaks=%zu best=%s z=%d expect=%.4g xcorr=%.4f bins=%zu %s%s\n",
            iIteration, iCandidatesSearched, (size_t)iSearchPeaks,
            bHaveBest ? vBestPep[0].c_str() : "-", bHaveBest ? scBest.iCharge : 0,
            bHaveBest ? scBest.dExpect : 0.0, bHaveBest ? scBest.xCorr : 0.0, vBestBins.size(),
            (!bHaveBest) ? "stop:no-psm" : (std::isnan(scBest.dExpect) || scBest.dExpect > dIterMaxExpect) ? "stop:expect" : "keep",
            bBudgetExhausted ? " budget-expired" : "");
      }

      // NaN-safe: a NaN E-value stops the loop instead of being reported.
      if (!bHaveBest || std::isnan(scBest.dExpect) || scBest.dExpect > dIterMaxExpect)
      {
         // Two-stage form: nothing reported from the first list, so nothing is removed and the
         // later list is searched on the unchanged spectrum.
         if (iIteration == 0 && pCandLater != nullptr && bContinueWithoutFirst
            && !bBudgetExhausted && !bLastIteration)
         {
            continue;
         }
         break;
      }

      if (iDebug >= 2)
      {
         // Matched-fragment bins of the kept PSM (an NL fragment's mass already has the loss
         // subtracted, so the same m/z formula applies) and the bins about to be removed.
         std::string sMatched;
         std::string sRemoved;
         char szBuf[32];
         for (const Fragment& frag : vBestFrag[0])
         {
            snprintf(szBuf, sizeof(szBuf), "%d,", BIN(MhToMz(frag.mass, frag.charge)));
            sMatched += szBuf;
         }
         for (int iBin : vBestBins)
         {
            snprintf(szBuf, sizeof(szBuf), "%d,", iBin);
            sRemoved += szBuf;
         }
         fprintf(stderr, "RTS_CHIMERIC_DETAIL iter=%d z=%d peptide=%s matched=%s removed=%s\n",
            iIteration, scBest.iCharge, vBestPep[0].c_str(), sMatched.c_str(), sRemoved.c_str());
      }

      // The winner's block of rows, as the plain search returns them (rank 0 first; a row past
      // the stored candidates is absent, and one at or below minimum_xcorr is the usual empty
      // placeholder). iCharge and iRank were set by the core.
      for (size_t r = 0; r < vBestPep.size(); ++r)
      {
         vBestSc[r].iIteration = iIteration;
         strReturnPeptide.push_back(std::move(vBestPep[r]));
         strReturnProtein.push_back(std::move(vBestProt[r]));
         matchedFragments.push_back(std::move(vBestFrag[r]));
         scores.push_back(vBestSc[r]);
      }

      // Budget ran out mid-iteration: the best PSM among the candidates searched so far
      // was fully scored and passed dMaxExpect, so it is reported (it may not be the best
      // over every candidate); then the call ends.
      if (bBudgetExhausted)
         break;

      // That was the last iteration: nothing more is searched, so no removal (and, above, no
      // removal bins were collected).
      if (bLastIteration)
         break;

      // Remove this peptide's fragment bins from the working peak list. Removing each
      // iteration's set from the already-reduced list equals removing the union from the
      // original (the sets only ever grow), so no copy of the original is kept. The working
      // copy is made here, the first time a list has to change.
      if (!bWorkingCopy)
         BuildWorkingCopy();
      const size_t uiPeaksBefore = tl_vMass.size();
      RemovePeaksInBins(tl_vMass, tl_vInten, vBestBins);
      pdSearchMass = tl_vMass.data();
      pdSearchInten = tl_vInten.data();
      iSearchPeaks = (int)tl_vMass.size();
      if (bDebug)
         fprintf(stderr, "RTS_CHIMERIC iter=%d removed %zu of %zu peaks\n", iIteration, uiPeaksBefore - tl_vMass.size(), uiPeaksBefore);

      // No-progress guard: the core search is deterministic for a given peak list, so a winner
      // that removed nothing (it matched no observed peak) would be found again, unchanged,
      // every remaining iteration. Its row is already reported; stop.
      if (tl_vMass.size() == uiPeaksBefore)
         break;

      // Cheap pre-check; preprocessing applies the same minimum_peaks gate and would
      // return no Query (iRows == -1) for every candidate anyway.
      if ((int)tl_vMass.size() < g_staticParams.options.iMinPeaks)
         break;
   }

   return true;
}


// Convenience form: one precursor m/z across a charge range -> the list form above.
bool CometSearchManager::DoSingleSpectrumSearchChimeric(const double dMZ,
                                                        const int iMinPrecursorCharge,
                                                        const int iMaxPrecursorCharge,
                                                        const double dPrecursorToleranceMZ,
                                                        const double dMaxExpect,
                                                        const int iMaxPeptidesPerSpectrum,
                                                        const int iTopN,
                                                        double* pdMass,
                                                        double* pdInten,
                                                        const int iNumPeaks,
                                                        vector<string>& strReturnPeptide,
                                                        vector<string>& strReturnProtein,
                                                        vector<vector<Fragment>>& matchedFragments,
                                                        vector<CometScores>& scores,
                                                        bool& bIncomplete)
{
   bIncomplete = false;
   if (iMinPrecursorCharge < 1 || iMaxPrecursorCharge < iMinPrecursorCharge)
      return false;

   // Only charges 1..MAX_PRECURSOR_CHARGE can be searched (preprocessing rejects any other),
   // so the range is intersected with that before anything is allocated; an empty
   // intersection returns false, as the list form does when no valid candidate remains.
   // Before 2026-11-08 the range was used as given: 10..12 returned true with nothing
   // searched, and a huge maximum reserved billions of candidates (std::bad_alloc through the
   // wrapper) and could overflow the loop counter. Charges outside the configured
   // min_precursor_charge / max_precursor_charge are skipped by preprocessing, like any
   // candidate above the index's mass range.
   const int iZmin = iMinPrecursorCharge;
   const int iZmax = (iMaxPrecursorCharge > MAX_PRECURSOR_CHARGE) ? MAX_PRECURSOR_CHARGE : iMaxPrecursorCharge;
   if (iZmin > iZmax)
      return false;

   std::vector<PrecursorCandidate> vPrecursors;
   vPrecursors.reserve(iZmax - iZmin + 1);
   for (int z = iZmin; z <= iZmax; ++z)
      vPrecursors.emplace_back(dMZ, z, 0.0);   // 0 = inherit the per-call tolerance

   return DoSingleSpectrumSearchChimeric(vPrecursors, dPrecursorToleranceMZ, dMaxExpect,
      iMaxPeptidesPerSpectrum, iTopN, pdMass, pdInten, iNumPeaks,
      strReturnPeptide, strReturnProtein, matchedFragments, scores, bIncomplete);
}


// Load all MS1 from raw file. Then search each MS1 query.
bool CometSearchManager::DoMS1SearchMultiResults(const double dMaxMS1RTDiff,
                                                 const double dMaxQueryRT,
                                                 const int topN,
                                                 const double dQueryRT,
                                                 double* pdMass,
                                                 double* pdInten,
                                                 int iNumPeaks,
                                                 vector<CometScoresMS1>& scoresMS1)
{
   // Phase 3 / Task 3.2: Verify init completed before any search call.
   // InitializeSingleSpectrumMS1Search() must be called (and return) before
   // any thread calls DoMS1SearchMultiResults(). The C# Task.Run() scheduling
   // provides a happens-before guarantee for all writes made during init.
   if (!singleSearchMS1InitializationComplete.load(std::memory_order_acquire))
   {
      string strErrorMsg = " Error - DoMS1SearchMultiResults() called before InitializeSingleSpectrumMS1Search() completed.\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }

   // At this point g_vSpecLib and g_bSpecLibRead are guaranteed visible and immutable.

   if (iNumPeaks == 0)
      return false;

   // Task 2.1: Create thread-local QueryMS1* - no global state touched.
   QueryMS1* pQueryMS1 = CometPreprocess::PreprocessMS1SingleSpectrumThreadLocal(pdMass, pdInten, iNumPeaks);

   if (pQueryMS1 == nullptr)
      return false;

   // Task 2.2: Run search using thread-local overload - reads only g_vSpecLib (immutable).
   vector<CometScoresMS1> localScores;
   bool bSucceeded = CometSearch::RunMS1Search(pQueryMS1, dQueryRT, dMaxMS1RTDiff, dMaxSpecLibRT, dMaxQueryRT, localScores);

   if (bSucceeded && !localScores.empty())
   {
      // Pass best RT match to the global regression aligner.
      // pMS1Aligner accumulates RT history across all scans in the run, so it
      // must be shared. Protect it with its dedicated mutex.
      double dMatchedSpecLibRT = localScores[0].fRTime;

      Threading::LockMutex(g_ms1AlignerMutex);
      double dLinearRegressionRT = pMS1Aligner.processRetentionMatch(dQueryRT, dMatchedSpecLibRT);
      Threading::UnlockMutex(g_ms1AlignerMutex);

      // Overwrite the RT with the regression-adjusted value
      localScores[0].fRTime = (float)dLinearRegressionRT;

      scoresMS1 = std::move(localScores);
   }

   // Task 2.3: Clean up thread-local QueryMS1*
   if (pQueryMS1->pfFastXcorrData != nullptr)
   {
      delete[] pQueryMS1->pfFastXcorrData;
      pQueryMS1->pfFastXcorrData = nullptr;
   }
   delete pQueryMS1;
   pQueryMS1 = nullptr;

   return bSucceeded;
}


// Restrict variable mods to a list of proteins that are read here
// File format is an "int string" on each line where "int" is the
// variable modfication number and "string" is a single protein accession word
bool CometSearchManager::ReadProteinVarModFilterFile()
{
   FILE* fp;
   char szBuf[WIDTH_REFERENCE];

   if ((fp = fopen(g_staticParams.variableModParameters.sProteinLModsListFile.c_str(), "r")) != NULL)
   {
      printf(" Protein variable modifications filter:\n");

      while (fgets(szBuf, WIDTH_REFERENCE, fp))
      {
         if (strlen(szBuf) > 3)
         {
            char szProtein[WIDTH_REFERENCE];
            int iWhichMod;

            if (sscanf(szBuf, "%d %s", &iWhichMod, szProtein) == 2)
            {
               if (iWhichMod > 0 && iWhichMod <= VMODS)
               {
                  // check if specified iWhichMod actually corresponds to a non-zero variable mod
                  if (!isEqual(g_staticParams.variableModParameters.varModList[iWhichMod -1].dVarModMass, 0.0))
                     g_staticParams.variableModParameters.mmapProteinModsList.insert({ iWhichMod, szProtein });
               }
            }
         }
      }
      fclose(fp);

      if (g_staticParams.variableModParameters.mmapProteinModsList.size() > 0)
      {
         g_staticParams.variableModParameters.bVarModProteinFilter = true;

         // print out the parsed proteins
         auto it = g_staticParams.variableModParameters.mmapProteinModsList.begin();
         while (it != g_staticParams.variableModParameters.mmapProteinModsList.end())
         {
            int iWhichMod = it->first;
            int iCount = 0;
            bool bFirst = true;

            printf(" - variable_mod%02d: ", iWhichMod);
            while (it != g_staticParams.variableModParameters.mmapProteinModsList.end() && it->first == iWhichMod)
            {
               if (iCount < 3)
               {
                  if (!bFirst)
                     printf(", ");
                  printf("%s", it->second.c_str());
               }
               else if (iCount == 3)
               {
                  printf(", ...");
               }
               it++;
               iCount++;
               bFirst = false;
            }
            printf("\n");
         }
         printf("\n");
      }
      else
         g_staticParams.variableModParameters.bVarModProteinFilter = false;

      return true;
   }
   else
   {
      string strErrorMsg = " Error - cannot read protein variable mod filter file \""
         + g_staticParams.variableModParameters.sProteinLModsListFile + "\".\n";
      g_cometStatus.SetStatus(CometResult_Failed, strErrorMsg);
      logerr(strErrorMsg);
      return false;
   }
}


void CometSearchManager::SetAScoreOptions(AScoreProCpp::AScoreOptions& options)
{
   using namespace AScoreProCpp;

   // Start from a default-constructed options object so this function is idempotent. It is
   // called more than once on the same global g_AScoreOptions in some paths (Pipeline::init
   // and then CometSearch::EnsurePeptideIndexLoaded() for a batch PI_DB search; the RTS init
   // paths call it after ReadPeptideIndex()), and the static-mod block at the end applies
   // each static mod to the options' residue-mass table with the CUMULATIVE
   // AminoAcidMasses::modifyAminoAcidMass() (+=). Without this reset a second call added
   // e.g. add_C_cysteine to cysteine a second time, so every C-containing theoretical
   // fragment AScorePro built was off by +57.02 in the indexed batch mode only -- the same
   // PSM with byte-identical AScorePro inputs scored 15.06 in FASTA_DB and 12.78 in PI_DB
   // (docs/20260914_FI_internal_decoys.md D6). Every field below is set explicitly, so
   // resetting first changes nothing for a first call.
   options = AScoreProCpp::AScoreOptions();

   std::vector<std::string> ionSeriesList;
   unsigned int uiIonSeriesMask = 0;
   bool bSetNeutralLossMask = false;

   // AScorePro set up differential modifications
   std::vector<AScoreProCpp::PeptideMod> diffMods;

   for (int i = 0; i < VMODS; ++i)
   {
      if (!isEqual(g_staticParams.variableModParameters.varModList[i].dVarModMass, 0.0)
         && (g_staticParams.variableModParameters.varModList[i].szVarModChar[0] != '-'))
      {
         AScoreProCpp::PeptideMod pepMod;

         // AScorePro localizes residue-site mods only; Comet skips it for any PSM carrying a
         // terminal variable mod (CometPostAnalysis.cpp). Register the residue letters only --
         // the terminal codes n, c, ^, $ are not amino acids -- and skip a slot that has none.
         std::string sResidues;
         for (const char* pc = g_staticParams.variableModParameters.varModList[i].szVarModChar; *pc; ++pc)
            if (*pc != 'n' && *pc != 'c' && *pc != '^' && *pc != '$')
               sResidues += *pc;
         if (sResidues.empty())
            continue;

         pepMod.setSymbol(i + 1 + '0');
         pepMod.setResidues(sResidues.c_str());
         pepMod.setMass(g_staticParams.variableModParameters.varModList[i].dVarModMass);
         pepMod.setIsNTerm(false);
         pepMod.setIsCTerm(false);

         diffMods.push_back(pepMod);

         if ((g_staticParams.options.iPrintAScoreProScore == -1 || g_staticParams.options.iPrintAScoreProScore - 1 == i)
            && g_staticParams.variableModParameters.varModList[i].dNeutralLoss != 0.0)
         {
            // Set up neutral loss. If iPrintAScoreProScore == -1, will use the last neutral loss.
            // Else neutral loss is from specified mod only.
            AScoreProCpp::NeutralLoss neutralLoss;
            neutralLoss.setMass(-(g_staticParams.variableModParameters.varModList[i].dNeutralLoss));
            neutralLoss.setResidues(g_staticParams.variableModParameters.varModList[i].szVarModChar);
            options.setNeutralLoss(neutralLoss);
            bSetNeutralLossMask = true;
         }

         if (g_staticParams.options.iPrintAScoreProScore - 1 == i)
         {
            // Target modification settings
            options.setSymbol(i + 1 + '0');
            options.setResidues(g_staticParams.variableModParameters.varModList[i].szVarModChar);
         }
      }
   }
   options.setDiffMods(diffMods);

   if (g_staticParams.options.iPrintAScoreProScore == -1)
   {
      options.setSymbol('\0');
      options.setResidues("");
   }

   //    { "nA", 1 }, { "nB", 2 }, { "nY", 4 }, { "a", 8 }, { "b", 16 }, { "c", 32 },
   //    { "d", 64 }, { "v", 128 }, { "w", 256 }, { "x", 512 }, { "y", 1024 }, { "z", 2048 }

   if (g_staticParams.ionInformation.iIonVal[ION_SERIES_A])
   {
      uiIonSeriesMask += 8;
      ionSeriesList.push_back("a");
      if (bSetNeutralLossMask)
      {
         uiIonSeriesMask += 1; // add ammonia loss to A series
         ionSeriesList.push_back("nA");
      }
   }
   if (g_staticParams.ionInformation.iIonVal[ION_SERIES_B])
   {
      uiIonSeriesMask += 16;
      ionSeriesList.push_back("b");
      if (bSetNeutralLossMask)
      {
         uiIonSeriesMask += 2; // add ammonia loss to B series
         ionSeriesList.push_back("nB");
      }
   }
   if (g_staticParams.ionInformation.iIonVal[ION_SERIES_C])
      uiIonSeriesMask += 32;
   if (g_staticParams.ionInformation.iIonVal[ION_SERIES_X])
      uiIonSeriesMask += 512;
   if (g_staticParams.ionInformation.iIonVal[ION_SERIES_Y])
   {
      uiIonSeriesMask += 1024;
      ionSeriesList.push_back("y");
      if (bSetNeutralLossMask)
      {
         uiIonSeriesMask += 4; // add ammonia loss to Y series
         ionSeriesList.push_back("nY");
      }
   }
   // AScorePro's z ion is residues + 2.99966565 (z+2, z'), which is Comet's Z1 series
   // (y - NH2 + H); Comet's Z series (y - NH2, z+1) has no AScorePro equivalent.
   if (g_staticParams.ionInformation.iIonVal[ION_SERIES_Z1])
   {
      uiIonSeriesMask += 2048;
      ionSeriesList.push_back("z");
   }

   options.setIonSeries(uiIonSeriesMask);
   options.setIonSeriesList(ionSeriesList);

   // Peak depth settings
   options.setPeakDepth(0);
   options.setMaxPeakDepth(50);

   // Fragment matching tolerance

   if (g_staticParams.tolerances.dFragmentBinSize <= 0.05)
      options.setTolerance(0.05);
   else
      options.setTolerance(0.3);

   options.setUnits(Mass::Units::DALTON);
   options.setUnitText("Da");

   // Window size for filtering peaks
   options.setWindow(70);

   // Enable low mass cutoff
   options.setLowMassCutoff(true);

   // Filter low intensity peaks
   options.setFilterLowIntensity(0);

   // C-terminal settings
   options.setNoCterm(true);

   // Scoring options
   options.setUseMobScore(true);
   options.setUseDeltaAscore(true);

   // Max peptides and other limits
   options.setMaxPeptides(1000);
   // options.setMaxDiff(5); // From max_diff in JSON

   // Initialize other fields to default values from JSON
   options.setMz(0);
   options.setPeptide("");
   options.setScan(0);

   // Deisotoping type (empty string means no deisotoping)
   // options.setDeisotopingType("");

   // Set up static modifications
   // Peptide-terminus static mods are applied as terminal masses below. Protein-terminus static
   // mods (add_Nterm_protein/add_Cterm_protein) apply per PSM (only when the peptide has a '-'
   // flank), so CalculateAScorePro() adds them to a private copy of these options for such PSMs.
   std::vector<PeptideMod> staticMods;
   for (int i = 'A'; i <= 'Z'; ++i)
   {
      if (!isEqual(g_staticParams.staticModifications.pdStaticMods[i], 0.0)
         && (char(i) != 'B' && char(i) != 'J' && char(i) != 'O' && char(i) != 'U' && char(i) != 'X' && char(i) != 'Z'))
      {
         PeptideMod pepMod;
         pepMod.setSymbol(char(i + 32));  // use lowercase letter for static mods symbol
         pepMod.setResidues(std::string(1, char(i)));
         pepMod.setMass(g_staticParams.staticModifications.pdStaticMods[i]);
         pepMod.setIsNTerm(false);
         pepMod.setIsCTerm(false);
         staticMods.push_back(pepMod);
      }
   }
   if (!isEqual(g_staticParams.staticModifications.dAddNterminusPeptide, 0.0))
   {
      PeptideMod pepMod;
      pepMod.setSymbol('n');
      pepMod.setResidues("");
      pepMod.setMass(g_staticParams.staticModifications.dAddNterminusPeptide);
      pepMod.setIsNTerm(true);
      pepMod.setIsCTerm(false);
      staticMods.push_back(pepMod);
   }
   if (!isEqual(g_staticParams.staticModifications.dAddCterminusPeptide, 0.0))
   {
      PeptideMod pepMod;
      pepMod.setSymbol('c');
      pepMod.setResidues("");
      pepMod.setMass(g_staticParams.staticModifications.dAddCterminusPeptide);
      pepMod.setIsNTerm(false);
      pepMod.setIsCTerm(true);
      staticMods.push_back(pepMod);
   }
   options.setStaticMods(staticMods);

   // Apply static mods to AminoAcidMasses
   AminoAcidMasses& masses = options.getMasses();
   for (const auto& mod : staticMods)
   {
      const std::string& residues = mod.getResidues();
      if (!residues.empty())
      {
         for (char c : residues)
         {
            masses.modifyAminoAcidMass(c, mod.getMass());
         }
      }

      if (mod.getIsNTerm())
      {
         masses.modifyNTermMass(mod.getMass());
      }

      if (mod.getIsCTerm())
      {
         masses.modifyCTermMass(mod.getMass());
      }
   }

   // Position-restricted slots need AScorePro's peptidoform filter (CalculateAScorePro());
   // decided once here rather than per PSM. The generation bump makes each thread refresh
   // its private copy of these options.
   g_bAScoreRestrictedSlots = false;
   for (int i = 0; i < 9; ++i)   // AScorePro sees variable_mod01-09 (symbols '1'-'9')
   {
      const VarMods& vm = g_staticParams.variableModParameters.varModList[i];
      if (vm.iVarModTermDistance != -1 && !isEqual(vm.dVarModMass, 0.0) && vm.szVarModChar[0] != '-')
         g_bAScoreRestrictedSlots = true;
   }
   g_uiAScoreOptionsGeneration++;
}


void CometSearchManager::PrintAScoreOptions(const AScoreProCpp::AScoreOptions& options)
{
   using std::cout;
   using std::endl;

   cout << endl <<  " AScoreOptions values:" << endl;

   // Ion series
   cout << " ionSeriesList: ";
   for (const auto& s : options.getIonSeriesList())
      cout << s << " ";
   cout << endl;
   cout << " ionSeries bitmask (dec): " << options.getIonSeries()
      << " (hex: 0x" << std::hex << options.getIonSeries() << std::dec << ")" << endl;

   // Differential (variable) mods
   cout << " diffMods (" << options.getDiffMods().size() << "): ";
   for (const auto& mod : options.getDiffMods())
      cout << mod.getResidues() << "(" << mod.getMass() << ",sym=" << mod.getSymbol() << ") ";
   cout << endl;

   // Static mods
   cout << " staticMods (" << options.getStaticMods().size() << "): ";
   for (const auto& mod : options.getStaticMods())
      cout << mod.getResidues() << "(" << mod.getMass()
      << (mod.getIsNTerm() ? ",Nterm" : "")
      << (mod.getIsCTerm() ? ",Cterm" : "")
      << ",sym=" << mod.getSymbol() << ") ";
   cout << endl;

   // Neutral loss
   auto nl = options.getNeutralLoss();
   cout << " neutralLoss mass: " << nl.getMass()
      << " residues: " << nl.getResidues()
      << (nl.getMass() == 0.0 ? " (disabled)" : "") << endl;

   // Core numeric / boolean settings
   cout << std::boolalpha;
   cout << " peakDepth: " << options.getPeakDepth() << endl;
   cout << " maxPeakDepth: " << options.getMaxPeakDepth() << endl;
   cout << " tolerance: " << options.getTolerance() << " " << options.getUnitText() << endl;
   cout << " units enum: " << static_cast<int>(options.getUnits()) << endl;
   cout << " window: " << options.getWindow() << endl;
   cout << " lowMassCutoff: " << options.getLowMassCutoff() << endl;
   cout << " filterLowIntensity: " << options.getFilterLowIntensity() << endl;
   cout << " noCterm: " << options.getNoCterm() << endl;
   cout << " useMobScore: " << options.getUseMobScore() << endl;
   cout << " useDeltaAscore: " << options.getUseDeltaAscore() << endl;
   cout << " maxPeptides: " << options.getMaxPeptides() << endl;

   // Target (scoring) modification focus
   char targetSym = options.getSymbol();
   cout << " targetModSymbol: " << (targetSym ? std::string(1, targetSym) : "(none)") << endl;
   cout << " targetModResidues: " << (options.getResidues().empty() ? "(none)" : options.getResidues()) << endl;

   // Summaries
   size_t totalModSymbols = options.getDiffMods().size() + options.getStaticMods().size();
   cout << " totalModsDefined: " << totalModSymbols << endl;

   cout << " Done printing AScoreOptions." << endl << endl;
}
