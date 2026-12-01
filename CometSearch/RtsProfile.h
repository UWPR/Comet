// Copyright 2023 Jimmy Eng
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#ifndef _RTSPROFILE_H_
#define _RTSPROFILE_H_

// Where a real-time (single-spectrum) search spends its time. Off unless the environment
// variable COMET_RTS_PROFILE is set to a non-zero value when the process starts; then every
// SearchSingleSpectrumCore() call adds its phase times to process-wide totals, kept apart for
// searches at the configured precursor tolerance (category 0) and searches with a per-call
// tolerance in m/z (category 1: the wide-window searches of the chimeric forms), and
// FinalizeSingleSpectrumSearch() prints the totals to stderr. Totals are atomics, so the
// profile works with any number of threads, but the clock calls sit in the search's hot path:
// use it to see proportions, not to measure speed.
//
// Phases: preprocess, run search (split, for a fragment-ion index search, into the index walk
// that counts matched fragments per peptide, the candidate selection and sort, and the scoring
// of the selected candidates), and everything after the search (split into the result sort,
// SP, E-value, delta-Cn, and building the result rows, matched-fragment lists and removal bins;
// after_search_ms is the whole remainder, so it also holds the small unattributed gaps).

#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>

struct RtsProfile
{
   enum Field { CALLS, TOTAL, PREPROCESS, RUNSEARCH, FI_WALK, FI_SELECT, FI_SCORE, FI_CANDIDATES, FI_SCORED, UNATTRIBUTED,
                AFTER_SORT, AFTER_SP, AFTER_EVALUE, AFTER_DELTACN, AFTER_RESULTS, NUM_FIELDS };

   static bool Enabled()
   {
      static const bool bOn = (getenv("COMET_RTS_PROFILE") != nullptr) && (atoi(getenv("COMET_RTS_PROFILE")) != 0);
      return bOn;
   }

   static std::atomic<long long>& Total(int iCat, int iField)
   {
      static std::atomic<long long> s_Totals[2][NUM_FIELDS];   // zero-initialized (static storage)
      return s_Totals[iCat][iField];
   }

   // The category of the search running on this thread; set by SearchSingleSpectrumCore().
   static int& Category()
   {
      thread_local int tl_iCat = 0;
      return tl_iCat;
   }

   static void Add(int iField, long long llValue)
   {
      Total(Category(), iField).fetch_add(llValue, std::memory_order_relaxed);
   }

   // Times consecutive phases: the time since construction or the last Next() goes to the
   // current field; the destructor closes the last one, so an early return is still counted.
   struct Timer
   {
      explicit Timer(int iField) : m_bOn(Enabled()), m_iField(iField)
      {
         if (m_bOn)
            m_tMark = std::chrono::steady_clock::now();
      }
      void Next(int iField)
      {
         if (m_bOn)
         {
            const auto tNow = std::chrono::steady_clock::now();
            Add(m_iField, std::chrono::duration_cast<std::chrono::nanoseconds>(tNow - m_tMark).count());
            m_tMark = tNow;
            m_iField = iField;
         }
      }
      ~Timer()
      {
         if (m_bOn)
            Add(m_iField, std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - m_tMark).count());
      }
      bool m_bOn;
      int m_iField;
      std::chrono::steady_clock::time_point m_tMark;
   };

   static void Print()
   {
      if (!Enabled())
         return;
      static const char* const pszCat[2] = { "configured tolerance", "per-call m/z tolerance" };
      for (int c = 0; c < 2; ++c)
      {
         const long long llCalls = Total(c, CALLS).load();
         if (llCalls == 0)
            continue;
         const double dTotal = Total(c, TOTAL).load() / 1e6;      // ms
         const double dPre = Total(c, PREPROCESS).load() / 1e6;
         const double dRun = Total(c, RUNSEARCH).load() / 1e6;
         const double dWalk = Total(c, FI_WALK).load() / 1e6;
         const double dSel = Total(c, FI_SELECT).load() / 1e6;
         const double dScore = Total(c, FI_SCORE).load() / 1e6;
         fprintf(stderr, "COMET_RTS_PROFILE\t%s\tsearches %lld\ttotal_ms %.1f\tmean_us %.1f\tpreprocess_ms %.1f\trunsearch_ms %.1f\t"
            "fi_walk_ms %.1f\tfi_select_ms %.1f\tfi_score_ms %.1f\tafter_search_ms %.1f\tcandidates_per_search %.1f\tscored_per_search %.1f\t"
            "after_sort_ms %.1f\tafter_sp_ms %.1f\tafter_evalue_ms %.1f\tafter_deltacn_ms %.1f\tafter_results_ms %.1f\n",
            pszCat[c], llCalls, dTotal, 1000.0 * dTotal / llCalls, dPre, dRun, dWalk, dSel, dScore, dTotal - dPre - dRun,
            (double)Total(c, FI_CANDIDATES).load() / llCalls, (double)Total(c, FI_SCORED).load() / llCalls,
            Total(c, AFTER_SORT).load() / 1e6, Total(c, AFTER_SP).load() / 1e6, Total(c, AFTER_EVALUE).load() / 1e6,
            Total(c, AFTER_DELTACN).load() / 1e6, Total(c, AFTER_RESULTS).load() / 1e6);
      }
   }
};

#endif // _RTSPROFILE_H_
