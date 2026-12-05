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


#ifndef _COMETPOSTANALYSIS_H_
#define _COMETPOSTANALYSIS_H_

#include "CometDataInternal.h"
#include "AScoreOptions.h"
#include "AScoreDllInterface.h"
#pragma comment(lib, "AScorePro.lib")

struct PostAnalysisThreadData
{
   int iQueryIndex;
   const vector<Query*>* pQueries;

   PostAnalysisThreadData()
   {
      iQueryIndex = -1;
      pQueries = nullptr;
   }

   PostAnalysisThreadData(int iQueryIndex_in, const vector<Query*>* pQueries_in)
   {
      iQueryIndex = iQueryIndex_in;
      pQueries = pQueries_in;
   }
};

class CometPostAnalysis
{
public:
   CometPostAnalysis();
   ~CometPostAnalysis();
   static bool PostAnalysis(ThreadPool* tp, const vector<Query*>& queries);
   static void PostAnalysisThreadProc(PostAnalysisThreadData* pThreadData,
                                      ThreadPool* tp);
   // Query*-based overloads, the only versions now
   static void CalculateDeltaCn(Query* pQuery);
   static void CalculateDeltaCnsAndRank(Results* pOutput,
                                        int iNumPrintLines);
   static void AnalyzeSP(Query* pQuery);
   static void CalculateSP(Results* pOutput,
                           Query* pQuery,
                           int iSize);
   static bool CalculateEValue(Query* pQuery,
                               bool bTopHitOnly);
   static void CalculateAScorePro(Query* pQuery,
                                  AScoreProCpp::AScoreDllInterface* ascoreInterface);
   static bool SortFnXcorr(const Results& a,
                           const Results& b);
   static bool SortSpecLibFnXcorrMS1(const SpecLibResultsMS1& a,
                                     const SpecLibResultsMS1& b);

private:

   static bool SortFnSp(const Results& a,
                        const Results& b);
   static bool SortFnMod(const Results& a,
                         const Results& b);
   static bool GenerateXcorrDecoys(Query* pQuery);
   static bool AddIntensityDecoys(Query* pQuery,
                                  int iLoopMax);
   static bool CalculateIntensityEValue(Query* pQuery);
   static void LinearRegression(int* pHistogram,
                                double* dSlope,
                                double* dIntercept,
                                int* iMaxCorr,
                                int* iStartCorr,
                                int* iNextCorr);
   static float FindSpScore(Query* pQuery,
                            int bin,
                            int iMax);
   static bool ProteinEntryCmp(const struct ProteinEntryStruct& a,
                               const struct ProteinEntryStruct& b);
};


#endif // _COMETPOSTANALYSIS_H_
