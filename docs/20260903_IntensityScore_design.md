# Intensity score design: a Carafe predicted-intensity PSM score alongside XCorr (2026-09-03)

Companion to `docs/20260903_IntensityScore.md` (datasets, repo state). This document proposes
how a predicted-intensity score gets into Comet as a *separate* score function, selectable as
the primary search score via a user parameter, with XCorr untouched as the default.

Branch state (2026-11-16): `IntensityScore` forked from carafe head `ddcd4280` on 2026-09-03 and
carries Phases 0-3s below (11 commits, last `c905a18a`; Phases 3p-3s uncommitted in the working
tree). Implemented: the `.carafe_inten` store (z1/z2, and since Phase 3s z3 channels),
the cosine / background-subtracted cosine / xcorr_pred family / shrunk cosine score columns,
`primary_score` 0-8 (Section 2.4; 8 = the Phase 3r hybrid chooser), the fixed and per-spectrum
scan-window restriction (Phase 3q), the cosine e-value plumbing (Phase 3p, not yet evaluated) and a
Koina/Prosit stand-in for the Carafe inference stage (`tools/koina_predict.py`, Phase 3s). Best
measured single-score configurations: the Phase 3r hybrid as a true primary, or xcorr as chooser with
`intensity_score_m` as the ranking score (Phase 3s table). The TMTpro deficit of the plain shrunk
cosine is diagnosed and explained (Phases 3q-3s).

## 1. Findings that shape the design

Everything below was verified against the current tree; file:line refs are to `ddcd4280`.

**1.1 Two near-identical scorers, both bin-based.** `CometSearch::XcorrScore()`
(`CometSearch.cpp:4825`, FASTA path) and `CometSearch::XcorrScoreI()` (`CometSearch.cpp:8427`,
FI_DB + PI_DB). Both receive the peptide's fragment ladder *already binned*
(`uiBinnedIonMasses[charge][series][ladderPos][nlSlot]`) and read one float per bin from
`Query::ppfSparseFastXcorrData`. Fragment m/z values are gone by score time, but the ladder
index `ladderPos` is preserved positionally, which is exactly the coordinate the Carafe
predictions use (b(j+1) / y(nAA-1-j) at row j).

**1.2 Observed intensities already survive preprocessing.** `Query::ppfSparseSpScoreData`
holds binned `sqrt(intensity)`, max-per-bin, normalized to 100 (`CometPreprocess.cpp:1577`).
Today only `CometPostAnalysis::CalculateSP()` reads it (`FindSpScore()`,
`CometPostAnalysis.cpp:1447`). It is the natural observed vector for an intensity score:
same `BIN()` coordinate as XCorr, zero extra memory, and it is *not* background-subtracted
the way the XCorr array is.

**1.3 The candidate identity is the same 4-tuple the mask uses.** At score time both
indexed paths hold `(iWhichPeptide, modNumIdx, cNtermMod, cCtermMod)` (`CometSearch.cpp:
1783-1787` FI_DB; `:2298/:2319` PI_DB), plus a dense variant index (`uiWhichVariant` into
`g_fragmentPeptides`, or position `i` into `g_dbIndexVariants`). `CometPredictedMask`
already proves the loading pattern: key-sorted table guarded by `.idx` CRC-32 fingerprint +
`VarModConfig` string, resolved once into a positional cache by variant index, then the
key table is freed (`CometFragmentIndex.cpp:384-417`). The FASTA path has no variant
identity, so the intensity score is an **indexed-search feature only** (FI_DB, PI_DB, RTS).

**1.4 XCorr is load-bearing far beyond the score itself.** A primary-score switch must
re-point all of these, or candidates the new score likes get silently pruned/hidden:

| Coupling | Where |
|---|---|
| Early-reject gate `dXcorr + 0.00005 >= pQuery->dLowestXcorrScore` | `CometSearch.cpp:5000`, `:8600-8632` |
| Worst-slot eviction + `dLowestXcorrScore` re-scan (tie-break: score, peptide, mod sites) | `StorePeptide()` `:5024`, `StorePeptideI()` `:8739`, re-scan `:9182` |
| `SortFnXcorr` at the 3 sort sites; `usiRankXcorr` adjacency grouping via `isEqual` | `CometPostAnalysis.cpp:399, :476`, `CometSearchManager.cpp:2837` |
| deltaCn `1 - score_j/score_i` | `CometPostAnalysis.cpp:345` |
| E-value: histogram filled inside the scorers, synthetic-decoy fill assumes a linear bin sum over the XCorr array, log-linear regression in 0.1-score bins | `CometSearch.cpp:4975`, `GenerateXcorrDecoys()` `CometPostAnalysis.cpp:1341`, `LinearRegression()` `:1154` |
| Writer report gates `fXcorr <= dMinimumXcorr -> skip row` (24 sites) and `ResetOneResult()` seeding `fXcorr = dMinimumXcorr` | `CometWrite*.cpp`, `core/Types.h:168` |

**1.5 The `.cps` store is not directly searchable.** `tools/carafe_cps.py`: dense
`(nAA-1) x 4 x u16` per row, channels `(b_z1, y_z1, b_modloss_z1, y_modloss_z1)`, keyed by
Carafe `row_index`, no `.idx` binding. The z2 fragment channels were **dropped** (only their
max survives in `base8`). ~75-80% of stored slots are zero. Joining to Comet identity needs
the variant map, whose order is *not* key order. So a search-time consumer needs an offline
join into a new `.idx`-bound file, exactly as `carafe_cps_to_fi_mask.py` does for masks.

**1.6 FI_DB pre-selects candidates by matched-ion count**, caps scoring at 100 per
spectrum (`FRAGINDEX_MAX_NUMSCORED`). An intensity score re-ranks within that 100; it does
not change recall of the candidate stage. PI_DB scores every mass-window candidate.

**1.7 PI_DB internal decoys have no predictions.** `decoy_search=1/2` on PI_DB reverses
sequences on the fly (`CometSearch.cpp:2697-2998`); no Carafe record exists for them. With
intensity as primary, internal decoys would all score 0 and FDR estimation would be
meaningless. Both existing datasets were predicted with `--include-decoys` against a
target-decoy FASTA, which is the supported configuration.

## 2. Proposed design

### 2.1 The score

Start with the **spectral-similarity family on sqrt intensities**, computed over the
peptide's full predicted ladder (all `nAA-1` positions x predicted channels):

```
dot   = sum_f  p_f * o_f          p_f = sqrt(predicted relative intensity), o_f = observed bin value
cos   = dot / (|p| * |o|)         |p| precomputed at file-build time; |o| over the same positions
score = cos                       (spectral contrast angle 1 - 2*acos(cos)/pi as a variant)
```

Both vectors range over the same fragment set, so unexplained *observed* peaks outside the
ladder do not penalize (same as XCorr), while observed peaks at predicted-zero positions do
(unlike XCorr). Score is in [0,1], rounded to 4 decimals before gating/sorting (XCorr uses 3).
Cosine on sqrt intensities is what Prosit/MS2PIP-style rescoring uses; whether it is also the
best *primary* score is an empirical question that Phase 1 below answers before we commit to
the expensive plumbing. The implementation keeps the formula behind one function
(`CometIntensityScore::Score(...)`) so `cos`, spectral angle, and a dot product weighted by
explained-intensity fraction can be compared without touching callers.

Fragment set used: b/y at z1 (+ the two modloss channels when a neutral-loss mod is active and
the variant is modified). No a/c/x/z series, no z2 (not in the `.cps`, see 3.4), no precursor
NL peaks. For precursor charge >= 3 the charge-2 prediction is used as-is (documented
approximation; see 3.4 for the path to z2).

Observed lookup: `ppfSparseSpScoreData` at `BIN(m/z)`, same bin as XCorr. Flanking bins are
not used initially (`theoretical_fragment_ions` semantics are XCorr's; revisit if evaluation
says so).

### 2.2 Search-time data: a new `.idx`-bound intensity file

New artifact `<flavor>.carafe_inten`, built offline by `tools/carafe_cps_to_inten.py`
(stdlib-only; reuses `carafe_cps_to_fi_mask.py`'s variant-map byte-range streaming,
worker-side sort + parent k-way merge, and post-write verification; `carafe.py inten`;
`prerun --inten` runs it as stage s7 per flavor). **Implemented 2026-09-03 (Phase 0).**
Format mirrors `.fi_mask` v3:

```
magic    "Comet Carafe intensity v1\n"
header   SourceIdxFingerprint, SourceIdxNumRawPeptides, SourceIdxPath, SourceCpsPath,
         VarModConfig, Mode (general|phospho),
         Channels (names in channel-code order: b_z1,y_z1[,b_modloss_z1,y_modloss_z1]),
         Transform (sqrt), Quant (u8), MinRelativeIntensity, MaxPeaks
u64      entry count
entries  variable length, sorted strictly increasing by (iWhichPeptide, modNumIdx, cNtermMod, cCtermMod):
           u32 iWhichPeptide, i32 modNumIdx, i8 cNtermMod, i8 cCtermMod   (10 B key)
           u8  nPeaks                                                      (1 B)
           nPeaks x { u16 code, u8 q }   code = (channel << 8) | ladderPos; q = round(255*sqrt(rel))
         peaks within an entry sorted by code
```

Ladder position = Comet's per-peptide loop index i (b-ion length i+1 and y-ion length i+1
both at i), the same coordinate as the mask bit before its "-2" shift; b maps from AlphaBase
row r directly (ladderPos r), y is mirrored (ladderPos nAA-2-r). Unlike the mask there is
no "i > 1" gate: b1/y1/b2/y2 are scoreable and kept when above threshold. The per-entry
norm |p| is not stored: it is a pure function of the stored bytes and the C++ decoder
recomputes it (storing it would only invite inconsistency).

Sparse on purpose: keep peaks with relative intensity >= `MinRelativeIntensity` (default
0.01) up to `MaxPeaks` (default 32), highest first, ties broken by code; peaks quantizing
to 0 are dropped; an entry with zero peaks is still written so coverage is exact. Zero-
prediction positions are implicit, so `|o|` still ranges over the full ladder at score
time (the scorer iterates all positions anyway).

The `Channels` header field is what lets a later `.cps` v2 (or a parquet-direct builder) add
z2 without a format break; the C++ loader dispatches on it and ignores channels it does
not score. Measured sizes are recorded in Section 3 (Phase 0).

### 2.3 C++ module `CometIntensityStore` (new files `CometSearch/CometIntensityStore.{h,cpp}`)

Modeled on `CometPredictedMask`:

- `Load(path)`: magic/header, hard-fail on `VarModConfig` or `.idx` fingerprint mismatch
  (reuse `CometPredictedMask::ComputeVarModConfigString()` / `ComputeIdxFingerprint()`,
  factor them into a shared helper), `fread` entries into a key-sorted table.
- `BuildPositional(variantArray)`: after `g_fragmentPeptides` (FI_DB) or `g_dbIndexVariants`
  (PI_DB) is final, resolve each variant's record once by 4-tuple lookup into
  `vector<uint32_t> offsets` (by variant index; sentinel = no record) + one packed blob, then
  free the key table. Search-time lookup is O(1) by `uiWhichVariant` / `i`. Memory:
  4 B/variant + blob (~1.2-2 GB phospho, ~150 MB oxmet). Coverage (variants with a record /
  total) is logged; a coverage below 100% is a warning, below a threshold an error.
- `Score(variantIdx, ladder-binned masses, Query*)`: decodes the record into a small dense
  stack array `pred[channel][ladderPos]`, then one pass over the ladder accumulating `dot`
  and `|o|^2`. Runs fused with the XCorr loop in `XcorrScoreI()` (same iteration, second
  array read), so both scores exist for every candidate in either primary mode.
- Missing record: score 0.0, per-run counter reported at end of search. Never silently
  substitutes XCorr (different scale).

Hooks: FI_DB after the mass sort in `GenerateFragmentIndex()` (`CometFragmentIndex.cpp:384`,
same spot as the mask cache, before `g_iFragmentIndex` is allocated); PI_DB after
`GenerateVariantArray()`. Freed in `FiStrategy::finalize()` / the PI equivalent.

### 2.4 Parameters

```
predicted_intensity_file =              # path to <flavor>.carafe_inten; empty = disabled
primary_score = 0                       # 0 = xcorr (default), 1 = intensity score
```

(Shipped value set, Phase 2-3k: 0 xcorr, 1 intensity_score, 2 intensity_score_bg, 3 xcorr_pred,
4 xcorr_pred_g, 5 xcorr_pred_lin, 6 xcorr_pred_n, 7 intensity_score_m; out of range warns and
uses 0. Further params added in Phase 3: `intensity_score_m0` (default 5), `xcorr_pred_norm_mode`
/ `_param`, `xcorr_norm_mode` / `_param`. The init validation below applies to every nonzero
`primary_score`.)

Plumbing follows the `fragment_index_predicted_mask_file` / `index_search_type` precedents:
`Comet.cpp` parse map (trim-whitespace string; `parse_int`), `Options` fields
`sPredictedIntensityFile` / `iPrimaryScore` (`core/Params.h`), defaults in
`RestoreDefaults()`, `GetParamValue` + range clamp in `InitializeStaticParams()`,
`-p` template lines in the advanced block, RTS CLI args + unconditional `SetParam` in
`RealtimeSearch/SearchMS1MS2.cs`.

Init-time validation when `primary_score = 1`: `predicted_intensity_file` must be set; the
search must be FI_DB or PI_DB (FASTA -> error, not silent fallback); `decoy_search` must be 0
(internal decoys have no predictions, 1.7). When `primary_score = 0` and a file is given, the
intensity score is computed and reported as a secondary column only.

### 2.5 Making the primary score switchable

Introduce the notion of a *primary score* once, mechanically, rather than special-casing:

- `Results` gains `float fIntensityScore` (reset to 0 in `ResetOneResult()` and the two
  `SearchUtils.cpp` re-floors). Add `inline float PrimaryScore(const Results&)` returning
  `fXcorr` or `fIntensityScore` per `g_staticParams.options.iPrimaryScore`.
- `Query::dLowestXcorrScore` / `siLowestXcorrScoreIndex` (and decoy twins) are renamed
  `dLowestPrimaryScore` / `siLowestPrimaryScoreIndex`; the scorers' early-reject gates, the
  eviction scan, and the re-scan compare `dPrimary`. Tie-break structure (score, `strcmp`
  peptide, `piVarModSites`) is unchanged.
- `SortFnXcorr` becomes `SortFnPrimary` (same `isEqual`-first structure; `isEqual` is
  relative-`FLT_EPSILON`, fine for a [0,1] score at 4 decimals); the 3 sort sites and
  `usiRankXcorr` grouping use it. `usiRankXcorr` keeps its name but means "primary rank"
  (documented in the writers).
- deltaCn is `1 - primary_j / primary_i` (semantics preserved for a ratio score).
- Writer gates `fXcorr <= dMinimumXcorr` become `PrimaryScore(r) <= minimumPrimary()`
  (`dMinimumXcorr` for XCorr, 0.0 for intensity). A stored candidate with intensity primary
  may legitimately have XCorr <= 0; today's gates would drop that row.
- E-value: **stays XCorr-derived in Phase 2** (XCorr is still computed for every candidate,
  so `iXcorrHistogram` is filled exactly as today). Reported `expect` is then not monotone in
  the primary score; `qvalue.py`'s side-by-side xcorr/e-value output will show that
  explicitly. An intensity-score null model is Phase 3 (see 3.3).

### 2.6 Output

- txt: new column `intensity_score` inserted **right after `delta_cn`** (i.e. next to
  `xcorr`), present whenever an intensity file is loaded. This shifts every later column,
  so `tools/qvalue.py` was reworked (2026-09-03) to resolve columns by header name instead
  of fixed positions (this also fixes its pre-existing breakage on PEFF output, which
  inserts `peff_modified_peptide` before `protein`). A `--score-col NAME` option to rank by
  an arbitrary named column follows in Phase 1.
- pepXML: `<search_score name="intensity_score" .../>`; pin: feature `IntensityScore` before
  `Peptide`/`Proteins`; mzIdentML: `<userParam>` (no CV term) at the three positional edit
  points; sqt: no slot, omitted.
- RTS: `CometScores::dIntensityScore` (4 edit sites), `score.dIntensityScore = ...` in
  `DoSingleSpectrumSearchMultiResults()`, `ScoreWrapper::dIntensityScore` property.

## 3. Phasing

**Phase 0: offline artifact (Python only). DONE 2026-09-03.** `carafe_cps_to_inten.py`,
`carafe.py inten`, `prerun --inten` (stage s7), `test_carafe_inten.py` in T38's suite list
(9 tests). Both files built from the existing stores, no inference; each validated three
ways: header fingerprint / raw-peptide count / VarModConfig identical to the flavor's
existing `.fi_mask`, the post-write strictly-increasing verifier, and hundreds of random
variants re-derived independently from the `.cps` matching the file byte for byte.

| | OxMet | Phospho-large |
|---|---|---|
| Entries | 3,760,672 | 46,588,597 |
| Peaks (mean/entry) | 63.4M (16.9) | 1,001.9M (21.5) |
| Entries at the 32-peak cap | 14,891 (0.4%) | 4,722,457 (10.1%) |
| Zero-peak entries | 271 | 423 |
| Entries with modloss peaks | 0 (general mode) | 40,228,543 |
| File size | 231 MB | 3.52 GB |
| Build wall / peak RSS (16 workers) | 32 s / 0.38 GB | 8m02s / 3.9 GB |

Phospho came in above the 2.5 GB estimate because the variant-weighted mean peptide is
long (23.8 residues, up to 4 channels) and 10% of entries hit the cap; the cap is a build
flag (`--max-peaks`) if Phase 1 shows the tail matters either way.

**Phase 1: secondary score + evaluation. DONE 2026-09-03 (formula decision below).**
Implemented: `CometSearch/CometIntensityStore.{h,cpp}` (load + guards + variant binding +
`Score()`), fused into `XcorrScoreI()` via a new `uiVariant` argument (FI_DB passes
`uiWhichVariant`, PI_DB passes its `g_dbIndexVariants` position, PI on-the-fly decoys pass
`NO_VARIANT`), `Results::fIntensityScore`, params `predicted_intensity_file` /
`primary_score` (at this point value 1 was accepted with a warning but not honored; honored from Phase 2), output in txt (after
`delta_cn`), pepXML (`intensity_score`), pin (`IntensityScore` after `Sp`), mzIdentML
(`userParam Comet:intensity_score`), `CometScores::dIntensityScore` + `ScoreWrapper`
property for RTS, `qvalue.py --score-col`. Tests T39 (plumbing + guards) and T40 (exact
cosine vs a first-principles oracle, with and without modloss channels) pass; the full
fast suite is 59/59 on both the Linux build and the MSVC `x64/Release/Comet.exe` (full
Windows solution incl. `CometWrapper.dll` / `RealtimeSearch.exe` builds clean). Overhead on the OxMet FI_DB search of `20170103_HelaQC_01.mzXML`:
+1 s load, +0.25 GB RSS, 100.00% of the 3.75M FI variants bound.

Evaluation (OxMet, all 24,460 spectra with results, `num_output_lines = 5`, rank-1 unless
"rerank", target-decoy FDR via `qvalue.py`-equivalent counting):

| Ranking score | PSMs @1% FDR | @5% | vs xcorr @1% |
|---|---|---|---|
| xcorr | 12,992 | 15,169 | -- |
| -log10 e-value | 13,677 | 15,564 | +5.3% |
| cosine alone (rank-1 by xcorr) | 10,564 | 15,325 | -18.7% |
| cosine alone (rerank top 5 by cosine) | 9,703 | 14,681 | -25.3% |
| xcorr * cosine (rerank top 5) | 14,238 | 15,765 | +9.6% |
| xcorr + 2*cosine (rerank top 5) | 14,275 | 15,788 | +9.9% |
| -log10 e-value + 3*cosine (rerank top 5) | 14,358 | 15,854 | +10.5% |

Split by precursor charge (the file has no 1+ precursors), the all-charge deficit of the
pure cosine turns out to come entirely from 3+ and higher -- the population where a z1-only
prediction of a 2+ precursor is compared against spectra dominated by z2 fragments:

| Ranking score | 2+ only (14,762 spectra) @1% | vs xcorr | 3+ and up (9,698) @1% | vs xcorr |
|---|---|---|---|---|
| xcorr | 9,402 | -- | 3,832 | -- |
| -log10 e-value | 9,528 | +1.3% | 4,043 | +5.5% |
| cosine alone (rank-1 by xcorr) | 9,733 | +3.5% | 2,827 | -26.2% |
| cosine alone (rerank top 5) | 9,261 | -1.5% | 1,194 | -68.8% |
| xcorr * cosine (rerank top 5) | 10,263 | +9.2% | 3,968 | +3.5% |
| xcorr + 2*cosine (rerank top 5) | 10,330 | +9.9% | 3,987 | +4.0% |

Rank-1 median cosine for 2+: targets 0.931, decoys 0.414; for 3+ and up: 0.572 / 0.267. On
the precursors the predictions actually model, the cosine alone already beats xcorr and
e-value at 1% FDR. Conclusion: the z2 fragment channels (dropped by the .cps v1 store and
not read by the scorer) and eventually 3+ inference are prerequisites for judging the
formula, not Phase 3 polish -- do the z2 extension before freezing the Phase 2 primary score.

Rank-1 median cosine over all charges: targets 0.825, decoys 0.320 -- the score separates well, but as a
pure PSM ranking over all charges it is length-blind (a 7-residue peptide matching 5 of 12 positions can
out-cosine a 25-residue peptide matching 30 of 48), which is why it loses to xcorr alone at
1% FDR while every xcorr-times/plus-cosine combination gains ~10%. Percolator was not
available on this machine, so the "as a rescoring feature" measurement is the top-5
re-rank above rather than a full semi-supervised model.

**Formula decision for Phase 2 (updated after Phases 1b-1d).** Keep `intensity_score` =
cosine on sqrt intensities as the reported column (decision 1). For `primary_score = 1` the
candidates are (a) raw cosine -- viable only with charge-matched predictions, where it beats
xcorr by +7.5% (OxMet) as a rank-1 score but loses ~6% of that when allowed to re-pick
candidates (N=5), or (b) a combined `xcorr + 2*intensity_score`, which is +12% (OxMet,
per-charge) / +20% (phospho, 2+-only preds) over xcorr, robust to the cosine weight (2-3),
equivalent to `xcorr * (0.25 + cos)`, and insensitive to N. E-value combinations are a
post-search ranking only (the E-value is not known when a candidate is scored). Working
proposal: (b). This changes Section 2.5's premise (the eviction gate, sort, deltaCn and
writer gates would key on the combined score) and needs sign-off before Phase 2 starts.

**Phase 1b: doubly-charged fragments (z2). DONE 2026-09-03.** The `.cps` v1 store had
dropped the b_z2/y_z2 (and modloss z2) predictions and the scorer read only charge-1 bins.
Now: `.cps` v2 (`carafe_pred_to_cps.py --channels 8`, the default; `CpsReader.read_row8()`,
with `read_row()` still serving the v1 4-channel view so mask tooling is untouched);
`.carafe_inten` v2 with explicit `code=name` channel pairs (codes 4-7 = z2) and the C++
scorer reading fragment charges 1..min(2, usiMaxFragCharge), excluding higher-charge
channels from both the dot product and |p| -- so for 2+ precursors (usiMaxFragCharge 1) z2
predictions are ignored entirely, exactly as XCorr never scores z2 fragments there, and
the 2+ numbers are unchanged by construction (T40 asserts this on the fixture). Rebuilt
stores: oxmet.v2.cps 1.05 GB (21 s), phospholarge.v2.cps 17.8 GB (5.5 min); oxmet.v2
.carafe_inten 267 MB, 20.0 peaks/entry (13% of peaks are z2); phospholarge.v2.carafe_inten
3.80 GB, 23.5 peaks/entry (13 min, 4.2 GB RSS).

| Ranking score | 3+ and up, z1 only | 3+ and up, z1+z2 | vs xcorr (3,832) |
|---|---|---|---|
| cosine alone (rank-1 by xcorr) | 2,827 | 3,327 | -26.2% -> -13.2% |
| cosine alone (rerank top 5) | 1,194 | 2,419 | -68.8% -> -36.9% |
| xcorr * cosine (rerank top 5) | 3,968 | 4,019 | +3.5% -> +4.9% |
| xcorr + 2*cosine (rerank top 5) | 3,987 | 4,050 | +4.0% -> +5.7% |

Rank-1 median cosine for 3+ and up: targets 0.572 -> 0.520, decoys 0.267 -> 0.215 (|o| now
spans the z2 ladder too; separation improves). All-charge totals: cosine alone 10,216,
xcorr * cosine 14,128 (+8.7%), xcorr + 2*cosine 14,212 (+9.4%). So z2 recovers about half
of the pure-cosine deficit on 3+ precursors; the rest is the prediction itself, which
Carafe made for 2+ precursors only (`--charges 2`). Closing it needs inference at 3+ (the
per-charge rows the store and builder already merge across), not more scorer work.

**Phase 1c: combination grid on both datasets (2026-09-03).** Unmasked FI_DB searches,
`num_output_lines = 5`, z2 intensity files; scores combined from xcorr, cosine and
E = -log10 e-value; PSMs at 1% FDR ranking spectra by the combined score (N=1 keeps
xcorr's peptide, N=5 lets the score re-pick among the stored 5 -- the two agree to ~1%,
i.e. the gain is cross-spectrum ordering, not peptide choice). MM2_R1 phospho: 34,445
spectra (13,005 at 2+, 21,440 at 3+ and up), 2.0e9 FI entries, 58 s, 14.4 GB RSS, 100% of
46.58M variants bound.

| Score | OxMet HeLa (xcorr 12,992) | MM2_R1 phospho (xcorr 14,831) |
|---|---|---|
| E alone | 13,677 (+5.3%) | 16,616 (+12.0%) |
| cosine alone (rank-1) | 10,216 (-21%) | 10,167 (-31%) |
| cosine alone, 2+ only | 9,733 vs xcorr 9,402 (+3.5%) | 8,128 vs xcorr 6,446 (+26%) |
| xcorr * cos | 14,158 (+9.0%) | 17,789 (+19.9%) |
| xcorr + 2*cos | 14,302 (+10.1%) | 17,850 (+20.4%) |
| E + 3*cos | 14,303 (+10.2%) | 17,776 (+19.9%) |
| E + xcorr + 3*cos | 14,403 (+10.9%) | 18,046 (+21.7%) |
| E + 2*xcorr + 3*cos | 14,403 (+10.9%) | 18,086 (+21.9%) |

Same plateau shape on both: every base score plus ~2-4 units of cosine gains the same
amount within ~1%, the cosine weight 2-3 transfers, products and sums are equivalent, and
three-term scores add <1% over the best two-term one. The absolute gain is twice as large
on phospho (+20% vs +10%), where the mod-site ambiguity gives the intensity pattern more
to disambiguate. Rank-1 median cosine on MM2_R1: targets 0.636, decoys 0.155.

**Phase 1d: per-charge records and 3+ predictions (2026-09-03, in progress).** Carafe was
run for 2+ precursors only on both datasets, so every 3+ spectrum was scored against the 2+
fragmentation pattern -- the remaining half of the pure-cosine 3+ deficit after z2. Format
v3 of `.carafe_inten` adds a per-entry precursor-charge byte (0 = the max-merge over all
predicted charges, the previous behaviour) and a `PerCharge` header; `carafe_cps_to_inten.py
--per-charge` (charges read from the peptides TSV by row_index, needs `--out-tsv`) writes one
record per (variant, predicted charge), `--only-charges` restricts which store rows are used
(for a same-.idx 2+-only baseline). Entries of one variant are consecutive, so the loader
still keeps one offset per variant; `Score()` walks them and takes the exact precursor-charge
match, else a charge-0 record, else the nearest lower predicted charge, else the lowest
higher (T40 covers all four cases). OxMet predictions were regenerated with `--charges 2,3`
in `carafe_oxmet_z23_20260903/` (7.52M rows, 150 chunks, 90 min inference, `primary.cps` v2
2.09 GB); three intensity files on that one .idx: `--only-charges 2` (the 2+-only baseline,
75,103,786 peaks -- identical to the old oxmet.v2 file, so inference is reproducible),
`--per-charge` (7.52M records, 543 MB), and the default max-merge over both charges.
xcorr and E-value are identical across the three runs (same index, same candidates); only
the cosine differs. HeLa, PSMs at 1% FDR, N=1 / N=5:

| Score | 2+-only preds | per-charge preds | merged max(2+,3+) |
|---|---|---|---|
| **All charges** (xcorr 12,992; E 13,677) | | | |
| cosine alone | 10,216 / 9,436 | **13,969 / 13,120** | 12,251 / 10,451 |
| xcorr * cos | 14,158 / 14,128 | 14,505 / 14,468 | 14,276 / 14,334 |
| xcorr + 2*cos | 14,302 / 14,212 | **14,570 / 14,521** | 14,303 / 14,346 |
| E + 3*cos | 14,303 / 14,317 | 14,525 / 14,541 | 14,422 / 14,454 |
| **3+ and up** (xcorr 3,832; E 4,043) | | | |
| cosine alone | 3,327 / 2,419 | **4,143 / 4,032** | 4,145 / 4,053 |
| xcorr + 2*cos | 4,048 / 4,050 | 4,190 / 4,203 | 4,163 / 4,163 |
| E + 3*cos | 4,194 / 4,200 | 4,241 / 4,247 | 4,239 / 4,244 |
| rank-1 median cosine, 3+ (targets/decoys) | 0.520 / 0.215 | 0.801 / 0.231 | 0.683 / 0.239 |

(2+ numbers are identical for the 2+-only and per-charge files by construction.) With
charge-matched predictions the pure cosine beats xcorr on every charge class and on all
charges combined (+7.5%, above the E-value's +5.3%), the 3+ target median cosine rises from
0.52 to 0.80, and xcorr + 2*cos reaches +12.1% over xcorr (+9.3% on 3+). Max-merging the
two charges' predictions is clearly worse than selecting by charge (it dilutes both
patterns), which settles the record design. Charges 4+ still fall back to the 3+ record
(1,034 spectra here); predicting 4+ as well is cheap at OxMet scale.

Phospho at 2+/3+ (2026-09-04): charge-3 predictions only were generated in
`carafe_phospholarge_z3_20260903/` (46.6M rows, 19.2 h inference, `primary.cps` 17.8 GB),
verified to share variant numbering with the existing 2+ workdir (all 46,588,597 tuples
identical; only the .idx fingerprint differs, because it encodes absolute file positions
shifted by the header's path string), so both per-charge files were built against the
existing `phospholarge.fasta.idx` and merged with `carafe.py inten-merge` into
`phospholarge.z23.percharge.carafe_inten` (93.18M records, 2.31e9 peaks, 8.06 GB; the MM2_R1 search then peaks at 18.6 GB RSS).
MM2_R1, same index, xcorr/E identical across runs, PSMs at 1% FDR, N=1 / N=5:

| Score | 2+-only preds | per-charge 2+/3+ preds |
|---|---|---|
| **All charges** (xcorr 14,831; E 16,616) | | |
| cosine alone | 10,167 / 8,539 | **18,039 / 17,312** |
| xcorr * cos | 17,789 / 17,631 | 18,575 / 18,585 |
| xcorr + 2*cos | 17,850 / 17,796 | 18,524 / 18,549 |
| xcorr + 3*cos | 17,683 / 17,634 | **18,650 / 18,705** |
| E + xcorr + 3*cos | 18,012 / 18,046 | 18,301 / 18,333 |
| **3+ and up** (xcorr 8,874; E 9,648) | | |
| cosine alone | 8,256 / 6,356 | **10,615 / 10,228** |
| xcorr + 3*cos | 10,311 / 10,162 | 10,674 / 10,668 |
| rank-1 median cosine, 3+ (targets/decoys) | 0.497 / 0.117 | 0.798 / 0.134 |

Same picture as OxMet, larger: with charge-matched predictions the pure cosine beats xcorr
by +21.6% and the E-value by +8.6% over all charges (3+: +19.6% over xcorr), the 3+ target
median cosine rises from 0.50 to 0.80, and xcorr + 3*cos reaches +26% over xcorr. Charges 4+
(4,903 spectra) still use the 3+ record.

**Phase 1e: XCorr-style background subtraction of the cosine (2026-09-04).** `intensity_score_bg`
= cosine minus the mean, over the 2*`xcorr_processing_offset` (150) nonzero bin shifts, of the
shifted *normalized* dot product (the normalized spectrum is shifted; the denominator stays
the unshifted |p||o|, so the mean is linear and reduces to one 151-bin window sum per ladder
position minus the centre; bins past the array edges count as 0, as in XCorr). Always
reported next to `intensity_score` (txt/pepXML/pin/mzIdentML/RTS); may be negative. T40
checks it equals the cosine on the plain fixture (no two peaks within 75 bins) and drops by
exactly p_b5*sqrt(49)/150/(|p||o|) when a noise peak is placed 0.5 Da above b5.

Effect: none to speak of. Rank-1 median cos - bg is 0.003 for targets and decoys alike on
both datasets; every ranking in the grid moves by < 0.2% (HeLa per-charge: cos 13,969 vs bg
13,953; xcorr + 2*cos 14,570 vs 14,553. MM2_R1: 10,167 vs 10,106; 17,850 vs 17,847). The
reason is the bin width: at `fragment_bin_tol` 0.02 the +/-75-bin window is +/-1.5 Da, so
apart from a fragment's own isotope peak the 150 shifted bins are almost all empty and the
subtracted mean is ~0. XCorr's construction was calibrated for 1 Da bins (+/-75 Da). A
mass-based window (e.g. +/-75 Da) would be the faithful analogue at high resolution, at
7,500 bins per ladder position -- only worth doing with the precomputed-array approach.

Low-resolution check (`fragment_bin_tol` 1.0005, `fragment_bin_offset` 0.4; the only local
human low-res data is the 2009 LTQ Orbitrap pair `20130226-comet-tests/sh_1617_JX_070209p_
KO410_run{1,2}.mzXML`, ion-trap CID, 1,252 MS2 scans with results pooled; OxMet per-charge
predictions, which are HCD-trained -- so a fragmentation-type mismatch is folded in). Here
the subtraction bites: rank-1 median cos - bg is 0.09 for targets vs 0.12 for decoys, so
the medians move from 0.512/0.376 (cos) to 0.386/0.220 (bg) and the rank-1 target-vs-decoy
AUC goes xcorr 0.648, E 0.652, cos 0.669, bg 0.677. PSM counts are too small for 1% FDR to
be meaningful (xcorr 102; a single decoy moves things by ~1%); at 5-10% FDR bg-based
combinations edge out cos-based ones by a few PSMs, consistent with the AUC. Also notable:
at 0.02 bins the ion-trap data yields results for only 86 of ~660 scans (the FI candidate
stage needs 0.02-Da matches), so the low-res settings are mandatory for such data.

Full-scale low-res check: `C:\Work\data\20231228_Lu_100ng_Hela_ITMS2_01.raw` (Lumos, ion-trap
MS2, 132,125 scans; searched with the Windows build, which reads .raw directly), same OxMet
per-charge predictions, 1.0005/0.4 bins, all-charge FDR, PSMs at 1%, N=1 / N=5:

| Score | ITMS2 HeLa |
|---|---|
| xcorr | 4,006 |
| -log10 e-value | 9,776 |
| cosine alone | 13,853 / 7,446 |
| cosine_bg alone | 5,861 / 2,791 |
| xcorr + 2*cos | 14,166 / 14,604 |
| xcorr + 2*bg | 14,580 / 14,948 |
| xcorr + 3*cos | **17,837 / 18,227** |
| xcorr + 3*bg | 16,736 / 16,961 |
| xcorr * cos | 16,961 / 17,182 |
| xcorr * max(bg, 0) | 17,149 / 17,217 |
| E + 3*cos | 15,468 / 15,857 |

Cross-check against a plain FASTA search with the user's standard low-res params
(`C:\Work\Data\comet.params`: same FASTA, Cys +57, 20 ppm, `isotope_error 0`, but
`theoretical_fragment_ions = 1`): xcorr 5,332 / E 15,107 at 1% FDR. With
`theoretical_fragment_ions = 0` (what the FI run above used) the FASTA search gives 3,834 /
9,704 -- i.e. the FI_DB run reproduces plain FASTA to within 5%, and the 1.5x E-value gap
was entirely the flanking-peak setting. **Rule (2026-09-04): low-res MS/MS searches with
`fragment_bin_tol = 1.0005` must use `theoretical_fragment_ions = 1` (M peak only); flanking
peaks (`theoretical_fragment_ions = 0`) are for high-res settings only.** The earlier ITMS2
table above (flanking peaks) is kept for the record; the M-peak-only table below is the one
to quote.
Re-running the FI + intensity search with `theoretical_fragment_ions = 1` (cosine is
unaffected; xcorr/E improve):

| Score | ITMS2 HeLa, M-peak-only (N=1 / N=5) |
|---|---|
| xcorr | 5,442 |
| -log10 e-value | 15,273 |
| cosine alone | 15,117 / 7,947 |
| cosine_bg alone | 6,207 / 2,539 |
| xcorr + 2*cos | 22,315 / 22,763 |
| xcorr + 3*cos | **24,863 / 25,126** |
| xcorr + 3*bg | 20,821 / 20,762 |
| xcorr * cos | 23,020 / 23,261 |
| E + 3*cos | 20,549 / 20,718 |

So on ion-trap data with the proper xcorr settings: cosine alone matches the E-value
(15,117 vs 15,273; 2.8x xcorr), and xcorr + 3*cos is 4.6x xcorr and 1.6x the E-value.

Rank-1 medians targets/decoys (flanking run): cos 0.677/0.532, bg 0.366/0.226 (the
subtraction removes 0.27 from targets and 0.29 from decoys -- at 1 Da bins the 150-shift
window really is noise). Two conclusions: (1) on ion-trap data the cosine is far stronger than XCorr as a
score (3.5x the PSMs alone; xcorr + 3*cos is 4.5x xcorr and 1.8x the E-value), so the
intensity score matters MORE at low resolution, where XCorr's 1 Da bins discard most of the
discriminating information; (2) the background subtraction still does not pay: bg alone is
much worse than cos (it removes a constant-ish offset whose size tracks |o|, i.e. spectrum
density, which the cosine's own normalisation already handles), and in combinations it is
a wash (better at weight 2, worse at weight 3). Caveats: all-charge FDR with 1 Da bins mixes
charge classes with different score distributions (xcorr's all-charge count is below its
2+-only count for that reason -- per-charge FDR or Percolator would be the fair accounting),
and the HCD-trained predictions are being applied to CID spectra.

**Phase 2 (2026-09-04): primary_score switch implemented and evaluated for raw cosine and
cosine_bg.** `primary_score` = 0 xcorr / 1 intensity_score / 2 intensity_score_bg selects the
score that gates retention (XcorrScoreI's early reject, StorePeptideI's eviction and the
lowest-stored-score threshold -- `PrimaryScore()`, `PrimaryScoreOf()`, `ResultIsReportable()`,
`LowestPrimaryScoreInit()` in core/Types.h), orders results (SortFnXcorr), and defines
usiRankXcorr, deltaCn and the writers' report gates; empty slots read as "no floor" so a
negative intensity_score_bg can be stored; the E-value stays xcorr-derived; minimum_xcorr
applies to xcorr mode only. Modes 1/2 require predicted_intensity_file, an indexed search
and decoy_search 0 (refused loudly; for an indexed search decoy_search comes from the .idx
header). T41 covers the three modes on the fixture and the refusals; fast suite 60/60.
Combined scoring as a primary is deferred (user decision).

Results, rank-1 PSMs at 1% FDR; rows = which score chose each spectrum's peptide (the run's
primary), columns = which column ranked spectra for the FDR:

| Run | ranked by xcorr | by cosine | by E | by cosine_bg |
|---|---|---|---|---|
| **HeLa OxMet, high-res** (24,460 spectra) | | | | |
| primary = xcorr | 12,992 | 13,973 | 13,691 | 13,954 |
| primary = cosine | 13,822 | **13,100** | 13,934 | 13,067 |
| primary = cosine_bg | 13,790 | 13,067 | 13,917 | **13,059** |
| **MM2_R1 phospho, high-res** (34,445) | | | | |
| primary = xcorr | 14,831 | 17,927 | 16,611 | 17,937 |
| primary = cosine | 17,508 | **16,562** | 17,373 | 16,487 |
| primary = cosine_bg | 17,514 | 16,562 | 17,421 | **16,488** |
| **ITMS2 HeLa OxMet, low-res** (127,665) | | | | |
| primary = xcorr | 5,442 | 15,116 | 15,261 | 6,206 |
| primary = cosine | 21,138 | **3,976** | 23,515 | 755 |
| primary = cosine_bg | 15,829 | 5,552 | 20,685 | **1,126** |

The bold diagonal is "the score as a true primary" (it chose the peptide and ranks the
spectra). Cosine as primary: HeLa 13,100 (+0.8% over xcorr as primary, but 6% below
using the cosine to rescore xcorr's picks), MM2_R1 16,562 (+11.7% / 7.6% below rescoring),
ITMS2 3,976 (-27% / far below rescoring's 15,116). cosine_bg as primary is indistinguishable
from cosine at high resolution and worse at low. "E-value as primary" is not a separate
search-time option -- within a spectrum the E-value is a monotone transform of xcorr, so it
picks the same peptide as xcorr in 100% of spectra -- but ranking xcorr's picks by E is the
best true primary among the existing scores on every dataset: HeLa 13,677, MM2_R1 16,616,
ITMS2 15,273. The cosine as primary is 4% below that on HeLa, effectively tied on MM2_R1
(16,562 vs 16,616) and far below at low resolution. The peptide choice differs from xcorr's
in 17% (HeLa), 29% (MM2_R1) and 74% (ITMS2) of spectra, with symmetric target/decoy label
flips -- the primary-cosine losses come from the inflated decoy tail when the max over all
candidates is taken, as the top-5 analysis predicted, and they grow with candidate count
(1 Da bins).

Unexpected and useful: the cosine-primary run *rescored by the E-value* is the best single-
column result on the low-res data (23,515; xcorr-mode E 15,261; the offline xcorr + 3*cos
rerank gave 24,863), and second-best at high resolution (HeLa 13,934 vs 13,973; MM2_R1
17,373 vs 17,927). Letting the cosine choose the peptide and xcorr/E rank the spectra is an
implicit two-factor score -- a decoy that wins on cosine rarely also has a high xcorr -- and
it is available today without any combined-score code. It is the natural bridge to the
deferred combined-score work.

**Phase 3a (2026-09-04): predicted-intensity-weighted XCorr (`xcorr_pred`).** The user's
second score-function change. XcorrScoreI()'s fast-xcorr sum with every ladder term weighted
by w = 0.1 + 0.9*sqrt(predicted relative intensity) for a b/y position at fragment charge
1/2 (unshifted, or the modloss channel at the NL-shifted slot) and w = 0.1 for anything
without a prediction (other ion series, z3+, other NL slots, precursor-loss peaks);
`CometIntensityStore::Decode()` now decodes a variant's record once per candidate and both
the cosine (`Score()`) and the weights (`Weight()`) read it. Same 0.005 scale and 3-decimal
rounding as xcorr; 0.0 when the variant has no record. Unlike the cosine it is an
unnormalised sum over the full XCorr ladder (all series, all fragment charges, flanking
bins and neutral losses) of the windowed, background-subtracted array -- i.e. XCorr with
intensity weights, not a cosine. Reported as `xcorr_pred` (txt after intensity_score_bg;
pepXML/pin/mzIdentML/RTS) and selectable as `primary_score = 3`. T40 pins two exact
invariants: a record predicting q=255 at every ladder position reproduces xcorr exactly, an
all-floor record gives 0.1*xcorr. Fast suite 60/60 on Linux; T39-T41 pass on MSVC.

| Run (its primary chose the peptide) | ranked by xcorr | by cosine | by E | by xcorr_pred |
|---|---|---|---|---|
| **HeLa OxMet, high-res** | | | | |
| primary = xcorr | 12,992 | 13,969 | 13,677 | 13,870 |
| primary = cosine | 13,822 | 13,100 | 13,934 | -- |
| primary = xcorr_pred | 13,236 | 13,436 | 13,770 | **13,504** |
| **MM2_R1 phospho, high-res** | | | | |
| primary = xcorr | 14,831 | 18,039 | 16,616 | 18,209 |
| primary = cosine | 17,508 | 16,562 | 17,371 | -- |
| primary = xcorr_pred | 15,859 | 17,345 | 16,710 | **17,484** |
| **ITMS2 HeLa OxMet, low-res** | | | | |
| primary = xcorr | 5,442 | 15,117 | 15,273 | 18,284 |
| primary = cosine | 21,164 | 3,976 | 23,541 | -- |
| primary = xcorr_pred | 8,917 | 9,183 | 16,755 | **17,185** |

As a TRUE primary xcorr_pred is the best single score on MM2_R1 (17,484 vs E 16,616, cosine
16,562) and ITMS2 (17,185 vs E 15,273, cosine 3,976) and second to the E-value on HeLa
(13,504 vs 13,677) -- it keeps xcorr's within-spectrum behaviour (peptide choice differs
from xcorr's in 12% / 22% / 55% of spectra vs the cosine's 17% / 29% / 74%, flips symmetric)
while carrying the intensity agreement. As a rescoring column on xcorr's picks it is the best
single column on MM2_R1 (18,209) and ITMS2 (18,284, vs cosine 15,117 and E 15,273) and just
behind the cosine on HeLa (13,870 vs 13,969). So the prediction from the design discussion
held on the primary side (unnormalised sum -> good chooser) and was pessimistic on the
ranking side: the windowed, background-subtracted observed array plus intensity weights
ranks as well as or better than the cosine except on the cleanest high-res data. The pure
cosine still wins one thing: choose-by-cosine then rank-by-E (23,541 on ITMS2).

**Phase 3b (2026-09-04): globally normalized xcorr_pred (`xcorr_pred_g`).** Same weighted
sum as xcorr_pred but over the spectrum normalized ONCE (base peak 50 over the whole
spectrum -- the SP-score array scaled by 0.5, sqrt intensities, no 5% floor) instead of
MakeCorrData()'s 10-window normalization, with the same +/-75-bin mean subtraction and,
when theoretical_fragment_ions = 0, the same half-weight +/-1-bin flanking terms
(`CometIntensityStore::GlobalXcorrValue()`, one 151-bin window sum per term, three with
flanking). Column `xcorr_pred_g`, `primary_score = 4`. T40's oracle for it is exact: on the
isolated-peak fixture each matched peak contributes o*(1 - 1/150) because the two empty
flanking bins each carry the peak's negative window mean. Fast suite 60/60; T39-T41 on MSVC.

| Run (its primary chose the peptide) | by xcorr | by E | by xcorr_pred | by xcorr_pred_g |
|---|---|---|---|---|
| **HeLa OxMet, high-res** | | | | |
| primary = xcorr | 12,992 | 13,677 | 13,870 | 11,965 |
| primary = xcorr_pred | 13,236 | 13,770 | **13,504** | -- |
| primary = xcorr_pred_g | 13,301 | 13,801 | 13,563 | **11,726** |
| **MM2_R1 phospho, high-res** | | | | |
| primary = xcorr | 14,831 | 16,616 | 18,209 | 16,505 |
| primary = xcorr_pred | 15,859 | 16,710 | **17,484** | -- |
| primary = xcorr_pred_g | 16,164 | 17,022 | 17,619 | **15,343** |
| **ITMS2 HeLa OxMet, low-res** | | | | |
| primary = xcorr | 5,442 | 15,273 | 18,284 | 12,315 |
| primary = xcorr_pred | 8,917 | 16,755 | **17,185** | -- |
| primary = xcorr_pred_g | 10,480 | 16,862 | 17,554 | **10,661** |

Uniformly worse than the windowed xcorr_pred: as a true primary 11,726 vs 13,504 (HeLa,
below even xcorr), 15,343 vs 17,484 (MM2_R1), 10,661 vs 17,185 (ITMS2); as a rescoring
column on xcorr's picks 11,965 vs 13,870, 16,505 vs 18,209, 12,315 vs 18,284. So the
10-window normalization is doing real work even when predicted intensities supply the
weights -- a globally normalized spectrum lets the base-peak region dominate the sum and
any prediction error on the few dominant peaks swamps the rest, while windowing keeps every
m/z region's evidence in play. The hypothesis that windowing "fights" the weights is
rejected; xcorr_pred (windowed) stays the candidate. One oddity for later: the
xcorr_pred_g-primary run rescored by xcorr_pred (17,554 on ITMS2) edges out xcorr_pred's
own diagonal, i.e. the two normalizations pick slightly different peptides.

**Phase 3c (2026-09-05): linear-weight xcorr_pred (`xcorr_pred_lin`).** Same as xcorr_pred
(windowed array) but w = 0.1 + 0.9*rel with no sqrt (rel = stored sqrt value squared;
`CometIntensityStore::WeightLin()`). Column `xcorr_pred_lin`, `primary_score = 5`; T40's
full-weight / all-floor invariants hold for it too. Fast suite 60/60; T39-T41 on MSVC.

| Run (its primary chose the peptide) | by xcorr | by E | by xcorr_pred | by xcorr_pred_lin |
|---|---|---|---|---|
| **HeLa OxMet, high-res** | | | | |
| primary = xcorr | 12,992 | 13,677 | 13,870 | 13,137 |
| primary = xcorr_pred | 13,236 | 13,770 | **13,504** | -- |
| primary = xcorr_pred_lin | 13,057 | 13,588 | 13,123 | **11,661** |
| **MM2_R1 phospho, high-res** | | | | |
| primary = xcorr | 14,831 | 16,616 | 18,209 | 17,706 |
| primary = xcorr_pred | 15,859 | 16,710 | **17,484** | -- |
| primary = xcorr_pred_lin | 15,709 | 16,481 | 17,042 | **16,032** |
| **ITMS2 HeLa OxMet, low-res** | | | | |
| primary = xcorr | 5,442 | 15,273 | 18,284 | 15,153 |
| primary = xcorr_pred | 8,917 | 16,755 | **17,185** | -- |
| primary = xcorr_pred_lin | 9,018 | 16,674 | 16,971 | **12,238** |

Uniformly worse than the sqrt weights: as a true primary 11,661 vs 13,504 (HeLa), 16,032
vs 17,484 (MM2_R1), 12,238 vs 17,185 (ITMS2); as a rescoring column 13,137 vs 13,870,
17,706 vs 18,209, 15,153 vs 18,284. The linear weight is steeper (a fragment predicted at
25% of the base peak gets w = 0.33 instead of 0.55), so the few dominant predicted peaks
carry the score and the many weaker fragments -- which are still real evidence, and whose
observed intensities Comet has already sqrt-compressed -- are down-weighted below their
worth. sqrt weights match the sqrt on the observed side and stay the choice.

Standing after Phases 3a-3c: `xcorr_pred` (windowed array, sqrt weights, 0.1 floor) is the
best single true primary (best on MM2_R1 and ITMS2, within 1.3% of the E-value on HeLa) and
the best single rescoring column on MM2_R1 and ITMS2; the cosine remains the best rescoring
column on clean high-res HeLa by 0.7%, and choose-by-cosine / rank-by-E remains the best
single-column result on ion-trap data (23,541).

**Phase 3d (2026-09-05): observed-spectrum normalization sweep for xcorr_pred (`xcorr_pred_n`).**
MakeCorrData()'s 10 windows span 0..highest observed ion, so the window width scales with
precursor mass (~120 Da for a 2+ at m/z 600, ~270 Da for a 3+ at m/z 900) and the number of
fragments per window grows with peptide length -- an untuned length dependence. New
experimental params `xcorr_pred_norm_mode` (1 = N equal windows over the span, 2 = fixed
W-Da windows, 3 = sliding +/-W Da local maximum on a W/4-Da grid) and
`xcorr_pred_norm_param` (N or W) build a per-spectrum grid of SP-array maxima in
preprocessing (`CometPreprocess::BuildNormGrid()`, `Query::vfNormGridMax`); the column
`xcorr_pred_n` (`primary_score = 6`) is xcorr_pred's weighted sum over that normalized array
(50/local max, MakeCorrData's 5% floor, the +/-75-bin mean over the scaled values, flanking
when theoretical_fragment_ions = 0; `CometIntensityStore::NormXcorrValue()`). xcorr itself
is untouched. T40 checks mode 1/N=10 == xcorr_pred and mode 2/W=5000 == xcorr_pred_g exactly.

Sweep, xcorr's rank-1 picks ranked by xcorr_pred_n, PSMs at 1% FDR, all charges (reference
xcorr_pred: 13,870 / 18,209 / 18,284):

| Mode | Param | HeLa OxMet | MM2_R1 phospho | ITMS2 HeLa |
|---|---|---|---|---|
| 1: N windows | 5 | 13,650 | 17,884 | 16,563 |
| 1: N windows | 10 | 13,872 | 18,223 | 18,382 |
| 1: N windows | 20 | 13,850 | 18,249 | 18,728 |
| 1: N windows | 40 | 13,902 | 18,336 | 17,094 |
| 2: fixed Da | 50 | 13,859 | 18,475 | 17,838 |
| 2: fixed Da | 100 | 13,813 | **18,478** | **19,358** |
| 2: fixed Da | 200 | 13,664 | 18,228 | 18,440 |
| 3: sliding +/-Da | 50 | 13,769 | 18,443 | 19,058 |
| 3: sliding +/-Da | 100 | 13,529 | 18,241 | 17,778 |
| 3: sliding +/-Da | 200 | 13,107 | 17,759 | 16,953 |

Mode 1 / N=10 reproduces xcorr_pred to within 0.5% on real data (the residual is
MakeCorrData's bins-past-highest-ion handling). At high resolution the normalization is a
weak lever: every config is within +/-1.5% except the widest sliding windows. At low
resolution it matters: fixed 100-Da windows +5.9%, sliding +/-50 Da +4.2%, 20 spectrum-
relative windows +2.4%, while both finer and coarser settings lose. Fixed 100-Da windows are
the robust choice (best on MM2_R1 and ITMS2, -0.4% on HeLa), consistent with the length-
dependence hypothesis: a fixed mass window removes the precursor-mass scaling of the window
width.

As a TRUE primary (`primary_score = 6`, the diagonal), vs xcorr_pred's 13,504 / 17,484 / 17,185:

| xcorr_pred_n config | HeLa OxMet | MM2_R1 phospho | ITMS2 HeLa |
|---|---|---|---|
| mode 2, fixed 100 Da | 13,422 (-0.6%) | **17,717 (+1.3%)** | **18,138 (+5.5%)** |
| mode 3, sliding +/-50 Da | 13,373 (-1.0%) | 17,684 (+1.1%) | 18,075 (+5.2%) |

Same shape as the rescoring sweep: neutral at high resolution, a clear gain on phospho and
especially on ion-trap data. Fixed 100-Da windows are the recommended normalization for the
intensity-weighted score; whether to adopt them for xcorr itself is a separate question
(xcorr was not touched here) that would need its own sweep against Comet's baseline.

**Phase 3d, 15-file confirmation (2026-09-07).** Six configs (N=10, N=20, fixed 50/100/200
Da, sliding +/-50 Da) on 5 ion-trap HeLa runs (`/mnt/c/Work/data/HeLa_ITMS2`, Lumos/Fusion
HCD with ion-trap detection, 1.0005/0.4/M-peak, 126-140k MS2 each), 5 high-res HeLa runs
(`HeLa_OTMS2`, Exploris 480, 34-47k MS2 each) and 5 phospho runs (`human_phos`: MM2_R1/R2 plus
three QE PXD001546 TiOx runs, ~30k MS2 each; all Monocle mzXML, centroided). Totals of rank-1
PSMs at 1% FDR ranking xcorr's picks by xcorr_pred_n:

| Set | xcorr | E | xcorr_pred | N=10 | N=20 | fixed 50 | fixed 75 | fixed 100 | fixed 200 | sliding 50 |
|---|---|---|---|---|---|---|---|---|---|---|
| ITMS2 (5 files) | 80,876 | 135,172 | 154,125 | +0.0% | +0.3% | -2.0% | +1.2% | +2.1% | -1.5% | **+2.2%** |
| OTMS2 (5 files) | 106,606 | 114,871 | 116,698 | +0.1% | +3.6% | **+4.9%** | +3.1% | +2.5% | -1.6% | +1.1% |
| phospho (5 files) | 59,467 | 71,350 | 78,416 | +0.1% | +0.4% | **+0.7%** | +0.6% | +0.6% | -0.2% | +0.5% |

Per file the winner is consistent within each set (fixed 50 on all five OTMS2 files; fixed
100 or sliding 50 on every ITMS2 file; phospho flat within +/-0.7%). Fixed-mass windows beat
the spectrum-relative ones everywhere; the best width depends on the fragment bin: ~50 Da at
0.02 Da bins, ~100 Da at 1.0005 Da bins (50 Da is -2% there). Summed over the 15 files, a
single fixed width gains most at 100 Da (+6.6k PSMs; 75 Da +5.9k; 50 Da +3.3k), while a
bin-width-dependent choice (50 Da at 0.02, 100 Da at 1.0005) gains +9.5k -- the
two tested bin sizes cannot define a rule for other fragment_bin_tol values (0.33 and 0.5 are
in use), so a single default was chosen: **fixed 75 Da (`xcorr_pred_norm_mode = 2`,
`xcorr_pred_norm_param = 75`)** -- positive on all three sets and within 1.8 points of each
set's best; xcorr_pred keeps MakeCorrData's array as the reference. Note the Monocle
mzXML of 20231228_ITMS2_01 identifies more than the .raw read directly (xcorr 7,373 vs
5,442) -- Monocle's monoisotopic precursor correction -- so the earlier single-file ion-trap
numbers are not directly comparable to this table.

**Phase 3e (2026-09-07): fixed-mass windows for XCorr itself (`xcorr_norm_mode`).** The
same window construction made selectable inside MakeCorrData() (`xcorr_norm_mode` 0 = classic
10 windows, default; 1 = N windows; 2 = fixed W Da; 3 = sliding +/-W on a W/4 grid;
`xcorr_norm_param`), so xcorr, the e-value and xcorr_pred/_lin all follow; T42 pins mode
1/N=10 == classic exactly and the default unchanged. 15-file totals, rank-1 PSMs at 1% FDR
ranked by xcorr / E / xcorr_pred, fixed windows vs classic:

| Set | classic (xcorr / E / xcorr_pred) | fixed 50 Da | fixed 75 Da | fixed 100 Da |
|---|---|---|---|---|
| ITMS2 (5) | 80,876 / 135,172 / 154,125 | -24.2% / -10.3% / -4.4% | -13.1% / -2.7% / -0.6% | -8.4% / +0.6% / +1.5% |
| OTMS2 (5) | 106,606 / 114,871 / 116,698 | +0.1% / +3.3% / +5.4% | -0.9% / +1.4% / +3.1% | -1.6% / +0.3% / +2.2% |
| phospho (5) | 59,467 / 71,350 / 78,416 | -- | -4.6% / +2.1% / +0.6% | -- |

Verdict: do NOT change XCorr's own normalization. Raw xcorr as a cross-spectrum ranker gets
worse under fixed-mass windows everywhere (badly so at low resolution: -13% at 75 Da, -24%
at 50 Da), because the number of windows then scales with precursor mass and the raw sum
picks up a stronger length/mass dependence; the e-value, fit per spectrum, absorbs part of
that (+1 to +3% at high resolution, -3% at low resolution for 75 Da) and xcorr_pred most of
it -- but xcorr_pred reaches the same gains from its own array (`xcorr_pred_n`, fixed 75
Da default) without touching xcorr, its e-value, or Comet's default output. The one place
fixed windows help xcorr's e-value at low resolution (100 Da, +0.6%) is within noise.
`xcorr_norm_mode` stays at 0 and is kept as an experiment knob. Consistency check: xcorr_pred
under xcorr_norm_mode 2/50 on OTMS2 (123,000) matches xcorr_pred_n mode 2/50 (122,474),
the same normalization reached two ways.

**Phase 3f (2026-09-08): 15-file confirmation of the score comparison.** The Phase 1-2
score-family conclusions rested on one file per set; repeated on the 15-file sets of Phase 3d
(classic xcorr windows, xcorr_pred_n at its fixed 75-Da default, charge-matched predictions).
Rank-1 PSMs at 1% FDR. (a) Rescoring: xcorr's rank-1 pick per spectrum, ranked by each column
(free, from the baseline runs). (b) True primary: `primary_score` set so the score also chooses
the candidate, ranked by itself.

| Set | xcorr | E | cosine | cosine_bg | xcorr_pred | xcorr_pred_n |
|---|---|---|---|---|---|---|
| (a) ITMS2 (5) | 80,876 | 135,172 | 137,582 | 87,147 | 154,125 | 155,965 |
| (a) OTMS2 (5) | 106,606 | 114,871 | 111,471 | 111,337 | 116,698 | 120,281 |
| (a) phospho (5) | 59,467 | 71,350 | 77,933 | 77,868 | 78,416 | 78,911 |
| (a) all 15, vs E | -23.2% | 321,393 | +1.7% | -14.0% | +8.7% | +10.5% |
| (b) ITMS2 (5) | 80,876 | 135,172 | 56,299 | -- | 144,572 | 143,395 |
| (b) OTMS2 (5) | 106,606 | 114,871 | 92,471 | -- | 111,283 | 114,940 |
| (b) phospho (5) | 59,467 | 71,350 | 69,432 | -- | 76,697 | 77,283 |
| (b) all 15, vs E | -23.2% | 321,393 | -32.1% | -- | +3.5% | +4.4% |

Confirmed on 15 files: the cosine is a useful cross-spectrum ranker (E-value strength on
HeLa, +9% over E on phospho) but a poor chooser (-32% as true primary); background
subtraction is neutral at high resolution and destroys the cosine at 1.0005-Da bins (the
+/-75-bin window spans 150 Da of a dense ion-trap spectrum); xcorr_pred_n is the best
rescoring column on 13/15 files and the best true primary overall (+4.4% over E), with
xcorr_pred slightly ahead of it as a true primary on ion trap (+7.0% vs +6.1%). Two
corrections to the single-file picture: on the Exploris HeLa set neither xcorr_pred (-3.1%)
nor xcorr_pred_n (+0.1%) beats the E-value as a true primary (the HeLa QC file had suggested
they did), and on every set rescoring xcorr's picks by xcorr_pred_n beats making xcorr_pred_n
the chooser (355,157 vs 335,618) -- a true primary also maximizes the decoys' scores over
their candidates, so its null distribution moves up with the targets'; xcorr choosing and
xcorr_pred_n ranking is the stronger arrangement until the intensity score gets its own
e-value. The ion-trap file `MS1_windows_02` is a BoxCar-style windowed-MS1 acquisition (four
Orbitrap MS1 segments 375-550/540-650/640-800/790-1575 per cycle, MS2 identical to the
others): more 2+ precursors, a much cleaner rank-1 population (decoy fraction 23% vs 34%),
5x the raw-xcorr PSMs of its siblings and about a third of the set's totals; the cosine
beats xcorr_pred_n on it, the only ion-trap file where it does.

**Phase 3g (2026-09-08): mokapot (Percolator) evaluation of each primary score.** mokapot
(/mnt/c/Work/mokapot, 0.10.1.dev8; installed in ~/.mokapot/.venv) consumes Comet's own
`output_percolatorfile = 1` .pin directly (traditional tab-separated protein tail; the six
intensity columns are already pin features on this branch) -- no converter needed. It competes
per (ScanNr, ExpMass) = per (scan, charge) like tools/qvalue.py, but re-picks among all
`num_output_lines` (5) PSMs with the learned linear SVM (Percolator-style), and its tdc
q-value uses (decoys+1)/targets (4 PSMs more conservative than qvalue.py on a 34k-spectrum
file). Bug to remember: `read_percolator` chunks feature columns 19 at a time and splits the
ScanNr/ExpMass/Label identifiers across chunks unless the column count happens to leave
remainder 1 ("No objects to concatenate") -- set
`MOKAPOT_CHUNK_SIZE_COLUMNS_FOR_DROP_COLUMNS=10000`. Design (user decision): for each primary
score S the pin comes from the true-primary search (retention and the 5 lines governed by S)
and the features are S plus the non-xcorr pin columns only (lnrSp, Sp, IonFrac, Mass, PepLen,
Charge flags, enzN/enzC/enzInt, lnNumSP, dM, absdM); lnExpect, deltCn, deltLCn and the other
Xcorr* variants are dropped, Xcorr itself kept only in the xcorr run. Mean of seeds 1-3
(per-file seed spread <= 254 PSMs, i.e. < 1%), rank-1 PSMs at 1% mokapot q-value:

| Set | xcorr | cosine | xcorr_pred | xcorr_pred_n |
|---|---|---|---|---|
| ITMS2 (5) | 167,297 | 233,233 (+39.4%) | 209,789 (+25.4%) | 213,696 (+27.7%) |
| OTMS2 (5) | 131,208 | 139,414 (+6.3%) | 136,151 (+3.8%) | 137,104 (+4.5%) |
| phospho (5) | 75,479 | 82,926 (+9.9%) | 80,915 (+7.2%) | 81,427 (+7.9%) |
| all 15 | 373,984 | 455,573 (+21.8%) | 426,855 (+14.1%) | 432,227 (+15.6%) |

The ordering cosine > xcorr_pred_n > xcorr_pred > xcorr holds on every set and on all 15
individual files. This reverses the single-score verdict on the cosine: sorted alone it is a
poor chooser (-32% vs E as a true primary), but with Sp / lnrSp / IonFrac in the model
supplying the explained-intensity information it lacks, its strength as a cross-spectrum
ranker carries it. (Scripts: scratchpad eval/mokapot_primary.py; outputs under
eval/mokapot/primary/.)

**Phase 3h (2026-09-08): offline estimate of a dimension-conditioned cosine.** Motivated by
Phase 3g: the cosine's decoy null falls steeply with the size of the vectors it is computed over
(decoy mean cosine by `ions_total` n, the theoretical b/y count over the charges considered and
a proxy for the cosine's dimension count: ion trap 0.68 at n=12 -> 0.43 at n=80, high-res
0.62 -> 0.23, phospho 0.52 -> 0.15; sd 0.11-0.22, mildly declining), so a single cosine
threshold is set by short decoys. Estimate from the existing 15 baseline outputs (xcorr
chooses, column ranks): z_n = (cos - mu_n) / sd_n with mu/sd from the rank-1 decoys of the
same file per n (sparse bins merged with neighbours to >= 50 decoys); rank-1 PSMs at 1% FDR:

| Set | E | cosine | xcorr_pred_n | z_n (self) | z_L (length) | z_n (other files of set) |
|---|---|---|---|---|---|---|
| ITMS2 (5) | 135,172 | 137,582 | 155,965 | 194,151 (+43.6%) | 181,297 | 192,787 |
| OTMS2 (5) | 114,871 | 111,471 | 120,281 | 130,190 (+13.3%) | 131,179 | 130,235 |
| phospho (5) | 71,350 | 77,933 | 78,911 | 79,578 (+11.5%) | 79,573 | 79,557 |
| all 15, vs E | 321,393 | +1.7% | +10.5% | +25.7% | +22.0% | +25.3% |

Calibrating from the other files of the same set (no circularity with the evaluated decoys)
reproduces the self-calibrated result, and n beats plain length on ion trap (194k vs 181k).
The calibrated cosine as a rescoring column exceeds xcorr_pred_n on every set and approaches
the mokapot cosine model (Phase 3g: 233k / 139k / 83k) with a two-parameter-per-bin
correction. The null is instrument-dependent: applying the high-res table to the ion-trap set
drops it to 125,666, so the calibration must be per run (or per spectrum, i.e. a cosine
e-value), not a shipped table. Applying z_n to the cosine-primary p1 outputs is not
meaningful (the raw cosine already chose the short-peptide decoys there; -13% vs E) -- the
true-primary form needs the calibrated score at choose time and cannot be estimated offline.
Next step: implement the per-run/per-spectrum calibrated cosine in Comet (design Option 1,
cosine e-value in post-analysis, first) and verify against this +25.7% estimate.
(Script: scratchpad eval/cos_calib.py.)

**Phase 3i (2026-09-09): target match percentage (TMP) and ceiling recovery.** TMP
(user-proposed statistic): the percentage of query units -- (scan, charge), the same
competition unit as tools/qvalue.py and mokapot -- whose top-ranked peptide is a target.
Computed on the raw search output before any FDR thresholding or re-ranking, so it is
independent of score calibration; Comet reports score ties with equal `num`, so rank-1 is
deduped per unit (first row wins), and within a spectrum the e-value is a monotone
transform of xcorr, so E's per-spectrum pick and TMP are identical to xcorr's by
construction. The Phase 3f/3g outputs did not survive (session scratchpad), so the 15-file
runs were regenerated (baseline p0 plus true-primary p1/p3/p6 per file) in
`/mnt/c/Work/data/inten_eval/tmp15_20260909/` (60 searches, Linux HEAD build; scripts
`tmp_stat.py`, `confirm_fdr.py`, `ab_sweep.py` alongside). The regeneration reproduces
the Phase 3f (b) true-primary table EXACTLY -- all 12 set x primary cells, including
phospho, once PSMs are counted one per (scan, charge) unit (first rank-1 row wins). The
phospho params, lost with the original scratchpad and reconstructed here (high-res
template + the `carafe_phospholarge_parquet_20260902` idx / z23-percharge inten pairing),
are therefore confirmed equivalent. Counting convention gotcha: `tools/qvalue.py` counts
every rank-1 ROW, and Comet reports score ties as multiple num==1 rows -- phospho-site
positional isomers tie constantly, so raw row counting runs ~2% high on the phospho set
(and ~0.1% on HeLa) vs the deduped-per-unit numbers recorded in Phase 3f. Operational
trap hit on the way: a `primary_score` line appended AFTER `[COMET_ENZYME_INFO]` is
silently ignored (that section must end the file) -- the first regeneration ran all
"primaries" as xcorr baselines; params edits must land before the enzyme section, and a
loud warning in Comet would be worth adding.

TMP, % of units whose top pick is a target (~1.03M units over the 15 files).
(a) = column rescoring of the baseline's 5 retained candidates; (b) = each score as true
primary, its own rank-1:

| Set | (a) xcorr/E | (a) cosine | (a) cosine_bg | (a) xcorr_pred | (a) xcorr_pred_n | (b) cosine | (b) xcorr_pred | (b) xcorr_pred_n |
|---|---|---|---|---|---|---|---|---|
| ITMS2 (5) | 68.35 | 70.41 | 70.81 | 69.79 | 69.78 | 69.34 | 70.19 | 70.13 |
| OTMS2 (5) | 83.73 | 84.43 | 84.41 | 84.11 | 84.17 | 84.49 | 84.15 | 84.17 |
| phospho (5) | 75.41 | 75.79 | 75.79 | 75.58 | 75.61 | 75.88 | 75.60 | 75.63 |
| all 15 | 72.61 | 74.12 | 74.37 | 73.63 | 73.63 | 73.45 | 73.89 | 73.86 |

The cosine family has the highest column-TMP of any score (74.12; cosine_bg 74.37)
despite the worst true-primary 1% FDR yield -- the calibration-free confirmation of the
Phase 3g/3h diagnosis that its target-picking signal is the strongest in the family and
only its decoy null placement fails. Per-file consistency check: MS1_windows_02 TMP 77.3%
vs ~66% for its ITMS2 siblings, matching the decoy-fraction 23%-vs-34% note in Phase 3f.

Ceiling recovery: TMP has a ~50% guessing floor (a 1:1 target-decoy database means each
rank-1 decoy implies ~1 false target among the rank-1 targets), so the calibration-free
estimate of genuinely identifiable units is `N x (2*TMP - 1)` -- at 72.6% TMP that is
~45% of units (~466k of 1.03M), not 73%. Recovery = (rank-1 PSMs at 1% FDR) / that
ceiling, per true-primary score:

| Set | xcorr | cosine | xcorr_pred | xcorr_pred_n |
|---|---|---|---|---|
| ITMS2 (5) | 33.4% | 22.0% | 54.3% | 54.0% |
| OTMS2 (5) | 74.9% | 63.6% | 77.2% | 79.7% |
| phospho (5) | 72.5% | 83.7% | 92.8% | 93.4% |
| all 15, single score | 53.0% | 45.1% | 67.5% | 68.2% |
| all 15, mokapot (Phase 3g) | 80.2% | 94.1% | 86.6% | 87.8% |

Readings: (1) high-res and phospho 1% FDR results largely reflect TMP (74-94% of the
implied correct population passes); ion trap does not -- xcorr recovers a third of its
ceiling, and xcorr_pred's +79% ITMS2 gain over xcorr comes mostly from separation, not
picking (its TMP is only ~1.8 points higher, ~24k more correct picks, but it accepts 63k
more PSMs -- the same correct picks scoring further clear of the null). (2) The cosine's
gap between ceiling and single-score yield is the largest, and mokapot closes it to 94.1%
of ceiling -- the best of any score -- so TMP predicts the post-re-ranking outcome far
better than raw single-score 1% FDR counts do, and `2*TMP-1` minus the single-score yield
is a direct measure of what a calibrator (mokapot, or the planned cosine e-value) has
left to harvest. Caveats: the estimator assumes false rank-1 hits split evenly between
targets and decoys (blurred by homology and composite spectra), and mokapot re-picks
among all 5 candidates so it can in principle slightly exceed the rank-1 ceiling.
(Scripts and outputs: `/mnt/c/Work/data/inten_eval/tmp15_20260909/`.)

**Phase 3j (2026-09-10): offline sweep of length/matched-peak-aware cosine variants.**
Design goal (discussion 2026-09-10): stop 1-2 high-intensity peak coincidences from
scoring high -- the cosine's failure mode is positive-orthant baseline + predicted-peak
concentration + few dimensions on short peptides. Principle adopted: candidate-intrinsic
covariates (length, ions_total n, prediction concentration) may condition the NULL;
matched-peak count m is evidence and may only enter the SCORE. Variants, computed from
the baseline outputs' (intensity_score, ions_matched m, ions_total n) -- m is the SP
ladder count, a proxy for the cosine's own matched-peak count:
B (score-side): shrinkage `cos * m/(m+m0)`, m0 in {1,2,4,8}; hard gates m>=3, m>=4.
A (null-side): `z_n` = per-file decoy-calibrated z over n (Phase 3h binning);
`fisher` = `atanh(cos)*sqrt(n-3)`, fully analytic, zero fitted parameters.
Combo: z_n of the m0=4-shrunk cosine. Evaluated as rescoring columns (xcorr's deduped
rank-1 picks, ranked by the column), rank-1 PSMs at 1% FDR (script `ab_sweep.py`):

| Set | cosine | shr m0=1 | shr m0=2 | shr m0=4 | shr m0=8 | gate>=3 | fisher | z_n | z_n(shr4) |
|---|---|---|---|---|---|---|---|---|---|
| ITMS2 (5) | 137,582 | 159,465 | 174,223 | **187,632** | 185,210 | 137,582 | 165,508 | **194,317** | 187,047 |
| OTMS2 (5) | 111,471 | 120,992 | 124,378 | 127,466 | 128,812 | 111,471 | 128,797 | 130,603 | **132,358** |
| phospho (5) | 77,933 | 79,752 | 80,415 | 80,855 | 80,953 | 78,017 | 79,761 | 79,481 | **81,357** |
| all 15 | 326,986 | 360,209 | 379,016 | 395,953 | 394,975 | 327,070 | 374,066 | **404,401** | 400,762 |

(z_n reproduces Phase 3h within 0.3%; the cosine reference row equals Phase 3f (a)
exactly under the dedup convention.) Findings:

1. **Plain m-shrinkage at m0=4 gains +21.1% (395,953) with zero calibration** -- ~89% of
   empirical z_n's +23.7%, no decoy fitting, no per-run tables, trivially cheap at choose
   time and RTS-safe. It also beats every previously known rescoring column: the Phase 3f
   champion xcorr_pred_n totals 355,157 (a); shr m0=4 exceeds it by +11.5%. m0=4 is the
   optimum on ITMS2, m0=8 marginally better on OTMS2/phospho (flat 4->8).
2. The analytic `fisher` form, with NO fitted parameters, gains +14.4% -- the n-dependence
   of the null is substantially analytic, supporting the plan of an analytic shape plus a
   small per-run scale rather than shipped/binned tables.
3. z_n remains the single best column overall (+23.7%); the z_n(shr4) combo wins OTMS2 and
   phospho but loses ITMS2 to plain z_n -- shrinkage and n-conditioning overlap (m
   correlates with n), so B+A stacks only partially.
4. Hard gates (m>=3, m>=4) are useless as rescoring columns (ranking of passing rows
   unchanged) -- the shrinkage form, not a cutoff, is what matters.
5. TMP is FLAT across all variants (all 15: 74.12 -> 74.21 at best): among xcorr's top-5
   the cosine's picks barely change -- ALL of the +21-24% FDR gain is cross-spectrum null
   placement (separation), not picking. This is the ceiling-recovery story of Phase 3i in
   action, and it means the offline sweep likely UNDERSTATES the true-primary gain, where
   the chooser confronts short-decoy candidates the xcorr shortlist filtered out; the
   chooser-side test needs the score in `CometIntensityStore` (choose-time, not
   post-analysis).

Design implication: B (shrinkage, one parameter m0~4, using the cosine's own matched-peak
count instead of the SP proxy) as the always-on score-side guard; A as the calibration
layer, preferring the effective-dimension form d_eff = (sum p)^2 / sum p^2 of the
predicted vector (precomputable per variant at .inten build time; captures concentration,
which n misses) with an analytic shape + per-run scale, per finding 2. Next steps:
(i) compute d_eff offline from the .inten/.cps store and test z_{d_eff} vs z_n on these
outputs; (ii) implement cos*m/(m+m0) in `CometIntensityStore` as a primary-score variant
and measure the true-primary (chooser) gain the offline sweep cannot see.

**Phase 3k (2026-09-10): shrunk cosine implemented in Comet; chooser verdict; d_eff
retired.** Implementation: `CometIntensityStore::Score()` gained an `iMatched` out-param
and `Decode()` a `dPredSum` field; new txt columns `intensity_score_m` and `inten_deff`
(after `xcorr_pred_n`), new param `intensity_score_m0` (default 4, <= 0 disables), and
**`primary_score = 7`** selects the shrunk cosine as the chooser. T39/T41 extended
(eight intensity columns; primary 7 in the end-to-end loop; out-of-range probe now 8);
61/61 fast suite; a 118k-row real-file regression shows every pre-existing column
byte-identical. Config check that preceded it: the `.inten` stores carry
`MinRelativeIntensity 0.01` / `MaxPeaks 32` (~20-25 peaks/record) -- full distributions,
so short-peptide thinness is intrinsic, not a store-threshold artifact (the 32-peak cap
only truncates long peptides).

Two design questions settled empirically along the way (baselines re-run as `*_p0n.txt`
with the new columns; all numbers rank-1 PSMs @1% FDR, dedup convention):

1. **The shrinkage input m must be the FULL-LADDER matched count, not the cosine's own
   matched-predicted-peak count**: as a rescoring column, cos*m/(m+4) with the cosine's
   own m (<= 32 stored peaks) totals 361,494 vs 395,953 for the SP-ladder count -- and as
   a chooser the difference is dramatic (below). Implementation counts observed-nonzero
   slots over the cosine's own ladder (z <= 2), reproducing the SP semantics at choose
   time; note `iNumMatchedFragmentIons` at the call site is the FI posting-hit count
   (fragment-index mass window), NOT this quantity. Offline check: the ladder-m column
   totals 394,426 =~ the Phase 3j SP-proxy 395,953, validating the equivalence.
2. **d_eff (participation ratio) loses to n as the calibration covariate**: z_{d_eff}
   140,048 on ITMS2 vs z_n 194,317 (=~ tie on the other sets; z_{d_eff}(ism) 366,302 and
   fisher_{d_eff} 365,343 both < z_n 404,401). The d_eff hypothesis is retired; the
   calibration layer should condition on n (free at choose time, no store change).

**Chooser verdict** (true primary, ranked by itself; `*_p7.txt` = ladder-m,
`*_p7predm.txt` = the rejected predicted-peaks-m variant):

| Set | xcorr | cosine | xcorr_pred | xcorr_pred_n | shrunk cosine (pred-m) | shrunk cosine (ladder-m) |
|---|---|---|---|---|---|---|
| ITMS2 (5) | 80,876 | 56,299 | **144,572** | 143,395 | 79,433 | 139,159 |
| OTMS2 (5) | 106,606 | 92,471 | 111,283 | 114,940 | 126,212 | **125,311** |
| phospho (5) | 59,467 | 69,432 | 76,697 | 77,283 | **79,848** | 79,345 |
| all 15 | 246,949 | 218,202 | 332,552 | 335,618 | 285,493 | **343,815** |
| all-15 chooser TMP | 72.61% | -- | 73.89% | 73.86% | 72.10% | **73.92%** |

The ladder-m shrunk cosine is the **best true primary measured to date** (+2.4% over
xcorr_pred_n, +39% over raw xcorr) and the best on high-res HeLa (+9.0%) and phospho
(+2.7%); on ion trap it repairs the raw cosine's collapse (56,299 -> 139,159) to within
3.7% of xcorr_pred but does not take the lead -- the weighted-xcorr family keeps the
low-res crown. The Phase 3f asymmetry persists: rescoring xcorr's picks by the shrunk
cosine (394,426; z_n over it 400,293) still beats letting it choose (343,815), since a
true primary maximizes decoys over their candidates too. Conclusions: `primary_score = 7`
is the strongest chooser for high-res/phospho work and the sane default where a single
primary must serve (RTS); the ion-trap chooser and the calibrated-score work (cosine
e-value over z_n) remain with the weighted-xcorr family and Phase 3h's plan. Next:
mokapot over the p7 pins (needs `intensity_score_m` as a pin feature -- added in Phase 3l) to test whether the shrunk-cosine primary lifts the Phase 3g ceiling-recovery
further.

**Phase 3l (2026-09-10): mokapot over the shrunk-cosine (p7) primary -- new best on
every set.** `IntensityScoreM` added as a pin feature (`CometWritePercolator.cpp`; suite
still 61/61), the 15 p7 searches re-run with `output_percolatorfile = 1`, and the Phase
3g protocol applied (driver rewritten as `tmp15_20260909/mokapot_p7.py` -- the original
scratchpad driver is gone; note this mokapot build writes `{root}.targets.psms.tsv` with
a `mokapot_qvalue` column, not the names Phase 3g's text implied): features =
IntensityScoreM + lnrSp/Sp/IonFrac/Mass/PepLen/Charge*/enzN/enzC/enzInt/lnNumSP/dM/absdM,
mean of seeds 1-3 (spreads 8-63 PSMs), rank-1 PSMs at 1% mokapot q:

| Set | xcorr | cosine | xcorr_pred | xcorr_pred_n | shrunk cosine (p7) |
|---|---|---|---|---|---|
| ITMS2 (5) | 167,297 | 233,233 | 209,789 | 213,696 | **233,278** |
| OTMS2 (5) | 131,208 | 139,414 | 136,151 | 137,104 | **140,833** (+1.0%) |
| phospho (5) | 75,479 | 82,926 | 80,915 | 81,427 | **83,246** (+0.4%) |
| all 15 | 373,984 | 455,573 | 426,855 | 432,227 | **457,357** (+0.39% vs cosine) |

Readings: (1) after mokapot the raw-vs-shrunk cosine gap nearly closes (ITMS2 +45 is a
tie) -- the SVM already synthesizes most of the m-correction from Sp/lnrSp/IonFrac, as
step 3's framing predicted -- but the shrunk primary still wins all three sets, the
residual coming from better search-time retention (the 5 pin rows per spectrum are
chosen by the better chooser). (2) Ceiling recovery (Phase 3i estimator, p7's own
chooser TMPs): ITMS2 88.7%, OTMS2 95.9%, phospho 99.0%, all-15 92.6% -- on phospho
mokapot has essentially exhausted the rank-1 population's TMP-implied information.
(3) Practical verdict for the score design: `primary_score = 7` + mokapot is the
strongest full pipeline measured (+22.3% over xcorr's mokapot, +5.8% over
xcorr_pred_n's); as a SINGLE score (no re-ranking, the RTS regime) it is also the best
chooser overall (Phase 3k, 343,815). Remaining upside per the ceiling analysis is
concentrated on ion trap (88.7% recovery), consistent with Phase 3h's per-run z_n /
cosine-e-value plan being the next lever there.

**m0 confirmation sweep, chooser role (2026-09-10)** -- Phase 3j's m0 choice rested on
the rescoring arrangement, where 4 -> 8 was nearly flat; as a TRUE PRIMARY it is not
(true-primary rank-1 PSMs @1% FDR, `*_p7m2.txt` / `*_p7m8.txt`):

| Set | m0=2 | m0=4 | m0=5 | m0=8 |
|---|---|---|---|---|
| ITMS2 (5) | 126,122 | **139,159** | 139,151 | 126,001 |
| OTMS2 (5) | 120,730 | 125,311 | 126,275 | **127,572** |
| phospho (5) | 77,954 | 79,345 | 79,636 | **80,017** |
| all 15 | 324,806 | 343,815 | **345,062** | 333,590 |

The chooser is non-monotonic in m0 on ion trap with a plateau at 4-5 (m0=2 and m0=8 both
lose ~9.5% there -- too little shrinkage re-admits short-decoy picks, too much lets long
peptides win on breadth alone at low resolution), while high-res and phospho rise gently
toward 8. **m0 = 5 is the all-15 optimum** (+0.36% over 4: it holds the ion-trap peak,
139,151 =~ 139,159, while capturing part of the high-res/phospho preference for larger
m0); a fully per-instrument m0 would add only a further +0.5%. Chooser TMPs stay flat
across m0 (69.8-70.0 / 84.7-84.8 / 76.0-76.1), i.e. m0 moves the null placement, not the
picking -- consistent with every prior TMP observation. **m0 = 5 was adopted as the
default (user decision 2026-09-10; Phase 3m below has the re-measured numbers).**

**Phase 3m (2026-09-10): m0 = 5 adopted; all headline numbers re-measured.** Default
changed in `core/Params.h` (`dIntensityScoreM0 = 5.0`); the 15 p7 searches and the
45-fit mokapot protocol re-run at the new default. Build-hygiene gotcha that cost one
round: the Makefile does not track header dependencies, so `make -j12` after the
header-only default change rebuilt nothing and the first "m0=5" pins silently carried
m0=4 values (caught because the mokapot set means were digit-identical to Phase 3l's;
no test asserts a default's value). **A header edit requires `make cclean && make`**;
verified by the pin value itself before re-running (ism 0.0238 = cos*1/6 for an m=1
row). Final numbers, m0 = 4 vs m0 = 5 (rank-1 PSMs @1% FDR; mokapot = mean of seeds
1-3, spreads 5-63):

| Arrangement | m0 = 4 | m0 = 5 | delta |
|---|---|---|---|
| chooser (true primary), all 15 | 343,815 | **345,062** | +0.36% |
| -- ITMS2 / OTMS2 / phospho | 139,159 / 125,311 / 79,345 | 139,151 / 126,275 / 79,636 | |
| rescoring column on xcorr picks, all 15 | 394,426 | **396,545** | +0.54% |
| mokapot (p7 pins, 3g protocol), all 15 | **457,357** | 456,865 | -0.11% |
| -- ITMS2 / OTMS2 / phospho | 233,278 / 140,833 / 83,246 | 232,631 / 140,978 / 83,256 | |

The adoption trades a real single-score gain (+0.36% chooser, +0.54% rescoring -- the
regimes where the default binds, RTS included) for a marginal mokapot dip (-0.11%,
entirely ITMS2's -647; OTMS2/phospho tick up). Ceiling recovery is unchanged within
rounding (ITMS2 88.4%, OTMS2 96.0%, phospho 99.0%, all-15 92.5%). Verdict: m0 = 5
stands as the default; mokapot users re-rank anyway and the -0.11% there is within a
seed spread of two files. Artifacts: m0=4 p7 outputs/pins archived as `*_p7m4.*` with
their mokapot fits in `mokapot_p7_m04/`; current-default outputs are `*_p7.*` +
`mokapot_p7/`; the m0 sweep chooser outputs remain `*_p7m2/5/8.txt`.

**Phase 3n (2026-09-11): does mokapot's RE-PICKING earn its keep? (N-1-only vs full
re-ranking.)** Question (user): how often does mokapot's per-unit winner displace the
search's rank-1, and what is re-picking worth vs feeding mokapot only each unit's N=1
PSM (dedup per (scan, charge); rank parsed from the pin SpecId's trailing field)?
xcorr pins generated (`*_p0pin.pin`, Xcorr kept per the 3g protocol); N-1-only fits =
3-seed means (`mokapot_r1_{p7,p0pin}/`), xcorr full re-rank = seed 1 (reproduces Phase
3g's 3-seed means to 0.02%: 373,920 vs 373,984). Displacement rate = reported target
picks whose SpecId rank != 1 (every displaced row is a different peptide):

| | ITMS2 | OTMS2 | phospho | all 15 |
|---|---|---|---|---|
| xcorr displacement | 34.4% | 7.7% | 19.8% | 25.9% |
| shrunk-cosine displacement | 30.6% | 6.1% | 20.4% | 23.4% |
| xcorr + mokapot, N-1 only | **175,698** | **131,834** | **76,695** | **384,226** |
| xcorr + mokapot, full re-rank | 167,245 | 131,210 | 75,465 | 373,920 |
| shrunk cosine + mokapot, N-1 only | 230,810 | **142,364** | **83,563** | 456,737 |
| shrunk cosine + mokapot, full re-rank | **232,631** | 140,978 | 83,256 | **456,865** |

Finding: despite displacing a quarter of all picks, re-picking is NET NEGATIVE for
xcorr (-10,306 all-15, worse on every set: N-1-only 384,226 beats full re-ranking's
373,920 by +2.8%) and a wash for the shrunk cosine (+128 all-15; re-picking helps only
ITMS2, +1,821). The mechanism is the Phase 3f true-primary asymmetry in a new guise:
re-picking maximizes the learned score over 5 candidates for DECOY spectra too, lifting
the decoy null by more than the extra correct targets it recovers -- and the better the
search's own chooser, the less there is to recover (cosine's N-1 vs re-rank gap is 80x
smaller than xcorr's displacement churn would suggest). Practical implications: (1)
mokapot's value here is ~all calibration, not candidate selection -- consistent with
TMP's flatness across every variant; (2) with the shrunk-cosine primary, exporting
num_output_lines = 1 pins would give the same mokapot result at a fifth of the pin
size; (3) the xcorr+mokapot rows in Phase 3g/3l slightly UNDERSTATE what xcorr's picks
support (384,226 is the fairer "xcorr pipeline" number), which narrows the
shrunk-cosine pipeline's margin to +18.9% -- still decisive, and the shrunk cosine
remains ahead in every arrangement.

**Phase 3o (2026-09-11): all-PSM FDR (no per-spectrum competition) on the shrunk-cosine
pins -- multiple identifications per spectrum.** Each PSM row given a unique ScanNr so
mokapot never collapses a spectrum's 5 candidates (`mokapot_all_p7/`; 3-seed means),
q-values over ALL PSMs. Totals at 1%: ITMS2 220,521 (-5.2% vs re-rank -- the 4 extra
rows/spectrum dilute separation at low-res), OTMS2 142,794 (+1.3%), phospho 236,708
(+184%). The phospho blow-up is NOT co-isolation: 72.0% of its passing spectra have >= 2
passing PSMs and 97.6% of those are phospho-site POSITIONAL ISOMERS of the same peptide
(e.g. 21k spectra pass with all 5 site placements) -- localization ambiguity surfacing
as extra "PSMs" (AScorePro's territory, and exactly the masked-vs-unmasked site-shift
population of docs/20260826_carafe.md 6.5.1), not multiple precursors. The candidate
co-isolation signal is the DISTINCT-peptide multi-pass spectra: 2,896 / 2,275 / 1,414
(1.3-2.1% of identified spectra per set, nearly all exactly 2 peptides) -- plausible
near-isobaric chimera rates given that all candidates share the precursor within +/-20
ppm (true wide-window chimeras never enter the candidate list). Caveats: subrank TDA is
methodologically shaky (target subranks share fragments with the true peptide, decoy
subranks don't, so the decoy count underestimates subrank false targets -- the
established rank-1-only FDR rule stands for reported numbers); a peptide-parsing gotcha
worth remembering: mod masses in the Peptide column contain dots, so strip [] groups
BEFORE trimming flank residues.

**Phase 3p (2026-10-28): cosine e-value, first implementation (option 1: per-spectrum
histogram + synthetic decoys). IMPLEMENTED, NOT YET EVALUATED ON REAL DATA.** Decision (user,
2026-10-28): reuse the xcorr e-value's machinery on `intensity_score_m` -- a per-spectrum
histogram of the shrunk cosine, log-linear cumulative tail fit (`LinearRegression()` as is),
`e = 10^(slope*score + intercept)` -- and, because an FI_DB search scores only ~100 prescreened
candidates per spectrum, top the histogram up with precomputed synthetic decoys. What the decoy
is (flat predicted pattern vs Carafe-predicted peptides of differing precursor mass) and how many
(3000 vs other) are explicit analysis variables, so both are parameterized/isolated:
- Param `intensity_evalue_decoys` (default 0 = off; max `EXPECT_DECOY_SIZE` = 3000): the histogram
  size, i.e. real scored candidates topped up to this count with decoys (the xcorr e-value's
  rule). Needs `predicted_intensity_file` + an indexed search (refused otherwise).
- `Query::iIntenHistogram` / `uiIntenHistogramCount`, filled in `XcorrScoreI()` with each
  candidate's `intensity_score_m` (bin = score * `INTEN_HISTO_SCALE` = 100, so 0.01-wide bins,
  max bin 100 < `HISTO_SIZE`); candidates without a record are not counted.
- `CometPostAnalysis::CalculateIntensityEValue()` (called at the end of `CalculateEValue()`, so the
  batch and RTS paths both get it): `AddIntensityDecoys()` + `LinearRegression()` + a new
  `Results::dIntensityExpect` for every stored target and decoy hit. The xcorr `expect` is untouched.
- Decoys = the same 3000 `decoyIons[]` peptides as the xcorr e-value, each given a FLAT pattern:
  sqrt-relative intensity 1.0 on every z1 b/y ion, 0 on z2 ions (z2 slots still count in |o| and
  the matched count for 3+ spectra, as `CometIntensityStore::Score()` counts unpredicted ladder
  slots). Scored with the same inverted-index scatter as `GenerateXcorrDecoys()`: dot, |o|^2 and the
  matched count m only involve NONZERO observed slots, so one scan of the spectrum's nonzero bins
  gives all three for every decoy (cos = dot/sqrt(|p|^2|o|^2), shrunk by m/(m+m0) exactly like the
  real candidate). A Carafe-predicted decoy set slots in by replacing `fWeight` per ion and the
  per-decoy |p|^2 in `InitIntensityDecoys()`; the scoring loop does not change.
- Output: txt column `intensity_evalue` right after `inten_deff`, present only when the param is > 0
  (default output byte-identical). Not yet in pepXML / pin / mzIdentML / RTS `ScoreWrapper`.
- Test T43 (`t43_intensity_evalue`): off = unchanged header; on = new column after `inten_deff`,
  value in (0, 999], every other column identical, refusal without an intensity file, out-of-range
  warns and turns off. Fast suite 62/62. This checks plumbing only -- there is no first-principles
  oracle for the decoy histogram yet.
Known limitations to examine in the analysis: (1) the decoy count is 3000 minus the real candidates,
so the real (prescreened, high-scoring) candidates are a small contaminating minority of the null;
(2) the flat pattern's |p| and z2 handling do not match Carafe predictions, so the null's
n-dependence (Phase 3h) is only as good as the decoys' ladder-length distribution -- decoys are
precursor-mass independent, unlike a candidate's ladder; (3) the shrunk cosine is bounded in
[0,1) and may not have an exponential tail, so the `LinearRegression()` windowing heuristics
(tuned for xcorr bins) may need a cosine-specific fit; (4) cost: one scan of the spectrum's
nonzero bins plus ~480K-entry-table lookups per spectrum, comparable to the xcorr decoys.
Evaluation plan (blocked, see below): rescoring column and true-primary on the 15-file sets by
-log10(intensity_evalue) vs z_n's +25.7% (Phase 3h) and mokapot; then sweep N and decoy type.
BLOCKER: the benchmark artifacts the Phase 3f-3o runs used (the OxMet / phospho-large `.idx` and
`.carafe_inten` files under `/mnt/c/Work/Comet-master/20260420-human-phosho/carafe_*_2026090*`)
are no longer on this machine (that directory and the `Comet-master` checkout are gone), so no
real-data run could be done in this session; they must be rebuilt or restored.

**Phase 3q (2026-10-29 .. 2026-11-05): the TMTpro deficit -- diagnosis and the scan-window fix.**
Evaluation on the manuscript datasets (`/mnt/c/Work/data/inten_eval/20261028_paper/`, `eval_paper.py`;
rank-1 PSMs @1% FDR, mokapot 3-seed means) reproduced the 15-file HeLa numbers exactly after the
OxMet artifacts were rebuilt (`20261029_hela/`) and added TMTpro (A2/A4, CID-TMT model, Lumos/35)
and the three QE2 phospho runs:

| Dataset | xcorr | shrunk cosine | TMP x/c | xcorr +mok N-1 / re-rank | shr cos +mok N-1 / re-rank |
|---|---|---|---|---|---|
| Ion-trap HeLa (5) | 80,976 | 139,141 (+71.8%) | 68.35 / 69.96 | 175,698 / 167,266 | 230,810 (+31.4%) / 232,631 (+39.1%) |
| High-res HeLa (5) | 106,624 | 126,275 (+18.4%) | 83.73 / 84.79 | 131,834 / 131,212 | 142,364 (+8.0%) / 140,978 (+7.4%) |
| TMTpro (2) | 14,597 | 10,980 (-24.8%) | 66.11 / 64.61 | 18,222 / 17,910 | 17,872 (-1.9%) / 17,800 (-0.6%) |
| Phospho (2) | 35,946 | 42,158 (+17.3%) | 80.52 / 82.11 | 40,736 / 40,068 | 45,221 (+11.0%) / 44,956 (+12.2%) |
| Phospho (3) | 42,682 | 57,723 (+35.2%) | 77.45 / 77.98 | 56,258 / 55,342 | 60,771 (+8.0%) / 61,052 (+10.3%) |

TMTpro is the one dataset where the shrunk cosine loses as a single score. What was established:
1. **Fixed scan range (400-1600 m/z on the TMT ion-trap scans).** Predicted ions outside it can
   never be observed but stay in |p|: 7% of the confident PSMs' singly charged ladder lies below
   400 and 23% above 1600 (heavy TMT peptides). Fixed knobs `intensity_score_min_mz` /
   `_max_mz` (floor 400: -24.8% -> -18.3%; window 400-1600: -15.2%; mokapot pipelines flip to
   +3.4% / +5.3%). The production form, `intensity_score_scan_window = 1`, takes each
   spectrum's own acquisition range (`Query::_spectrumInfoInternal.dScanWindowLow/High`, from
   MSToolkit's scan window -- mzXML `startMz`/`endMz` now preferred over the observed extremes
   `lowMz`/`highMz` in `saxmzxmlhandler.cpp`, mzML scan-window limits; observed extremes as the
   fallback for formats without a range and on the RTS path) and drops out-of-window slots from
   dot, |o|, |p| and m (`CometIntensityStore::ScanWindowBins()`, shared with the Phase 3p decoy
   table, which recounts |p| per spectrum under the window). Also fixed on the way: MSToolkit
   `Spectrum` never initialized/copied `scanWinLower/Upper`, so copies carried garbage. Results:
   identical to the fixed 400-1600 window on TMT (12,383, -15.2%); neutral where scan ranges are
   wide (ITMS2 20240508 -0.3%, OTMS2 Hela_01 +1 PSM, MM2_R1 +1 PSM). Default still 0 -- flip
   after the remaining sets are re-run. T44 pins both forms against an exact oracle.
2. **4+/5+ spectra are scored with the 3+ record** (the paper predicted charges 2 and 3 only).
   Within the 4+ class the cosine finds 1 PSM vs xcorr's 519 even as a rescoring column on
   xcorr's own picks, and the fit on confident 4+ targets drops to 0.62 (top-5 predicted ions
   matched 3/5 vs 5/5 at 2+/3+). TMT has 7% 4+ spectra (HeLa 3%, Phospho (3) 31%). Charge-4
   predictions, merged into the per-charge file (`tmt_z4/`, `carafe.py inten-merge`, 19.5M records),
   repair it: A2 4+ class 1 -> 466 (xcorr 519, e-value 557), 4+ TMP 58.7 -> 63.8, fit on confident 4+
   targets 0.617 -> 0.861 (5+ 0.405 -> 0.705 with the 4+ record), 2+/3+ unchanged; A2 total 5,937 ->
   6,404 (-8.2% vs xcorr). Predict charges 2-4 by default. Found on
   the way: this branch's `idx_to_carafe.py` writes the N-terminal TMT mod as `TMTpro@N-term`,
   which alphabase rejects (`KeyError`); the model vocabulary wants `TMTpro@Any N-term` (the
   paper repo's tools write that). Not yet fixed in the tool.
3. **Ruled out:** prediction quality at 2+/3+ (the CID-TMT model fits confident TMT PSMs as well
   as the generic model fits HeLa: cosine 0.968/0.893 vs 0.963/0.844, spectral angle 0.88/0.79
   vs 0.87/0.82, top-5 predicted ions 5/5; proline effect predicted -- `tmt_model_check/`);
   the model choice (the generic model is unusable on TMT: 0 PSMs, documented in
   `ai_pred.py`); `isotope_error`; HCD-vs-CID / resolution per se; single huge un-predicted
   peaks (precursor -NH3/-H2O/-64 and TMTc complement ions dominate half the TMT 2+ spectra but
   high-cosine decoys are diffuse multi-slot matches, as on HeLa).
4. **What remains at 2+/3+ (-20% single score, +1-2% after mokapot) is a score-form effect.**
   Binned by matched fragments m, the shrunk cosine's target median is flat (~0.75-0.80) and its
   decoy maximum flat (~0.60-0.64) on every dataset -- more evidence buys it nothing -- while
   xcorr's target median climbs with m and on TMT CID (35% of TIC in b/y, long ladders, z3
   fragments) reaches 4.0 at m >= 45 against a flat decoy 1.3 (AUC 0.98-0.999); on HeLa it only
   reaches 2.5 (AUC 0.91-0.97). On TMT 3+ the cosine's tails also overlap more: decoy p95 ~0.71
   vs 0.67 on HeLa, target p10 ~0.70 vs 0.73, so 12-15% of true 3+ PSMs sit below the decoy p95
   (HeLa 4%). The z2 channel is load-bearing on TMT (z1-only predictions zero the 3+ class).
   Implication: an evidence-aware form (m beyond the saturating m/(m+5), or a hybrid with xcorr)
   rather than a better TMT model. Scripts: `sep_vs_m.py`, `tails.py`, `decoystat.py`.

**Phase 3r (2026-11-05): the hybrid chooser, `primary_score = 8` = xcorr + k * intensity_score_m
(`intensity_hybrid_weight`, default 2).** The offline screen of evidence-aware variants
(`screen_variants.py`, rescoring columns on xcorr's rank-1 picks, @1% FDR) showed the TMT deficit is a
CHOOSER effect: as a column on xcorr's picks the shrunk cosine is +24.3% over xcorr on TMT A2 (windowed)
and xcorr + 2*cos is +31.8% -- the same magnitude as on the HCD sets -- while as the chooser it is -15%.
So the hybrid keeps xcorr's picking (TMP) and adds the cosine's cross-spectrum calibration. As a true
primary (chooser), single run each, scan window on:

| run | xcorr | shrunk cosine | hybrid k=2 |
|---|---|---|---|
| TMT A2 | 6,973 (TMP 65.40) | 5,937 (-14.9%, 64.39) | **8,750 (+25.5%, 65.58)** |
| ITMS2 20240508 | 9,979 (65.93) | 20,789 (+108%, 67.66) | **26,408 (+165%, 68.99)** |
| OTMS2 Hela_01 | 22,671 (83.13) | 26,853 (+18.4%, 84.22) | **27,194 (+20.0%, 84.08)** |

Weight sweep (k = 1, 4) and the full 17-run / mokapot evaluation (`hybrid/run_all.sh`, outputs
`<ds>_hyb/`) follow. T41's loop covers primary 8 (identical PSM/columns on the fixture; the
out-of-range probe moved to 9).

**Phase 3s (2026-11-15/16): a second predictor (Prosit-TMT via Koina), the charge-3 fragment
channel, and the TMTpro post-mortem.** Question: is the TMTpro deficit a property of the Carafe
CID-TMT model, or of the fragment charges the predictions cover (Carafe/peptdeep predict z1/z2 only;
TMTpro CID of 3+/4+ precursors yields mostly multiply charged fragments)? Both were testable with
Prosit-TMT (Gabriel et al. 2022; Koina model `Prosit_2020_intensity_TMT`: HCD/CID, FTMS/ITMS, TMT/
TMTpro/iTRAQ labels, y/b ions at charges 1-3, <= 30 aa, N-terminal label required).

Tooling. `tools/koina_predict.py` replaces the Carafe inference stage (s4) for any Koina intensity
model (originally Prosit's fixed 174-slot layout; annotation-driven since addendum 2 below): it reads
the same `idx_to_carafe.py` peptide TSV, rewrites alphabase mods to UNIMOD bracket
notation (`[UNIMOD:2016]-PEPTIDEK[UNIMOD:2016]`, C[UNIMOD:4], M[UNIMOD:35], ...), sends 1000-row
sync requests from a thread pool (8 workers: 4-7k rows/s against the public server; each request
with its own retries -- koinapy's semi-async fan-out fails a whole 50k-row chunk on one bad row), and
writes the chunk layout `carafe.py cps` consumes (`chunks/`, `chunk_preds/<chunk>_ms2_df.tsv` +
`_ms2_pred.tsv`, `.done`). Rows the model cannot encode (selenocysteine U -- 578 of 11.06M rows --
or over `--max-length`) become zero records. Ladder mapping validated against the Carafe CID-TMT
predictions for 200 peptides: cosine 0.854 as mapped vs 0.426 mirrored, and a +/-1 row shift drops
the b/y correlations from 0.87/0.60 to <= 0.50/0.44, so orientation and alignment are right. With
`--z3` it also writes `b_z3`/`y_z3`; `carafe.py cps --channels 12` writes a v3 store (the v2 eight
channels + `b_z3, y_z3, b_modloss_z3, y_modloss_z3`; `CpsReader.read_row12()`), `carafe.py inten`
emits channel codes 8-11 (`CHANNEL_NAMES`), and `CometIntensityStore` (NUM_CH 12) scores the z3
ladder for spectra with usiMaxFragCharge >= 3 -- i.e. only 4+/5+ precursors under
max_fragment_charge = 3. Files declaring only codes 0-7 are unaffected (T38-T44 pass); there is no
dedicated z3 unit test yet (T40's oracle covers z1/z2).

Search space. Prosit-TMT's 30-aa cap was met by rebuilding the TMT index at peptide_length_range 7-30
(`/mnt/c/Work/data/inten_eval/20261115_prosit_tmt/`: 11,059,730 peptide-charge rows, 85% of the
7-50 set), so every variant has a record from both predictors. Carafe CID-TMT inference was re-run
on that set (the store is keyed to its export). Both intensity files bind 100% of the 5,529,865
index variants. Searches: A2/A4, window 400-1600, p0/p7, outputs `20261028_paper/tmt30_*`.

| 7-30 aa index, A2 / A4 | xcorr | e-value | shrunk cosine (primary) | TMP p0 -> p7 | fit: conf-target / decoy cosine | fit by charge 2+ / 3+ / 4+ |
|---|---|---|---|---|---|---|
| Carafe CID-TMT, z1/z2 | 6,780 / 7,368 | 7,514 / 8,284 | 5,908 / 6,414 (-12.9%) | 65.0->64.1 / 66.6->65.5 | 0.932 / 0.527 | 0.981 / 0.914 / 0.650 |
| Prosit-TMT CID, z1/z2 | same | same | 4,768 / 5,029 (-30.8%) | 65.0->63.2 / 66.6->64.8 | 0.910 / 0.533 | 0.957 / 0.892 / 0.654 |
| Prosit-TMT CID, z1-3 | same | same | 4,858 / 5,105 (-29.6%) | 65.0->63.1 / 66.6->64.8 | 0.915 / 0.787 (p7 basis) | 0.958 / 0.895 / 0.637 |

Per charge class (q within class), A2 | A4: 2+ xcorr 2,764 | 3,205, Carafe 2,478 | 2,623, Prosit
1,917 | 1,943; 3+ xcorr 4,310 | 4,725, Carafe 3,858 | 4,278, Prosit 3,338 | 3,500 (z1-3: 3,353 |
3,478); 4+ xcorr 392 | 404, Carafe 27 | 1, Prosit 61 | 37 (z1-3: 11 | 51). Mokapot (3-seed means,
xcorr +mok 17,676 N-1 / 17,409 re-rank): Carafe 18,483 (+4.6%) / 18,555 (+6.6%); Prosit z1/z2
17,879 (+1.1%) / 17,473 (+0.4%); Prosit z1-3 17,871 (+1.1%) / 17,688 (+1.6%).

Findings. (1) Carafe CID-TMT is the better z1/z2 predictor for this data on every measure (fit at
every charge, PSMs as primary +26% over Prosit, mokapot +4.6% vs +1.1%); Prosit's loss is largest at
2+, where its uncalibrated CE input (acquisition NCE 34 was passed; MSBooster calibrates NCE per
dataset) is the likely cause -- not pursued, since Prosit's confident-target fit at 2+ is still 0.957.
(2) The 7-30 restriction barely moves Carafe's deficit (-15.2% -> -12.9%): peptide length was not
the problem. (3) The charge-3 channel is a wash: no effect at 3+ (z3 is not scored there), and at 4+
Prosit's z3 intensities LOWER the fit on true PSMs (0.711 -> 0.637) -- they do not match what is
observed -- so the 4+ class is not rescued (11 | 51 vs 61 | 37). The missing-fragment-charge
hypothesis of Phase 3q is falsified, at least with Prosit's predictions. (4) A second, independently
trained model reproducing the same pattern (equal fit on true PSMs, same chooser deficit) rules out a
Carafe-model artifact. (5) An earlier control, the installed generic peptdeep model on the TMT
peptides (`20261028_paper/tmt_generic/`), gave ~0 PSMs and TMP 54% (chance): `ai_pred.py` itself
documents that model as unusable for TMT (median spectral angle ~0.37), so that run says nothing
about model choice. (6) Spectral density per Da is identical between TMT A2 and ITMS2 (0.44 vs 0.47
peaks/Da), ruling out chance-match inflation as the TMT/HeLa difference.

Post-mortem of the TMTpro deficit (Phases 3q-3s together). Ruled out by direct test: prediction
quality (CID-TMT fit 0.907-0.932 on true PSMs, >= HeLa's 0.90), candidate pool (`isotope_error`),
peptide length, fragment binning (identical to ITMS2's), spectral density, fragment-charge coverage.
Established: ~40% of the single-score deficit is the fixed 400-1600 m/z scan range (Phase 3q, fixed by
the scan window); the rest is the Phase 3f chooser asymmetry -- as a rescoring column on xcorr's own
picks the shrunk cosine is +25% over xcorr on TMT A2 (8,480 vs 6,780; cosine_bg 3,555, xcorr_pred
6,931) and +224% on ITMS2 (32,681 vs 10,078), but letting it choose lifts decoys by more than it
recovers, which on HeLa is masked by xcorr's cross-spectrum miscalibration (e-value +67% over xcorr on
ITMS2, +12% on TMT) and on TMT is not. The one genuine separation failure is the 4+ class (126 vs 392
even on xcorr's picks; 7% of TMT spectra), which neither predictor's z1-z3 intensities fix. This is
the diagnosis Phase 3r's hybrid chooser already acts on.

The ranking-only arrangement ("xcorr chooses, shrunk cosine ranks": `primary_score = 0`, output
ranked by `intensity_score_m`; no new code, never retains a candidate xcorr would not), rank-1 PSMs
@1% FDR, no mokapot:

| Dataset | xcorr | e-value | shrunk cosine as primary | xcorr-chosen, cosine-ranked |
|---|---|---|---|---|
| Ion-trap HeLa (5) | 80,976 | 135,173 | 139,141 (+72%) | **188,332** (+133%; +39% vs E) |
| High-res HeLa (5) | 106,624 | 114,821 | 126,275 (+18%) | **127,802** (+20%; +11% vs E) |
| TMTpro (2) | 14,597 | 16,380 | 10,980 (-25%) | **16,558** (+13%; +1% vs E) |
| TMTpro (2) 7-30, Carafe, window | 14,148 | 15,798 | 12,322 (-13%) | **17,706** (+25%; +12% vs E) |
| Phospho (2) | 35,946 | 39,521 | 42,158 (+17%) | **43,856** (+22%; +11% vs E) |
| Phospho (3) | 42,682 | 53,383 | 57,723 (+35%) | **60,080** (+41%; +13% vs E) |

It beats the cosine-as-primary and the e-value on every dataset and turns TMT positive; it is the
pure-ranking form of Phase 3r's hybrid (whose k = 2 chooser reached +25.5% on TMT A2 as a true
primary). Decision pending: keep the v3 (12-channel) store format (backward compatible, harmless) or
drop it now that its motivating hypothesis failed; and whether the chooser/ranker split becomes the
recommended single-score configuration. Koina notes for future use: public server at
koina.wilhelmlab.org:443 (gRPC via koinapy 0.0.11 in `~/.koina/.venv`), max batch 1000, inputs are
processed in memory and not stored per the Koina paper, no published rate limit; self-hosting needs an
NVIDIA GPU (Docker + nvidia-container-toolkit). `Prosit_2020_intensity_CID` (unlabelled ion-trap
CID) and UniSpec (full HCD spectra, z <= 3, many ion types) are the other candidates worth a test.

**Phase 3s addendum (2026-11-16): Prosit vs Carafe on the HeLa sets (HCD).** The same model swap
on home ground for both predictors: `Prosit_2020_intensity_HCD` (ProteomeTools tryptic + non-tryptic
HCD on a Lumos, CE 20-35, C[UNIMOD:4]/M[UNIMOD:35], y/b z1-3, <= 30 aa; inputs
peptide_sequences / precursor_charges / collision_energies only, no fragmentation input) against
Carafe's installed generic model (ai_pred.py defaults, as the Oct 29 OxMet run). Both HeLa sets are
HCD at NCE 30 (ITMS2: Fusion Lumos, ion-trap readout; OTMS2: Exploris 480), so the CE input was known
rather than guessed. OxMet index rebuilt at 7-30 aa (`20261116_prosit_hela/`: 6,905,700
peptide-charge rows, 92% of the 7-35 set -- 8.2% of OxMet rows exceed 30 aa); Koina run 139 chunks
in 25 min (~4.6k rows/s), Carafe re-inferred on the same export; both intensity files bind 100% of
the 3,446,069 index variants; searches with the HeLa params (no window, as every HeLa row above),
outputs `20261028_paper/{itms2,otms2}_30_{carafe,prosit}/`.

| 7-30 index, 5 runs each | xcorr | e-value | shrunk cosine (primary) | xcorr-chosen, cosine-ranked | TMP p0 -> p7 | fit conf / decoy (2+ / 3+ / 4+) |
|---|---|---|---|---|---|---|
| Ion-trap HeLa, Carafe generic | 83,941 | 133,069 | **137,361 (+63.6%)** | 185,428 (+120.9%) | 68.32 -> 69.91 | 0.937 / 0.532 (0.966 / 0.869 / 0.609) |
| Ion-trap HeLa, Prosit HCD | same | same | 133,558 (+59.1%) | 184,872 (+120.2%) | 68.32 -> 69.73 | 0.941 / 0.554 (0.970 / 0.874 / 0.626) |
| High-res HeLa, Carafe generic | 105,710 | 113,668 | **125,421 (+18.6%)** | 126,933 (+20.1%) | 83.67 -> 84.72 | 0.911 / 0.371 (0.939 / 0.865 / 0.647) |
| High-res HeLa, Prosit HCD | same | same | 124,705 (+18.0%) | 126,482 (+19.6%) | 83.67 -> 84.67 | 0.909 / 0.390 (0.938 / 0.862 / 0.662) |

Per charge, cosine as primary (Carafe / Prosit): ITMS2 2+ 92,669 / 89,928, 3+ 45,076 / 43,747, 4+
897 / 720; OTMS2 2+ 83,038 / 82,776, 3+ 41,069 / 40,393, 4+ 2,869 / 2,902. Mokapot (3-seed means;
xcorr +mok ITMS2 173,571 N-1 / 165,028 re-rank, OTMS2 130,558 / 130,082): ITMS2 Carafe 228,035
(+31.4%) / 230,311 (+39.6%), Prosit 227,581 (+31.1%) / 229,682 (+39.2%); OTMS2 Carafe 141,168
(+8.1%) / 139,810 (+7.5%), Prosit 141,053 (+8.0%) / 139,775 (+7.5%).

Findings. (1) On HCD data the two predictors are near-equivalent: Prosit's fit on xcorr's confident
targets is as good as or marginally better than Carafe's at every charge, its decoy cosines are a
little higher (0.554 vs 0.532; 0.390 vs 0.371), so as a single score it ends up slightly behind (-2.8%
ITMS2, -0.6% OTMS2, spread over 2+ and 3+ alike; 4+ is noise), tied in the xcorr-chosen/cosine-ranked
arrangement (-0.3% / -0.4%), and indistinguishable after mokapot (within the seed spread). (2) Both
reproduce the 7-35 Carafe margins on the smaller index (ITMS2 +31.4% / +39.1%, OTMS2 +8.0% / +7.4%);
the 7-30 restriction costs the cosine nothing -- its lower single-score gain on ITMS2 (+63.6% vs
+71.8%) is xcorr itself gaining more from the smaller space (83,941 vs 80,976). (3) Together with
the TMT rows this says the TMT result (Prosit -26% vs Carafe CID-TMT) was the labelled-CID case
specifically -- the likeliest cause being Prosit's uncalibrated CE input there (acquisition NCE 34
passed uncalibrated; MSBooster calibrates NCE per dataset), since on HCD with a known CE Prosit
matches. (4) Prosit via Koina is therefore an adequate substitute for Carafe's generic model on HCD
data, with the operational caveats of Section Phase 3s (public server, <= 30 aa, 20 standard
residues, no neutral-loss channels). Phospho was NOT run: 45.2% of the phospho peptide-charge rows
(97.5M of 215.7M) exceed Prosit's 30-aa cap, the remaining ~118M rows would be ~7.5 h of continuous
public-server requests, the only phospho-capable Prosit models (Prosit-PTM 2025, a preprint) predict
no neutral-loss channels, and the HeLa result already answers the model-choice question for HCD.

**Phase 3s addendum 2 (2026-11-17/19): three more Koina predictors, the pipeline control, and
the FDR convention.** `tools/koina_predict.py` was rewritten to be ANNOTATION-DRIVEN: it asks every
model for `intensities` plus its annotation output and maps the plain b/y annotations ("b3+2" for
Prosit / ms2pip / AlphaPeptDeep, "y7^2" / "y7" for UniSpec and Altimeter) onto the ladder, ignoring
a ions, precursor, immonium, internal and neutral-loss entries; model inputs (collision energy,
instrument, fragmentation) are sent only when the model declares them. It reproduces the earlier
fixed-layout Prosit output bit for bit, and a 200-peptide check against Carafe's generic
predictions gives z1 b/y cosines of 1.000 (AlphaPeptDeep via Koina -- the same model as Carafe's
installed generic one), 0.973 (Altimeter), 0.939 (UniSpec), 0.802 (ms2pip) with the mirrored
orientation at 0.19-0.43, so every model's ladder lands the right way round.

Runs (7-30 aa indices; HeLa: ITMS2 x5 + OTMS2 x5, no window; TMT: A2/A4, window 400-1600; all
intensity files bind 100% of the index variants): `ms2pip_HCD2021` (gradient-boosted trees, b/y
**z1 only**, no CE input, HeLa), `AlphaPeptDeep_ms2_generic` (LUMOS / NCE 27 = ai_pred.py's
defaults, HeLa -- the pipeline control), `ms2pip_CID_TMT` (z1 only, TMT). UniSpec (LUMOS/30) and
`Altimeter_2024_intensities` (NCE 30) were run on a 50,000-row slice only, to confirm the converter:
both v2 stores read back (50,000 rows, no all-zero rows; z1 b/y nonzero in 88% / 100% of ladder slots,
z2 in 40% / 67%); neither accepts TMT labels (UniSpec: KeyError on UNIMOD:2016; Altimeter: 6-40 aa,
C[4]/M[35] only). Outputs `20261028_paper/{itms2,otms2}_30_{ms2pip,apd}/`, `tmt30_ms2pip/`,
`20261116_prosit_hela/subset/`. Operational lesson: the three full runs were launched
sequentially (one run = 8 concurrent 1000-row requests; a parallel attempt drew 502s from the
public server), ms2pip/apd/TMT at 4-7k rows/s.

**FDR convention.** From 2026-11-19 `tools/qvalue.py` uses the +1 decoy correction,
FDR = (n_decoy + 1) / n_target (mokapot/Percolator convention; `--no-plus-one` restores the
older n_decoy / n_target, which every count above and in the earlier phases used). The change
moves single-score counts by < 0.1% (ITMS2 xcorr 83,941 -> 83,908; Carafe cosine 137,361 ->
137,270) and no conclusion. The table below is the first computed with the +1; the mokapot columns
are mokapot's own q-values and unchanged.

| 7-30 index; predictor | xcorr | shrunk cosine (primary) | xcorr +mok N-1 / re-rank | shr cos +mok N-1 / re-rank |
|---|---|---|---|---|
| Ion-trap HeLa (5), Carafe generic | 83,908 | 137,270 (+63.6%) | 173,571 / 165,028 | 228,035 (+31.4%) / 230,311 (+39.6%) |
| Ion-trap HeLa (5), AlphaPeptDeep (Koina) | 83,908 | 137,269 (+63.6%) | same | 227,972 (+31.3%) / 230,307 (+39.6%) |
| Ion-trap HeLa (5), Prosit HCD | 83,908 | 133,418 (+59.0%) | same | 227,581 (+31.1%) / 229,682 (+39.2%) |
| Ion-trap HeLa (5), ms2pip HCD2021 | 83,908 | 76,092 (-9.3%) | same | 182,568 (+5.2%) / 186,660 (+13.1%) |
| High-res HeLa (5), Carafe generic | 105,662 | 125,332 (+18.6%) | 130,558 / 130,082 | 141,168 (+8.1%) / 139,810 (+7.5%) |
| High-res HeLa (5), AlphaPeptDeep (Koina) | 105,662 | 125,333 (+18.6%) | same | 141,172 (+8.1%) / 139,795 (+7.5%) |
| High-res HeLa (5), Prosit HCD | 105,662 | 124,606 (+17.9%) | same | 141,053 (+8.0%) / 139,775 (+7.5%) |
| High-res HeLa (5), ms2pip HCD2021 | 105,662 | 111,678 (+5.7%) | same | 136,809 (+4.8%) / 135,416 (+4.1%) |
| TMTpro (2) window, Carafe CID-TMT | 14,145 | 12,268 (-13.3%) | 17,676 / 17,409 | 18,483 (+4.6%) / 18,555 (+6.6%) |
| TMTpro (2) window, Prosit-TMT CID | 14,145 | 9,732 (-31.2%) | same | 17,879 (+1.1%) / 17,473 (+0.4%) |
| TMTpro (2) window, Prosit-TMT CID z1-3 | 14,145 | 9,901 (-30.0%) | same | 17,871 (+1.1%) / 17,688 (+1.6%) |
| TMTpro (2) window, ms2pip CID_TMT | 14,145 | 4,613 (-67.4%) | same | 12,570 (-28.9%) / 13,400 (-23.0%) |

Supporting numbers (old FDR form, same ranking): AlphaPeptDeep-via-Koina vs Carafe generic --
ITMS2 137,360 vs 137,361, ranked 185,428 = 185,428, TMP 69.91 = 69.91, fit 0.937/0.532 with
per-charge medians 0.966/0.869/0.609 identical; OTMS2 125,447 vs 125,421, fit 0.911/0.371
identical. ms2pip HCD2021 -- fit on confident targets 0.876 (ITMS2) / 0.896 (OTMS2) with
per-charge 0.947/0.731/0.506 and 0.939/0.814/0.637 (vs 0.966/0.869/0.609 and 0.939/0.865/0.647
for Carafe); class counts ITMS2 2+/3+/4+ 63,801 / 13,989 / 69 (Carafe 92,669 / 45,076 / 897),
OTMS2 76,854 / 33,545 / 1,745 (Carafe 83,038 / 41,069 / 2,869); TMP 68.32 -> 66.63 (ITMS2, the only
predictor that lowers it); xcorr-chosen/cosine-ranked 136,821 (+63.0%) / 115,666 (+9.4%). ms2pip
CID_TMT -- fit on shared confident PSMs 0.796 / 0.804 (2+ 0.980, 3+ 0.708), class counts A2 | A4
2+ 2,347 | 2,404, 3+ 7 | 102, 4+ 0 | 0; TMP 65.0 -> 59.9; ranked 7,838 / 8,380 (+14.6%).

Findings. (1) The pipeline control passes: AlphaPeptDeep served by Koina reproduces our local
Carafe path to within store quantization on every number, so differences between models are the
models. (2) A z1-only predictor is not sufficient: ms2pip's 2+ fit is the best of any model (0.98 on
TMT, 0.95 on HeLa) and its 2+ class is competitive, but Comet scores the z2 ladder for 3+
precursors and the cosine then has no predicted z2 peaks -- the 3+ fit falls to 0.71-0.81 and the
class collapses (TMT 3+: 7 | 102 vs ~9,000 for xcorr; ITMS2 3+: 13,989 vs 45,076), the same
mechanism as the z1-only Carafe control on TMT (Phase 3q). Mokapot recovers part of it on HCD (+5-13%
vs +31-40% / +8%) and none of it on TMT CID (-23 to -29%, the only configuration mokapot cannot
rescue). (3) The manuscript statement that survives: the score is predictor-agnostic among
predictors that provide z1 AND z2 fragment intensities (Carafe/AlphaPeptDeep and Prosit agree on HCD
data and reproduce the HeLa margins; on TMT-CID Carafe > Prosit, plausibly CE calibration); z1-only
predictors lose the >= 3+ population; no tested predictor fixes the 4+ TMT-CID class. (4) UniSpec
and Altimeter are convertible and storable as-is (their a/immonium/internal/neutral-loss ions are
dropped by the b/y-only ladder); a full evaluation would cost ~30 / ~25 min of Koina time, and
UniSpec's extra ion types would only matter with a ladder extension on the scorer side.

**Phase 3s addendum 3 (2026-12-04): TMT-specific peaks are xcorr's problem, not the cosine's.**
Hypothesis (user): the shrunk cosine tolerates tag-specific peaks -- TMTc complement reporter ions,
loss of the whole tag from the precursor, tagged-lysine immonium ions -- worse than xcorr does.
Survey first (`20261204_tmtpeaks/tmt_peak_survey.py`; 6,777 xcorr-confident A2 PSMs, b/y z1-3 at
+/-0.6 Da): a median 64% of the TIC is non-b/y and the base peak is non-b/y in 40% of spectra. The
dominant unexplained ions: precursor minus NH3/H2O and double losses (loss 17/18/35/36 Da at charge z,
40-60% of base), the TMTc cluster (loss 153-162 Da at charge z-1 -- reporter + CO across the 16-plex
channels -- in ~1,000 of the 2+ spectra), whole-tag loss (-304 at z-1), -64 (CH3SOH of oxidized Met),
and m/z 451.3/452.3/508.3/509.3 -- which are NOT tag fragments but the y1/y2 ions of K-terminal
peptides (K+TMTpro+H2O+H = 451.32, +G = 508.34), unexplained only when they occur in R-terminal
spectra as internal fragments. Test: a precursor-aware mzXML -> .ms2 filter
(`mzxml_filter_to_ms2.py`; the unfiltered conversion reproduces the mzXML search: xcorr 6,777 = 6,777,
167 of 35,691 units differ by text precision) at two levels, tmtc = TMTc cluster + whole-tag loss
(1.7% of peaks removed), tmtcprec = + precursor (+/-1.5) and its 16-19 / 33-38 / 62-66 Da losses
(2.8%); A2 + A4 on the 7-30 index, window 400-1600, +1 FDR:

| model / filter | xcorr | e-value | shrunk cosine | gap | xcorr-chosen, cos-ranked | fit conf / decoy |
|---|---|---|---|---|---|---|
| Carafe, none | 14,145 | 15,793 | 12,259 | -13.3% | 17,576 (+24.3%) | 0.933 / 0.528 |
| Carafe, tmtc | 14,330 | 15,822 | 11,990 | -16.3% | 17,414 (+21.5%) | 0.931 / 0.527 |
| Carafe, tmtcprec | 14,876 | 16,023 | 11,811 | -20.6% | 17,255 (+16.0%) | 0.931 / 0.534 |
| Prosit, none | 14,145 | 15,793 | 9,777 | -30.9% | 16,080 (+13.7%) | 0.910 / 0.532 |
| Prosit, tmtc | 14,330 | 15,822 | 9,517 | -33.6% | 15,893 (+10.9%) | 0.909 / 0.532 |
| Prosit, tmtcprec | 14,876 | 16,023 | 9,357 | -37.1% | 15,594 (+4.8%) | 0.907 / 0.536 |

xcorr by charge none -> tmtc -> tmtcprec: 2+ 5,930 -> 6,171 -> 6,242, 3+ 9,022 -> 9,044 -> 9,129, 4+
756 -> 759 -> 756. Mokapot (3-seed means): xcorr +mok N-1 17,687 -> 17,907 -> 18,053 (+2.1%); Carafe
cosine +mok 18,536 (+4.8%) -> 18,487 (+3.2%) -> 18,364 (+1.7%); Prosit 17,849 (+0.9%) -> 17,737 ->
17,583 (-2.6%). Negative control (first pass, `tmt`/`tmtprec` levels that also removed the
451/452/508/509 "tag fragments"): deleting a real ladder ion costs the cosine 12% at once (12,259 ->
10,761; fit 0.933 -> 0.906) while xcorr still gains (14,664 / 15,024).
Conclusion: hypothesis not supported, the opposite holds. Removing the TMTc cluster and whole-tag
loss raises xcorr +1.3% and the precursor-loss family a further +3.9% (+5.2% in all, almost all at
2+), while the cosine's fit on true targets is unchanged and it loses 2-4% -- the gap widens at every
step. The score forms predict it: the cosine evaluates only the candidate's own b/y bins, so an
off-ladder peak is invisible to it (its only cost is the occasional chance coincidence), whereas
xcorr's ten-window normalization lets a dominant TMTc or precursor-loss peak suppress every real ion
in its window. By-product worth keeping: a precursor-aware removal of the TMTc cluster and the
precursor's neutral losses is a ~5% xcorr improvement on TMT-CID data (the strictly tag-specific part
~1%); Comet's remove_precursor_peak covers only the precursor itself, not its losses or the
charge-reduced cluster. Outputs `20261028_paper/tmt30_{carafe,prosit}_{none,tmtc,tmtcprec,tmt,tmtprec}/`.

**Phase 3s addendum 4 (2026-12-04): uniform-intensity ablation -- the predicted intensities carry
the whole gain.** On 20240508_Lu_100ng_Hela_ITMS2_01 (7-30 OxMet index) the library intensities were
set to 1 in two ways: (a) every stored predicted peak (the top-32 ions with rel. intensity >= 1%)
given q = 255 -- the prediction still says which ions appear, not how strongly; (b) every b/y z1/z2
ladder position of every peptide set to 1 (store rebuilt from all-ones chunk predictions,
`carafe.py inten --max-peaks 255`) -- no prediction at all, a theoretical-spectrum cosine. Both bind
100% of variants. Rank-1 PSMs at 1% FDR (+1):

| variant | xcorr | e-value | shrunk cosine (primary) | xcorr-chosen, cosine-ranked | TMP p0 -> p7 | fit conf / decoy (2+ / 3+) |
|---|---|---|---|---|---|---|
| Carafe predicted intensities | 11,235 | 20,025 | **20,323 (+80.9%)** | 31,740 (+182%) | 65.93 -> 67.70 | 0.908 / 0.526 (0.962 / 0.844) |
| (a) predicted peaks, intensities = 1 | 11,235 | 20,025 | **0** | 11,581 (+3.1%) | 65.93 -> 62.53 | 0.833 / 0.605 (0.885 / 0.780) |
| (b) full b/y ladder, intensities = 1 | 11,235 | 20,025 | **0** | 0 | 65.93 -> 53.74 | 0.743 / 0.714 (0.793 / 0.702) |

Rank-1 agreement with the Carafe-cosine search: 42% (a), 13% (b). The collapse is arithmetic, not
a bug: with p_i = 1 the cosine reduces to sum(o_i) / (sqrt(n) * sqrt(sum o_i^2)), the mean-to-RMS
ratio of the observed intensities over the ladder -- a flatness statistic, maximal when the observed
intensities are equal across all ladder bins, which with 1-Da bins and ~400 peaks per spectrum
describes a decoy collecting many small chance matches and penalizes a true peptide whose signal
sits in a few intense b/y ions (TMP 53.7% for the full ladder, chance = 50%). Variant (a) keeps only
ion presence and retains a little separation (0.83 vs 0.61) but cannot choose or rank. Conclusion:
the +81% / +182% on this file is carried entirely by the predicted intensity PATTERN; the cosine
form alone, or a theoretical-spectrum cosine, is worse than xcorr on every measure. This is the
ablation that justifies the approach. Intensity files and logs `20261204_uniform/`, outputs
`20261028_paper/itms2_30_uniform_{peaks,ladder}/`.

**Phase 2: primary-score switch. DONE 2026-09-04 (commit `a18a2a8c`; results in Phases 3a-3m).** Original plan: Section 2.5 in full, RTS plumbing, init validation.
T41: same fixture searched with `primary_score=0/1` changes rank order as predicted;
T22-style 1-vs-8-thread RTS determinism with `primary_score=1`. Full-scale: PSMs at 1% FDR
for `primary_score=1` vs 0 on both datasets, target to beat: masking-only +3.7-6.2%.

**Phase 3: follow-ups gated on Phase 1/2 results.** (Phases 3a-3o above are the executed part; status of the original bullets below.)
- Intensity-score E-value: IMPLEMENTED as Phase 3p (flat-pattern decoys, 2026-10-28), evaluation pending; (was the next item; Phase 3h's offline z_n estimate is
  +25.7% over the E-value as a rescoring column, and Phase 3k says the calibration should
  condition on n = ions_total and be per run/per spectrum, not a shipped table). Candidates are (i) score the same 3000 precomputed decoys with a
  flat predicted pattern (cheap, distribution mismatch), (ii) shifted-ladder self-decoys
  (score each candidate's prediction against the spectrum with randomly shifted bins),
  (iii) target-decoy empirical calibration only. Decide from Phase 2 histograms.
- z2 channels: DONE (Phase 1b above).
- Precursor z >= 3: per-charge records (`--per-charge`) shipped in Phase 1b; new inference with `--charges 2,3` if the z2-channel approximation
  underperforms on high-charge spectra.
- Intensity-aware FI candidate counting (weighting posting hits by predicted intensity) if
  the 100-candidate cap is shown to limit recall.

## 4. Decisions (signed off 2026-09-03)

1. Score family: **cosine on sqrt intensities**. Decided.
2. Indexed-only scope: intensity score is unavailable for plain-FASTA searches and for
   PI_DB internal decoys; `primary_score=1` errors in those configurations rather than
   falling back. Decided.
3. E-value remains XCorr-based through Phase 2. Decided (still true as of 2026-10-28; the cosine E-value is the open item). A cosine-score-based E-value is
   wanted eventually and stays a Phase 3 item to evaluate and develop, not a rejected idea.
4. Parameter names `predicted_intensity_file` / `primary_score`. Decided. The txt
   `intensity_score` column is inserted right after `delta_cn`, and `tools/qvalue.py`
   locates columns by header name (done). Decided.
