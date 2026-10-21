# FCRL2 target profiling — MMRF CoMMpass

Is **FCRL2** a viable immunotherapy target in multiple myeloma, and does it add
anything to GPRC5D / CD38 / FCRL5 / BCMA?

**Status: frozen and complete.** Both editions run end-to-end and reproduce
byte-identically. Nothing is committed to git — everything here is untracked
working-tree state.

---

## 1. Two editions — read this first

There are **two parallel copies** of everything. They differ only in
normalisation. The TPM edition came first; the TMM edition is the one that was
iterated on and is the more current of the two.

| | TPM edition | TMM edition (`*_tmm.*`) |
|---|---|---|
| Expression input | `expr_tpm_filtered.csv` | `expr_tmm.csv` |
| Targets | 6 (incl. SLAMF7) | **5** — SLAMF7 dropped |
| FCRL family shown | 8 (incl. FCRLA/B) | **6** — FCRLA/B dropped |
| Plot scale | raw value on a log axis | **log1p**, linear axis |
| On-plot stats | none | **asterisks** between neighbours |
| Per-sample dots | no | **yes**, on distribution plots |
| Report | `mmrf_fcrl2_target_report.html` | `mmrf_fcrl2_target_report_tmm.html` |

The TMM edition deliberately mixes two units, and every chart states its own:

- **TMM-CPM** wherever the question is *how one gene differs between patients* —
  group comparisons, correlations, survival, trajectories, 1q, bimodality,
  co-expression, isotype.
- **TPM** for the only section comparing *different genes' abundance to each
  other* — "Benchmark · TPM" and the combination-coverage chart. CPM is **not**
  transcript-length normalised, so cross-gene ratios in CPM are meaningless
  (GPRC5D: 336 TPM vs 118 CPM, purely a length effect). **Do not "fix" this by
  putting the benchmark on TMM.**

FCRL2 positivity is called at **38 CPM** in the TMM edition (the bimodal
boundary on that scale) and **50 TPM** in the TPM edition.

---

## 2. Files

| File | Role |
|---|---|
| `mmrf_fcrl2_analysis[_tmm].py` | Main analysis → `..._results[_tmm].json` |
| `mmrf_fcrl2_1q_analysis[_tmm].py` | 1q21 copy number → `..._1q_results[_tmm].json` |
| `mmrf_fcrl2_extra_analysis[_tmm].py` | Co-expression, bimodality, coverage, Ig → `..._extra_results[_tmm].json` |
| `mmrf_fcrl2_make_report[_tmm].py` | Builds the HTML from the three JSONs |
| `mmrf_fcrl2_target_report[_tmm].html` | The report (self-contained) |

Also outside this folder:

- `scripts/mmrf_make_tmm.R` — builds `expr_tmm.csv` from raw counts (edgeR)
- `scripts/mmrf_ensg2sym.tsv`, `scripts/mmrf_tmm_keep_samples.txt` — its inputs
- `data/mmrf/processed/expr_tmm_README.md` — TMM normalisation details

## Reproducing

```bash
PY=/home/projects/amit/annaku/miniconda3/envs/MM_env_3/bin/python
$PY mmrf_fcrl2_analysis_tmm.py        # ~2-3 min, loads two matrices
$PY mmrf_fcrl2_1q_analysis_tmm.py
$PY mmrf_fcrl2_extra_analysis_tmm.py
$PY mmrf_fcrl2_make_report_tmm.py
```

`MM_env_3` is the **only** environment on this machine with `lifelines`
alongside pandas/scipy/statsmodels/sklearn. It prints harmless NumPy/pyarrow
ABI warnings that look like tracebacks — ignore them; check for `wrote NNNN`.
Scripts resolve paths from `Path(__file__)`, so they run from any cwd.

Steps take longer than the 2-minute foreground timeout — run them backgrounded.

---

## 3. Decisions that were hard-won — don't silently undo these

1. **Cohort = visit 1 only, n = 767.** This is the *treatment-naive* set. Do
   **not** use "first available sample per patient" (n = 802): 35 patients'
   earliest sequenced biopsy is visit 2-6, i.e. already treated. Sanity check:
   visit-1 samples have median VISITDY −8 days, 87% at or before day 0.
   Serial biopsies (143) are used **only** for trajectories.
2. **The raw counts file contains four STAR alignment counters**
   (`N_unmapped`, `N_multimapping`, `N_noFeature`, `N_ambiguous`) as if they were
   genes, holding **43.5%** of the total. `mmrf_make_tmm.R` drops them
   explicitly. Feeding that file straight into `DGEList()` inflates every
   library size by ~78%.
3. **Cross-gene comparisons must stay on TPM** (see §1).
4. **Ribosomal genes were the strongest *negative* correlates of FCRL2 under
   TPM (8/10) and vanish under TMM (0/10).** That was a compositional artefact.
   The TMM edition's negative correlates can be read as biology; the TPM
   edition's cannot.
5. **PBX1 is absent from `expr_tmm.csv`** — median 0.07 TPM, dropped by
   `filterByExpr`. The 1q dosage panel therefore has 3 controls, not 4. The
   script records dropped genes in `dropped_genes` rather than crashing.
6. **Two multiple-testing regimes coexist, deliberately.** The "what predicts
   FCRL2" chart uses BH-adjusted q across a 25-variable omnibus family. The
   pairwise/neighbour tests are **unadjusted** by request. Trisomy count, 1q
   dose-response and Ig comparisons are post-hoc and sit outside the FDR family.
7. **Chart palettes are validated, not eyeballed.** Use the dataviz skill's
   `scripts/validate_palette.js`. A working node lives at
   `/home/projects/amit/eyald/.antigravity-server/bin/1.23.2-*/node`
   (the conda ones fail on a missing `libicui18n.so.75`). A greyscale variant
   was tried and rejected — the blue-based palette is the wanted one.

## Statistics

Rank tests on log-transformed values; Kruskal–Wallis for >2 groups,
Mann–Whitney U for 2, BH-FDR across the 25 reported group tests; groups with
<8 patients dropped. Spearman for correlations. Wilcoxon signed-rank for paired
first-vs-last biopsy. Cox PH and Kaplan–Meier via lifelines, days→months at
30.44. Rank tests are invariant to the log base, so log1p plotting changed no
p-value.

---

## 4. Findings (TMM edition; TPM values in brackets where they differ)

- **FCRL2 is subtype-restricted, not pan-myeloma.** Median 42 TPM, ~5–13× below
  the comparator targets; only 46% of patients clear 50 TPM.
- **Expression is set by the primary molecular lesion.** Hyperdiploidy is the
  strongest single discriminator: 34 vs 118 CPM, −1.75 log₂, p = 1.5e-25
  (TPM: −2.01, p = 1.4e-28). The effect is **FCRL2-specific** — GPRC5D and BCMA
  show no significant ploidy difference.
- **Monotonic decline with trisomy count**: 122 → 103 → 64 → 24 CPM across 0 /
  1-2 / 3-4 / 5+ gained odd chromosomes (TPM: 91 → 81 → 40 → 16).
- **Orthogonal to GPRC5D** (ρ = −0.01, ns). t(11;14) is simultaneously the
  highest-FCRL2 and lowest-GPRC5D group.
- **1q21 gain is a second-order modifier, not gene dosage.** FCRL2 is at
  1q23.1, but GPRC5D (chr12) responds *more* strongly to 1q21 gain than FCRL2
  does, and the effect exists only on a non-hyperdiploid background
  (+0.77 log₂, p = 1.8e-4); null in hyperdiploid patients (p = 0.89).
- **Bimodal on both scales** — modes at 123/12 CPM with a 38 CPM boundary
  (59.5% positive); on TPM 89/8 with a 26 TPM boundary (59.2%). Near-identical
  positive fractions from independent fits, so the on/off structure is a
  property of the data, not the normalisation.
- **Top correlate is FCRL3** (ρ = 0.79), 45 kb away on 1q23.1 — locus-level
  co-regulation, and a sanity check on the signal.
- **Not prognostic** (PFS HR 1.01, ns), unlike CD38.
- **Combination value is real but modest**: GPRC5D alone covers 90.6% of
  patients at 50 TPM, GPRC5D + FCRL2 covers 97.1%. Among GPRC5D-negative
  patients 69% are FCRL2-positive — but 92% are FCRL5-positive and 97% CD38-
  positive, so FCRL2 is **not** the best rescue partner on transcript grounds.
- **Moderately stable**: 23% of serially biopsied patients lose ≥2-fold and 11%
  cross below the positivity cut, roughly twice the drift of FCRL5.

## Caveats to keep stating

Bulk RNA of CD138-selected cells: transcript, not surface protein; cannot
resolve clonal vs subclonal expression; says nothing about normal memory-B-cell
expression, which is the central safety question for FCRL2. All associations
are observational and exploratory.

---

## 5. Open threads / possible next steps

Not done, in rough order of likely value:

1. **Protein-level confirmation** — flow or CITE-seq on primary cells. Bulk
   cannot tell uniform-across-clone from confined-to-a-subpopulation, which is
   the difference between a good target and an escape-prone one.
2. **Normal-tissue / memory-B expression** — not addressable in this dataset;
   needs an external reference. This is the safety-critical gap.
3. **Does trajectory drift track the specific therapy received?** Currently
   pooled across regimens.
4. **FCRL2 within the CD20-positive subset** for combined targeting (MS4A1
   ρ = 0.34, driven by the CD2 / t(11;14) axis).
5. **Mutation burden vs FCRL2** — `All_Canonical_Variants` etc. are in the
   public annotation and untouched.
6. **SLAMF7 was dropped from the TMM target set.** It was one of only two
   targets with a significant survival association (better OS, HR 0.71), which
   made a useful contrast for FCRL2's prognostic neutrality. Consider keeping it
   as a *survival* comparator while excluding it from the abundance benchmark.

## Artifacts

- TPM edition: https://claude.ai/code/artifact/0d017fbc-ea92-41d7-99fb-ecca956c713a
- TMM edition: https://claude.ai/code/artifact/9d34ca84-78fb-4848-b61d-532354006200

Re-publishing must pass the existing URL, or it creates a new artifact.
