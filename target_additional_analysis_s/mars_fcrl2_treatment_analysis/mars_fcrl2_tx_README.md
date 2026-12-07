# FCRL2 vs treatment exposure — MARS/SPID malignant pseudobulk + CAR-T cohort

Technical record. Results and interpretation live in the report, not here.

Companion to `../mars_fcrl2_target_analysis/` (malignant gate) and
`../mars_fcrl2_populations_analysis/` (marrow gates). Same cohort, same units, same
stylesheet and chart primitives (imported from the malignant folder, not copied).

| | |
|---|---|
| **Report** | `mars_fcrl2_tx_report.html` — 15 sections, self-contained, narrative edition |
| **Sources** | Blueprint `data/processed/pseudobulk_PC_and_TME_gates_restricted_normalisations_v_20250306.h5ad`; BISE `bise_mm_project/data/metadata/aggregated/patient_df_v2.csv`; CAR-T `cart_mm_project/data/processed/adata_cart_spid_umap.h5ad` |
| **Cohort** | 203 patients / 231 samples (malignant gate, ≥ 50 cells, first available biopsy) — identical to the malignant report |
| **Unit** | TMM-CPM from `mars_fcrl2_common.load()`; % cells = `psbulk_props`; CAR-T: per-patient pseudobulk TMM-CPM and per-cell detection from `layers['counts']` |

Frozen checksums (md5), byte-identical under two `PYTHONHASHSEED`s:

```
e2dfdb4cee5691aed57a526700759753  mars_fcrl2_tx_results.json
2dd57f28e59f2f710c22bf494b96893b  mars_fcrl2_tx_cart_results.json
7a967a44da0ca0e25b3168db8f7a376b  mars_fcrl2_tx_report.html
```

## 1. Running it

```bash
PY=/home/projects/amit/annaku/miniconda3/envs/cell2cell_env/bin/python
CART_PY=/home/projects/amit/annaku/miniconda3/envs/cart_env/bin/python
$PY      mars_fcrl2_tx_common.py          # -> mars_fcrl2_tx_cache.npz   (~1 min)
$PY      mars_fcrl2_tx_analysis.py        # -> mars_fcrl2_tx_results.json
$CART_PY mars_fcrl2_tx_cart_analysis.py   # -> mars_fcrl2_tx_cart_results.json (~3 min; reads the JSON above)
$PY      mars_fcrl2_tx_make_report.py     # -> mars_fcrl2_tx_report.html
$PY      mars_fcrl2_tx_verify_report.py   # structural checks; exits 1 on failure
```

Order matters: the CAR-T script reads `bp_cart` from `mars_fcrl2_tx_results.json`.

Two environments, deliberately. `cell2cell_env` is the malignant report's env (its
cache was written there). `cart_env` is `cart_mm_project`'s canonical env; that repo
forbids `cell2cell_env`. Only `anndata`/`h5py` are needed from either for the h5ads.

Delete `mars_fcrl2_tx_cache.npz` after editing `mars_fcrl2_tx_common.py` — nothing
else invalidates it. The malignant folder's `mars_fcrl2_cache.npz` is reused as is.

| File | Role |
|---|---|
| `mars_fcrl2_tx_common.py` | Treatment layer on top of `mars_fcrl2_common.load()`: drug blocks, classes, Dara status, on-Dara flag, BISE join |
| `mars_fcrl2_tx_analysis.py` | Cohort summary, families F1–F5, adjusted models, sensitivity → `mars_fcrl2_tx_results.json` |
| `mars_fcrl2_tx_cart_analysis.py` | CAR-T cohort: clinical summary, detection vs expected, co-detection, F6 + Cox/KM → `mars_fcrl2_tx_cart_results.json` |
| `mars_fcrl2_tx_svg.py` | New primitives (stacked exposure bar, forest, slope, patient × agent matrix, observed-vs-expected) |
| `mars_fcrl2_tx_make_report.py` | Builds the HTML from the two JSONs; all prose numbers read from them |
| `mars_fcrl2_tx_verify_report.py` | The malignant report's checks, pointed at this file |

## 2. Treatment coding

Drug-sheet codebook (sheet legend, 2026-10-18):

| Block | Column | Meaning | Codes |
|---|---|---|---|
| 1 | `<Drug>` | all medications before biopsy | 1 exposed · 2 refractory |
| 2 | `<Drug>.1` | last regimen before biopsy | 1 exposed · 2 refractory |
| 3 | `<Drug>.2` | medications after biopsy | 2 refractory · 3 unknown · 4 sensitive |

- **Blank = not given only with a treatment record** (`HIST_COLS`: line count or
  `Pre-Biopsy - All lines`). Otherwise unknown. The refractory / exposure flags
  (`FLAG_COLS`: `Daratumumab ref.`, `Triple Exp.`, `Triple Ref.`) are **not** a record:
  patients with filled flags but neither a line count nor regimen text are marked
  `flags_only` and stay unknown.
- **BISE JnJ** has no per-agent history in the Blueprint sheet. Prior Dara and line
  count come from `PT_PRDARA` / `PT_PRLINES`, joined on `Hospital.Code_edited`
  (Blueprint `Hospital.Code` differs for p008/p85/p683). Its other agents stay
  unknown (`known_bp`), never "not given". Stage set to RRMM for BISE.
- **On Dara at biopsy** = Kydar C4/C10 (DKRd) and BISE C1D22/C3D1 (all arms contain
  daratumumab), whatever block 1 says.
- `tx_state`: Untreated (0 lines, or MGUS/SMM/naive-NDMM without a count) → Treated,
  Dara-naive → Dara-exposed → Dara-refractory → On Dara at biopsy.
- The malignant module's own `dara/len/bort/carf/asct` columns (coded before the
  codebook was known) are dropped in `load()` so they cannot be picked up.

## 3. Test families (fixed before results)

| Family | Test | Correction |
|---|---|---|
| F1 | FCRL2, RRMM Dara-refractory vs Dara-naive, not on Dara at biopsy | single test |
| F2 | same contrast, CD38 / FCRL5 / GPRC5D / TNFRSF17 | BH over 4 |
| F3 | FCRL2 vs 13 treatment variables, RRMM with a record | BH over the set |
| F4 | paired pre vs last on-Dara biopsy, 5 genes | BH over 5 |
| F5 | FCRL2 at biopsy vs block-3 Dara outcome (sensitive / refractory), 5 genes | BH over 5 |
| F6 | CAR-T 6-month response, RRMM ≥ 50 malignant cells, 5 genes | BH over 5 |
| F7 | NDMM (Dara-naive) vs RRMM Dara-naive vs RRMM Dara-refractory, Kruskal–Wallis, 5 genes | BH over 5; pairwise follow-ups BH over the 3 pairs within gene |

F7 was added on request after F1 was reported (2026-10-21). Its groups use the
`stage` field like F1, so the RRMM arms are F1's exactly and AL amyloidosis /
solitary plasmacytoma sit inside the groups (settled with the user: keep all
entities). NDMM = stage NDMM, Dara-naive, not on Dara — untreated plus the
post-induction (non-Dara) biopsies. Myeloma-only (`dyscrasia`) and untreated-only
NDMM are sensitivity rows; the adjusted model is HP + proliferation with NDMM as
reference (prior lines cannot enter — NDMM has none).

Post-hoc and labelled: adjusted OLS (HC3) and rank models (F1 and F7), line strata, platform /
study / HP / proliferation splits, % cells for comparators, Kydar 6M landmark, BISE
depth of response, CAR-T 3M/9M, Cox, KM, anti-BCMA exposure.

## 3b. After anti-BCMA / anti-GPRC5D (report §11)

Descriptive by design: no family, p-values unadjusted, small n.

- **Biopsy set:** every malignant pseudobulk ≥ 20 cells (`o20`, built in the analysis
  with `build_obs` + `build_tx`). Plots and group statistics use ≥ 50 cells; 20–49-cell
  biopsies appear in the patient table only (marked †).
- **Exposure:** class `Anti-BCMA` (belantamab, teclistamab, BCMA bispecific, CAR-T) /
  `Anti-GPRC5D` (talquetamab) from block 1 with the block-2 rule, plus two by-design
  cases the sheet leaves blank: CAR-T project `Post` biopsies = after anti-BCMA CAR-T;
  BISE Tal-D / Tal-DP C1D22 / C3D1 = on talquetamab (paired panel only).
- **One biopsy per patient:** the latest anti-GPRC5D-exposed biopsy, else the latest
  anti-BCMA-exposed one (≥ 50 cells preferred); everyone else keeps the primary's first-
  biopsy row. RRMM is judged per patient (a post-treatment biopsy can carry a blank stage).
- **Reference:** RRMM without T-cell redirection, Dara-refractory (every exposed
  patient is Dara-refractory). Dara-naive shown alongside.
- **Units:** ≥ 50-cell biopsies use the main TMM-CPM; 20–49-cell biopsies and the
  paired panel use a TMM over all ≥ 20-cell malignant pseudobulks on the same gene
  universe (agreement on shared biopsies recorded as `norm_check_rho`).
- **Slide-10 reconciliation** reads `cohort_characterisation/out/all_ge100/bpc_cache.pkl`
  and applies its `prep()`. Optional: skipped (and the card omitted) if that cache is absent.

## 4. CAR-T specifics

- Malignant cells by `Populations == 'Malignant'` (annotation, not gating).
  `layers['counts']` only — `.raw` is scaled in that object.
- Clinical handling from `cart_mm_project` runlog 03: healthy donors out; `cart_p10`
  out of continuous PFS; `cart_p78` 6M/9M labels unknown. Outcome = `CART_response_*`
  (xlsx, cut-off 2024-04-09), PFS in days from infusion.
- Expected detection: per cell `1 − exp(−μ·UMI_c)`, μ = gene share of that patient's
  malignant pseudobulk. Patients with zero counts carry no ratio (`n_ratio`).
- Co-detection: Mantel–Haenszel OR, strata = patient × within-patient UMI tertile.
- The object is the Blueprint SPID CART cells re-processed; overlap and concordance
  with the pseudobulk are recorded in `overlap`. No per-patient dates are written
  anywhere (that repo's privacy rule).

## 5. Bugs found and fixed during this build

1. **BISE agents coded "not given".** The first build treated a BISE prior-Dara flag as
   a full treatment record, so every other agent read "not given" — deflating
   exposure prevalence and putting BISE into F3's "no" arms. Fixed with `known_bp`.
2. **Zero-filled flags counted as a treatment record** (fixed 2026-10-21). 7 RRMM
   patients (six KPT-trial `028-06xx`, `cart_p73`) have every refractory flag = 0 and no
   line count or regimen text; the first rule made their blank Dara field "not given",
   putting them in the Dara-naive arm (64 → 57). The first-reported version is
   recomputed in `definition_change` and shown in report §5.
3. **Last-regimen agents missing from block 1** (fixed 2026-10-22). An agent recorded
   in block 2 (last regimen) but blank in block 1 now takes the block-2 value, as in
   `cohort_characterisation`'s `prep()`; it adds cart_p32's talquetamab. No Dara call
   changed.
4. **Post-treatment biopsies dropped by a per-sample stage filter** (fixed 2026-10-22).
   cart_p22's post-CAR-T biopsy has a blank stage, so a per-sample RRMM filter missed it;
   §11 now judges RRMM per patient.
5. **Report prose with a hand-picked median.** An early draft took the upper-middle
   value as the median for small groups; prose medians now use `lmed()`, the same
   statistic as the box plot.

## 6. Decisions not to silently undo

1. **Primary contrast is within RRMM.** Dara exposure is confounded with stage; all-stage
   panels are descriptive only.
2. **On-Dara biopsies are excluded from F1–F3** and carry F4.
3. **Same cohort and units as the malignant report** — `mars_fcrl2_common.load()` reused, not reimplemented.
4. **CAR-T cohort is not pooled into F1.** Its patients are already there (same cells).
5. **CD38 is the pre-specified positive control** and stays in F2.
6. **Flags alone are not a treatment record.** Do not add `Daratumumab ref.` /
   `Triple Exp.` back to `HIST_COLS` — see bug 2.
7. **Block 2 counts as block 1.** Do not drop the block-2 rule in `build_tx` — it keeps
   this report and the cohort deck on the same exposure calls.
8. **F7 keeps all entities** (stage field, AL and plasmacytoma included) by user decision;
   switching to `dyscrasia` changes the groups — it is the sensitivity row, not the default.

## 7. Open threads

1. Protein-level check of FCRL2 on matched pre / on-Dara samples (flow).
2. More later-Dara-refractory patients (block 3 has 7) before reading F5.
3. Per-agent history for BISE from the trial's SDTM/ADaM tables (`bise_mm_project/data/metadata/{sdtm,adam}`).
4. A line-matched Dara-naive RRMM set outside the Kydar/BISE trials.
