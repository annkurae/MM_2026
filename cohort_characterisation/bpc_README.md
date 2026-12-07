# Blueprint cohort baseline characterisation

Technical record. Results and interpretation live in the report, not here.

| | |
|---|---|
| **Outputs** (per rule, `out/<tag>/`) | `bpc_report.html` full report; `bpc_deck.html` 16:9 slide deck; `*_artifact.html` the same pages without the document skeleton (published as private claude.ai artifacts); `charts/NN_<name>.svg|png` every deck chart, standalone, for PowerPoint; `bpc_results.json`; `bpc_cache.pkl` |
| **Sources** | Blueprint `data/processed/pseudobulk_PC_and_TME_gates_restricted_normalisations_v_20250306.h5ad` and `adata_PC_and_TME_with_ann_merged_v_20250306.h5ad` (obs only); CRF `Anonymized_CRF_BP_20_01_2026.xlsx`; BISE `bise_mm_project/data/metadata/aggregated/patient_df_v2.csv`; CAR-T `cart_mm_project/data/processed/adata_cart_spid_umap.h5ad` (obs only) |
| **Cohort rule** | `--gate` / `--min-cells` / `--keep-healthy` (`bpc_config.py`). Default `Malignant` ≥ 50 (pseudobulk gate) → 198 patients / 226 samples; `all` ≥ 100 (any cell type, cell object) → 320 patients / 409 samples. Healthy donors excluded by default; one row per patient = first qualifying biopsy. CAR-T section: SPID object, ≥ 50 `Populations == 'Malignant'` cells (21 patients), independent of the rule. |
| **Statistics** | descriptive only: n (%), median [IQR], missingness, Kaplan–Meier (lifelines), reverse-KM follow-up. No between-group tests. |

Everything under `out/` carries per-patient data and is gitignored (the repo is public).

## 1. Running it

```bash
PY=/home/projects/amit/annaku/miniconda3/envs/cell2cell_env/bin/python
CART_PY=/home/projects/amit/annaku/miniconda3/envs/cart_env/bin/python
$CART_PY bpc_cart.py                              # -> out/cart/bpc_cart_patients.json (once; shared by every rule)
$PY bpc_run.py                                    # default rule: Malignant pseudobulk >= 50 cells
$PY bpc_run.py --gate all --min-cells 100         # >= 100 cells of any type per sample
```

`bpc_run.py` runs `bpc_common` (cache, ~2 min, always rebuilt) → `bpc_analysis` → `bpc_make_report` → `bpc_make_deck`. Each step also runs alone with the same arguments; `bpc_make_report.py` / `bpc_make_deck.py` only need `out/<tag>/bpc_results.json`.

Two environments: `cart_env` is `cart_mm_project`'s canonical env and that repo forbids `cell2cell_env`; `bpc_cart.py` imports `cart_mm_project/src/clinical_eda.py` and must run there.

PNG export uses `rsvg-convert` (found on PATH, else `miniconda3/bin`). The server only has DejaVu fonts, so PNGs use DejaVu Sans Condensed; the SVGs name IBM Plex first and Arial as fallback.

| File | Role |
|---|---|
| `bpc_config.py` | Cohort rule (`Cfg`), tag, output paths, shared CLI arguments |
| `bpc_common.py` | Cohort selection (pseudobulk gate or cell object), code aliases, CRF 2026 patch with cell-level audit, BISE fill-in, entity, post-biopsy regimen, first-biopsy selection |
| `bpc_cart.py` | CAR-T patient table via `clinical_eda.build_patient_table()`, malignant-cell filter, no dates written |
| `bpc_analysis.py` | Table 1, inclusion steps, clinical-data coverage, per-section blocks, KM curves, QC lists → `bpc_results.json` |
| `bpc_svg.py` | Chart primitives (stacked bars, columns, strip, heat table, KM + small multiples, matrix, flow, swimmer) |
| `bpc_deck_svg.py` | Slide-only SVG pieces (heat table, table, inclusion steps, wide matrix, KM grid) and the chart exporter |
| `bpc_style.css` | Token system, light and dark (the deck uses the light half only) |
| `bpc_make_report.py` | Full report from the JSON; prose numbers are read from it |
| `bpc_make_deck.py` | 23-slide deck from the JSON (cohort → prior lines & regimens → clinical → response & survival); headlines computed from the data; exports every chart |
| `bpc_run.py` | All steps for one rule |

## 1b. Cohort rule

- **Pseudobulk gate** (`Malignant`, `Normal_PC`, `Interm`, `Normal_Pb`): rows of the pseudobulk with `Populations_with_pc_and_pb_wide == gate` and `psbulk_cells >= min_cells`. Same object and rule as the FCRL2 reports.
- **Cell object** (`all` or any other `Populations` value): per-`Sample.Code` cell counts in the annotated PC + TME object (QC-passing cells only; MARS and SPID pooled per sample). Clinical columns come from that object; they are identical to the pseudobulk's for shared samples. Pseudobulk-only columns (`Hospital.Code_edited`, `resp_group`, CNV calls) are mapped in by sample, preferring the Malignant row.
- Per-sample malignant counts differ between the two objects (≥ 50: 231 pseudobulk vs 236 cell samples), so `Malignant` stays on the pseudobulk.
- **Platform duplicates.** 9 biopsies were sequenced on both MARS and SPID. Cells flagged `cells_rem_dupl_between_methods` are dropped before counting (cell mode), i.e. the copy the Blueprint pipeline and the pseudobulk keep. Under ≥ 100 cells this removes cart_p25 (41 MARS cells left). Listed in `qc.dedup`.
- **Patient-code aliases** (cell mode). The pseudobulk pairs `Hospital.Code` with `Hospital.Code_edited` (p008/p1008, p85/p185, p683/p684, p594/p596). Canonical = the code used in malignant rows; listed in `qc.code_aliases`.
- **Study** (cell mode) from the cell object's `Project`; the pseudobulk's `Project_s` is wrong on some non-malignant gate rows.
- **One biopsy per patient** = first qualifying biopsy (lowest biopsy sequence among samples meeting the rule; ties → larger library). Patients for whom that is a later biopsy are named on the inclusion step. Settled with the user over "biopsy 1 only".

## 2. Clinical harmonisation

- **CRF join.** `(upper(Code), Biopsy sequence No.)` vs `(upper(Hospital.Code), Biopsy.Sequence)`, with zero-padding in digit runs removed (`trans_tlv29` = `trans_TLV029`). Values are compared semantically (Yes/No = 1/0, `1` = `1.0`); the h5ad coding is kept when filling. Every changed cell for a sample already joined in the h5ad is written to `diffs`. Date columns are dropped.
- **Healthy donors.** Patients with a sample whose cells are annotated `Disease == 'Healthy'` (mode per sample, PC + TME object) are excluded unless `--keep-healthy` (Malignant ≥ 50: hip11, hip15, hip16, hip17, hipb18; all ≥ 100: 20 donors).
- **Entity.** CRF dyscrasia column (`mars_fcrl2_tx_common.DYS_MAP`), with NDMM split on the raw code: 10 (Naïve_NDMM) → `NDMM naive`, 0 → `NDMM post-induction`; without a CRF row the cell labels `NDMM` / `non_naive_NDMM` decide. AL = NDAL + RRAL; NDSPC (solitary plasmacytoma) and MGRS are reported as MGUS (their cell label; user decision), with the CRF diagnosis kept in `dys_detail`. BISE → RRMM. Otherwise cell annotation (`NDMM` → NDMM naive, `non_naive_NDMM` → NDMM post-induction, `MM_Unknown` → Unknown). Source in `entity_src`.
- **Treatment blocks.** Imported from `mars_fcrl2_tx_common.build_tx` (codebook: block 1 all lines before biopsy, block 2 last line, block 3 after biopsy). BISE prior PI / IMiD / Dara from the trial table (refractoriness not recorded).
- **Empty records.** A non-BISE patient with no line count and no agent, but with a treatment record or zero-filled flags, has every drug state and the triple / penta flags set to missing (`prep()` in `bpc_analysis.py`). `mars_fcrl2_tx_common` was tightened on 2026-10-21 (uncommitted at the time) so that flags alone no longer count as a record; the rule here gives the same result with either version of that module.
- **Denominators.** Each chart uses the patients with that variable recorded; `denominators_block()` lists them for RRMM by source (CRF / BISE / none) and the deck shows them on one slide. BISE records only prior PI / IMiD / daratumumab, so those classes have a larger denominator than every other drug.
- **Block 2 ⊂ block 1.** An agent present in block 2 (last regimen) but blank in block 1 takes the block-2 value in block 1; drug classes are then recomputed with `mars_fcrl2_tx_common`'s class rule (non-BISE rows). Affected patients are listed in `qc.block2_only`.
- **Survival pairs.** A PFS / OS time without its event flag (or the reverse) is set missing for that endpoint; patients with zero follow-up (OS time 0, no death) or PFS > OS are removed from all survival summaries. Lists in `qc.incomplete_pair`, `qc.zero_followup`, `qc.pfs_gt_os`. Table 1 event counts, KM curves and at-risk rows therefore use the same patients.
- **Post-biopsy regimen.** CRF `Post-Biopsy TL`; BISE randomised arm; by study design for Pre samples with a blank (Kydar → DKRd, CART → CAR-T, Transplantation → ASCT). Grouped by `REGIMEN_GROUP`. Source in `post_src`.
- **Agents after biopsy** (`before_after_block`, RRMM only): block 3 non-missing, plus agents parsed from the post-biopsy line regimen name (`REG_TOKENS`: D dara, K carfilzomib, R len, P pom, V bortezomib, I ixazomib, T thal, C cyclophosphamide, d dex, Sel, Tal, Tec, Bela, CART, ASCT, Chemo; e.g. DKRd, Tal-DP). The after-share is split by the trial the patient was treated in (Kydar / BISE / CAR-T / other care). Steroids left out. Before = block 1 among RRMM with a treatment record.
- **Named regimens.** `Pre-Biopsy - Last line` and the post-biopsy line regimen (`Post-Biopsy TL`), whitespace-normalised, top 12 in RRMM, the rest pooled as Other.
- **Last regimen class.** From block-2 flags, precedence T-cell redirecting / anti-BCMA > anti-CD38 > ASCT > PI / IMiD > selinexor / venetoclax > chemotherapy.
- **Survival.** CRF PFS / OS months from biopsy; BISE IRC PFS and OS from randomisation. MGUS / SMM shown apart (PFS = progression to next stage). PFS used as recorded even where death precedes a recorded PFS event (listed in QC).
- **High-risk FISH.** any of del(17p), t(4;14), t(14;16), t(14;20); denominator = all four tested. BISE trial-defined high risk reported as its own row.

## 3. CAR-T specifics

- Clinical handling is `cart_mm_project`'s (runlog 03): cart_p10 out of continuous PFS, cart_p78 6M/9M/12M unknown, cart_p80/p82 12M unknown. Outcome xlsx 160424, PFS / OS in days from infusion, converted to months (/30.4375) for plots.
- The infusion date column is dropped; only day counts leave `bpc_cart.py`.
- The CAR-T cohort overlaps the Blueprint cohort (same SPID cells); the overlap is listed in the report.

## 4. Colours

House palettes from `src/palettes.py`, validated with the dataviz skill's `validate_palette.py` (light and dark surfaces) and snapped in OKLCH, keeping hue where a check failed: `pal_disease` (lightness band, chroma floor, protan RRMM↔AL), the poor-response arm of `response_colors` (contrast, hue spread), `pal_trial` / `pal_response` (small shifts). Ordinal ramps (exposure, lines, ISS, risk) use the dataviz sequential blue and pass `--ordinal` in both modes. Values are in `bpc_style.css`.

## 5. Decisions not to silently undo

1. Healthy donors are out of the cohort (settled with the user).
2. Descriptive only; no p-values between entities.
3. Unit = patient at first available biopsy; repeat biopsies only in the longitudinal section.
4. CAR-T cohort is a final section of the same report and is not pooled with Blueprint.
5. hmc18 / hmc20 are left unmatched: the CRF's `source_project` and `Code` disagree for HMC16–HMC20, and the h5ad joins on `Code`.
6. One row per patient is the first *qualifying* biopsy, not strictly biopsy 1 (settled with the user, 2026-10-21).
7. The deck is light-only by design (presented and pasted into PowerPoint on white); the full report follows the viewer theme.
8. A cohort rule never overwrites another: outputs go to `out/<tag>/`.
9. NDMM is reported as naive vs post-induction, never merged (settled with the user, 2026-10-21).
10. One copy per biopsy across platforms, chosen by the pipeline's dedup flag, not by cell count.
11. Solitary plasmacytoma and MGRS are counted as MGUS; there is no 'Other' group.
12. The coverage slide has no 'disease entity from CRF' row (it duplicated the clinical-record count).
