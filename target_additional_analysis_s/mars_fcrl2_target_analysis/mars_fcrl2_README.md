# FCRL2 target profiling — MARS/SPID malignant pseudobulk

**Status: frozen 2026-08-29, revised the same day** to add the Disease section.
Checksums below are the revised set. Runs end-to-end from a cold start and
reproduces byte-identically under two different `PYTHONHASHSEED` values. Nothing is
committed to git — this is untracked working-tree state, like its CoMMpass
companion.

Companion to `../mmrf_fcrl2_target_analysis/` (bulk CoMMpass). Same target, same
question, an independent cohort, a different platform. The two are meant to be
read side by side and are styled identically.

| | |
|---|---|
| **Report** | `mars_fcrl2_target_report.html` — 13 sections, 78 cards, 71 charts, self-contained |
| **Mode** | Figures-only. Every card states cohort / unit / test / statistic. No interpretation, no recommendation. |
| **Source** | `data/processed/pseudobulk_PC_and_TME_gates_restricted_normalisations_v_20250306.h5ad` |
| **Cohort** | 203 patients, 231 samples, 11,762 genes |
| **Unit** | TMM-CPM recomputed from `counts` (Benchmark section: plain CPM) |

Frozen checksums (md5):

```
cadd9f4718ec045d5e2df0df587f2ec0  mars_fcrl2_results.json
fda3cf49145187b391e4bcbc440d4c95  mars_fcrl2_deconfound_results.json
ca1e56726a68d2b38a4938caa684efce  mars_fcrl2_target_report.html
```

Environment: Python 3.12.12 · numpy 1.26.4 · pandas 2.1.4 · scipy 1.15.3 ·
scikit-learn 1.7.2 · statsmodels 0.14.5 · anndata 0.12.6 · lifelines 0.30.3.
Repo at `82114e6`.

---

## 1. Running it

```bash
PY=/home/projects/amit/annaku/miniconda3/envs/cell2cell_env/bin/python
$PY mars_fcrl2_common.py               # -> mars_fcrl2_cache.npz          ~2 min
$PY mars_fcrl2_analysis.py             # -> mars_fcrl2_results.json       ~2 min
$PY mars_fcrl2_deconfound_analysis.py  # -> mars_fcrl2_deconfound_results.json
$PY mars_fcrl2_make_report.py          # -> mars_fcrl2_target_report.html  seconds
$PY mars_fcrl2_verify_report.py        # 16 structural checks; exits 1 on failure
```

Iterating on presentation only? Just re-run the last two — the JSONs are the
contract between analysis and rendering.

```bash
bash mars_fcrl2_check_determinism.sh   # two full builds, ~12 min
```

**`cell2cell_env` is the only environment on this machine that works.** It is
the one with `anndata` + `lifelines` + `statsmodels` + `sklearn` together.
`MM_env_3` (used for the CoMMpass edition) **cannot read this file at all** —
its `h5py` is broken against the system OpenSSL (`undefined symbol: EVP_md2`).
`MM_env_2`'s anndata is too old for the `uns/log1p` encoding.

Scripts resolve paths from `Path(__file__)`, so they run from any cwd. Delete
`mars_fcrl2_cache.npz` to force a rebuild after editing `mars_fcrl2_common.py` —
nothing else invalidates it automatically.

| File | Role |
|---|---|
| `mars_fcrl2_common.py` | Cohort, gene filter, normalisation, TMM, the variable families, `SOURCE` map |
| `mars_fcrl2_analysis.py` | Main analysis → `mars_fcrl2_results.json` |
| `mars_fcrl2_deconfound_analysis.py` | Post-hoc confounding work → `mars_fcrl2_deconfound_results.json` |
| `mars_fcrl2_svg.py` | Chart primitives, ported from the CoMMpass report |
| `mars_fcrl2_style.css` | Stylesheet, lifted from `mmrf_fcrl2_target_report_tmm.html` |
| `mars_fcrl2_make_report.py` | Builds the HTML from the two JSONs |
| `mars_fcrl2_verify_report.py` | 16 structural checks on the built HTML |
| `mars_fcrl2_check_determinism.sh` | Two builds under different hash seeds, compares md5 |
| `mars_fcrl2_cache.npz` | Derived; safe to delete |

---

## 2. Normalisation — read before changing any unit

**The stored `CPM` layer is not CPM over the genes the object carries.** It was
built as

```python
pdata.layers['CPM'] = pdata.layers['counts'].copy()
sc.pp.normalize_total(pdata, target_sum=1e6, layer='CPM', key_added='size_factors_CPM')
```

*before* the gene set was cut to the current 17,472, so its rows sum to
630k–860k, not 1e6. Empirically it equals raw CPM times a **per-sample constant
between 0.603 and 0.898** — the residual ratio is exactly 1.000 at every
percentile, so it is a pure per-sample rescaling, a 1.49-fold uncontrolled
spread riding on every cross-patient comparison. The stored `TMM` layer is
likewise raw CPM times a per-sample constant (0.392–2.109) and inherits the same
gene universe.

**Everything here is recomputed from the integer `counts` layer**: CPM over the
retained genes, then edgeR TMM on top. `tmm_factors()` in `mars_fcrl2_common.py`
is a from-scratch reimplementation of `calcNormFactors(method="TMM")`; resulting
factors span 0.639–1.430.

**TPM is never used.** MARS-seq and SPID are both 3′-end UMI protocols — one tag
per molecule, no coverage along the transcript — so transcript-length correction
does not apply in *either* direction of comparison, cross-gene included. The
stored TPM layer's per-gene factors span 665-fold (GPRC5D ×2.87 vs CD38 ×0.46),
which would inject a 6-fold artefactual gap between two comparator targets.

**This inverts the CoMMpass rule, deliberately.** There, TPM is mandatory for the
cross-gene benchmark because bulk reads tile the transcript. Here the Benchmark
section uses **plain CPM** — library share, which is what "how abundant" means,
and the exact length-free analogue. TMM-CPM medians sit beside it in every
table; the gene ranking is identical because the TMM factor is one constant per
sample. **Do not "harmonise" the two reports onto one unit.** The difference
follows from the chemistry.

Section 3 of the report shows FCRL2 under all four units side by side. Rank
agreement between them is rho 0.985–0.999: the unit moves the scale, not the
patient ordering.

`psbulk_props` is the **fraction of that sample's malignant cells with a
non-zero count**. Verified: `props × psbulk_cells` is an exact integer for every
entry, and `props > 0` exactly where `counts > 0`.

---

## 3. Cohort and test families

| | |
|---|---|
| Population | `Populations_with_pc_and_pb_wide == 'Malignant'`, 260 rows |
| Depth filter | `psbulk_cells >= 50` — 29 samples dropped |
| Retained | 231 samples / 203 patients |
| Patient-level rows | **first available biopsy per `Hospital.Code`** — 203 |
| Longitudinal | 25 patients with 2–3 biopsies, 53 samples |
| Platforms | MARS n=121, SPID n=82 (patient-level), pooled, `Method` tested, every core comparison repeated within each |
| Genes | 11,762 of 17,472 (count ≥ 5 in ≥ 10 samples), holding 99.8% of counts |

Four separate BH families, deliberately:

1. **The pre-specified family — 27 variables** (`CM.FAMILY`), fixed before any
   result was seen.
2. **The response panel — 14 definitions** (`CM.RESPONSE_PANEL`), corrected on
   its own. Only `general_response` and `resp_group` were pre-specified; the
   rest were added later, so folding them in would have inflated family 1. They
   overlap heavily — alternative readings of one follow-up, not independent
   tests.
3. **The positive-fraction family** — the same variables against % of cells
   expressing FCRL2. A second outcome, not extra tests on the first.
4. **The disease panel — 7 descriptors** (`CM.DISEASE_PANEL`). Only `stage` is
   in family 1; the rest are post-hoc re-cuts of the same annotation.

**NDMM is one category in every disease-stage comparison.** `Disease Stage`
code 5 (Naive_NDMM) is merged with code 2 (NDMM), and dyscrasia code 10 with
code 0. An earlier revision split naive from treated NDMM; it was dropped on
request, and the redundant `stage_detail` variable went with it. To restore the
split: give code 5 its own label in `STAGE_MAP` / `DYS_MAP`, add a matching
`LEVEL_ORDER` entry, and put the column back in `DISEASE_PANEL`.

Everything else — platform, depth, pairwise follow-ups, 1q dosage,
HP × proliferation, adjusted survival — is post-hoc and labelled as such in the
report.

**Per-drug exposure columns are excluded.** `Daratumumab`, `Lenalidomide`,
`Bortezomib`, `Auto-SCT` are coded `{NA, 1, 2}` with no zero level (Daratumumab
NA=181 / 2=66 / 1=13), so exposed cannot be told from unexposed without the
codebook. **If the codebook turns up, these are the cheapest win available** —
add them to `RESPONSE_PANEL` or a new treatment family.

Every panel prints the original `.obs` column it was read from; `CM.SOURCE` is
the mapping.

---

## 4. Findings

### Replicates CoMMpass independently

- **HP is the strongest single discriminator** — 87.9 vs 26.6 TMM-CPM, 1.69 log₂,
  q = 7.9e-4. CoMMpass found −1.75 log₂, p = 1.5e-25. Different cohort,
  different platform, same direction and magnitude.
- **1q gain is a second-order modifier, not gene dosage**, and only on an HP−
  background: log₂FC +1.05 (p = 6.3e-4) in HP−, −0.12 (p = 0.64) in HP+.
  CoMMpass: +0.77 (p = 1.8e-4) and null (p = 0.89). Near-identical.
  FCRL2 sits at the 92.8th percentile of 400 random off-1q genes — inside the
  null envelope — while true 1q dosage genes (CKS1B, PSMD4, IL6R, UCK2) clear it.
- **FCRL3 is the top named correlate** (rho = 0.42), 45 kb away at 1q23.1 —
  locus co-regulation, a sanity check on the signal, not biology.
- **Orthogonal to GPRC5D** (rho = −0.13, q = 0.07 within the three-pair set),
  and the pairwise scatters make the practical point: only **3 of 203 patients**
  are below the cut for both FCRL2 and GPRC5D, so the pair covers 98.5%. But
  FCRL2 rescues few patients on its own — 18 are FCRL2-positive / GPRC5D-
  negative, against 41 the other way. Against FCRL5 and CD38 the asymmetry is
  starker still (4 and 3 FCRL2-only). FCRL2 correlates positively with FCRL5
  (rho = 0.38) and CD38 (rho = 0.30) but not with GPRC5D.

### New here

- **Proliferation is the joint-strongest association** — 82.8 vs 25.4 TMM-CPM,
  q = 3.7e-4. Not testable in CoMMpass.
- **All three of HP, proliferation and 1q are independently associated.** The
  three-way cross (HP × proliferation × chr1q, 8 cells, every one n ≥ 13) gives
  an additive rank model in which each term stands on its own: HP p = 0.0025,
  proliferation p = 7.5e-5, 1q-amplified p = 0.0030. Omnibus Kruskal-Wallis
  across the cells p = 1.0e-6, epsilon-squared = 0.17. The cells span **16-fold**,
  from HP− / prolif-Low / 1q-amplified at **131.4** TMM-CPM down to
  HP+ / prolif-High / 1q-neutral at **8.3**.
  Within strata, 1q amplification raises FCRL2 clearly only on the HP− /
  proliferation-Low background (+0.92 log₂, p = 0.0011, n = 49/57); elsewhere
  the cells are small and the direction is unstable — it even reverses in
  HP+ / prolif-Low (−0.81 log₂, p = 0.74, n = 13/24). Consistent with the
  two-arm 1q analysis: a modifier that acts on a non-HP background, not dosage.
- **HP and proliferation are partly independent.** Associated with each other
  (Cramér's V = 0.25, p = 3.1e-4), but both survive an additive rank model
  (HP p = 0.002, proliferation p = 3.3e-4) with no interaction (p = 0.15). The
  2×2 cells run 99.0 → 63.9 → 74.5 → **13.2** TMM-CPM; the floor is HP+ *and*
  proliferative.
- **The B-lineage correlation is not gate contamination.** FCRL2 tracks the
  B-cell score (rho = 0.29, p = 2.4e-5) while T (−0.07), myeloid (−0.004) and NK
  (0.03) are flat, and the partial correlation holding every other lineage
  constant survives (rho = 0.24, p = 6.3e-4). Ambient RNA moves all contaminant
  lineages together; this moves one.
- **FCRL2 is expressed in far fewer malignant cells than any comparator** —
  median **4.6%** of cells, vs FCRL5 20.9%, GPRC5D 13.6%, CD38 24.1%,
  TNFRSF17 43.9%. Not a depth artefact (rho with `psbulk_cells` = −0.06,
  p = 0.38). **The most consequential result in the report**, and precisely what
  bulk CoMMpass could not see.

### Where it disagrees with CoMMpass

- **Not cleanly bimodal.** BIC prefers k=3 (547) over k=2 (733) over k=1 (767),
  against CoMMpass's clean 38 CPM / 59.5% split. The 15.0 TMM-CPM cut is a
  working threshold, not evidence of an on/off switch.
- **t(11;14) is not significant** (q = 0.64, n = 118) — CoMMpass's other
  headline. Same direction (101.5 vs 67.0 TMM-CPM), ~6× smaller cohort. Absence
  of evidence.
- **FCRL2 looks prognostic, then stops.** PFS HR 0.78 (p = 5.0e-4) unadjusted;
  0.85 adding proliferation; **0.90, p = 0.18 fully adjusted**. Proliferation
  alone carries HR 4.33 (p = 3.7e-8). FCRL2 marks the proliferative /
  advanced-disease axis rather than carrying independent prognostic information.
  CoMMpass found no association at all (HR 1.01) — consistent once the
  confounding is removed.
- **And the KM split depends heavily on where you cut it.** The Kaplan-Meier
  arms are now **split at the median** (71.8 TMM-CPM, 70 vs 70), which gives
  HR 0.66 and log-rank **p = 0.090** — not significant. The earlier split at the
  15.0 mixture cut (110 vs 30) gave HR 0.40 and p = 4.0e-4. Both are in the
  table. The threshold-free continuous Cox is unchanged either way
  (HR 0.78, p = 5.0e-4), so the effect is real but **concentrated in the
  low tail**: it is the ~30 patients with near-absent FCRL2 who progress
  early, not a gradient across the middle of the range. On OS neither split is
  significant (median p = 0.61, mixture p = 0.23).

### Coverage and stability

- At the 15.0 TMM-CPM cut: FCRL2 78.3%, GPRC5D 89.7%, FCRL5 96.6%, CD38 96.6%,
  TNFRSF17 99.5%.
- Among the 21 GPRC5D-negative patients, 85.7% are FCRL2-positive — but 90.5%
  are FCRL5-positive and 95.2% CD38-positive. **FCRL2 is not the best rescue
  partner on transcript grounds**, matching CoMMpass.
- Least stable of the five across repeat biopsies: 36% lost ≥2-fold (FCRL5 20%,
  CD38 16%, TNFRSF17 12%), 8% crossed below the cut. n = 25, descriptive only.

### Disease stage (§4a in the report)

Nothing here survives correction — the whole disease panel sits at q ≥ 0.33 —
but two things are worth knowing.

**`Disease Stage` mislabels 12 patients.** It has no code for AL amyloidosis,
solitary plasmacytoma or MGRS, so those patients are filed under a myeloma
stage: 5 NDAL and 1 NDSPC counted as **NDMM**, 5 RRAL as **RRMM**, 1 MGRS as
**SMM**. Use `dyscrasia` when the distinction matters and `dyscrasia_mm` for a
myeloma-only cohort. Every panel keyed on `stage` — including the one in the
pre-specified family — includes those 12.

**FCRL2 declines along the trajectory, weakly.** Spearman on the ordered rank
MGUS → SMM → NDMM → RRMM gives rho = −0.16, p = 0.051 (n = 152); medians 94.8 →
73.4 → 98.3 → 54.0 TMM-CPM, so it is not monotone — NDMM sits above SMM. On the
myeloma-only recut the trend weakens further (rho = −0.10, p = 0.23). Consistent
with FCRL2 tracking treatment burden and proliferation rather than stage itself.

The AL amyloidosis cells are tiny but striking in opposite directions: NDAL
median 128.6 TMM-CPM (n = 5), RRAL 2.9 (n = 5). Five patients each — noted, not
interpreted.

### Watch-outs

- 6 of the top 40 negative correlates are ribosomal against ~0.8% expected — a
  mild compositional signal survives TMM. Not the 8/10 the CoMMpass TPM edition
  had, but do not read the negative tail as clean biology.
- Annotation is thin: ISS n=63, R-ISS n=62, Cyto_Risk n=114, sex n=134 of 203.
  Every panel states its own n.
- Platform is pooled. `Method` does not predict FCRL2 (p = 0.82), medians 64.7
  (MARS) vs 62.4 (SPID), and the Sensitivity section repeats every core
  comparison within each.

### Standing caveats

Transcript, not surface protein. Says nothing about normal memory-B-cell
expression — the safety-critical question for FCRL2, not addressable from the
malignant gate alone. All associations are observational and exploratory;
PFS/OS clocks run from biopsy in a cohort mixing MGUS through RRMM.

---

## 5. Report construction

- **Analysis → JSON → report.** The JSONs are the contract; restyling never
  re-runs statistics, and they double as a machine-readable record of every
  number on the page.
- **Palette** is the dataviz skill's reference categorical set (`--s1`..`--s8`),
  selected separately for light and dark. Validated with the skill's six checks
  in both modes via a Python port of `validate_palette.js` (no `node` on this
  machine): worst adjacent CVD ΔE 9.1 light / 8.4 dark against an 8.0 target,
  worst adjacent normal-vision ΔE 19.6 / 19.3 against a 15.0 floor. Bar and line
  charts sit on the **adjacent** pairlist, which this order passes; the
  all-pairs three-slot cap applies only to scatter forms, and none here uses
  more than three hues. Three light-mode hues fall below 3:1 on the card
  surface, so the relief rule applies — every chart ships direct labels and a
  table view.
- **Distribution charts plot log1p on a linear axis** so zeros are handled
  honestly; tooltips back-transform. Individual patients always sit behind the
  box. Significance brackets compare **neighbouring groups only** and are
  unadjusted — in a median-sorted chart neighbours are the most similar pairs by
  construction, so expect many non-significant ones.
- **Compact group plots.** `bs()` in `mars_fcrl2_make_report.py` sizes the canvas
  from the level count (~78 px per band; 250×317 for two groups) rather than
  stretching a fixed width, laid out in a responsive `.grid2`. The Benchmark
  section keeps the full-width CoMMpass shapes.
- **Box-plot y axes carry full-ink, larger type.** `boxstrip()` emits
  `class="ch bx"`, and `.ch.bx .tick` / `.ch.bx .axlab` override the recessive
  CoMMpass axis styling to `var(--text-primary)` at 12.5 / 13.5 px. Scoped to
  box plots deliberately — the landscape, sweep and bar charts keep the muted
  axis look, so the two reports still read as a pair.
- **Every chart carries left and bottom spines** (`.axis`), painted with
  `var(--text-primary)` rather than literal `#000` so they survive dark mode; in
  light mode that token is `#0d1117`, i.e. effectively black.
- **"Hyperdiploid" appears nowhere** — everything is `HP`, `HP+`, `HP−`,
  substituted in the analysis layer so it flows through the JSONs.
- **The Distribution section carries no model.** The mixture fit and BIC were
  removed from the page; the 15.0 TMM-CPM cut is still computed in
  `mars_fcrl2_analysis.py` and recorded in the JSON, and is now quoted as a
  threshold rather than argued for. **Deleting the mixture fit from the analysis
  would break the cut**, which coverage, survival and trajectories all use.
- Compact cards in a grid share one combined table rather than repeating a
  two-row table each, so the verifier checks table availability at **section**
  scope and captions per card.

### The Kaplan-Meier split

**The KM arms use the median of the patients in each endpoint, not the
positivity cut.** The mixture boundary is a *targetability* threshold — it
answers "would this patient be selected for therapy" — and at 15.0 TMM-CPM it
splits the survival set about 4:1, which is a poor basis for a survival
contrast and rests on a mixture fit BIC did not favour. The median gives
balanced arms and needs no fit. The mixture split is kept as a labelled
sensitivity row in the same table, with a hazard ratio on both, because the two
disagree and the disagreement is the finding. Coverage, combination and
trajectory panels still use the mixture cut, which is the right threshold for
those questions.

### Target-vs-target scatters

`cor['pairs']` holds FCRL2 against GPRC5D, FCRL5 and CD38 — points, Spearman and
Pearson, and the four co-positivity quadrant counts at the positivity cut. The
panels follow the CoMMpass `scat()` convention: **both axes carry the same
quantity on the same log1p scale over the same range, and the plot area is
square**, so one log unit spans identical pixels horizontally and vertically and
the diagonal is the line of equal expression. Dashed lines mark the cut, and
points are coloured by HP status. BH across the three pairs only.

### The correlation matrix

`cor['heatmap']` in `mars_fcrl2_results.json` holds the full 21 × 21 Spearman
matrix, BH-corrected across the 210 unique off-diagonal pairs. The heat map uses
the reference palette's **diverging** pair — `--q1..q7` blue for negative,
`--dmid` neutral grey, `--n1..n7` red for positive — on a fixed −1 … +1 scale so
the legend means what it says. Both ramps are re-stepped for dark mode such that
step 7 is the strongest in either theme, so no per-theme branching is needed in
`div_color()`. Change `NTOP` in `mars_fcrl2_analysis.py` to widen or narrow it.

### The 16 checks

`mars_fcrl2_verify_report.py` covers tag balance, CSS-variable resolution, every
mark resolving to a fill or stroke (inline **or** via a painted class), both
dark-mode routes, body background, caption completeness, table availability,
anchor resolution, self-containment, non-finite coordinates, negative
dimensions, marks inside their own viewBox, and **label collisions** (check 16 —
estimates each `<text>` box from its class font-size and anchor, then looks for
overlap between labels sharing a baseline). It is **rotation-aware**: the heat
map's column labels are rotated −45°, so the test works in each label's own
frame and compares perpendicular separation between parallel baselines rather
than assuming everything sits horizontally.

Two real bugs came from these rather than from reading the page: percentages fed
into a log1p-scaled canvas put 1,133 marks off-screen, and the cut-off-sweep end
labels stacked where several FCRLs bottom out at 0% (`c2()` now de-collides them
to a 13 px gap with a leader line).

### Determinism

`mars_fcrl2_check_determinism.sh` builds twice under different
`PYTHONHASHSEED`s and requires byte-identical output. This is a gate, not a
habit: the platform-sensitivity table once built its order from a **set**
intersection and sorted on a key with ties, so the page differed between runs on
identical inputs. Any ordering derived from a set needs a total sort key — add
the name as a tiebreaker.

---

## 6. Open threads, roughly by value

1. **Per-cell FCRL2 within patients.** The 4.6% positive fraction is the
   headline; the cell-level object would show whether those cells form a
   distinct state and whether they co-express GPRC5D or FCRL5. `psbulk_props`
   gives the per-patient fraction but not the within-patient structure.
2. **Specificity across the TME populations.** The object carries `Normal_PC`,
   `B`, `B_Pro` and 13 other gates. FCRL2 in normal B cells from the *same*
   samples is the closest thing to a normal-tissue readout available here, and
   it is the safety-critical gap. Scoped out of this round; cheap to add.
3. **Is the 4.6% depth-limited or real?** Downsample the deepest samples to the
   shallowest and re-measure.
4. **The drug codebook**, to restore per-drug exposure (see §3).
5. **t(11;14) with more patients**, ideally pooled with the CoMMpass result.
6. **`Best Response` deserves a closer look** — q = 0.037 across 8 ordered
   levels, but VGPR (144.5) sits above sCR (104.4), so the trend is not
   monotone. Small cells (sCR n=6, CR n=5).

---

## 7. Decisions not to silently undo

1. **Cohort is first-available biopsy per patient**, not first *treatment-naive*
   biopsy. Unlike CoMMpass there is no clean visit-1 definition here, so the
   cohort mixes naive and treated patients — this is why disease stage and
   prior lines matter as covariates.
2. **CPM in the Benchmark, TMM-CPM everywhere else, TPM nowhere.** See §2.
3. **Three separate BH families.** See §3.
4. **Drug exposure columns excluded.** See §3.
5. **`chr1_q_call` is the 1q variable**, not `chr10_q_call` — FCRL2 is at 1q23.1.
6. **Both platforms pooled**, with `Method` tested and every core comparison
   repeated within each. Not silently restricted to MARS.
