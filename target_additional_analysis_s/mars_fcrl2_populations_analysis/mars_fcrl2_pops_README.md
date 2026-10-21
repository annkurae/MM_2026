# FCRL2 across bone-marrow populations — MARS/SPID pseudobulk

Technical record. Results and interpretation live in the report, not here.

Companion to `../mars_fcrl2_target_analysis/` (malignant gate only). That report
profiles FCRL2 between patients within one gate; this one profiles it across the
17 sorted gates in the same object — open thread #2 in that report's README.

| | |
|---|---|
| **Report** | `mars_fcrl2_pops_report.html` — 15 sections, self-contained |
| **Mode** | EDA with interpretation: every card states cohort / unit / test / statistic; each section carries a lead and a reading; §15 states scope and limits |
| **Source** | `data/processed/pseudobulk_PC_and_TME_gates_restricted_normalisations_v_20250306.h5ad` |
| **Cohort** | 340 patients, 433 samples, 17 gates, 1,736 patient-level rows, 13,264 genes |
| **Units** | **CPM** cross-gate; **TMM-CPM (within-gate factors)** within-gate. TPM nowhere. |

Frozen checksums (md5), verified byte-identical under two `PYTHONHASHSEED`s:

```
d6f551291a130b26209245088bc8c3d2  mars_fcrl2_pops_results.json
4416f2cd71ed875e9fe5d28f317f7702  mars_fcrl2_pops_report.html
```

Environment: `cell2cell_env` is **the only env on this machine that works** — the
one with `anndata` + `statsmodels` + `sklearn` together. `MM_env_3` cannot read
this file at all (`h5py` broken against system OpenSSL); `MM_env_2`'s anndata is
too old for the `uns/log1p` encoding.

---

## 1. Running it

```bash
PY=/home/projects/amit/annaku/miniconda3/envs/cell2cell_env/bin/python
$PY mars_fcrl2_pops_common.py       # -> mars_fcrl2_pops_cache.npz     ~5 min
$PY mars_fcrl2_pops_analysis.py     # -> mars_fcrl2_pops_results.json  ~2 min
$PY mars_fcrl2_pops_make_report.py  # -> mars_fcrl2_pops_report.html   seconds
$PY mars_fcrl2_pops_verify_report.py   # 30 structural checks; exits 1 on failure
```

Iterating on presentation only? Re-run the last two — the JSON is the contract
between analysis and rendering.

```bash
bash mars_fcrl2_pops_check_determinism.sh   # two full builds, ~12 min
```

Last run: **passed**, both builds byte-identical.

Scripts resolve paths from `Path(__file__)`, so they run from any cwd.

**Delete `mars_fcrl2_pops_cache.npz` to force a rebuild after editing
`mars_fcrl2_pops_common.py`** — nothing else invalidates it automatically. The
cache is ~177 MB (CPM, within-gate TMM, raw counts and `psbulk_props` for every
row). If a build is interrupted mid-write the cache is left truncated and the
next run fails with `BadZipFile`; delete it and rebuild. Note that
`$PY analysis.py | tail` masks that failure, because the pipe returns `tail`'s
exit status — use `set -o pipefail` when chaining.

| File | Role |
|---|---|
| `mars_fcrl2_pops_common.py` | Gates, tiers, gene filter, CPM, within-gate TMM, gate sets, variable family, `SOURCE` map |
| `mars_fcrl2_pops_analysis.py` | All statistics → `mars_fcrl2_pops_results.json` |
| `mars_fcrl2_pops_svg.py` | Chart primitives, ported from the malignant report + a new `heatmap()` |
| `mars_fcrl2_pops_style.css` | Stylesheet, lifted unchanged from the malignant report |
| `mars_fcrl2_pops_make_report.py` | Builds the HTML from the JSON |
| `mars_fcrl2_pops_verify_report.py` | 30 structural checks on the built HTML |
| `mars_fcrl2_pops_check_determinism.sh` | Two builds under different hash seeds |
| `mars_fcrl2_pops_cache.npz` | Derived; safe to delete |

---

## 2. The two units — read before changing anything

Normalisation reasoning carries over from the malignant report unchanged: CPM and
TMM are **recomputed from the integer `counts` layer**, because the stored `CPM`
layer was normalised over a larger gene set (rows sum to 630k–860k, not 1e6) and
the stored `TPM` layer applies a transcript-length correction that is meaningless
for 3′-end UMI data. **TPM is used nowhere.**

The **new** decision here is TMM. TMM assumes most genes are unchanged between the
samples compared. That holds between two patients' malignant cells; it is false
between a T cell and a plasma cell, where a global TMM would absorb lineage
biology into the normalisation factors. So:

| Comparison | Unit |
|---|---|
| Across gates | **plain CPM** — library share |
| Between patients *within* one gate | **TMM-CPM**, factors computed inside that gate alone |

`tmm` in the cache is the second of these. **It is not comparable across gates.**
Every panel in the report names which unit it uses.

The gene filter (`count >= 5 in >= 10 rows`) is applied **jointly across all
gates**, so all gates share one gene universe and library share means the same
thing in each. A per-gate filter would make CPM incomparable between gates.

---

## 3. Cohort and tiers

| | |
|---|---|
| Gates | all 17 in `Populations_with_pc_and_pb_wide` |
| Depth floor | 20 cells — dropped 0 rows; every row already cleared it |
| Tier A | `psbulk_cells >= 50` — 1,187 patient-level rows. Carries every corrected test. |
| Tier B | 20–49 cells — 549 rows. Descriptive only, never in a family. |
| Patient-level rows | first available biopsy per (`Hospital.Code`, gate), ties broken by depth |
| Longitudinal | 64 patients with repeat biopsies |
| Genes | 13,264 of 17,472, holding 99.93% of counts |

**Cross-gate counts are quoted over 15 gates, not 17.** `DC_IRF8` (2 tier-A
patients) and `Mega` (1) are excluded from every denominator while still
appearing in the cohort and landscape tables. `MIN_GATE_N = 3` in the analysis is
the switch.

### Gate sets

Defined in `mars_fcrl2_pops_common.py` and used throughout:

| Constant | Members |
|---|---|
| `ONLINEAGE_GATES` | Malignant, Normal_PC, Normal_Pb, Interm, B, B_Pro |
| `TME_GATES` | T_Naive, T_Effector, NK, Mo, Mf, Myeloid_Pro, DC_IRF8, pDC, Mast, Mega, Fibro |
| `FOCUS_POPS` | Malignant, Normal_PC, B — the three gates carrying within-gate statistics |

**Specificity and window numbers are computed against `TME_GATES`.** The
on-lineage contrast is computed separately and reported in its own panel. See
§8, decision 10.

---

## 4. Test families

Four BH families, fixed before any result was seen:

1. **F1 cross-population** — each gate vs the B-cell gate, 14 tests.
2. **F2 within-Malignant** — the 12 pre-specified variables in `CM.FAMILY`.
3. **F3 within-Normal_PC** — the same 12.
4. **F4 within-B** — the same 12.

F2/F3/F4 are corrected **separately**: the same variable in two different tissues
is two questions, not one question tested twice.

Everything else — the benchmark, the window, the paired contrasts, the coupling,
the correlates, longitudinal drift, the coverage sweep and the depth diagnostics
— is descriptive or post-hoc, and labelled so on its own card.

**Scoped out by the user:** archetype (`arch`) and proliferation
(`prolif_high_0.1`), annotated on malignant rows only; and survival, which the
malignant report already covered.

---

## 5. Analysis sections

| § | Content | Unit |
|---|---|---|
| 1 | Summary | — |
| 2 | Overview panels: myeloma target panel and FCRL1–6, three gates, box + jittered strip | log1p(CPM) |
| 3 | Cohort, depth, tiers, normalisation | cells / counts |
| 4 | Gate-identity QC: 20 lineage markers × gate heatmap | CPM |
| 5 | FCRL2 landscape across gates + F1 tests vs B gate | CPM |
| 6 | Detection vs depth: Poisson counterfactual, depth correlation, tier A/B compare | counts, CPM |
| 7 | Comparator benchmark: breadth and specificity index | CPM |
| 8 | Margin vs `TME_GATES`; off-lineage leakage; on-lineage contrast | CPM |
| 9 | Paired within-patient contrasts across 6 gate pairs | CPM |
| 10 | Patient-level coupling between compartments | CPM |
| 11 | Within-gate clinical/molecular associations (F2–F4) | TMM-CPM |
| 12 | Transcriptome correlates + compositional diagnostic | TMM-CPM |
| 13 | Longitudinal drift, expressing gates only | CPM |
| 14 | Coverage cut-off sweep | CPM |
| 15 | Interpretation, scope and limits | — |

§2 uses `panelstrip()` in `mars_fcrl2_pops_svg.py`: one row per gene, one
sub-row per gate (Malignant / Normal_PC / B). Every patient is drawn as a dot
placed by `_swarm()`, a deterministic beeswarm that gives each point its own
slot so none is hidden by overplotting; the IQR box is **unfilled** for the same
reason, with a median rule and 5–95% whiskers. Canvas is square (`square=True`
sizes sub-row height from the width) and authored at 760 px to match the
`.ch { max-width: 760px }` cap, so it renders 1:1 and the dots keep their
authored radius. Genes are ordered by malignant median. **The unit is log1p(CPM), not log TMM** — the reference figure this
layout came from used log TMM, but cross-gate TMM is invalid here (§2 above);
the gate ordering is unaffected. `FCRL_FAMILY` and `OVERVIEW_POPS` in
`mars_fcrl2_pops_common.py` control the contents.

The §6 counterfactual is the load-bearing method for the specificity claim: given
each gate's own library size, the Poisson-expected number of samples that would
show a non-zero count *if* the gate expressed FCRL2 at the B-cell median, against
the number observed.

---

## 6. Report construction

- **Analysis → JSON → report.** The JSON is the contract; restyling never re-runs
  statistics, and it doubles as a machine-readable record of every number.
- **Styling lifted unchanged** from the malignant report so the two read as one
  pair — same palette (`--s1..--s8`, CVD-validated there), same box/strip
  anatomy, same card and caption grammar.
- **New primitive: `heatmap()`** in `mars_fcrl2_pops_svg.py`. Discrete sequential
  ramp (`--q1..--q7`), **shaded within each row** because genes differ by orders
  of magnitude and a shared scale would flatten every low-abundance row. Every
  cell prints its own number, so the ramp is redundant encoding and the chart
  survives CVD and greyscale.
- **Distribution charts plot log1p on a linear axis** so zeros are handled
  honestly; tooltips back-transform.
- **Gate names are abbreviated in the 15-band landscape chart only**
  (`POP_SHORT`). At 980 px, 15 bands give ~60 px each and full names collide —
  check 21 caught this. Full names everywhere else.
- **Longitudinal is restricted to gates with a non-zero median.** In a gate whose
  median is zero, "median log₂(last/first) = 0.00" is arithmetic on two zeros.
- **The compositional diagnostic sits above the correlate charts**, not below
  them, because it governs whether those charts should be read at all.

### The 30 checks

`mars_fcrl2_pops_verify_report.py` covers tag balance, CSS-variable resolution,
mark painting, both dark-mode routes, body background, caption completeness,
anchor resolution, self-containment, non-finite coordinates, negative dimensions,
marks inside their own viewBox, template leakage, heatmap cell fills,
lead-per-section, unit declaration, table headers, tier-B labelling, **label
collisions** (check 21, ported from the malignant report's check 16) and
**rotated heatmap header overflow** (check 22).

Check 21 caught a real bug: four colliding label pairs in the landscape chart.

---

## 7. Bugs found and fixed during this build

Both would have produced quietly wrong output.

1. **The FISH columns are strings, not 0/1.** `t(11:14)` and `del(17p)` are
   stored as `'Yes'`/`'No'`/`'NA'`. The malignant report's `_yesno()` coerces
   numerically first, which nulls the entire column **silently** — both variables
   came back untestable on the first run here. `_yesno()` in
   `mars_fcrl2_pops_common.py` now handles both encodings.
   **The malignant report may have the same latent problem — worth checking.**
2. **Two gate denominators.** Cross-gate counts were computed over 17 gates while
   the prose said 15, so "non-zero in all 17 gates" sat two paragraphs from
   "6 of 15". `MIN_GATE_N` now fixes one analysable set for the whole report.

---

## 8. Decisions not to silently undo

1. **Two tiers, not one threshold.** A uniform ≥50-cell cut would keep 2 of 26
   DC_IRF8 and 1 of 7 Mega rows — deleting the rare gates rather than testing
   them. Tier A carries every corrected test; tier B is descriptive only.
2. **All 17 gates carried**, including the ones where FCRL2 is absent.
3. **CPM across gates, within-gate TMM inside them, TPM nowhere.** See §2. Do not
   "harmonise" onto one unit — the difference follows from what TMM assumes.
4. **Gene filter applied jointly across gates**, never per gate. See §2.
5. **Cross-gate counts over the 15 analysable gates** (`MIN_GATE_N = 3`). See §3.
6. **Four separate BH families**, F2/F3/F4 corrected per gate. See §4.
7. **Cohort is first-available biopsy per patient per gate**, matching the
   malignant report so the two line up patient-for-patient. The cohort therefore
   mixes treatment-naive and treated patients.
8. **Archetypes and survival are out of scope** — excluded by the user.
9. **The compositional warning sits above the correlate charts.**
10. **Specificity and window are computed against `TME_GATES`**, with the
    on-lineage contrast reported separately and never folded into a margin.
    B-lineage expression is expected for this target class (FCRL5 behaves the
    same way). An earlier draft treated B-cell expression as a disqualifying
    finding; the user corrected that framing. **Do not reintroduce it.**

---

## 9. Open threads

1. **Per-cell FCRL2 in normal B cells** — the pseudobulk cannot distinguish
   uniform expression from a positive minority, and the malignant report found
   FCRL2 in a median of only ~4.6% of malignant cells.
2. **Peripheral-blood and extramedullary B cells.** Every gate here is marrow.
3. **Single-cell co-expression of FCRL2 and GPRC5D** — orthogonal at pseudobulk
   level, which is a precondition for a combination but not evidence for one.
4. **Confirm the `_yesno` bug in the malignant report** (§7.1) and re-run its
   FISH panel if affected.
5. **Deconvolve the malignant / normal-PC coupling** from possible gate
   bleed-through, using doublet and ambient-RNA diagnostics on the cell-level
   object.
6. **Protein-level validation** in the B compartment — flow or CITE-seq.
