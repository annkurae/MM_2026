# -*- coding: utf-8 -*-
"""FCRL2 across the 17 MARS/SPID bone-marrow gates -> mars_fcrl2_pops_results.json.

Analysis only. Nothing here knows about HTML; the JSON is the contract with
mars_fcrl2_pops_make_report.py and doubles as a machine-readable record of every
number on the page.

MULTIPLE TESTING -- four separate BH families, decided before any result was
seen (see README):

  F1  cross-population : each non-B-lineage gate vs the B-cell gate, on the
                         tier-A patient-level cohort.  16 tests.
  F2  within-Malignant : the 12 pre-specified variables in FAMILY.
  F3  within-Normal_PC : the same 12 variables.
  F4  within-B         : the same 12 variables.

F2/F3/F4 are corrected separately: the same variable in two different tissues is
two questions, not one question tested twice.

Everything else -- the depth-confounding checks, the comparator benchmark, the
paired contrasts, the transcriptome-wide correlations, longitudinal drift and
the coverage sweep -- is descriptive or post-hoc and is labelled as such in the
report. Tier-B (20-49 cell) rows never enter a corrected family.
"""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import mars_fcrl2_pops_common as CM

HERE = Path(__file__).resolve().parent
OUT = HERE / 'mars_fcrl2_pops_results.json'
T = CM.TARGET


# ---------------------------------------------------------------- helpers
def bh(pvals):
    """Benjamini-Hochberg. NaNs pass through as NaN and are not counted."""
    p = np.asarray(pvals, dtype=float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def fin(x):
    """JSON-safe float."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def desc(v):
    v = np.asarray([x for x in np.asarray(v, dtype=float) if math.isfinite(x)])
    if len(v) == 0:
        return dict(n=0, median=None, q1=None, q3=None, mean=None,
                    min=None, max=None, p5=None, p95=None)
    return dict(n=int(len(v)), median=fin(np.median(v)),
                q1=fin(np.percentile(v, 25)), q3=fin(np.percentile(v, 75)),
                mean=fin(v.mean()), min=fin(v.min()), max=fin(v.max()),
                p5=fin(np.percentile(v, 5)), p95=fin(np.percentile(v, 95)))


def l1p(v):
    return list(np.log1p(np.asarray(v, dtype=float)))


def cliffs_delta(a, b):
    """Non-parametric effect size, from the Mann-Whitney U. -1..1."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0:
        return None
    try:
        u, _ = stats.mannwhitneyu(a, b, alternative='two-sided')
    except ValueError:
        return None
    return fin(2 * u / (len(a) * len(b)) - 1)


def log2fc(a, b, eps=1.0):
    """log2 of median ratio, pseudocount 1 so zero medians stay finite."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0:
        return None
    return fin(np.log2((np.median(a) + eps) / (np.median(b) + eps)))


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 6 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return None, None, int(ok.sum())
    r, p = stats.spearmanr(x[ok], y[ok])
    return fin(r), fin(p), int(ok.sum())


# ---------------------------------------------------------------- load
D = CM.load()
obs, cpm, tmm, cnt, prop = D['obs'], D['cpm'], D['tmm'], D['cnt'], D['prop']
genes, base, qc = D['genes'], D['base'], D['qc']

BASE = obs.loc[base]                       # one row per patient per population
A = BASE.index[BASE['tier'] == 'A']        # tier A: headline
B_ = BASE.index[BASE['tier'] == 'B']       # tier B: descriptive only
POPS = [p for p in CM.POP_ORDER if p in set(obs['pop'])]

R = {'meta': {}, 'qc': qc}
R['meta'] = dict(
    target=T,
    source=str(CM.H5AD.relative_to(CM.REPO)),
    populations=POPS,
    pop_label=CM.POP_LABEL, pop_short=CM.POP_SHORT,
    pop_lineage=CM.POP_LINEAGE,
    lineage_order=CM.LINEAGE_ORDER,
    focus_pops=CM.FOCUS_POPS,
    mm_targets=CM.MM_TARGETS, b_targets=CM.B_TARGETS,
    comparators=CM.COMPARATORS,
    fcrl_family=CM.FCRL_FAMILY, overview_pops=CM.OVERVIEW_POPS,
    gate_markers=[[g, r] for g, r in CM.GATE_MARKERS],
    family=[list(f) for f in CM.FAMILY],
    source_cols=CM.SOURCE,
    families=dict(
        F1='cross-population: each gate vs B-cell gate (16 tests)',
        F2='within-Malignant: 12 pre-specified variables',
        F3='within-Normal_PC: 12 pre-specified variables',
        F4='within-B: 12 pre-specified variables'),
)


# Gates with at least MIN_GATE_N tier-A patients. Every cross-gate COUNT in the
# report (breadth, specificity, "zero in N gates") is computed over this set:
# DC_IRF8 (n=2) and Mega (n=1) cannot support a claim in either direction, and
# letting them into a denominator silently changes what "all gates" means from
# one sentence to the next. They still appear in the cohort table and the
# landscape table, flagged.
MIN_GATE_N = 3


def ix(pop, tier='A', frame=BASE):
    m = frame['pop'] == pop
    if tier:
        m &= frame['tier'] == tier
    return frame.index[m]


ANALYSABLE = [p for p in POPS if len(ix(p, 'A')) >= MIN_GATE_N]
R['meta']['analysable_gates'] = ANALYSABLE
R['meta']['min_gate_n'] = MIN_GATE_N
R['meta']['expressing_gates'] = [
    p for p in ANALYSABLE if cpm.loc[ix(p, 'A'), T].median() > 0]


# ================================================================ S1 cohort
print('S1 cohort')
coh = []
for p in POPS:
    iA, iB = ix(p, 'A'), ix(p, 'B')
    allrows = obs.index[obs['pop'] == p]
    coh.append(dict(
        pop=p, label=CM.POP_LABEL[p], lineage=CM.POP_LINEAGE[p],
        n_rows_all=int(len(allrows)),
        n_patients_all=int(obs.loc[allrows, 'patient'].nunique()),
        n_base_A=int(len(iA)), n_base_B=int(len(iB)),
        cells=desc(obs.loc[allrows, 'cells']),
        lib=desc(obs.loc[allrows, 'lib_filtered']),
        method=dict(obs.loc[allrows, 'Method'].value_counts().items()),
    ))
R['cohort'] = dict(
    rows=coh,
    n_patients=int(BASE['patient'].nunique()),
    n_base_A=int(len(A)), n_base_B=int(len(B_)),
    n_repeat_rows=int(len(obs) - len(BASE)),
    n_patients_multi=int((obs.groupby('patient')['sample'].nunique() > 1).sum()),
)

# ================================================================ S1b overview
# Per-patient distributions for the two overview panels at the top of the
# report. Unit is log1p(CPM) -- the report's cross-gate unit. Cross-gate TMM is
# not valid (see common.py), so it is not offered here even though the
# reference figure used it.
print('S1b overview panels')
ov = {}
for name, gl in (('targets', CM.MM_TARGETS), ('fcrl_family', CM.FCRL_FAMILY)):
    rows = []
    for gn in gl:
        if gn not in genes:
            continue
        e = dict(gene=gn, by_pop={})
        for p in CM.OVERVIEW_POPS:
            i = ix(p, 'A')
            if len(i) == 0:
                continue
            v = cpm.loc[i, gn].values
            e['by_pop'][p] = dict(
                n=int(len(i)),
                log1p_points=[fin(x) for x in np.log1p(v)],
                median=fin(np.median(v)),
                median_log1p=fin(np.median(np.log1p(v))),
                q1=fin(np.percentile(v, 25)), q3=fin(np.percentile(v, 75)),
                det=fin((cnt.loc[i, gn] > 0).mean()))
        # Where this gene actually peaks across ALL analysable gates. Without
        # it, a gene that is simply not a B-lineage gene (FCRL6 is a T/NK
        # receptor) shows as a flat zero row and reads like a missing value.
        allmed = {p: float(cpm.loc[ix(p, 'A'), gn].median()) for p in ANALYSABLE
                  if len(ix(p, 'A'))}
        top = max(allmed, key=allmed.get) if allmed else None
        e['top_gate_overall'] = top
        e['top_gate_median'] = fin(allmed.get(top))
        e['n_gates_nonzero'] = int(sum(v > 0 for v in allmed.values()))
        e['flat_in_panel'] = all(
            (e['by_pop'].get(p, {}).get('median') or 0) == 0
            for p in CM.OVERVIEW_POPS)
        rows.append(e)
    # order genes by malignant median, descending -- fixed, not data-dependent
    # on anything that ties, and the gene name breaks any tie.
    rows.sort(key=lambda e: (-(e['by_pop'].get('Malignant', {}).get('median') or 0),
                             e['gene']))
    ov[name] = rows
R['overview'] = dict(panels=ov, pops=CM.OVERVIEW_POPS, unit='CPM',
                     note='Per-patient distributions, tier A, one row per '
                          'patient per gate. Unit is log1p(CPM), the '
                          'cross-gate unit used throughout this report.')

# ================================================================ S2 gate QC
print('S2 gate identity')
mk = [(g, role) for g, role in CM.GATE_MARKERS if g in genes]
gq = []
for g, role in mk:
    row = dict(gene=g, role=role, by_pop={})
    for p in POPS:
        i = ix(p, 'A')
        if len(i) == 0:
            continue
        row['by_pop'][p] = dict(median=fin(cpm.loc[i, g].median()),
                                det=fin((cnt.loc[i, g] > 0).mean()),
                                n=int(len(i)))
    # which gate has the highest median for this marker?
    med = {p: v['median'] for p, v in row['by_pop'].items() if v['median'] is not None}
    row['argmax'] = max(med, key=med.get) if med else None
    gq.append(row)
R['gate_qc'] = dict(markers=gq, missing=qc.get('markers_missing', []),
                    note='Median CPM, tier A, one row per patient per gate.')

# ================================================================ S3 landscape
print('S3 landscape')
land = []
for p in POPS:
    for tier in ('A', 'B'):
        i = ix(p, tier)
        if len(i) == 0:
            land.append(dict(pop=p, tier=tier, n=0))
            continue
        c = cpm.loc[i, T].values
        land.append(dict(
            pop=p, tier=tier, n=int(len(i)),
            cpm=desc(c), log1p_points=[fin(x) for x in l1p(c)],
            det_samples=fin((cnt.loc[i, T] > 0).mean()),
            counts=desc(cnt.loc[i, T].values),
            prop=desc(prop.loc[i, T].values * 100),
            cells=desc(obs.loc[i, 'cells'].values),
            lib=desc(obs.loc[i, 'lib_filtered'].values),
        ))
R['landscape'] = dict(rows=land, unit='CPM',
                      note='Cross-population unit is plain CPM. TMM is not '
                           'valid between cell types; see methods.')

# Kruskal-Wallis across all tier-A gates, then F1: every gate vs the B gate.
grp = {p: cpm.loc[ix(p, 'A'), T].values for p in POPS if len(ix(p, 'A')) >= 3}
kw = stats.kruskal(*grp.values()) if len(grp) > 2 else None
ref = 'B'
f1 = []
for p in POPS:
    if p == ref:
        continue
    a, b = grp.get(p), grp.get(ref)
    if a is None or b is None or len(a) < 3:
        f1.append(dict(pop=p, n=int(len(ix(p, 'A'))), p=None, q=None,
                       skipped='fewer than 3 tier-A patients'))
        continue
    try:
        _, pv = stats.mannwhitneyu(a, b, alternative='two-sided')
    except ValueError:
        pv = np.nan
    f1.append(dict(pop=p, n=int(len(a)), n_ref=int(len(b)),
                   median=fin(np.median(a)), median_ref=fin(np.median(b)),
                   log2fc=log2fc(a, b), delta=cliffs_delta(a, b), p=fin(pv)))
qs = bh([r.get('p') for r in f1])
for r, q in zip(f1, qs):
    r['q'] = fin(q)
R['cross_pop_tests'] = dict(
    reference=ref, family='F1', n_tests=int(sum(r.get('p') is not None for r in f1)),
    kruskal_H=fin(kw.statistic) if kw else None,
    kruskal_p=fin(kw.pvalue) if kw else None,
    kruskal_k=len(grp), rows=f1,
    note='Mann-Whitney vs the B-cell gate, BH-corrected across the 16 gates. '
         'Tier A only. Patients contribute to several gates, so these are not '
         'independent samples of patients -- they are independent gates within '
         'a shared patient set. Treat as descriptive ranking, not inference '
         'about patients.')

# ================================================================ S4 depth
print('S4 depth / detection')
# Is a zero a true zero, or a gate too shallow to see the gene? For each gate,
# what would we expect to observe if FCRL2 were expressed there at the level
# seen in B cells? Poisson on the gate's own library size.
bmed = float(np.median(cpm.loc[ix('B', 'A'), T].values))
mmed = float(np.median(cpm.loc[ix('Malignant', 'A'), T].values))
pw = []
for p in POPS:
    i = ix(p, 'A')
    if len(i) == 0:
        continue
    L = obs.loc[i, 'lib_filtered'].values
    obs_cnt = cnt.loc[i, T].values
    for name, level in (('B-cell level', bmed), ('malignant level', mmed)):
        lam = level * L / 1e6
        pw.append(dict(
            pop=p, scenario=name, level_cpm=fin(level), n=int(len(i)),
            med_lib=fin(np.median(L)),
            exp_counts_median=fin(np.median(lam)),
            exp_n_detected=fin(np.sum(1 - np.exp(-lam))),
            obs_n_detected=int((obs_cnt > 0).sum()),
            obs_med_counts=fin(np.median(obs_cnt)),
        ))
# within-gate correlation of expression with depth
dep = []
for p in POPS:
    i = ix(p, 'A')
    if len(i) < 8:
        continue
    r_c, p_c, n_c = spearman(obs.loc[i, 'cells'], cpm.loc[i, T])
    r_l, p_l, _ = spearman(obs.loc[i, 'lib_filtered'], cpm.loc[i, T])
    r_d, p_d, _ = spearman(obs.loc[i, 'cells'], (cnt.loc[i, T] > 0).astype(float))
    dep.append(dict(pop=p, n=n_c, rho_cells_cpm=r_c, p_cells_cpm=p_c,
                    rho_lib_cpm=r_l, p_lib_cpm=p_l,
                    rho_cells_detect=r_d, p_cells_detect=p_d))
R['depth'] = dict(power=pw, corr=dep, b_median_cpm=fin(bmed),
                  malignant_median_cpm=fin(mmed),
                  note='Poisson expectation under the counterfactual that the '
                       'gate expressed FCRL2 at the stated CPM. Compares what '
                       'would be seen against what is seen.')

# tier A vs tier B agreement, per gate -- does the depth cut change the picture?
tab = []
for p in POPS:
    iA, iB = ix(p, 'A'), ix(p, 'B')
    if len(iA) < 3 or len(iB) < 3:
        continue
    try:
        _, pv = stats.mannwhitneyu(cpm.loc[iA, T], cpm.loc[iB, T],
                                   alternative='two-sided')
    except ValueError:
        pv = np.nan
    tab.append(dict(pop=p, nA=int(len(iA)), nB=int(len(iB)),
                    medA=fin(cpm.loc[iA, T].median()),
                    medB=fin(cpm.loc[iB, T].median()),
                    detA=fin((cnt.loc[iA, T] > 0).mean()),
                    detB=fin((cnt.loc[iB, T] > 0).mean()), p=fin(pv)))
R['tier_compare'] = dict(rows=tab, note='Post-hoc, uncorrected. Tests whether '
                                        'the 50-cell cut changes the reading.')

# ================================================================ S5 benchmark
print('S5 comparator benchmark')
PANEL = [g for g in dict.fromkeys(CM.MM_TARGETS + CM.B_TARGETS) if g in genes]
bench = []
for g in PANEL:
    row = dict(gene=g, by_pop={})
    for p in POPS:
        i = ix(p, 'A')
        if len(i) == 0:
            continue
        row['by_pop'][p] = dict(
            n=int(len(i)), median=fin(cpm.loc[i, g].median()),
            q1=fin(cpm.loc[i, g].quantile(.25)),
            q3=fin(cpm.loc[i, g].quantile(.75)),
            det=fin((cnt.loc[i, g] > 0).mean()),
            prop=fin(prop.loc[i, g].median() * 100))
    # counts over ANALYSABLE gates only -- see MIN_GATE_N
    med = {p: v['median'] for p, v in row['by_pop'].items() if p in ANALYSABLE}
    mx = max(med.values()) if med else 0
    row['n_gates_nonzero_median'] = int(sum(v > 0 for v in med.values()))
    row['n_gates_counted'] = len(med)
    row['n_gates_det_over_50pct'] = int(sum(
        v['det'] is not None and v['det'] > .5
        for p2, v in row['by_pop'].items() if p2 in ANALYSABLE))
    row['argmax_gate'] = max(med, key=med.get) if med else None
    # Specificity index: share of the summed cross-gate median carried by the
    # single highest gate. 1.0 = expressed in one gate only.
    tot = sum(med.values())
    row['specificity_index'] = fin(mx / tot) if tot > 0 else None
    # Off-tumour breadth: how many gates reach 10% of the malignant median.
    mm = med.get('Malignant', 0)
    row['n_gates_over_10pct_malignant'] = int(sum(
        v >= .1 * mm for p2, v in med.items() if p2 != 'Malignant')) if mm > 0 else None
    bench.append(row)
R['benchmark'] = dict(genes=PANEL, rows=bench, unit='CPM',
                      analysable_gates=ANALYSABLE,
                      excluded_gates={p: int(len(ix(p, 'A'))) for p in POPS
                                      if p not in ANALYSABLE},
                      min_gate_n=MIN_GATE_N,
                      note=f'Median CPM, tier A, one row per patient per gate. '
                           f'Cross-gate counts are over the {len(ANALYSABLE)} '
                           f'gates with >= {MIN_GATE_N} tier-A patients.')

# ================================================================ S6 window
print('S6 therapeutic window')
# The primary window is against the NON-B-LINEAGE microenvironment. B-lineage
# expression is on-lineage and expected for this target class (FCRL5, already in
# the clinic, behaves the same way), so folding B cells into the "narrowest
# margin" would answer a question nobody is asking. The on-lineage contrast is
# still computed and reported, labelled as such.
TME = [p for p in CM.TME_GATES if p in ANALYSABLE]
ONL = [p for p in CM.ONLINEAGE_GATES if p in ANALYSABLE and p != 'Malignant']
# Unpaired: malignant vs every other gate, per gene. The number a target
# developer wants is malignant / (highest normal gate).
win = []
for g in PANEL:
    m = cpm.loc[ix('Malignant', 'A'), g].values
    rows = []
    for p in POPS:
        if p == 'Malignant':
            continue
        i = ix(p, 'A')
        if len(i) < 3:
            continue
        v = cpm.loc[i, g].values
        try:
            _, pv = stats.mannwhitneyu(m, v, alternative='two-sided')
        except ValueError:
            pv = np.nan
        rows.append(dict(pop=p, n=int(len(v)), median=fin(np.median(v)),
                         log2fc_vs_malignant=log2fc(m, v), p=fin(pv)))
    def _worst(sel):
        c_ = [r for r in rows if r['pop'] in sel
              and r['log2fc_vs_malignant'] is not None]
        return min(c_, key=lambda r: r['log2fc_vs_malignant']) if c_ else None

    worst = min(rows, key=lambda r: (r['log2fc_vs_malignant']
                                     if r['log2fc_vs_malignant'] is not None
                                     else 99)) if rows else None
    wt, wo = _worst(TME), _worst(ONL)
    # How much of the gene's signal sits outside the B lineage at all.
    tme_meds = [r['median'] for r in rows if r['pop'] in TME
                and r['median'] is not None]
    win.append(dict(
        gene=g, malignant_median=fin(np.median(m)), rows=rows,
        narrowest_gate=worst['pop'] if worst else None,
        narrowest_log2fc=worst['log2fc_vs_malignant'] if worst else None,
        # PRIMARY: margin against the nearest non-B-lineage gate
        tme_gate=wt['pop'] if wt else None,
        tme_log2fc=wt['log2fc_vs_malignant'] if wt else None,
        tme_median=wt['median'] if wt else None,
        n_tme_gates_nonzero=int(sum(v > 0 for v in tme_meds)),
        n_tme_gates=len(tme_meds),
        max_tme_median=fin(max(tme_meds)) if tme_meds else None,
        # SECONDARY: on-lineage contrast, expected and not a liability
        onlineage_gate=wo['pop'] if wo else None,
        onlineage_log2fc=wo['log2fc_vs_malignant'] if wo else None,
        onlineage_median=wo['median'] if wo else None))
R['window'] = dict(rows=win, unit='CPM', tme_gates=TME, onlineage_gates=ONL,
                   note='Unpaired, post-hoc, uncorrected. Positive log2FC means '
                        'higher in malignant cells than in that gate. The '
                        'PRIMARY margin is against the nearest non-B-lineage '
                        '(TME) gate: B-lineage expression is on-lineage and '
                        'expected for this target class, so it is reported '
                        'separately rather than folded into the margin.')

# ================================================================ S7 paired
print('S7 paired within-patient')
pairs = [('Malignant', 'Normal_PC'), ('Malignant', 'B'), ('Normal_PC', 'B'),
         ('Malignant', 'T_Effector'), ('Malignant', 'Mo'), ('B', 'B_Pro')]
prd = []
for g in PANEL:
    for a, b in pairs:
        la = BASE[(BASE['pop'] == a) & (BASE['tier'] == 'A')]
        lb = BASE[(BASE['pop'] == b) & (BASE['tier'] == 'A')]
        ma = {p_: i_ for i_, p_ in la['patient'].items()}
        mb = {p_: i_ for i_, p_ in lb['patient'].items()}
        common = sorted(set(ma) & set(mb))
        if len(common) < 6:
            prd.append(dict(gene=g, a=a, b=b, n=len(common), skipped=True))
            continue
        xa = cpm.loc[[ma[c] for c in common], g].values
        xb = cpm.loc[[mb[c] for c in common], g].values
        try:
            _, pv = stats.wilcoxon(xa, xb)
        except ValueError:
            pv = np.nan
        d = np.log2((xa + 1) / (xb + 1))
        prd.append(dict(
            gene=g, a=a, b=b, n=len(common),
            median_a=fin(np.median(xa)), median_b=fin(np.median(xb)),
            median_log2ratio=fin(np.median(d)),
            frac_a_higher=fin(np.mean(xa > xb)), p=fin(pv),
            points=([[fin(u), fin(v)] for u, v in zip(xa, xb)]
                    if g == T else None)))
R['paired'] = dict(rows=prd, pairs=[list(p) for p in pairs], unit='CPM',
                   note='Wilcoxon signed-rank on patients contributing both '
                        'gates at tier A. Post-hoc, uncorrected. Paired '
                        'contrasts remove between-patient variation, which is '
                        'the right comparison for a therapeutic window.')

# ================================================================ S8 coupling
print('S8 patient-level coupling')
cpl = []
for a, b in [('Malignant', 'B'), ('Malignant', 'Normal_PC'), ('B', 'Normal_PC')]:
    la = BASE[(BASE['pop'] == a) & (BASE['tier'] == 'A')]
    lb = BASE[(BASE['pop'] == b) & (BASE['tier'] == 'A')]
    ma = {p_: i_ for i_, p_ in la['patient'].items()}
    mb = {p_: i_ for i_, p_ in lb['patient'].items()}
    common = sorted(set(ma) & set(mb))
    if len(common) < 8:
        continue
    xa = cpm.loc[[ma[c] for c in common], T].values
    xb = cpm.loc[[mb[c] for c in common], T].values
    r, p, n = spearman(xa, xb)
    cpl.append(dict(a=a, b=b, n=n, rho=r, p=p,
                    points=[[fin(u), fin(v)] for u, v in zip(xa, xb)]))
R['coupling'] = dict(rows=cpl, unit='CPM',
                     note='Is a patient with high FCRL2 in one compartment also '
                          'high in another? Post-hoc, uncorrected.')

# ================================================================ S9 groups
print('S9 within-population group tests')
grp_res = {}
for pop, fam in zip(CM.FOCUS_POPS, ['F2', 'F3', 'F4']):
    i = ix(pop, 'A')
    sub = BASE.loc[i]
    y = np.log1p(tmm.loc[i, T].values)          # within-pop unit is TMM-CPM
    out = []
    for col, kind, lab, group in CM.FAMILY:
        v = sub[col]
        if kind == 'num':
            r, p, n = spearman(v.values, y)
            out.append(dict(var=col, label=lab, group=group, kind='num',
                            n=n, rho=r, p=p, source=CM.SOURCE.get(col, col)))
        else:
            vv = v.astype('object').where(v.notna())
            levels = [l for l in pd.unique(vv.dropna())
                      if (vv == l).sum() >= 3]
            levels = sorted(levels, key=str)
            arrs = [y[(vv == l).values] for l in levels]
            if len(levels) < 2:
                out.append(dict(var=col, label=lab, group=group, kind='cat',
                                n=int(vv.notna().sum()), p=None,
                                skipped='fewer than two levels with n>=3',
                                source=CM.SOURCE.get(col, col)))
                continue
            try:
                st_, p = (stats.mannwhitneyu(*arrs, alternative='two-sided')
                          if len(levels) == 2 else stats.kruskal(*arrs))
            except ValueError:
                st_, p = np.nan, np.nan
            out.append(dict(
                var=col, label=lab, group=group, kind='cat',
                n=int(sum(len(a_) for a_ in arrs)),
                levels=[dict(level=str(l), n=int(len(a_)),
                             median=fin(np.expm1(np.median(a_))) if len(a_) else None,
                             log1p_points=[fin(x) for x in a_])
                        for l, a_ in zip(levels, arrs)],
                test='Mann-Whitney' if len(levels) == 2 else 'Kruskal-Wallis',
                stat=fin(st_), p=fin(p),
                log2fc=(log2fc(np.expm1(arrs[0]), np.expm1(arrs[1]))
                        if len(levels) == 2 else None),
                source=CM.SOURCE.get(col, col)))
    for r_, q in zip(out, bh([o.get('p') for o in out])):
        r_['q'] = fin(q)
    grp_res[pop] = dict(family=fam, n=int(len(i)), rows=out)
R['groups'] = dict(by_pop=grp_res, unit='TMM-CPM (within-population)',
                   note='TMM factors computed within the gate, so these numbers '
                        'are comparable between patients but not between gates. '
                        'BH corrected within each gate separately.')

# ================================================================ S10 correlates
print('S10 transcriptome correlates')
corr = {}
for pop in CM.FOCUS_POPS:
    i = ix(pop, 'A')
    if len(i) < 20:
        continue
    M = tmm.loc[i]
    keep = M.columns[(M > 0).sum(0) >= max(5, int(.1 * len(i)))]
    M = M[keep]
    y = M[T].values
    rk = M.rank(axis=0).values
    yr = pd.Series(y).rank().values
    rk = (rk - rk.mean(0)) / (rk.std(0) + 1e-12)
    yr = (yr - yr.mean()) / (yr.std() + 1e-12)
    rho = (rk * yr[:, None]).mean(0)
    n = len(i)
    with np.errstate(invalid='ignore', divide='ignore'):
        tstat = rho * np.sqrt((n - 2) / (1 - rho ** 2))
    pv = 2 * stats.t.sf(np.abs(tstat), n - 2)
    dfc = pd.DataFrame(dict(gene=keep, rho=rho, p=pv))
    dfc = dfc[dfc['gene'] != T].sort_values(['rho', 'gene'],
                                            ascending=[False, True])
    dfc['q'] = bh(dfc['p'].values)
    top = dfc.head(40)
    bot = dfc.tail(40).sort_values(['rho', 'gene'])
    ribo = dfc['gene'].str.match(r'^(RP[LS]|MRP[LS])')
    # Compositional / library-complexity diagnostic. If FCRL2 tracks how many
    # genes a pseudobulk detected, its correlate list is measuring library
    # complexity rather than biology -- and the ribosomal share of the negative
    # tail is the tell. Both are reported so the reader can discount the list.
    ndet = (cnt.loc[i] > 0).sum(1).values
    r_nd, p_nd, _ = spearman(ndet, tmm.loc[i, T].values)
    r_lb, p_lb, _ = spearman(obs.loc[i, 'lib_filtered'].values, tmm.loc[i, T].values)

    corr[pop] = dict(
        n=int(n), n_genes=int(len(keep)),
        rho_ngenes_detected=r_nd, p_ngenes_detected=p_nd,
        rho_libsize=r_lb, p_libsize=p_lb,
        median_ngenes_detected=fin(np.median(ndet)),
        top=[dict(gene=g, rho=fin(r), p=fin(p_), q=fin(q_))
             for g, r, p_, q_ in top[['gene', 'rho', 'p', 'q']].values],
        bottom=[dict(gene=g, rho=fin(r), p=fin(p_), q=fin(q_))
                for g, r, p_, q_ in bot[['gene', 'rho', 'p', 'q']].values],
        ribo_share_all=fin(ribo.mean()),
        ribo_share_bottom40=fin(bot['gene'].str.match(r'^(RP[LS]|MRP[LS])').mean()),
        panel=[dict(gene=g, rho=fin(dfc.loc[dfc['gene'] == g, 'rho'].iloc[0]),
                    p=fin(dfc.loc[dfc['gene'] == g, 'p'].iloc[0]),
                    q=fin(dfc.loc[dfc['gene'] == g, 'q'].iloc[0]))
               for g in CM.COMPARATORS if (dfc['gene'] == g).any()],
    )
R['correlates'] = dict(by_pop=corr, unit='TMM-CPM (within-population)',
                       note='Spearman within the gate, BH across the tested '
                            'genes of that gate. Descriptive.')

# ================================================================ S11 longitudinal
print('S11 longitudinal')
# Only gates where FCRL2 is actually expressed. In a gate whose median is zero,
# "median log2(last/first) = 0.00" is arithmetic on two zeros, not a stability
# measurement, and putting it beside the malignant number invites reading it as
# one.
EXPRESSING = [p for p in ANALYSABLE
              if (LAND_MED := cpm.loc[ix(p, 'A'), T].median()) > 0]
lon = {}
for pop in EXPRESSING:
    rows = obs[(obs['pop'] == pop) & (obs['tier'] == 'A')]
    multi = rows.groupby('patient').filter(lambda d: len(d) > 1)
    if multi['patient'].nunique() < 4:
        continue
    trajs, ratios = [], []
    for pt, d in multi.groupby('patient'):
        d = d.sort_values('biopsy')
        v = cpm.loc[d.index, T].values
        trajs.append(dict(patient=str(pt),
                          x=[fin(b) for b in d['biopsy'].values],
                          y=[fin(x) for x in v]))
        ratios.append(float(np.log2((v[-1] + 1) / (v[0] + 1))))
    lon[pop] = dict(n_patients=int(multi['patient'].nunique()),
                    n_rows=int(len(multi)), trajectories=trajs,
                    log2_last_over_first=desc(ratios),
                    frac_drop_2fold=fin(np.mean(np.array(ratios) <= -1)),
                    frac_rise_2fold=fin(np.mean(np.array(ratios) >= 1)))
R['longitudinal'] = dict(by_pop=lon, unit='CPM', expressing_gates=EXPRESSING,
                         note='Descriptive. Repeat biopsies, tier A only, '
                              'ordered by Biopsy.Sequence. Restricted to gates '
                              'with a non-zero median; drift is not defined '
                              'where the gene is absent.')

# ================================================================ S12 coverage
print('S12 coverage sweep')
cuts = [0, 1, 2, 5, 10, 20, 50, 100, 200]
cov = []
for g in PANEL:
    for p in POPS:
        i = ix(p, 'A')
        if len(i) < 5:
            continue
        v = cpm.loc[i, g].values
        cov.append(dict(gene=g, pop=p, n=int(len(v)),
                        frac=[fin(np.mean(v >= c)) for c in cuts]))
R['coverage'] = dict(cuts=cuts, rows=cov, unit='CPM',
                     note='Fraction of patients at or above each CPM cut-off. '
                          'Descriptive; the cut-offs are a sweep, not a '
                          'validated positivity threshold.')

# ================================================================ write
OUT.write_text(json.dumps(R, indent=1, sort_keys=True, default=str))
print(f'\nwrote {OUT.name}  ({OUT.stat().st_size / 1e6:.2f} MB)')
