# -*- coding: utf-8 -*-
"""FCRL2 target profile - MARS/SPID malignant pseudobulk.  analysis -> JSON.

Unit throughout: TMM-CPM recomputed from the `counts` layer (see
mars_fcrl2_common). Tests and plots use log1p(TMM-CPM). No TPM anywhere -
both platforms are 3'-end UMI, so transcript length does not apply.

Patient-level cohort = first available biopsy per Hospital.Code. Repeat
samples are used only in the longitudinal section.
"""
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.mixture import GaussianMixture

import mars_fcrl2_common as CM

warnings.filterwarnings('ignore')
HERE = Path(__file__).resolve().parent
OUT = HERE / 'mars_fcrl2_results.json'
RNG = 0
T = CM.TARGET


def jf(x):
    """JSON-safe float."""
    if x is None:
        return None
    x = float(x)
    return None if not np.isfinite(x) else x


def qsum(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return dict(n=0)
    return dict(n=int(len(v)), mean=jf(v.mean()), sd=jf(v.std(ddof=1)) if len(v) > 1 else None,
                min=jf(v.min()), q25=jf(np.quantile(v, .25)), median=jf(np.median(v)),
                q75=jf(np.quantile(v, .75)), q90=jf(np.quantile(v, .90)), max=jf(v.max()))


def cliffs_delta(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0:
        return None
    gt = sum((a[:, None] > b[None, :]).sum(1))
    lt = sum((a[:, None] < b[None, :]).sum(1))
    return jf((gt - lt) / (len(a) * len(b)))


def eps_sq(groups):
    """Epsilon-squared effect size for Kruskal-Wallis."""
    vals = np.concatenate(groups)
    n = len(vals)
    if n < 3:
        return None
    H = stats.kruskal(*groups).statistic
    return jf((H - len(groups) + 1) / (n - len(groups)))


# ----------------------------------------------------------------- load
D = CM.load()
obs, TMM, CPM = D['obs'], D['tmm'], D['cpm']
genes = D['genes']
base = D['base']

# psbulk_props: per-sample fraction of malignant cells expressing the gene.
# Verified: props * psbulk_cells is an exact integer for every entry, and
# props > 0 exactly where counts > 0.
import anndata as ad
import scipy.sparse as sp
_a = ad.read_h5ad(CM.H5AD)
_pr = _a.layers['psbulk_props']
_pr = _pr.toarray() if sp.issparse(_pr) else np.asarray(_pr)
PROPS = pd.DataFrame(_pr, index=list(_a.obs_names), columns=list(_a.var_names)
                     ).loc[obs.index, genes]
del _a, _pr

LG = np.log1p(TMM)                      # analysis scale
B = obs.loc[base]                       # one row per patient
LGB = LG.loc[base]
PRB = PROPS.loc[base]
y = LGB[T]                              # the target, patient-level

R = {}
R['meta'] = dict(
    target=T, unit='TMM-CPM', analysis_scale='log1p(TMM-CPM)',
    population=CM.POP, patient_rule='first available biopsy per Hospital.Code',
    min_cells=CM.MIN_CELLS, comparators=CM.TARGETS, fcrl_family=CM.FCRLS,
    generated_by='mars_fcrl2_analysis.py')
R['qc'] = dict(D['qc'])

# ------------------------------------------------------- 0. QC / cohort
qc = R['qc']
qc['depth'] = dict(
    cells=qsum(obs['cells']), lib=qsum(obs['lib']), n_genes=qsum(obs['n_genes']))
qc['by_platform'] = {}
for m, g in obs.groupby('Method'):
    qc['by_platform'][m] = dict(
        n_samples=int(len(g)), n_patients=int(g['patient'].nunique()),
        cells=qsum(g['cells']), lib=qsum(g['lib']), n_genes=qsum(g['n_genes']))
qc['base_by_platform'] = B['Method'].value_counts().to_dict()
qc['biopsies_per_patient'] = {str(k): int(v) for k, v in
                              obs.groupby('patient').size().value_counts().sort_index().items()}
qc['annotation_completeness'] = {
    col: dict(n=int(B[col].notna().sum()), pct=jf(100 * B[col].notna().mean()), label=lab)
    for col, kind, lab, grp in CM.FAMILY}

# depth vs target - the drop-out sanity check
for nm, v in [('cells', B['cells']), ('lib', B['lib']), ('n_genes', B['n_genes'])]:
    ok = v.notna() & y.notna()
    rho, p = stats.spearmanr(v[ok], y[ok])
    qc.setdefault('target_vs_depth', {})[nm] = dict(rho=jf(rho), p=jf(p), n=int(ok.sum()))

# ------------------------------------------------------- 1. Level
lvl = {}
panel = CM.TARGETS + [g for g in CM.FCRLS if g not in CM.TARGETS] + ['SDC1', 'MZB1']
panel = [g for g in panel if g in genes]
lvl['panel'] = panel
lvl['dist'] = {g: dict(tmm=qsum(TMM.loc[base, g]), log=qsum(LGB[g]),
                       zero_frac=jf((TMM.loc[base, g] == 0).mean()))
               for g in panel}
# per-sample values for the strip plots
lvl['values_log'] = {g: [jf(x) for x in LGB[g].values] for g in panel}
lvl['values_tmm'] = {g: [jf(x) for x in TMM.loc[base, g].values] for g in panel}
lvl['sample_platform'] = list(B['Method'].values)

# neighbouring-pair tests on the median-sorted panel (post-hoc, uncorrected)
order = sorted(panel, key=lambda g: -np.median(LGB[g]))
lvl['order'] = order
lvl['neighbour_tests'] = []
for a_, b_ in zip(order, order[1:]):
    s, p = stats.wilcoxon(LGB[a_], LGB[b_])      # paired: same patients
    lvl['neighbour_tests'].append(dict(a=a_, b=b_, p=jf(p), test='Wilcoxon signed-rank (paired)',
                                       n=int(len(LGB))))
# percentage of patients above a cut-off grid
grid = [1, 5, 10, 20, 30, 50, 75, 100, 150, 200, 300, 500]
lvl['cutoff_grid'] = grid
lvl['pct_above'] = {g: [jf(100 * (TMM.loc[base, g] > c).mean()) for c in grid] for g in panel}
R['level'] = lvl

# --------------------------------------------- 1b. Benchmark landscape (CPM)
# The cross-gene benchmark is the one section that leaves TMM-CPM. The question
# is "how abundant is gene A against gene B" - what share of the library each
# transcript takes - and plain CPM states exactly that. It is the direct
# analogue of the TPM section in the CoMMpass edition: there, library share had
# to be length-corrected because bulk reads tile the transcript; here both
# platforms are 3'-end UMI, one tag per molecule, so library share IS CPM and a
# length correction would only distort it. TMM-CPM gives the same within-sample
# gene ranking (its factor is one constant per sample) and is carried in the
# table alongside, so nothing about the ordering hangs on the choice.
CPMB = CPM.loc[base]
LCPM = np.log1p(CPMB)
CUTS = [1, 5, 10, 25, 50, 100, 200, 500]
FAM = [g for g in ['FCRL1', 'FCRL2', 'FCRL3', 'FCRL4', 'FCRL5', 'FCRL6'] if g in genes]


def land_row(name, vals_cpm, tmm_vals=None):
    v = np.asarray(vals_cpm, float)
    return dict(gene=name, n=int(len(v)),
                median=jf(np.median(v)), mean=jf(v.mean()),
                q05=jf(np.quantile(v, .05)), q25=jf(np.quantile(v, .25)),
                q75=jf(np.quantile(v, .75)), q95=jf(np.quantile(v, .95)),
                zero_frac=jf((v == 0).mean()),
                median_tmm=jf(np.median(tmm_vals)) if tmm_vals is not None else None,
                **{f'pct_gt{c}': jf(100 * (v > c).mean()) for c in CUTS})


BMK = dict(unit='CPM', cuts=CUTS)
BMK['note'] = (
    "Cross-gene abundance is the one question that leaves TMM-CPM. Plain CPM is "
    "each transcript's share of its sample's library, which is what 'how abundant' "
    "means. The CoMMpass edition used TPM here because bulk reads tile the "
    "transcript and abundance had to be length-corrected; MARS-seq and SPID are "
    "3'-end UMI protocols where one tag is one molecule, so no length correction "
    "applies and CPM is the exact analogue. TMM-CPM medians sit alongside in the "
    "table - the gene ranking is identical, because the TMM factor is a single "
    "constant per sample.")
BMK['targets'] = [land_row(g, CPMB[g].values, TMM.loc[base, g].values)
                  for g in CM.TARGETS if g in genes]
BMK['fcrl'] = [land_row(g, CPMB[g].values, TMM.loc[base, g].values) for g in FAM]
BMK['fcrl_excluded'] = dict(
    excluded=[g for g in ['FCRLA', 'FCRLB'] if g in genes],
    reason='intracellular / secreted, not surface-accessible',
    absent=[g for g in ['FCRL6'] if g not in genes])
BMK['points'] = {g: [jf(x) for x in LCPM[g]]
                 for g in dict.fromkeys(list(CM.TARGETS) + FAM) if g in genes}

# FCRL2 split by HP, against the un-split comparators
_hp = B['HP_call']
_split = []
for lev, lab in [('No', f'{T} (HP−)'), ('Yes', f'{T} (HP+)')]:
    ix = B.index[_hp == lev]
    if len(ix) >= 5:
        _split.append(land_row(lab, CPMB.loc[ix, T].values, TMM.loc[ix, T].values))
        BMK['points'][lab] = [jf(x) for x in LCPM.loc[ix, T]]
_split += [r for r in BMK['targets'] if r['gene'] != T]
BMK['targets_split'] = _split
BMK['n_no_hp_call'] = int(_hp.isna().sum())

BMK['sweep'] = {g: [jf(100 * (CPMB[g] > c).mean()) for c in CUTS]
                for g in CM.TARGETS if g in genes}
BMK['fcrl_sweep'] = {g: [jf(100 * (CPMB[g] > c).mean()) for c in CUTS] for g in FAM}
R['benchmark'] = BMK

# ------------------------------------------------------- 2. Groups
def test_var(frame, yv, col, kind, order=None):
    d = pd.DataFrame({'y': yv, 'x': frame[col]}).dropna()
    if kind == 'num':
        d['x'] = pd.to_numeric(d['x'], errors='coerce')
        d = d.dropna()
        if len(d) < 8:
            return None
        rho, p = stats.spearmanr(d['x'], d['y'])
        return dict(kind='num', n=int(len(d)), test='Spearman', stat=jf(rho), p=jf(p),
                    effect=jf(rho), effect_name='rho',
                    points=[[jf(a), jf(b)] for a, b in zip(d['x'], d['y'])])
    lev = [l for l in d['x'].astype(str).unique() if l not in ('nan', 'NA', 'None')]
    d = d[d['x'].astype(str).isin(lev)]
    grps = {l: d.loc[d['x'].astype(str) == l, 'y'].values for l in lev}
    grps = {k: v for k, v in grps.items() if len(v) >= 3}
    if len(grps) < 2:
        return None
    if order is not None:                       # keep a clinical scale in its own order
        ks = [k for k in order if k in grps] + [k for k in grps if k not in order]
    else:
        ks = sorted(grps, key=lambda k: -np.median(grps[k]))
    arrs = [grps[k] for k in ks]
    if len(arrs) == 2:
        st, p = stats.mannwhitneyu(arrs[0], arrs[1], alternative='two-sided')
        test, eff, en = 'Mann-Whitney U', cliffs_delta(arrs[0], arrs[1]), "Cliff's delta"
    else:
        st, p = stats.kruskal(*arrs)
        test, eff, en = 'Kruskal-Wallis', eps_sq(arrs), 'epsilon-squared'
    med = {k: jf(np.median(grps[k])) for k in ks}
    return dict(kind='cat', n=int(sum(len(a) for a in arrs)), test=test, stat=jf(st), p=jf(p),
                effect=eff, effect_name=en, levels=ks,
                counts={k: int(len(grps[k])) for k in ks},
                median_log=med,
                median_tmm={k: jf(np.expm1(med[k])) for k in ks},
                log2fc_top_vs_bottom=jf((med[ks[0]] - med[ks[-1]]) / np.log(2)) if len(ks) > 1 else None,
                values={k: [jf(x) for x in grps[k]] for k in ks})


groups, pvals, keys = {}, [], []
for col, kind, lab, grp in CM.FAMILY:
    r = test_var(B, y, col, kind, order=CM.LEVEL_ORDER.get(col))
    if r is None:
        groups[col] = dict(label=lab, group=grp, skipped='insufficient data',
                           n=int(B[col].notna().sum()))
        continue
    r.update(label=lab, group=grp, column=col, source=CM.SOURCE.get(col, col))
    groups[col] = r
    pvals.append(r['p'])
    keys.append(col)

qv = multipletests(pvals, method='fdr_bh')[1] if pvals else []
for k, q in zip(keys, qv):
    groups[k]['q'] = jf(q)
R['groups'] = dict(
    family=groups,
    family_size=len(keys),
    correction='Benjamini-Hochberg across the pre-specified family',
    note=('Family fixed before any result was seen. Everything reported '
          'elsewhere - platform, depth, pairwise follow-ups, dose-response - '
          'is post-hoc and uncorrected.'))

# technical variables: reported, deliberately outside the corrected family
R['technical'] = {}
for col, kind, lab, grp in CM.TECHNICAL:
    r = test_var(B, y, col, kind)
    if r:
        r.update(label=lab, group=grp, column=col, corrected=False,
                 source=CM.SOURCE.get(col, col))
        R['technical'][col] = r

# --- repeat every significant / core comparison within each platform
CORE = ['HP_call', 'chr1q', 'arch', 'prolif', 't_11_14', 'stage', 'response']
sig = [k for k in keys if groups[k].get('q') is not None and groups[k]['q'] < 0.10]
strat_cols = sorted(set(CORE) | set(sig))
R['by_platform'] = {}
for m in sorted(B['Method'].unique()):
    sub = B[B['Method'] == m]
    ys = y.loc[sub.index]
    R['by_platform'][m] = {'n': int(len(sub)), 'target': qsum(np.expm1(ys)),
                           'target_log': qsum(ys), 'vars': {}}
    for col in strat_cols:
        r = test_var(sub, ys, col, dict((c, k) for c, k, _, _ in CM.FAMILY)[col],
                     order=CM.LEVEL_ORDER.get(col))
        if r:
            r.pop('points', None)
            r.update(label=dict((c, l) for c, _, l, _ in CM.FAMILY)[col])
            R['by_platform'][m]['vars'][col] = r
R['by_platform_note'] = ('Post-hoc, uncorrected. Shown so that any pooled '
                         'result can be checked for platform dependence.')

# --------------------------------------- 2b. Response panel (own BH family)
# Every response definition the annotation carries, corrected together as its
# own family. `response` and `resp_group` are also in the pre-specified family
# above; the rest were added after the first results were seen, so they are
# labelled post-hoc rather than folded into that family.
RP, rp_p, rp_k = {}, [], []
for col, kind, lab in CM.RESPONSE_PANEL:
    ordr_ = CM.BEST_RESPONSE_ORDER if col == 'best_response' else None
    r = test_var(B, y, col, kind, order=ordr_)
    src = CM.SOURCE.get(col, col)
    if r is None:
        RP[col] = dict(label=lab, source=src, skipped='fewer than 2 usable levels',
                       n=int(B[col].notna().sum()))
        continue
    r.pop('points', None)
    # the same variable against the positive-cell fraction, for the compact panel
    rpf = test_var(B, pd.Series(PRB[T].values, index=B.index), col, kind, order=ordr_)
    if rpf:
        rpf.pop('points', None)
        rpf.pop('median_tmm', None)
    r.update(label=lab, column=col, source=src, ordered=(ordr_ is not None),
             pos_frac=rpf)
    RP[col] = r
    rp_p.append(r['p'])
    rp_k.append(col)
for k, q in zip(rp_k, multipletests(rp_p, method='fdr_bh')[1] if rp_p else []):
    RP[k]['q'] = jf(q)
R['response_panel'] = dict(
    vars=RP, family_size=len(rp_k),
    correction='Benjamini-Hochberg across this response panel only',
    note=('A separate family. Only general_response and resp_group were '
          'pre-specified; the remaining definitions are post-hoc and are '
          'corrected here rather than inside the 27-variable family. Response '
          'definitions overlap heavily - they are alternative readings of the '
          'same follow-up, not independent tests.'))

# --------------------------------------------- 2c. Disease panel
# Every disease-descriptor column in the annotation, corrected as its own BH
# family. `stage` is the only one inside the pre-specified 27; the rest were
# added after the first results were seen and are labelled post-hoc.
#
# `Disease Stage` and `Plasma cell dyscrasia at Bx time` do not agree: the
# former folds 14 non-myeloma plasma-cell disorders into myeloma stages. The
# concordance block below records exactly which.
SP = {'note': ('One BH family. Only `stage` is in the pre-specified 27; the '
               'rest are post-hoc. Several of these are re-cuts of the same '
               'annotation rather than independent variables.'),
      'order': CM.STAGE_ORDER,
      'order_dyscrasia': CM.DYS_ORDER}
SP['vars'], _dp, _dk = {}, [], []
for col, kind, lab in CM.DISEASE_PANEL:
    ordr = CM.LEVEL_ORDER.get(col)
    e = test_var(B, y, col, kind, order=ordr)
    f = test_var(B, pd.Series(PRB[T].values, index=B.index), col, kind, order=ordr)
    if f:
        f.pop('median_tmm', None)
        f.pop('points', None)
    src = CM.SOURCE.get(col, col)
    if e is None:
        SP['vars'][col] = dict(label=lab, source=src, skipped='too few usable levels',
                               n=int(B[col].notna().sum()))
        continue
    SP['vars'][col] = dict(label=lab, source=src, column=col, kind=kind,
                           corrected_in_family=(col == 'stage'),
                           expression=e, positive_fraction=f)
    _dp.append(e['p'])
    _dk.append(col)
for k, q in zip(_dk, multipletests(_dp, method='fdr_bh')[1] if _dp else []):
    SP['vars'][k]['q'] = jf(q)
SP['family_size'] = len(_dk)
SP['correction'] = 'Benjamini-Hochberg across this disease panel only'

# --- concordance between the two staging columns
cc = pd.DataFrame({'stage': B['stage'], 'dys': B['dyscrasia']}).dropna()
SP['concordance'] = dict(
    n=int(len(cc)),
    table=[dict(dyscrasia=a_, stage=b_, n=int(c_))
           for (a_, b_), c_ in cc.groupby(['dys', 'stage']).size().items()],
    mismatched=[dict(dyscrasia=a_, counted_as=b_, n=int(c_))
                for (a_, b_), c_ in cc.groupby(['dys', 'stage']).size().items()
                if a_ in ('NDAL', 'RRAL', 'NDSPC', 'MGRS')],
    note=('`Disease Stage` has no code for AL amyloidosis, solitary '
          'plasmacytoma or MGRS, so those patients are filed under a myeloma '
          'stage. Every panel keyed on `stage` therefore includes them; the '
          '`dyscrasia` panels do not.'))
SP['n_non_myeloma'] = int(sum(r['n'] for r in SP['concordance']['mismatched']))

# --- pairwise, on the full dyscrasia classification
pw = []
dsg = pd.DataFrame({'y': y, 'g': B['dyscrasia']}).dropna()
lv = [k for k in CM.DYS_ORDER if (dsg['g'] == k).sum() >= 3]
for i in range(len(lv)):
    for j in range(i + 1, len(lv)):
        a_ = dsg.loc[dsg['g'] == lv[i], 'y'].values
        b_ = dsg.loc[dsg['g'] == lv[j], 'y'].values
        u, pp = stats.mannwhitneyu(a_, b_, alternative='two-sided')
        pw.append(dict(a=lv[i], b=lv[j], n_a=int(len(a_)), n_b=int(len(b_)),
                       median_a=jf(np.expm1(np.median(a_))),
                       median_b=jf(np.expm1(np.median(b_))),
                       log2fc=jf((np.median(a_) - np.median(b_)) / np.log(2)),
                       cliffs_delta=cliffs_delta(a_, b_), p=jf(pp)))
if pw:
    for r_, q_ in zip(pw, multipletests([x['p'] for x in pw], method='fdr_bh')[1]):
        r_['q'] = jf(q_)
SP['pairwise'] = pw
SP['pairwise_note'] = ('All pairs of the full dyscrasia classification, BH '
                       'within this pairwise set only. Post-hoc; several cells '
                       'are very small.')

# --- monotone trend along the myeloma trajectory
SP['trend'] = {}
for key, colname, ordr in [('stage', 'stage', CM.STAGE_ORDER),
                           ('dyscrasia_mm', 'dyscrasia_mm', CM.DYS_MM)]:
    rk = {k: i for i, k in enumerate(ordr)}
    _d = pd.DataFrame({'y': y, 'g': B[colname]}).dropna()
    _d = _d[_d['g'].isin(rk)]
    if len(_d) >= 10:
        rho, pp = stats.spearmanr(_d['g'].map(rk), _d['y'])
        SP['trend'][key] = dict(rho=jf(rho), p=jf(pp), n=int(len(_d)),
                                order=ordr, source=CM.SOURCE.get(colname, colname),
                                test='Spearman on the ordered stage rank')
R['disease_panel'] = SP

# ------------------------------------------------------- 3. Correlation
cor = {}
def sp_(a_, b_):
    ok = np.isfinite(a_) & np.isfinite(b_)
    if ok.sum() < 8:
        return None, None, 0
    r, p = stats.spearmanr(a_[ok], b_[ok])
    return jf(r), jf(p), int(ok.sum())

named = [g for g in dict.fromkeys(CM.TARGETS + CM.FCRLS + CM.CONTAM + CM.PCMARK)
         if g in genes and g != T]
rows = []
for g in named:
    r, p, n = sp_(y.values, LGB[g].values)
    rows.append(dict(gene=g, rho=r, p=p, n=n,
                     panel=('target' if g in CM.TARGETS else
                            'FCRL family' if g in CM.FCRLS else
                            'contamination' if g in CM.CONTAM else 'plasma cell')))
pr = [r['p'] for r in rows if r['p'] is not None]
qr = multipletests(pr, method='fdr_bh')[1]
it = iter(qr)
for r in rows:
    r['q'] = jf(next(it)) if r['p'] is not None else None
cor['named'] = rows
cor['named_note'] = 'BH-corrected within this named-gene panel only.'

# transcriptome-wide
Yv = y.values
M = LGB.values
keep = (M > 0).mean(0) >= 0.10        # gene expressed in >=10% of patients
gk = np.asarray(genes)[keep]
Mk = M[:, keep]
_sr = [stats.spearmanr(Yv, Mk[:, i]) for i in range(Mk.shape[1])]
rk = np.array([s.statistic for s in _sr])
pk = np.array([s.pvalue for s in _sr])
rk = np.nan_to_num(rk, nan=0.0)
pk = np.nan_to_num(pk, nan=1.0)
qk = multipletests(pk, method='fdr_bh')[1]
ordr = np.argsort(-rk)
def take(ix):
    return [dict(gene=str(gk[i]), rho=jf(rk[i]), p=jf(pk[i]), q=jf(qk[i])) for i in ix]
cor['transcriptome'] = dict(
    n_genes_tested=int(len(gk)), n_patients=int(len(Yv)),
    filter='expressed (log1p TMM-CPM > 0) in >= 10% of patients',
    top_pos=take(ordr[1:41] if gk[ordr[0]] == T else ordr[:40]),
    top_neg=take(ordr[::-1][:40]),
    n_sig_q05=int((qk < 0.05).sum()))
# compositional-artefact check: are the strongest negatives ribosomal?
ribo = np.array([bool(str(g).startswith(('RPS', 'RPL', 'MRPS', 'MRPL'))) for g in gk])
neg40 = ordr[::-1][:40]
pos40 = ordr[1:41] if gk[ordr[0]] == T else ordr[:40]
cor['ribosomal_check'] = dict(
    n_ribo_in_top40_neg=int(ribo[neg40].sum()),
    n_ribo_in_top40_pos=int(ribo[pos40].sum()),
    n_ribo_tested=int(ribo.sum()),
    interpretation=('If the strongest negative correlates are mostly ribosomal '
                    'the signal is a library-share compositional artefact rather '
                    'than biology.'))
# --- full pairwise matrix over FCRL2 + its top 10 positive and top 10 negative
# transcriptome-wide correlates. The point is the block structure: whether the
# positive set is one co-regulated module and the negative set another, or
# whether each gene relates to the target independently.
NTOP = 10
_pos = [d['gene'] for d in cor['transcriptome']['top_pos']][:NTOP]
_neg = [d['gene'] for d in cor['transcriptome']['top_neg']][:NTOP]
hm_genes = [T] + _pos + _neg
M = LGB[hm_genes].values
k = len(hm_genes)
rho_m = np.eye(k)
p_m = np.zeros((k, k))
for i in range(k):
    for j in range(i + 1, k):
        r_, pp_ = stats.spearmanr(M[:, i], M[:, j])
        rho_m[i, j] = rho_m[j, i] = r_
        p_m[i, j] = p_m[j, i] = pp_
# BH over the k*(k-1)/2 unique off-diagonal pairs
iu = np.triu_indices(k, 1)
q_flat = multipletests(p_m[iu], method='fdr_bh')[1]
q_m = np.ones((k, k))
q_m[iu] = q_flat
q_m.T[iu] = q_flat
np.fill_diagonal(q_m, 0.0)
cor['heatmap'] = dict(
    genes=hm_genes, n_positive=len(_pos), n_negative=len(_neg),
    n_patients=int(len(LGB)),
    rho=[[jf(x) for x in row] for row in rho_m],
    q=[[jf(x) for x in row] for row in q_m],
    max_abs_offdiag=jf(np.abs(rho_m[iu]).max()),
    order_note=(f'{T} first, then its {len(_pos)} strongest positive '
                f'transcriptome-wide correlates in descending rho, then its '
                f'{len(_neg)} strongest negative correlates in ascending rho.'),
    note=('Spearman on log1p(TMM-CPM), every pair among the 21 genes - not '
          'just each gene against the target. BH across the '
          f'{k * (k - 1) // 2} unique off-diagonal pairs. The diagonal is 1 by '
          'construction and carries no information.'))

R['correlation'] = cor

# ------------------------------------------------------- 4. Bimodality
bm = {}
v = y.values.reshape(-1, 1)
g1 = GaussianMixture(1, random_state=RNG).fit(v)
g2 = GaussianMixture(2, random_state=RNG).fit(v)
g3 = GaussianMixture(3, random_state=RNG).fit(v)
bm['bic'] = dict(k1=jf(g1.bic(v)), k2=jf(g2.bic(v)), k3=jf(g3.bic(v)))
o = np.argsort(g2.means_.ravel())
mu = g2.means_.ravel()[o]
sd = np.sqrt(g2.covariances_.ravel())[o]
w = g2.weights_[o]
xs = np.linspace(v.min(), v.max(), 4000)
d0 = w[0] * stats.norm.pdf(xs, mu[0], sd[0])
d1 = w[1] * stats.norm.pdf(xs, mu[1], sd[1])
cross = xs[np.argmin(np.abs(d0 - d1)[(xs > mu[0]) & (xs < mu[1])])] if mu[1] > mu[0] else None
inner = xs[(xs > mu[0]) & (xs < mu[1])]
cross = float(inner[np.argmin(np.abs(d0 - d1)[(xs > mu[0]) & (xs < mu[1])])]) if len(inner) else None
bm['gmm2'] = dict(means_log=[jf(x) for x in mu], sds=[jf(x) for x in sd],
                  weights=[jf(x) for x in w],
                  means_tmm=[jf(np.expm1(x)) for x in mu],
                  boundary_log=jf(cross), boundary_tmm=jf(np.expm1(cross)) if cross else None)
bm['dip_like'] = dict(skew=jf(stats.skew(y)), kurtosis=jf(stats.kurtosis(y)),
                      shapiro_p=jf(stats.shapiro(y).pvalue))
CUT = float(np.expm1(cross)) if cross else 50.0
bm['cut_tmm'] = jf(CUT)
bm['pct_positive'] = jf(100 * (TMM.loc[base, T] > CUT).mean())
bm['hist'] = dict(
    edges=[jf(x) for x in np.histogram_bin_edges(y, bins=30)],
    counts=[int(c) for c in np.histogram(y, bins=30)[0]])
for m in sorted(B['Method'].unique()):
    ym = y[B['Method'] == m]
    bm.setdefault('by_platform', {})[m] = dict(
        n=int(len(ym)), median_tmm=jf(np.expm1(np.median(ym))),
        pct_positive=jf(100 * (np.expm1(ym) > CUT).mean()))
R['bimodality'] = bm

# ------------------------------- 4a. Target-vs-target scatter pairs
# Needs CUT, so it sits after the mixture fit. `cor` is already bound into
# R['correlation'] above; adding keys here mutates that same dict.
PAIRS = [g for g in ['GPRC5D', 'FCRL5', 'CD38'] if g in genes]
cor['pairs'] = {}
_hp = B['HP_call']
for g in PAIRS:
    xv, yv = y.values, LGB[g].values
    rho_, p_ = stats.spearmanr(xv, yv)
    rp_ = stats.pearsonr(xv, yv)
    tx, ty = TMM.loc[base, T].values, TMM.loc[base, g].values
    both = int(((tx > CUT) & (ty > CUT)).sum())
    only_t = int(((tx > CUT) & (ty <= CUT)).sum())
    only_o = int(((tx <= CUT) & (ty > CUT)).sum())
    neither = int(((tx <= CUT) & (ty <= CUT)).sum())
    cor['pairs'][g] = dict(
        gene=g, n=int(len(xv)), rho=jf(rho_), p=jf(p_),
        pearson_r=jf(float(rp_[0])), pearson_p=jf(float(rp_[1])),
        median_target=jf(np.median(tx)), median_other=jf(np.median(ty)),
        points=[[jf(a), jf(b)] for a, b in zip(xv, yv)],
        hp=[None if pd.isna(v) else str(v) for v in _hp.values],
        cut=jf(CUT),
        quadrants=dict(both_positive=both, target_only=only_t,
                       other_only=only_o, neither=neither,
                       pct_both=jf(100 * both / len(xv)),
                       pct_covered=jf(100 * (both + only_t + only_o) / len(xv))))
# BH across just these three
_pk = list(cor['pairs'])
for k_, q_ in zip(_pk, multipletests([cor['pairs'][k_]['p'] for k_ in _pk],
                                     method='fdr_bh')[1]):
    cor['pairs'][k_]['q'] = jf(q_)
cor['pairs_note'] = (
    f'Both axes are the same quantity on the same log1p(TMM-CPM) scale over the '
    f'same range, and the panel is square, so one log unit spans identical '
    f'pixels horizontally and vertically and the diagonal is the line of equal '
    f'expression. Dashed lines mark the {CUT:.1f} TMM-CPM positivity cut, '
    f'splitting the panel into the four co-positivity quadrants. Points are '
    f'coloured by HP status. BH across these three pairs only.')

# ------------------------------- 4b. The same distribution, several units
# For visual comparison of the normalisations side by side. No model is fitted
# here - this block is descriptive only.
DIST = {'note': ('The same 203 patients under each normalisation, so the shapes '
                 'are directly comparable. Recomputed CPM and TMM-CPM come from '
                 'the counts layer; the stored CPM layer is shown to make its '
                 'per-sample rescaling visible.')}
import scipy.sparse as _sp2
_a2 = ad.read_h5ad(CM.H5AD)


def _lay(name):
    X = _a2.layers[name]
    X = X.toarray() if _sp2.issparse(X) else np.asarray(X)
    return pd.DataFrame(X, index=list(_a2.obs_names),
                        columns=list(_a2.var_names)).loc[base, T]


UNITS = [
    ('TMM-CPM (recomputed)', np.log1p(TMM.loc[base, T]).values, 'used for every between-patient panel'),
    ('CPM (recomputed)', np.log1p(CPM.loc[base, T]).values, 'used for the cross-gene benchmark'),
    ('CPM (stored layer)', np.log1p(_lay('CPM')).values, 'not used - carries the per-sample rescaling'),
    ('TPM (stored layer)', np.log1p(_lay('TPM')).values, 'not used - length correction does not apply to 3\'-UMI'),
]
del _a2
DIST['units'] = []
_edges = np.histogram_bin_edges(np.concatenate([v for _, v, _ in UNITS]), bins=34)
for nm, v, why in UNITS:
    v = np.asarray(v, float)
    DIST['units'].append(dict(
        name=nm, why=why, n=int(len(v)),
        median_raw=jf(np.expm1(np.median(v))),
        zero_frac=jf((v == 0).mean()),
        edges=[jf(x) for x in _edges],
        counts=[int(c) for c in np.histogram(v, bins=_edges)[0]],
        **{k: jf(x) for k, x in
           zip(['q05', 'q25', 'median', 'q75', 'q95'],
               np.quantile(v, [.05, .25, .5, .75, .95]))}))
# rank agreement between the units - if ranks are preserved, only the scale moved
DIST['rank_agreement'] = []
for i in range(len(UNITS)):
    for j in range(i + 1, len(UNITS)):
        rho, p = stats.spearmanr(UNITS[i][1], UNITS[j][1])
        DIST['rank_agreement'].append(dict(a=UNITS[i][0], b=UNITS[j][0],
                                           rho=jf(rho), p=jf(p)))
R['distribution'] = DIST

# ------------------------------------------------------- 5. Coverage
cov = {}
cov['cut'] = jf(CUT)
cov['note'] = ('Coverage is a cross-gene question. In 3\'-UMI tag counts no '
               'length correction applies, so a common TMM-CPM cut-off is the '
               'right comparison; it is still a transcript threshold, not a '
               'surface-protein one.')
Tb = TMM.loc[base]
pos = {g: (Tb[g] > CUT).values for g in CM.TARGETS if g in genes}
cov['single'] = {g: jf(100 * pos[g].mean()) for g in pos}
cov['pairs'] = {}
for g in pos:
    if g == T:
        continue
    cov['pairs'][f'{g}+{T}'] = jf(100 * (pos[g] | pos[T]).mean())
    neg = ~pos[g]
    cov['pairs'][f'{T} among {g}-negative'] = jf(100 * pos[T][neg].mean()) if neg.sum() else None
    cov['pairs'][f'n {g}-negative'] = int(neg.sum())
# who rescues GPRC5D-negative patients best?
if 'GPRC5D' in pos:
    neg = ~pos['GPRC5D']
    cov['gprc5d_negative_rescue'] = {g: jf(100 * pos[g][neg].mean())
                                     for g in pos if g != 'GPRC5D'}
    cov['n_gprc5d_negative'] = int(neg.sum())
R['coverage'] = cov

# ------------------------------------------------------- 6. Positive fraction
pf = {}
pf['note'] = ('psbulk_props = fraction of that sample\'s malignant cells with a '
              'non-zero count for the gene. Verified: props * psbulk_cells is an '
              'exact integer everywhere and props > 0 exactly where counts > 0. '
              'At MARS/SPID depth this is detection-limited, so read it as a '
              'relative comparison between genes at equal depth, not an absolute '
              'surface-positivity rate.')
pf['panel'] = {g: qsum(PRB[g]) for g in panel}
pf['values'] = {g: [jf(x) for x in PRB[g].values] for g in panel}
pf['target_zero_patients'] = int((PRB[T] == 0).sum())
# depth confound
for nm, vv in [('cells', B['cells']), ('lib', B['lib']), ('n_genes', B['n_genes'])]:
    r, p, n = sp_(pd.to_numeric(vv, errors='coerce').values, PRB[T].values)
    pf.setdefault('vs_depth', {})[nm] = dict(rho=r, p=p, n=n)
# positive fraction vs pseudobulk expression: more positive cells, or brighter cells?
# Reported against BOTH recomputed CPM and TMM-CPM. CPM is the raw library
# share and is the quantity psbulk_props is arithmetically closest to; TMM-CPM
# is what every other panel uses. If the two scatters differ materially, the
# difference is the TMM factor and nothing else.
CPMB = CPM.loc[base]
LCB = np.log1p(CPMB)
pf['vs_expression'] = {}
for unit, mat in [('CPM', LCB), ('TMM-CPM', LGB)]:
    r, p, n = sp_(PRB[T].values, mat[T].values)
    _pe = stats.pearsonr(PRB[T].values, mat[T].values)
    rp, pp_ = float(_pe[0]), float(_pe[1])
    pf['vs_expression'][unit] = dict(
        rho=r, p=p, n=n, pearson_r=jf(rp), pearson_p=jf(pp_),
        x_label='fraction of malignant cells expressing ' + T,
        y_label=f'log1p({unit})',
        points=[[jf(a), jf(b)] for a, b in zip(PRB[T], mat[T])],
        platform=list(B['Method'].values),
        cells=[jf(x) for x in pd.to_numeric(B['cells'], errors='coerce')])
# same relationship for every panel gene, so the target can be read in context
pf['vs_expression_panel'] = {}
for g in panel:
    r, p, n = sp_(PRB[g].values, LCB[g].values)
    rt_, pt_, _ = sp_(PRB[g].values, LGB[g].values)
    pf['vs_expression_panel'][g] = dict(
        cpm_rho=r, cpm_p=p, tmm_rho=rt_, tmm_p=pt_, n=n,
        median_prop=jf(np.median(PRB[g])), median_cpm=jf(np.median(CPMB[g])),
        points=[[jf(a), jf(b)] for a, b in zip(PRB[g], LCB[g])])
pf['vs_expression_note'] = (
    'psbulk_props and CPM are not independent - a gene detected in more cells '
    'will usually carry more counts - so a strong positive correlation is '
    'expected and is a consistency check, not a finding. What is informative '
    'is the shape: saturation at high CPM means extra signal comes from '
    'brighter cells rather than more positive cells, which is the '
    'uniform-clone vs positive-subpopulation question.')
# mean counts per positive cell = brightness, independent of how many are positive
ncells = pd.to_numeric(B['cells'], errors='coerce').values
npos = PRB[T].values * ncells
with np.errstate(divide='ignore', invalid='ignore'):
    bright = np.where(npos > 0, TMM.loc[base, T].values / (PRB[T].values * 100), np.nan)
pf['brightness_proxy'] = qsum(bright)
# group tests on positive fraction, same family, corrected separately
pfg, pp, pk_ = {}, [], []
for col, kind, lab, grp in CM.FAMILY:
    r_ = test_var(B, pd.Series(PRB[T].values, index=B.index), col, kind,
                  order=CM.LEVEL_ORDER.get(col))
    if r_ is None:
        continue
    r_.pop('points', None)
    r_.pop('median_tmm', None)
    r_.update(label=lab, group=grp, column=col, source=CM.SOURCE.get(col, col))
    pfg[col] = r_
    pp.append(r_['p'])
    pk_.append(col)
for k, q in zip(pk_, multipletests(pp, method='fdr_bh')[1] if pp else []):
    pfg[k]['q'] = jf(q)
pf['groups'] = pfg
pf['groups_note'] = ('Same pre-specified family, corrected as its own BH family '
                     '(a second outcome, not extra tests on the first).')
R['positive_fraction'] = pf

# ------------------------------------------------------- 7. Survival
sv = {'note': ('Observational and exploratory. This cohort mixes MGUS / SMM / '
               'NDMM / RRMM sampled at very different points, and PFS/OS clocks '
               'run from biopsy, so a pooled model is descriptive at best. '
               'The Kaplan-Meier split is the median of the patients in each '
               'endpoint, not the mixture-model positivity cut used for the '
               'targetability panels; the mixture split is reported alongside '
               'as a sensitivity row.')}
try:
    from lifelines import CoxPHFitter, KaplanMeierFitter
    from lifelines.statistics import logrank_test
    for ep, tcol, ecol in [('PFS', 'pfs_m', 'pfs_e'), ('OS', 'os_m', 'os_e')]:
        d = pd.DataFrame({'t': pd.to_numeric(B[tcol], errors='coerce'),
                          'e': pd.to_numeric(B[ecol], errors='coerce'),
                          'y': y.values,
                          'tmm': TMM.loc[base, T].values,
                          'above_mixture_cut': (TMM.loc[base, T] > CUT).astype(int).values,
                          'stage': B['stage'].values,
                          'method': B['Method'].values}).dropna(subset=['t', 'e'])
        d = d[d['t'] > 0]
        # The KM split is the MEDIAN of the patients actually in this analysis,
        # not the mixture-model positivity cut. The mixture boundary is a
        # targetability threshold, and at 15 TMM-CPM it splits the survival set
        # ~4:1, which is a poor basis for a survival contrast. The median gives
        # balanced arms and does not depend on a fit BIC did not favour. The
        # mixture split is kept alongside as a sensitivity row.
        med_cut = float(np.median(d['tmm'])) if len(d) else float('nan')
        d['pos'] = (d['tmm'] > med_cut).astype(int)
        blk = dict(n=int(len(d)), events=int(d['e'].sum()))
        if len(d) >= 25 and d['e'].sum() >= 10:
            cph = CoxPHFitter().fit(d[['t', 'e', 'y']], 't', 'e')
            blk['cox_continuous'] = dict(
                covariate='log1p(TMM-CPM), per unit',
                hr=jf(np.exp(cph.params_['y'])), p=jf(cph.summary.loc['y', 'p']),
                ci=[jf(np.exp(cph.confidence_intervals_.loc['y'].iloc[0])),
                    jf(np.exp(cph.confidence_intervals_.loc['y'].iloc[1]))])
            hi, lo = d[d['pos'] == 1], d[d['pos'] == 0]
            if len(hi) >= 8 and len(lo) >= 8:
                lr = logrank_test(hi['t'], lo['t'], hi['e'], lo['e'])

                def _split_hr(col):
                    """HR for above vs below the split, so each row carries an
                    effect size and not just a log-rank p."""
                    try:
                        cc = CoxPHFitter().fit(d[['t', 'e', col]], 't', 'e')
                        return (jf(np.exp(cc.params_[col])),
                                jf(cc.summary.loc[col, 'p']))
                    except Exception:
                        return None, None

                _hr, _hp = _split_hr('pos')
                blk['dichotomised'] = dict(
                    split='median of the patients in this analysis',
                    cut_tmm=jf(med_cut), n_pos=int(len(hi)), n_neg=int(len(lo)),
                    events_pos=int(hi['e'].sum()), events_neg=int(lo['e'].sum()),
                    logrank_p=jf(lr.p_value), hr_above_vs_below=_hr, hr_p=_hp)
                # sensitivity: the mixture-model positivity cut used elsewhere
                h2 = d[d['above_mixture_cut'] == 1]
                l2 = d[d['above_mixture_cut'] == 0]
                if len(h2) >= 8 and len(l2) >= 8:
                    lr2 = logrank_test(h2['t'], l2['t'], h2['e'], l2['e'])
                    _hr2, _hp2 = _split_hr('above_mixture_cut')
                    blk['dichotomised_mixture_cut'] = dict(
                        split='two-component mixture boundary',
                        cut_tmm=jf(CUT), n_pos=int(len(h2)), n_neg=int(len(l2)),
                        events_pos=int(h2['e'].sum()), events_neg=int(l2['e'].sum()),
                        logrank_p=jf(lr2.p_value), hr_above_vs_below=_hr2, hr_p=_hp2)
                km = {}
                for lab_, dd in [(f'{T} above median', hi),
                                 (f'{T} below median', lo)]:
                    k = KaplanMeierFitter().fit(dd['t'], dd['e'])
                    km[lab_] = dict(
                        t=[jf(x) for x in k.survival_function_.index],
                        s=[jf(x) for x in k.survival_function_.iloc[:, 0]],
                        median=jf(k.median_survival_time_))
                blk['km'] = km
            # adjusted, where stage is known
            ds = d.dropna(subset=['stage'])
            ds = pd.get_dummies(ds[['t', 'e', 'y', 'stage']], columns=['stage'],
                                drop_first=True).astype(float)
            if len(ds) >= 40 and ds['e'].sum() >= 15:
                try:
                    c2 = CoxPHFitter(penalizer=0.1).fit(ds, 't', 'e')
                    blk['cox_stage_adjusted'] = dict(
                        n=int(len(ds)), events=int(ds['e'].sum()),
                        hr=jf(np.exp(c2.params_['y'])), p=jf(c2.summary.loc['y', 'p']),
                        penalizer=0.1)
                except Exception as e:
                    blk['cox_stage_adjusted'] = dict(error=str(e))
        else:
            blk['skipped'] = 'too few events'
        sv[ep] = blk
    # comparator targets, for contrast
    sv['comparators_pfs'] = {}
    d0 = pd.DataFrame({'t': pd.to_numeric(B['pfs_m'], errors='coerce'),
                       'e': pd.to_numeric(B['pfs_e'], errors='coerce')}).dropna()
    d0 = d0[d0['t'] > 0]
    for g in CM.TARGETS:
        if g not in genes:
            continue
        dd = d0.join(pd.Series(LGB[g].values, index=B.index, name='y')).dropna()
        if len(dd) >= 25 and dd['e'].sum() >= 10:
            c = CoxPHFitter().fit(dd, 't', 'e')
            sv['comparators_pfs'][g] = dict(hr=jf(np.exp(c.params_['y'])),
                                            p=jf(c.summary.loc['y', 'p']), n=int(len(dd)))
except ImportError as e:
    sv['error'] = f'lifelines unavailable: {e}'
R['survival'] = sv

# ------------------------------------------------------- 8. Longitudinal
lo = {}
rep = obs.groupby('patient').filter(lambda g: len(g) > 1)
lo['n_patients'] = int(rep['patient'].nunique())
lo['n_samples'] = int(len(rep))
traj = []
for pid, g in rep.groupby('patient'):
    g = g.sort_values('biopsy')
    traj.append(dict(
        patient=str(pid), platform=list(g['Method']),
        biopsy=[jf(x) for x in g['biopsy']],
        tmm=[jf(x) for x in TMM.loc[g.index, T]],
        log=[jf(x) for x in LG.loc[g.index, T]],
        props=[jf(x) for x in PROPS.loc[g.index, T]],
        cells=[jf(x) for x in pd.to_numeric(g['cells'], errors='coerce')]))
lo['trajectories'] = traj
if traj:
    fc = np.array([t['log'][-1] - t['log'][0] for t in traj]) / np.log(2)
    first = np.array([t['tmm'][0] for t in traj])
    last = np.array([t['tmm'][-1] for t in traj])
    lo['log2fc'] = dict(values=[jf(x) for x in fc], **qsum(fc))
    lo['pct_drop_2fold'] = jf(100 * (fc <= -1).mean())
    lo['pct_gain_2fold'] = jf(100 * (fc >= 1).mean())
    lo['pct_cross_below_cut'] = jf(100 * ((first > CUT) & (last <= CUT)).mean())
    lo['pct_cross_above_cut'] = jf(100 * ((first <= CUT) & (last > CUT)).mean())
    lo['n_pos_at_first'] = int((first > CUT).sum())
    try:
        lo['paired_test'] = dict(test='Wilcoxon signed-rank',
                                 p=jf(stats.wilcoxon(first, last).pvalue),
                                 n=int(len(first)))
    except Exception:
        lo['paired_test'] = None
    # the same for comparators, so drift can be read relative to them
    lo['comparator_drift'] = {}
    for g in CM.TARGETS:
        if g not in genes:
            continue
        d2 = []
        for t in traj:
            ix = obs[obs['patient'] == t['patient']].sort_values('biopsy').index
            v2 = LG.loc[ix, g].values
            d2.append((v2[-1] - v2[0]) / np.log(2))
        d2 = np.asarray(d2, float)
        lo['comparator_drift'][g] = dict(median_log2fc=jf(np.median(d2)),
                                         pct_drop_2fold=jf(100 * (d2 <= -1).mean()),
                                         pct_gain_2fold=jf(100 * (d2 >= 1).mean()),
                                         n=int(len(d2)))
lo['note'] = ('Descriptive only: n is small, biopsy intervals and intervening '
              'therapy are not matched, and both platforms are pooled.')
R['longitudinal'] = lo

# ------------------------------------------------------- write
OUT.write_text(json.dumps(R, indent=1))
print(f'wrote {OUT}  {OUT.stat().st_size:,} bytes')
print(f"cohort: {R['qc']['n_base']} patients / {R['qc']['n_samples']} samples, "
      f"{R['qc']['n_genes_kept']:,} genes")
print(f"{T}: median {R['level']['dist'][T]['tmm']['median']:.1f} TMM-CPM, "
      f"cut {CUT:.1f}, {R['bimodality']['pct_positive']:.1f}% positive")
sigq = [(k, v['label'], v['q']) for k, v in R['groups']['family'].items()
        if v.get('q') is not None and v['q'] < 0.05]
print(f"significant at q<0.05: {len(sigq)} / {R['groups']['family_size']}")
for k, l, q in sorted(sigq, key=lambda x: x[2]):
    print(f'   {l:32s} q={q:.3g}')
