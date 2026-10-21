# -*- coding: utf-8 -*-
"""Deconfounding pass for the FCRL2 MARS/SPID profile.

Everything here is POST-HOC. It was written after seeing the omnibus result and
is not part of the BH-corrected family in mars_fcrl2_results.json. Its job is to
decide whether the marginal associations mean what they appear to mean:

1. HP_call and prolif_high_0.1 are the two family hits, and they are confounded
   with each other (HP+ patients are proliferation-high 46% of the time
   vs 21% otherwise). Are they one finding or two?
2. chr1q amplification raises FCRL2 (marginal, q=0.078) and FCRL2 sits at
   1q23.1. Is that gene dosage, or confounding with a co-occurring subtype?
   Settled against off-chromosome control genes and by HP stratification.
3. FCRL2 correlates with MS4A1 / CD19 / CD79A inside the malignant gate. Is that
   a B-cell-like myeloma program, or B-cell contamination of the gate?
4. Higher FCRL2 tracks with better PFS. Is that FCRL2, or is it the
   proliferative / advanced-disease axis that FCRL2 happens to mark?
"""
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
import statsmodels.formula.api as smf

import mars_fcrl2_common as CM

warnings.filterwarnings('ignore')
HERE = Path(__file__).resolve().parent
OUT = HERE / 'mars_fcrl2_deconfound_results.json'
T = CM.TARGET


def jf(x):
    if x is None:
        return None
    x = float(x)
    return None if not np.isfinite(x) else x


def qsum(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return dict(n=0)
    return dict(n=int(len(v)), median=jf(np.median(v)), q25=jf(np.quantile(v, .25)),
                q75=jf(np.quantile(v, .75)), mean=jf(v.mean()))


def cliffs(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if not len(a) or not len(b):
        return None
    return jf(((a[:, None] > b[None, :]).sum() - (a[:, None] < b[None, :]).sum())
              / (len(a) * len(b)))


D = CM.load()
obs, TMM, CPM, genes, base = D['obs'], D['tmm'], D['cpm'], D['genes'], D['base']
LG = np.log1p(TMM)
B = obs.loc[base]
LGB = LG.loc[base]
y = LGB[T]

R = {'meta': dict(target=T, unit='TMM-CPM', scale='log1p(TMM-CPM)',
                  n_patients=int(len(B)),
                  status='POST-HOC — not in the BH-corrected omnibus family',
                  generated_by='mars_fcrl2_deconfound_analysis.py')}

# ============================================ 1. HP_call x proliferation
hp = {}
d = pd.DataFrame({'y': y, 'hp': B['HP_call'], 'pr': B['prolif'],
                  'method': B['Method']}).dropna()
hp['n'] = int(len(d))
hp['crosstab'] = {f'HP={a}': {f'prolif={b}': int(((d.hp == a) & (d.pr == b)).sum())
                              for b in ['Low', 'High']} for a in ['No', 'Yes']}
ct = pd.crosstab(d.hp, d.pr)
chi2, pchi, _, _ = stats.chi2_contingency(ct)
hp['association_between_them'] = dict(test='chi-square', chi2=jf(chi2), p=jf(pchi),
                                      cramers_v=jf(np.sqrt(chi2 / (len(d) * (min(ct.shape) - 1)))))
# 2x2 cells
hp['cells'] = {}
for a in ['No', 'Yes']:
    for b in ['Low', 'High']:
        v = d.loc[(d.hp == a) & (d.pr == b), 'y']
        hp['cells'][f'HP={a} / prolif={b}'] = dict(
            **qsum(v), median_tmm=jf(np.expm1(np.median(v))) if len(v) else None,
            values=[jf(x) for x in v])
# each variable within strata of the other
hp['stratified'] = {}
for strat_col, strat_lab, test_col in [('pr', 'proliferation', 'hp'),
                                       ('hp', 'HP', 'pr')]:
    for lev in sorted(d[strat_col].unique()):
        sub = d[d[strat_col] == lev]
        gs = [sub.loc[sub[test_col] == k, 'y'].values for k in sorted(sub[test_col].unique())]
        gs = [g for g in gs if len(g) >= 3]
        if len(gs) != 2:
            continue
        u, p = stats.mannwhitneyu(gs[0], gs[1], alternative='two-sided')
        ks = sorted(sub[test_col].unique())
        hp['stratified'][f'{test_col} within {strat_lab}={lev}'] = dict(
            n=int(sum(len(g) for g in gs)), p=jf(p), test='Mann-Whitney U',
            cliffs_delta=cliffs(gs[0], gs[1]),
            medians_tmm={k: jf(np.expm1(np.median(sub.loc[sub[test_col] == k, 'y'])))
                         for k in ks},
            counts={k: int((sub[test_col] == k).sum()) for k in ks})
# rank-based two-way model with interaction
d2 = d.copy()
d2['r'] = stats.rankdata(d2['y']) / len(d2)
d2['hp_b'] = (d2.hp == 'Yes').astype(float)
d2['pr_b'] = (d2.pr == 'High').astype(float)
m_add = smf.ols('r ~ hp_b + pr_b', data=d2).fit()
m_int = smf.ols('r ~ hp_b * pr_b', data=d2).fit()
hp['model_additive'] = dict(
    formula='rank(FCRL2) ~ HP+ + proliferation-high', n=int(len(d2)),
    terms={k: dict(coef=jf(v), p=jf(m_add.pvalues[k])) for k, v in m_add.params.items()},
    r2=jf(m_add.rsquared))
hp['model_interaction'] = dict(
    formula='rank(FCRL2) ~ HP+ * proliferation-high',
    terms={k: dict(coef=jf(v), p=jf(m_int.pvalues[k])) for k, v in m_int.params.items()},
    r2=jf(m_int.rsquared),
    interaction_p=jf(m_int.pvalues.get('hp_b:pr_b')))
hp['verdict_inputs'] = dict(
    note=('Read the stratified blocks first. A term that stays significant '
          'inside both strata of the other is independent of it; a term that '
          'collapses in one stratum was carried by the confounder.'))
R['hp_x_prolif'] = hp

# ============================ 1b. Three-way: HP x proliferation x chr1q
# The two family hits plus the 1q call, crossed. chr1q deletion (n=6) is
# dropped: the cells would be too small to plot. Cells with fewer than 3
# patients are recorded in `small_cells` and left off the chart rather than
# drawn as a box over one or two dots.
tw = {'note': ('Post-hoc. Eight cells from HP x proliferation x chr1q '
               '(amplified vs neutral). Read the cell n before the box - this '
               'is a descriptive cross-tabulation, not a powered three-way '
               'test. The omnibus Kruskal-Wallis across the cells is reported '
               'for completeness only.'),
      'factors': ['HP_call', 'prolif_high_0.1', 'chr1_q_call'],
      'dropped': 'chr1q deletion (n<10) excluded'}
d3 = pd.DataFrame({'y': y, 'hp': B['HP_call'], 'pr': B['prolif'],
                   'q': B['chr1q']}).dropna()
d3 = d3[d3['q'].isin(['ampl', 'neutral'])]
tw['n'] = int(len(d3))
HPL = {'No': 'HP\u2212', 'Yes': 'HP+'}
QL = {'ampl': '1q ampl', 'neutral': '1q neutral'}
order, cells, small = [], {}, []
for hp_ in ['No', 'Yes']:
    for pr_ in ['Low', 'High']:
        for q_ in ['neutral', 'ampl']:
            lab = f"{HPL[hp_]} · prolif {pr_} · {QL[q_]}"
            v = d3.loc[(d3.hp == hp_) & (d3.pr == pr_) & (d3['q'] == q_), 'y']
            if len(v) < 3:
                small.append(dict(cell=lab, n=int(len(v))))
                continue
            order.append(lab)
            cells[lab] = dict(n=int(len(v)),
                              median_log=jf(np.median(v)),
                              median_tmm=jf(np.expm1(np.median(v))),
                              q25=jf(np.quantile(v, .25)),
                              q75=jf(np.quantile(v, .75)),
                              values=[jf(x) for x in v])
tw['order'] = order
tw['cells'] = cells
tw['small_cells'] = small
if len(order) >= 2:
    gs = [np.asarray(cells[k]['values'], float) for k in order]
    H_, p_ = stats.kruskal(*gs)
    n_all = sum(len(g) for g in gs)
    tw['omnibus'] = dict(test='Kruskal-Wallis across the cells', stat=jf(H_),
                         p=jf(p_), k=len(gs), n=int(n_all),
                         epsilon_sq=jf((H_ - len(gs) + 1) / (n_all - len(gs))))
    # does 1q still separate inside each HP x proliferation stratum?
    tw['q_within'] = {}
    for hp_ in ['No', 'Yes']:
        for pr_ in ['Low', 'High']:
            sub = d3[(d3.hp == hp_) & (d3.pr == pr_)]
            a_ = sub.loc[sub['q'] == 'ampl', 'y'].values
            b_ = sub.loc[sub['q'] == 'neutral', 'y'].values
            if len(a_) >= 3 and len(b_) >= 3:
                u_, pq = stats.mannwhitneyu(a_, b_, alternative='two-sided')
                tw['q_within'][f'{HPL[hp_]} · prolif {pr_}'] = dict(
                    n_ampl=int(len(a_)), n_neutral=int(len(b_)),
                    median_ampl=jf(np.expm1(np.median(a_))),
                    median_neutral=jf(np.expm1(np.median(b_))),
                    log2fc=jf((np.median(a_) - np.median(b_)) / np.log(2)),
                    cliffs_delta=cliffs(a_, b_), p=jf(pq))
    # additive rank model with all three terms
    dm = d3.copy()
    dm['r'] = stats.rankdata(dm['y']) / len(dm)
    dm['hp_b'] = (dm.hp == 'Yes').astype(float)
    dm['pr_b'] = (dm.pr == 'High').astype(float)
    dm['q_b'] = (dm['q'] == 'ampl').astype(float)
    m3 = smf.ols('r ~ hp_b + pr_b + q_b', data=dm).fit()
    tw['model_additive'] = dict(
        formula='rank(FCRL2) ~ HP+ + proliferation-high + 1q-amplified',
        n=int(len(dm)), r2=jf(m3.rsquared),
        terms={k: dict(coef=jf(v), p=jf(m3.pvalues[k]))
               for k, v in m3.params.items()})
R['hp_x_prolif_x_1q'] = tw

# ============================================ 2. 1q dosage vs confounding
q1 = {'note': (f'{T} is at 1q23.1. If chr1q amplification raises it by gene '
               'dosage, genes elsewhere on 1q should move with it and genes on '
               'other chromosomes should not. If off-chromosome controls move '
               'as much, the effect is confounding with a co-occurring subtype.')}
CHR1Q = ['FCRL1', 'FCRL3', 'FCRL5', 'SLAMF7', 'PBX1', 'CKS1B', 'MCL1', 'ILF2',
         'ADAR', 'PSMD4', 'IL6R', 'DDR2', 'NIT1', 'UCK2']
CTRL = ['GPRC5D', 'TNFRSF17', 'CD38', 'SDC1', 'MZB1', 'PRDM1', 'XBP1', 'IRF4',
        'ACTB', 'GAPDH', 'B2M', 'HSP90AB1']
q1['genes_1q'] = [g for g in CHR1Q if g in genes]
q1['genes_control'] = [g for g in CTRL if g in genes]
q1['genes_absent'] = [g for g in CHR1Q + CTRL if g not in genes]

dq = pd.DataFrame({'q': B['chr1q'], 'hp': B['HP_call']}).dropna(subset=['q'])
dq = dq[dq['q'].isin(['ampl', 'neutral'])]      # del n=6, too few
q1['n'] = int(len(dq))
q1['counts'] = dq['q'].value_counts().to_dict()


AMPL_IX = [i for i in dq.index if dq.loc[i, 'q'] == 'ampl']
NEUT_IX = [i for i in dq.index if dq.loc[i, 'q'] == 'neutral']


def ampl_effect(gene, ai=None, ni=None):
    a = LGB.loc[ai if ai is not None else AMPL_IX, gene]
    n = LGB.loc[ni if ni is not None else NEUT_IX, gene]
    if len(a) < 5 or len(n) < 5:
        return None
    ma, mn = np.median(a), np.median(n)
    # A gene whose median is zero in BOTH arms has an undefined median ratio -
    # the rank test can still be significant while log2fc reads exactly 0.0,
    # which would render as "no dosage effect" when the truth is "not
    # measurable at this depth". Flag rather than silently plot a zero.
    degenerate = bool(ma == 0 and mn == 0)
    u, p = stats.mannwhitneyu(a, n, alternative='two-sided')
    return dict(gene=gene, n_ampl=int(len(a)), n_neutral=int(len(n)),
                log2fc=None if degenerate else jf((ma - mn) / np.log(2)),
                mean_log2fc=jf((a.mean() - n.mean()) / np.log(2)),
                degenerate_zero_median=degenerate,
                p=jf(p), cliffs_delta=cliffs(a.values, n.values),
                median_ampl_tmm=jf(np.expm1(ma)), median_neutral_tmm=jf(np.expm1(mn)))


rows = []
for g in q1['genes_1q'] + q1['genes_control'] + [T]:
    r = ampl_effect(g)
    if r:
        r['panel'] = ('target' if g == T else
                      '1q (same chromosome arm)' if g in q1['genes_1q'] else
                      'control (other chromosomes)')
        rows.append(r)
pv = [r['p'] for r in rows]
for r, q in zip(rows, multipletests(pv, method='fdr_bh')[1]):
    r['q'] = jf(q)
q1['dosage_panel'] = rows
q1['degenerate'] = [r['gene'] for r in rows if r['degenerate_zero_median']]


def _med(sel):
    v = [r['mean_log2fc'] for r in rows if sel(r) and r['mean_log2fc'] is not None]
    return jf(np.median(v)) if v else None


# A genome-wide null: the named "controls" are not a fair baseline because some
# (GAPDH, GPRC5D) track proliferation, which co-occurs with 1q gain. 400 random
# genes off chromosome 1 give the distribution a dosage effect must beat.
rs = np.random.RandomState(0)
pool = [g for g in genes if g not in set(q1['genes_1q'] + q1['genes_control'] + [T])]
samp = list(rs.choice(pool, size=min(400, len(pool)), replace=False))
null = []
for g in samp:
    a, n = LGB.loc[AMPL_IX, g], LGB.loc[NEUT_IX, g]
    if (a.mean() + n.mean()) > 0:
        null.append((a.mean() - n.mean()) / np.log(2))
null = np.asarray(null, float)
tgt = next(r['mean_log2fc'] for r in rows if r['gene'] == T)
q1['random_null'] = dict(
    n_genes=int(len(null)), note=('400 random genes not on 1q and not in the '
                                  'named panels; mean-based log2FC.'),
    median=jf(np.median(null)), q05=jf(np.quantile(null, .05)),
    q95=jf(np.quantile(null, .95)),
    target_mean_log2fc=jf(tgt),
    target_percentile_in_null=jf(100 * (null < tgt).mean()),
    values=[jf(x) for x in null])
q1['summary'] = dict(
    median_log2fc_1q=_med(lambda r: r['panel'].startswith('1q')),
    median_log2fc_control=_med(lambda r: r['panel'].startswith('control')),
    median_log2fc_random_null=jf(np.median(null)),
    target_log2fc=jf(tgt),
    statistic='mean-based log2FC (median-based is undefined for zero-median genes)')
# stratified by HP
q1['by_hp'] = {}
for lev in ['No', 'Yes']:
    ai = [i for i in AMPL_IX if dq.loc[i, 'hp'] == lev]
    ni = [i for i in NEUT_IX if dq.loc[i, 'hp'] == lev]
    r = ampl_effect(T, ai, ni)
    if r:
        r['values_ampl'] = [jf(x) for x in LGB.loc[ai, T]]
        r['values_neutral'] = [jf(x) for x in LGB.loc[ni, T]]
        q1['by_hp'][f'HP={lev}'] = r
R['chr1q_dosage'] = q1

# ============================================ 3. B-cell signal vs contamination
bc = {'note': ('Ambient/doublet contamination moves every contaminant lineage '
               'together. A signal confined to B-lineage genes, with T / myeloid '
               '/ NK markers flat, is more consistent with a B-cell-like '
               'myeloma program than with a dirty gate.')}
LINEAGE = dict(
    B=['MS4A1', 'CD19', 'CD79A', 'CD79B', 'BANK1', 'TNFRSF13C', 'CR2', 'FCRLA'],
    T=['CD3E', 'CD3D', 'CD2', 'IL7R', 'TRAC', 'LCK'],
    Myeloid=['LYZ', 'S100A8', 'S100A9', 'CD14', 'ITGAM', 'FCN1'],
    NK=['NKG7', 'GNLY', 'KLRD1', 'PRF1'],
    Erythroid=['HBA1', 'HBA2', 'HBB', 'ALAS2'],
    PlasmaCell=['SDC1', 'MZB1', 'PRDM1', 'XBP1', 'IRF4', 'TNFRSF17'])
bc['lineage'] = {}
for lin, gs in LINEAGE.items():
    present = [g for g in gs if g in genes]
    out = []
    for g in present:
        r_, p_ = stats.spearmanr(y, LGB[g])
        out.append(dict(gene=g, rho=jf(r_), p=jf(p_)))
    score = LGB[present].mean(1) if present else None
    blk = dict(genes=out, n_genes=len(present),
               absent=[g for g in gs if g not in genes])
    if present:
        r_, p_ = stats.spearmanr(y, score)
        blk['score_rho'] = jf(r_)
        blk['score_p'] = jf(p_)
        blk['score_values'] = [jf(x) for x in score]
    bc['lineage'][lin] = blk
bc['target_values'] = [jf(x) for x in y]
# partial correlation: FCRL2 vs B score, holding the other lineages constant
try:
    present_all = {k: [g for g in v if g in genes] for k, v in LINEAGE.items()}
    sc = pd.DataFrame({k: LGB[v].mean(1) for k, v in present_all.items() if v})
    X = sm.add_constant(sc[[c for c in sc.columns if c != 'B']].astype(float))
    ry = sm.OLS(y.values.astype(float), X).fit().resid
    rb = sm.OLS(sc['B'].values.astype(float), X).fit().resid
    r_, p_ = stats.spearmanr(ry, rb)
    bc['partial_B_given_other_lineages'] = dict(
        rho=jf(r_), p=jf(p_), n=int(len(ry)),
        interpretation=('FCRL2 vs the B-cell score after regressing out T, '
                        'myeloid, NK, erythroid and plasma-cell scores from '
                        'both. Survives => B-lineage-specific, not general '
                        'contamination.'))
except Exception as e:
    bc['partial_B_given_other_lineages'] = dict(error=str(e))
R['bcell_vs_contamination'] = bc

# ============================================ 4. Survival: FCRL2 or the axis?
sv = {'note': ('Higher FCRL2 tracked with better PFS marginally. FCRL2 is also '
               'lower in proliferation-high, HP+, refractory and RRMM '
               'patients - all of which independently predict worse PFS. These '
               'models ask whether anything is left once those are in.')}
try:
    from lifelines import CoxPHFitter
    d = pd.DataFrame({
        't': pd.to_numeric(B['pfs_m'], errors='coerce'),
        'e': pd.to_numeric(B['pfs_e'], errors='coerce'),
        'fcrl2': y.values,
        'prolif': (B['prolif'] == 'High').astype(float).where(B['prolif'].notna()),
        'hp': (B['HP_call'] == 'Yes').astype(float).where(B['HP_call'].notna()),
        'rrmm': (B['stage'] == 'RRMM').astype(float).where(B['stage'].notna()),
        'lines': pd.to_numeric(B['prior_lines'], errors='coerce'),
    }).dropna(subset=['t', 'e'])
    d = d[d['t'] > 0]
    sv['models'] = {}
    specs = [('FCRL2 alone', ['fcrl2']),
             ('+ proliferation', ['fcrl2', 'prolif']),
             ('+ HP', ['fcrl2', 'hp']),
             ('+ proliferation + HP', ['fcrl2', 'prolif', 'hp']),
             ('+ RRMM stage', ['fcrl2', 'rrmm']),
             ('+ prior lines', ['fcrl2', 'lines']),
             ('fully adjusted', ['fcrl2', 'prolif', 'hp', 'rrmm', 'lines'])]
    for lab, cols in specs:
        dd = d[['t', 'e'] + cols].dropna()
        if len(dd) < 30 or dd['e'].sum() < 12:
            sv['models'][lab] = dict(skipped='too few events', n=int(len(dd)),
                                     events=int(dd['e'].sum()))
            continue
        try:
            c = CoxPHFitter(penalizer=0.05).fit(dd, 't', 'e')
            sv['models'][lab] = dict(
                n=int(len(dd)), events=int(dd['e'].sum()), penalizer=0.05,
                covariates=cols,
                terms={k: dict(hr=jf(np.exp(v)), p=jf(c.summary.loc[k, 'p']))
                       for k, v in c.params_.items()})
        except Exception as e:
            sv['models'][lab] = dict(error=str(e))
    # proliferation-only reference, so the reader can see its own effect size
    dd = d[['t', 'e', 'prolif']].dropna()
    if len(dd) >= 30 and dd['e'].sum() >= 12:
        c = CoxPHFitter().fit(dd, 't', 'e')
        sv['proliferation_alone'] = dict(hr=jf(np.exp(c.params_['prolif'])),
                                         p=jf(c.summary.loc['prolif', 'p']),
                                         n=int(len(dd)), events=int(dd['e'].sum()))
except ImportError as e:
    sv['error'] = str(e)
R['survival_adjusted'] = sv

OUT.write_text(json.dumps(R, indent=1))
print(f'wrote {OUT}  {OUT.stat().st_size:,} bytes')

print('\n--- HP x proliferation ---')
for k, v in R['hp_x_prolif']['cells'].items():
    print(f"  {k:34s} n={v['n']:3d} median={v.get('median_tmm')}")
for k, v in R['hp_x_prolif']['stratified'].items():
    print(f"  {k:38s} p={v['p']:.4g} delta={v['cliffs_delta']}")
print('  additive model:', R['hp_x_prolif']['model_additive']['terms'])
print('  interaction p :', R['hp_x_prolif']['model_interaction']['interaction_p'])

print('\n--- three-way HP x prolif x 1q ---')
for k, v in R['hp_x_prolif_x_1q']['cells'].items():
    print(f"  {k:38s} n={v['n']:3d} median={v['median_tmm']:.1f}")
print('  small cells:', R['hp_x_prolif_x_1q']['small_cells'])
print('  omnibus:', R['hp_x_prolif_x_1q'].get('omnibus'))
print('  additive:', R['hp_x_prolif_x_1q']['model_additive']['terms'])

print('\n--- chr1q dosage ---')
print('  summary:', R['chr1q_dosage']['summary'])
print('  random null: median %s  5-95%% [%s, %s]  target pctile %s' % (
    R['chr1q_dosage']['random_null']['median'], R['chr1q_dosage']['random_null']['q05'],
    R['chr1q_dosage']['random_null']['q95'],
    R['chr1q_dosage']['random_null']['target_percentile_in_null']))
print('  degenerate (zero median both arms):', R['chr1q_dosage']['degenerate'])
for r in R['chr1q_dosage']['dosage_panel']:
    print(f"    {r['gene']:9s} {r['panel'][:28]:28s} "
          f"mean_log2fc={r['mean_log2fc']:+.3f} q={r['q']:.3g}")
print('  by HP:', {k: (v['log2fc'], v['p']) for k, v in R['chr1q_dosage']['by_hp'].items()})

print('\n--- lineage ---')
for k, v in R['bcell_vs_contamination']['lineage'].items():
    print(f"  {k:12s} score rho={v.get('score_rho')} p={v.get('score_p')}")
print('  partial B|other:', R['bcell_vs_contamination']['partial_B_given_other_lineages'])

print('\n--- PFS adjusted ---')
for k, v in R['survival_adjusted'].get('models', {}).items():
    if 'terms' in v:
        f = v['terms']['fcrl2']
        print(f"  {k:34s} n={v['n']:3d} ev={v['events']:3d} FCRL2 HR={f['hr']:.3f} p={f['p']:.4g}")
    else:
        print(f"  {k:34s} {v}")
print('  proliferation alone:', R['survival_adjusted'].get('proliferation_alone'))
