# -*- coding: utf-8 -*-
"""FCRL2 in malignant plasma cells versus treatment exposure — MARS/SPID.

Writes mars_fcrl2_tx_results.json. Families (fixed before any result was seen):

  F1  primary      FCRL2, RRMM, Dara-refractory vs Dara-naive. One test.
  F2  comparators  the same contrast for CD38, FCRL5, GPRC5D, TNFRSF17. BH over 4.
                   CD38 is the positive control: daratumumab targets it.
  F3  drug classes FCRL2 against the other treatment variables in RRMM. BH over the set.
  F4  paired       pre-treatment vs on-Dara biopsy, within patient, 5 genes. BH over 5.
  F5  later Dara   FCRL2 at biopsy vs response to the next Dara-containing line
                   (block 3 of the drug sheet), 5 genes. BH over 5.

Everything else (adjusted models, strata, platform splits, descriptive panels) is
post-hoc or descriptive and labelled so.
"""
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

import mars_fcrl2_tx_common as TC

warnings.filterwarnings('ignore')
HERE = Path(__file__).resolve().parent
OUT = HERE / 'mars_fcrl2_tx_results.json'

D = TC.load()
O, TMM, CPM, PR = D['obs'], D['tmm'], D['cpm'], D['props']
BASE = D['base']
T = TC.TARGET
GENES = TC.GENES
MIN_N = 5


def jf(x, d=6):
    if x is None:
        return None
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return round(x, d) if math.isfinite(x) else None


def l1(v):
    return np.log1p(np.asarray(v, float))


def bh(ps):
    ps = [p for p in ps]
    ok = [i for i, p in enumerate(ps) if p is not None and np.isfinite(p)]
    q = [None] * len(ps)
    if ok:
        qq = multipletests([ps[i] for i in ok], method='fdr_bh')[1]
        for i, v in zip(ok, qq):
            q[i] = float(v)
    return q


def mwu(a, b):
    """Mann-Whitney U + effect sizes. a, b raw-unit arrays."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 2 or len(b) < 2:
        return dict(n_a=len(a), n_b=len(b), p=None)
    u, p = st.mannwhitneyu(a, b, alternative='two-sided')
    ma, mb = float(np.median(a)), float(np.median(b))
    return dict(n_a=int(len(a)), n_b=int(len(b)), med_a=jf(ma), med_b=jf(mb),
                q25_a=jf(np.quantile(a, .25)), q75_a=jf(np.quantile(a, .75)),
                q25_b=jf(np.quantile(b, .25)), q75_b=jf(np.quantile(b, .75)),
                log2fc=jf(np.log2((mb + 1) / (ma + 1))),
                r_rb=jf(1 - 2 * u / (len(a) * len(b))),   # >0: b higher
                p=float(p))


def points(vals):
    return [jf(x, 4) for x in l1(vals)]


# ------------------------------------------------------------------ cohort
b = O.loc[BASE].copy()
b['tx'] = b['tx_state'].fillna('Unknown')
r = b[(b['stage'] == 'RRMM') & b['dara'].isin(['Naive', 'Refractory'])].copy()
R = {'meta': dict(target=T, genes=GENES, label=TC.LABEL,
                  unit='TMM-CPM (log1p for tests and plots); positive fraction = '
                       'share of malignant cells with a non-zero count',
                  n_samples=int(len(O)), n_patients=int(len(b)),
                  n_rrmm=int((b['stage'] == 'RRMM').sum()),
                  n_primary=int(len(r)),
                  project_note=TC.PROJECT_NOTE, on_dara=dict(
                      (k, sorted(v)) for k, v in TC.ON_DARA.items()),
                  on_dara_regimen=TC.ON_DARA_REGIMEN,
                  codebook=[['<Drug>', 'all medications before biopsy', '1 exposed · 2 refractory'],
                            ['<Drug>.1', 'last regimen before biopsy', '1 exposed · 2 refractory'],
                            ['<Drug>.2', 'medications after biopsy',
                             '2 refractory · 3 unknown · 4 sensitive']])}

# ======================================================== 1. cohort summary
def ctab(col, sub=b, order=None):
    vc = sub[col].fillna('Unknown').astype(str).value_counts()
    keys = [k for k in (order or []) if k in vc.index] + \
           [k for k in vc.index if k not in (order or [])]
    return [[k, int(vc[k])] for k in keys]


def table1(groups, key):
    """Characteristics per group. groups: ordered labels of `key` in b."""
    rows = []

    def add(label, fn):
        rows.append([label] + [fn(b[b[key] == g]) for g in groups] + [fn(b)])

    def pct(m, n):
        return f'{m}/{n} ({100 * m / n:.0f}%)' if n else '—'

    def medq(s):
        s = pd.to_numeric(s, errors='coerce').dropna()
        return (f'{s.median():.0f} [{s.quantile(.25):.0f}–{s.quantile(.75):.0f}]'
                if len(s) else '—')

    def frac(col, yes):
        def f(x):
            v = x[col].dropna()
            return pct(int(v.isin(yes).sum()), len(v))
        return f
    add('Patients', lambda x: str(len(x)))
    add('Age at biopsy, median [IQR]', lambda x: medq(x['age']))
    add('Female', frac('sex', ['Female']))
    add('Platform MARS-seq', frac('Method', ['MARS']))
    add('Prior lines, median [IQR]', lambda x: medq(x['prior_lines']))
    add('ISS III', frac('ISS', ['III']))
    add('High-risk cytogenetics (2+ hits)', frac('Cyto_Risk', ['2+ Hits']))
    add('t(11;14)', frac('t_11_14', ['Yes']))
    add('HP+', frac('HP_call', ['Yes']))
    add('1q amplified (CNV call)', frac('chr1q', ['Amp', 'amp', 'Gain', 'gain', 'amplified']))
    add('Proliferation high', frac('prolif', ['High']))
    add('Triple-class refractory', frac('triple_ref', ['Yes']))
    add('Penta-exposed', frac('penta_exp', ['Yes']))
    add('Anti-BCMA exposed', frac('class_Anti-BCMA', ['Exposed', 'Refractory']))
    add('Malignant cells, median [IQR]', lambda x: medq(x['cells']))
    return rows


TXG = [g for g in TC.TX_ORDER + ['Unknown'] if (b['tx'] == g).any()]
coh = dict(
    tx_order=TXG,
    by_tx=ctab('tx', order=TXG),
    by_stage=ctab('stage', order=['MGUS', 'SMM', 'NDMM', 'RRMM']),
    by_project=ctab('project'),
    by_platform=ctab('Method'),
    tx_by_stage=pd.crosstab(b['tx'], b['stage'].fillna('Unknown')).reindex(TXG).fillna(0)
                .astype(int).reset_index().values.tolist(),
    tx_by_stage_cols=['state'] + list(pd.crosstab(b['tx'], b['stage'].fillna('Unknown')).columns),
    tx_by_project=pd.crosstab(b['tx'], b['project']).reindex(TXG).fillna(0).astype(int)
                  .reset_index().values.tolist(),
    tx_by_project_cols=['state'] + list(pd.crosstab(b['tx'], b['project']).columns),
    table1_cols=TXG + ['All'],
    table1=table1(TXG, 'tx'),
    n_hist=int(b['hist_known'].sum()),
    hist_by_project=[[p, int(g['hist_known'].sum()), int(len(g))]
                     for p, g in b.groupby('project')],
    lines_hist=[[int(k), int(v)] for k, v in
                b['prior_lines'].dropna().astype(int).value_counts().sort_index().items()],
)
# table 1 within the primary RRMM contrast
r['grp'] = r['dara']
_save = b
b = r.assign(tx=r['dara'])
coh['table1_rrmm_cols'] = ['Naive', 'Refractory', 'All']
coh['table1_rrmm'] = table1(['Naive', 'Refractory'], 'tx')
b = _save

# exposure prevalence: treated patients with a record (prior_lines >= 1)
tr = b[b['hist_known'] & (b['prior_lines'].fillna(0) >= 1)]
rr = tr[tr['stage'] == 'RRMM']
expo = []
for col, (name, cls) in TC.DRUGS.items():
    for lab, sub in [('treated', tr), ('rrmm', rr)]:
        v = sub[f'any_{col}'].dropna()
        if lab == 'treated':
            row = dict(drug=name, cls=cls, n=int(len(v)),
                       exposed=int(v.isin(['Exposed', 'Refractory']).sum()),
                       refractory=int((v == 'Refractory').sum()),
                       last=int(sub[f'last_{col}'].isin(['Exposed', 'Refractory']).sum()))
        else:
            row.update(n_rrmm=int(len(v)),
                       exposed_rrmm=int(v.isin(['Exposed', 'Refractory']).sum()),
                       refractory_rrmm=int((v == 'Refractory').sum()))
    expo.append(row)
coh['exposure_agents'] = sorted(expo, key=lambda d: -d['exposed'])
cls_rows = []
for cls in TC.CLASS_ORDER:
    v = tr[f'class_{cls}'].dropna()
    cls_rows.append(dict(cls=cls, n=int(len(v)),
                         exposed=int(v.isin(['Exposed', 'Refractory']).sum()),
                         refractory=int((v == 'Refractory').sum())))
coh['exposure_classes'] = cls_rows
coh['n_treated_record'] = int(len(tr))
coh['n_treated_record_rrmm'] = int(len(rr))
for k in ['triple_exp', 'triple_ref', 'penta_exp', 'penta_ref']:
    v = tr[k].dropna()
    coh[k] = [int((v == 'Yes').sum()), int(len(v))]
coh['last_line_top'] = [[k, int(v)] for k, v in
                        tr['last_line_text'].dropna().value_counts().head(14).items()]
coh['dara_last'] = [int(tr['dara_last'].isin(['Exposed', 'Refractory']).sum()),
                    int(tr['dara_last'].notna().sum())]
# agent x patient matrix for RRMM with a record, sorted by Dara status / lines
mat_agents = [c for c, _ in sorted(TC.DRUGS.items(),
              key=lambda kv: (TC.CLASS_ORDER.index(kv[1][1]), kv[0]))
              if rr[f'any_{c}'].isin(['Exposed', 'Refractory']).sum() >= 1]
rr_sorted = rr.assign(_d=rr['dara'].map({'Naive': 0, 'Exposed': 1, 'Refractory': 2,
                                         'On Dara': 3})).sort_values(
    ['_d', 'prior_lines', 'patient'])
coh['matrix'] = dict(
    agents=[TC.DRUGS[c][0] for c in mat_agents],
    classes=[TC.DRUGS[c][1] for c in mat_agents],
    patients=[[p, d if isinstance(d, str) else 'Unknown',
               jf(l, 0), [{'Not given': 0, 'Exposed': 1, 'Refractory': 2}.get(x, -1)
                          for x in row]]
              for p, d, l, row in zip(rr_sorted['patient'], rr_sorted['dara'],
                                      rr_sorted['prior_lines'],
                                      rr_sorted[[f'any_{c}' for c in mat_agents]].values)])
# sample-level: on-treatment biopsies
coh['on_dara_samples'] = [[p, t, int(n)] for p, t, n in
                          O[O['on_dara']].groupby(['project', 'time']).size()
                          .reset_index().values]
R['cohort'] = coh

# ======================================================== 2. descriptive, all stages
desc = {}
for g in GENES:
    desc[g] = {k: points(TMM.loc[b.index[b['tx'] == k], g]) for k in TXG}
R['descriptive_tx'] = dict(order=TXG, points=desc,
                           pf={k: [jf(100 * x, 3) for x in
                                   PR.loc[b.index[b['tx'] == k], T]] for k in TXG})
try:
    _kw = st.kruskal(*[TMM.loc[b.index[b['tx'] == k], T] for k in TXG
                       if k != 'Unknown' and (b['tx'] == k).sum() >= MIN_N])
    R['descriptive_tx']['kw_p'] = float(_kw.pvalue)
except ValueError:
    R['descriptive_tx']['kw_p'] = None

# ======================================================== 3. primary + comparators
na = r.index[r['dara'] == 'Naive']
rf = r.index[r['dara'] == 'Refractory']
prim = {}
for g in GENES:
    e = mwu(TMM.loc[na, g], TMM.loc[rf, g])
    e['pf'] = mwu(100 * PR.loc[na, g], 100 * PR.loc[rf, g])
    e['points'] = {'Naive': points(TMM.loc[na, g]), 'Refractory': points(TMM.loc[rf, g])}
    e['pf_points'] = {'Naive': [jf(100 * x, 3) for x in PR.loc[na, g]],
                      'Refractory': [jf(100 * x, 3) for x in PR.loc[rf, g]]}
    prim[g] = e
qs = bh([prim[g]['p'] for g in TC.COMPARATORS])
for g, q in zip(TC.COMPARATORS, qs):
    prim[g]['q'] = q
prim[T]['q'] = prim[T]['p']           # single pre-specified test
qpf = bh([prim[g]['pf']['p'] for g in TC.COMPARATORS])
for g, q in zip(TC.COMPARATORS, qpf):
    prim[g]['pf']['q'] = q
prim[T]['pf']['q'] = prim[T]['pf']['p']
R['primary'] = prim

# The record rule was tightened on 2026-10-21: zero-filled refractory flags with no
# line count and no regimen text no longer make a blank Dara field "not given".
# The first-reported version (those patients counted as Dara-naive) is recomputed
# here so the report can show both.
old_extra = b.index[(b['stage'] == 'RRMM') & ~b['on_dara'] & b['flags_only']
                    & b['any_Daratumumab'].isna() & (b['project'] != 'BISE JnJ')]
na_old = na.append(old_extra)
dch = dict(n_old=int(len(na_old)), n_new=int(len(na)),
           moved=[[O.loc[i, 'patient'], O.loc[i, 'project'], O.loc[i, 'dyscrasia']
                   if isinstance(O.loc[i, 'dyscrasia'], str) else 'Unknown',
                   jf(TMM.loc[i, T], 1)] for i in old_extra],
           genes={})
for g in GENES:
    dch['genes'][g] = dict(old=mwu(TMM.loc[na_old, g], TMM.loc[rf, g]),
                           new={k: prim[g][k] for k in ['n_a', 'n_b', 'med_a', 'med_b',
                                                        'log2fc', 'p']})
dch['pf_old'] = mwu(100 * PR.loc[na_old, T], 100 * PR.loc[rf, T])
R['definition_change'] = dch


# adjusted models (post-hoc): log2(TMM+1) ~ refractory + covariates, HC3 SE;
# and the same on ranks.
def design(sub, covs):
    X = pd.DataFrame(index=sub.index)
    X['refractory'] = (sub['dara'] == 'Refractory').astype(float)
    for c in covs:
        if c == 'prior_lines':
            X['prior_lines'] = sub['prior_lines'].astype(float)
        elif c == 'HP':
            X['HP+'] = sub['HP_call'].map({'Yes': 1.0, 'No': 0.0})
        elif c == 'prolif':
            X['prolif high'] = sub['prolif'].map({'High': 1.0, 'Low': 0.0})
        elif c == 'Method':
            X['SPID'] = sub['Method'].map({'SPID': 1.0, 'MARS': 0.0})
        elif c == 'chr1q':
            X['1q amp'] = sub['chr1q'].astype(str).str.lower().isin(
                ['amp', 'gain', 'amplified']).astype(float).where(sub['chr1q'].notna())
    X = X.dropna()
    return sm.add_constant(X)


MODELS = [('unadjusted', []),
          ('+ prior lines', ['prior_lines']),
          ('+ HP + proliferation', ['HP', 'prolif']),
          ('+ lines + HP + proliferation', ['prior_lines', 'HP', 'prolif']),
          ('+ lines + HP + proliferation + platform', ['prior_lines', 'HP', 'prolif', 'Method'])]


def fit(g, sub, covs, rank=False):
    X = design(sub, covs)
    y = np.log2(TMM.loc[X.index, g].astype(float) + 1)
    if rank:
        y = y.rank() / len(y)
    m = sm.OLS(y, X).fit(cov_type='HC3')
    ci = m.conf_int().loc['refractory']
    return dict(n=int(len(X)), n_ref=int(X['refractory'].sum()),
                beta=jf(m.params['refractory']), lo=jf(ci[0]), hi=jf(ci[1]),
                p=jf(m.pvalues['refractory'], 12),
                terms={k: [jf(m.params[k]), jf(m.pvalues[k], 12)]
                       for k in m.params.index if k not in ('const',)})


adj = {g: [dict(model=lab, **fit(g, r, covs)) for lab, covs in MODELS] for g in GENES}
adj_rank = {g: [dict(model=lab, **fit(g, r, covs, rank=True)) for lab, covs in MODELS]
            for g in GENES}
R['adjusted'] = dict(log2=adj, rank=adj_rank,
                     note='OLS with HC3 standard errors; outcome log2(TMM-CPM + 1) '
                          '(rank model: outcome = rank / n). Coefficient = refractory '
                          'minus naive. Complete-case on the covariates in each model.')

# lines overlap and strata
lines_pts = [[jf(l, 0), jf(np.log1p(TMM.loc[i, T]), 4), d, p] for i, l, d, p in
             zip(r.index, r['prior_lines'], r['dara'], r['patient'])]
strata = []
for lab, lo, hi in [('1 prior line', 1, 1), ('2–3 prior lines', 2, 3),
                    ('≥4 prior lines', 4, 99)]:
    s = r[(r['prior_lines'] >= lo) & (r['prior_lines'] <= hi)]
    e = mwu(TMM.loc[s.index[s['dara'] == 'Naive'], T],
            TMM.loc[s.index[s['dara'] == 'Refractory'], T])
    e['stratum'] = lab
    strata.append(e)
s = r[r['prior_lines'].isna()]
R['lines'] = dict(points=lines_pts, strata=strata,
                  n_missing={k: int((s['dara'] == k).sum()) for k in ['Naive', 'Refractory']},
                  by_group={k: [[int(a), int(c)] for a, c in
                                r.loc[r['dara'] == k, 'prior_lines'].dropna().astype(int)
                                .value_counts().sort_index().items()]
                            for k in ['Naive', 'Refractory']})

# FCRL2 vs prior lines within each Dara group (does it fall with lines at all?)
R['lines']['spearman'] = {}
for k in ['Naive', 'Refractory']:
    s = r[(r['dara'] == k) & r['prior_lines'].notna()]
    rho, p = st.spearmanr(s['prior_lines'], TMM.loc[s.index, T]) if len(s) > 4 else (None, None)
    R['lines']['spearman'][k] = dict(n=int(len(s)), rho=jf(rho), p=jf(p, 12))

# sensitivity splits (post-hoc)
sens = []
for lab, mask in [('MARS-seq only', r['Method'] == 'MARS'),
                  ('SPID only', r['Method'] == 'SPID'),
                  ('excluding CART project', r['project'] != 'CART'),
                  ('excluding BISE + Kydar (trial naive arms)',
                   ~r['project'].isin(['BISE JnJ', 'Kydar'])),
                  ('proliferation low only', r['prolif'] == 'Low'),
                  ('proliferation high only', r['prolif'] == 'High'),
                  ('HP− only', r['HP_call'] == 'No'),
                  ('HP+ only', r['HP_call'] == 'Yes')]:
    s = r[mask]
    for g in [T, 'CD38']:
        e = mwu(TMM.loc[s.index[s['dara'] == 'Naive'], g],
                TMM.loc[s.index[s['dara'] == 'Refractory'], g])
        e.update(split=lab, gene=g)
        sens.append(e)
R['sensitivity'] = sens

# project composition of the two arms
R['arm_projects'] = pd.crosstab(r['project'], r['dara']).reset_index().values.tolist()

# ======================================================== 3b. three groups (F7)
# Added on request after F1 was reported: NDMM (Dara-naive) as the untreated-
# disease anchor next to the two RRMM arms. Groups use `stage` as F1 does, so the
# RRMM arms are exactly F1's; myeloma-only and untreated-only are sensitivity rows.
G3 = ['NDMM', 'RRMM naive', 'RRMM refractory']
nd = b[(b['stage'] == 'NDMM') & (b['dara'] == 'Naive') & ~b['on_dara']]
grp3 = pd.concat([pd.Series('NDMM', index=nd.index),
                  r['dara'].map({'Naive': 'RRMM naive', 'Refractory': 'RRMM refractory'})])
PAIRS = [('NDMM', 'RRMM naive'), ('NDMM', 'RRMM refractory'), ('RRMM naive', 'RRMM refractory')]


def three(gs, gene, unit='tmm'):
    vals = {k: (TMM.loc[gs.index[gs == k], gene] if unit == 'tmm'
                else 100 * PR.loc[gs.index[gs == k], gene]) for k in G3}
    out = dict(groups={k: dict(n=int(len(v)), med=jf(v.median()), q25=jf(v.quantile(.25)),
                               q75=jf(v.quantile(.75))) for k, v in vals.items()})
    ok = [v for v in vals.values() if len(v) >= MIN_N]
    out['kw_p'] = float(st.kruskal(*ok).pvalue) if len(ok) == 3 else None
    pw = []
    for a_, c_ in PAIRS:
        e = mwu(vals[a_], vals[c_])
        pw.append(dict(a=a_, b=c_, log2fc=e.get('log2fc'), r_rb=e.get('r_rb'), p=e.get('p')))
    for d_, q_ in zip(pw, bh([d_['p'] for d_ in pw])):
        d_['q'] = q_                                   # BH over the 3 pairs, within gene
    out['pairs'] = pw
    out['points'] = {k: (points(v) if unit == 'tmm' else [jf(x, 3) for x in v])
                     for k, v in vals.items()}
    return out


tg3 = {g: three(grp3, g) for g in GENES}
for g, q in zip(GENES, bh([tg3[g]['kw_p'] for g in GENES])):
    tg3[g]['kw_q'] = q                                 # F7: BH over 5 genes
pf3 = {g: three(grp3, g, unit='pf') for g in GENES}
for g, q in zip(GENES, bh([pf3[g]['kw_p'] for g in GENES])):
    pf3[g]['kw_q'] = q


def fit3(gene, idx):
    sub = O.loc[idx]
    X3 = pd.DataFrame(index=idx)
    gg = grp3.loc[idx]
    X3['RRMM naive'] = (gg == 'RRMM naive').astype(float)
    X3['RRMM refractory'] = (gg == 'RRMM refractory').astype(float)
    X3['HP+'] = sub['HP_call'].map({'Yes': 1.0, 'No': 0.0})
    X3['prolif high'] = sub['prolif'].map({'High': 1.0, 'Low': 0.0})
    X3 = sm.add_constant(X3.dropna())
    y = np.log2(TMM.loc[X3.index, gene].astype(float) + 1)
    m = sm.OLS(y, X3).fit(cov_type='HC3')
    ci = m.conf_int()
    return dict(n=int(len(X3)), terms={k: [jf(m.params[k]), jf(ci.loc[k, 0]), jf(ci.loc[k, 1]),
                                           jf(m.pvalues[k], 12)]
                                       for k in m.params.index if k != 'const'})


adj3 = {g: fit3(g, grp3.index) for g in GENES}

# sensitivity: myeloma only (dyscrasia), untreated NDMM only
myel = grp3[~O.loc[grp3.index, 'dyscrasia'].isin(['NDAL', 'RRAL', 'NDSPC', 'MGRS'])]
untr = grp3[(grp3 != 'NDMM') | (O.loc[grp3.index, 'prior_lines'].fillna(0) == 0)]
sens3 = []
for lab, gs in [('as specified (stage field)', grp3),
                ('myeloma only — AL and plasmacytoma removed', myel),
                ('NDMM untreated only', untr)]:
    for g in [T, 'CD38']:
        e = three(gs, g)
        sens3.append(dict(split=lab, gene=g,
                          n={k: e['groups'][k]['n'] for k in G3},
                          med={k: e['groups'][k]['med'] for k in G3},
                          kw_p=e['kw_p'], pairs=[[d_['a'], d_['b'], d_['p']] for d_ in e['pairs']]))
_save = b
b = O.loc[grp3.index].assign(tx=grp3)
t1_3 = table1(G3, 'tx')
b = _save
R['three_groups'] = dict(order=G3, genes=tg3, pf=pf3, adjusted=adj3, sensitivity=sens3,
                         table1=t1_3, table1_cols=G3 + ['All'],
                         ndmm_composition=dict(
                             dyscrasia=O.loc[nd.index, 'dyscrasia'].fillna('Unknown')
                             .value_counts().to_dict(),
                             lines=O.loc[nd.index, 'prior_lines'].fillna(-1).astype(int)
                             .value_counts().to_dict(),
                             induction=O.loc[nd.index, 'last_line_text'].dropna()
                             .value_counts().to_dict(),
                             projects=O.loc[nd.index, 'project'].value_counts().to_dict()),
                         rrmm_al={k: int(((grp3 == k) & O.loc[grp3.index, 'dyscrasia']
                                          .isin(['RRAL'])).sum()) for k in G3})

# ======================================================== 4. drug classes (F3)
rr3 = b[(b['stage'] == 'RRMM') & ~b['on_dara'] & b['hist_known']].copy()
rr3['any_antiBCMA'] = rr3['class_Anti-BCMA'].map(
    {'Not given': 'No', 'Exposed': 'Yes', 'Refractory': 'Yes'})
rr3['any_asct'] = rr3['class_Auto-SCT'].map(
    {'Not given': 'No', 'Exposed': 'Yes', 'Refractory': 'Yes'})
for c in ['Carfilzomib', 'Pomalidomide', 'Lenalidomide', 'Bortezomib']:
    rr3[f'ref_{c}'] = rr3[f'any_{c}'].map({'Not given': 'No', 'Exposed': 'No',
                                           'Refractory': 'Yes'})
    rr3[f'exp_{c}'] = rr3[f'any_{c}'].map({'Not given': 'No', 'Exposed': 'Yes',
                                           'Refractory': 'Yes'})
rr3['dara_in_last'] = np.where(rr3['dara'].isin(['Exposed', 'Refractory']),
                               np.where(rr3['dara_last'].isin(['Exposed', 'Refractory']),
                                        'Yes', 'No'), None)
F3 = [('prior_lines', 'num', 'Prior lines (Spearman)'),
      ('triple_exp', 'cat', 'Triple-class exposed'),
      ('triple_ref', 'cat', 'Triple-class refractory'),
      ('penta_exp', 'cat', 'Penta-exposed'),
      ('penta_ref', 'cat', 'Penta-refractory'),
      ('imid_ref', 'cat', 'IMiD refractory'),
      ('pi_ref', 'cat', 'PI refractory'),
      ('ref_Lenalidomide', 'cat', 'Lenalidomide refractory'),
      ('exp_Pomalidomide', 'cat', 'Pomalidomide exposed'),
      ('exp_Carfilzomib', 'cat', 'Carfilzomib exposed'),
      ('any_antiBCMA', 'cat', 'Anti-BCMA exposed'),
      ('any_asct', 'cat', 'Prior auto-SCT'),
      ('dara_in_last', 'cat', 'Dara in the last line (among Dara-exposed)')]
f3 = []
for col, kind, lab in F3:
    s = rr3[rr3[col].notna()]
    if kind == 'num':
        rho, p = st.spearmanr(s[col].astype(float), TMM.loc[s.index, T])
        rho5, p5 = st.spearmanr(s[col].astype(float), TMM.loc[s.index, 'CD38'])
        f3.append(dict(col=col, label=lab, kind=kind, n=int(len(s)), rho=jf(rho),
                       p=float(p), cd38_rho=jf(rho5), cd38_p=float(p5)))
        continue
    no, yes = s.index[s[col] == 'No'], s.index[s[col] == 'Yes']
    if min(len(no), len(yes)) < MIN_N:
        f3.append(dict(col=col, label=lab, kind=kind, n_a=int(len(no)), n_b=int(len(yes)),
                       p=None, skipped=f'group below {MIN_N}'))
        continue
    e = mwu(TMM.loc[no, T], TMM.loc[yes, T])
    e5 = mwu(TMM.loc[no, 'CD38'], TMM.loc[yes, 'CD38'])
    e.update(col=col, label=lab, kind=kind, cd38_log2fc=e5['log2fc'], cd38_p=e5['p'],
             points={'No': points(TMM.loc[no, T]), 'Yes': points(TMM.loc[yes, T])})
    f3.append(e)
q3 = bh([d.get('p') for d in f3])
for d, q in zip(f3, q3):
    d['q'] = q
q3c = bh([d.get('cd38_p') for d in f3])
for d, q in zip(f3, q3c):
    d['cd38_q'] = q
R['drug_classes'] = dict(n=int(len(rr3)), rows=f3)

# ======================================================== 4b. after anti-BCMA / anti-GPRC5D
# Descriptive by design (small n): no family, p-values unadjusted. One biopsy per
# patient: a patient with any biopsy taken after anti-GPRC5D (else anti-BCMA)
# therapy contributes their latest such biopsy; everyone else keeps the first-
# biopsy row used throughout. Exposure = block 1 (with the block-2 rule) plus two
# by-design cases the sheet leaves blank: CAR-T project 'Post' biopsies are after
# anti-BCMA CAR-T, and BISE Tal-D / Tal-DP on-treatment biopsies are on
# talquetamab (paired panel only).
import anndata as _ad
import scipy.sparse as _sp
_a = _ad.read_h5ad(TC.H5AD, backed='r')
_m20 = ((_a.obs['Populations_with_pc_and_pb_wide'].astype(str) == 'Malignant').values &
        (pd.to_numeric(_a.obs['psbulk_cells'], errors='coerce') >= 20).values)
idx20 = list(_a.obs_names[_m20])
_raw20 = _a.obs.loc[idx20]
_b20 = TC.CM.build_obs(_raw20)
_t20 = TC.build_tx(_raw20, _b20)
o20 = _b20.drop(columns=[c for c in _t20.columns if c in _b20.columns]).join(_t20)
# normalisation over every malignant pseudobulk >= 20 cells, main gene universe —
# used only for 20-49-cell biopsies and the paired panel
_pos = pd.Index(_a.obs_names).get_indexer(idx20)
_gi = pd.Index(_a.var_names).get_indexer(D['genes'])
_C = _a.layers['counts'][_pos][:, _gi]
_C = np.rint(_C.toarray() if _sp.issparse(_C) else np.asarray(_C)).astype(float)
_nf = TC.CM.tmm_factors(_C)
_gsel = [D['genes'].index(g) for g in GENES]
tmm20 = pd.DataFrame(_C[:, _gsel] / (_C.sum(1) * _nf)[:, None] * 1e6, index=idx20, columns=GENES)
_P = _a.layers['psbulk_props'][_pos][:, pd.Index(_a.var_names).get_indexer(GENES)]
pr20 = pd.DataFrame(_P.toarray() if _sp.issparse(_P) else np.asarray(_P), index=idx20, columns=GENES)
o20['cells'] = pd.to_numeric(o20['cells'], errors='coerce')

_ex = lambda s: s.isin(['Exposed', 'Refractory'])
o20['xB'] = _ex(o20['class_Anti-BCMA'])
o20['xG'] = _ex(o20['class_Anti-GPRC5D'])
_cart_post = o20['project'].eq('CART') & o20['time'].eq('Post')
o20.loc[_cart_post, 'xB'] = True
o20['by_design'] = np.where(_cart_post, 'post anti-BCMA CAR-T (study design)', '')
_bise_arm = o20['patient'].map(dict(zip(O['patient'], O['bise_arm'])))
o20['on_talq'] = (o20['project'].eq('BISE JnJ') & o20['time'].isin(['C1D22', 'C3D1'])
                  & _bise_arm.isin(['TAL-D', 'TAL-DP']))

TCR = ['No T-cell redirection · Dara-naive', 'No T-cell redirection · Dara-refractory',
       'Anti-BCMA', 'Anti-GPRC5D (all also anti-BCMA)']
AGENTS_TCR = [('Belantamab', 'belantamab'), ('Teclistamab', 'teclistamab'),
              ('BiTE-BCMA', 'BCMA bispecific'), ('CART', 'anti-BCMA CAR-T'),
              ('Talquetamab', 'talquetamab')]
pick, gname = {}, {}
# RRMM is a patient-level property here: a post-treatment biopsy can carry a blank stage
_rr_pats = set(o20.loc[(o20['stage'] == 'RRMM') | o20['project'].eq('BISE JnJ'), 'patient'])
for pat, s in o20[o20['patient'].isin(_rr_pats)].groupby('patient'):
    s = s.sort_values('biopsy')
    for flag, lab in [('xG', TCR[3]), ('xB', TCR[2])]:
        e = s[s[flag]]
        if len(e):
            deep = e[e['cells'] >= 50]
            pick[pat] = (deep if len(deep) else e).index[-1]
            gname[pat] = lab
            break
for i in r.index:                                  # comparators: the primary's rows
    pat = O.loc[i, 'patient']
    if pat not in pick:
        pick[pat] = i
        gname[pat] = TCR[0] if O.loc[i, 'dara'] == 'Naive' else TCR[1]


def _agents(i):
    out = []
    for col, lab in AGENTS_TCR:
        v = o20.loc[i, f'any_{col}'] if i in o20.index else None
        if v in ('Exposed', 'Refractory'):
            out.append(f'{lab} ({v.lower()})')
    if i in o20.index and o20.loc[i, 'by_design']:
        out.append(o20.loc[i, 'by_design'])
    return '; '.join(out)


rows_tcr = []
for pat, i in pick.items():
    deep = o20.loc[i, 'cells'] >= 50 if i in o20.index else True
    src = TMM if (deep and i in TMM.index) else tmm20
    srcp = PR if (deep and i in PR.index) else pr20
    rows_tcr.append(dict(patient=pat, group=gname[pat], idx=i, deep=bool(deep),
                         cells=int(o20.loc[i, 'cells']) if i in o20.index else int(O.loc[i, 'cells']),
                         time=o20.loc[i, 'time'] if i in o20.index else O.loc[i, 'time'],
                         dyscrasia=(o20.loc[i, 'dyscrasia'] if i in o20.index else O.loc[i, 'dyscrasia']),
                         lines=jf(o20.loc[i, 'prior_lines'] if i in o20.index else O.loc[i, 'prior_lines'], 0),
                         agents=_agents(i),
                         **{g: jf(src.loc[i, g], 2) for g in GENES},
                         **{f'pf_{g}': jf(100 * srcp.loc[i, g], 2) for g in GENES}))
TT = pd.DataFrame(rows_tcr)
TT['dyscrasia'] = TT['dyscrasia'].where(TT['dyscrasia'].notna(), None)
ref_vals = TT.loc[(TT['group'] == TCR[1]) & TT['deep'], T].astype(float).values
TT['pctile_vs_refr'] = [jf(100 * (ref_vals < v).mean() + 50 * (ref_vals == v).mean(), 0)
                        for v in TT[T].astype(float)]
tcr = dict(order=TCR, genes={}, pf={}, n={}, n_shallow={})
deepT = TT[TT['deep']]
for g in GENES:
    vals = {k: deepT.loc[deepT['group'] == k, g].astype(float) for k in TCR}
    pfv = {k: deepT.loc[deepT['group'] == k, f'pf_{g}'].astype(float) for k in TCR}
    tcr['genes'][g] = dict(
        groups={k: dict(n=int(len(v)), med=jf(v.median()), q25=jf(v.quantile(.25)),
                        q75=jf(v.quantile(.75))) for k, v in vals.items()},
        points={k: points(v) for k, v in vals.items()},
        vs_refr={k: mwu(vals[TCR[1]], vals[k]) for k in TCR[2:]},
        pf={k: jf(v.median()) for k, v in pfv.items()},
        pf_vs_refr={k: mwu(pfv[TCR[1]], pfv[k]) for k in TCR[2:]})
    for k in TCR[2:]:
        for key in ('vs_refr', 'pf_vs_refr'):
            tcr['genes'][g][key][k].pop('points', None)
tcr['scatter'] = {g2: [[jf(np.log1p(float(x)), 4), jf(np.log1p(float(y)), 4), grp, pat]
                       for x, y, grp, pat in zip(deepT[g2], deepT[T], deepT['group'], deepT['patient'])]
                  for g2 in ['GPRC5D', 'TNFRSF17', 'FCRL5']}
tcr['n'] = {k: int((deepT['group'] == k).sum()) for k in TCR}
tcr['n_shallow'] = {k: int(((TT['group'] == k) & ~TT['deep']).sum()) for k in TCR}
tcr['patients'] = [{k: (None if (isinstance(v, float) and not np.isfinite(v)) else v)
                    for k, v in row.items() if k != 'idx'}
                   for row in TT[TT['group'].isin(TCR[2:])].sort_values(['group', T]).to_dict('records')]

# paired: unexposed biopsy, then a biopsy after / on anti-BCMA or anti-GPRC5D
prs = []
for pat, s in o20.groupby('patient'):
    s = s.sort_values('biopsy')
    pre = s[~s['xB'] & ~s['xG'] & ~s['on_talq'] & s['time'].eq('Pre')]
    post = s[s['xB'] | s['xG'] | s['on_talq']]
    if len(pre) and len(post) and post['biopsy'].max() > pre['biopsy'].min():
        i0, i1 = pre.index[0], post.index[-1]
        what = ('on talquetamab (BISE Tal-DP / Tal-D)' if o20.loc[i1, 'on_talq']
                else _agents(i1) or 'anti-BCMA')
        prs.append(dict(patient=pat, after=what, time=[o20.loc[i0, 'time'], o20.loc[i1, 'time']],
                        cells=[int(o20.loc[i0, 'cells']), int(o20.loc[i1, 'cells'])],
                        **{g: [jf(np.log1p(tmm20.loc[i0, g]), 4), jf(np.log1p(tmm20.loc[i1, g]), 4)]
                           for g in GENES},
                        **{f'pf_{g}': [jf(100 * pr20.loc[i0, g], 2), jf(100 * pr20.loc[i1, g], 2)]
                           for g in GENES}))
tcr['pairs'] = prs
tcr['norm_check_rho'] = jf(st.spearmanr(TMM.loc[[i for i in TMM.index if i in tmm20.index], T],
                                        tmm20.loc[[i for i in TMM.index if i in tmm20.index], T]).correlation, 4)

# reconcile with cohort_characterisation slide 10 (>= 100 cells of any type, first
# biopsy). Optional: needs that project's cache; skipped if absent.
try:
    sys_path = str(HERE.parents[1] / 'cohort_characterisation')
    import sys as _sys
    if sys_path not in _sys.path:
        _sys.path.insert(0, sys_path)
    import bpc_analysis as _BA
    _A = pd.read_pickle(HERE.parents[1] / 'cohort_characterisation' / 'out' / 'all_ge100' / 'bpc_cache.pkl')
    _ab = _BA.prep(_A['obs'].loc[_A['base']])
    _rr = _ab[_ab['entity'] == 'RRMM']
    s10 = {}
    for lab, col in [('Anti-BCMA', 'class_Anti-BCMA'), ('Anti-GPRC5D', 'class_Anti-GPRC5D')]:
        pts = set(_rr.loc[_ex(_rr[col]), 'patient'])
        mal = o20[o20['patient'].isin(pts) & (o20['xB'] | o20['xG'])]
        s10[lab] = dict(n=len(pts), any20=int(mal['patient'].nunique()),
                        any50=int(mal.loc[mal['cells'] >= 50, 'patient'].nunique()),
                        no_malignant=sorted(pts - set(o20['patient'])))
    tcr['slide10'] = s10
except Exception as _e:  # pragma: no cover
    tcr['slide10'] = None
    tcr['slide10_err'] = str(_e)
R['tcell_redirect'] = tcr

# ======================================================== 5. paired on-Dara (F4)
pairs = []
for (proj, pat), g in O.groupby(['project', 'patient']):
    if proj not in TC.ON_DARA:
        continue
    pre = g[(g['time'] == 'Pre') & ~g['on_dara']]
    on = g[g['on_dara']]
    if len(pre) == 0 or len(on) == 0:
        continue
    i0 = pre.sort_values('biopsy').index[0]
    i1 = on.sort_values('biopsy').index[-1]
    traj = g.sort_values('biopsy')
    pairs.append(dict(project=proj, patient=pat, pre=i0, on=i1,
                      time_on=O.loc[i1, 'time'],
                      traj=[[O.loc[i, 'time'], jf(np.log1p(TMM.loc[i, T]), 4),
                             jf(100 * PR.loc[i, T], 3)] for i in traj.index],
                      cells=[int(O.loc[i0, 'cells']), int(O.loc[i1, 'cells'])]))
paired = dict(n=len(pairs), by_project={p: sum(1 for x in pairs if x['project'] == p)
                                         for p in TC.ON_DARA},
              trajectories=[dict(project=x['project'], patient=x['patient'],
                                 traj=x['traj'], cells=x['cells']) for x in pairs],
              genes={})
for g in GENES:
    a = np.array([TMM.loc[x['pre'], g] for x in pairs], float)
    c = np.array([TMM.loc[x['on'], g] for x in pairs], float)
    pa = np.array([PR.loc[x['pre'], g] for x in pairs], float) * 100
    pc = np.array([PR.loc[x['on'], g] for x in pairs], float) * 100
    lr = np.log2((c + 1) / (a + 1))
    res = dict(n=int(len(a)), med_pre=jf(np.median(a)), med_on=jf(np.median(c)),
               med_log2=jf(np.median(lr)),
               n_down2=int((lr <= -1).sum()), n_up2=int((lr >= 1).sum()),
               pairs=[[jf(np.log1p(x), 4), jf(np.log1p(y), 4), pr['project'], pr['patient']]
                      for x, y, pr in zip(a, c, pairs)],
               pf_pre=jf(np.median(pa)), pf_on=jf(np.median(pc)))
    try:
        res['p'] = float(st.wilcoxon(lr).pvalue)
    except ValueError:
        res['p'] = None
    try:
        res['pf_p'] = float(st.wilcoxon(pc - pa).pvalue)
    except ValueError:
        res['pf_p'] = None
    for proj in TC.ON_DARA:
        m = np.array([x['project'] == proj for x in pairs])
        if m.sum() >= 3:
            try:
                pp = float(st.wilcoxon(lr[m]).pvalue)
            except ValueError:
                pp = None
            res[f'{proj}_n'] = int(m.sum())
            res[f'{proj}_med_log2'] = jf(np.median(lr[m]))
            res[f'{proj}_p'] = pp
    paired['genes'][g] = res
qp = bh([paired['genes'][g]['p'] for g in GENES])
for g, q in zip(GENES, qp):
    paired['genes'][g]['q'] = q
R['paired'] = paired

# ======================================================== 6. later Dara response (F5)
lat = {}
pre_rows = b[~b['on_dara']]
s5 = pre_rows[pre_rows['dara_post'].isin(['Sensitive', 'Refractory'])]
for g in GENES:
    e = mwu(TMM.loc[s5.index[s5['dara_post'] == 'Sensitive'], g],
            TMM.loc[s5.index[s5['dara_post'] == 'Refractory'], g])
    e['points'] = {'Sensitive': points(TMM.loc[s5.index[s5['dara_post'] == 'Sensitive'], g]),
                   'Refractory': points(TMM.loc[s5.index[s5['dara_post'] == 'Refractory'], g])}
    lat[g] = e
q5 = bh([lat[g]['p'] for g in GENES])
for g, q in zip(GENES, q5):
    lat[g]['q'] = q
R['later_dara'] = dict(genes=lat, n=int(len(s5)),
                       projects=s5['project'].value_counts().to_dict(),
                       regimens=s5['post_line_text'].fillna('—').value_counts().head(8).to_dict(),
                       baseline_dara=s5['dara'].fillna('Unknown').value_counts().to_dict())


# secondary outcome sets (post-hoc): Kydar 6M landmark; BISE depth of response
def two(sub, col, a, c):
    out = {}
    for g in GENES:
        e = mwu(TMM.loc[sub.index[sub[col] == a], g], TMM.loc[sub.index[sub[col] == c], g])
        e['points'] = {a: points(TMM.loc[sub.index[sub[col] == a], g]),
                       c: points(TMM.loc[sub.index[sub[col] == c], g])}
        out[g] = e
    return out


ky = pre_rows[(pre_rows['project'] == 'Kydar') & pre_rows['kydar_resp_6M'].isin(['R', 'NR'])]
bi = pre_rows[(pre_rows['project'] == 'BISE JnJ') & pre_rows['bise_deep'].notna()]
R['later_dara']['kydar_6M'] = two(ky, 'kydar_resp_6M', 'R', 'NR')
R['later_dara']['bise_depth'] = two(bi, 'bise_deep', 'Deep (≥CR)', 'Not deep (<CR)')
R['later_dara']['bise_arms'] = bi['bise_arm'].value_counts().to_dict()

# Blueprint values for the CART-project patients — read by the CART script to
# check that the two processings of the same cells agree.
_c = b[b['project'] == 'CART']
R['bp_cart'] = {p: dict(tmm=jf(TMM.loc[i, T]), pf=jf(100 * PR.loc[i, T]),
                        method=O.loc[i, 'Method'], dara=O.loc[i, 'dara'])
                for i, p in zip(_c.index, _c['patient'])}

# ======================================================== write
json.dump(R, open(OUT, 'w'), indent=1, default=lambda x: jf(x) if isinstance(
    x, (np.floating, float)) else (int(x) if isinstance(x, np.integer) else str(x)))
print(f'wrote {OUT}  {OUT.stat().st_size:,} bytes')
p = R['primary'][T]
print(f"PRIMARY {T}: naive {p['med_a']:.1f} (n={p['n_a']}) vs refractory "
      f"{p['med_b']:.1f} (n={p['n_b']})  log2FC {p['log2fc']:.2f}  p={p['p']:.2g}")
for g in TC.COMPARATORS:
    e = R['primary'][g]
    print(f"  {g:9s} {e['med_a']:.1f} vs {e['med_b']:.1f}  log2FC {e['log2fc']:.2f}  "
          f"p={e['p']:.2g} q={e['q']:.2g}")
for m in R['adjusted']['log2'][T]:
    print(f"  adj {m['model']:42s} n={m['n']:3d} beta={m['beta']:.2f} "
          f"[{m['lo']:.2f},{m['hi']:.2f}] p={m['p']:.2g}")
for g in GENES:
    e = R['paired']['genes'][g]
    print(f"  paired {g:9s} n={e['n']} med log2 {e['med_log2']:.2f} p={e['p']} q={e['q']}")
for g in GENES:
    e = R['later_dara']['genes'][g]
    print(f"  laterDara {g:9s} S {e.get('med_a')} (n={e['n_a']}) vs R {e.get('med_b')} "
          f"(n={e['n_b']}) p={e.get('p')}")
