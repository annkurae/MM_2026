# -*- coding: utf-8 -*-
"""FCRL2 in the CAR-T cohort at single-cell resolution — writes
mars_fcrl2_tx_cart_results.json.

Source: cart_mm_project `adata_cart_spid_umap.h5ad` (all gatings, SPID, one
pre-infusion marrow per patient). Run with cart_env — that repo's canonical env.

The object re-processes Blueprint cells (Blueprint `adata_PC_and_TME_with_ann_
merged` -> Project == CART, Method == SPID), so it is NOT an independent cohort:
most of its patients with enough malignant cells already sit in the MARS/SPID
pseudobulk as Dara-refractory RRMM. What it adds is the cell level and the
canonical CAR-T outcome (xlsx cut-off 2024-04-09).

Clinical handling follows cart_mm_project docs/runlog/sections/03-clinical-eda.md:
healthy donors excluded; cart_p10 dropped from continuous PFS; cart_p78 6M/9M
labels set unknown. Malignant cells = `Populations == 'Malignant'` (annotation,
not gating). Expression from `layers['counts']`; `.raw` is scaled and never read.

Family F6 (pre-specified): 5 genes x CAR-T response at 6 months (the repo's
primary landmark), RRMM, >= MIN_CELLS malignant cells. BH over 5. 3M / 9M,
PFS Cox, the AL-inclusive and >= 20-cell repeats are post-hoc.
"""
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats as st
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings('ignore')
HERE = Path(__file__).resolve().parent
OUT = HERE / 'mars_fcrl2_tx_cart_results.json'
H5 = Path('/home/projects/amit/annaku/repos/cart_mm_project/data/processed/'
          'adata_cart_spid_umap.h5ad')

T = 'FCRL2'
GENES = ['FCRL2', 'CD38', 'FCRL5', 'GPRC5D', 'TNFRSF17']
MIN_CELLS = 50
MIN_CELLS_LOOSE = 20
NA_STR = {'nan': np.nan, 'NA': np.nan, 'None': np.nan, '': np.nan}


def jf(x, d=6):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return round(x, d) if math.isfinite(x) else None


def num(s):
    return pd.to_numeric(s.astype(str).replace(NA_STR), errors='coerce')


def txt(s):
    return s.astype(str).str.strip().replace(NA_STR)


def bh(ps):
    ok = [i for i, p in enumerate(ps) if p is not None and np.isfinite(p)]
    q = [None] * len(ps)
    if ok:
        for i, v in zip(ok, multipletests([ps[i] for i in ok], method='fdr_bh')[1]):
            q[i] = float(v)
    return q


def tmm_factors(C):
    import sys
    sys.path.insert(0, str(HERE.parent / 'mars_fcrl2_target_analysis'))
    from mars_fcrl2_common import tmm_factors as _t
    return _t(C)


# ------------------------------------------------------------------ load
import anndata as ad  # noqa: E402
a = ad.read_h5ad(H5, backed='r')
obs = a.obs
mal = np.where(obs['Populations'].astype(str).values == 'Malignant')[0]
X = a.layers['counts'][mal]
X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
cobs = obs.iloc[mal]
umi = np.asarray(X.sum(1)).ravel()
gi = {g: int(np.where(a.var_names == g)[0][0]) for g in GENES}
G = {g: np.asarray(X[:, gi[g]].todense()).ravel() for g in GENES}
pat = cobs['Hospital.Code'].astype(str).values

# ------------------------------------------------------------------ patient table
pt_obs = obs.drop_duplicates('Hospital.Code').set_index(
    obs.drop_duplicates('Hospital.Code')['Hospital.Code'].astype(str))
pt = pd.DataFrame(index=pt_obs.index)
pt['disease'] = txt(pt_obs['Disease'])
pt['age'] = num(pt_obs['age at Bx'])
pt['sex'] = num(pt_obs['Gender (0=M, 1=F)']).map({0: 'Male', 1: 'Female'})
pt['lines'] = num(pt_obs['No. of Pre-Biopsy Treatment Regimens'])
pt['emd'] = num(pt_obs['EMD (0=No, 1=Yes)']).map({0: 'No', 1: 'Yes'})
pt['r_iss'] = num(pt_obs['R-ISS'])
pt['triple_ref'] = num(pt_obs['Triple Ref.']).map({0: 'No', 1: 'Yes'})
pt['penta_exp'] = num(pt_obs['Penta Exp.']).map({0: 'No', 1: 'Yes'})
pt['light_chain'] = num(pt_obs['Inv. Light Chain (0=Kappa, 1=Lambda)']).map(
    {0: 'Kappa', 1: 'Lambda'})
hist = num(pt_obs['Daratumumab ref.']).notna() | pt['lines'].notna()
pt['hist'] = hist
for c in ['Bortezomib', 'Carfilzomib', 'Lenalidomide', 'Pomalidomide', 'Daratumumab',
          'Belantamab', 'Talquetamab', 'Teclistamab', 'BiTE-BCMA', 'Selinexor',
          'Venetoclax', 'Auto-SCT', 'Cyclophosphamide']:
    v = num(pt_obs[c]) if c in pt_obs else pd.Series(np.nan, index=pt.index)
    s = pd.Series(np.nan, index=pt.index, dtype=object)
    s[v == 1] = 'Exposed'
    s[v == 2] = 'Refractory'
    s[v.isna() & hist] = 'Not given'
    pt[f'any_{c}'] = s
pt['anti_bcma'] = np.where(pt[['any_Belantamab', 'any_Teclistamab', 'any_BiTE-BCMA']]
                           .isin(['Exposed', 'Refractory']).any(axis=1), 'Yes',
                           np.where(hist, 'No', None))
for k in ['3M', '6M', '9M']:
    pt[f'resp_{k}'] = txt(pt_obs[f'CART_response_{k}'])
pt['pfs'] = num(pt_obs['PFS'])
pt['pfs_e'] = num(pt_obs['PFS event'])
pt['best'] = txt(pt_obs['Best Response'])
# interim handling of clinical queries (cart_mm_project runlog 03)
pt.loc[pt.index == 'cart_p10', ['pfs', 'pfs_e']] = np.nan
pt.loc[pt.index == 'cart_p78', ['resp_6M', 'resp_9M']] = np.nan
pt = pt[pt['disease'] != 'Healthy']

# ------------------------------------------------------------------ per patient
rows = {}
genes_all = np.asarray(a.var_names)
pb_counts = {}
for p in pt.index:
    m = pat == p
    n = int(m.sum())
    if n == 0:
        rows[p] = dict(cells=0)
        continue
    u = umi[m]
    r = dict(cells=n, umi_med=jf(np.median(u)), umi_sum=jf(u.sum()))
    for g in GENES:
        c = G[g][m]
        mu = c.sum() / u.sum()
        exp_det = float(np.mean(1 - np.exp(-mu * u)))
        r[g] = dict(det=jf(np.mean(c > 0)), exp_det=jf(exp_det),
                    ratio=jf(np.mean(c > 0) / exp_det) if exp_det > 0 else None,
                    var_mean=jf(np.var(c / u * np.median(u)) / max(np.mean(c / u * np.median(u)), 1e-12)),
                    count=int(c.sum()))
    rows[p] = r
    pb_counts[p] = np.asarray(X[m].sum(0)).ravel()

# pseudobulk CPM / TMM over patients with >= MIN_CELLS_LOOSE malignant cells
pb_p = [p for p in pt.index if rows[p]['cells'] >= MIN_CELLS_LOOSE]
C = np.vstack([pb_counts[p] for p in pb_p]).astype(float)
gkeep = (C >= 5).sum(0) >= 5
Cf = C[:, gkeep]
lib = Cf.sum(1)
nf = tmm_factors(Cf)
tmm = Cf / (lib * nf)[:, None] * 1e6
gk = genes_all[gkeep]
for i, p in enumerate(pb_p):
    for g in GENES:
        j = int(np.where(gk == g)[0][0])
        rows[p][g]['tmm'] = jf(tmm[i, j])
        rows[p][g]['cpm'] = jf(Cf[i, j] / lib[i] * 1e6)

pt['cells'] = [rows[p]['cells'] for p in pt.index]
for g in GENES:
    pt[f'{g}_tmm'] = [rows[p].get(g, {}).get('tmm') for p in pt.index]
    pt[f'{g}_det'] = [rows[p].get(g, {}).get('det') for p in pt.index]
    pt[f'{g}_ratio'] = [rows[p].get(g, {}).get('ratio') for p in pt.index]
pt = pt.apply(lambda s: pd.to_numeric(s, errors='ignore') if s.name.endswith(
    ('_tmm', '_det', '_ratio')) else s)

R = {'meta': dict(source=str(H5), n_patients=int(len(pt)),
                  n_rrmm=int((pt['disease'] == 'RRMM').sum()),
                  n_al=int((pt['disease'] == 'AL').sum()),
                  n_malignant_cells=int(len(mal)),
                  min_cells=MIN_CELLS, min_cells_loose=MIN_CELLS_LOOSE,
                  n_ge_min=int((pt['cells'] >= MIN_CELLS).sum()),
                  n_ge_loose=int((pt['cells'] >= MIN_CELLS_LOOSE).sum()),
                  n_rrmm_ge_min=int(((pt['cells'] >= MIN_CELLS) &
                                     (pt['disease'] == 'RRMM')).sum()),
                  umi_per_cell_median=jf(np.median(umi)),
                  genes_tmm=int(gkeep.sum()),
                  handling='healthy donors excluded; cart_p10 out of continuous PFS; '
                           'cart_p78 6M/9M labels unknown (cart_mm_project runlog 03)')}

# ------------------------------------------------------------------ clinical summary
cl = {}
b = pt
cl['disease'] = b['disease'].value_counts().to_dict()
cl['age'] = [jf(b['age'].median()), jf(b['age'].quantile(.25)), jf(b['age'].quantile(.75)),
             int(b['age'].notna().sum())]
cl['female'] = [int((b['sex'] == 'Female').sum()), int(b['sex'].notna().sum())]
cl['lines'] = [jf(b['lines'].median()), jf(b['lines'].quantile(.25)),
               jf(b['lines'].quantile(.75)), int(b['lines'].notna().sum())]
cl['emd'] = [int((b['emd'] == 'Yes').sum()), int(b['emd'].notna().sum())]
cl['lambda'] = [int((b['light_chain'] == 'Lambda').sum()), int(b['light_chain'].notna().sum())]
cl['triple_ref'] = [int((b['triple_ref'] == 'Yes').sum()), int(b['triple_ref'].notna().sum())]
cl['penta_exp'] = [int((b['penta_exp'] == 'Yes').sum()), int(b['penta_exp'].notna().sum())]
cl['n_hist'] = int(b['hist'].sum())
cl['agents'] = []
for c in ['Daratumumab', 'Lenalidomide', 'Pomalidomide', 'Bortezomib', 'Carfilzomib',
          'Auto-SCT', 'Belantamab', 'Selinexor', 'Venetoclax', 'Talquetamab',
          'Teclistamab', 'BiTE-BCMA', 'Cyclophosphamide']:
    v = b[f'any_{c}'].dropna()
    cl['agents'].append([c, int(v.isin(['Exposed', 'Refractory']).sum()),
                         int((v == 'Refractory').sum()), int(len(v))])
cl['anti_bcma'] = [int((b['anti_bcma'] == 'Yes').sum()), int(b['anti_bcma'].notna().sum())]
for k in ['3M', '6M', '9M']:
    cl[f'resp_{k}'] = b[f'resp_{k}'].value_counts().to_dict()
cl['best'] = b['best'].value_counts().to_dict()
cl['pfs_median_days'] = None
try:
    from lifelines import KaplanMeierFitter
    s = b.dropna(subset=['pfs', 'pfs_e'])
    km = KaplanMeierFitter().fit(s['pfs'], s['pfs_e'])
    cl['pfs_median_days'] = jf(km.median_survival_time_)
    cl['pfs_n'] = int(len(s))
except Exception as e:  # pragma: no cover
    cl['pfs_err'] = str(e)
cl['cells_hist'] = [int(x) for x in np.sort(pt['cells'].values)]
R['clinical'] = cl

# ------------------------------------------------------------------ cell-level detection
ok = pt[pt['cells'] >= MIN_CELLS]
det = {}
for g in GENES:
    obs_d = ok[f'{g}_det'].astype(float)
    exp_d = np.array([rows[p][g]['exp_det'] for p in ok.index], float)
    nz = exp_d > 0                     # patients with no counts carry no ratio
    ratio = obs_d.values[nz] / exp_d[nz]
    det[g] = dict(n=int(len(ok)), n_ratio=int(nz.sum()),
                  det_med=jf(100 * obs_d.median()),
                  det_q25=jf(100 * obs_d.quantile(.25)), det_q75=jf(100 * obs_d.quantile(.75)),
                  exp_med=jf(100 * np.median(exp_d)),
                  ratio_med=jf(np.median(ratio)),
                  ratio_q25=jf(np.quantile(ratio, .25)), ratio_q75=jf(np.quantile(ratio, .75)),
                  p_ratio=jf(st.wilcoxon(obs_d.values - exp_d).pvalue, 12),
                  points=[[jf(100 * e, 3), jf(100 * o, 3), p] for e, o, p in
                          zip(exp_d, obs_d.values, ok.index)],
                  depth_rho=jf(st.spearmanr(ok['cells'], obs_d).correlation))
R['detection'] = det
R['detection_note'] = (
    'Expected detection under uniform expression: each cell c in patient i draws '
    'Poisson(mu_g,i x UMI_c), with mu_g,i the gene\'s share of that patient\'s '
    'malignant pseudobulk; expected fraction positive = mean_c(1 - exp(-mu x UMI_c)). '
    'Observed / expected < 1 means the counts are more clumped than uniform '
    'sampling allows (a positive subpopulation, or transcriptional bursting); '
    '~1 means the low fraction is what depth alone predicts.')

# ------------------------------------------------------------------ co-detection
okp = set(ok.index)
mm = np.isin(pat, list(okp))
co = {}
f2 = G[T][mm] > 0
uu = umi[mm]
pp = pat[mm]
# strata: patient x within-patient UMI tertile
strata = np.empty(mm.sum(), dtype=object)
for p in okp:
    w = pp == p
    qs = np.quantile(uu[w], [1 / 3, 2 / 3])
    strata[w] = [f'{p}|{int(np.searchsorted(qs, x, side="right"))}' for x in uu[w]]
for g in GENES[1:]:
    gb = G[g][mm] > 0
    num_, den_ = 0.0, 0.0
    tables = []
    for s in np.unique(strata):
        w = strata == s
        a11 = np.sum(f2[w] & gb[w]); a10 = np.sum(f2[w] & ~gb[w])
        a01 = np.sum(~f2[w] & gb[w]); a00 = np.sum(~f2[w] & ~gb[w])
        nn = a11 + a10 + a01 + a00
        if nn == 0:
            continue
        num_ += a11 * a00 / nn
        den_ += a10 * a01 / nn
        tables.append(np.array([[a11, a10], [a01, a00]]))
    from statsmodels.stats.contingency_tables import StratifiedTable
    stt = StratifiedTable(tables)
    lo, hi = stt.oddsratio_pooled_confint()
    co[g] = dict(or_mh=jf(stt.oddsratio_pooled), lo=jf(lo), hi=jf(hi),
                 p=jf(stt.test_null_odds().pvalue, 12),
                 frac_given_fcrl2=jf(100 * gb[f2].mean()),
                 frac_given_not=jf(100 * gb[~f2].mean()),
                 n_fcrl2_pos=int(f2.sum()), n_cells=int(len(f2)))
R['coexpression'] = dict(genes=co, n_patients=len(okp),
                         note='Mantel-Haenszel odds ratio of co-detection, strata = '
                              'patient x within-patient UMI tertile, so neither '
                              'between-patient level nor per-cell depth drives it.')

# ------------------------------------------------------------------ CAR-T outcome
def mw(sub, col, gene, unit='tmm'):
    v = sub[f'{gene}_{unit}'].astype(float)
    a_, b_ = v[sub[col] == 'R'].dropna(), v[sub[col] == 'NR'].dropna()
    if len(a_) < 3 or len(b_) < 3:
        return dict(n_r=int(len(a_)), n_nr=int(len(b_)), p=None)
    p = st.mannwhitneyu(a_, b_, alternative='two-sided').pvalue
    return dict(n_r=int(len(a_)), n_nr=int(len(b_)), med_r=jf(a_.median()),
                med_nr=jf(b_.median()),
                log2fc=jf(np.log2((b_.median() + 1) / (a_.median() + 1)))
                if unit == 'tmm' else jf(b_.median() - a_.median()),
                p=float(p),
                points={'R': [jf(np.log1p(x) if unit == 'tmm' else 100 * x, 4) for x in a_],
                        'NR': [jf(np.log1p(x) if unit == 'tmm' else 100 * x, 4) for x in b_]})


out = {}
for lab, sub in [('rrmm', pt[(pt['disease'] == 'RRMM') & (pt['cells'] >= MIN_CELLS)]),
                 ('rrmm_al', pt[pt['cells'] >= MIN_CELLS]),
                 ('rrmm_loose', pt[(pt['disease'] == 'RRMM') & (pt['cells'] >= MIN_CELLS_LOOSE)])]:
    out[lab] = {}
    for k in ['3M', '6M', '9M']:
        out[lab][k] = {g: mw(sub, f'resp_{k}', g) for g in GENES}
        out[lab][k + '_det'] = {g: mw(sub, f'resp_{k}', g, unit='det') for g in GENES}
q6 = bh([out['rrmm']['6M'][g]['p'] for g in GENES])
for g, q in zip(GENES, q6):
    out['rrmm']['6M'][g]['q'] = q

# PFS Cox (post-hoc), per log2 unit of TMM-CPM
try:
    from lifelines import CoxPHFitter
    cox = {}
    s0 = pt[(pt['disease'] == 'RRMM') & (pt['cells'] >= MIN_CELLS)].dropna(subset=['pfs', 'pfs_e'])
    for g in GENES:
        d = pd.DataFrame({'T': s0['pfs'] / 30.44, 'E': s0['pfs_e'],
                          'x': np.log2(s0[f'{g}_tmm'].astype(float) + 1)}).dropna()
        f = CoxPHFitter().fit(d, 'T', 'E')
        cox[g] = dict(n=int(len(d)), events=int(d['E'].sum()),
                      hr=jf(np.exp(f.params_['x'])),
                      lo=jf(np.exp(f.confidence_intervals_.iloc[0, 0])),
                      hi=jf(np.exp(f.confidence_intervals_.iloc[0, 1])),
                      p=jf(f.summary['p'].iloc[0], 12))
    out['cox_pfs'] = cox
    # KM split at the FCRL2 median
    from lifelines import KaplanMeierFitter
    from lifelines.statistics import logrank_test
    med = s0[f'{T}_tmm'].median()
    hi_ = s0[s0[f'{T}_tmm'] > med]
    lo_ = s0[s0[f'{T}_tmm'] <= med]
    curves = {}
    for lab, s in [('> median', hi_), ('≤ median', lo_)]:
        k = KaplanMeierFitter().fit(s['pfs'] / 30.44, s['pfs_e'])
        sf = k.survival_function_.iloc[:, 0]
        curves[f'{lab} (n={len(s)})'] = dict(t=[jf(x, 3) for x in sf.index],
                                              s=[jf(x, 4) for x in sf.values],
                                              median=jf(k.median_survival_time_))
    lr = logrank_test(hi_['pfs'], lo_['pfs'], hi_['pfs_e'], lo_['pfs_e'])
    out['km'] = dict(curves=curves, p=jf(lr.p_value, 12), cut=jf(med))
except Exception as e:  # pragma: no cover
    out['cox_err'] = str(e)
R['outcome'] = out

# prior anti-BCMA exposure (belantamab etc.) vs BCMA and FCRL2 — descriptive
s = pt[(pt['cells'] >= MIN_CELLS) & pt['anti_bcma'].notna()]
pab = {}
for g in GENES:
    v = s[f'{g}_tmm'].astype(float)
    a_, b_ = v[s['anti_bcma'] == 'No'], v[s['anti_bcma'] == 'Yes']
    pab[g] = dict(n_no=int(len(a_)), n_yes=int(len(b_)), med_no=jf(a_.median()),
                  med_yes=jf(b_.median()),
                  p=jf(st.mannwhitneyu(a_, b_).pvalue, 12) if min(len(a_), len(b_)) >= 3 else None)
R['anti_bcma'] = pab

# ------------------------------------------------------------------ Blueprint overlap
BPJ = json.load(open(HERE / 'mars_fcrl2_tx_results.json'))['bp_cart']
bp_pat = set(BPJ)
shared = sorted(set(ok.index) & bp_pat)
xs = [BPJ[p]['tmm'] for p in shared]
ys = [rows[p][T]['tmm'] for p in shared]
xd = [BPJ[p]['pf'] for p in shared]
yd = [100 * rows[p][T]['det'] for p in shared]
R['overlap'] = dict(
    cart_ge_min=sorted(ok.index), in_blueprint=shared,
    only_cart=sorted(set(ok.index) - bp_pat),
    blueprint_cart_not_here=sorted(bp_pat - set(pt.index)),
    blueprint_methods={m: sum(1 for v in BPJ.values() if v['method'] == m)
                       for m in sorted({v['method'] for v in BPJ.values()})},
    rho_tmm=jf(st.spearmanr(xs, ys).correlation), rho_pf=jf(st.spearmanr(xd, yd).correlation),
    points=[[jf(np.log1p(x), 4), jf(np.log1p(y), 4), p] for x, y, p in zip(xs, ys, shared)])
R['patients'] = [dict(patient=p, disease=pt.loc[p, 'disease'], cells=int(pt.loc[p, 'cells']),
                      dara=pt.loc[p, 'any_Daratumumab'] if isinstance(pt.loc[p, 'any_Daratumumab'], str) else 'Unknown',
                      anti_bcma=pt.loc[p, 'anti_bcma'],
                      resp_6M=pt.loc[p, 'resp_6M'] if isinstance(pt.loc[p, 'resp_6M'], str) else None,
                      **{g: dict(tmm=rows[p].get(g, {}).get('tmm'),
                                 det=rows[p].get(g, {}).get('det'),
                                 exp_det=rows[p].get(g, {}).get('exp_det'))
                         for g in GENES})
                 for p in pt.index if pt.loc[p, 'cells'] >= MIN_CELLS_LOOSE]

json.dump(R, open(OUT, 'w'), indent=1,
          default=lambda x: jf(x) if isinstance(x, (np.floating, float))
          else (int(x) if isinstance(x, np.integer) else str(x)))
print(f'wrote {OUT}  {OUT.stat().st_size:,} bytes')
print(R['meta'])
for g in GENES:
    d = R['detection'][g]
    print(f"det {g:9s} obs {d['det_med']:.1f}%  exp {d['exp_med']:.1f}%  ratio {d['ratio_med']:.2f} "
          f"[{d['ratio_q25']:.2f}-{d['ratio_q75']:.2f}] p={d['p_ratio']:.2g}")
for g, d in R['coexpression']['genes'].items():
    print(f"co {g:9s} OR {d['or_mh']:.2f} [{d['lo']:.2f}-{d['hi']:.2f}] p={d['p']:.2g} "
          f"{d['frac_given_fcrl2']:.1f}% vs {d['frac_given_not']:.1f}%")
for g in GENES:
    e = R['outcome']['rrmm']['6M'][g]
    print(f"6M {g:9s} R {e.get('med_r')} (n={e['n_r']}) NR {e.get('med_nr')} (n={e['n_nr']}) "
          f"p={e.get('p')} q={e.get('q')}")
print(R['outcome'].get('cox_pfs'), R['outcome'].get('km', {}).get('p'))
print(R['overlap'])
