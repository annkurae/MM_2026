# -*- coding: utf-8 -*-
"""Baseline characterisation of the Blueprint malignant cohort -> bpc_results.json.

Descriptive only, by design (settled with the user): n (%), median [IQR],
missingness per variable, Kaplan-Meier estimates. No between-stratum tests.

Reads the cohort from bpc_common.load() and the CAR-T extract written by
bpc_cart.py (run that first, with cart_env).
"""
import json
import math
import re
import warnings
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.utils import median_survival_times

import bpc_common as B
from bpc_config import CART_JSON as CART_IN, Cfg, from_args

warnings.filterwarnings('ignore')
HERE = Path(__file__).resolve().parent
DAYS_PER_MONTH = 30.4375

CLASSES = ['PI', 'IMiD', 'Anti-CD38', 'Auto-SCT', 'Anti-BCMA', 'Anti-GPRC5D',
           'Alkylator / chemo', 'XPO1 inhibitor', 'BCL2 inhibitor']
AGENTS = ['Bortezomib', 'Carfilzomib', 'Ixazomib', 'Lenalidomide', 'Pomalidomide',
          'Thalidomide', 'Daratumumab', 'Auto-SCT', 'Cyclophosphamide', 'Chemotherapy',
          'Belantamab', 'Teclistamab', 'BiTE-BCMA', 'CART', 'Talquetamab', 'Selinexor',
          'Venetoclax', 'Dexamethasone', 'Prednisone']
AGENT_LABEL = {'CART': 'CAR-T', 'BiTE-BCMA': 'BCMA bispecific', 'Auto-SCT': 'ASCT'}
STATES = ['Not given', 'Exposed', 'Refractory']
LAST_CLASS_ORDER = ['Untreated', 'PI / IMiD-based', 'Induction + ASCT', 'Anti-CD38-based',
                    'T-cell redirecting / anti-BCMA', 'Selinexor / venetoclax',
                    'Chemotherapy only', 'Treated, last line not recorded', 'Not recorded']
POST_ORDER = ['DKRd (Kydar)', 'Tal-D / Tal-DP (BISE)', 'DPd (BISE)', 'CAR-T',
              'Anti-CD38 combination', 'PI / IMiD, no anti-CD38', 'Selinexor-based',
              'T-cell engager / anti-BCMA', 'ASCT / chemotherapy', 'Other',
              'None recorded']
MM_KM = ['NDMM naive', 'NDMM post-induction', 'RRMM', 'AL']
# Regimen abbreviations in the sheet (post-biopsy line, BISE arms) -> agents.
REG_TOKENS = re.compile(r'CART|ASCT|Chemo|Bela|Sel|Tal|Tec|[DKRPVITCd]')
TOKEN_AGENT = {'D': 'Daratumumab', 'K': 'Carfilzomib', 'R': 'Lenalidomide', 'P': 'Pomalidomide',
               'V': 'Bortezomib', 'I': 'Ixazomib', 'T': 'Thalidomide', 'C': 'Cyclophosphamide',
               'd': 'Dexamethasone', 'Sel': 'Selinexor', 'Tal': 'Talquetamab', 'Tec': 'Teclistamab',
               'Bela': 'Belantamab', 'CART': 'CART', 'ASCT': 'Auto-SCT', 'Chemo': 'Chemotherapy'}
TRIAL_SEG = {'Kydar': 'Kydar (DKRd)', 'BISE': 'BISE (Tal-D / Tal-DP / DPd)', 'CAR-T': 'CAR-T trial'}
TRIAL_ORDER = ['Kydar (DKRd)', 'BISE (Tal-D / Tal-DP / DPd)', 'CAR-T trial', 'Other care']
STEROIDS = {'Dexamethasone', 'Prednisone'}
PRECURSOR_KM = ['MGUS', 'SMM']


# ------------------------------------------------------------------ helpers
def jf(x, d=4):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return round(x, d) if math.isfinite(x) else None


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return jf(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if o is pd.NA or o is pd.NaT:
        return None
    return o


def num_summary(s):
    s = pd.to_numeric(s, errors='coerce')
    v = s.dropna()
    if not len(v):
        return dict(n=0, miss=int(len(s)))
    return dict(n=int(len(v)), miss=int(s.isna().sum()), med=jf(v.median(), 2),
                q1=jf(v.quantile(.25), 2), q3=jf(v.quantile(.75), 2),
                lo=jf(v.min(), 2), hi=jf(v.max(), 2))


def cat_summary(s, levels):
    s = s.astype(object).where(s.notna(), None)
    known = s.notna() & s.isin(levels)
    return dict(d=int(known.sum()), miss=int((~known).sum()),
                counts={lv: int((s == lv).sum()) for lv in levels})


def by_cols(df, cols, fn):
    out = {}
    for c in cols:
        sub = df if c == 'Total' else df[df['entity'] == c]
        out[c] = fn(sub)
    return out


def km(t, e, label=None):
    t = pd.to_numeric(t, errors='coerce')
    e = pd.to_numeric(e, errors='coerce')
    ok = t.notna() & e.notna()
    t, e = t[ok].astype(float), e[ok].astype(float)
    if len(t) < 2:
        return None
    f = KaplanMeierFitter().fit(t, e, label=label)
    sf = f.survival_function_.iloc[:, 0]
    ci = f.confidence_interval_
    med = f.median_survival_time_
    mci = median_survival_times(ci)
    lo, hi = (mci.iloc[0, 0], mci.iloc[0, 1]) if len(mci) else (np.nan, np.nan)
    # censor marks
    cens = sorted(set(round(float(x), 3) for x in t[e == 0]))
    return dict(n=int(len(t)), events=int(e.sum()),
                t=[jf(x, 3) for x in sf.index], s=[jf(x, 4) for x in sf.values],
                lo=[jf(x, 4) for x in ci.iloc[:, 0].values],
                hi=[jf(x, 4) for x in ci.iloc[:, 1].values],
                cens=cens, median=jf(med, 2), median_lo=jf(lo, 2), median_hi=jf(hi, 2),
                at=lambda_at(f))


def lambda_at(f):
    """Survival at 6/12/24/36 months (None past last follow-up)."""
    out = {}
    tmax = float(f.timeline.max())
    for m in (6, 12, 24, 36):
        out[str(m)] = jf(f.predict(m), 4) if m <= tmax else None
    return out


def at_risk(t, ticks):
    t = pd.to_numeric(t, errors='coerce').dropna()
    return [int((t >= x).sum()) for x in ticks]


def reverse_km_median(t, e):
    """Median follow-up by reverse Kaplan-Meier (censoring as the event)."""
    t = pd.to_numeric(t, errors='coerce')
    e = pd.to_numeric(e, errors='coerce')
    ok = t.notna() & e.notna()
    if ok.sum() < 2:
        return None
    f = KaplanMeierFitter().fit(t[ok], 1 - e[ok])
    return jf(f.median_survival_time_, 2)


# ------------------------------------------------------------------ derived
def last_class(r):
    if r.get('tx_state') == 'Untreated' or r.get('prior_lines') == 0:
        return 'Untreated'
    g = lambda a: r.get(f'last_{a}') in ('Exposed', 'Refractory')
    if any(g(a) for a in ['CART', 'BiTE-BCMA', 'Teclistamab', 'Talquetamab', 'Belantamab',
                          'Cevostamab']):
        return 'T-cell redirecting / anti-BCMA'
    if g('Daratumumab') or g('Elotuzumab'):
        return 'Anti-CD38-based'
    if g('Auto-SCT'):
        return 'Induction + ASCT'
    if any(g(a) for a in ['Bortezomib', 'Carfilzomib', 'Ixazomib', 'Lenalidomide',
                          'Pomalidomide', 'Thalidomide']):
        return 'PI / IMiD-based'
    if g('Selinexor') or g('Venetoclax'):
        return 'Selinexor / venetoclax'
    if g('Cyclophosphamide') or g('Chemotherapy'):
        return 'Chemotherapy only'
    if pd.notna(r.get('prior_lines')) and r.get('prior_lines') > 0:
        return 'Treated, last line not recorded'
    return 'Not recorded'


def lines_bin(v):
    if pd.isna(v):
        return None
    v = int(v)
    return '≥ 4' if v >= 4 else str(v)


def prep(b):
    b = b.copy()
    # An empty treatment record is not "not given": HIST_COLS includes CRF flags
    # that default to 0 for every row, so a patient with no line count and no
    # agent at all reads as untreated-by-every-drug. Treat that record as missing.
    # mars_fcrl2_tx_common (tightened 2026-10-21) already refuses zero-filled flags as
    # a record, so hist_known is False for them; their triple / penta flags still read
    # 'No' and must go missing too, or those rows use a different denominator.
    agents_any = b[[c for c in b.columns if c.startswith('any_')]].isin(['Exposed', 'Refractory']).any(axis=1)
    nonbise = ~b['project'].eq('BISE JnJ')
    empty = nonbise & ~agents_any & b['prior_lines'].isna() & (
        b['hist_known'] | b['triple_exp'].notna() | b['penta_exp'].notna())
    blk = [c for c in b.columns if c.startswith(('any_', 'last_', 'class_'))]
    for c in blk:
        b.loc[empty, c] = b.loc[empty, c].where(~b.loc[empty, c].eq('Not given'), np.nan)
    b.loc[empty, ['triple_exp', 'triple_ref', 'penta_exp', 'penta_ref', 'tx_state', 'dara']] = np.nan
    b.loc[empty, 'hist_known'] = False
    b.attrs['empty_record'] = sorted(b.loc[empty, 'patient'])

    # Block 2 (last regimen) is a subset of block 1 (all lines). Where an agent is
    # in block 2 but blank in block 1, block 1 takes the block-2 value.
    b2only = {}
    for a in B.TX.DRUGS:
        an, la = f'any_{a}', f'last_{a}'
        if an not in b or la not in b:
            continue
        m = b[la].isin(['Exposed', 'Refractory']) & ~b[an].isin(['Exposed', 'Refractory'])
        if m.any():
            b.loc[m, an] = b.loc[m, la]
            b2only[a] = sorted(b.loc[m, 'patient'])
    b.attrs['block2_only'] = b2only
    nb = ~b['project'].eq('BISE JnJ')
    for cls in B.TX.CLASS_ORDER:
        sub = b[[f'any_{c}' for c, (_, k) in B.TX.DRUGS.items() if k == cls]]
        v = pd.Series(np.nan, index=b.index, dtype=object)
        v[sub.eq('Not given').all(axis=1)] = 'Not given'
        v[sub.isin(['Exposed', 'Refractory']).any(axis=1)] = 'Exposed'
        v[sub.eq('Refractory').any(axis=1)] = 'Refractory'
        b.loc[nb, f'class_{cls}'] = v[nb]

    # Survival pairs: a time needs its event flag and vice versa; zero follow-up
    # (OS time 0, no death) carries no information and would drag the reverse-KM
    # follow-up estimate to 0. Inconsistent rows go to QC and leave the analysis.
    pfs_gt_os = b['pfs_m'].notna() & b['os_m'].notna() & (b['pfs_m'] > b['os_m'] + 0.05)
    zero = (b['os_m'] == 0) & (b['os_e'] != 1)
    excl = zero | pfs_gt_os
    b.attrs['pfs_gt_os'] = sorted(b.loc[pfs_gt_os, 'patient'])
    b.attrs['zero_fu'] = sorted(b.loc[zero, 'patient'])
    inc = {}
    for tc, ec in [('pfs_m', 'pfs_e'), ('os_m', 'os_e')]:
        bad = b[tc].isna() != b[ec].isna()
        inc[tc[:-2]] = sorted(b.loc[bad & ~excl, 'patient'])
        b.loc[bad, [tc, ec]] = np.nan
    b.attrs['incomplete_pair'] = inc
    b['surv_excl'] = excl
    b.loc[excl, ['pfs_m', 'pfs_e', 'os_m', 'os_e']] = np.nan
    # BISE: class flags from the trial table (refractoriness not recorded there)
    isb = b['project'].eq('BISE JnJ')
    b.loc[isb, 'class_PI'] = b.loc[isb, 'bise_prior_pi']
    b.loc[isb, 'class_IMiD'] = b.loc[isb, 'bise_prior_imid']
    b.loc[isb, 'class_Anti-CD38'] = b.loc[isb, 'any_Daratumumab']
    tri = isb & b['bise_prior_pi'].notna()
    b.loc[tri, 'triple_exp'] = np.where(
        b.loc[tri, ['bise_prior_pi', 'bise_prior_imid', 'any_Daratumumab']]
         .eq('Exposed').all(axis=1), 'Yes', 'No')
    b['last_class'] = [last_class(r) for r in b.to_dict('records')]
    b['lines_bin'] = b['prior_lines'].map(lines_bin)
    b['post_group_f'] = b['post_group'].fillna('None recorded')
    b['high_risk_any'] = b['high_risk_fish'].where(b['high_risk_fish'].notna(), b['high_risk_trial'])
    return b


# ------------------------------------------------------------------ table 1
def table1(b, cols):
    T = []

    def sec(title, rows):
        T.append(dict(title=title, rows=rows))

    def cat(label, col, levels, show=None, note=None, sub=None):
        d = by_cols(sub if sub is not None else b, cols, lambda x: cat_summary(x[col], levels))
        return dict(kind='cat', label=label, levels=show or levels, cells=d, note=note)

    def numr(label, col, unit='', note=None):
        return dict(kind='num', label=label, unit=unit, cells=by_cols(b, cols, lambda x: num_summary(x[col])),
                    note=note)

    sec('Demographics', [
        numr('Age at biopsy', 'age', 'years'),
        cat('Sex', 'sex', ['Female', 'Male']),
    ])
    sec('Disease at biopsy', [
        cat('Diagnosis detail', 'dys_detail', ['NDAL', 'RRAL', 'NDSPC', 'MGRS'],
            note='NDAL / RRAL = newly diagnosed / relapsed AL; NDSPC (solitary plasmacytoma) and MGRS are counted in MGUS'),
        numr('Time from diagnosis', 'time_from_dx', 'years'),
        cat('ISS stage', 'ISS', ['I', 'II', 'III']),
        cat('R-ISS stage', 'R_ISS', ['I', 'II', 'III']),
        cat('Heavy-chain isotype', 'heavy_chain', ['IgG', 'IgA', 'IgD', 'IgM', 'Light-chain only']),
        cat('Light chain', 'light_chain', ['Kappa', 'Lambda']),
        cat('Extramedullary disease', 'emd', ['Yes', 'No'], show=['Yes']),
    ])
    fish_rows = [dict(kind='flag', label='FISH performed',
                      cells=by_cols(b, cols, lambda x: dict(n=int(x['fish_any'].sum()), d=int(len(x)))))]
    for _, lab in B.FISH:
        fish_rows.append(cat(lab, 'f_' + lab, ['Yes', 'No'], show=['Yes']))
    fish_rows += [
        cat('IGH rearrangement', 'igh_rearr', ['Yes', 'No'], show=['Yes']),
        cat('High-risk FISH', 'high_risk_fish', ['Yes', 'No'], show=['Yes'],
            note='any of del(17p), t(4;14), t(14;16), t(14;20); denominator = all four tested'),
        cat('High-risk, trial-defined (BISE)', 'high_risk_trial', ['Yes', 'No'], show=['Yes'],
            note='BISE patient table; abnormality list not itemised'),
        cat('Cytogenetic risk', 'Cyto_Risk', ['Standard Risk', 'Single Hit', '2+ Hits'],
            note='Cyto_Risk as stored in the h5ad annotation'),
    ]
    sec('Cytogenetics (clinical FISH)', fish_rows)
    tx_rows = [
        numr('Prior lines of therapy', 'prior_lines'),
        cat('Prior lines', 'lines_bin', ['0', '1', '2', '3', '≥ 4']),
    ]
    for cls in CLASSES:
        tx_rows.append(dict(kind='expo', label=f'{cls}',
                            cells=by_cols(b, cols, lambda x, c=cls: cat_summary(
                                x[f'class_{c}'], STATES))))
    tx_rows += [
        cat('Triple-class exposed', 'triple_exp', ['Yes', 'No'], show=['Yes'],
            note='PI + IMiD + anti-CD38'),
        cat('Triple-class refractory', 'triple_ref', ['Yes', 'No'], show=['Yes']),
        cat('Penta-drug exposed', 'penta_exp', ['Yes', 'No'], show=['Yes']),
        cat('Penta-drug refractory', 'penta_ref', ['Yes', 'No'], show=['Yes']),
        cat('Last line before biopsy', 'last_class', LAST_CLASS_ORDER[:-1],
            note='from block 2 (last regimen) flags; precedence T-cell redirecting > anti-CD38 > ASCT > PI/IMiD'),
    ]
    sec('Treatment before biopsy', tx_rows)
    sec('Treatment after biopsy', [
        cat('Line after biopsy', 'post_group', POST_ORDER[:-1]),
    ])
    sec('Response to the post-biopsy line', [
        cat('Best response', 'best_response', B.BEST_ORDER),
        cat('Overall response (general_response)', 'response', ['R', 'NR']),
        cat('Depth of response (resp_group)', 'resp_group', ['deep', 'not_deep']),
    ])

    def surv(x):
        return dict(
            fu=reverse_km_median(x['os_m'], x['os_e']),
            n_os=int(x['os_m'].notna().sum()), deaths=int((x['os_e'] == 1).sum()),
            n_pfs=int(x['pfs_m'].notna().sum()), pfs_events=int((x['pfs_e'] == 1).sum()),
            pfs=(km(x['pfs_m'], x['pfs_e']) or {}).get('median'),
            os=(km(x['os_m'], x['os_e']) or {}).get('median'))
    sec('Follow-up from biopsy', [dict(kind='surv', label='Survival', cells=by_cols(b, cols, surv))])
    return T


# ------------------------------------------------------------------ blocks
def crosstab(b, row, col, rows, cols_):
    ct = pd.crosstab(b[row].fillna('—'), b[col].fillna('—'))
    return dict(rows=rows, cols=cols_,
                n=[[int(ct.at[r, c]) if (r in ct.index and c in ct.columns) else 0
                    for c in cols_] for r in rows])


def stacked(b, group_col, groups, val_col, levels, min_n=1, keep_missing=True):
    out = []
    for g in groups:
        x = b[b[group_col] == g] if g != 'All' else b
        if len(x) < min_n:
            continue
        cnt = {lv: int((x[val_col] == lv).sum()) for lv in levels}
        miss = int(len(x) - sum(cnt.values()))
        out.append(dict(group=g, n=int(len(x)), counts=cnt, missing=miss if keep_missing else 0))
    return out


def fish_block(b, ents):
    abn = [lab for _, lab in B.FISH]
    prev = []
    for lab in abn:
        row = dict(abn=lab, cells={})
        for e in ents + ['Total']:
            x = b if e == 'Total' else b[b['entity'] == e]
            s = x['f_' + lab]
            row['cells'][e] = dict(pos=int((s == 'Yes').sum()), d=int(s.notna().sum()))
        prev.append(row)
    tested = b[b['fish_any']]
    co = []
    for a in abn:
        r = []
        for c in abn:
            both = tested[['f_' + a, 'f_' + c]].dropna()
            r.append(dict(n=int(((both.iloc[:, 0] == 'Yes') & (both.iloc[:, 1] == 'Yes')).sum()),
                          d=int(len(both))))
        co.append(r)
    return dict(abn=abn, prev=prev, cooc=co, n_tested=int(len(tested)),
                risk=stacked(b, 'entity', ents, 'Cyto_Risk', ['Standard Risk', 'Single Hit', '2+ Hits']))


def exposure_block(b, ents):
    out = dict(classes={}, agents={})
    for e in ents + ['Total']:
        x = b if e == 'Total' else b[b['entity'] == e]
        out['classes'][e] = [dict(name=c, **cat_summary(x[f'class_{c}'], STATES)) for c in CLASSES]
        rows = []
        for a in AGENTS:
            col = f'any_{a}'
            if col not in x:
                continue
            s = cat_summary(x[col], STATES)
            last = int(x[f'last_{a}'].isin(['Exposed', 'Refractory']).sum()) if f'last_{a}' in x else 0
            rows.append(dict(name=AGENT_LABEL.get(a, a), key=a, last=last, **s))
        out['agents'][e] = rows
    return out


def matrix_block(b):
    """Patient x agent states for every patient with a treatment record."""
    x = b[(b['prior_lines'] > 0) | b['tx_state'].isin(['Dara-exposed', 'Dara-refractory',
                                                       'Treated, Dara-naive'])]
    x = x[x['hist_known'] | x['project'].eq('BISE JnJ')]
    ents = [e for e in B.ENTITIES if e in set(x['entity'])]
    agents = [a for a in AGENTS if f'any_{a}' in x and
              x[f'any_{a}'].isin(['Exposed', 'Refractory']).any()]
    rows = []
    for e in ents:
        xe = x[x['entity'] == e].sort_values(['prior_lines', 'patient'], ascending=[False, True])
        for _, r in xe.iterrows():
            st = []
            for a in agents:
                v = r.get(f'any_{a}')
                st.append({'Not given': 0, 'Exposed': 1, 'Refractory': 2}.get(v, -1))
            last = [1 if r.get(f'last_{a}') in ('Exposed', 'Refractory') else 0 for a in agents]
            rows.append(dict(p=r['patient'], e=e, l=jf(r['prior_lines'], 0), st=st, last=last,
                             study=r['study'], tri=r.get('triple_ref')))
    return dict(agents=[AGENT_LABEL.get(a, a) for a in agents], rows=rows)


def flow_block(b):
    left = [c for c in LAST_CLASS_ORDER if (b['last_class'] == c).any()]
    right = [c for c in POST_ORDER if (b['post_group_f'] == c).any()]
    links = []
    for l in left:
        for r in right:
            n = int(((b['last_class'] == l) & (b['post_group_f'] == r)).sum())
            if n:
                links.append(dict(s=l, t=r, n=n))
    return dict(left=left, right=right, links=links,
                nleft={l: int((b['last_class'] == l).sum()) for l in left},
                nright={r: int((b['post_group_f'] == r).sum()) for r in right})


def block3(b):
    rows = []
    for a in AGENTS:
        col = f'post_{a}'
        if col not in b:
            continue
        s = b[col]
        c = {k: int((s == k).sum()) for k in ['Sensitive', 'Refractory', 'Unknown']}
        if sum(c.values()):
            rows.append(dict(name=AGENT_LABEL.get(a, a), counts=c, n=sum(c.values())))
    rows.sort(key=lambda r: -r['n'])
    krd = b['krd_outcome'].value_counts().to_dict()
    return dict(rows=rows, krd={k: int(v) for k, v in krd.items()})


def response_block(b, ents):
    R = {}
    R['best_by_entity'] = stacked(b, 'entity', ents + ['All'], 'best_response', B.BEST_ORDER)
    groups = [g for g in POST_ORDER[:-1] if (b['post_group'] == g).sum() >= 3]
    R['best_by_post'] = stacked(b, 'post_group', groups, 'best_response', B.BEST_ORDER)
    defs = [('best_response', 'Best response (CRF / BISE IRC)', B.BEST_ORDER),
            ('response', 'Overall response, general_response', ['R', 'NR']),
            ('resp_group', 'Depth of response, resp_group', ['deep', 'not_deep'])]
    for suf in ['3M', '4M', '6M', '9M']:
        defs.append((f'pfs_resp_{suf}', f'Progression-free at {suf[:-1]} months', ['R', 'NR']))
        defs.append((f'pfs_resp_cens_{suf}', f'Progression-free at {suf[:-1]} months, censored', ['R', 'NR']))
    for suf in ['3M', '6M', '9M']:
        defs.append((f'kydar_resp_{suf}', f'Kydar response at {suf[:-1]} months', ['R', 'NR']))
    for suf in ['3M', '6M', '9M']:
        defs.append((f'kydar_resp_cens_{suf}', f'Kydar response at {suf[:-1]} months, censored', ['R', 'NR']))
    for suf in ['3M', '6M', '9M']:
        defs.append((f'cart_resp_{suf}', f'CAR-T response at {suf[:-1]} months (sheet)', ['R', 'NR']))
    defs.append(('bise_resp', 'BISE responder (≥ PR, IRC)', ['Responder', 'Non-responder']))
    defs.append(('bise_deep', 'BISE depth (≥ CR)', ['Deep (≥CR)', 'Not deep (<CR)']))
    tab = []
    for col, lab, lv in defs:
        if col not in b:
            continue
        s = b[col]
        c = {k: int((s == k).sum()) for k in lv}
        if not sum(c.values()):
            continue
        tab.append(dict(col=col, label=lab, levels=lv, counts=c, n=int(sum(c.values())),
                        miss=int(len(b) - sum(c.values()))))
    R['definitions'] = tab
    # agreement between definitions (patients with both)
    pairs = [('best_response', 'response'), ('response', 'pfs_resp_cens_6M'),
             ('best_response', 'pfs_resp_cens_6M'), ('resp_group', 'best_response'),
             ('pfs_resp_cens_3M', 'pfs_resp_cens_9M')]
    lv = {d[0]: d[2] for d in defs}
    lab = {d[0]: d[1] for d in defs}
    ag = []
    for a, c in pairs:
        x = b[b[a].isin(lv[a]) & b[c].isin(lv[c])]
        ag.append(dict(a=a, b=c, alab=lab[a], blab=lab[c], pairs=int(len(x)),
                       **crosstab(x, a, c, lv[a], lv[c])))
    R['agreement'] = ag
    return R


def survival_block(b):
    S = {}
    ticks = [0, 12, 24, 36, 48, 60, 72]

    def curves(groups, col, tcol, ecol):
        out = []
        for g in groups:
            x = b[b[col] == g]
            k = km(x[tcol], x[ecol], g)
            if k and k['n'] >= 3:
                k['group'] = g
                k['risk'] = at_risk(x[tcol], ticks)
                out.append(k)
        return out
    for ep, (tc, ec) in {'pfs': ('pfs_m', 'pfs_e'), 'os': ('os_m', 'os_e')}.items():
        S[f'{ep}_mm'] = curves(MM_KM, 'entity', tc, ec)
        S[f'{ep}_pre'] = curves(PRECURSOR_KM, 'entity', tc, ec)
        S[f'{ep}_study'] = curves(B.STUDIES, 'study', tc, ec)
        allk = km(b[tc], b[ec], 'All patients')
        allk['risk'] = at_risk(b[tc], ticks)
        S[f'{ep}_all'] = allk
        grp = []
        for g in POST_ORDER[:-1]:
            x = b[b['post_group'] == g]
            if len(x) >= 5:
                k = km(x[tc], x[ec], g)
                if k:
                    k['group'] = g
                    k['risk'] = at_risk(x[tc], ticks)
                    grp.append(k)
        S[f'{ep}_post'] = grp
    S['ticks'] = ticks
    # follow-up table
    fu = []
    for g in B.ENTITIES + ['All']:
        x = b if g == 'All' else b[b['entity'] == g]
        if not len(x):
            continue
        fu.append(dict(group=g, n=int(len(x)), n_surv=int(x['os_m'].notna().sum()),
                       zero=int(x['surv_excl'].sum()),
                       fu=reverse_km_median(x['os_m'], x['os_e']),
                       fu_max=jf(x['os_m'].max(), 1),
                       pfs_events=int((x['pfs_e'] == 1).sum()), deaths=int((x['os_e'] == 1).sum())))
    S['followup'] = fu
    # swimmer
    sw = []
    x = b[b['os_m'].notna() | b['pfs_m'].notna()]
    for e in B.ENTITIES:
        xe = x[x['entity'] == e].sort_values('os_m', ascending=False)
        for _, r in xe.iterrows():
            sw.append(dict(p=r['patient'], e=e, os=jf(r['os_m'], 2), dead=int(r['os_e'] == 1),
                           pfs=jf(r['pfs_m'], 2), prog=int(r['pfs_e'] == 1),
                           post=r['post_group'] if pd.notna(r['post_group']) else None,
                           study=r['study'], src=r['surv_src']))
    S['swimmer'] = sw
    return S


def qc_block(D, b, o):
    q = dict(D['qc'])
    q['diffs'] = D['diffs']
    death_no_pfs = b[(b['os_e'] == 1) & (b['pfs_e'] == 0) & (b['os_m'] <= b['pfs_m'] + 0.05)]
    q['death_without_pfs_event'] = sorted(death_no_pfs['patient'])
    q['zero_followup'] = b.attrs.get('zero_fu', [])
    q['pfs_gt_os'] = b.attrs.get('pfs_gt_os', [])
    q['incomplete_pair'] = b.attrs.get('incomplete_pair', {})
    q['block2_only'] = b.attrs.get('block2_only', {})
    q['entity_src'] = b['entity_src'].value_counts().to_dict()
    q['post_src'] = b['post_src'].fillna('none').value_counts().to_dict()
    q['surv_src'] = b['surv_src'].fillna('none').value_counts().to_dict()
    q['no_clinical'] = sorted(b.loc[~b['crf'] & ~b['project'].eq('BISE JnJ'), 'patient'])
    q['no_clinical_detail'] = [dict(p=r['patient'], study=r['study'], entity=r['entity'],
                                    src=r['entity_src'])
                               for _, r in b[~b['crf'] & ~b['project'].eq('BISE JnJ')].iterrows()]
    q['hmc_query'] = ('CRF rows with source_project HMC17 / HMC18 / HMC20 carry Code HMC16 / '
                      'HMC17 / HMC19. The h5ad joins on Code, so hmc17 holds the row labelled '
                      'source_project HMC18 and hmc18 / hmc20 stay unmatched.')
    q['tlv102'] = 'CRF has TLV102 only as biopsy 2; the sample in this cohort is biopsy 1 and is left unmatched.'
    q['empty_record'] = b.attrs.get('empty_record', [])
    q['bise_screen_fail'] = sorted(b.loc[b['project'].eq('BISE JnJ') &
                                         b['bise_arm_code'].eq('SCRNFAIL'), 'patient'])
    q['variable_coverage'] = {c: int(b[c].notna().sum()) for c in
                              ['age', 'sex', 'ISS', 'R_ISS', 'heavy_chain', 'prior_lines',
                               'best_response', 'pfs_m', 'os_m', 'post_group']}
    return q


def longitudinal_block(o, base):
    multi = o.groupby('patient').filter(lambda x: len(x) > 1)
    rows = []
    for p, x in multi.sort_values(['patient', 'biopsy']).groupby('patient'):
        rows.append(dict(p=p, study=x['study'].iloc[0], entity=x['entity'].iloc[0],
                         samples=[dict(seq=int(r['biopsy']), time=r['time'], method=r['Method'],
                                       entity=r['entity'], dara=r['dara'] if pd.notna(r['dara']) else None,
                                       cells=int(r['cells']),
                                       base=bool(i in set(base)))
                                  for i, r in x.iterrows()]))
    return dict(rows=rows, n_pat=len(rows), n_samples=int(len(multi)),
                times=o.loc[~o.index.isin(base), 'time'].value_counts().to_dict())


# ------------------------------------------------------------------ CAR-T
def cart_block(bp_patients):
    J = json.loads(CART_IN.read_text())
    t = pd.DataFrame(J['patients']).set_index('patient')
    m = J['meta']
    t['pfs_mo'] = t['PFS days (clean)'] / DAYS_PER_MONTH
    t['os_mo'] = t['OS days'] / DAYS_PER_MONTH
    cols = ['RRMM', 'AL', 'Total']
    sub = lambda c: t if c == 'Total' else t[t['Disease'] == c]
    yn = lambda s: s.map({1.0: 'Yes', 0.0: 'No'})
    t['sex'] = t['Female'].map({1.0: 'Female', 0.0: 'Male'})
    for c in J['meta']['cyto']:
        t['f_' + c] = t[c].map({1.0: 'Yes', 0.0: 'No'})
    for c in ['EMD', 'Lambda light chain', 'Triple Ref.', 'Triple Exp.', 'Penta Ref.',
              'Penta Exp.', 'IGH rearrangement']:
        t['y_' + c] = yn(t[c])
    t['iss'] = t['ISS'].map({1.0: 'I', 2.0: 'II', 3.0: 'III'})
    t['riss'] = t['R-ISS'].map({1.0: 'I', 2.0: 'II', 3.0: 'III'})
    t['lines_bin'] = t['Prior lines'].map(lines_bin)
    t['br'] = t['Best Response']
    T = []

    def numr(label, col, unit=''):
        return dict(kind='num', label=label, unit=unit,
                    cells={c: num_summary(sub(c)[col]) for c in cols})

    def cat(label, col, levels, show=None, note=None):
        return dict(kind='cat', label=label, levels=show or levels, note=note,
                    cells={c: cat_summary(sub(c)[col], levels) for c in cols})
    T.append(dict(title='Demographics and disease', rows=[
        numr('Age at biopsy', 'Age at biopsy', 'years'), cat('Sex', 'sex', ['Female', 'Male']),
        numr('Time from diagnosis', 'Years from diagnosis', 'years'),
        cat('ISS stage', 'iss', ['I', 'II', 'III']), cat('R-ISS stage', 'riss', ['I', 'II', 'III']),
        cat('Heavy-chain isotype', 'Heavy chain', ['IgG', 'IgA', 'IgD', 'IgM', 'Light chain only']),
        cat('Lambda light chain', 'y_Lambda light chain', ['Yes', 'No'], show=['Yes']),
        cat('Extramedullary disease', 'y_EMD', ['Yes', 'No'], show=['Yes'])]))
    T.append(dict(title='Cytogenetics (clinical FISH)', rows=[
        cat(c.replace(':', ';'), 'f_' + c, ['Yes', 'No'], show=['Yes']) for c in
        ['t(4:14)', 't(11:14)', 't(14:16)', 't(14:20)', 'del(17p)', '1q21+', 'del(1p)', 'del(13q)']] +
        [cat('Cytogenetic risk', 'Cyto risk', ['Standard Risk', 'Single Hit', '2+ Hits'])]))
    T.append(dict(title='Treatment before biopsy', rows=[
        numr('Prior lines of therapy', 'Prior lines'),
        cat('Prior lines', 'lines_bin', ['0', '1', '2', '3', '≥ 4']),
        cat('Triple-class exposed', 'y_Triple Exp.', ['Yes', 'No'], show=['Yes']),
        cat('Triple-class refractory', 'y_Triple Ref.', ['Yes', 'No'], show=['Yes']),
        cat('Penta-drug exposed', 'y_Penta Exp.', ['Yes', 'No'], show=['Yes']),
        cat('Penta-drug refractory', 'y_Penta Ref.', ['Yes', 'No'], show=['Yes']),
        numr('Biopsy to infusion', 'Biopsy→infusion (days)', 'days')]))
    # prior agents
    agents = []
    base_ok = t[t['has_baseline'] == True]  # noqa: E712
    for d in J['meta']['drugs']:
        ex, rf, ll = f'{d} exposed', f'{d} refractory', f'{d} last line'
        if ex not in t:
            continue
        n_ex = int((base_ok[ex] == 1).sum())
        if not n_ex:
            continue
        n_rf = int((base_ok[rf] == 1).sum())
        agents.append(dict(name=AGENT_LABEL.get(d, d), cls=J['meta']['drug_class'].get(d),
                           d=int(len(base_ok)), exposed=n_ex, refractory=n_rf,
                           last=int((base_ok.get(ll, pd.Series(dtype=float)) == 1).sum())))
    mat_agents = [a['name'] for a in agents]
    keys = [k for k in J['meta']['drugs'] if f'{k} exposed' in t and AGENT_LABEL.get(k, k) in mat_agents]
    mrows = []
    for pid, r in base_ok.sort_values(['Disease', 'Prior lines'], ascending=[False, False]).iterrows():
        mrows.append(dict(p=pid, e=r['Disease'], l=jf(r['Prior lines'], 0),
                          st=[2 if r[f'{k} refractory'] == 1 else 1 if r[f'{k} exposed'] == 1 else 0
                              for k in keys],
                          last=[1 if r.get(f'{k} last line') == 1 else 0 for k in keys]))
    # outcome
    br = [x for x in J['meta']['br_order'][::-1]]
    br_counts = [dict(group=g, n=int(len(sub(g))),
                      counts={k: int((sub(g)['br'] == k).sum()) for k in br},
                      missing=int(sub(g)['br'].isna().sum())) for g in cols]
    lm = []
    for k in ['3M', '6M', '9M', '12M']:
        s = t[f'Response {k}']
        lm.append(dict(k=k, R=int((s == 'R').sum()), NR=int((s == 'NR').sum()),
                       unknown=int(s.isna().sum())))
    ticks = [0, 6, 12, 18, 24, 30, 36]
    surv = {}
    for ep, (tc, ec) in {'pfs': ('pfs_mo', 'PFS event'), 'os': ('os_mo', 'OS event')}.items():
        k = km(t[tc], t[ec], 'CAR-T cohort')
        k['risk'] = at_risk(t[tc], ticks)
        surv[ep] = [dict(group='All', **k)]
        for g in ['RRMM', 'AL']:
            x = t[t['Disease'] == g]
            kk = km(x[tc], x[ec], g)
            if kk:
                kk['group'] = g
                kk['risk'] = at_risk(x[tc], ticks)
                surv[ep + '_dz'] = surv.get(ep + '_dz', []) + [kk]
    surv['ticks'] = ticks
    surv['fu'] = reverse_km_median(t['os_mo'], t['OS event'])
    sw = [dict(p=pid, e=r['Disease'], os=jf(r['os_mo'], 2), dead=int(r['OS event'] == 1),
               pfs=jf(r['PFS days'] / DAYS_PER_MONTH, 2), prog=int(r['PFS event'] == 1),
               br=r['br'], clean=bool(pd.notna(r['PFS days (clean)'])))
          for pid, r in t.sort_values('PFS days', ascending=False).iterrows()]
    overlap = sorted(set(t.index) & set(bp_patients))
    return dict(meta=m, n=int(len(t)), disease=t['Disease'].value_counts().to_dict(),
                table=T, cols=cols, n_cols={c: int(len(sub(c))) for c in cols},
                agents=agents, matrix=dict(agents=mat_agents, rows=mrows), br_order=br,
                best=br_counts, landmarks=lm, surv=surv, swimmer=sw,
                overlap=overlap, not_in_bp=sorted(set(t.index) - set(bp_patients)),
                no_baseline=sorted(t.index[t['has_baseline'] != True]),  # noqa: E712
                cells=dict(med=jf(t['malignant_cells'].median(), 0),
                           lo=int(t['malignant_cells'].min()), hi=int(t['malignant_cells'].max())))


# ------------------------------------------------------------------ regimens
def regimen_agents(txt):
    if not isinstance(txt, str) or not txt.strip():
        return set()
    return {TOKEN_AGENT[t] for t in REG_TOKENS.findall(txt)}


def before_after_block(b):
    """RRMM only: share exposed to each agent before biopsy (block 1) and share
    given it after biopsy (block 3 + the parsed post-biopsy line regimen), the
    after-share split by the trial the patient was treated in."""
    r = b[b['entity'] == 'RRMM']
    anyc = [c for c in r.columns if c.startswith('any_')]
    rec = r[anyc].isin(['Exposed', 'Refractory', 'Not given']).any(axis=1) | r['prior_lines'].eq(0)
    after = {}
    for i, x in r.iterrows():
        ag = regimen_agents(x.get('post_regimen'))
        for a in AGENTS:
            if f'post_{a}' in r and pd.notna(x.get(f'post_{a}')):
                ag.add(a)
        after[i] = ag
    has_after = pd.Series({i: bool(v) for i, v in after.items()}).reindex(r.index).fillna(False)
    seg = r['study'].map(TRIAL_SEG).fillna('Other care')
    rows = []
    for a in AGENTS:
        if a in STEROIDS:
            continue
        nb = int(r.loc[rec, f'any_{a}'].isin(['Exposed', 'Refractory']).sum()) if f'any_{a}' in r else 0
        got = pd.Series({i: a in after[i] for i in r.index}).reindex(r.index)
        cnt = {t: int((got & has_after & (seg == t)).sum()) for t in TRIAL_ORDER}
        if nb or sum(cnt.values()):
            rows.append(dict(name=AGENT_LABEL.get(a, a), before=nb, after=cnt, after_n=sum(cnt.values())))
    rows.sort(key=lambda x: (-x['before'], -x['after_n']))
    return dict(rows=rows, d_before=int(rec.sum()), d_after=int(has_after.sum()), n_rrmm=int(len(r)),
                trials=TRIAL_ORDER,
                d_after_by_trial={t: int((has_after & (seg == t)).sum()) for t in TRIAL_ORDER})


def named_regimens(b, col, top=12, ent='RRMM'):
    x = b if ent is None else b[b['entity'] == ent]
    s = x[col].astype(object).where(x[col].notna(), None)
    s = s.map(lambda v: re.sub(r'\s+', ' ', v).strip() if isinstance(v, str) and v.strip() else None)
    vc = s.dropna().value_counts()
    items = [dict(name=k, n=int(v)) for k, v in vc.head(top).items()]
    rest = vc.iloc[top:]
    return dict(items=items, other=int(rest.sum()), other_kinds=int(len(rest)),
                missing=int(s.isna().sum()), n=int(len(x)))


# ------------------------------------------------------------------ denominators
DENOMS = [  # (label, used for, mask on prepped rows)
    ('All RRMM', 'patient counts', lambda r: pd.Series(True, index=r.index)),
    ('Age and sex', 'demographics', lambda r: r['age'].notna()),
    ('Number of prior lines', 'prior-line charts', lambda r: r['prior_lines'].notna()),
    ('Drug history: PI / IMiD / anti-CD38', 'those classes, triple-class exposed, before-biopsy bars',
     lambda r: r['class_PI'].notna()),
    ('Full drug history (all agents)', 'other agents and classes, refractoriness, triple-refractory, penta',
     lambda r: r['class_Auto-SCT'].notna()),
    ('Last line before biopsy, named', 'last-line regimen chart', lambda r: r['last_line_text'].notna()),
    ('Line after biopsy', 'after-biopsy charts', lambda r: r['post_group'].notna()),
    ('Best response', 'response charts', lambda r: r['best_response'].notna()),
    ('PFS and OS', 'survival curves', lambda r: r['pfs_m'].notna()),
    ('ISS stage', 'stage charts', lambda r: r['ISS'].notna()),
    ('Clinical FISH', 'cytogenetics charts', lambda r: r['fish_any'].astype(bool)),
]


def denominators_block(b, ent='RRMM'):
    """Which RRMM patients each chart counts, split by where the data come from."""
    r = b[b['entity'] == ent]
    src = pd.Series('No clinical record', index=r.index)
    src[r['crf']] = 'Hospital CRF'
    src[r['project'].eq('BISE JnJ')] = 'BISE trial table'
    rows = []
    for lab, used, fn in DENOMS:
        msk = fn(r).fillna(False).astype(bool)
        rows.append(dict(label=lab, used=used, n=int(msk.sum()),
                         by_source={k: int((msk & (src == k)).sum()) for k in SOURCES}))
    return dict(entity=ent, n=int(len(r)), sources=SOURCES,
                source_n={k: int((src == k).sum()) for k in SOURCES}, rows=rows)


# ------------------------------------------------------------------ inclusion
def inclusion_block(D, b, o, cfg):
    """Inclusion criteria as ordered steps, each with the samples / patients left."""
    q = D['qc']
    n_heal_pat = len(q['healthy_excluded'])
    later = [f'{p} {t}' for p, t in sorted(zip(b.loc[b['biopsy'] > 1, 'patient'], b.loc[b['biopsy'] > 1, 'time']))]
    dd = q.get('dedup', {})
    steps = [
        dict(rule=f'Samples in the Blueprint {q["source"]}', detail=(
            'Bone-marrow and extramedullary biopsies; blood samples are excluded upstream '
            '(pipeline config exclude_blood). MARS-seq and SPID platforms both included.'),
            samples=q['n_source'] if q['unit'] == 'samples' else None,
            note=f'{q["n_source"]:,} {q["unit"]}'),
        dict(rule='Platform duplicates: one copy per biopsy', detail=(
            f'{len(dd.get("samples", []))} biopsies were sequenced on both MARS and SPID. Only the copy the '
            'Blueprint pipeline keeps is used (cells_rem_dupl_between_methods), '
            f'{dd.get("cells_dropped", 0):,} duplicate cells dropped' +
            ('; the pseudobulk was already built from the kept copy.' if cfg.source == 'pb' else '.')),
            samples=None, note=f'{len(dd.get("samples", []))} biopsies'),
        dict(rule=q['gate_desc'][0].upper() + q['gate_desc'][1:], detail=(
            'Cells as annotated in the Blueprint pipeline (QC-passing cells only).'
            if cfg.source == 'cells' else
            'Malignant = plasma cells annotated Malignant in the pseudobulk gate '
            '(Populations_with_pc_and_pb_wide); one pseudobulk per sample and platform.'),
            samples=q['n_selected'], note=None),
        dict(rule='Healthy donors excluded' if not cfg.keep_healthy else 'Healthy donors kept',
             detail=(f'{q["n_healthy_samples"]} samples from {n_heal_pat} donors whose cells are annotated '
                     'Healthy (hip-replacement marrows and healthy volunteers).' if not cfg.keep_healthy
                     else 'Healthy donors are part of this cohort.'),
             samples=q['n_samples'], note=None),
        dict(rule='One biopsy per patient: the first qualifying biopsy', detail=(
            'Earliest biopsy that meets the rule (lowest biopsy sequence; ties go to the larger library). '
            + (f'For {len(later)} patients that is a later biopsy ({", ".join(later)}). ' if later else '')
            + f'{q["n_repeat"]} later biopsies of the same patients are set aside: they are not used for any '
            'baseline number and appear only in the repeat-biopsy view of the full report.'),
            samples=None, patients=q['n_base'], note=None),
    ]
    empty = b.attrs.get('empty_record', [])
    zero, pgo = b.attrs.get('zero_fu', []), b.attrs.get('pfs_gt_os', [])
    no_rec = int((~b['crf'] & ~b['project'].eq('BISE JnJ')).sum())
    rules = [
        f'No minimum on clinical data: {no_rec} patients without a clinical record stay in and count as missing.',
        f'{len(empty)} patients with an empty treatment record (no line count, no agent) count as missing for treatment.',
        f'{len(zero) + len(pgo)} patients leave the survival analyses (zero follow-up or PFS longer than OS).',
    ]
    # platform / tissue of the biopsies actually used (one per patient)
    meth = b['Method'].astype(str).value_counts().to_dict()
    tis = b['tissue'].astype(str).value_counts().to_dict() if 'tissue' in b else {}
    return dict(steps=steps, rules=rules, platform=meth, tissue=tis,
                n_samples=int(len(o)), n_patients=int(len(b)), label=cfg.label, tag=cfg.tag)


# ------------------------------------------------------------------ coverage
COVERAGE = [
    ('Age at biopsy', lambda b: b['age'].notna()),
    ('Sex', lambda b: b['sex'].notna()),
    ('ISS stage', lambda b: b['ISS'].notna()),
    ('R-ISS stage', lambda b: b['R_ISS'].notna()),
    ('Heavy-chain isotype', lambda b: b['heavy_chain'].notna()),
    ('Clinical FISH (any lesion)', lambda b: b['fish_any']),
    ('Prior lines of therapy', lambda b: b['prior_lines'].notna()),
    ('Per-drug treatment history', lambda b: b[[c for c in b.columns if c.startswith('any_')]]
     .isin(['Exposed', 'Refractory', 'Not given']).any(axis=1) | b['prior_lines'].eq(0)),
    ('Line after biopsy', lambda b: b['post_group'].notna()),
    ('Best response', lambda b: b['best_response'].notna()),
    ('Progression-free survival', lambda b: b['pfs_m'].notna()),
    ('Overall survival', lambda b: b['os_m'].notna()),
]
SOURCES = ['Hospital CRF', 'BISE trial table', 'No clinical record']


def coverage_block(b, ents):
    """How many patients have clinical data at all, from which source, and how
    complete each key variable is - overall and per entity."""
    srcs = pd.Series(np.where(b['crf'], 'Hospital CRF',
                              np.where(b['project'].eq('BISE JnJ'), 'BISE trial table',
                                       'No clinical record')), index=b.index)
    b = b.assign(clin_src=srcs)
    n = len(b)
    by = lambda col, grp: [dict(group=g, n=int((b[col] == g).sum()),
                                counts={s_: int(((b[col] == g) & (srcs == s_)).sum()) for s_ in SOURCES},
                                missing=0) for g in grp if (b[col] == g).any()]
    var = []
    for lab, fn in COVERAGE:
        m = fn(b).fillna(False).astype(bool)
        var.append(dict(label=lab, n=int(m.sum()), d=n,
                        by_entity={e: [int(m[b['entity'] == e].sum()), int((b['entity'] == e).sum())]
                                   for e in ents},
                        by_source={s_: [int(m[srcs == s_].sum()), int((srcs == s_).sum())] for s_ in SOURCES}))
    return dict(n=n, sources=SOURCES, overall={s_: int((srcs == s_).sum()) for s_ in SOURCES},
                by_entity=by('entity', ents), by_study=by('study', B.STUDIES), variables=var,
                no_record=sorted(b.loc[srcs == 'No clinical record', 'patient']))


# ------------------------------------------------------------------ main
def main(cfg=Cfg()):
    D = B.load(cfg)
    o = D['obs']
    b = prep(o.loc[D['base']])
    ents = [e for e in B.ENTITIES if (b['entity'] == e).any()]
    cols = ents + ['Total']
    R = dict(meta=dict(generated=str(date.today()), n_patients=int(len(b)),
                       n_samples=int(len(o)), entities=ents, studies=B.STUDIES,
                       entity_note=B.ENTITY_NOTE, min_cells=cfg.min_cells, gate=cfg.gate,
                       label=cfg.label, tag=cfg.tag,
                       n_cols={c: int(len(b) if c == 'Total' else (b['entity'] == c).sum()) for c in cols}))
    R['cols'] = cols
    R['study_x_entity'] = crosstab(b, 'entity', 'study', ents, B.STUDIES)
    R['entity_src'] = crosstab(b, 'entity', 'entity_src', ents,
                               ['CRF', 'BISE trial (RRMM by eligibility)', 'cell annotation'])
    R['table1'] = table1(b, cols)
    R['age'] = [dict(e=e, v=[jf(v, 1) for v in b.loc[b['entity'] == e, 'age'].dropna()],
                     p=list(b.loc[(b['entity'] == e) & b['age'].notna(), 'patient']))
                for e in ents]
    R['disease_bars'] = dict(
        iss=stacked(b, 'entity', ents, 'ISS', ['I', 'II', 'III']),
        riss=stacked(b, 'entity', ents, 'R_ISS', ['I', 'II', 'III']),
        heavy=stacked(b, 'entity', ents, 'heavy_chain', ['IgG', 'IgA', 'IgD', 'IgM', 'Light-chain only']),
        light=stacked(b, 'entity', ents, 'light_chain', ['Kappa', 'Lambda']))
    R['fish'] = fish_block(b, ents)
    R['lines'] = stacked(b, 'entity', ents, 'lines_bin', ['0', '1', '2', '3', '≥ 4'])
    R['lines_rrmm_hist'] = {str(int(k)): int(v) for k, v in
                            b.loc[b['entity'] == 'RRMM', 'prior_lines'].dropna()
                             .value_counts().sort_index().items()}
    R['lines_by_study_rrmm'] = [dict(study=s, **num_summary(
        b.loc[(b['entity'] == 'RRMM') & (b['study'] == s), 'prior_lines'])) for s in B.STUDIES]
    R['exposure'] = exposure_block(b, ents)
    R['refractory_flags'] = {e: {f: cat_summary((b if e == 'Total' else b[b['entity'] == e])[f], ['Yes', 'No'])
                                 for f in ['triple_exp', 'triple_ref', 'penta_exp', 'penta_ref']}
                             for e in ents + ['Total']}
    R['last_class'] = stacked(b, 'entity', ents, 'last_class', LAST_CLASS_ORDER, keep_missing=False)
    R['matrix'] = matrix_block(b)
    R['post_by_entity'] = stacked(b, 'entity', ents, 'post_group_f', POST_ORDER, keep_missing=False)
    R['flow'] = flow_block(b)
    R['block3'] = block3(b)
    R['response'] = response_block(b, ents)
    R['survival'] = survival_block(b)
    R['longitudinal'] = longitudinal_block(o, D['base'])
    R['cart'] = cart_block(set(b['patient']))
    R['qc'] = qc_block(D, b, o)
    R['coverage'] = coverage_block(b, ents)
    R['before_after'] = before_after_block(b)
    R['denominators'] = denominators_block(b)
    R['regimens'] = dict(last=named_regimens(b, 'last_line_text'), first_after=named_regimens(b, 'post_regimen'))
    bins = ['0', '1', '2', '3', '≥ 4']
    R['lines_by_study_rrmm_stack'] = stacked(b[b['entity'] == 'RRMM'], 'study', B.STUDIES, 'lines_bin', bins)
    R['inclusion'] = inclusion_block(D, b, o, cfg)
    R['post_order'] = POST_ORDER
    R['last_order'] = LAST_CLASS_ORDER
    out = cfg.results
    out.write_text(json.dumps(clean(R), indent=1, ensure_ascii=False))
    print('wrote', out, f'{out.stat().st_size/1e3:.0f} kB')
    return R


if __name__ == '__main__':
    main(from_args(desc='Baseline characterisation -> out/<tag>/bpc_results.json')[0])
