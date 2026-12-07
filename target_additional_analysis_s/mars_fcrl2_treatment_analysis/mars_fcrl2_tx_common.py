# -*- coding: utf-8 -*-
"""Shared cohort + treatment annotation for the FCRL2-vs-treatment report.

Builds on ../mars_fcrl2_target_analysis/mars_fcrl2_common.py and reuses its
cohort, gene filter and TMM unchanged, so every FCRL2 value here equals the one
in the malignant-gate report. What this module adds is the treatment layer.

DRUG COLUMNS (codebook from the clinical sheet legend, 2026-10-18)
------------------------------------------------------------------
Three blocks per agent:
  `<Drug>`    all medications before biopsy        1 = exposed, 2 = refractory
  `<Drug>.1`  only the last regimen before biopsy  1 = exposed, 2 = refractory
  `<Drug>.2`  medications after biopsy             2 = refractory, 3 = NA (unknown),
                                                   4 = sensitive (responded)
A blank in blocks 1-2 means "not given" ONLY when the patient has a treatment
record at all (`HIST_COLS` below). Without one, blank = unknown. The refractory
/ exposure flags (`Daratumumab ref.`, `Triple Exp.`, ...) do NOT count as a record:
7 RRMM patients carry them all as 0 with no line count and no regimen text, which
reads as zero-filled placeholders (rule tightened 2026-10-21; their flags-only
status is kept in `flags_only` so the old 64-patient result can be shown).

BISE JnJ
--------
The Blueprint sheet carries no treatment history for the 24 BISE patients. Their
prior-daratumumab flag and prior-line count come from the BISE project's patient
table (`BISE_PATIENTS`, columns PT_PRDARA / PT_PRLINES), joined on
`Hospital.Code_edited`. All BISE arms (Tal-D, Tal-DP, DPd) contain daratumumab,
so the C1D22 / C3D1 biopsies are taken ON daratumumab.

ON-DARA BIOPSIES
----------------
Kydar C4 / C10 (on DKRd) and BISE C1D22 / C3D1 are on-treatment biopsies.
Whatever block 1 says for them, they are labelled 'On Dara' — the patient was
receiving daratumumab when sampled — and are kept out of the naive-vs-refractory
contrast. They carry the paired analysis instead.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'mars_fcrl2_target_analysis'))
import mars_fcrl2_common as CM  # noqa: E402

REPO = HERE.parents[1]
H5AD = CM.H5AD
CACHE = HERE / 'mars_fcrl2_tx_cache.npz'
BISE_PATIENTS = Path('/home/projects/amit/annaku/repos/bise_mm_project/'
                     'data/metadata/aggregated/patient_df_v2.csv')

TARGET = 'FCRL2'
COMPARATORS = ['CD38', 'FCRL5', 'GPRC5D', 'TNFRSF17']
GENES = [TARGET] + COMPARATORS
EXTRA_GENES = ['SLAMF7', 'SDC1', 'MKI67', 'FCRL1', 'FCRL3', 'FCRL4']
LABEL = {'TNFRSF17': 'BCMA (TNFRSF17)'}

# agent -> (display name, class)
DRUGS = {
    'Bortezomib': ('Bortezomib', 'PI'),
    'Ixazomib': ('Ixazomib', 'PI'),
    'Carfilzomib': ('Carfilzomib', 'PI'),
    'Lenalidomide': ('Lenalidomide', 'IMiD'),
    'Thalidomide': ('Thalidomide', 'IMiD'),
    'Pomalidomide': ('Pomalidomide', 'IMiD'),
    'Daratumumab': ('Daratumumab', 'Anti-CD38'),
    'Elotuzumab': ('Elotuzumab', 'Anti-SLAMF7'),
    'Belantamab': ('Belantamab', 'Anti-BCMA'),
    'Teclistamab': ('Teclistamab', 'Anti-BCMA'),
    'CART': ('CAR-T', 'Anti-BCMA'),
    'BiTE-BCMA': ('BCMA bispecific', 'Anti-BCMA'),
    'Talquetamab': ('Talquetamab', 'Anti-GPRC5D'),
    'Cevostamab': ('Cevostamab', 'Anti-FcRH5'),
    'Selinexor': ('Selinexor', 'XPO1 inhibitor'),
    'Venetoclax': ('Venetoclax', 'BCL2 inhibitor'),
    'Cyclophosphamide': ('Cyclophosphamide', 'Alkylator / chemo'),
    'Chemotherapy': ('Chemotherapy', 'Alkylator / chemo'),
    'Auto-SCT': ('Auto-SCT', 'Auto-SCT'),
    'Dexamethasone': ('Dexamethasone', 'Steroid'),
    'Prednisone': ('Prednisone', 'Steroid'),
}
CLASS_ORDER = ['PI', 'IMiD', 'Anti-CD38', 'Auto-SCT', 'Anti-BCMA', 'Anti-GPRC5D',
               'Anti-FcRH5', 'Anti-SLAMF7', 'XPO1 inhibitor', 'BCL2 inhibitor',
               'Alkylator / chemo', 'Steroid']

# A patient has a treatment record if any of these is filled: a line count or the
# regimen text. Flags alone are not a record (see the module docstring).
HIST_COLS = ['No. of Pre-Biopsy Treatment Regimens', 'Pre-Biopsy - All lines']
FLAG_COLS = ['Daratumumab ref.', 'Triple Exp.', 'Triple Ref.']

# On-treatment biopsy time points, by project. Every regimen listed contains
# daratumumab (Kydar = DKRd; BISE = Tal-D / Tal-DP / DPd).
ON_DARA = {'Kydar': {'C4', 'C10'}, 'BISE JnJ': {'C1D22', 'C3D1'}}
ON_DARA_REGIMEN = {'Kydar': 'DKRd', 'BISE JnJ': 'Tal-D / Tal-DP / DPd'}

DARA_ORDER = ['Naive', 'Exposed', 'Refractory', 'On Dara']
TX_ORDER = ['Untreated', 'Treated, Dara-naive', 'Dara-exposed', 'Dara-refractory',
            'On Dara at biopsy']

PROJECT_NOTE = {
    'Kydar': 'DKRd trial; Pre plus on-treatment C4 / C10 biopsies',
    'BISE JnJ': 'Tal-D / Tal-DP / DPd trial; Pre plus on-treatment C1D22 / C3D1',
    'CART': 'pre-infusion marrow before anti-BCMA CAR-T (HBI101)',
    'Transplantation': 'pre-ASCT, after induction',
    'other': 'MGUS / SMM / NDMM / RRMM collected outside the trials above',
}


def _num(s):
    return pd.to_numeric(s.astype(str).replace(
        {'nan': np.nan, 'NA': np.nan, 'None': np.nan, '': np.nan}), errors='coerce')


def _txt(s):
    return s.astype(str).str.strip().replace(
        {'nan': np.nan, 'NA': np.nan, 'None': np.nan, '': np.nan})


def _blk(v, known, codes):
    out = pd.Series(np.nan, index=v.index, dtype=object)
    for k, lab in codes.items():
        out[v == k] = lab
    out[v.isna() & known] = 'Not given'
    return out


def build_tx(o, base_obs):
    """Treatment layer for every retained sample. `o` is the raw h5ad obs,
    `base_obs` the tidy frame from mars_fcrl2_common.build_obs."""
    d = pd.DataFrame(index=o.index)
    d['project'] = o['Project_s'].astype(str)
    d['time'] = o['Time'].astype(str)
    d['code_edited'] = o['Hospital.Code_edited'].astype(str)

    known = pd.Series(False, index=o.index)
    for c in HIST_COLS:
        known |= _txt(o[c]).notna()
    flags = pd.Series(False, index=o.index)
    for c in FLAG_COLS:
        flags |= _txt(o[c]).notna()
    d['flags_only'] = flags & ~known      # filled flags, no line count, no regimen text
    lines = _num(o['No. of Pre-Biopsy Treatment Regimens'])

    # BISE: prior Dara and prior lines from the BISE patient table.
    bise = pd.read_csv(BISE_PATIENTS).set_index('Hospital.Code_edited')
    isb = d['project'].eq('BISE JnJ')
    bk = d.loc[isb, 'code_edited']
    prdara = bk.map(bise['PT_PRDARA'])
    lines.loc[isb] = bk.map(bise['PT_PRLINES']).values
    # BISE has a prior-Dara flag and a line count but no per-agent history:
    # its other agents stay unknown (`known_bp`), never "not given".
    known_bp = known.copy()
    known_bp.loc[isb] = False
    known.loc[isb] = prdara.notna().values
    d['bise_arm'] = np.nan
    d.loc[isb, 'bise_arm'] = bk.map(bise['PT_ARMCD']).values
    d['bise_deep'] = np.nan
    d.loc[isb, 'bise_deep'] = bk.map(bise['PT_resp_group']).map(
        {'deep': 'Deep (≥CR)', 'not_deep': 'Not deep (<CR)'}).values
    d['bise_resp'] = np.nan
    d.loc[isb, 'bise_resp'] = bk.map(bise['PT_is_responder']).map(
        {True: 'Responder', False: 'Non-responder'}).values
    d['hist_known'] = known
    d['prior_lines'] = lines

    # stage: Blueprint stage, with BISE (RRMM trial) filled in
    stage = base_obs['stage'].copy()
    stage.loc[isb & stage.isna()] = 'RRMM'
    d['stage'] = stage
    raw_stage = _num(o['Disease Stage (MGUS=0, SMM=1, NDMM=2, RRMM=3, None=4, 5=Naïve_NDMM)'])
    d['naive_by_stage'] = raw_stage.isin([0, 1, 5])

    for col, (name, cls) in DRUGS.items():
        d[f'any_{col}'] = _blk(_num(o[col]), known_bp, {1: 'Exposed', 2: 'Refractory'})
        d[f'last_{col}'] = _blk(_num(o[f'{col}.1']), known_bp, {1: 'Exposed', 2: 'Refractory'})
        if f'{col}.2' in o:
            d[f'post_{col}'] = _num(o[f'{col}.2']).map(
                {2: 'Refractory', 3: 'Unknown', 4: 'Sensitive'})
        # Block 2 (last regimen) is part of block 1 (all lines): an agent recorded in
        # the last regimen but blank in block 1 takes the block-2 value (e.g. cart_p32
        # talquetamab). Same rule as cohort_characterisation's prep().
        b2 = d[f'last_{col}'].isin(['Exposed', 'Refractory']) & \
            ~d[f'any_{col}'].isin(['Exposed', 'Refractory'])
        d.loc[b2, f'any_{col}'] = d.loc[b2, f'last_{col}']

    # BISE: block 1 for Dara from PT_PRDARA (refractoriness not recorded)
    d.loc[isb, 'any_Daratumumab'] = prdara.map({'N': 'Not given', 'Y': 'Exposed'}).values

    for cls in CLASS_ORDER:
        cols = [f'any_{c}' for c, (_, k) in DRUGS.items() if k == cls]
        sub = d[cols]
        v = pd.Series(np.nan, index=d.index, dtype=object)
        v[sub.eq('Not given').all(axis=1)] = 'Not given'
        v[sub.isin(['Exposed', 'Refractory']).any(axis=1)] = 'Exposed'
        v[sub.eq('Refractory').any(axis=1)] = 'Refractory'
        d[f'class_{cls}'] = v

    for src, dst in [('Triple Exp.', 'triple_exp'), ('Triple Ref.', 'triple_ref'),
                     ('Penta Exp.', 'penta_exp'), ('Penta Ref.', 'penta_ref')]:
        d[dst] = _num(o[src]).map({0: 'No', 1: 'Yes'})
    d['imid_ref'] = base_obs['imid_ref']
    d['pi_ref'] = base_obs['pi_ref']
    d['last_line_text'] = _txt(o['Pre-Biopsy - Last line'])
    d['all_lines_text'] = _txt(o['Pre-Biopsy - All lines'])
    d['post_line_text'] = _txt(o['Post-Biopsy TL'])

    # daratumumab status at biopsy
    on = pd.Series([t in ON_DARA.get(p, set()) for p, t in zip(d['project'], d['time'])],
                   index=d.index)
    d['on_dara'] = on
    dara = d['any_Daratumumab'].map({'Not given': 'Naive', 'Exposed': 'Exposed',
                                     'Refractory': 'Refractory'})
    dara[on] = 'On Dara'
    d['dara'] = dara
    d['dara_last'] = d['last_Daratumumab']

    tx = pd.Series(np.nan, index=d.index, dtype=object)
    untreated = (lines.eq(0)) | (lines.isna() & d['naive_by_stage'])
    tx[dara.eq('Naive') & ~untreated] = 'Treated, Dara-naive'
    tx[untreated & ~dara.isin(['Exposed', 'Refractory', 'On Dara'])] = 'Untreated'
    tx[dara.eq('Exposed')] = 'Dara-exposed'
    tx[dara.eq('Refractory')] = 'Dara-refractory'
    tx[on] = 'On Dara at biopsy'
    d['tx_state'] = tx
    d['dara_post'] = d.get('post_Daratumumab')
    d['kydar_resp_6M'] = _txt(o['Kydar_response_cens_6M'])
    return d


def load(force=False):
    """Cohort from mars_fcrl2_common.load() plus the treatment layer and the
    per-sample positive fraction for the genes used here."""
    D = CM.load()
    idx = list(D['cpm'].index)
    if CACHE.exists() and not force:
        z = np.load(CACHE, allow_pickle=True)
        tx = pd.DataFrame(z['tx'], index=z['idx'], columns=z['txcols'])
        for c in tx.columns:
            conv = pd.to_numeric(tx[c], errors='coerce')
            if conv.notna().sum() == tx[c].notna().sum():
                tx[c] = conv
        props = pd.DataFrame(z['props'], index=z['idx'], columns=z['pgenes'])
    else:
        import anndata as ad
        import scipy.sparse as sp
        a = ad.read_h5ad(H5AD, backed='r')
        pos = pd.Index(a.obs_names).get_indexer(idx)
        o = a.obs.iloc[pos]
        genes = [g for g in GENES + EXTRA_GENES if g in a.var_names]
        gi = pd.Index(a.var_names).get_indexer(genes)
        P = a.layers['psbulk_props'][pos][:, gi]
        P = P.toarray() if sp.issparse(P) else np.asarray(P)
        props = pd.DataFrame(P, index=idx, columns=genes)
        tx = build_tx(o, D['obs'].loc[idx])
        np.savez_compressed(CACHE, tx=tx.astype(object).values,
                            txcols=np.array(tx.columns), idx=np.array(idx, dtype=object),
                            props=props.values.astype(np.float32),
                            pgenes=np.array(genes, dtype=object))
    # The treatment layer overrides any same-named column from the malignant
    # module; its own per-drug flags (dara/len/bort/carf/asct, coded before the
    # codebook was known) are dropped so they cannot be picked up by mistake.
    stale = ['len', 'bort', 'carf', 'asct']
    obs = D['obs'].drop(columns=[c for c in list(tx.columns) + stale
                                 if c in D['obs'].columns])
    obs = obs.join(tx)
    for c in ['hist_known', 'on_dara', 'naive_by_stage', 'flags_only']:
        obs[c] = obs[c].astype(bool)
    D['obs'] = obs
    D['props'] = props
    return D


if __name__ == '__main__':
    D = load(force=True)
    o = D['obs']
    b = o.loc[D['base']]
    print('samples', len(o), 'patients', b['patient'].nunique())
    print(pd.crosstab(b['tx_state'].fillna('Unknown'), b['stage'].fillna('NA'), margins=True))
    print(pd.crosstab(b['dara'].fillna('Unknown'), b['project']))
    print(pd.crosstab(o['dara'].fillna('Unknown'), o['time']))
