# -*- coding: utf-8 -*-
"""Cohort + clinical harmonisation for the Blueprint baseline characterisation.

Everything downstream imports `load()`. Choices below were settled with the user
before any analysis was run (2026-10-21); read this before changing them.

COHORT (rule = bpc_config.Cfg; default Malignant >= 50)
------
- Pseudobulk gates (default `Malignant`): rows of the pseudobulk object with
  `Populations_with_pc_and_pb_wide == gate` and >= min_cells cells (same object
  and rule as the FCRL2 reports).
- `all` (or a cell population): samples of the annotated PC + TME cell object
  with >= min_cells cells; sample-level clinical columns come from that object
  (identical to the pseudobulk's for shared samples), pseudobulk-only columns
  (Hospital.Code_edited, Project_s, resp_group, CNV calls) are mapped in by
  Sample.Code, preferring the sample's Malignant row.
- Healthy donors (cell annotation `Disease == 'Healthy'`: hip-replacement marrows)
  are EXCLUDED unless cfg.keep_healthy.
- Unit = patient, first available biopsy (lowest Biopsy.Sequence; ties -> deeper
  pseudobulk). All retained samples are kept for the longitudinal section.

CLINICAL SOURCE
---------------
1. `Anonymized_CRF_BP_20_01_2026.xlsx` joined on (upper(Code), biopsy sequence).
   It is the object's CRF (04/05/2025) plus a handful of filled cells, with the SAME
   follow-up cut-off, so it is used for every matched sample and every difference
   from the h5ad annotation is recorded in `diffs`. It also matches a few samples
   the original merge missed (`crf_new`).
2. BISE JnJ: no CRF rows. Baseline, response and survival from the trial's patient
   table (`BISE_PATIENTS`); prior Dara / lines via mars_fcrl2_tx_common.
3. Columns derived upstream and absent from the CRF (Cyto_Risk, general_response,
   landmark labels, resp_group) are taken from the h5ad as is.
4. Entity fallback when no CRF row: BISE -> RRMM (trial eligibility), otherwise
   the per-sample cell-annotation `Disease`. Source recorded in `entity_src`.

Drug-block coding, stage / dyscrasia maps and the treatment-state logic are
imported from the FCRL2 modules, not re-implemented, so a value here means the
same thing as in those reports.

No calendar dates leave this module: date columns are dropped after loading.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / 'target_additional_analysis_s' / 'mars_fcrl2_target_analysis'))
sys.path.insert(0, str(REPO / 'target_additional_analysis_s' / 'mars_fcrl2_treatment_analysis'))
import mars_fcrl2_common as CM  # noqa: E402
import mars_fcrl2_tx_common as TX  # noqa: E402

from bpc_config import Cfg  # noqa: E402

H5AD = CM.H5AD
CELLS_H5AD = REPO / 'data' / 'processed' / 'adata_PC_and_TME_with_ann_merged_v_20250306.h5ad'
CRF = Path('/home/projects/amit/annaku/data/mm_2023/clinical_prediction/'
           'Anonymized_CRF_BP_20_01_2026.xlsx')
BISE_PATIENTS = TX.BISE_PATIENTS
# pseudobulk-only columns needed downstream when the cohort comes from the cell object
PB_ONLY = ['Hospital.Code_edited', 'Project_s', 'resp_group', 'HP_call', 'chr1_q_call',
           'chr10_q_call', 'arch', 'prolif_high_0.1', 'cnv_burden']
PROJECT_S = {'Kydar': 'Kydar', 'BISE JnJ': 'BISE JnJ', 'CART': 'CART',
             'Transplantation': 'Transplantation'}
NA_STR = {'nan': np.nan, 'NA': np.nan, 'None': np.nan, '': np.nan, 'NaT': np.nan}

DATE_COLS = ['Biopsy date', 'DOB', 'date MM Dg', 'Progression date', 'Death Date',
             'Last FU Date', 'Date of Advancement']

# ---------------------------------------------------------------- entities
# Fine dyscrasia (accurate column, see mars_fcrl2_tx_common) -> report entity.
# NDMM is split by the raw dyscrasia code: 10 = Naive_NDMM, 0 = NDMM after induction
# (settled with the user 2026-10-21; the FCRL2 DYS_MAP merges both into 'NDMM').
DYS_COL = ('Plasma cell dyscrasia at Bx time(0=NDMM, 1=RRMM, 2=SMM 3=MGUS,4=NDAL, '
           '5=RRAL, 6=NDSPC, 7=MGRS, 8=None, 10=Naïve_NDMM)')
NDMM_SPLIT = {10: 'NDMM naive', 0: 'NDMM post-induction'}
ENTITY_FROM_DYS = {'MGUS': 'MGUS', 'SMM': 'SMM', 'NDMM': 'NDMM', 'RRMM': 'RRMM',
                   'NDAL': 'AL', 'RRAL': 'AL',
                   # solitary plasmacytoma and MGRS are reported as MGUS (their cell label;
                   # user decision 2026-10-21). dys_detail keeps the CRF diagnosis.
                   'NDSPC': 'MGUS', 'MGRS': 'MGUS'}
ENTITY_FROM_ANN = {'MGUS': 'MGUS', 'SMM': 'SMM', 'NDMM': 'NDMM naive',
                   'non_naive_NDMM': 'NDMM post-induction',
                   'RRMM': 'RRMM', 'AL': 'AL', 'MM_Unknown': 'Unknown'}
ENTITIES = ['MGUS', 'SMM', 'NDMM naive', 'NDMM post-induction', 'RRMM', 'AL', 'Other', 'Unknown']
ENTITY_NOTE = {'NDMM naive': 'newly diagnosed, treatment-naive (CRF code 10 / cell label NDMM)',
               'NDMM post-induction': 'newly diagnosed, after induction (CRF code 0 / cell label non_naive_NDMM)',
               'AL': 'AL amyloidosis, newly diagnosed and relapsed',
               'MGUS': 'includes solitary plasmacytoma (NDSPC) and MGRS per CRF',
               'Unknown': 'no CRF row and cell annotation MM_Unknown'}

STUDY_LABEL = {'Kydar': 'Kydar', 'BISE JnJ': 'BISE', 'CART': 'CAR-T',
               'Transplantation': 'Transplant', 'other': 'Other cohorts'}
STUDIES = ['Kydar', 'BISE', 'CAR-T', 'Transplant', 'Other cohorts']

# ---------------------------------------------------------------- regimens
# Post-biopsy regimen text -> group used for KM strata and the flow chart.
# Abbreviations follow the sheet: D dara, K carfilzomib, R len, P pom, V bort,
# I ixazomib, T thal, C cyclophosphamide, d dex, Sel selinexor, Tal talquetamab,
# Tec teclistamab, Bela belantamab.
REGIMEN_GROUP = {
    'DKRd': 'DKRd (Kydar)',
    'CART': 'CAR-T', 'VRdCART': 'CAR-T',
    'TAL-D': 'Tal-D / Tal-DP (BISE)', 'TAL-DP': 'Tal-D / Tal-DP (BISE)',
    'DPD': 'DPd (BISE)',
    'SelVd': 'Selinexor-based', 'Seld': 'Selinexor-based', 'DSel': 'Selinexor-based',
    'DVRd': 'Anti-CD38 combination', 'DVd': 'Anti-CD38 combination',
    'Dd': 'Anti-CD38 combination', 'DVCd': 'Anti-CD38 combination',
    'DIRd': 'Anti-CD38 combination', 'DPd': 'Anti-CD38 combination',
    'DVRTCd Chemo': 'Anti-CD38 combination',
    'VCd': 'PI / IMiD, no anti-CD38', 'VRd': 'PI / IMiD, no anti-CD38',
    'VTd': 'PI / IMiD, no anti-CD38', 'KCd': 'PI / IMiD, no anti-CD38',
    'Kd': 'PI / IMiD, no anti-CD38', 'KPd': 'PI / IMiD, no anti-CD38',
    'IPd': 'PI / IMiD, no anti-CD38', 'Pd': 'PI / IMiD, no anti-CD38',
    'TCd': 'PI / IMiD, no anti-CD38', 'VCd ASCT': 'PI / IMiD, no anti-CD38',
    'TalTec': 'T-cell engager / anti-BCMA', 'Tal': 'T-cell engager / anti-BCMA',
    'Bela Chemo': 'T-cell engager / anti-BCMA',
    'ASCT': 'ASCT / chemotherapy', 'Chemo': 'ASCT / chemotherapy',
}
# By study design, where the sheet leaves the post-biopsy line blank.
BY_DESIGN = {'Kydar': 'DKRd', 'CART': 'CART', 'Transplantation': 'ASCT'}

BEST_ORDER = ['sCR', 'CR', 'MRDneg', 'VGPR', 'PR', 'MR', 'SD', 'PD']
BISE_BR = {'Stringent Complete Response (sCR)': 'sCR', 'Complete Response (CR)': 'CR',
           'Very Good Partial Response (VGPR)': 'VGPR', 'Partial Response (PR)': 'PR',
           'Minimal Response (MR)': 'MR', 'Stable Disease (SD)': 'SD',
           'Progressive Disease (PD)': 'PD'}

FISH = [('t(4:14)', 't(4;14)'), ('t(11:14)', 't(11;14)'), ('t(14:16)', 't(14;16)'),
        ('t(14:20)', 't(14;20)'), ('del(17p)', 'del(17p)'), ('1q21+', '1q21+ (gain/amp)'),
        ('del(1p)', 'del(1p)'), ('del(13q)', 'del(13q)')]
HIGH_RISK = ['t(4:14)', 't(14:16)', 't(14:20)', 'del(17p)']   # classic IMWG set


def _txt(s):
    return s.astype(str).str.strip().replace(NA_STR)


def _num(s):
    return pd.to_numeric(_txt(s), errors='coerce')


def _key(code):
    """Upper-case code with zero-padding removed (trans_tlv29 == trans_TLV029)."""
    return (code.astype(str).str.strip().str.upper()
            .str.replace(r'\d+', lambda m: str(int(m.group())), regex=True))


def _norm(v):
    """Comparable form of a cell: Yes/No == 1/0, '1' == '1.0', missing -> None."""
    s = str(v).strip()
    if s in NA_STR or s.lower() == 'nan':
        return None
    s = {'Yes': '1', 'No': '0'}.get(s, s)
    try:
        return repr(float(s))
    except ValueError:
        return s


# ---------------------------------------------------------------- build
def _pb_obs():
    import anndata as ad
    a = ad.read_h5ad(H5AD, backed='r')
    return a.obs, int(a.n_obs)


def _restricted_obs(cfg, pb):
    """Pseudobulk gate rows with >= min_cells cells."""
    m = pb[pb['Populations_with_pc_and_pb_wide'].astype(str).values == cfg.gate]
    m = m[pd.to_numeric(m['psbulk_cells'], errors='coerce') >= cfg.min_cells]
    return m.astype(object).copy()


def _cells_obs(cfg, cells, pb):
    """One row per sample of the cell object with >= min_cells cells (all cell
    types, or one population), plus the pseudobulk-only columns."""
    # Platform duplicates: a biopsy sequenced on both MARS and SPID keeps one copy -
    # the one the Blueprint pipeline keeps (cells_rem_dupl_between_methods == False),
    # i.e. the same copy the pseudobulk was built from.
    dup = cells['cells_rem_dupl_between_methods'].astype(str).eq('True').values
    cells = cells[~dup]
    sc = cells['Sample.Code'].astype(str)
    sel = (np.ones(len(cells), bool) if cfg.gate == 'all'
           else cells['Populations'].astype(str).values == cfg.gate)
    n = sc[sel].value_counts()
    keep = set(n.index[n >= cfg.min_cells])
    rows = cells[sc.isin(keep).values]
    o = rows.drop_duplicates('Sample.Code').astype(object).copy()
    o.index = o['Sample.Code'].astype(str).values
    o['psbulk_cells'] = n.reindex(o.index).values
    umi = (pd.to_numeric(rows['total_counts'], errors='coerce')
           .groupby(rows['Sample.Code'].astype(str).values).sum()) if 'total_counts' in rows else None
    o['psbulk_counts'] = umi.reindex(o.index).values if umi is not None else o['psbulk_cells']
    o['n_genes_by_counts'] = np.nan
    meth = rows.groupby(rows['Sample.Code'].astype(str).values)['Method'].agg(
        lambda s: '+'.join(sorted(set(map(str, s)))))
    o['Method'] = meth.reindex(o.index).values
    is_mal = (pb['Populations_with_pc_and_pb_wide'].astype(str) == 'Malignant').values
    pr = pb.assign(_m=is_mal, _s=pb['Sample.Code'].astype(str).values)
    pr = pr.sort_values('_m', ascending=False).drop_duplicates('_s').set_index('_s')
    for c in PB_ONLY:
        o[c] = pd.Series(o.index, index=o.index).map(pr[c].astype(object)).values
    # Patient-code aliases. The pseudobulk pairs Hospital.Code with a corrected
    # Hospital.Code_edited (BISE trial codes: p008/p1008, p85/p185, p683/p684,
    # p594/p596). The cell object uses either spelling, so one patient can appear
    # under two codes. Canonical = the code used in the malignant rows (keeps
    # patient ids identical to the Malignant cohort); the edited code is kept for
    # the BISE join.
    pairs = pb[['Hospital.Code', 'Hospital.Code_edited']].astype(str).drop_duplicates().values
    mal_codes = set(pb.loc[is_mal, 'Hospital.Code'].astype(str))
    canon, edited = {}, {}
    for h, e in pairs:
        if h == e:
            continue
        c = h if h in mal_codes else (e if e in mal_codes else h)
        for x in (h, e):
            canon[x], edited[x] = c, e
    orig = o['Hospital.Code'].astype(str)
    o['Hospital.Code'] = orig.map(lambda x: canon.get(x, x)).values
    miss = pd.isna(o['Hospital.Code_edited'])
    o.loc[miss, 'Hospital.Code_edited'] = orig[miss].map(lambda x: edited.get(x, x)).values
    # Study from the cell object's own Project: the pseudobulk's Project_s is
    # wrong on some non-malignant gate rows (e.g. p596_2 'other' for a BISE sample).
    o['Project_s'] = o['Project'].astype(str).map(PROJECT_S).fillna('other').values
    o['_alias'] = (orig != o['Hospital.Code'].astype(str)).values
    o['_no_pb'] = ~pd.Series(o.index, index=o.index).isin(pr.index)
    return o


def _cell_disease(cells):
    """Per-sample Disease label from the cell annotation (mode over cells)."""
    x = cells[['Sample.Code', 'Disease']].astype(str)
    return x.groupby('Sample.Code')['Disease'].agg(lambda s: s.value_counts().index[0])


def _crf_patch(o):
    """Overwrite clinical columns with the 2026 CRF; return patched obs + audit."""
    crf = pd.read_excel(CRF, 'Clinical Data')
    crf = crf.loc[:, ~crf.columns.astype(str).str.startswith('Unnamed')]
    crf['_k'] = _key(crf['Code']) + '|' + _num(crf['Biopsy sequence No.']).astype('Int64').astype(str)
    dup = crf['_k'][crf['_k'].duplicated()].tolist()
    crf = crf.drop_duplicates('_k').set_index('_k')

    k = _key(o['Hospital.Code']) + '|' + _num(o['Biopsy.Sequence']).astype('Int64').astype(str)
    had = _txt(o['Code']).notna()
    hit = k.isin(crf.index)
    cols = [c for c in crf.columns if c in o.columns and c not in DATE_COLS]
    diffs = []
    for c in cols:
        # keep the h5ad's coding (e.g. FISH as Yes/No) when filling from the CRF
        yn = set(_txt(o[c]).dropna().astype(str)) <= {'Yes', 'No'}
        for idx in o.index[hit]:
            new = crf.at[k[idx], c]
            a_, b_ = _norm(o.at[idx, c]), _norm(new)
            if a_ == b_:
                continue
            if b_ is not None and yn:
                new = {'1.0': 'Yes', '0.0': 'No'}.get(b_, new)
            if had[idx]:
                diffs.append(dict(sample=o.at[idx, 'Sample.Code'], column=c,
                                  h5ad=a_, crf2026=b_))
            o.at[idx, c] = np.nan if b_ is None else new
    crf_new = sorted(o.loc[hit & ~had, 'Sample.Code'].astype(str))
    audit = dict(crf_file=CRF.name, crf_rows=int(len(crf)), crf_dup_keys=dup,
                 matched=int(hit.sum()), matched_before=int(had.sum()),
                 crf_new=crf_new, lost=sorted(o.loc[had & ~hit, 'Sample.Code'].astype(str)),
                 cols_patched=len(cols),
                 crf_cols_not_in_h5ad=[c for c in crf.columns if c not in o.columns])
    o['_crf'] = hit.values
    return o, diffs, audit


def _bise(o, d):
    """Baseline / response / survival for BISE JnJ from the trial patient table."""
    b = pd.read_csv(BISE_PATIENTS).set_index('Hospital.Code_edited')
    isb = d['project'].eq('BISE JnJ')
    bk = o.loc[isb, 'Hospital.Code_edited'].astype(str)
    g = lambda c: bk.map(b[c]).values
    d.loc[isb, 'age'] = g('PT_AGE')
    d.loc[isb, 'sex'] = pd.Series(g('PT_SEX'), index=bk.index).map({'M': 'Male', 'F': 'Female'}).values
    d.loc[isb, 'ISS'] = g('PT_BSLISS')
    d.loc[isb, 'R_ISS'] = g('PT_RISSSTG')
    hr = pd.Series(np.where(pd.Series(g('PT_HRISKABN')).eq('Y'), 'Yes',
                   np.where(pd.Series(g('PT_STDRISK')).eq('Y'), 'No', np.nan)), index=bk.index)
    d.loc[isb, 'high_risk_trial'] = hr.values
    d.loc[isb, 'bise_arm_code'] = g('PT_ARMCD')
    d.loc[isb, 'best_response'] = pd.Series(g('PT_IRCBRESP')).map(BISE_BR).values
    d.loc[isb, 'pfs_m'] = g('PT_IRCPFSM_time')
    d.loc[isb, 'pfs_e'] = g('PT_IRCPFS_event')
    d.loc[isb, 'os_m'] = g('PT_OSM_time')
    d.loc[isb, 'os_e'] = g('PT_OS_event')
    for src, dst in [('PT_PRPI', 'bise_prior_pi'), ('PT_PRIMID', 'bise_prior_imid')]:
        d.loc[isb, dst] = pd.Series(g(src)).map({'Y': 'Exposed', 'N': 'Not given'}).values
    d.loc[isb, 'surv_src'] = 'BISE trial (IRC PFS, from randomisation)'
    return d


def _san(df):
    """np.where(..., np.nan) upstream leaves the STRING 'nan' in object columns."""
    obj = df.select_dtypes(include='object').columns
    df[obj] = df[obj].replace({'nan': np.nan, 'None': np.nan, 'NA': np.nan})
    return df


def build(cfg=Cfg()):
    import anndata as ad
    pb, n_pb = _pb_obs()
    cells = ad.read_h5ad(CELLS_H5AD, backed='r').obs
    dflag = cells['cells_rem_dupl_between_methods'].astype(str).eq('True')
    dup_info = dict(samples=sorted(set(cells.loc[dflag.values, 'Sample.Code'].astype(str))),
                    cells_dropped=int(dflag.sum()))
    if cfg.source == 'pb':
        o = _restricted_obs(cfg, pb)
        srcinfo = dict(source='pseudobulk object', unit='pseudobulk profiles', n_source=n_pb,
                   gate_desc=f'{cfg.gate}-gate pseudobulks with ≥ {cfg.min_cells} cells')
    else:
        o = _cells_obs(cfg, cells, pb)
        srcinfo = dict(source='annotated PC + TME cell object', unit='samples',
                   n_source=int(cells['Sample.Code'].nunique()),
                   gate_desc=(f'samples with ≥ {cfg.min_cells} cells of any type' if cfg.gate == 'all'
                              else f'samples with ≥ {cfg.min_cells} {cfg.gate} cells'),
                   no_pseudobulk=sorted(o.index[o['_no_pb']]),
                   code_aliases=sorted(f"{x} -> {y}" for x, y in
                                       zip(o.loc[o['_alias'], 'Sample.Code'], o.loc[o['_alias'], 'Hospital.Code'])))
    n_pop = len(o)
    o, diffs, audit = _crf_patch(o)

    dis = _cell_disease(cells)
    o['_ann_disease'] = o['Sample.Code'].astype(str).map(dis)
    healthy_pat = sorted(set(o.loc[o['_ann_disease'].eq('Healthy'), 'Hospital.Code'].astype(str)))
    excl = o['Hospital.Code'].astype(str).isin(healthy_pat) & (not cfg.keep_healthy)
    o = o[~excl].copy()

    base_obs = CM.build_obs(o)
    tx = TX.build_tx(o, base_obs)
    d = base_obs.drop(columns=[c for c in tx.columns if c in base_obs.columns]).join(tx)
    d = _san(d)
    d['ann_disease'] = o['_ann_disease']
    d['tissue'] = o['Tissue'].astype(str)
    d['crf'] = o['_crf'].astype(bool)
    d['study'] = d['project'].map(STUDY_LABEL)

    # --- extra baseline columns not in build_obs
    for src, dst in FISH:
        d['f_' + dst] = CM._yesno(o[src]).replace({'nan': np.nan})
    d['igh_rearr'] = _num(o['IGH rearrangement']).map({0: 'No', 1: 'Yes'})
    fish_cols = ['f_' + dst for _, dst in FISH]
    d['fish_any'] = d[fish_cols].notna().any(axis=1)
    hr = d[['f_' + dict(FISH)[c] for c in HIGH_RISK]]
    d['high_risk_fish'] = np.where(hr.eq('Yes').any(axis=1), 'Yes',
                                   np.where(hr.notna().all(axis=1), 'No', np.nan))
    d['high_risk_fish'] = d['high_risk_fish'].replace({'nan': np.nan})
    d['high_risk_trial'] = np.nan
    d['dys_detail'] = d['dyscrasia']
    d['started_next'] = _num(o['Started next treatment - 0=No, 1=Yes']).map({0: 'No', 1: 'Yes'})
    d['krd_outcome'] = _num(o['KRD Regimen']).map({2: 'Refractory', 3: 'Unknown', 4: 'Sensitive'})
    for suf in ['3M', '6M', '9M']:
        d[f'cart_resp_{suf}'] = _txt(o[f'CART_response_{suf}'])
        d[f'kydar_resp_{suf}'] = _txt(o[f'Kydar_response_{suf}'])
    d['penta_exp'] = _num(o['Penta Exp.']).map({0: 'No', 1: 'Yes'})
    d['penta_ref'] = _num(o['Penta Ref.']).map({0: 'No', 1: 'Yes'})
    d['triple_exp'] = _num(o['Triple Exp.']).map({0: 'No', 1: 'Yes'})
    d['triple_ref'] = _num(o['Triple Ref.']).map({0: 'No', 1: 'Yes'})
    d['bise_arm_code'] = np.nan
    d['bise_prior_pi'] = np.nan
    d['bise_prior_imid'] = np.nan
    d['surv_src'] = np.where(d['pfs_m'].notna() | d['os_m'].notna(), 'CRF (from biopsy)', np.nan)
    d['surv_src'] = d['surv_src'].replace({'nan': np.nan})

    d = _bise(o, d)

    # --- entity
    ent = d['dyscrasia'].map(ENTITY_FROM_DYS)
    dyc = _num(o[DYS_COL]).reindex(d.index)
    isnd = ent.eq('NDMM')
    ent[isnd] = dyc[isnd].map(NDMM_SPLIT)
    src = pd.Series(None, index=d.index, dtype=object)
    src[ent.notna()] = 'CRF'
    isb = d['project'].eq('BISE JnJ')
    ent[isb & ent.isna()] = 'RRMM'
    src[isb & src.isna()] = 'BISE trial (RRMM by eligibility)'
    fb = ent.isna()
    ent[fb] = d.loc[fb, 'ann_disease'].map(ENTITY_FROM_ANN)
    src[fb] = 'cell annotation'
    ent = ent.fillna('Unknown')
    d['entity'] = ent
    d['entity_src'] = src
    if 'dys_detail' in d:
        d.loc[isb & d['dys_detail'].isna(), 'dys_detail'] = 'RRMM'

    # --- post-biopsy regimen
    raw = d['post_line_text'].astype(object).copy()
    raw = raw.where(raw.notna(), np.nan)
    raw = raw.str.replace(r'\s+', ' ', regex=True).str.strip()
    d['post_src'] = np.where(raw.notna(), 'CRF', np.nan)
    arm = d['bise_arm_code']
    isarm = isb & arm.isin(['TAL-D', 'TAL-DP', 'DPD'])
    raw[isarm] = arm[isarm]
    d.loc[isarm, 'post_src'] = 'BISE arm'
    for proj, reg in BY_DESIGN.items():
        m = d['project'].eq(proj) & raw.isna() & d['time'].eq('Pre')
        raw[m] = reg
        d.loc[m, 'post_src'] = 'by study design'
    d['post_regimen'] = raw.replace({'TAL-D': 'Tal-D', 'TAL-DP': 'Tal-DP', 'DPD': 'DPd'})
    d['post_group'] = raw.map(REGIMEN_GROUP)
    d.loc[raw.notna() & d['post_group'].isna(), 'post_group'] = 'Other'
    d['post_src'] = d['post_src'].replace({'nan': np.nan})

    # --- best response: CRF codes kept as is; BISE filled above
    d['best_response'] = d['best_response'].where(d['best_response'].isin(BEST_ORDER))

    # --- one row per patient
    ordr = d.assign(_i=range(len(d))).sort_values(['patient', 'biopsy', 'lib'],
                                                  ascending=[True, True, False])
    base = list(ordr.groupby('patient', sort=False).head(1).index)

    srcinfo['dedup'] = dup_info
    qc = dict(srcinfo, n_selected=n_pop, min_cells=cfg.min_cells, gate=cfg.gate, label=cfg.label,
              tag=cfg.tag, keep_healthy=cfg.keep_healthy,
              healthy_excluded=[] if cfg.keep_healthy else healthy_pat,
              n_healthy_samples=int(excl.sum()),
              n_samples=int(len(d)), n_patients=int(d['patient'].nunique()),
              n_base=len(base), n_repeat=int(len(d) - len(base)), crf=audit)
    d = _san(d.drop(columns=[c for c in d.columns if c in DATE_COLS], errors='ignore'))
    return dict(obs=d, base=base, diffs=diffs, qc=qc)


def load(cfg=Cfg(), force=False):
    if cfg.cache.exists() and not force:
        return pd.read_pickle(cfg.cache)
    D = build(cfg)
    pd.to_pickle(D, cfg.cache)
    return D


if __name__ == '__main__':
    from bpc_config import from_args
    cfg, _ = from_args(desc='Build the cohort cache for one selection rule')
    D = load(cfg, force=True)
    o, b = D['obs'], D['obs'].loc[D['base']]
    q = D['qc']
    for k, v in q.items():
        if k != 'crf':
            print(f'{k:22s} {v}')
    for k, v in q['crf'].items():
        print(f'  crf.{k:20s} {v}')
    print('diffs', len(D['diffs']))
    print(pd.DataFrame(D['diffs']).to_string() if D['diffs'] else '')
    print(pd.crosstab(b['entity'], b['study'], margins=True))
    print(pd.crosstab(b['entity'], b['entity_src']))
    print(b['post_group'].value_counts(dropna=False))
    print(b['best_response'].value_counts(dropna=False))
