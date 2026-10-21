# -*- coding: utf-8 -*-
"""Shared cohort + normalisation for the MARS/SPID FCRL2 target profile.

Everything downstream imports `load()`. Read the module docstring before
changing any of it — several choices here are deliberate and were settled with
the user before any analysis was run.

NORMALISATION
-------------
The stored `CPM` layer in the h5ad is NOT counts-per-million over the genes the
object now carries. It was built as

    pdata.layers['CPM'] = pdata.layers['counts'].copy()
    sc.pp.normalize_total(pdata, target_sum=1e6, layer='CPM', ...)

*before* the gene set was reduced to the 17,472 currently present, so its rows
sum to 630k-860k (median 777k) rather than 1e6. The shortfall is the share of
each library that sat in genes since dropped, and it varies ~40% between
samples — an uncontrolled per-sample factor riding on every cross-patient
comparison. We therefore recompute CPM from `counts` over the retained genes.

The stored `TPM` layer applies a transcript-length correction (per-gene factor
spans 665x; GPRC5D x2.87 vs CD38 x0.46). MARS-seq and SPID are both 3'-end UMI
protocols: one tag per molecule, no coverage along the transcript. Length
correction is therefore wrong for this data in both directions of comparison,
and TPM is not used anywhere in this report. CPM/TMM-CPM carries both the
between-patient and the cross-gene panels.

COHORT
------
- `Populations_with_pc_and_pb_wide == 'Malignant'`
- >= MIN_CELLS pseudobulk cells (uneven depth: 20-1881 cells per sample)
- patient-level rows = first available biopsy per Hospital.Code (lowest
  Biopsy.Sequence). All samples are retained separately for the longitudinal
  section.

Two platforms are pooled (MARS n=163, SPID n=97) with `Method` tested as a
variable and every key comparison repeated within each platform.
"""
import os, warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
H5AD = REPO / 'data' / 'processed' / (
    'pseudobulk_PC_and_TME_gates_restricted_normalisations_v_20250306.h5ad')
CACHE = HERE / 'mars_fcrl2_cache.npz'

POP = 'Malignant'
MIN_CELLS = 50           # settled with user; keeps almost everything
GENE_MIN_COUNT = 5       # gene filter: count >= 5 ...
GENE_MIN_SAMPLES = 10    # ... in >= 10 samples

TARGET = 'FCRL2'
TARGETS = ['FCRL2', 'FCRL5', 'GPRC5D', 'CD38', 'TNFRSF17']
FCRLS = ['FCRL1', 'FCRL2', 'FCRL3', 'FCRL4', 'FCRL5']
CONTAM = ['PTPRC', 'CD3E', 'MS4A1', 'LYZ', 'CD19', 'CD79A', 'NKG7', 'ITGAM',
          'HBA1', 'HBB']
PCMARK = ['SDC1', 'PRDM1', 'IRF4', 'XBP1', 'TNFRSF17', 'MZB1']


# ---------------------------------------------------------------- TMM
def tmm_factors(counts, logratio_trim=0.30, sum_trim=0.05, ref_idx=None):
    """edgeR calcNormFactors(method='TMM'), reimplemented.

    counts : (n_samples, n_genes) non-negative array
    returns normalisation factors, geometric mean 1.
    """
    counts = np.asarray(counts, dtype=float)
    n = counts.shape[0]
    lib = counts.sum(1)

    if ref_idx is None:
        # reference = sample whose upper quartile of y/N is closest to the mean
        with np.errstate(invalid='ignore', divide='ignore'):
            f75 = np.array([np.quantile(counts[i][counts[i] > 0] / lib[i], 0.75)
                            if (counts[i] > 0).any() else np.nan
                            for i in range(n)])
        ref_idx = int(np.nanargmin(np.abs(f75 - np.nanmean(f75))))

    ref = counts[ref_idx]
    nref = lib[ref_idx]
    f = np.ones(n)
    for i in range(n):
        obs, nobs = counts[i], lib[i]
        keep = (obs > 0) & (ref > 0)
        if keep.sum() < 10:
            f[i] = 1.0
            continue
        o, r = obs[keep], ref[keep]
        with np.errstate(invalid='ignore', divide='ignore'):
            M = np.log2((o / nobs) / (r / nref))
            A = 0.5 * np.log2((o / nobs) * (r / nref))
            w = (nobs - o) / (nobs * o) + (nref - r) / (nref * r)
        ok = np.isfinite(M) & np.isfinite(A) & np.isfinite(w)
        M, A, w = M[ok], A[ok], w[ok]
        if len(M) < 10:
            f[i] = 1.0
            continue
        nn = len(M)
        loM, hiM = np.floor(nn * logratio_trim) + 1, nn - np.floor(nn * logratio_trim)
        loA, hiA = np.floor(nn * sum_trim) + 1, nn - np.floor(nn * sum_trim)
        rM, rA = M.argsort().argsort() + 1, A.argsort().argsort() + 1
        sel = (rM >= loM) & (rM <= hiM) & (rA >= loA) & (rA <= hiA)
        if sel.sum() == 0 or w[sel].sum() == 0:
            f[i] = 1.0
            continue
        f[i] = 2 ** (np.sum(w[sel] * M[sel]) / np.sum(w[sel]))
    return f / np.exp(np.mean(np.log(f)))


# ---------------------------------------------------------------- obs recode
def _num(s):
    return pd.to_numeric(s, errors='coerce')


def _yesno(s):
    m = s.astype(str).str.strip().str.lower()
    return pd.Series(np.where(m.isin(['yes', '1', '1.0', 'true']), 'Yes',
                     np.where(m.isin(['no', '0', '0.0', 'false']), 'No', np.nan)),
                     index=s.index)


def _exposed(s):
    """Drug columns are numeric line-counts; >0 means exposed before biopsy."""
    v = _num(s)
    return pd.Series(np.where(v.isna(), np.nan,
                     np.where(v > 0, 'Exposed', 'Naive')), index=s.index)


# NDMM is ONE category everywhere. Code 5 (Naive_NDMM) and code 2 (NDMM) are
# merged here, and dyscrasia codes 10 and 0 are merged the same way, so every
# disease-stage comparison in the report shows a single NDMM box.
# An earlier revision split naive from treated NDMM; that was dropped on
# request. To restore it: give code 5 its own label below, add a matching
# LEVEL_ORDER entry, and put the column back into DISEASE_PANEL.
STAGE_MAP = {0: 'MGUS', 1: 'SMM', 2: 'NDMM', 3: 'RRMM', 5: 'NDMM'}
# Disease trajectory, not median order — a stage axis should read left to right
# as the disease advances. Kruskal-Wallis is order-invariant, so fixing the
# level order changes the picture and not a single p-value.
STAGE_ORDER = ['MGUS', 'SMM', 'NDMM', 'RRMM']

# The finer diagnosis column, and the ACCURATE one. `Disease Stage` has no code
# for AL amyloidosis, solitary plasmacytoma or MGRS, so it files those patients
# under a myeloma stage: at patient level, 5 NDAL + 1 NDSPC counted as NDMM,
# 5 RRAL as RRMM, 1 MGRS as SMM — 12 non-myeloma patients in all. Prefer
# `dyscrasia` when the distinction matters, `dyscrasia_mm` for an MM-only set.
DYS_MAP = {0: 'NDMM', 1: 'RRMM', 2: 'SMM', 3: 'MGUS', 4: 'NDAL', 5: 'RRAL',
           6: 'NDSPC', 7: 'MGRS', 10: 'NDMM'}   # 10 = Naive_NDMM, merged into
                                                # NDMM; 8 = None -> NaN
DYS_ORDER = ['MGUS', 'MGRS', 'SMM', 'NDSPC', 'NDMM', 'RRMM', 'NDAL', 'RRAL']
DYS_MM = ['MGUS', 'SMM', 'NDMM', 'RRMM']                   # myeloma spectrum only
HC_MAP = {0: 'IgG', 1: 'IgA', 2: 'IgD', 3: 'Light-chain only', 4: 'IgM'}
LC_MAP = {0: 'Kappa', 1: 'Lambda'}
SEX_MAP = {0: 'Male', 1: 'Female'}


def build_obs(o):
    """Return a tidy frame of the variables the report tests."""
    d = pd.DataFrame(index=o.index)
    d['sample'] = o['Sample.Code'].astype(str)
    d['patient'] = o['Hospital.Code'].astype(str)
    d['biopsy'] = _num(o['Biopsy.Sequence'])
    d['Method'] = o['Method'].astype(str)
    d['Project'] = o['Project_s'].astype(str)
    d['cells'] = _num(o['psbulk_cells'])
    d['lib'] = _num(o['psbulk_counts'])
    d['n_genes'] = _num(o['n_genes_by_counts'])

    # --- molecular
    d['HP_call'] = o['HP_call'].astype(str).replace({'nan': np.nan, 'NA': np.nan})
    d['chr1q'] = o['chr1_q_call'].astype(str).replace({'nan': np.nan, 'NA': np.nan})
    d['chr10q'] = o['chr10_q_call'].astype(str).replace({'nan': np.nan, 'NA': np.nan})
    d['arch'] = o['arch'].astype(str).replace({'NA': np.nan, 'nan': np.nan})
    p = o['prolif_high_0.1'].astype(str)
    d['prolif'] = pd.Series(np.where(p.isin(['True', 'true', '1', '1.0']), 'High',
                            np.where(p.isin(['False', 'false', '0', '0.0']), 'Low',
                                     np.nan)), index=o.index)
    d['cnv_burden'] = _num(o['cnv_burden'])

    # --- FISH / cytogenetics
    for src, dst in [('t(11:14)', 't_11_14'), ('t(4:14)', 't_4_14'),
                     ('t(14:16)', 't_14_16'), ('del(17p)', 'del_17p'),
                     ('del(13q)', 'del_13q'), ('del(1p)', 'del_1p'),
                     ('1q21+', 'fish_1q21')]:
        d[dst] = _yesno(o[src])
    d['Cyto_Risk'] = o['Cyto_Risk'].astype(str).replace({'NA': np.nan, 'nan': np.nan})

    # --- clinical
    st = _num(o['Disease Stage (MGUS=0, SMM=1, NDMM=2, RRMM=3, None=4, 5=Naïve_NDMM)'])
    d['stage'] = st.map(STAGE_MAP)
    dy = _num(o['Plasma cell dyscrasia at Bx time(0=NDMM, 1=RRMM, 2=SMM 3=MGUS,'
                '4=NDAL, 5=RRAL, 6=NDSPC, 7=MGRS, 8=None, 10=Naïve_NDMM)'])
    d['dyscrasia'] = dy.map(DYS_MAP)
    d['dyscrasia_mm'] = d['dyscrasia'].where(d['dyscrasia'].isin(DYS_MM))
    d['amyloid'] = pd.Series(
        np.where(d['dyscrasia'].isna(), np.nan,
                 np.where(d['dyscrasia'].isin(['NDAL', 'RRAL']), 'AL amyloidosis',
                          'Not AL')), index=o.index)
    d['time_from_dx'] = _num(o['Time from Diagnosis [Years]'])
    d['emd'] = _num(o['EMD (0=No, 1=Yes)']).map({0: 'No', 1: 'Yes'})
    d['advanced'] = _num(o['Advanced from SMM/MGUS']).map({0: 'No', 1: 'Yes'})
    d['ISS'] = _num(o['ISS']).map({1: 'I', 2: 'II', 3: 'III'})
    d['R_ISS'] = _num(o['R-ISS']).map({1: 'I', 2: 'II', 3: 'III'})
    d['heavy_chain'] = _num(o['Inv. Heavy Chain (0=IgG, 1=IgA, 2=IgD, 3=None, 4=IgM)']).map(HC_MAP)
    d['light_chain'] = _num(o['Inv. Light Chain (0=Kappa, 1=Lambda)']).map(LC_MAP)
    d['sex'] = _num(o['Gender (0=M, 1=F)']).map(SEX_MAP)
    d['age'] = _num(o['age at Bx'])

    # --- treatment / response
    _rn = {'None': np.nan, 'nan': np.nan, 'NA': np.nan, 'None ': np.nan}
    d['response'] = o['general_response'].astype(str).replace(_rn)
    d['resp_group'] = o['resp_group'].astype(str).replace({'nan': np.nan, 'NA': np.nan})
    # Every other response definition carried in the annotation. These are a
    # separate post-hoc panel, not part of the pre-specified family - see
    # RESPONSE_PANEL below.
    d['best_response'] = o['Best Response'].astype(str).replace(_rn)
    for suf in ['3M', '4M', '6M', '9M']:
        d[f'pfs_resp_{suf}'] = o[f'general_pfs_response_{suf}'].astype(str).replace(_rn)
        d[f'pfs_resp_cens_{suf}'] = o[f'general_pfs_response_cens_{suf}'].astype(str).replace(_rn)
        d[f'kydar_resp_cens_{suf}'] = o[f'Kydar_response_cens_{suf}'].astype(str).replace(_rn)
    d['prior_lines'] = _num(o['No. of Pre-Biopsy Treatment Regimens'])
    for src, dst in [('Daratumumab', 'dara'), ('Lenalidomide', 'len'),
                     ('Bortezomib', 'bort'), ('Carfilzomib', 'carf'),
                     ('Auto-SCT', 'asct')]:
        d[dst] = _exposed(o[src])
    d['imid_ref'] = _yesno(o['IMiD Resistance (Len/Pom/Thali)'])
    d['pi_ref'] = _yesno(o['PI Resistance (Bort/Carf/Ixa)'])
    d['triple_ref'] = _yesno(o['Triple Ref.'])

    # --- survival
    d['pfs_m'] = _num(o[' PFS (Months)'])
    d['pfs_e'] = _num(o['PFS Event'])
    d['os_m'] = _num(o['OS (Months)'])
    d['os_e'] = _num(o['Death Event'])
    return d


# The pre-specified, BH-corrected omnibus family. Anything not listed here that
# appears in the report is post-hoc and labelled as such.
FAMILY = [
    # (column, kind, display label, group)
    ('HP_call',      'cat', 'HP (HP_call)',        'Molecular'),
    ('chr1q',        'cat', 'chr1q CNV call',                 'Molecular'),
    ('arch',         'cat', 'Archetype (arch)',               'Molecular'),
    ('prolif',       'cat', 'Proliferation (prolif_high_0.1)', 'Molecular'),
    ('cnv_burden',   'num', 'CNV burden',                     'Molecular'),
    ('chr10q',       'cat', 'chr10q CNV call',                'Molecular'),
    ('t_11_14',      'cat', 't(11;14)',                       'Cytogenetics'),
    ('t_4_14',       'cat', 't(4;14)',                        'Cytogenetics'),
    ('t_14_16',      'cat', 't(14;16)',                       'Cytogenetics'),
    ('del_17p',      'cat', 'del(17p)',                       'Cytogenetics'),
    ('del_13q',      'cat', 'del(13q)',                       'Cytogenetics'),
    ('del_1p',       'cat', 'del(1p)',                        'Cytogenetics'),
    ('fish_1q21',    'cat', '1q21+ (FISH)',                   'Cytogenetics'),
    ('Cyto_Risk',    'cat', 'Cytogenetic risk',               'Cytogenetics'),
    ('stage',        'cat', 'Disease stage',                  'Clinical'),
    ('ISS',          'cat', 'ISS',                            'Clinical'),
    ('R_ISS',        'cat', 'R-ISS',                          'Clinical'),
    ('heavy_chain',  'cat', 'Heavy chain isotype',            'Clinical'),
    ('light_chain',  'cat', 'Light chain',                    'Clinical'),
    ('sex',          'cat', 'Sex',                            'Clinical'),
    ('age',          'num', 'Age at biopsy',                  'Clinical'),
    ('response',     'cat', 'Response (R/NR)',                'Treatment'),
    ('resp_group',   'cat', 'Response depth',                 'Treatment'),
    ('prior_lines',  'num', 'Prior treatment lines',          'Treatment'),
    # Per-drug exposure columns are EXCLUDED. They are coded {NA, 1, 2} with no
    # zero level (e.g. Daratumumab NA=181 / 2=66 / 1=13), so exposed cannot be
    # told from unexposed without the codebook. Treatment burden is covered
    # unambiguously by prior_lines and the refractory flags.
    ('imid_ref',     'cat', 'IMiD refractory',                'Treatment'),
    ('pi_ref',       'cat', 'PI refractory',                  'Treatment'),
    ('triple_ref',   'cat', 'Triple refractory',              'Treatment'),
]

# Reported but deliberately OUTSIDE the corrected family: technical variables
# belong to QC, not to the biological question.
TECHNICAL = [
    ('Method',  'cat', 'Platform (MARS / SPID)', 'Technical'),
    ('cells',   'num', 'Pseudobulk cells',       'Technical'),
    ('lib',     'num', 'Pseudobulk counts',      'Technical'),
    ('n_genes', 'num', 'Genes detected',         'Technical'),
]

# Every response definition the annotation carries, as its OWN BH family.
# `response` and `resp_group` also sit in FAMILY above because they were
# pre-specified; the rest were added after the first results were seen, so
# folding them into that family would quietly inflate it. They are corrected
# together here and labelled post-hoc.
RESPONSE_PANEL = [
    ('best_response',      'cat', 'Best response'),
    ('response',           'cat', 'Overall response (R / NR)'),
    ('resp_group',         'cat', 'Response depth'),
    ('pfs_resp_3M',        'cat', 'PFS-based response, 3 months'),
    ('pfs_resp_4M',        'cat', 'PFS-based response, 4 months'),
    ('pfs_resp_6M',        'cat', 'PFS-based response, 6 months'),
    ('pfs_resp_9M',        'cat', 'PFS-based response, 9 months'),
    ('pfs_resp_cens_3M',   'cat', 'PFS-based response, censored, 3 months'),
    ('pfs_resp_cens_4M',   'cat', 'PFS-based response, censored, 4 months'),
    ('pfs_resp_cens_6M',   'cat', 'PFS-based response, censored, 6 months'),
    ('pfs_resp_cens_9M',   'cat', 'PFS-based response, censored, 9 months'),
    ('kydar_resp_cens_3M', 'cat', 'Kydar response, censored, 3 months'),
    ('kydar_resp_cens_6M', 'cat', 'Kydar response, censored, 6 months'),
    ('kydar_resp_cens_9M', 'cat', 'Kydar response, censored, 9 months'),
]

# Level order for the ordered response scales, best outcome first.
BEST_RESPONSE_ORDER = ['sCR', 'CR', 'MRDneg', 'VGPR', 'PR', 'MR', 'SD', 'PD']

# Every disease-descriptor column in the annotation, as its own BH family.
# `stage` is the one already inside FAMILY; the rest are post-hoc additions.
DISEASE_PANEL = [
    ('stage',        'cat', 'Disease stage'),
    ('dyscrasia',    'cat', 'Plasma cell dyscrasia, all entities'),
    ('dyscrasia_mm', 'cat', 'Plasma cell dyscrasia, myeloma spectrum only'),
    ('amyloid',      'cat', 'AL amyloidosis vs not'),
    ('emd',          'cat', 'Extramedullary disease'),
    ('advanced',     'cat', 'Advanced from SMM/MGUS'),
    ('time_from_dx', 'num', 'Time from diagnosis (years)'),
]

# Variables with a natural scale, so the axis is not median-sorted. Anything
# absent from this map falls back to median order.
LEVEL_ORDER = {
    'stage': STAGE_ORDER,
    'dyscrasia': DYS_ORDER,
    'dyscrasia_mm': DYS_MM,
    'best_response': BEST_RESPONSE_ORDER,
    'ISS': ['I', 'II', 'III'],
    'R_ISS': ['I', 'II', 'III'],
    'Cyto_Risk': ['Standard Risk', 'Single Hit', '2+ Hits'],
}

# Tidy column -> the column it was read from in adata.obs. The report prints
# this so a reader can go straight back to the annotation.
SOURCE = {
    'HP_call': 'HP_call', 'chr1q': 'chr1_q_call', 'chr10q': 'chr10_q_call',
    'arch': 'arch', 'prolif': 'prolif_high_0.1', 'cnv_burden': 'cnv_burden',
    't_11_14': 't(11:14)', 't_4_14': 't(4:14)', 't_14_16': 't(14:16)',
    'del_17p': 'del(17p)', 'del_13q': 'del(13q)', 'del_1p': 'del(1p)',
    'fish_1q21': '1q21+', 'Cyto_Risk': 'Cyto_Risk',
    'stage': 'Disease Stage (MGUS=0, SMM=1, NDMM=2, RRMM=3, None=4, 5=Naïve_NDMM)',
    'ISS': 'ISS', 'R_ISS': 'R-ISS',
    'heavy_chain': 'Inv. Heavy Chain (0=IgG, 1=IgA, 2=IgD, 3=None, 4=IgM)',
    'light_chain': 'Inv. Light Chain (0=Kappa, 1=Lambda)',
    'sex': 'Gender (0=M, 1=F)', 'age': 'age at Bx',
    'dyscrasia': 'Plasma cell dyscrasia at Bx time(...)',
    'dyscrasia_mm': 'Plasma cell dyscrasia at Bx time(...), myeloma spectrum only',
    'amyloid': 'Plasma cell dyscrasia at Bx time(...), AL vs not',
    'time_from_dx': 'Time from Diagnosis [Years]',
    'emd': 'EMD (0=No, 1=Yes)', 'advanced': 'Advanced from SMM/MGUS',
    'response': 'general_response', 'resp_group': 'resp_group',
    'best_response': 'Best Response',
    'prior_lines': 'No. of Pre-Biopsy Treatment Regimens',
    'imid_ref': 'IMiD Resistance (Len/Pom/Thali)',
    'pi_ref': 'PI Resistance (Bort/Carf/Ixa)', 'triple_ref': 'Triple Ref.',
    'Method': 'Method', 'cells': 'psbulk_cells', 'lib': 'psbulk_counts',
    'n_genes': 'n_genes_by_counts',
}
for _s in ['3M', '4M', '6M', '9M']:
    SOURCE[f'pfs_resp_{_s}'] = f'general_pfs_response_{_s}'
    SOURCE[f'pfs_resp_cens_{_s}'] = f'general_pfs_response_cens_{_s}'
    SOURCE[f'kydar_resp_cens_{_s}'] = f'Kydar_response_cens_{_s}'


def load(force=False):
    """Build (or reload) the analysis-ready cohort.

    Returns dict with:
      obs        tidy per-sample annotation, ALL retained Malignant samples
      cpm, tmm   (n_samples, n_genes) DataFrames, library-share x 1e6
      genes      retained gene symbols
      base       index labels of the one-per-patient cohort
      qc         provenance numbers for the methods panel
    """
    if CACHE.exists() and not force:
        z = np.load(CACHE, allow_pickle=True)
        obs = pd.DataFrame(z['obs'], index=z['idx'], columns=z['obscols'])
        for c in obs.columns:
            obs[c] = pd.to_numeric(obs[c], errors='ignore')
        genes = list(z['genes'])
        cpm = pd.DataFrame(z['cpm'], index=z['idx'], columns=genes)
        tmm = pd.DataFrame(z['tmm'], index=z['idx'], columns=genes)
        return dict(obs=obs, cpm=cpm, tmm=tmm, genes=genes,
                    base=list(z['base']), qc=dict(z['qc'].item()))

    import anndata as ad
    import scipy.sparse as sp

    a = ad.read_h5ad(H5AD)
    n_all = a.n_obs
    mask = a.obs['Populations_with_pc_and_pb_wide'].astype(str).values == POP
    A = a[mask].copy()
    n_pop = A.n_obs

    cells = pd.to_numeric(A.obs['psbulk_cells'], errors='coerce').values
    keep = cells >= MIN_CELLS
    n_dropped_cells = int((~keep).sum())
    A = A[keep].copy()

    C = A.layers['counts']
    C = C.toarray() if sp.issparse(C) else np.asarray(C)
    C = np.rint(C).astype(float)

    gkeep = ((C >= GENE_MIN_COUNT).sum(0) >= GENE_MIN_SAMPLES)
    n_genes_in = int(C.shape[1])
    genes = list(np.asarray(A.var_names)[gkeep])
    Cf = C[:, gkeep]
    mass_kept = float(Cf.sum() / C.sum())

    lib = Cf.sum(1)
    cpm = Cf / lib[:, None] * 1e6
    nf = tmm_factors(Cf)
    tmm = Cf / (lib * nf)[:, None] * 1e6

    idx = list(A.obs_names)
    obs = build_obs(A.obs)
    obs['tmm_factor'] = nf
    obs['lib_filtered'] = lib

    # one row per patient: first AVAILABLE biopsy (lowest Biopsy.Sequence);
    # ties broken by the deeper pseudobulk.
    ordr = obs.assign(_i=range(len(obs))).sort_values(
        ['patient', 'biopsy', 'lib'], ascending=[True, True, False])
    base = list(ordr.groupby('patient', sort=False).head(1).index)

    qc = dict(
        n_obs_all=int(n_all), n_malignant=int(n_pop),
        min_cells=MIN_CELLS, n_dropped_low_cells=n_dropped_cells,
        n_samples=int(len(idx)), n_patients=int(obs['patient'].nunique()),
        n_base=int(len(base)), n_repeat=int(len(idx) - len(base)),
        n_genes_in=n_genes_in, n_genes_kept=int(len(genes)),
        gene_filter=f'count >= {GENE_MIN_COUNT} in >= {GENE_MIN_SAMPLES} samples',
        counts_mass_retained=mass_kept,
        tmm_factor_min=float(nf.min()), tmm_factor_max=float(nf.max()),
        target_in_matrix=bool(TARGET in genes),
        unit='TMM-CPM (log1p for tests and plots)',
        note_tpm_excluded=('MARS-seq and SPID are 3\'-end UMI protocols; the '
                           'stored TPM layer applies a transcript-length '
                           'correction that does not apply to tag counts and '
                           'is not used anywhere in this report.'),
        note_stored_cpm=('The stored CPM layer was normalised over a larger '
                         'gene set and its rows sum to 630k-860k, not 1e6; '
                         'CPM here is recomputed from counts over the '
                         'retained genes.'),
    )

    np.savez_compressed(
        CACHE, obs=obs.astype(object).values, obscols=np.array(obs.columns),
        idx=np.array(idx, dtype=object), genes=np.array(genes, dtype=object),
        cpm=cpm.astype(np.float32), tmm=tmm.astype(np.float32),
        base=np.array(base, dtype=object), qc=np.array(qc, dtype=object))

    return dict(obs=obs, cpm=pd.DataFrame(cpm, index=idx, columns=genes),
                tmm=pd.DataFrame(tmm, index=idx, columns=genes),
                genes=genes, base=base, qc=qc)


if __name__ == '__main__':
    D = load(force=True)
    for k, v in D['qc'].items():
        print(f'{k:26s} {v}')
    t = D['tmm'][TARGET]
    print(f'\n{TARGET} TMM-CPM  median {t.median():.1f}  '
          f'zeros {(t == 0).sum()}/{len(t)}  max {t.max():.1f}')
