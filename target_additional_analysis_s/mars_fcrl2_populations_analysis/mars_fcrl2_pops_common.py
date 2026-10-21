# -*- coding: utf-8 -*-
"""Shared cohort + normalisation for the MARS/SPID FCRL2 CROSS-POPULATION EDA.

Companion to ../mars_fcrl2_target_analysis/ (malignant gate only). That report
asked "how does FCRL2 vary between patients?". This one asks "where in the bone
marrow is FCRL2 expressed at all?" — the specificity / off-tumour question,
which was open thread #2 in the malignant report's README.

Every decision below was settled with the user before any analysis was run.
Do not silently undo one; see README §7.

POPULATIONS
-----------
All 17 gates in `Populations_with_pc_and_pb_wide` are carried. Eleven of them
have a median FCRL2 of exactly zero, and that IS the finding — dropping them
would delete the evidence for specificity.

Cross-gate COUNTS in the report are quoted over the 15 gates with >= 3 tier-A
patients (DC_IRF8 n=2 and Mega n=1 are excluded from every denominator but
still shown in the tables): 6 non-zero medians, 9 zero.

Depth is wildly uneven across gates (median psbulk_cells 27-358), so a
single threshold either guts the rare gates or admits 20-cell pseudobulks into
the headline tests. Two tiers instead:

    TIER A   psbulk_cells >= 50   headline comparisons, corrected tests
    TIER B   20 <= cells < 50     descriptive only, never pooled into a family

Rows with < 20 cells are dropped entirely.

NORMALISATION
-------------
Recomputed from the integer `counts` layer, exactly as in the malignant report,
and for the same reasons: the stored CPM layer was normalised over a larger gene
set (rows sum to 630k-860k, not 1e6) and the stored TPM layer applies a
transcript-length correction that is meaningless for 3'-end UMI data.

The new decision here is TMM. TMM assumes most genes are unchanged between the
samples being compared — flatly violated between a T cell and a plasma cell, so
a global TMM would absorb real lineage biology into the normalisation factors.
Therefore:

    CROSS-population   plain CPM (library share). The only defensible unit.
    WITHIN a population TMM-CPM, factors computed within that gate alone.

`tmm` below is that within-population TMM-CPM: every row is normalised against
the other rows of its own gate. It is NOT comparable across gates. Every panel
in the report states which of the two it uses.

Raw counts and `psbulk_props` (fraction of that gate's cells with a non-zero
count) are carried alongside, so a zero can be read as a zero rather than
inferred from a ratio.

COHORT
------
One row per patient PER POPULATION: first available biopsy (lowest
Biopsy.Sequence), ties broken by the deeper pseudobulk. Same rule as the
malignant report, so the two cohorts line up patient-for-patient. Repeat
biopsies are retained in `obs` for the longitudinal section.
"""
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
H5AD = REPO / 'data' / 'processed' / (
    'pseudobulk_PC_and_TME_gates_restricted_normalisations_v_20250306.h5ad')
CACHE = HERE / 'mars_fcrl2_pops_cache.npz'

POPCOL = 'Populations_with_pc_and_pb_wide'
MIN_CELLS_A = 50         # tier A: headline, corrected tests
MIN_CELLS_B = 20         # tier B: descriptive only
GENE_MIN_COUNT = 5       # gene filter: count >= 5 ...
GENE_MIN_SAMPLES = 10    # ... in >= 10 samples (across all gates)

TARGET = 'FCRL2'

# --- comparator panels (settled with user) -------------------------------
# Panel 1: the myeloma target set carried over from the malignant report, so
# the two documents can be read side by side. CD38 is the textbook on-target /
# off-tumour case and is the most informative comparator here.
MM_TARGETS = ['FCRL2', 'GPRC5D', 'CD38', 'TNFRSF17', 'FCRL5']
# Panel 2: FCRL2's actual competitor set as a B-lineage target.
B_TARGETS = ['FCRL2', 'MS4A1', 'CD19', 'FCRL1', 'FCRL3', 'FCRL5']
COMPARATORS = ['GPRC5D', 'CD38', 'TNFRSF17', 'FCRL5', 'MS4A1', 'CD19',
               'FCRL1', 'FCRL3']
# The whole FCRL receptor family, for the overview panel. All six clear the
# gene filter.
FCRL_FAMILY = ['FCRL1', 'FCRL2', 'FCRL3', 'FCRL4', 'FCRL5', 'FCRL6']
# Gates shown in the overview panels, in plot order.
OVERVIEW_POPS = ['Malignant', 'Normal_PC', 'B']

# --- gate-identity QC markers (settled with user) ------------------------
# Not comparators. These exist to show each gate contains the cell type it
# claims, before any FCRL2 value in it is believed. The "FCRL2 is absent from
# 9 of the 15 analysable gates" claim rests on these.
GATE_MARKERS = [
    ('PTPRC',  'pan-haematopoietic'),
    ('CD3E',   'T cell'),
    ('CD8A',   'T effector'),
    ('CCR7',   'T naive'),
    ('NKG7',   'NK'),
    ('MS4A1',  'B cell'),
    ('CD79A',  'B lineage'),
    ('SDC1',   'plasma cell'),
    ('MZB1',   'plasma cell'),
    ('TNFRSF17', 'plasma cell'),
    ('MKI67',  'proliferating'),
    ('LYZ',    'monocyte'),
    ('CD14',   'monocyte'),
    ('C1QA',   'macrophage'),
    ('IRF8',   'DC'),
    ('LILRA4', 'pDC'),
    ('TPSAB1', 'mast'),
    ('COL1A1', 'fibroblast'),
    ('PF4',    'megakaryocyte'),
    ('ELANE',  'myeloid progenitor'),
    ('HBB',    'erythroid'),
]

# --- population display ---------------------------------------------------
# Grouped by lineage so the landscape charts read as biology rather than as an
# alphabetical list. Order within a lineage is fixed, not data-derived, so the
# report is deterministic.
POP_LINEAGE = {
    'Malignant':   'Plasma cell',
    'Normal_PC':   'Plasma cell',
    'Normal_Pb':   'Plasma cell',
    'Interm':      'B lineage',
    'B':           'B lineage',
    'B_Pro':       'B lineage',
    'T_Naive':     'T / NK',
    'T_Effector':  'T / NK',
    'NK':          'T / NK',
    'Mo':          'Myeloid',
    'Mf':          'Myeloid',
    'Myeloid_Pro': 'Myeloid',
    'DC_IRF8':     'Myeloid',
    'pDC':         'Myeloid',
    'Mast':        'Myeloid',
    'Mega':        'Other',
    'Fibro':       'Other',
}
POP_ORDER = ['Malignant', 'Normal_PC', 'Normal_Pb', 'Interm', 'B', 'B_Pro',
             'T_Naive', 'T_Effector', 'NK', 'Mo', 'Mf', 'Myeloid_Pro',
             'DC_IRF8', 'pDC', 'Mast', 'Mega', 'Fibro']
POP_LABEL = {
    'Malignant': 'Malignant PC', 'Normal_PC': 'Normal PC',
    'Normal_Pb': 'Normal plasmablast', 'Interm': 'Intermediate',
    'B': 'B cell', 'B_Pro': 'B progenitor', 'T_Naive': 'T naive',
    'T_Effector': 'T effector', 'NK': 'NK', 'Mo': 'Monocyte',
    'Mf': 'Macrophage', 'Myeloid_Pro': 'Myeloid progenitor',
    'DC_IRF8': 'DC (IRF8)', 'pDC': 'pDC', 'Mast': 'Mast',
    'Mega': 'Megakaryocyte', 'Fibro': 'Fibroblast',
}
# Compact labels for the 15-band landscape chart, where a 60px band cannot hold
# a full gate name without colliding with its neighbour. Full names are used
# everywhere else, including every table and the heatmap headers.
POP_SHORT = {
    'Malignant': 'Malig PC', 'Normal_PC': 'Norm PC', 'Normal_Pb': 'Norm Pb',
    'Interm': 'Interm', 'B': 'B', 'B_Pro': 'B pro', 'T_Naive': 'T naive',
    'T_Effector': 'T eff', 'NK': 'NK', 'Mo': 'Mono', 'Mf': 'Macro',
    'Myeloid_Pro': 'My pro', 'DC_IRF8': 'DC', 'pDC': 'pDC', 'Mast': 'Mast',
    'Mega': 'Mega', 'Fibro': 'Fibro',
}

LINEAGE_ORDER = ['Plasma cell', 'B lineage', 'T / NK', 'Myeloid', 'Other']

# --- the specificity axis that matters -----------------------------------
# B-lineage expression is EXPECTED for a target of this class and is not the
# question: FCRL5, an established clinical-stage myeloma target, is expressed in
# normal B cells too. The off-tumour question is whether the gene leaks OUTSIDE
# the B lineage, into the rest of the microenvironment. Every "window" and
# "specificity" number in the report is therefore computed against TME_GATES,
# with the on-lineage comparison reported separately and labelled on-lineage.
ONLINEAGE_GATES = ['Malignant', 'Normal_PC', 'Normal_Pb', 'Interm', 'B', 'B_Pro']
TME_GATES = [p for p in POP_ORDER if p not in ONLINEAGE_GATES]

# The three gates with enough signal and enough n to carry within-population
# statistics. Everything else is landscape-only.
FOCUS_POPS = ['Malignant', 'Normal_PC', 'B']

STAGE_MAP = {0: 'MGUS', 1: 'SMM', 2: 'NDMM', 3: 'RRMM', 5: 'NDMM'}
DYS_MAP = {0: 'NDMM', 1: 'RRMM', 2: 'SMM', 3: 'MGUS', 4: 'NDAL', 5: 'RRAL',
           6: 'NDSPC', 7: 'MGRS', 10: 'NDMM'}
SEX_MAP = {0: 'Male', 1: 'Female'}


# ---------------------------------------------------------------- TMM
def tmm_factors(counts, logratio_trim=0.30, sum_trim=0.05, ref_idx=None):
    """edgeR calcNormFactors(method='TMM'), reimplemented.

    Ported verbatim from ../mars_fcrl2_target_analysis/mars_fcrl2_common.py so
    within-population numbers here are directly comparable to that report.

    counts : (n_samples, n_genes) non-negative array
    returns normalisation factors, geometric mean 1.
    """
    counts = np.asarray(counts, dtype=float)
    n = counts.shape[0]
    lib = counts.sum(1)
    if n < 3:
        return np.ones(n)

    if ref_idx is None:
        with np.errstate(invalid='ignore', divide='ignore'):
            f75 = np.array([np.quantile(counts[i][counts[i] > 0] / lib[i], 0.75)
                            if (counts[i] > 0).any() else np.nan
                            for i in range(n)])
        if not np.isfinite(f75).any():
            return np.ones(n)
        ref_idx = int(np.nanargmin(np.abs(f75 - np.nanmean(f75))))

    ref = counts[ref_idx]
    nref = lib[ref_idx]
    f = np.ones(n)
    for i in range(n):
        obs, nobs = counts[i], lib[i]
        keep = (obs > 0) & (ref > 0)
        if keep.sum() < 10:
            continue
        o, r = obs[keep], ref[keep]
        with np.errstate(invalid='ignore', divide='ignore'):
            M = np.log2((o / nobs) / (r / nref))
            A = 0.5 * np.log2((o / nobs) * (r / nref))
            w = (nobs - o) / (nobs * o) + (nref - r) / (nref * r)
        ok = np.isfinite(M) & np.isfinite(A) & np.isfinite(w)
        M, A, w = M[ok], A[ok], w[ok]
        if len(M) < 10:
            continue
        nn = len(M)
        loM, hiM = np.floor(nn * logratio_trim) + 1, nn - np.floor(nn * logratio_trim)
        loA, hiA = np.floor(nn * sum_trim) + 1, nn - np.floor(nn * sum_trim)
        rM, rA = M.argsort().argsort() + 1, A.argsort().argsort() + 1
        sel = (rM >= loM) & (rM <= hiM) & (rA >= loA) & (rA <= hiA)
        if sel.sum() == 0 or w[sel].sum() == 0:
            continue
        f[i] = 2 ** (np.sum(w[sel] * M[sel]) / np.sum(w[sel]))
    return f / np.exp(np.mean(np.log(f)))


def _num(s):
    return pd.to_numeric(s, errors='coerce')


def _yesno(s):
    """Normalise a Yes/No column to {'Yes','No',NaN}.

    The FISH columns in this object are stored as the STRINGS 'Yes'/'No'/'NA',
    not as 0/1. Coercing them numerically first (as the malignant report's
    helper does) nulls the entire column silently, which is how t(11;14) and
    del(17p) came back empty on the first run here. Handle both encodings.
    """
    t = s.astype(str).str.strip().str.lower()
    out = pd.Series(np.nan, index=s.index, dtype=object)
    out[t.isin(['yes', 'y', '1', '1.0', 'true'])] = 'Yes'
    out[t.isin(['no', 'n', '0', '0.0', 'false'])] = 'No'
    return out


# ---------------------------------------------------------------- obs
def build_obs(o):
    """Tidy per-row annotation. One row = one (sample, population) pseudobulk."""
    d = pd.DataFrame(index=o.index)
    d['pop'] = o[POPCOL].astype(str)
    d['lineage'] = d['pop'].map(POP_LINEAGE)
    d['sample'] = o['Sample.Code'].astype(str)
    d['patient'] = o['Hospital.Code'].astype(str)
    d['biopsy'] = _num(o['Biopsy.Sequence'])
    d['Method'] = o['Method'].astype(str)
    d['cells'] = _num(o['psbulk_cells'])
    d['lib_stored'] = _num(o['psbulk_counts'])

    d['HP_call'] = o['HP_call'].astype(str).replace(
        {'nan': np.nan, 'NA': np.nan}).map({'Yes': 'HP+', 'No': 'HP-'})
    d['chr1q'] = o['chr1_q_call'].astype(str).replace({'nan': np.nan, 'NA': np.nan})
    d['cnv_burden'] = _num(o['cnv_burden']) if 'cnv_burden' in o else np.nan

    st = _num(o['Disease Stage (MGUS=0, SMM=1, NDMM=2, RRMM=3, None=4, 5=Naïve_NDMM)'])
    d['stage'] = st.map(STAGE_MAP)
    dy = _num(o['Plasma cell dyscrasia at Bx time(0=NDMM, 1=RRMM, 2=SMM 3=MGUS,'
                '4=NDAL, 5=RRAL, 6=NDSPC, 7=MGRS, 8=None, 10=Naïve_NDMM)'])
    d['dyscrasia'] = dy.map(DYS_MAP)
    d['sex'] = _num(o['Gender (0=M, 1=F)']).map(SEX_MAP)
    d['age'] = _num(o['age at Bx'])
    d['prior_lines'] = _num(o['No. of Pre-Biopsy Treatment Regimens'])
    d['Cyto_Risk'] = o['Cyto_Risk'].astype(str).replace({'NA': np.nan, 'nan': np.nan})
    d['ISS'] = _num(o['ISS']).map({1: 'I', 2: 'II', 3: 'III'})
    d['t_11_14'] = _yesno(o['t(11:14)'])
    d['del_17p'] = _yesno(o['del(17p)'])
    d['time_from_dx'] = _num(o['Time from Diagnosis [Years]'])
    return d


# The pre-specified, BH-corrected family for the WITHIN-population group tests.
# Corrected separately inside each of FOCUS_POPS — a variable tested in B cells
# and the same variable tested in malignant cells are two questions about two
# different tissues, not one question tested twice.
#
# arch and prolif_high_0.1 are annotated only on Malignant rows and the user
# excluded archetype analysis from this report, so neither appears here.
FAMILY = [
    ('HP_call',      'cat', 'HP status',              'Molecular'),
    ('chr1q',        'cat', 'chr1q CNV call',         'Molecular'),
    ('t_11_14',      'cat', 't(11;14)',               'Molecular'),
    ('del_17p',      'cat', 'del(17p)',               'Molecular'),
    ('Cyto_Risk',    'cat', 'Cytogenetic risk',       'Molecular'),
    ('stage',        'cat', 'Disease stage',          'Clinical'),
    ('ISS',          'cat', 'ISS',                    'Clinical'),
    ('sex',          'cat', 'Sex',                    'Clinical'),
    ('age',          'num', 'Age at biopsy',          'Clinical'),
    ('prior_lines',  'num', 'Prior treatment lines',  'Clinical'),
    ('time_from_dx', 'num', 'Years from diagnosis',   'Clinical'),
    ('Method',       'cat', 'Platform',               'Technical'),
]

SOURCE = {
    'pop': 'Populations_with_pc_and_pb_wide', 'sample': 'Sample.Code',
    'patient': 'Hospital.Code', 'biopsy': 'Biopsy.Sequence',
    'cells': 'psbulk_cells', 'HP_call': 'HP_call', 'chr1q': 'chr1_q_call',
    'stage': 'Disease Stage (MGUS=0, SMM=1, NDMM=2, RRMM=3, ...)',
    'dyscrasia': 'Plasma cell dyscrasia at Bx time(...)',
    'sex': 'Gender (0=M, 1=F)', 'age': 'age at Bx',
    'prior_lines': 'No. of Pre-Biopsy Treatment Regimens',
    'Cyto_Risk': 'Cyto_Risk', 'ISS': 'ISS', 't_11_14': 't(11:14)',
    'del_17p': 'del(17p)', 'Method': 'Method',
    'time_from_dx': 'Time from Diagnosis [Years]',
}


# ---------------------------------------------------------------- load
def load(force=False):
    """Build (or reload) the analysis-ready cross-population cohort.

    Returns dict with
      obs    tidy annotation, one row per (sample, population), tier >= B
      cpm    library share x 1e6 over retained genes  -- CROSS-population unit
      tmm    TMM-CPM, factors computed WITHIN each population -- within only
      cnt    raw integer counts for the reported genes
      prop   psbulk_props: fraction of that gate's cells with a non-zero count
      base   index labels of the one-per-patient-per-population cohort
      qc     provenance for the methods panel
    """
    if CACHE.exists() and not force:
        z = np.load(CACHE, allow_pickle=True)
        obs = pd.DataFrame(z['obs'], index=z['idx'], columns=z['obscols'])
        for c in obs.columns:
            obs[c] = pd.to_numeric(obs[c], errors='ignore')
        genes = list(z['genes'])
        mk = lambda k: pd.DataFrame(z[k], index=z['idx'], columns=genes)
        return dict(obs=obs, cpm=mk('cpm'), tmm=mk('tmm'), cnt=mk('cnt'),
                    prop=mk('prop'), genes=genes, base=list(z['base']),
                    qc=dict(z['qc'].item()))

    import anndata as ad
    import scipy.sparse as sp

    a = ad.read_h5ad(H5AD)
    n_all = a.n_obs
    pops_all = a.obs[POPCOL].astype(str).values
    n_pops_seen = int(pd.Series(pops_all).nunique())

    cells_all = pd.to_numeric(a.obs['psbulk_cells'], errors='coerce').values
    keep = cells_all >= MIN_CELLS_B
    n_dropped = int((~keep).sum())
    A = a[keep].copy()

    C = A.layers['counts']
    C = C.toarray() if sp.issparse(C) else np.asarray(C)
    C = np.rint(C).astype(float)

    # Gene filter over ALL gates jointly, so every population shares one gene
    # universe and CPM means the same thing in each. A per-gate filter would
    # make library share incomparable between gates, which is the one thing
    # this report depends on.
    gkeep = ((C >= GENE_MIN_COUNT).sum(0) >= GENE_MIN_SAMPLES)
    n_genes_in = int(C.shape[1])
    genes = list(np.asarray(A.var_names)[gkeep])
    Cf = C[:, gkeep]
    mass_kept = float(Cf.sum() / C.sum())

    lib = Cf.sum(1)
    cpm = Cf / lib[:, None] * 1e6

    obs = build_obs(A.obs)
    obs['lib_filtered'] = lib
    obs['tier'] = np.where(obs['cells'].values >= MIN_CELLS_A, 'A', 'B')

    # TMM within each population separately -- see module docstring.
    tmm = np.zeros_like(cpm)
    nf = np.ones(len(obs))
    for p in pd.unique(obs['pop']):
        m = (obs['pop'] == p).values
        f = tmm_factors(Cf[m])
        nf[m] = f
        tmm[m] = Cf[m] / (lib[m] * f)[:, None] * 1e6
    obs['tmm_factor'] = nf

    P = A.layers['psbulk_props']
    P = P.toarray() if sp.issparse(P) else np.asarray(P)
    prop = P[:, gkeep]

    idx = list(A.obs_names)

    # one row per patient per population: first available biopsy, ties to depth
    ordr = obs.assign(_i=range(len(obs))).sort_values(
        ['pop', 'patient', 'biopsy', 'lib_filtered'],
        ascending=[True, True, True, False])
    base = list(ordr.groupby(['pop', 'patient'], sort=False).head(1).index)

    tier_tab = obs.groupby(['pop', 'tier']).size().unstack(fill_value=0)
    qc = dict(
        n_obs_all=int(n_all), n_populations=n_pops_seen,
        min_cells_A=MIN_CELLS_A, min_cells_B=MIN_CELLS_B,
        n_dropped_below_B=n_dropped,
        n_rows=int(len(idx)),
        n_tier_A=int((obs['tier'] == 'A').sum()),
        n_tier_B=int((obs['tier'] == 'B').sum()),
        n_patients=int(obs['patient'].nunique()),
        n_samples=int(obs['sample'].nunique()),
        n_base=int(len(base)),
        n_genes_in=n_genes_in, n_genes_kept=int(len(genes)),
        gene_filter=f'count >= {GENE_MIN_COUNT} in >= {GENE_MIN_SAMPLES} rows, '
                    f'applied jointly across all gates',
        counts_mass_retained=mass_kept,
        target_in_matrix=bool(TARGET in genes),
        unit_cross='CPM (library share x 1e6) -- cross-population',
        unit_within='TMM-CPM, factors computed within each population',
        note_tmm=('TMM assumes most genes are unchanged between the samples '
                  'compared; that is false between cell types, so TMM factors '
                  'are computed within each gate and TMM-CPM values are never '
                  'compared across gates.'),
        note_tpm=('MARS-seq and SPID are 3\'-end UMI protocols. The stored TPM '
                  'layer applies a transcript-length correction that does not '
                  'apply to tag counts; TPM is not used anywhere in this '
                  'report.'),
        note_stored_cpm=('The stored CPM layer was normalised over a larger '
                         'gene set and its rows sum to 630k-860k, not 1e6; '
                         'CPM here is recomputed from counts over the retained '
                         'genes.'),
        tier_table={p: {t: int(tier_tab.loc[p, t]) for t in tier_tab.columns}
                    for p in tier_tab.index},
    )

    keep_g = [g for g in dict.fromkeys(
        [TARGET] + MM_TARGETS + B_TARGETS + [m for m, _ in GATE_MARKERS])
        if g in genes]
    qc['markers_missing'] = [g for g in dict.fromkeys(
        [TARGET] + MM_TARGETS + B_TARGETS + [m for m, _ in GATE_MARKERS])
        if g not in genes]

    gi = {g: i for i, g in enumerate(genes)}
    sel = [gi[g] for g in keep_g]

    np.savez_compressed(
        CACHE, obs=obs.astype(object).values, obscols=np.array(obs.columns),
        idx=np.array(idx, dtype=object), genes=np.array(genes, dtype=object),
        cpm=cpm.astype(np.float32), tmm=tmm.astype(np.float32),
        cnt=Cf.astype(np.float32), prop=prop.astype(np.float32),
        base=np.array(base, dtype=object), qc=np.array(qc, dtype=object))
    _ = sel  # kept genes are all retained in the cache; sel is informational

    mk = lambda M: pd.DataFrame(M, index=idx, columns=genes)
    return dict(obs=obs, cpm=mk(cpm), tmm=mk(tmm), cnt=mk(Cf), prop=mk(prop),
                genes=genes, base=base, qc=qc)


if __name__ == '__main__':
    D = load(force=True)
    for k, v in D['qc'].items():
        if k != 'tier_table':
            print(f'{k:26s} {v}')
    print()
    o, c = D['obs'], D['cpm'][TARGET]
    b = o.loc[D['base']]
    t = b[b['tier'] == 'A']
    print(f'{TARGET} median CPM by gate (tier A, one row per patient):')
    for p in POP_ORDER:
        m = t.index[t['pop'] == p]
        if len(m) == 0:
            print(f'  {p:14s} n=0')
            continue
        print(f'  {p:14s} n={len(m):4d}  median {c.loc[m].median():8.1f}  '
              f'detected {(D["cnt"].loc[m, TARGET] > 0).mean() * 100:5.1f}%')
