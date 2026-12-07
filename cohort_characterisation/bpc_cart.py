# -*- coding: utf-8 -*-
"""CAR-T cohort extract for the baseline report -> bpc_cart_patients.json.

Source: cart_mm_project `adata_cart_spid_umap.h5ad` (.obs only, no expression).
Run with cart_env - that repo's canonical env (it forbids cell2cell_env).

The patient table is cart_mm_project's own `clinical_eda.build_patient_table()`,
imported rather than re-implemented, so its interim clinical-query handling
applies unchanged (Q1 cart_p10 out of continuous PFS; Q2 cart_p78 6M/9M/12M
unknown; Q3 cart_p80/p82 12M unknown). Outcome = xlsx 160424, PFS/OS in days
from infusion.

Cohort: healthy donors out; malignant cells = `Populations == 'Malignant'`
(annotation, not gating); keep patients with >= MIN_CELLS malignant cells.

No calendar dates are written (that repo's privacy rule): the infusion date
column is dropped; only relative day counts leave this script.
"""
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')
HERE = Path(__file__).resolve().parent
CART_REPO = Path('/home/projects/amit/annaku/repos/cart_mm_project')
sys.path.insert(0, str(CART_REPO / 'src'))
import clinical_eda as CE  # noqa: E402

from bpc_config import CART_JSON as OUT  # noqa: E402
MIN_CELLS = 50
DROP = ['Infusion date']


def jv(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return None if not math.isfinite(float(x)) else float(x)
    if x is None or (isinstance(x, float) and math.isnan(x)) or x is pd.NaT:
        return None
    return str(x) if not isinstance(x, (int, bool, str)) else x


def main():
    obs = CE.load_obs()
    t = CE.build_patient_table(obs)
    mal = (obs['Populations'].astype(str) == 'Malignant')
    t['malignant_cells'] = (obs[mal].groupby(CE.PATIENT, observed=True).size()
                            .reindex(t.index).fillna(0).astype(int))
    disease = t['Disease']
    n_all = int(len(t))
    t = t[disease != 'Healthy']
    n_nonhealthy = int(len(t))
    keep = t['malignant_cells'] >= MIN_CELLS
    sel = t[keep].drop(columns=[c for c in DROP if c in t.columns])
    # raw obs columns the patient table does not carry
    p = obs.groupby(CE.PATIENT, observed=True).first()
    p.index = p.index.astype(str)
    extra = {
        'dyscrasia_code': 'Plasma cell dyscrasia at Bx time(0=NDMM, 1=RRMM, 2=SMM 3=MGUS,4=NDAL, 5=RRAL, 6=NDSPC, 7=MGRS, 8=None, 10=Naïve_NDMM)',
        'cell_dose': 'Cell dose',
        'last_line_text': 'Pre-Biopsy - Last line',
        'all_lines_text': 'Pre-Biopsy - All lines',
    }
    for k, c in extra.items():
        if c in p.columns:
            sel[k] = p[c].reindex(sel.index)
    rows = []
    for pid, r in sel.iterrows():
        d = {'patient': pid}
        d.update({k: jv(v) for k, v in r.items()})
        rows.append(d)
    meta = dict(source=str(CE.H5AD), n_patients_object=n_all, n_non_healthy=n_nonhealthy,
                n_malignant_ge_min=int(keep.sum()), min_cells=MIN_CELLS,
                n_dropped_low_cells=int((~keep).sum()),
                dropped=[dict(patient=i, disease=str(t.at[i, 'Disease']),
                              malignant_cells=int(t.at[i, 'malignant_cells']))
                         for i in t.index[~keep]],
                handling='cart_mm_project clinical_eda.build_patient_table: healthy '
                         'donors out; cart_p10 out of continuous PFS; cart_p78 '
                         '6M/9M/12M unknown; cart_p80/p82 12M unknown',
                outcome_source='CART MM responder vs non responder 160424.xlsx '
                               '(cut-off 2024-04-09); PFS/OS days from infusion',
                drugs=CE.DRUGS, drug_class=CE.DRUG_CLASS, br_order=CE.BR_ORDER,
                cyto=CE.CYTO)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(dict(meta=meta, patients=rows), indent=1, sort_keys=True))
    print(json.dumps({k: v for k, v in meta.items() if k not in ('dropped',)}, indent=1))
    print('kept', len(rows), 'disease', sel['Disease'].value_counts().to_dict())


if __name__ == '__main__':
    main()
