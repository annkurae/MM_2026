# -*- coding: utf-8 -*-
"""Build the FCRL2 cross-population EDA report.

EDA-with-interpretation edition: every card still carries cohort / unit / test /
statistic, and in addition each section opens with a lead paragraph saying what
the panel shows and closes, where warranted, with a reading. The final section
states what the data does and does not support.

Styling is ported from ../mars_fcrl2_target_analysis/ so this and the malignant
report read as one pair.
"""
import json
from pathlib import Path

import numpy as np

import mars_fcrl2_pops_svg as V
from mars_fcrl2_pops_svg import (esc, fm, pv, peq, tbl, details, legend,
                                 boxstrip, barh, scatter, heatmap, dumbbell,
                                 panelstrip, PANEL_COL)

HERE = Path(__file__).resolve().parent
R = json.load(open(HERE / 'mars_fcrl2_pops_results.json'))
OUT = HERE / 'mars_fcrl2_pops_report.html'

T = R['meta']['target']
QC = R['qc']
M = R['meta']
L = M['pop_label']
LIN = M['pop_lineage']
LS = M['pop_short']
POPS = M['populations']
FOCUS = M['focus_pops']
COH = R['cohort']

U = 'CPM'
LU = f'log1p({U})'
UW = 'TMM-CPM'

SEC = []


def cap(**kw):
    order = ['cohort', 'unit', 'test', 'statistic', 'correction', 'note']
    return ' &nbsp;·&nbsp; '.join(f'<b>{k.capitalize()}:</b> {kw[k]}'
                                 for k in order if kw.get(k))


def card(title, body, caption, tight=False):
    return (f'<div class="card{" tight" if tight else ""}"><h4>{esc(title)}</h4>'
            f'<p class="cap">{caption}</p>{body}</div>')


def section(eyebrow, heading, cards, lead=None):
    SEC.append((eyebrow, heading, cards, lead))


def note(txt):
    return f'<div class="note">{txt}</div>'


def hero(txt):
    return f'<div class="hero">{txt}</div>'


def g(x, d=1):
    """Format a possibly-None number."""
    return '—' if x is None else fm(x, d)


def pct(x, d=1):
    return '—' if x is None else fm(100 * x, d) + '%'


def bs(points, order, **kw):
    n = max(len([k for k in order if points.get(k)]), 1)
    kw.setdefault('W', int(min(max(88 + n * 78, 250), 980)))
    kw.setdefault('H', 300 if n <= 6 else 330)
    return boxstrip(points, order, **kw)


# indexes into the results
LAND = {(r['pop'], r['tier']): r for r in R['landscape']['rows']}
BENCH = {r['gene']: r for r in R['benchmark']['rows']}
PANEL = R['benchmark']['genes']
XP = {r['pop']: r for r in R['cross_pop_tests']['rows']}
POW = {(r['pop'], r['scenario']): r for r in R['depth']['power']}
DEPC = {r['pop']: r for r in R['depth']['corr']}
WIN = {r['gene']: r for r in R['window']['rows']}
TME_GATES = R['window']['tme_gates']
ONL_GATES = R['window']['onlineage_gates']

# gates ranked by tier-A median, for the ordered charts
RANK = sorted([p for p in POPS if LAND.get((p, 'A'), {}).get('n', 0) >= 3],
              key=lambda p: (-(LAND[(p, 'A')]['cpm']['median'] or 0), p))
# The single analysable gate set, defined in the analysis. Every cross-gate
# count on the page uses it, so "of N gates" means one thing throughout.
PLOT = M['analysable_gates']
EXCLUDED = R['benchmark']['excluded_gates']
NPAT = COH['n_patients']

MED = {p: (LAND[(p, 'A')]['cpm']['median'] if (p, 'A') in LAND
           and LAND[(p, 'A')]['n'] else None) for p in POPS}
BMED = MED.get('B')
MMED = MED.get('Malignant')
NPCMED = MED.get('Normal_PC')
N_NONZERO = sum(1 for p in PLOT if (MED.get(p) or 0) > 0)
N_ZERO = len(PLOT) - N_NONZERO


# ===================================================== 1 · summary
_kw = R['cross_pop_tests']
_fcrl2_spec = BENCH[T]['specificity_index']
_cd38_spec = BENCH['CD38']['specificity_index']
_pair_mb = next(r for r in R['paired']['rows']
                if r['gene'] == T and r['a'] == 'Malignant' and r['b'] == 'B')
_pair_mn = next(r for r in R['paired']['rows']
                if r['gene'] == T and r['a'] == 'Malignant' and r['b'] == 'Normal_PC')

summary = hero(f'''
<p class="lead"><b>{T} is absent from the entire non-B-lineage microenvironment,
with a {g(WIN[T]['tme_log2fc'], 1)} log&#8322; margin — the second-widest in the
panel, behind only GPRC5D.</b></p>
<p>Across {len(PLOT)} bone-marrow gates in {NPAT} patients, {T} has a non-zero
median in {N_NONZERO} — all B-lineage or plasma-cell — and a median of exactly
zero in <b>all {WIN[T]['n_tme_gates']} non-B-lineage gates</b>: every T, NK,
monocyte, macrophage, myeloid-progenitor, pDC, mast and fibroblast gate. Only
GPRC5D matches that. FCRL5 leaks into pDC
({g(WIN['FCRL5']['max_tme_median'])} {U}), TNFRSF17 into
{WIN['TNFRSF17']['n_tme_gates_nonzero']} TME gates, and <b>CD38 into all
{WIN['CD38']['n_tme_gates']}</b> — CD38's margin against the nearest TME gate is
{g(WIN['CD38']['tme_log2fc'], 2)} log&#8322; against {g(WIN[T]['tme_log2fc'], 2)}
for {T}.</p>
<p><b>Within the B lineage {T} is broadly expressed</b>, peaking in normal B
cells ({g(BMED)} {U}) above malignant plasma cells ({g(MMED)}) and normal plasma
cells ({g(NPCMED)}). That is on-lineage and expected for this target class —
FCRL5, already in clinical development, does the same thing
({g(WIN['FCRL5']['onlineage_log2fc'], 2)} log&#8322; against normal plasma
cells). The difference is <i>which</i> normal compartment carries the load:
FCRL5 peaks in plasma cells, {T} in mature B cells.</p>
<p>The TME zeros are not a depth artefact. If the T-naive gate expressed {T} at
the B-cell level, {g(POW[('T_Naive', 'B-cell level')]['exp_n_detected'], 0)} of
{POW[('T_Naive', 'B-cell level')]['n']} samples would carry a non-zero count;
the observed number is {POW[('T_Naive', 'B-cell level')]['obs_n_detected']}.</p>''')

section('01 · Summary', 'What this report found', [summary], lead=f'''
This is an exploratory analysis of <b>{T}</b> in pseudobulk profiles of
{len(PLOT)} sorted bone-marrow populations from the MARS-seq / SPID cohort. Its
companion, the malignant-gate report, asked how {T} varies <i>between patients</i>.
This one asks where in the marrow {T} is expressed <i>at all</i>.
<b>The specificity axis throughout is against the non-B-lineage
microenvironment</b> — the {len(TME_GATES)} T, NK, myeloid, dendritic, mast and
fibroblast gates. Expression across the B lineage is on-lineage and expected for
a target of this class, so it is reported separately and never folded into a
margin.''')


# ===================================================== 1b · overview panels
OV = R['overview']
OVP = OV['pops']


def ov_card(key, title, note_extra=''):
    rows = OV['panels'][key]
    gl = [e['gene'] for e in rows]
    pts = {(e['gene'], p): e['by_pop'][p]['log1p_points']
           for e in rows for p in OVP if p in e['by_pop']}
    tab = tbl(['Gene', 'Gate', 'n', f'Median {U}', 'IQR', '% detected'],
              [[f'<b>{esc(e["gene"])}</b>' if p == OVP[0] else '',
                esc(L[p]), f"{e['by_pop'][p]['n']:,}",
                g(e['by_pop'][p]['median']),
                f"{g(e['by_pop'][p]['q1'])}\u2013{g(e['by_pop'][p]['q3'])}",
                pct(e['by_pop'][p]['det'], 0)]
               for e in rows for p in OVP if p in e['by_pop']])
    return card(
        title,
        panelstrip(gl, OVP, pts, labels=L, unit=U, W=760)
        + legend([(L[p], PANEL_COL[p]) for p in OVP])
        + details('Table view', tab),
        cap(cohort=f'tier A, one row per patient per gate \u2014 malignant '
                   f'n={LAND[("Malignant", "A")]["n"]}, normal PC '
                   f'n={LAND[("Normal_PC", "A")]["n"]}, B '
                   f'n={LAND[("B", "A")]["n"]}',
            unit=f'log1p({U})', test='none \u2014 descriptive',
            note='Every patient is one dot, laid out as a beeswarm so no point '
                 'is hidden; the box is unfilled for the same reason. Box = IQR '
                 'with median rule, whiskers 5\u201395th percentile. Genes '
                 'ordered by malignant median. ' + note_extra))


_flat = [e for e in OV['panels']['fcrl_family'] if e.get('flat_in_panel')]
_FCRLNOTE = (
    '<b>Two family members are flat here, for different reasons.</b> '
    + '; '.join(
        (f"<b>{e['gene']}</b> peaks in {L.get(e['top_gate_overall'], '?')} at "
         f"{g(e['top_gate_median'])} {U} \u2014 it is not a B-lineage receptor, "
         f"so a zero row in these three gates is its correct value, not a "
         f"missing one")
        if (e.get('top_gate_median') or 0) > 0 else
        (f"<b>{e['gene']}</b> has a median of zero in every one of the "
         f"{len(PLOT)} analysable gates \u2014 it is not expressed anywhere in "
         f"this cohort")
        for e in _flat)
    + '.') if _flat else ''

_UNITNOTE = (
    f'<b>Unit note.</b> These panels are <code>log1p({U})</code>, the '
    f'cross-gate unit used throughout this report, not log TMM. TMM assumes '
    f'most genes are unchanged between the samples compared \u2014 false '
    f'between a B cell and a plasma cell \u2014 so cross-gate TMM would fold '
    f'lineage biology into the normalisation factors. The gate ordering and the '
    f'sign of every gene\u2019s malignant-vs-normal-PC difference are '
    f'unaffected by the choice; only the absolute scale moves.')

_OVLEAD = (
    f'Where each target sits across the three compartments that carry {T}: '
    f'malignant plasma cells, normal plasma cells and normal B cells. The '
    f'remaining {len(TME_GATES)} microenvironment gates are covered from '
    f'section 05 onward \u2014 for most of these genes they are flat at zero, '
    f'which is the point.')

section('02 \u00b7 Overview', 'The panel at a glance',
        [ov_card('targets',
                 'Myeloma target panel across the three plasma-cell / B gates'),
         ov_card('fcrl_family', 'The FCRL receptor family (FCRL1\u20136)',
                 'All six family members clear the gene filter.'),
         note(_FCRLNOTE),
         note(_UNITNOTE)],
        lead=_OVLEAD)


# ===================================================== 2 · cohort
coh_rows = []
for c in COH['rows']:
    p = c['pop']
    coh_rows.append([
        f'<b>{esc(c["label"])}</b>', esc(c['lineage']),
        f'{c["n_rows_all"]:,}', f'{c["n_patients_all"]:,}',
        f'{c["n_base_A"]:,}', f'{c["n_base_B"]:,}',
        g(c['cells']['median'], 0),
        f"{g(c['cells']['q1'], 0)}–{g(c['cells']['q3'], 0)}",
        f"{g(c['lib']['median'] / 1000, 0)}k"])

cohort_card = card(
    'Gates, depth and the two tiers',
    tbl(['Gate', 'Lineage', 'Rows (all biopsies)', 'Patients',
         'Tier A (&ge;50 cells)', 'Tier B (20–49)', 'Median cells',
         'IQR cells', 'Median library'], coh_rows),
    cap(cohort=f'{NPAT} patients, {COH["n_base_A"]:,} tier-A and '
               f'{COH["n_base_B"]:,} tier-B patient-level rows',
        unit='pseudobulk cells and filtered counts',
        note='One row per patient per gate: first available biopsy, ties broken '
             'by the deeper pseudobulk.'))

meth_card = card(
    'Units — and why there are two of them',
    f'''<p>{esc(QC['note_tmm'])}</p>
<p><b>Cross-gate panels use plain {U}</b> (library share &times; 10&#8310;).
<b>Within-gate panels use {UW}</b>, with TMM factors computed inside that gate
alone; those values are comparable between patients but never between gates.
Every card below names which it uses.</p>
<p>{esc(QC['note_tpm'])} {esc(QC['note_stored_cpm'])}</p>
<p>Gene filter: {esc(QC['gene_filter'])} — {QC['n_genes_kept']:,} of
{QC['n_genes_in']:,} genes retained, holding {pct(QC['counts_mass_retained'], 2)}
of all counts. The filter is applied jointly across gates so library share means
the same thing in each.</p>''',
    cap(unit=f'{U} cross-gate; {UW} within-gate',
        note='Recomputed from the integer counts layer. The stored CPM, TMM and '
             'TPM layers are not used.'))

section('03 · Cohort', 'Cohort, depth and normalisation',
        [cohort_card, meth_card,
         note(f'''<b>Depth is not comparable across gates</b> — median pseudobulk
size runs from {g(min(c['cells']['median'] for c in COH['rows']), 0)} to
{g(max(c['cells']['median'] for c in COH['rows']), 0)} cells. Rather than impose
one threshold that would delete the rare gates, tier A (&ge;50 cells) carries
every corrected test and tier B (20–49 cells) appears only as descriptive
context. Tier B never enters a multiple-testing family. Section 06 tests
directly whether the cut changes the reading.''')],
        lead=f'''All {QC['n_populations']} gates in
<code>{esc(M['source_cols']['pop'])}</code> are carried, including the ones where
{T} is absent — the absence is the evidence, so dropping those gates would delete
it. {QC['n_rows']:,} pseudobulk rows survive the 20-cell floor
({QC['n_dropped_below_B']} dropped).</p>
<p><b>Cross-gate counts elsewhere in this report are over
{len(PLOT)} gates, not {QC['n_populations']}.</b>
{', '.join(f'{L[p]} (n={n})' for p, n in EXCLUDED.items())} have too few
tier-A patients to support a claim in either direction, so they are excluded
from every denominator while still appearing in the tables below.''')


# ===================================================== 3 · gate QC
GQ = R['gate_qc']
qc_pops = [p for p in POPS if LAND.get((p, 'A'), {}).get('n', 0) >= 2]
hm_vals = {}
for mrow in GQ['markers']:
    for p in qc_pops:
        v = mrow['by_pop'].get(p)
        hm_vals[(mrow['gene'], p)] = v['median'] if v else None

gateqc_card = card(
    'Lineage markers confirm each gate',
    heatmap([m['gene'] for m in GQ['markers']], qc_pops, hm_vals,
            collab=L, unit=f'median {U}', scale='row',
            rowlab={m['gene']: f"{m['gene']}" for m in GQ['markers']},
            cellw=52, cellh=24, left=88, top=112),
    cap(cohort='tier A, one row per patient per gate', unit=f'median {U}',
        note='Shaded within each row, so each marker is compared across gates '
             'rather than against other markers. Every cell prints its value.'),
    )

argmax_rows = [[f'<b>{esc(m["gene"])}</b>', esc(m['role']),
                esc(L.get(m['argmax'], '—')),
                g(m['by_pop'].get(m['argmax'], {}).get('median'))]
               for m in GQ['markers']]

section('04 · Gate QC', 'Do the gates contain what they claim?',
        [gateqc_card,
         card('Highest-expressing gate per marker',
              tbl(['Marker', 'Expected in', 'Highest gate observed',
                   f'Median {U}'], argmax_rows),
              cap(cohort='tier A', unit=f'median {U}',
                  note='A marker peaking in its expected gate is the check; a '
                       'marker peaking elsewhere would invalidate any '
                       'conclusion drawn about that gate.'))],
        lead=f'''Before believing that {T} is absent from {N_ZERO} of the
{len(PLOT)} analysable gates, the gates have to be what they say they are. Each canonical marker below should peak in
its own compartment.
{'' if not GQ['missing'] else '<b>Not testable:</b> ' + ', '.join(f'<code>{esc(x)}</code>' for x in GQ['missing']) + ' did not survive the gene filter.'}''')


# ===================================================== 4 · landscape
pts_A = {p: LAND[(p, 'A')]['log1p_points'] for p in PLOT}
land_card = card(
    f'{T} across the marrow, gates ordered by median',
    bs(pts_A, RANK, labels=LS, unit=U, highlight=['B'],
       ylab=LU, W=980, H=360),
    cap(cohort=f'tier A, {sum(LAND[(p, "A")]["n"] for p in PLOT):,} '
               f'patient-level rows across {len(PLOT)} gates',
        unit=LU, test='Mann-Whitney between neighbouring gates',
        note='Gate names are abbreviated to fit; the table below gives them in '
             'full. Every patient is plotted behind its box.',
        statistic=f"Kruskal-Wallis across {_kw['kruskal_k']} gates "
                  f"{peq(_kw['kruskal_p'])}",
        correction='brackets unadjusted; the vs-B tests below are BH-corrected'))

land_rows = []
for p in RANK:
    d = LAND[(p, 'A')]
    x = XP.get(p, {})
    land_rows.append([
        f'<b>{esc(L[p])}</b>', esc(LIN[p]), f"{d['n']:,}",
        g(d['cpm']['median']),
        f"{g(d['cpm']['q1'])}–{g(d['cpm']['q3'])}",
        pct(d['det_samples'], 0), g(d['prop']['median'], 2),
        g(d['counts']['median'], 0),
        g(x.get('log2fc'), 2) if x.get('log2fc') is not None else '—',
        pv(x['q']) if x.get('q') is not None else '—'])

land_tbl_card = card(
    'Every gate, with the test against the B-cell gate',
    tbl(['Gate', 'Lineage', 'n', f'Median {U}', 'IQR', '% patients detected',
         '% of cells positive', 'Median raw counts', 'log&#8322;FC vs B', 'q'],
        land_rows),
    cap(cohort='tier A, one row per patient per gate', unit=U,
        test='Mann-Whitney vs the B-cell gate',
        statistic=f"{_kw['n_tests']} tests", correction='BH (family F1)',
        note=esc(_kw['note'])))

# tier B, descriptive
tb_pops = [p for p in POPS if LAND.get((p, 'B'), {}).get('n', 0) >= 3]
tierb_rows = [[f'<b>{esc(L[p])}</b>', f"{LAND[(p, 'B')]['n']:,}",
               g(LAND[(p, 'B')]['cpm']['median']),
               pct(LAND[(p, 'B')]['det_samples'], 0),
               g(LAND[(p, 'B')]['cells']['median'], 0)] for p in tb_pops]

section('05 · Landscape', f'Where {T} is expressed',
        [land_card, land_tbl_card,
         card('Tier B (20–49 cell) gates, descriptive only',
              tbl(['Gate', 'n', f'Median {U}', '% detected', 'Median cells'],
                  tierb_rows),
              cap(cohort='tier B patient-level rows', unit=U, test='none',
                  note='Shown so the shallow gates are visible. These rows enter '
                       'no corrected family and no headline number.')),
         hero(f'''<p class="lead"><b>Reading.</b> The ordering is
B cell ({g(BMED)}) &gt; malignant PC ({g(MMED)}) &gt; normal PC ({g(NPCMED)}) &gt;
intermediate &gt; normal plasmablast &gt; B progenitor, then a cliff to zero. The
gradient tracks B-lineage identity and falls as cells differentiate towards
plasma cells — malignant plasma cells sit above their normal counterpart but
well below mature B cells.</p>
<p><b>{N_ZERO} gates have a median of zero — every one of the
{len(TME_GATES)} non-B-lineage gates</b>, with detection in
{pct(min(LAND[(p, 'A')]['det_samples'] for p in PLOT if (MED.get(p) or 0) == 0), 0)}–{pct(max(LAND[(p, 'A')]['det_samples'] for p in PLOT if (MED.get(p) or 0) == 0), 0)}
of patients. That residual detection is a handful of counts per sample and is
consistent with ambient RNA in a marrow containing B and plasma cells, rather
than with expression; section 06 quantifies it.</p>''')],
        lead=f'''The cross-gate unit is plain {U}. Individual patients sit behind
each box. The Kruskal-Wallis omnibus across gates is
{peq(_kw['kruskal_p'])}, which is unsurprising given the effect size — the
informative content is the ordering and the size of the gaps, not the p-value.''')


# ===================================================== 5 · depth
pow_rows = []
for p in RANK:
    w = POW.get((p, 'B-cell level'))
    if not w:
        continue
    pow_rows.append([
        f'<b>{esc(L[p])}</b>', f"{w['n']:,}", f"{g(w['med_lib'] / 1000, 0)}k",
        g(w['exp_counts_median'], 1), g(w['exp_n_detected'], 0),
        f"<b>{w['obs_n_detected']}</b>", g(w['obs_med_counts'], 0)])

depth_card = card(
    f'Counterfactual: what if every gate expressed {T} at the B-cell level?',
    tbl(['Gate', 'n', 'Median library', 'Expected counts / sample',
         'Expected n detected', 'Observed n detected', 'Observed median counts'],
        pow_rows),
    cap(cohort='tier A', unit=f'counts, and {U} for the assumed level',
        test=f'Poisson expectation at {g(R["depth"]["b_median_cpm"])} {U}',
        statistic='expected vs observed detection',
        note=esc(R['depth']['note'])))

dep_items = [(L[d['pop']], d['rho_cells_cpm'],
              f"{L[d['pop']]}: Spearman rho = {g(d['rho_cells_cpm'], 3)}, "
              f"{peq(d['p_cells_cpm'])}, n = {d['n']}", None)
             for d in sorted(R['depth']['corr'],
                             key=lambda d: -(d['rho_cells_cpm'] or 0))]
dep_card = card(
    f'Within each gate, does {T} track pseudobulk size?',
    barh(dep_items, 'Spearman rho — pseudobulk cells vs '
                    f'{T} {U}', diverging=True, W=660, lmargin=190),
    cap(cohort='tier A, within each gate', unit=U,
        test='Spearman', correction='none — post-hoc diagnostic',
        note='A strong positive rho would mean the gate\'s expression estimate '
             'is being driven by how many cells it contains.'))

tc = R['tier_compare']['rows']
tier_rows = [[f'<b>{esc(L[r["pop"]])}</b>', f"{r['nA']:,}", f"{r['nB']:,}",
              g(r['medA']), g(r['medB']), pct(r['detA'], 0), pct(r['detB'], 0),
              pv(r['p'])] for r in sorted(tc, key=lambda r: -(r['medA'] or 0))]

section('06 · Are the zeros real?', 'Detection, depth and the tier cut',
        [depth_card, dep_card,
         card('Tier A versus tier B, gate by gate',
              tbl(['Gate', 'n tier A', 'n tier B', f'Median {U} A',
                   f'Median {U} B', '% detected A', '% detected B', 'p'],
                  tier_rows),
              cap(cohort='tier A vs tier B, same gates', unit=U,
                  test='Mann-Whitney', correction='none — post-hoc',
                  note=esc(R['tier_compare']['note']))),
         hero(f'''<p class="lead"><b>Reading.</b> The zeros are real. In the
T-naive gate, a B-cell-level {T} would put a non-zero count in
{g(POW[('T_Naive', 'B-cell level')]['exp_n_detected'], 0)} of
{POW[('T_Naive', 'B-cell level')]['n']} patients; the observed count is
{POW[('T_Naive', 'B-cell level')]['obs_n_detected']}. The same holds in monocytes
({g(POW[('Mo', 'B-cell level')]['exp_n_detected'], 0)} expected vs
{POW[('Mo', 'B-cell level')]['obs_n_detected']} observed) — and monocytes are the
<i>deepest</i> gate in the cohort, so this cannot be a sensitivity problem.</p>
<p>The residual 12–19% detection in T, NK and myeloid gates is 1–2 counts on
libraries of 10&#8309;, the scale expected from ambient RNA in a marrow where
B and plasma cells are present.</p>''')],
        lead=f'''A median of zero can mean "not expressed" or "gate too shallow to
see it". These panels separate the two. The strongest evidence is a
counterfactual: given each gate's own library size, how many samples <i>would</i>
show a non-zero count if {T} were expressed there at the level seen in B cells?''')


# ===================================================== 6 · benchmark
def bench_hm(genes, title, cid):
    vals = {}
    for gn in genes:
        for p in PLOT:
            v = BENCH[gn]['by_pop'].get(p)
            vals[(gn, p)] = v['median'] if v else None
    return card(
        title,
        heatmap(genes, RANK, vals, collab=L, unit=f'median {U}', scale='row',
                cellw=56, cellh=27, left=86, top=112),
        cap(cohort='tier A, one row per patient per gate', unit=f'median {U}',
            note='Shaded within each row: each gene compared across gates. '
                 'Absolute levels differ by orders of magnitude between genes, '
                 'so a shared scale would flatten the low-abundance rows.'))


spec_items = []
for gn in sorted(PANEL, key=lambda x: -(BENCH[x]['specificity_index'] or 0)):
    b = BENCH[gn]
    spec_items.append((
        gn, b['specificity_index'],
        f"{gn}: specificity index {g(b['specificity_index'], 2)} — "
        f"peaks in {L.get(b['argmax_gate'], '?')}; non-zero median in "
        f"{b['n_gates_nonzero_median']} of {len(PLOT)} gates",
        'var(--s2)' if gn == T else 'var(--s1)'))

breadth_items = []
for gn in sorted(PANEL, key=lambda x: BENCH[x]['n_gates_nonzero_median']):
    b = BENCH[gn]
    breadth_items.append((
        gn, b['n_gates_nonzero_median'],
        f"{gn}: non-zero median in {b['n_gates_nonzero_median']} of "
        f"{len(PLOT)} gates; detected in &gt;50% of patients in "
        f"{b['n_gates_det_over_50pct']} gates",
        'var(--s2)' if gn == T else 'var(--s1)'))

section('07 · Benchmark', f'{T} against the comparator targets',
        [bench_hm(M['mm_targets'], 'Myeloma target panel across the marrow', 'mm'),
         bench_hm([x for x in M['b_targets'] if x not in M['mm_targets'] or x == T],
                  'B-lineage target panel across the marrow', 'b'),
         f'<div class="grid2">'
         + card('Breadth: gates with a non-zero median',
                barh(breadth_items, f'number of gates (of {len(PLOT)} analysable)',
                     W=470, lmargin=110, rowh=24),
                cap(cohort='tier A', unit=f'median {U} &gt; 0',
                    note=f'Lower is more restricted. {T} is highlighted.'))
         + card('Concentration: specificity index',
                barh(spec_items, 'share of summed cross-gate median in the top gate',
                     W=470, lmargin=110, rowh=24),
                cap(cohort='tier A', unit='dimensionless, 0–1',
                    note='1.0 would mean the gene is expressed in one gate only. '
                         'Complements breadth: a gene can touch many gates but '
                         'still concentrate in one.'))
         + '</div>',
         hero(f'''<p class="lead"><b>Reading.</b> On breadth, {T} sits in the
restricted half of the panel: a non-zero median in
{BENCH[T]['n_gates_nonzero_median']} of {len(PLOT)} gates, tied with FCRL5 and
FCRL3, against {BENCH['TNFRSF17']['n_gates_nonzero_median']} for TNFRSF17 and
{BENCH['CD38']['n_gates_nonzero_median']} for CD38. GPRC5D and FCRL1
({BENCH['GPRC5D']['n_gates_nonzero_median']} each) are tighter.</p>
<p>The contrast with CD38 is the one that matters, and it is stark:
<b>CD38 has a non-zero median in every analysable gate</b>, and is detected in
more than half of patients in all {BENCH['CD38']['n_gates_det_over_50pct']} of
them. That is the transcript-level shadow of the off-tumour effects seen
clinically with anti-CD38 antibodies, and {T} genuinely does not share it.</p>
<p>Breadth and concentration disagree, which is worth noting rather than
resolving. MS4A1 touches {BENCH['MS4A1']['n_gates_nonzero_median']} gates but
has the highest specificity index in the panel
({g(BENCH['MS4A1']['specificity_index'], 2)}) because almost all of its signal
sits in one. {T}'s index ({g(BENCH[T]['specificity_index'], 2)}) is mid-panel:
it reaches few gates, but spreads its signal across the B-lineage ones rather
than concentrating in a single compartment. That is a statement about
distribution <i>within</i> the B lineage, not about off-lineage leakage —
section 08 separates the two.</p>''')],
        lead=f'''Restriction is only meaningful relative to what is already in
the clinic. Two complementary measures here: <b>breadth</b> (how many gates the
gene reaches at all) and <b>concentration</b> (how much of its cross-gate signal
sits in its single highest gate). Both count B-lineage and TME gates together,
so they describe overall distribution; the off-lineage question they cannot
answer on their own is isolated in section 08.''')


# ===================================================== 7 · window
# The margin that matters is against the non-B-lineage TME. B-lineage expression
# is on-lineage for this target class and is reported as its own panel, not as a
# liability folded into the margin.
tme_items = []
for gn in sorted(PANEL, key=lambda x: -(WIN[x]['tme_log2fc']
                                        if WIN[x]['tme_log2fc'] is not None
                                        else -99)):
    w = WIN[gn]
    tme_items.append((
        f"{gn} vs {L.get(w['tme_gate'], '?')}", w['tme_log2fc'],
        f"{gn}: malignant median {g(w['malignant_median'])} {U}; nearest "
        f"non-B-lineage gate is {L.get(w['tme_gate'], '?')} at "
        f"{g(w['tme_median'])} {U}, log2FC {g(w['tme_log2fc'], 2)}; non-zero "
        f"median in {w['n_tme_gates_nonzero']} of {w['n_tme_gates']} TME gates",
        'var(--s2)' if gn == T else 'var(--s1)'))

leak_items = []
for gn in sorted(PANEL, key=lambda x: WIN[x]['n_tme_gates_nonzero']):
    w = WIN[gn]
    leak_items.append((
        gn, w['n_tme_gates_nonzero'],
        f"{gn}: non-zero median in {w['n_tme_gates_nonzero']} of "
        f"{w['n_tme_gates']} non-B-lineage gates; highest TME median "
        f"{g(w['max_tme_median'])} {U}",
        'var(--s2)' if gn == T else 'var(--s1)'))

onl_items = []
for gn in sorted(PANEL, key=lambda x: -(WIN[x]['onlineage_log2fc']
                                        if WIN[x]['onlineage_log2fc'] is not None
                                        else -99)):
    w = WIN[gn]
    onl_items.append((
        f"{gn} vs {L.get(w['onlineage_gate'], '?')}", w['onlineage_log2fc'],
        f"{gn}: nearest B-lineage / plasma-cell gate is "
        f"{L.get(w['onlineage_gate'], '?')} at {g(w['onlineage_median'])} {U}, "
        f"log2FC {g(w['onlineage_log2fc'], 2)}. On-lineage — expected for this "
        f"target class.",
        'var(--s2)' if gn == T else 'var(--s3)'))

wrows = []
for gn in PANEL:
    w = WIN[gn]
    by = {r_['pop']: r_ for r_ in w['rows']}
    wrows.append([f'<b>{esc(gn)}</b>', g(w['malignant_median'])]
                 + [g(by[p]['log2fc_vs_malignant'], 2) if p in by else '—'
                    for p in ['Normal_PC', 'B', 'Normal_Pb', 'Interm', 'B_Pro',
                              'T_Effector', 'NK', 'Mo', 'pDC']])

section('08 · Window', 'Margin against the microenvironment',
        [card('Margin between malignant cells and the nearest '
              'non-B-lineage gate',
              barh(tme_items, 'log₂ fold change, malignant vs the nearest '
                              'TME gate (higher = wider margin)',
                   diverging=True, W=700, lmargin=250, rowh=24),
              cap(cohort=f'tier A, unpaired, {len(TME_GATES)} non-B-lineage gates',
                  unit=U, test='Mann-Whitney, medians',
                  correction='none — post-hoc',
                  note='For each gene, the non-B-lineage gate with the smallest '
                       'margin. This is the off-lineage exposure that governs '
                       'on-target / off-tumour risk outside the B compartment.')),
         '<div class="grid2">'
         + card('Off-lineage leakage: TME gates with a non-zero median',
                barh(leak_items, f'number of TME gates (of {len(TME_GATES)})',
                     W=470, lmargin=110, rowh=24),
                cap(cohort='tier A', unit=f'median {U} &gt; 0',
                    note=f'Lower is cleaner. {T} and GPRC5D are the only genes '
                         f'at zero.'))
         + card('On-lineage contrast (expected, not a liability)',
                barh(onl_items, 'log₂ FC, malignant vs nearest B-lineage / '
                                'plasma-cell gate', diverging=True,
                     W=470, lmargin=150, rowh=24),
                cap(cohort='tier A, unpaired', unit=U,
                    correction='none — post-hoc',
                    note='Negative means a normal B-lineage or plasma-cell gate '
                         'out-expresses the tumour. Shown for completeness: '
                         'every clinical-stage target in this panel is negative '
                         'here.'))
         + '</div>',
         card('Full matrix: log₂ fold change, malignant versus each gate',
              tbl(['Gene', f'Malignant median {U}', 'Normal PC', 'B cell',
                   'Plasmablast', 'Intermediate', 'B progenitor', 'T effector',
                   'NK', 'Monocyte', 'pDC'], wrows),
              cap(cohort='tier A, unpaired', unit=U,
                  test='log₂ ratio of medians, pseudocount 1',
                  correction='none — post-hoc',
                  note='Positive means higher in malignant cells. The first five '
                       'columns are on-lineage; the last four are TME.')),
         hero(f'''<p class="lead"><b>Reading.</b> Against the microenvironment
{T} is close to ideal. Its margin to the nearest non-B-lineage gate is
<b>{g(WIN[T]['tme_log2fc'], 2)} log&#8322;</b> — roughly
{g(2 ** WIN[T]['tme_log2fc'], 0)}-fold — and it has a zero median in
<b>all {WIN[T]['n_tme_gates']}</b> TME gates. Only GPRC5D
({g(WIN['GPRC5D']['tme_log2fc'], 2)}) is wider, and it is the only other gene at
zero across the TME.</p>
<p>The clinical-stage comparators are measurably dirtier off-lineage. FCRL5
carries {g(WIN['FCRL5']['max_tme_median'])} {U} in pDC, narrowing its margin to
{g(WIN['FCRL5']['tme_log2fc'], 2)}; TNFRSF17 reaches
{WIN['TNFRSF17']['n_tme_gates_nonzero']} TME gates; and <b>CD38 has a non-zero
median in all {WIN['CD38']['n_tme_gates']}</b>, leaving a margin of only
{g(WIN['CD38']['tme_log2fc'], 2)} log&#8322; — the transcript-level shadow of the
off-tumour effects seen clinically with anti-CD38 antibodies.</p>
<p><b>On-lineage, every one of these targets is negative</b>, {T} included: some
normal B-lineage or plasma-cell compartment out-expresses the tumour for all of
them. FCRL5 sits at {g(WIN['FCRL5']['onlineage_log2fc'], 2)} against normal
plasma cells, TNFRSF17 at {g(WIN['TNFRSF17']['onlineage_log2fc'], 2)}, CD38 at
{g(WIN['CD38']['onlineage_log2fc'], 2)}, and {T} at
{g(WIN[T]['onlineage_log2fc'], 2)} against normal B cells. This is the accepted
cost of a lineage-restricted target. What differs is <i>which</i> compartment
absorbs it — plasma cells for FCRL5 and TNFRSF17, mature B cells for {T}.</p>''')],
        lead=f'''The margin that governs off-tumour risk is the one against the
<b>{len(TME_GATES)} non-B-lineage gates</b> — T, NK, monocyte, macrophage,
myeloid progenitor, pDC, mast and fibroblast. Expression across the B lineage is
on-lineage for a target of this class and is charted separately rather than
folded into the margin.''')


# ===================================================== 8 · paired
pair_defs = [('Malignant', 'Normal_PC'), ('Malignant', 'B'),
             ('Normal_PC', 'B'), ('B', 'B_Pro'),
             ('Malignant', 'T_Effector'), ('Malignant', 'Mo')]
PR = {(r['gene'], r['a'], r['b']): r for r in R['paired']['rows']}

prow = []
for gn in PANEL:
    for a, b in pair_defs:
        r = PR.get((gn, a, b))
        if not r or r.get('skipped'):
            continue
        prow.append([f'<b>{esc(gn)}</b>', esc(L[a]), esc(L[b]), f"{r['n']:,}",
                     g(r['median_a']), g(r['median_b']),
                     g(r['median_log2ratio'], 2), pct(r['frac_a_higher'], 0),
                     pv(r['p'])])

_p_fcrl2 = [PR[(T, a, b)] for a, b in pair_defs if PR.get((T, a, b))
            and not PR[(T, a, b)].get('skipped')]
db_rows = [dict(gene=f"{L[r['a']]} vs {L[r['b']]}", a=r['median_a'],
                b=r['median_b'], note=f"n={r['n']}",
                tip=(f"{L[r['a']]} {g(r['median_a'])} vs {L[r['b']]} "
                     f"{g(r['median_b'])} {U}; paired median log2 ratio "
                     f"{g(r['median_log2ratio'], 2)}, Wilcoxon "
                     f"{peq(r['p'])}, n={r['n']}"))
           for r in _p_fcrl2]

sc = next((r for r in R['paired']['rows']
           if r['gene'] == T and r['a'] == 'Malignant' and r['b'] == 'B'
           and r.get('points')), None)

section('09 · Paired', 'The same patient, two compartments',
        [card(f'{T}: paired medians across compartment pairs',
              dumbbell(db_rows, f'median {U}',
                       labels=('first gate', 'second gate'), W=680)
              + legend([('first gate named', 'var(--s1)'),
                        ('second gate named', 'var(--s2)')]),
              cap(cohort='patients contributing both gates at tier A', unit=U,
                  test='Wilcoxon signed-rank', correction='none — post-hoc',
                  note='Paired contrasts remove between-patient variation, which '
                       'is the right comparison for a therapeutic window.')),
         (card(f'{T} in malignant cells versus autologous B cells',
               scatter([[p[1], p[0]] for p in sc['points']],
                       f'B cell {U}', f'Malignant PC {U}', fit=False, W=470),
               cap(cohort=f'{sc["n"]} patients with both gates at tier A',
                   unit=U, test='Wilcoxon signed-rank',
                   statistic=f"paired median log₂ ratio "
                             f"{g(sc['median_log2ratio'], 2)}, {peq(sc['p'])}",
                   correction='none — post-hoc',
                   note='Points below the diagonal are patients whose normal B '
                        'cells out-express their tumour.')) if sc else ''),
         card('All paired contrasts, every gene',
              tbl(['Gene', 'Gate A', 'Gate B', 'n patients', f'Median A {U}',
                   f'Median B {U}', 'Median log₂(A/B)', '% A higher', 'p'],
                  prow),
              cap(cohort='patients contributing both gates at tier A', unit=U,
                  test='Wilcoxon signed-rank', correction='none — post-hoc',
                  note=esc(R['paired']['note']))),
         hero(f'''<p class="lead"><b>Reading.</b> The within-patient contrast
confirms both halves of the picture.</p>
<p><b>Off-lineage the separation is total.</b> Against T effectors and monocytes,
{T} is higher in the tumour in {pct(PR[(T, 'Malignant', 'T_Effector')]['frac_a_higher'], 0)}
and {pct(PR[(T, 'Malignant', 'Mo')]['frac_a_higher'], 0)} of patients, with paired
median log&#8322; ratios of
{g(PR[(T, 'Malignant', 'T_Effector')]['median_log2ratio'], 1)} and
{g(PR[(T, 'Malignant', 'Mo')]['median_log2ratio'], 1)}. The TME margin holds
inside individual patients, not just across cohort medians.</p>
<p><b>On-lineage the gradient is real.</b> Against autologous B cells the tumour
is higher in {pct(_pair_mb['frac_a_higher'], 0)} of {_pair_mb['n']} patients
(paired log&#8322; {g(_pair_mb['median_log2ratio'], 2)}, {peq(_pair_mb['p'])});
against autologous normal plasma cells it is higher in
{pct(_pair_mn['frac_a_higher'], 0)} of {_pair_mn['n']}
({g(_pair_mn['median_log2ratio'], 2)}, {peq(_pair_mn['p'])}). So within the B
lineage the ordering is B cell &gt; malignant &gt; normal plasma cell, and it
holds patient by patient rather than being a cohort-composition effect.</p>
<p>The comparators behave as expected on the same pairs: FCRL5 is
{g(PR[('FCRL5', 'Malignant', 'Normal_PC')]['median_log2ratio'], 2)} against normal
plasma cells and CD38
{g(PR[('CD38', 'Malignant', 'Normal_PC')]['median_log2ratio'], 2)} — both
negative on-lineage, like {T}.</p>''')],
        lead=f'''Cross-gate medians mix between-patient and between-compartment
variation. Restricting to patients who contributed both gates removes the first
and isolates the second — the comparison a target actually faces in one body.
Sample sizes are modest ({min(r['n'] for r in _p_fcrl2)}–{max(r['n'] for r in _p_fcrl2)}
patients per contrast), because not every patient has both gates at tier A.''')


# ===================================================== 9 · coupling
cpl_cards = []
for r in R['coupling']['rows']:
    cpl_cards.append(card(
        f"{L[r['a']]} versus {L[r['b']]}",
        scatter([[p[1], p[0]] for p in r['points']],
                f"{L[r['b']]} {U}", f"{L[r['a']]} {U}", fit=True, W=420),
        cap(cohort=f"{r['n']} patients with both gates at tier A", unit=U,
            test='Spearman', statistic=f"rho = {g(r['rho'], 3)}, {peq(r['p'])}",
            correction='none — post-hoc')))

_cm = next((r for r in R['coupling']['rows']
            if r['a'] == 'Malignant' and r['b'] == 'Normal_PC'), None)
_cb = next((r for r in R['coupling']['rows']
            if r['a'] == 'Malignant' and r['b'] == 'B'), None)

section('10 · Coupling', f'Is high {T} a property of the patient or of the tumour?',
        ['<div class="grid2">' + ''.join(cpl_cards) + '</div>',
         hero(f'''<p class="lead"><b>Reading.</b> Of the tumour, mostly.
{T} in malignant cells correlates with {T} in the patient's normal plasma cells
(rho = {g(_cm['rho'], 2) if _cm else '—'},
{peq(_cm['p']) if _cm else ''}, n = {_cm['n'] if _cm else '—'}) but not with
{T} in their B cells (rho = {g(_cb['rho'], 2) if _cb else '—'},
{peq(_cb['p']) if _cb else ''}, n = {_cb['n'] if _cb else '—'}).</p>
<p>The plasma-cell coupling is the expected one — malignant and residual normal
plasma cells share a differentiation state, and part of it may also be gate
bleed-through between two similar populations. The absence of B-cell coupling
says the B-cell compartment is not simply setting a patient-wide {T} level that
the tumour inherits. It also means a patient cannot be screened for tumour {T}
by measuring their B cells.</p>''')],
        lead=f'''If a patient with high {T} in one compartment also had high {T}
in the others, that would point to a host-level or technical factor rather than
tumour biology — and would matter for any patient-selection assay.''')


# ===================================================== 10 · groups
def group_card(pop, row):
    lab, kind = row['label'], row['kind']
    src = f"read from <code>{esc(row.get('source', ''))}</code>"
    if row.get('skipped'):
        return card(f'{lab} — {L[pop]}',
                    f'<p class="cap">Not testable: {esc(row["skipped"])}.</p>',
                    cap(cohort=f'{L[pop]}, tier A', note=src))
    if kind == 'num':
        return card(
            f'{lab} — {L[pop]}',
            f'<p class="kv" style="font-size:22px">rho = {g(row["rho"], 3)}</p>'
            f'<p class="cap">{peq(row["p"])}, q = {pv(row["q"])}, n = {row["n"]}</p>',
            cap(cohort=f'{L[pop]}, tier A, n = {row["n"]}', unit=f'log1p({UW})',
                test='Spearman', statistic=f'rho = {g(row["rho"], 3)}',
                correction=f'BH within {L[pop]}', note=src))
    pts = {d['level']: d['log1p_points'] for d in row['levels']}
    order = sorted(pts, key=lambda k: -float(np.median(pts[k])))
    return card(
        f'{lab} — {L[pop]}',
        bs(pts, order, unit=UW, ylab=f'log1p({UW})'),
        cap(cohort=f'{L[pop]}, tier A, n = {row["n"]}', unit=UW,
            test=row['test'],
            statistic=(f'{peq(row["p"])}, q = {pv(row["q"])}'
                       + (f', log₂FC = {g(row["log2fc"], 2)}'
                          if row.get('log2fc') is not None else '')),
            correction=f'BH across {len(M["family"])} variables within {L[pop]}',
            note=src))


grp_sections = []
for pop in FOCUS:
    d = R['groups']['by_pop'][pop]
    rows = sorted(d['rows'], key=lambda r: (r.get('q') is None,
                                            r.get('q') if r.get('q') is not None else 9,
                                            r['label']))
    sig = [r for r in rows if r.get('q') is not None and r['q'] < 0.05]
    summ = tbl(['Variable', 'Group', 'n', 'Test', 'p', 'q'],
               [[esc(r['label']), esc(r['group']), f"{r['n']:,}",
                 esc(r.get('test', 'Spearman' if r['kind'] == 'num' else '—')),
                 pv(r['p']) if r.get('p') is not None else '—',
                 (f"<b>{pv(r['q'])}</b>" if (r.get('q') is not None and r['q'] < 0.05)
                  else (pv(r['q']) if r.get('q') is not None else '—'))]
                for r in rows])
    cards = [card(f'{L[pop]} — all {len(M["family"])} pre-specified variables '
                  f'(family {d["family"]})',
                  summ,
                  cap(cohort=f'{L[pop]}, tier A, n = {d["n"]}', unit=UW,
                      test='Mann-Whitney / Kruskal-Wallis / Spearman',
                      correction=f'BH across {len(M["family"])} variables, '
                                 f'{L[pop]} only',
                      note='Bold q &lt; 0.05.'))]
    cards += [group_card(pop, r) for r in sig] or []
    grp_sections.append((pop, d, sig, cards))

allcards = []
for pop, d, sig, cards in grp_sections:
    allcards.append(f'<h3 style="margin:30px 0 4px">{esc(L[pop])} '
                    f'<span class="cap" style="font-weight:400">'
                    f'n = {d["n"]}, family {d["family"]}</span></h3>')
    allcards += cards

_mal_hp = next((r for r in R['groups']['by_pop']['Malignant']['rows']
                if r['var'] == 'HP_call'), None)
_b_plat = next((r for r in R['groups']['by_pop']['B']['rows']
                if r['var'] == 'Method'), None)

section('11 · Associations', 'Clinical and molecular associations, gate by gate',
        allcards + [hero(f'''<p class="lead"><b>Reading.</b> Two survive
correction, and they say opposite things.</p>
<p><b>In malignant cells, HP status</b> ({peq(_mal_hp['p'])},
q = {pv(_mal_hp['q'])}, n = {_mal_hp['n']}) — reproducing the malignant report's
strongest single result, and the CoMMpass finding before it, on a
cohort built independently here. That is a genuine replication.</p>
<p><b>In B cells, the sequencing platform</b> ({peq(_b_plat['p'])},
q = {pv(_b_plat['q'])}, n = {_b_plat['n']}) — a technical effect, not biology,
and it is confined to the B gate: platform does not predict {T} in malignant
cells ({peq(next(r for r in R['groups']['by_pop']['Malignant']['rows'] if r['var'] == 'Method')['p'])}).
The B gate is also the shallowest of the three focus gates
(median {g(LAND[('B', 'A')]['cells']['median'], 0)} cells). <b>Treat the absolute
B-cell level as approximate</b>; the malignant-vs-B ordering is robust because it
holds in the paired within-patient contrast, where both gates come from the same
library preparation.</p>
<p>Nothing else clears q &lt; 0.05 in any gate. In particular, no clinical or
cytogenetic variable predicts {T} in normal plasma cells or B cells — the normal
compartment's {T} level is not a function of the patient's disease.</p>''')],
        lead=f'''The twelve pre-specified variables, tested within each of the
three gates with enough signal and enough patients. <b>Corrected separately in
each gate</b>: the same variable in two tissues is two questions, not one asked
twice. Unit is {UW} with factors computed inside the gate, so values are
comparable between patients but not between gates. Archetype and proliferation
are annotated only on malignant rows and were excluded from this report by
request.''')


# ===================================================== 11 · correlates
CR = R['correlates']['by_pop']
cor_cards = []
for pop in FOCUS:
    if pop not in CR:
        continue
    d = CR[pop]
    top_items = [(x['gene'], x['rho'],
                  f"{x['gene']}: rho = {g(x['rho'], 3)}, {peq(x['p'])}, "
                  f"q = {pv(x['q'])}", None) for x in d['top'][:15]]
    cor_cards.append(card(
        f'Top positive correlates within {L[pop]}',
        barh(top_items, f'Spearman rho with {T}', W=470, lmargin=118, rowh=21),
        cap(cohort=f'{L[pop]}, tier A, n = {d["n"]}', unit=UW,
            test='Spearman', correction=f'BH across {d["n_genes"]:,} genes',
            note='Descriptive.')))

panel_rows = []
for pop in FOCUS:
    if pop not in CR:
        continue
    by = {x['gene']: x for x in CR[pop]['panel']}
    panel_rows.append([f'<b>{esc(L[pop])}</b>', f"{CR[pop]['n']:,}"]
                      + [f"{g(by[c]['rho'], 2)}<br><span class='cap'>"
                         f"q={pv(by[c]['q'])}</span>" if c in by else '—'
                         for c in M['comparators']])

comp_rows = []
for pop in FOCUS:
    if pop not in CR:
        continue
    d = CR[pop]
    comp_rows.append([
        f'<b>{esc(L[pop])}</b>', f"{d['n']:,}",
        g(LAND[(pop, 'A')]['cells']['median'], 0),
        g(d['median_ngenes_detected'], 0),
        f"{g(d['rho_ngenes_detected'], 2)} ({peq(d['p_ngenes_detected'])})",
        f"{g(d['rho_libsize'], 2)} ({peq(d['p_libsize'])})",
        pct(d['ribo_share_bottom40'], 0), pct(d['ribo_share_all'], 1)])

_COMPWARN = note(f'''<b>The B-cell correlate list below is not interpretable as
biology.</b> {pct(CR['B']['ribo_share_bottom40'], 0)} of its 40 most negative
correlates are ribosomal genes, against {pct(CR['B']['ribo_share_all'], 1)} of
the tested genes — a roughly
{g(CR['B']['ribo_share_bottom40'] / max(CR['B']['ribo_share_all'], 1e-9), 0)}-fold
enrichment, and the signature of a compositional axis rather than a
{T}-specific one. In library-share units anything anti-correlated with the
dominant translational program looks anti-correlated with {T}. The malignant
gate is far cleaner ({pct(CR['Malignant']['ribo_share_bottom40'], 0)}) and the
normal-PC gate cleaner still ({pct(CR['Normal_PC']['ribo_share_bottom40'], 0)}).
Read the B-cell panel as a technical readout; read the malignant one as
provisional biology.''')

section('12 · Correlates', f'What {T} travels with inside each gate',
        [_COMPWARN, '<div class="grid2">' + ''.join(cor_cards) + '</div>',
         card('Correlation with the comparator targets, within each gate',
              tbl(['Gate', 'n'] + M['comparators'], panel_rows),
              cap(cohort='tier A, within gate', unit=UW, test='Spearman',
                  correction='BH across the tested genes of that gate',
                  note='Whether the target is redundant with, or orthogonal to, '
                       'each comparator — inside a single compartment.')),
         card('Compositional diagnostic — read before trusting the lists above',
              tbl(['Gate', 'n', 'Median cells', 'Median genes detected',
                   f'rho: genes detected vs {T}', f'rho: library size vs {T}',
                   'Ribosomal share of bottom 40', 'Ribosomal share of all genes'],
                  comp_rows),
              cap(cohort='tier A, within gate', unit=UW, test='Spearman',
                  correction='none — diagnostic',
                  note='If the negative tail is overwhelmingly ribosomal, the '
                       'correlate list is measuring library composition, not '
                       'biology.')),

         hero(f'''<p class="lead"><b>Reading.</b> In malignant cells the top
correlates are <b>FCRL3</b> (rho = {g(next(x['rho'] for x in CR['Malignant']['top'] if x['gene'] == 'FCRL3'), 2)})
and <b>FCRL5</b> ({g(next(x['rho'] for x in CR['Malignant']['top'] if x['gene'] == 'FCRL5'), 2)}),
with FCRLA close behind. FCRL3 sits ~45&nbsp;kb from {T} at 1q23.1, so that pair
is <b>locus co-regulation — a sanity check that the signal is real, not a
biological finding</b>. The wider FCRL-family coherence does suggest a shared
regulatory program rather than a lone gene.</p>
<p>{T} is orthogonal to GPRC5D in every gate tested
(rho = {g(next(x['rho'] for x in CR['Malignant']['panel'] if x['gene'] == 'GPRC5D'), 2)}
in malignant cells, q = {pv(next(x['q'] for x in CR['Malignant']['panel'] if x['gene'] == 'GPRC5D'))}),
and modestly positive with CD38
({g(next(x['rho'] for x in CR['Malignant']['panel'] if x['gene'] == 'CD38'), 2)},
q = {pv(next(x['q'] for x in CR['Malignant']['panel'] if x['gene'] == 'CD38'))}).</p>''')],
        lead=f'''Correlation structure inside a gate, in that gate's own
{UW}. This is the section most exposed to compositional artefact, so the
diagnostic panel comes with it rather than after it.''')


# ===================================================== 12 · longitudinal
LG = R['longitudinal']['by_pop']
lon_cards = []
for pop in [p for p in POPS if p in LG]:
    d = LG[pop]
    lon_cards.append(card(
        f'{L[pop]} — {d["n_patients"]} patients with repeat biopsies',
        barh([("drop ≥2-fold", d['frac_drop_2fold'],
               f"{pct(d['frac_drop_2fold'], 0)} of {d['n_patients']} patients "
               f"fell ≥2-fold between first and last biopsy", 'var(--neg)'),
              ("rise ≥2-fold", d['frac_rise_2fold'],
               f"{pct(d['frac_rise_2fold'], 0)} of {d['n_patients']} patients "
               f"rose ≥2-fold", 'var(--s3)')],
             'fraction of patients', W=420, lmargin=110, rowh=24),
        cap(cohort=f'{d["n_patients"]} patients, {d["n_rows"]} tier-A biopsies',
            unit=U, test='none — descriptive',
            statistic=f"median log₂(last/first) = "
                      f"{g(d['log2_last_over_first']['median'], 2)}, "
                      f"IQR {g(d['log2_last_over_first']['q1'], 2)} to "
                      f"{g(d['log2_last_over_first']['q3'], 2)}",
            correction='none')))

section('13 · Longitudinal', f'Does {T} drift between biopsies?',
        ['<div class="grid2">' + ''.join(lon_cards) + '</div>',
         note(f'''Descriptive only, and the numbers are small — '''
              + ', '.join(f"{L[p]} n={LG[p]['n_patients']}" for p in LG)
              + f'''. Biopsies are ordered by <code>Biopsy.Sequence</code>, not by
elapsed time, and the interval between them varies. Read this as a stability
check, not as a treatment effect.''')],
        lead=f'''{COH['n_patients_multi']} patients contributed more than one
biopsy. Restricted to the gates where {T} is actually expressed — drift is not
a defined quantity in a gate whose median is zero — and to gates with at least
four such patients at tier A.''')


# ===================================================== 13 · coverage
CV = R['coverage']
cuts = CV['cuts']
cov = {(r['gene'], r['pop']): r for r in CV['rows']}
cov_pops = ['Malignant', 'Normal_PC', 'B', 'Interm', 'B_Pro']
cov_rows = []
for gn in PANEL:
    for p in cov_pops:
        r = cov.get((gn, p))
        if not r:
            continue
        cov_rows.append([f'<b>{esc(gn)}</b>', esc(L[p]), f"{r['n']:,}"]
                        + [pct(f_, 0) for f_ in r['frac']])

section('14 · Coverage', 'How many patients clear a given cut-off',
        [card('Cut-off sweep, B-lineage and plasma-cell gates',
              tbl(['Gene', 'Gate', 'n'] + [f'&ge;{c}' for c in cuts], cov_rows),
              cap(cohort='tier A, one row per patient per gate', unit=U,
                  test='none — descriptive', correction='none',
                  note=esc(CV['note']))),
         note(f'''These cut-offs are a sweep, not a validated positivity
threshold. The malignant report derived a working cut from a mixture model on
the malignant gate alone; no equivalent threshold is defined here, because a
threshold that means one thing in a 494-cell malignant pseudobulk means
something else in a 99-cell B-cell pseudobulk. <b>Do not read any column here
as a patient-selection rate.</b>''')],
        lead=f'''For completeness, the fraction of patients at or above each
{U} cut-off, in the gates where {T} is expressed. All of them are B-lineage or
plasma-cell: no TME gate reaches even the lowest cut, which is section 08's
result restated as a coverage curve. Within the B lineage, a cut-off chosen to
capture malignant cells also captures normal B cells at a higher rate.''')


# ===================================================== 14 · interpretation
section('15 · Interpretation', 'What this supports, and what it does not', [
    hero(f'''<p class="lead"><b>What the data supports.</b></p>
<ol>
<li><b>{T} is clean against the microenvironment.</b> A zero median in
<b>all {WIN[T]['n_tme_gates']}</b> non-B-lineage gates and a
{g(WIN[T]['tme_log2fc'], 2)} log&#8322; margin
(~{g(2 ** WIN[T]['tme_log2fc'], 0)}-fold) to the nearest one. Only GPRC5D
({g(WIN['GPRC5D']['tme_log2fc'], 2)}) is wider. FCRL5 leaks into pDC, TNFRSF17
into {WIN['TNFRSF17']['n_tme_gates_nonzero']} gates, and CD38 into
all {WIN['CD38']['n_tme_gates']} — the last with a margin of only
{g(WIN['CD38']['tme_log2fc'], 2)}.</li>
<li><b>The TME zeros are real, not sensitivity limits.</b> At B-cell-level
expression, {g(POW[('Mo', 'B-cell level')]['exp_n_detected'], 0)} of
{POW[('Mo', 'B-cell level')]['n']} monocyte samples would carry a non-zero
count; {POW[('Mo', 'B-cell level')]['obs_n_detected']} do. Monocytes are the
<i>deepest</i> gate in the cohort.</li>
<li><b>The margin holds within patients.</b> Paired against autologous T
effectors and monocytes, {T} is higher in the tumour in
{pct(PR[(T, 'Malignant', 'T_Effector')]['frac_a_higher'], 0)} and
{pct(PR[(T, 'Malignant', 'Mo')]['frac_a_higher'], 0)} of patients.</li>
<li><b>On-lineage, {T} peaks in mature B cells</b> ({g(BMED)} {U}) above
malignant ({g(MMED)}) and normal plasma cells ({g(NPCMED)}). Every target in
this panel is negative on-lineage — FCRL5
{g(WIN['FCRL5']['onlineage_log2fc'], 2)}, TNFRSF17
{g(WIN['TNFRSF17']['onlineage_log2fc'], 2)}, CD38
{g(WIN['CD38']['onlineage_log2fc'], 2)}, {T}
{g(WIN[T]['onlineage_log2fc'], 2)}. What differs is which compartment absorbs
it: plasma cells for FCRL5 and TNFRSF17, mature B cells for {T}.</li>
<li><b>The HP association replicates.</b> Independently rebuilt cohort, same
result as the malignant report and as CoMMpass before it.</li>
<li><b>Normal-compartment {T} is not driven by disease.</b> No clinical, staging
or cytogenetic variable predicts {T} in normal plasma cells or B cells after
correction — so the off-tumour compartment is not enriched or depleted in any
identifiable patient subgroup.</li>
<li><b>{T} is orthogonal to GPRC5D</b>
(rho = {g(next(x['rho'] for x in CR['Malignant']['panel'] if x['gene'] == 'GPRC5D'), 2)},
q = {pv(next(x['q'] for x in CR['Malignant']['panel'] if x['gene'] == 'GPRC5D'))}),
so the two cleanest targets in the panel are not redundant.</li>
</ol>'''),
    note(f'''<b>What this does not settle.</b>
<ul>
<li><b>Transcript, not surface protein.</b> Nothing here speaks to protein
density, epitope accessibility, or receptor turnover — the properties that decide
whether a CAR or bispecific engages.</li>
<li><b>Bulk-within-gate, not per-cell.</b> These are pseudobulks. Whether {T} is
uniform across a clone or confined to a subpopulation is invisible here, and the
malignant report's finding that only ~5% of malignant cells carry a non-zero {T}
count makes that question urgent rather than academic.</li>
<li><b>Marrow only.</b> Every gate profiled is bone marrow. Peripheral memory B
cells, tonsil, gut-associated lymphoid tissue and every non-haematopoietic site
are unmeasured. A clean marrow TME does not establish a clean periphery.</li>
<li><b>The B-cell gate is shallow and platform-sensitive.</b> Median
{g(LAND[('B', 'A')]['cells']['median'], 0)} cells, and platform predicts {T}
there (q = {pv(_b_plat['q'])}). Treat the absolute B-cell number as approximate;
the ordering is robust because it holds in the paired contrast, where both gates
come from the same library preparation.</li>
<li><b>Gate bleed-through is not excluded</b> between malignant and normal plasma
cells — the two most similar compartments (rho = {g(_cm['rho'], 2) if _cm else '—'}).
This does not touch the TME result, where the compartments are unambiguous.</li>
<li><b>These are not independent patient samples.</b> One patient contributes to
many gates, so cross-gate q-values rank gates within a shared patient set; they
are not inference about independent groups of patients.</li>
<li><b>Exploratory throughout.</b> Only the within-gate variable families were
pre-specified. Everything else is descriptive or post-hoc and labelled so.</li>
</ul>'''),
    hero(f'''<p class="lead"><b>The practical read.</b></p>
<p>On transcript evidence {T} profiles as a <b>well-behaved B-lineage-restricted
target</b>. It is one of only two genes in this panel with no detectable median
expression anywhere in the non-B-lineage microenvironment, and its
{g(WIN[T]['tme_log2fc'], 2)} log&#8322; TME margin is second only to GPRC5D and
substantially cleaner than FCRL5, TNFRSF17 and CD38 — all of which are in
clinical use or development.</p>
<p>The cost is on-lineage and is the familiar one for this class: {T} is
expressed across the normal B compartment, in fact above the tumour. That
predicts B-cell depletion rather than tumour-selective killing, which is a
tolerated and managed toxicity elsewhere in haematology. The distinction from
FCRL5 is not whether normal cells are hit but which ones — mature B cells here
rather than normal plasma cells.</p>
<p><b>Two things would change the assessment most, in order.</b> First,
<i>per-cell</i>: the malignant report found {T} in a median of only ~4.6% of
malignant cells. If the normal B-cell signal is uniform across the compartment
while the tumour signal sits in a minority of cells, the effective therapeutic
index is far worse than these medians suggest — and the cell-level object answers
this directly. Second, <i>peripheral and extramedullary B cells</i>, which this
marrow-only cohort cannot reach and which carry the safety-critical question.</p>
<p>Against GPRC5D specifically, {T} is orthogonal
(rho = {g(next(x['rho'] for x in CR['Malignant']['panel'] if x['gene'] == 'GPRC5D'), 2)})
and comparably clean off-lineage, so the pairing has combination logic on both
specificity and independence grounds.</p>'''),
], lead=f'''The preceding sections state numbers. This one states what follows
from them, and is the part to disagree with.''')


# ===================================================== render
CSS = open(HERE / 'mars_fcrl2_pops_style.css').read()

JS = '''
var tt=document.getElementById('tt');
document.addEventListener('mouseover',function(e){
 var t=e.target.closest('[data-tip]');
 if(!t){tt.style.opacity=0;return;}
 tt.textContent=t.getAttribute('data-tip');tt.style.opacity=1;
 var x=e.clientX+14,y=e.clientY+14,r=tt.getBoundingClientRect();
 if(x+r.width>innerWidth-8)x=e.clientX-r.width-14;
 if(y+r.height>innerHeight-8)y=e.clientY-r.height-14;
 tt.style.left=x+'px';tt.style.top=y+'px';});
document.addEventListener('mouseout',function(e){
 if(!e.relatedTarget||!e.relatedTarget.closest('[data-tip]'))tt.style.opacity=0;});
'''

body, toc = [], []
for si, (eyebrow, heading, cards, lead) in enumerate(SEC, 1):
    body.append(f'<p class="eyebrow" id="s{si}">{esc(eyebrow)}</p>'
                f'<h2>{esc(heading)}</h2>'
                + (f'<p class="lead">{lead}</p>' if lead else '')
                + ''.join(c for c in cards if c))
    toc.append(f'<a href="#s{si}">{esc(heading)}</a>')

html_out = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{T} across bone-marrow populations — MARS/SPID pseudobulk</title>
<style>{CSS}</style></head>
<body><div id="tt"></div><div class="wrap">
<header>
<div class="kicker">MARS-seq &amp; SPID · plate-based 3&#8242;-UMI · {len(PLOT)} sorted marrow gates · pseudobulk</div>
<h1>{T} across the bone-marrow compartments of multiple myeloma</h1>
<p class="sub">Exploratory analysis across {len(PLOT)} sorted populations in
{NPAT} patients — one biopsy per patient per gate. Where {T} is expressed, and
how wide its margin is against the <b>{len(TME_GATES)} non-B-lineage
microenvironment gates</b>, benchmarked against four established myeloma targets
and four B-lineage targets. Expression across the B lineage is on-lineage for a
target of this class and is reported separately rather than counted against the
margin. Every card states its own cohort, unit, test and statistic. Companion to
the malignant-gate report, which asked how {T} varies between patients rather
than between compartments.</p>
</header>
<nav class="toc">{''.join(toc)}</nav>
{''.join(body)}
<footer>Built by <code>mars_fcrl2_pops_make_report.py</code> from
<code>mars_fcrl2_pops_results.json</code>. Cross-gate panels are plain CPM;
within-gate panels are TMM-CPM with factors computed inside that gate, and are
not comparable between gates. Both recomputed from the <code>counts</code> layer;
the stored CPM, TMM and TPM layers are not used. Transcript, not surface protein.
All associations are observational and exploratory.</footer>
</div><script>{JS}</script></body></html>'''

OUT.write_text(html_out)
print(f'wrote {OUT.name}  ({OUT.stat().st_size / 1e6:.2f} MB, '
      f'{len(SEC)} sections)')
