# -*- coding: utf-8 -*-
"""Build the figures-only FCRL2 report in the CoMMpass report's visual language.

Figures-only: every card carries cohort, unit, test and statistic, and no
interpretation, argument or recommendation. Structure and styling are ported
from ../mmrf_fcrl2_target_analysis/mmrf_fcrl2_make_report_tmm.py so the two sit
side by side.
"""
import json
import math as _m
from pathlib import Path

import numpy as np
from scipy import stats as st

import mars_fcrl2_svg as V
from mars_fcrl2_svg import (esc, fm, pv, peq, stars, tbl, details, legend,
                            c1, c2, boxstrip, SER)

HERE = Path(__file__).resolve().parent
R = json.load(open(HERE / 'mars_fcrl2_results.json'))
DC = json.load(open(HERE / 'mars_fcrl2_deconfound_results.json'))
OUT = HERE / 'mars_fcrl2_target_report.html'

T = R['meta']['target']
QC = R['qc']
BM = R['benchmark']
L = R['level']
F = R['groups']['family']
PF = R['positive_fraction']
NPAT = QC['n_base']
CUT = R['bimodality']['cut_tmm']
U = 'TMM-CPM'
LU = f'log1p({U})'
COH = f'{NPAT} patients, one sample each'

_VE = PF['vs_expression']
_CELLS = _VE['CPM']['cells']
_PLAT = _VE['CPM']['platform']
_TLOG = [p[1] for p in _VE['TMM-CPM']['points']]

SEC = []      # (eyebrow, h2, [card html])


def cap(**kw):
    order = ['cohort', 'unit', 'test', 'statistic', 'correction', 'note']
    return ' &nbsp;·&nbsp; '.join(f'<b>{k.capitalize()}:</b> {kw[k]}'
                                 for k in order if kw.get(k))


def card(title, body, caption, tight=False):
    return (f'<div class="card{" tight" if tight else ""}"><h4>{esc(title)}</h4>'
            f'<p class="cap">{caption}</p>{body}</div>')


def bs(points, order, **kw):
    """Compact box+strip: canvas sized to the number of groups, so bands stay
    ~78px wide instead of stretching across a fixed-width chart."""
    n = max(len([k for k in order if points.get(k)]), 1)
    kw.setdefault('W', int(min(max(88 + n * 78, 250), 660)))
    kw.setdefault('H', 300 if n <= 6 else 318)
    return boxstrip(points, order, **kw)


def src_note(v):
    s = v.get('source')
    return f'read from <code>{esc(s)}</code>' if s else ''


def section(eyebrow, heading, cards):
    SEC.append((eyebrow, heading, cards))


# ===================================================== Benchmark
tg = sorted(BM['targets'], key=lambda d: -d['median'])
fam = sorted(BM['fcrl'], key=lambda d: -d['median'])
spl = sorted(BM['targets_split'], key=lambda d: -d['median'])
CUTS = BM['cuts']


def land_tbl(rows, unit='CPM'):
    return tbl(['Row', 'n', f'Median {unit}', f'Median {U}', 'IQR', '5th–95th pct',
                '% zero', '% &gt;10', '% &gt;50', '% &gt;100'],
               [[d['gene'], f"{d['n']:,}", fm(d['median']), fm(d['median_tmm']),
                 f"{fm(d['q25'])}–{fm(d['q75'])}", f"{fm(d['q05'])}–{fm(d['q95'])}",
                 fm(100 * d['zero_frac'], 1), fm(d['pct_gt10']), fm(d['pct_gt50']),
                 fm(d['pct_gt100'])] for d in rows])


# Short HP row labels. The analysis already emits them this way; these are
# just the two row names, kept here so the highlight list stays explicit.
_HPROWS = [f'{T} (HP\u2212)', f'{T} (HP+)']
_nhd = next(d for d in spl if d['gene'] == _HPROWS[0])
_hd = next(d for d in spl if d['gene'] == _HPROWS[1])
_n_nhd, _n_hd = _nhd['n'], _hd['n']
_m_nhd, _m_hd = _nhd['median'], _hd['median']

bench_cards = [
    card(f'Expression distribution, {T} split by HP status',
         c1(spl, BM['points'], unit='CPM', highlight=_HPROWS, H=330)
         + details('Table view — FCRL2 by HP status vs comparators', land_tbl(spl)),
         cap(cohort=(f"{NPAT} patients — {_n_nhd} HP&minus; and {_n_hd} HP+"
                     + (f", {BM['n_no_hp_call']} excluded for having no HP call"
                        if BM['n_no_hp_call']
                        else "; every patient in the cohort has an HP call")),
             unit='log1p(CPM); the label at each row is the log1p median',
             statistic=(f"{T} median {fm(_m_nhd)} CPM in HP\u2212 vs "
                        f"{fm(_m_hd)} CPM in HP+"),
             note='rows ordered by median; the comparator rows pool all patients')),

    card(f'Expression distribution across {NPAT} patients',
         c1(tg, BM['points'], unit='CPM', highlight=T, H=430)
         + details('Table view — distribution statistics', land_tbl(tg)),
         cap(cohort=COH,
             unit='log1p(CPM) on a linear axis (0 = zero expression)',
             statistic=f"{T} median {fm([d['median'] for d in tg if d['gene'] == T][0])} CPM, "
                       f"rank {[d['gene'] for d in tg].index(T) + 1} of {len(tg)}",
             note=('box = interquartile range, line = median, whiskers = 5th–95th '
                   f'percentile, dots = individual patients. {T} highlighted; '
                   'comparators in grey.'))),

    card('The same view across the FCRL family',
         c1(fam, BM['points'], unit='CPM', highlight=T, H=430)
         + details('Table view — FCRL family distribution', land_tbl(fam)),
         cap(cohort=COH, unit='log1p(CPM)',
             statistic=' · '.join(f"{d['gene']} {fm(d['median'])}" for d in fam),
             note=('surface FCRL receptors only — '
                   + (f"{', '.join(BM['fcrl_excluded']['excluded'])} excluded as "
                      f"{BM['fcrl_excluded']['reason']}"
                      if BM['fcrl_excluded']['excluded'] else '')
                   + (f"; {', '.join(BM['fcrl_excluded']['absent'])} absent from the "
                      f"filtered matrix" if BM['fcrl_excluded']['absent'] else '')))),

    card('Share of patients above a given expression cut-off',
         legend(list(zip([d['gene'] for d in tg], SER)))
         + c2(CUTS, {d['gene']: BM['sweep'][d['gene']] for d in tg}, unit='CPM')
         + details('Table view — share above each cut-off',
                   tbl(['Gene'] + [f'&gt;{c}' for c in CUTS],
                       [[d['gene']] + [f"{v:.1f}%" for v in BM['sweep'][d['gene']]]
                        for d in tg])),
         cap(cohort=COH, unit='CPM',
             statistic=(f"{T}: {fm(BM['sweep'][T][CUTS.index(10)])}% above 10 CPM, "
                        f"{fm(BM['sweep'][T][CUTS.index(50)])}% above 50, "
                        f"{fm(BM['sweep'][T][CUTS.index(100)])}% above 100"),
             note='descriptive; no test')),

    card('The same cut-off curve across the FCRL family',
         legend(list(zip([d['gene'] for d in fam], SER)))
         + c2(CUTS, {d['gene']: BM['fcrl_sweep'][d['gene']] for d in fam}, unit='CPM')
         + details('Table view — FCRL family, share above each cut-off',
                   tbl(['Gene'] + [f'&gt;{c}' for c in CUTS],
                       [[d['gene']] + [f"{v:.1f}%" for v in BM['fcrl_sweep'][d['gene']]]
                        for d in fam])),
         cap(cohort=COH, unit='CPM',
             statistic=' · '.join(f"{d['gene']} {fm(BM['fcrl_sweep'][d['gene']][CUTS.index(50)])}% "
                                  f"above 50" for d in fam))),
]
section('Benchmark · CPM', f'Where {T} sits among myeloma surface targets', bench_cards)

# ===================================================== Cohort & normalisation
prov = tbl(['Item', 'Value'], [
    ['Source object', '<code>pseudobulk_PC_and_TME_gates_restricted_normalisations_v_20250306.h5ad</code>'],
    ['Population', f"<code>Populations_with_pc_and_pb_wide == '{R['meta']['population']}'</code>"],
    ['Malignant rows in object', f"{QC['n_malignant']}"],
    ['Depth filter', f"psbulk_cells &ge; {QC['min_cells']} — {QC['n_dropped_low_cells']} samples dropped"],
    ['Samples retained', f"{QC['n_samples']}"],
    ['Patient-level cohort', f"{QC['n_base']} — {R['meta']['patient_rule']}"],
    ['Repeat samples (longitudinal only)', f"{QC['n_repeat']}"],
    ['Platforms pooled', ', '.join(f'{k} n={v}' for k, v in QC['base_by_platform'].items())],
    ['Gene filter', f"{QC['gene_filter']} — {QC['n_genes_kept']:,} of {QC['n_genes_in']:,} kept"],
    ['Counts mass retained', f"{100 * QC['counts_mass_retained']:.2f}%"],
    ['TMM factor range', f"{QC['tmm_factor_min']:.3f} – {QC['tmm_factor_max']:.3f}"],
])
d = QC['depth']
plats = list(QC['by_platform'].keys())
dep = tbl(['Metric'] + [f'{p} median' for p in plats] + ['Range, all samples'],
          [[k.replace('lib', 'counts').replace('n_genes', 'genes detected')]
           + [fm(QC['by_platform'][p][k]['median']) for p in plats]
           + [f"{fm(d[k]['min'])} – {fm(d[k]['max'])}"] for k in ['cells', 'lib', 'n_genes']])
tv = R['technical']
ac = QC['annotation_completeness']
items = sorted(ac.items(), key=lambda kv: -kv[1]['n'])

section('Cohort', 'How the cohort and the expression matrix are built', [
    card('Cohort construction', prov + f'''
<div class="note"><strong>Why the stored layers are not used as they are.</strong>
<ul>
<li><strong>CPM</strong> — {esc(QC['note_stored_cpm'])} Empirically it equals raw CPM
times a per-sample constant between 0.603 and 0.898 (residual ratio 1.000 at every
percentile), a 1.49-fold uncontrolled spread across samples.</li>
<li><strong>TPM</strong> — {esc(QC['note_tpm_excluded'])} Its per-gene factors span
665-fold (GPRC5D &times;2.87, CD38 &times;0.46, {T} &times;0.64).</li>
<li><strong>What is used</strong> — CPM recomputed from the integer <code>counts</code>
layer over the retained genes, then edgeR TMM on top. Between-patient panels use
TMM-CPM; the cross-gene Benchmark section above uses plain CPM.</li>
</ul></div>''',
         cap(cohort=COH, unit=U, note='provenance panel — no statistical test')),

    card('Sequencing depth, and whether it drives the target',
         dep + V.scatter(list(zip(_CELLS, _TLOG)), 'pseudobulk cells in the sample',
                         f'{T}, {LU}', groups=_PLAT,
                         metas=[f'{c:,.0f} cells' for c in _CELLS])
         + legend(list(zip(dict.fromkeys(_PLAT), SER)))
         + details('Table view — technical variables vs ' + T,
                   tbl(['Variable', 'Test', 'Effect', 'p', 'n'],
                       [[tv[k]['label'], tv[k]['test'], fm(tv[k].get('effect'), 3),
                         pv(tv[k]['p']), tv[k]['n']] for k in tv])),
         cap(cohort=COH, unit=LU,
             test='Spearman (continuous) / Mann-Whitney (platform)',
             statistic=(f"cells rho = {fm(QC['target_vs_depth']['cells']['rho'], 3)} "
                        f"({peq(QC['target_vs_depth']['cells']['p'])}); "
                        f"counts rho = {fm(QC['target_vs_depth']['lib']['rho'], 3)} "
                        f"({peq(QC['target_vs_depth']['lib']['p'])}); "
                        f"platform {peq(tv['Method']['p'])}"),
             correction='none — technical variables sit outside the corrected family')),

    card('Annotation completeness',
         V.barh([(v['label'], v['n'], f"{v['label']}: {v['n']} of {NPAT} "
                                     f"({fm(v['pct'])}%)", None) for _, v in items],
                f'patients with the variable recorded (of {NPAT})')
         + details('Table view — patients annotated per variable',
                   tbl(['Variable', 'n recorded', '% of cohort', 'n missing'],
                       [[v['label'], v['n'], fm(v['pct'], 1) + '%', NPAT - v['n']]
                        for _, v in items])),
         cap(cohort=COH, unit='count of patients',
             statistic=f"best {items[0][1]['n']}/{NPAT}, worst {items[-1][1]['n']}/{NPAT}",
             note='sets the n behind every group panel below')),
])

# ===================================================== Distribution shape
# No mixture model and no BIC here — this section is descriptive only, and
# exists so the normalisations can be compared by eye. The positivity cut is
# still the two-component boundary computed in mars_fcrl2_analysis.py; it is
# quoted as a threshold, not argued for here.
DI = R['distribution']
BMD = R['bimodality']
dist_cards = []
for u in DI['units']:
    dist_cards.append(card(
        f"{T} distribution — {u['name']}",
        V.hist_density(u['edges'], u['counts'],
                       vline=_m.log1p(CUT) if 'TMM-CPM (recom' in u['name'] else None,
                       xlab=f"log1p({u['name'].split(' (')[0]})",
                       vlabel=f'cut {fm(CUT)}', W=470, H=300)
        + details('Table view — quantiles',
                  tbl(['Quantity', 'Value'], [
                      ['n', u['n']],
                      ['Median, raw units', fm(u['median_raw'])],
                      ['Median, log1p', fm(u['median'], 3)],
                      ['IQR, log1p', f"{fm(u['q25'], 3)} – {fm(u['q75'], 3)}"],
                      ['5th–95th, log1p', f"{fm(u['q05'], 3)} – {fm(u['q95'], 3)}"],
                      ['% of patients at zero', fm(100 * u['zero_frac'], 1) + '%']])),
        cap(cohort=COH, unit=f"log1p({u['name']})",
            statistic=f"median {fm(u['median_raw'])} in raw units, "
                      f"{fm(100 * u['zero_frac'], 1)}% of patients at zero",
            note=esc(u['why'])),
        tight=True))

dist_cards.append(card(
    'Rank agreement between the normalisations',
    tbl(['Unit A', 'Unit B', 'Spearman rho', 'p'],
        [[r['a'], r['b'], fm(r['rho'], 4), pv(r['p'])] for r in DI['rank_agreement']]),
    cap(cohort=COH, unit='log1p of each unit', test='Spearman on patient values',
        statistic=(f"rho ranges {fm(min(r['rho'] for r in DI['rank_agreement']), 3)} to "
                   f"{fm(max(r['rho'] for r in DI['rank_agreement']), 3)}"),
        note=('a rho near 1 means the two units order patients the same way and '
              'only the scale moved; anything lower means the choice of unit '
              'changes who ranks where'))))

dist_cards.append(card(
    f'{T} by platform, on the analysis scale',
    tbl(['Platform', 'n', f'Median {U}', f'% above the {fm(CUT)} {U} cut'],
        [[k, v['n'], fm(v['median_tmm']), fm(v['pct_positive']) + '%']
         for k, v in BMD['by_platform'].items()]),
    cap(cohort=COH, unit=U,
        statistic=' vs '.join(f"{k} {fm(v['median_tmm'])}"
                              for k, v in BMD['by_platform'].items()),
        note=(f'the {fm(CUT)} {U} cut used throughout the report is the '
              'two-component boundary from the mixture fit in '
              '<code>mars_fcrl2_analysis.py</code>; the fit itself is recorded in '
              '<code>mars_fcrl2_results.json</code> and is not shown here'))))

section('Distribution',
        f'{T} under four normalisations, side by side',
        [f'<div class="grid2">{"".join(dist_cards[:4])}</div>'] + dist_cards[4:])

# ===================================================== Stratification
tested = {k: v for k, v in F.items() if v.get('q') is not None}
srt = sorted(tested.items(), key=lambda kv: kv[1]['q'])
DOM = {'Molecular': 'var(--s1)', 'Cytogenetics': 'var(--s2)',
       'Clinical': 'var(--s3)', 'Treatment': 'var(--s3)'}
skipped = [[v.get('label', k), v.get('skipped', ''), v.get('n', '')]
           for k, v in F.items() if 'skipped' in v]

drv = card(f'What predicts {T} expression',
           legend([('Molecular', 'var(--s1)'), ('Genomic / cytogenetic', 'var(--s2)'),
                   ('Clinical & treatment', 'var(--s3)')])
           + V.barh([(f"{v['label']}", -_m.log10(max(v['q'], 1e-40)),
                      f"{v['label']} — {v['test']}, n={v['n']}, q={pv(v['q'])}, "
                      f"{v['effect_name']}={fm(v.get('effect'), 3)}",
                      DOM.get(v['group'], 'var(--s1)')) for k, v in srt],
                    '−log₁₀ FDR q-value', ref=-_m.log10(0.05), reflab='FDR 0.05')
           + details(f"Table view — all {R['groups']['family_size']} tests",
                     tbl(['Variable', 'Domain', 'n', 'Test', 'Statistic', 'p', 'q',
                          'Effect size', f'Group medians ({U})'],
                         [[v['label'], v['group'], v['n'], v['test'], fm(v.get('stat'), 2),
                           pv(v['p']), pv(v['q']),
                           f"{v['effect_name']} = {fm(v.get('effect'), 3)}",
                           ' / '.join(f"{kk}: {fm(vv)}" for kk, vv
                                      in (v.get('median_tmm') or {}).items())]
                          for k, v in srt])
                     + (details('Variables skipped',
                                tbl(['Variable', 'Reason', 'n non-missing'], skipped))
                        if skipped else '')),
           cap(cohort=COH, unit=LU,
               test='Mann-Whitney U (2 levels) / Kruskal-Wallis (&gt;2) / Spearman (continuous)',
               statistic=(f"{sum(1 for _, v in srt if v['q'] < 0.05)} of "
                          f"{R['groups']['family_size']} at q &lt; 0.05"),
               correction=(f"Benjamini-Hochberg across all "
                           f"{R['groups']['family_size']} pre-specified variables"),
               note=esc(R['groups']['note'])))

strat_cards = [drv]


def group_card(col):
    v = F.get(col)
    if not v or 'levels' not in v:
        return None
    pts = {k: v['values'][k] for k in v['levels']}
    plat = R['by_platform']
    prows = [[m, pvv['n'], pvv['test'], pv(pvv['p']), fm(pvv.get('effect'), 3),
              ' / '.join(f"{k}: {fm(x)}" for k, x in (pvv.get('median_tmm') or {}).items())]
             for m in plat if (pvv := plat[m]['vars'].get(col))]
    inner = tbl(['Level', 'n', f'Median {U}', f'Median {LU}'],
                [[k, v['counts'][k], fm(v['median_tmm'][k]), fm(v['median_log'][k], 3)]
                 for k in v['levels']])
    if prows:
        inner += details('Repeated within each platform (post-hoc, uncorrected)',
                         tbl(['Platform', 'n', 'Test', 'p', 'Effect', 'Medians'], prows))
    return card(f"{T} by {v['label']}",
                bs(pts, v['levels'], unit=U, ylab=f'{T}, {LU}')
                + details('Table view — group summary', inner),
                cap(cohort=f"{v['n']} patients with this variable recorded", unit=LU,
                    test=v['test'],
                    statistic=(f"{v['effect_name']} = {fm(v.get('effect'), 3)}, "
                               f"{peq(v['p'])}, q = {pv(v.get('q'))}"
                               + (f", {fm(v['log2fc_top_vs_bottom'], 2)} log₂ top vs bottom"
                                  if v.get('log2fc_top_vs_bottom') is not None else '')),
                    correction=f"BH within the {R['groups']['family_size']}-variable family",
                    note=(src_note(v) + '; brackets are unadjusted Wilcoxon '
                          'rank-sum between neighbours')),
                tight=True)


gcards = [c for c in (group_card(x) for x in
                      ['prolif', 'HP_call', 'arch', 'chr1q', 'response',
                       'triple_ref']) if c]

# 3) platform, as a group panel of its own. It sits outside the corrected
#    family because it is technical, not biological.
_mt = R['technical'].get('Method')
if _mt and 'levels' in _mt:
    gcards.append(card(
        f"{T} by {_mt['label']}",
        bs({k: _mt['values'][k] for k in _mt['levels']}, _mt['levels'],
           unit=U, ylab=f'{T}, {LU}')
        + details('Table view — platform summary',
                  tbl(['Platform', 'n', f'Median {U}', f'Median {LU}'],
                      [[k, _mt['counts'][k], fm(_mt['median_tmm'][k]),
                        fm(_mt['median_log'][k], 3)] for k in _mt['levels']])),
        cap(cohort=COH, unit=LU, test=_mt['test'],
            statistic=(f"{_mt['effect_name']} = {fm(_mt.get('effect'), 3)}, "
                       f"{peq(_mt['p'])}"),
            correction='none — technical, outside the corrected family',
            note=src_note(_mt)),
        tight=True))

strat_cards.append(f'<div class="grid2">{"".join(gcards)}</div>')
section('Stratification', 'Expression across clinical, molecular and genomic groups',
        strat_cards)

# ===================================================== Disease
SP = R['disease_panel']
SPV = SP['vars']


def disease_card(col, outcome, pct=False):
    blk = SPV.get(col, {}).get(outcome)
    if not blk or 'levels' not in blk:
        return None
    v = SPV[col]
    vals = {k: ([x * 100 for x in blk['values'][k]] if pct else blk['values'][k])
            for k in blk['levels']}
    kw = dict(unit='% of cells' if pct else U,
              ylab=f'% of cells expressing {T}' if pct else f'{T}, {LU}')
    if pct:
        kw.update(ylo=0, yhi=100, raw=True)
    med = blk.get('median_tmm')
    title = v['label'] + ('' if not pct else ' — positive-cell fraction')
    return card(
        title,
        bs(vals, blk['levels'], **kw)
        + details('Table view',
                  tbl(['Level', 'n',
                       'Median % of cells' if pct else f'Median {U}'],
                      [[k, blk['counts'][k],
                        fm(100 * blk['median_log'][k], 2) if pct else fm(med[k])]
                       for k in blk['levels']])),
        cap(cohort=f"{blk['n']} patients with this recorded",
            unit='% of malignant cells' if pct else LU, test=blk['test'],
            statistic=(f"{blk['effect_name']} = {fm(blk.get('effect'), 3)}, "
                       f"{peq(blk['p'])}"
                       + (f", q = {pv(v.get('q'))}" if not pct and v.get('q') is not None else '')),
            correction=('BH across this disease panel'
                        + ('; also in the pre-specified 27-variable family'
                           if v.get('corrected_in_family') else ' — post-hoc')),
            note=(f"levels in ascending disease order, not median order; "
                  f"read from <code>{esc(v['source'])}</code>")),
        tight=True)


EXPR_ORDER = ['stage', 'dyscrasia', 'dyscrasia_mm',
              'amyloid', 'emd', 'advanced']
expr_cards = [c for c in (disease_card(k, 'expression') for k in EXPR_ORDER) if c]
pct_cards = [c for c in (disease_card(k, 'positive_fraction', pct=True)
                         for k in ['stage', 'dyscrasia']) if c]

# continuous: time from diagnosis
tfd = SPV.get('time_from_dx', {}).get('expression')
tfd_card = card(
    SPV['time_from_dx']['label'],
    V.scatter(tfd['points'], 'years since diagnosis', f'{T}, {LU}', W=470)
    + details('Table view',
              tbl(['Quantity', 'Value'],
                  [['n', tfd['n']], ['Spearman rho', fm(tfd['effect'], 3)],
                   ['p', pv(tfd['p'])], ['q', pv(SPV['time_from_dx'].get('q'))]])),
    cap(cohort=f"{tfd['n']} patients with a diagnosis date", unit=LU,
        test='Spearman', statistic=f"rho = {fm(tfd['effect'], 3)}, {peq(tfd['p'])}",
        correction='BH across this disease panel — post-hoc',
        note=f"read from <code>{esc(SPV['time_from_dx']['source'])}</code>"),
    tight=True) if tfd else None

cc = SP['concordance']
mism = cc['mismatched']
concord = card(
    'The two staging columns disagree',
    tbl(['In <code>Plasma cell dyscrasia</code>', 'Counted by <code>Disease Stage</code> as', 'n'],
        [[m['dyscrasia'], m['counted_as'], m['n']] for m in mism])
    + details('Table view — full concordance',
              tbl(['Plasma cell dyscrasia', 'Disease Stage', 'n'],
                  [[r['dyscrasia'], r['stage'], r['n']] for r in cc['table']])),
    cap(cohort=f"{cc['n']} patients with both columns recorded",
        unit='patient counts',
        statistic=(f"{SP['n_non_myeloma']} patients without myeloma are filed "
                   f"under a myeloma stage"),
        note=esc(cc['note'])))

trend_rows = [[k, ' → '.join(v['order']), fm(v['rho'], 3), pv(v['p']), v['n']]
              for k, v in SP['trend'].items()]
trend_card = card(
    'Trend along the trajectory, and every pair',
    tbl(['Variable', 'Order tested', 'Spearman rho', 'p', 'n'], trend_rows)
    + details('Table view — all pairwise comparisons',
              tbl(['A', 'B', 'n A', 'n B', f'Median A ({U})', f'Median B ({U})',
                   'log₂FC', "Cliff's delta", 'p', 'q'],
                  [[r['a'], r['b'], r['n_a'], r['n_b'], fm(r['median_a']),
                    fm(r['median_b']), fm(r['log2fc'], 2),
                    fm(r['cliffs_delta'], 3), pv(r['p']), pv(r['q'])]
                   for r in SP['pairwise']])),
    cap(cohort='patients with the variable recorded', unit=LU,
        test='Spearman on the ordered rank; Mann-Whitney per pair',
        statistic=' ; '.join(f"{k}: rho {fm(v['rho'], 3)} ({peq(v['p'])})"
                             for k, v in SP['trend'].items()),
        correction='BH within the pairwise set only', note=esc(SP['pairwise_note'])))

skipped = [[v.get('label', k), f"<code>{esc(v.get('source', k))}</code>",
            v.get('skipped', ''), v.get('n', '')]
           for k, v in SPV.items() if 'skipped' in v]
summary = card(
    'Every disease descriptor in the annotation',
    V.barh([(SPV[k]['label'], -_m.log10(max(SPV[k]['q'], 1e-40)),
             f"{SPV[k]['label']} ({SPV[k]['source']}): q = {pv(SPV[k]['q'])}, "
             f"{peq(SPV[k]['expression']['p'])}, n = {SPV[k]['expression']['n']}",
             'var(--s1)' if SPV[k]['q'] < 0.05 else 'var(--grey)')
            for k in sorted((k for k in SPV if SPV[k].get('q') is not None),
                            key=lambda k: (SPV[k]['q'], k))],
           '−log₁₀ FDR q-value', ref=-_m.log10(0.05), reflab='FDR 0.05',
           lmargin=280, W=700)
    + details('Table view — every descriptor and its source column',
              tbl(['Descriptor', 'Source column in .obs', 'n', 'Test', 'p', 'q',
                   'Effect'],
                  [[SPV[k]['label'], f"<code>{esc(SPV[k]['source'])}</code>",
                    SPV[k]['expression']['n'], SPV[k]['expression']['test'],
                    pv(SPV[k]['expression']['p']), pv(SPV[k]['q']),
                    f"{SPV[k]['expression']['effect_name']} = "
                    f"{fm(SPV[k]['expression'].get('effect'), 3)}"]
                   for k in sorted((k for k in SPV if SPV[k].get('q') is not None),
                                   key=lambda k: (SPV[k]['q'], k))])
              + (details('Skipped', tbl(['Descriptor', 'Source', 'Reason', 'n'],
                                        skipped)) if skipped else '')),
    cap(cohort=f"{NPAT} patients; each descriptor uses the patients it covers",
        unit=LU, test='Mann-Whitney U / Kruskal-Wallis / Spearman',
        statistic=f"{sum(1 for k in SPV if (SPV[k].get('q') or 1) < 0.05)} of "
                  f"{SP['family_size']} at q &lt; 0.05",
        correction=esc(SP['correction']), note=esc(SP['note'])))

section('Disease', f'{T} across the disease trajectory',
        [summary, concord,
         f'<div class="grid2">{"".join(expr_cards)}</div>']
        + ([tfd_card] if tfd_card else [])
        + [f'<div class="grid2">{"".join(pct_cards)}</div>', trend_card])

# ===================================================== Response panel
RPB = R['response_panel']
rpv = {k: v for k, v in RPB['vars'].items() if v.get('q') is not None}
rp_order = [c for c, _, _ in __import__('mars_fcrl2_common').RESPONSE_PANEL if c in rpv]
rp_cards = []
for c in rp_order:
    v = rpv[c]
    pts = {k: v['values'][k] for k in v['levels']}
    rp_cards.append(card(
        v['label'],
        bs(pts, v['levels'], unit=U, ylab=f'{T}, {LU}'),
        cap(cohort=f"{v['n']} patients", unit=LU, test=v['test'],
            statistic=f"{v['effect_name']} = {fm(v.get('effect'), 3)}, "
                      f"{peq(v['p'])}, q = {pv(v['q'])}",
            note=src_note(v)),
        tight=True))
rp_skipped = [[v.get('label', k), f"<code>{esc(v.get('source', k))}</code>",
               v.get('skipped', ''), v.get('n', '')]
              for k, v in RPB['vars'].items() if 'skipped' in v]
rp_summary = card(
    'Every response definition, ranked',
    V.barh([(rpv[c]['label'], -_m.log10(max(rpv[c]['q'], 1e-40)),
             f"{rpv[c]['label']} ({rpv[c]['source']}): q = {pv(rpv[c]['q'])}, "
             f"{peq(rpv[c]['p'])}, n = {rpv[c]['n']}",
             'var(--s1)' if rpv[c]['q'] < 0.05 else 'var(--grey)')
            for c in sorted(rp_order, key=lambda c: rpv[c]['q'])],
           '−log₁₀ FDR q-value', ref=-_m.log10(0.05), reflab='FDR 0.05',
           lmargin=250, W=680)
    + details('Table view — every response definition and its source column',
              tbl(['Definition', 'Source column in .obs', 'n', 'Levels', 'Test',
                   'p', 'q', 'Effect', f'Group medians ({U})'],
                  [[rpv[c]['label'], f"<code>{esc(rpv[c]['source'])}</code>",
                    rpv[c]['n'], ' / '.join(rpv[c]['levels']), rpv[c]['test'],
                    pv(rpv[c]['p']), pv(rpv[c]['q']),
                    f"{rpv[c]['effect_name']} = {fm(rpv[c].get('effect'), 3)}",
                    ' / '.join(f"{kk}: {fm(x)}" for kk, x
                               in (rpv[c].get('median_tmm') or {}).items())]
                   for c in sorted(rp_order, key=lambda c: rpv[c]['q'])])
              + (details('Definitions skipped',
                         tbl(['Definition', 'Source column', 'Reason', 'n'],
                             rp_skipped)) if rp_skipped else '')),
    cap(cohort=f"{NPAT} patients; each definition uses only the patients it covers",
        unit=LU, test='Mann-Whitney U / Kruskal-Wallis',
        statistic=f"{sum(1 for c in rp_order if rpv[c]['q'] < 0.05)} of "
                  f"{RPB['family_size']} at q &lt; 0.05",
        correction=esc(RPB['correction']), note=esc(RPB['note'])))
section('Response', f'{T} against every response definition in the annotation',
        [rp_summary, f'<div class="grid2">{"".join(rp_cards)}</div>'])

# ===================================================== Deconfounding
H = DC['hp_x_prolif']
cells = H['cells']
ma, mi = H['model_additive'], H['model_interaction']
cell_pts = {k.replace('HP=', 'HP ').replace(' / prolif=', ' · prolif '): v['values']
            for k, v in cells.items()}
cell_order = list(cell_pts.keys())

Q = DC['chr1q_dosage']
dp = Q['dosage_panel']
nul = Q['random_null']
PCOL = {'target': 'var(--s2)', '1q (same chromosome arm)': 'var(--s1)',
        'control (other chromosomes)': 'var(--grey)'}
bar_items = []
for pn in ['target', '1q (same chromosome arm)', 'control (other chromosomes)']:
    for r in sorted([x for x in dp if x['panel'] == pn],
                    key=lambda x: -(x['mean_log2fc'] or 0)):
        bar_items.append((r['gene'] + (' †' if r['degenerate_zero_median'] else ''),
                          r['mean_log2fc'],
                          f"{r['gene']} ({pn}): mean log2FC {fm(r['mean_log2fc'], 3)}, "
                          f"q = {pv(r['q'])}", PCOL[pn]))

hp_split = []
for k, v in Q['by_hp'].items():
    hp_split.append((f'{k} · 1q amplified', v['values_ampl'], v['n_ampl']))
    hp_split.append((f'{k} · 1q neutral', v['values_neutral'], v['n_neutral']))
hp_pts = {a: b for a, b, _ in hp_split}

BC = DC['bcell_vs_contamination']
lin = BC['lineage']
avail = [(k, v) for k, v in lin.items() if v.get('score_rho') is not None]
pb = BC['partial_B_given_other_lineages']

section('Deconfounding', 'Do the associations survive their confounders?', [
    card('HP × proliferation',
         boxstrip(cell_pts, cell_order, unit=U, ylab=f'{T}, {LU}', W=560, H=470)
         + details('Table view — stratified tests and models',
                   tbl(['Cell', 'n', f'Median {U}'],
                       [[k, v['n'], fm(v['median_tmm'])] for k, v in cells.items()])
                   + details('Each variable within strata of the other',
                             tbl(['Comparison', 'n', 'p', "Cliff's delta", f'Medians ({U})'],
                                 [[k, v['n'], pv(v['p']), fm(v['cliffs_delta'], 3),
                                   ' / '.join(f'{kk}: {fm(x)}'
                                              for kk, x in v['medians_tmm'].items())]
                                  for k, v in H['stratified'].items()]))
                   + details('Rank models',
                             tbl(['Model', 'Term', 'Coefficient', 'p'],
                                 [['additive', k, fm(t['coef'], 4), pv(t['p'])]
                                  for k, t in ma['terms'].items()]
                                 + [['interaction', k, fm(t['coef'], 4), pv(t['p'])]
                                    for k, t in mi['terms'].items()]))),
         cap(cohort=f"{H['n']} patients with both variables", unit=LU,
             test='Mann-Whitney within strata; OLS on ranks for the two-way model',
             statistic=(f"the two variables are themselves associated "
                        f"(chi-square {peq(H['association_between_them']['p'])}, "
                        f"Cramér's V = {fm(H['association_between_them']['cramers_v'], 3)}); "
                        f"additive model HP {peq(ma['terms']['hp_b']['p'])}, "
                        f"proliferation {peq(ma['terms']['pr_b']['p'])}; "
                        f"interaction {peq(mi['interaction_p'])}"),
             correction='none', note=esc(DC['meta']['status']))),

    (lambda TW: card(
        'HP × proliferation × chr1q, all three crossed',
        boxstrip({k: TW['cells'][k]['values'] for k in TW['order']}, TW['order'],
                 unit=U, ylab=f'{T}, {LU}', W=760, H=430, brackets=False)
        + details('Table view — cells, 1q within each stratum, and the model',
                  tbl(['Cell', 'n', f'Median {U}', f'Q1–Q3 ({LU})'],
                      [[k, TW['cells'][k]['n'], fm(TW['cells'][k]['median_tmm']),
                        f"{fm(TW['cells'][k]['q25'], 2)}–{fm(TW['cells'][k]['q75'], 2)}"]
                       for k in TW['order']])
                  + (tbl(['Cell dropped (n &lt; 3)', 'n'],
                         [[c['cell'], c['n']] for c in TW['small_cells']])
                     if TW['small_cells'] else '')
                  + details('Does 1q still separate inside each HP × proliferation cell?',
                            tbl(['Stratum', 'n ampl', 'n neutral', f'Median ampl ({U})',
                                 f'Median neutral ({U})', 'log₂FC', "Cliff's delta", 'p'],
                                [[k, v['n_ampl'], v['n_neutral'], fm(v['median_ampl']),
                                  fm(v['median_neutral']), fm(v['log2fc'], 2),
                                  fm(v['cliffs_delta'], 3), pv(v['p'])]
                                 for k, v in TW.get('q_within', {}).items()]))
                  + details('Additive rank model, all three terms',
                            tbl(['Term', 'Coefficient', 'p'],
                                [[k, fm(t['coef'], 4), pv(t['p'])]
                                 for k, t in TW['model_additive']['terms'].items()]))),
        cap(cohort=f"{TW['n']} patients with all three variables recorded",
            unit=LU, test='Kruskal-Wallis across the cells; Mann-Whitney within strata',
            statistic=(f"omnibus {TW['omnibus']['test']}: "
                       f"{peq(TW['omnibus']['p'])}, epsilon-squared = "
                       f"{fm(TW['omnibus']['epsilon_sq'], 3)} across "
                       f"{TW['omnibus']['k']} cells; additive model "
                       + ', '.join(f"{k} {peq(t['p'])}" for k, t in
                                   TW['model_additive']['terms'].items() if k != 'Intercept')),
            correction='none — post-hoc',
            note=esc(TW['note']) + ' ' + esc(TW['dropped']))))(DC['hp_x_prolif_x_1q']),

    card('chr1q amplification: gene dosage or confounding?',
         legend([(T, 'var(--s2)'), ('other genes on 1q', 'var(--s1)'),
                 ('controls on other chromosomes', 'var(--grey)')])
         + V.barh(bar_items, 'mean log₂ fold-change, chr1q amplified vs neutral',
                  diverging=True, lmargin=140, W=620)
         + (f'<p class="cap">† median is zero in both arms, so a median-based '
            f'fold-change is undefined: {esc(", ".join(Q["degenerate"]))}. '
            f'Bars are mean-based throughout.</p>' if Q['degenerate'] else '')
         + details('Table view — per-gene dosage effect',
                   tbl(['Gene', 'Panel', 'n ampl', 'n neutral', 'Median ampl',
                        'Median neutral', 'Mean log₂FC', 'p', 'q'],
                       [[r['gene'], r['panel'], r['n_ampl'], r['n_neutral'],
                         fm(r['median_ampl_tmm']), fm(r['median_neutral_tmm']),
                         fm(r['mean_log2fc'], 3), pv(r['p']), pv(r['q'])] for r in dp])
                   + details('Genome-wide null',
                             tbl(['Quantity', 'Value'], [
                                 ['Random off-1q genes tested', nul['n_genes']],
                                 ['Null median log₂FC', fm(nul['median'], 3)],
                                 ['Null 5th–95th percentile',
                                  f"{fm(nul['q05'], 3)} to {fm(nul['q95'], 3)}"],
                                 [f'{T} mean log₂FC', fm(nul['target_mean_log2fc'], 3)],
                                 [f'{T} percentile within the null',
                                  fm(nul['target_percentile_in_null'], 1)],
                                 ['Median log₂FC, genes on 1q',
                                  fm(Q['summary']['median_log2fc_1q'], 3)],
                                 ['Median log₂FC, named controls',
                                  fm(Q['summary']['median_log2fc_control'], 3)]]))),
         cap(cohort=f"{Q['n']} patients with a chr1q call (amplified vs neutral; "
                    f"deletion n &lt; 5 excluded)", unit=LU,
             test='Mann-Whitney U per gene',
             statistic=(f"{T} mean log₂FC = {fm(nul['target_mean_log2fc'], 3)}, at the "
                        f"{fm(nul['target_percentile_in_null'], 1)} percentile of "
                        f"{nul['n_genes']} random off-1q genes; 1q panel median "
                        f"{fm(Q['summary']['median_log2fc_1q'], 3)} vs null median "
                        f"{fm(Q['summary']['median_log2fc_random_null'], 3)}"),
             correction='BH within this gene panel', note=esc(DC['meta']['status']))),

    card(f'{T} by chr1q status, split on HP',
         boxstrip(hp_pts, list(hp_pts.keys()), unit=U, ylab=f'{T}, {LU}', W=560, H=470)
         + details('Table view',
                   tbl(['Stratum', 'n ampl', 'n neutral', 'Mean log₂FC',
                        "Cliff's delta", 'p'],
                       [[k, v['n_ampl'], v['n_neutral'], fm(v['mean_log2fc'], 3),
                         fm(v['cliffs_delta'], 3), pv(v['p'])]
                        for k, v in Q['by_hp'].items()])),
         cap(cohort='patients with both a chr1q call and a HP call',
             unit=LU, test='Mann-Whitney U within each HP stratum',
             statistic=' ; '.join(f"{k}: log₂FC {fm(v['mean_log2fc'], 3)}, {peq(v['p'])}"
                                  for k, v in Q['by_hp'].items()),
             correction='none — post-hoc')),

    card('Lineage scores: B-cell signal versus gate contamination',
         V.barh([(f"{k} · {v['n_genes']} genes", v['score_rho'],
                  f"{k}: rho = {fm(v['score_rho'], 3)}, {peq(v['score_p'])}",
                  'var(--s1)' if k == 'B' else 'var(--grey)') for k, v in avail],
                f'Spearman rho with {T}', diverging=True, lmargin=170, W=620)
         + V.scatter(list(zip(lin['B']['score_values'], BC['target_values'])),
                     f'B-cell lineage score, {LU}', f'{T}, {LU}', W=470)
         + details('Table view — per-gene correlations by lineage',
                   ''.join(details(f"{k} · {v['n_genes']} genes",
                                   tbl(['Gene', 'rho', 'p'],
                                       [[g['gene'], fm(g['rho'], 3), pv(g['p'])]
                                        for g in v['genes']])
                                   + (f"<p class='cap'>absent from the matrix: "
                                      f"{esc(', '.join(v['absent']))}</p>"
                                      if v['absent'] else ''))
                           for k, v in lin.items())
                   + tbl(['Quantity', 'Value'],
                         [['Partial rho, B score given all other lineage scores',
                           fm(pb.get('rho'), 3)],
                          ['p', pv(pb.get('p'))], ['n', pb.get('n')]])),
         cap(cohort=COH, unit=LU,
             test='Spearman on mean lineage scores; partial correlation via OLS residuals',
             statistic=(f"B rho = {fm(lin['B']['score_rho'], 3)} "
                        f"({peq(lin['B']['score_p'])}); T {fm(lin['T']['score_rho'], 3)}, "
                        f"myeloid {fm(lin['Myeloid']['score_rho'], 3)}, "
                        f"NK {fm(lin['NK']['score_rho'], 3)}; partial B rho = "
                        f"{fm(pb.get('rho'), 3)}, {peq(pb.get('p'))}"),
             correction='none — post-hoc', note=esc(BC['note']))),
])

# ===================================================== Correlation
C = R['correlation']
nm = sorted([r for r in C['named'] if r['rho'] is not None], key=lambda r: -r['rho'])
PANC = {'target': 'var(--s1)', 'FCRL family': 'var(--s2)',
        'contamination': 'var(--grey)', 'plasma cell': 'var(--s3)'}
TW = C['transcriptome']
rb = C['ribosomal_check']

section('Correlation', f'What {T} travels with', [
    card(f'{T} correlation with named genes',
         legend([('Comparator target', 'var(--s1)'), ('FCRL family', 'var(--s2)'),
                 ('Plasma-cell marker', 'var(--s3)'),
                 ('Contamination marker', 'var(--grey)')])
         + V.barh([(r['gene'], r['rho'],
                    f"{r['gene']} ({r['panel']}): rho = {fm(r['rho'], 3)}, "
                    f"q = {pv(r['q'])}, n = {r['n']}", PANC.get(r['panel']))
                   for r in nm], 'Spearman rho', diverging=True, lmargin=110, W=620)
         + details('Table view — named-gene correlations',
                   tbl(['Gene', 'Panel', 'rho', 'p', 'q', 'n'],
                       [[r['gene'], r['panel'], fm(r['rho'], 3), pv(r['p']),
                         pv(r['q']), r['n']] for r in nm])),
         cap(cohort=COH, unit=LU, test='Spearman',
             statistic=f"strongest {nm[0]['gene']} rho = {fm(nm[0]['rho'], 3)}",
             correction=esc(C['named_note']))),

    card(f'{T} against each comparator target, one point per patient',
         V.legend([('HP\u2212', 'var(--s1)'), ('HP+', 'var(--s2)'),
                   ('no HP call', 'var(--grey)')])
         + '<div class="grid2">' + ''.join(
             card(f'{T} vs {g}',
                  V.scatter_pair(P['points'], P['hp'], T, g, cut=P['cut'],
                                 unit=U, W=400),
                  cap(cohort=f"{P['n']} patients", unit=LU, test='Spearman',
                      statistic=(f"rho = {fm(P['rho'], 3)}, {peq(P['p'])}, "
                                 f"q = {pv(P['q'])}; Pearson r = "
                                 f"{fm(P['pearson_r'], 3)}"),
                      note=(f"medians {fm(P['median_target'])} vs "
                            f"{fm(P['median_other'])} {U}; "
                            f"{P['quadrants']['both_positive']} patients above the "
                            f"{fm(P['cut'])} {U} cut for both, "
                            f"{P['quadrants']['neither']} for neither")),
                  tight=True)
             for g, P in C['pairs'].items()) + '</div>'
         + details('Table view — correlation and co-positivity quadrants',
                   tbl([f'{T} vs', 'n', 'Spearman rho', 'p', 'q', 'Pearson r',
                        f'Median {T}', 'Median other'],
                       [[g, P['n'], fm(P['rho'], 3), pv(P['p']), pv(P['q']),
                         fm(P['pearson_r'], 3), fm(P['median_target']),
                         fm(P['median_other'])] for g, P in C['pairs'].items()])
                   + tbl(['Pair', 'Both positive', f'{T} only', 'Other only',
                          'Neither', '% covered by either'],
                         [[f'{T} + {g}', P['quadrants']['both_positive'],
                           P['quadrants']['target_only'],
                           P['quadrants']['other_only'],
                           P['quadrants']['neither'],
                           fm(P['quadrants']['pct_covered']) + '%']
                          for g, P in C['pairs'].items()])),
         cap(cohort=COH, unit=LU, test='Spearman; Pearson alongside',
             statistic=' · '.join(f"{g} rho {fm(P['rho'], 3)} ({peq(P['p'])})"
                                  for g, P in C['pairs'].items()),
             correction='BH across these three pairs only',
             note=esc(C['pairs_note']))),

    (lambda HM: card(
        f'{T} and its ten strongest positive and negative correlates',
        V.div_legend(1.0, 'ρ')
        + V.heatmap(HM['genes'], HM['rho'], HM['q'], highlight={T})
        + details('Table view — every pair in the matrix',
                  tbl(['Gene A', 'Gene B', 'rho', 'q'],
                      [[HM['genes'][i], HM['genes'][j],
                        fm(HM['rho'][i][j], 3), pv(HM['q'][i][j])]
                       for i in range(len(HM['genes']))
                       for j in range(i + 1, len(HM['genes']))])),
        cap(cohort=f"{HM['n_patients']} patients", unit=LU, test='Spearman',
            statistic=(f"{len(HM['genes'])} genes, "
                       f"{len(HM['genes']) * (len(HM['genes']) - 1) // 2} unique pairs; "
                       f"strongest off-diagonal |rho| = "
                       f"{fm(HM['max_abs_offdiag'], 3)}"),
            correction='BH across the off-diagonal pairs',
            note=esc(HM['order_note']) + ' ' + esc(HM['note']))))(C['heatmap']),

    card(f'Transcriptome-wide correlates of {T}',
         V.barh([(r['gene'], r['rho'], f"{r['gene']}: rho = {fm(r['rho'], 3)}, "
                                       f"q = {pv(r['q'])}", 'var(--s1)')
                 for r in TW['top_pos'][:20]]
                + [(r['gene'], r['rho'], f"{r['gene']}: rho = {fm(r['rho'], 3)}, "
                                         f"q = {pv(r['q'])}", 'var(--s2)')
                   for r in reversed(TW['top_neg'][:20])],
                'Spearman rho', diverging=True, lmargin=110, W=620, rowh=18)
         + details('Table view — top 40 positive and top 40 negative',
                   tbl(['Gene', 'rho', 'p', 'q'],
                       [[r['gene'], fm(r['rho'], 3), pv(r['p']), pv(r['q'])]
                        for r in TW['top_pos']])
                   + tbl(['Gene', 'rho', 'p', 'q'],
                         [[r['gene'], fm(r['rho'], 3), pv(r['p']), pv(r['q'])]
                          for r in TW['top_neg']])
                   + details('Ribosomal / compositional check',
                             tbl(['Quantity', 'Value'], [
                                 ['Ribosomal genes among the top 40 negative',
                                  f"{rb['n_ribo_in_top40_neg']} of 40"],
                                 ['Ribosomal genes among the top 40 positive',
                                  f"{rb['n_ribo_in_top40_pos']} of 40"],
                                 ['Ribosomal genes in the tested set',
                                  f"{rb['n_ribo_tested']} of {TW['n_genes_tested']:,}"],
                                 ['Expected in 40 by chance',
                                  fm(40 * rb['n_ribo_tested'] / TW['n_genes_tested'], 2)]]))),
         cap(cohort=COH, unit=LU, test='Spearman, gene by gene',
             statistic=f"{TW['n_genes_tested']:,} genes tested, "
                       f"{TW['n_sig_q05']:,} at q &lt; 0.05",
             correction='BH across all tested genes',
             note=f"gene filter: {esc(TW['filter'])}")),
])

# ===================================================== Coverage
CV = R['coverage']
sing = CV['single']
resc = CV.get('gprc5d_negative_rescue', {})
section('Coverage', 'Single-target and combination coverage', [
    card(f'Patients covered at the {fm(CUT)} {U} cut',
         V.barh([(g, sing[g], f'{g}: {fm(sing[g])}% of patients above '
                              f'{fm(CUT)} {U}',
                  'var(--s2)' if g == T else 'var(--s1)')
                 for g in sorted(sing, key=lambda g: -sing[g])],
                f'% of patients above {fm(CUT)} {U}', lmargin=120, W=620)
         + details('Table view — coverage and pairwise union',
                   tbl(['Target', '% patients above cut'],
                       [[g, fm(sing[g]) + '%'] for g in sorted(sing, key=lambda g: -sing[g])])
                   + tbl(['Combination', 'Value'],
                         [[k, fm(v) + ('%' if not str(k).startswith('n ') else '')]
                          for k, v in CV['pairs'].items()])),
         cap(cohort=COH, unit=U,
             statistic=f"{T} alone covers {fm(sing[T])}%",
             note=esc(CV['note']))),

    card('Who rescues the GPRC5D-negative patients',
         V.barh([(g, v, f'{g}: {fm(v)}% of the {CV.get("n_gprc5d_negative")} '
                        f'GPRC5D-negative patients',
                  'var(--s2)' if g == T else 'var(--s1)')
                 for g, v in sorted(resc.items(), key=lambda kv: -kv[1])],
                f'% of GPRC5D-negative patients covered', lmargin=120, W=620)
         + details('Table view — rescue of GPRC5D-negative patients',
                   tbl(['Target', 'n GPRC5D-negative', '% of them covered',
                        '% of the whole cohort covered'],
                       [[g, CV.get('n_gprc5d_negative'), fm(v) + '%', fm(sing[g]) + '%']
                        for g, v in sorted(resc.items(), key=lambda kv: -kv[1])])),
         cap(cohort=f"the {CV.get('n_gprc5d_negative')} patients below the cut for GPRC5D",
             unit=U,
             statistic=f"{fm(resc.get(T))}% are {T}-positive; best alternative "
                       f"{max(resc, key=resc.get)} at {fm(max(resc.values()))}%")),
])

# ===================================================== Positive fraction
pfo = sorted(PF['panel'], key=lambda g: -PF['panel'][g]['median'])
pf_pts = {g: [x * 100 for x in PF['values'][g]] for g in pfo}
ve = PF['vs_expression']
cpmb, tmmb = ve['CPM'], ve['TMM-CPM']
pfg = {k: v for k, v in PF['groups'].items() if v.get('q') is not None}
srt2 = sorted(pfg.items(), key=lambda kv: kv[1]['q'])

section('Single-cell resolution',
        'How many malignant cells express each target', [
    card('Fraction of malignant cells expressing each target',
         boxstrip(pf_pts, pfo, unit='% of cells', ylab='% of malignant cells positive',
                  W=640, H=470, highlight={T}, brackets=False,
                  ylo=0, yhi=100, raw=True)
         + details('Table view — positive-cell fraction by gene',
                   tbl(['Gene', 'Median %', 'Q1 %', 'Q3 %', 'Max %', 'n'],
                       [[g, fm(100 * PF['panel'][g]['median'], 1),
                         fm(100 * PF['panel'][g]['q25'], 1),
                         fm(100 * PF['panel'][g]['q75'], 1),
                         fm(100 * PF['panel'][g]['max'], 1), PF['panel'][g]['n']]
                        for g in pfo])
                   + tbl(['Depth variable', f'rho with {T} positive fraction', 'p', 'n'],
                         [[k, fm(v['rho'], 3), pv(v['p']), v['n']]
                          for k, v in PF['vs_depth'].items()])),
         cap(cohort=COH, unit='fraction of cells (psbulk_props)',
             test='Spearman for the depth checks',
             statistic=(f"{T} median {fm(100 * PF['panel'][T]['median'], 1)}% of cells; "
                        f"{PF['target_zero_patients']} patients at 0%; vs pseudobulk "
                        f"cells rho = {fm(PF['vs_depth']['cells']['rho'], 3)} "
                        f"({peq(PF['vs_depth']['cells']['p'])})"),
             note=esc(PF['note']))),

    card(f'{T} positive-cell fraction versus pseudobulk expression',
         V.scatter([[a * 100, b] for a, b in cpmb['points']],
                   f'% of malignant cells expressing {T}', 'log1p(CPM)',
                   groups=cpmb['platform'],
                   metas=[f'{c:,.0f} cells' for c in cpmb['cells']], W=520)
         + legend(list(zip(dict.fromkeys(cpmb['platform']), SER)))
         + details('Table view — correlation, and the same for every panel gene',
                   tbl(['Unit', 'Spearman rho', 'p', 'Pearson r', 'p', 'n'],
                       [[u, fm(ve[u]['rho'], 3), pv(ve[u]['p']),
                         fm(ve[u]['pearson_r'], 3), pv(ve[u]['pearson_p']), ve[u]['n']]
                        for u in ['CPM', 'TMM-CPM']])
                   + tbl(['Gene', 'rho vs CPM', 'p', f'rho vs {U}', 'p',
                          'Median positive fraction', 'Median CPM'],
                         [[g, fm(v['cpm_rho'], 3), pv(v['cpm_p']),
                           fm(v['tmm_rho'], 3), pv(v['tmm_p']),
                           fm(100 * v['median_prop'], 1) + '%', fm(v['median_cpm'])]
                          for g, v in sorted(PF['vs_expression_panel'].items(),
                                             key=lambda kv: -(kv[1]['cpm_rho'] or 0))])),
         cap(cohort=COH, unit='psbulk_props (x) versus log1p(CPM) (y)',
             test='Spearman and Pearson',
             statistic=(f"CPM rho = {fm(cpmb['rho'], 3)} ({peq(cpmb['p'])}), "
                        f"Pearson r = {fm(cpmb['pearson_r'], 3)}; "
                        f"{U} rho = {fm(tmmb['rho'], 3)} ({peq(tmmb['p'])})"),
             correction='none', note=esc(PF['vs_expression_note']))),

    card('The same group comparisons, on positive-cell fraction',
         '<div class="grid2">' + ''.join(
             card(v['label'],
                  bs({k: [x * 100 for x in v['values'][k]] for k in v['levels']},
                     v['levels'], unit='% of cells',
                     ylab=f'% of cells expressing {T}',
                     ylo=0, yhi=100, raw=True),
                  cap(cohort=f"{v['n']} patients", unit='% of malignant cells',
                      test=v['test'],
                      statistic=f"{v['effect_name']} = {fm(v.get('effect'), 3)}, "
                                f"{peq(v['p'])}, q = {pv(v['q'])}",
                      note=src_note(v)),
                  tight=True)
             for c in ['prolif', 'HP_call', 'arch', 'chr1q', 'response',
                       'triple_ref', 'stage']
             if (v := pfg.get(c)) and 'levels' in v) + '</div>'
         + details('Table view — positive-cell fraction by level',
                   tbl(['Variable', 'Source column', 'Level', 'n', 'Median % of cells'],
                       [[v['label'], f"<code>{esc(v.get('source', c))}</code>", k,
                         v['counts'][k], fm(100 * v['median_log'][k], 2)]
                        for c in ['prolif', 'HP_call', 'arch', 'chr1q', 'response',
                                  'triple_ref', 'stage']
                        if (v := pfg.get(c)) and 'levels' in v
                        for k in v['levels']])),
         cap(cohort=COH, unit='% of malignant cells with a non-zero count',
             test='Mann-Whitney U / Kruskal-Wallis',
             statistic='the same variables as the expression panels above, '
                       'read on cell fraction instead of pseudobulk level',
             correction='BH across the positive-fraction family',
             note=('depth-limited at MARS/SPID coverage — read as a relative '
                   'comparison between groups at equal depth'))),

    card('Positive-cell fraction across the same pre-specified family',
         V.barh([(v['label'], -_m.log10(max(v['q'], 1e-40)),
                  f"{v['label']}: q = {pv(v['q'])}, {peq(v['p'])}",
                  DOM.get(v['group'], 'var(--s1)')) for k, v in srt2],
                '−log₁₀ FDR q-value', ref=-_m.log10(0.05), reflab='FDR 0.05')
         + details('Table view — positive fraction by variable',
                   tbl(['Variable', 'n', 'Test', 'p', 'q', 'Effect'],
                       [[v['label'], v['n'], v['test'], pv(v['p']), pv(v['q']),
                         f"{v['effect_name']} = {fm(v.get('effect'), 3)}"]
                        for k, v in srt2])),
         cap(cohort=COH, unit='fraction of cells (psbulk_props)',
             test='Mann-Whitney U / Kruskal-Wallis / Spearman',
             statistic=f"{sum(1 for _, v in srt2 if v['q'] < 0.05)} of {len(srt2)} "
                       f"at q &lt; 0.05",
             correction='BH, as its own family', note=esc(PF['groups_note']))),
])

# ===================================================== Survival
S = R['survival']
SA = DC['survival_adjusted']
pfs = S.get('PFS', {})
surv_cards = []
if pfs.get('km'):
    dich = pfs['dichotomised']
    mx = pfs.get('dichotomised_mixture_cut')
    surv_cards.append(card(
        f'Progression-free survival by {T} status',
        V.km_plot(pfs['km'])
        + details('Table view — survival models',
                  tbl(['Model', 'n', 'events', 'HR', '95% CI', 'p'],
                      [[f'PFS, continuous {LU}', pfs['n'], pfs['events'],
                        fm(pfs['cox_continuous']['hr'], 3),
                        f"{fm(pfs['cox_continuous']['ci'][0], 3)}–"
                        f"{fm(pfs['cox_continuous']['ci'][1], 3)}",
                        pv(pfs['cox_continuous']['p'])]]
                      + ([[f'OS, continuous {LU}', S['OS']['n'], S['OS']['events'],
                           fm(S['OS']['cox_continuous']['hr'], 3),
                           f"{fm(S['OS']['cox_continuous']['ci'][0], 3)}–"
                           f"{fm(S['OS']['cox_continuous']['ci'][1], 3)}",
                           pv(S['OS']['cox_continuous']['p'])]]
                         if S.get('OS', {}).get('cox_continuous') else []))
                  + tbl(['Kaplan-Meier split', f'Cut ({U})', 'n above', 'n below',
                         'Events above', 'Events below', 'HR above vs below',
                         'Log-rank p'],
                        [[b['split'], fm(b['cut_tmm']), b['n_pos'], b['n_neg'],
                          b['events_pos'], b['events_neg'],
                          fm(b.get('hr_above_vs_below'), 3), pv(b['logrank_p'])]
                         for b in [dich] + ([mx] if mx else [])])
                  + details('Comparator targets, PFS, same model',
                            tbl(['Gene', 'HR per log1p unit', 'p', 'n'],
                                [[g, fm(v['hr'], 3), pv(v['p']), v['n']]
                                 for g, v in sorted(S['comparators_pfs'].items(),
                                                    key=lambda kv: kv[1]['hr'])]))),
        cap(cohort=f"{pfs['n']} patients with PFS, {pfs['events']} events", unit=LU,
            test='Cox proportional hazards; log-rank for the split',
            statistic=(f"HR = {fm(pfs['cox_continuous']['hr'], 3)} per log1p unit "
                       f"({peq(pfs['cox_continuous']['p'])}); median split at "
                       f"{fm(dich['cut_tmm'])} {U}, log-rank {peq(dich['logrank_p'])} "
                       f"({dich['n_pos']} above / {dich['n_neg']} below)"
                       + (f"; at the {fm(mx['cut_tmm'])} {U} mixture cut "
                          f"log-rank {peq(mx['logrank_p'])} "
                          f"({mx['n_pos']} / {mx['n_neg']})" if mx else '')),
            correction='none', note=esc(S['note']))))
if SA.get('models'):
    mods = [(k, v) for k, v in SA['models'].items() if 'terms' in v]
    surv_cards.append(card(
        f'{T} PFS hazard ratio under stepwise adjustment',
        V.barh([(k, v['terms']['fcrl2']['hr'],
                 f"{k}: HR = {fm(v['terms']['fcrl2']['hr'], 3)}, "
                 f"{peq(v['terms']['fcrl2']['p'])}, n = {v['n']}, {v['events']} events",
                 'var(--s1)' if v['terms']['fcrl2']['p'] < 0.05 else 'var(--grey)')
                for k, v in mods],
               f'{T} hazard ratio per log1p({U}) unit', ref=1.0, reflab='HR 1.0',
               lmargin=230, W=660)
        + details('Table view — every model, every term',
                  tbl(['Model', 'n', 'events', 'Term', 'HR', 'p'],
                      [[k, v['n'], v['events'], t, fm(tt['hr'], 3), pv(tt['p'])]
                       for k, v in mods for t, tt in v['terms'].items()])
                  + (tbl(['Reference', 'HR', 'p', 'n', 'events'],
                         [['proliferation-high alone',
                           fm(SA['proliferation_alone']['hr'], 3),
                           pv(SA['proliferation_alone']['p']),
                           SA['proliferation_alone']['n'],
                           SA['proliferation_alone']['events']]])
                     if SA.get('proliferation_alone') else '')),
        cap(cohort='patients with PFS and the adjusting variables recorded', unit=LU,
            test='Cox proportional hazards, ridge penalty 0.05',
            statistic=' ; '.join(f"{k}: HR {fm(v['terms']['fcrl2']['hr'], 3)} "
                                 f"({peq(v['terms']['fcrl2']['p'])})" for k, v in mods),
            correction='none — post-hoc', note=esc(SA['note']))))
if surv_cards:
    section('Survival', f'Is {T} prognostic?', surv_cards)

# ===================================================== Longitudinal
LO = R['longitudinal']
if LO.get('trajectories'):
    cd = LO['comparator_drift']
    section('Trajectories', f'{T} across repeat biopsies', [
        card(f'{T} first to last biopsy, one line per patient',
             legend([('lost ≥2-fold', 'var(--neg)'), ('stable', 'var(--grey)'),
                     ('gained ≥2-fold', 'var(--s1)')])
             + V.traj_plot(LO['trajectories'], unit=U, cut=CUT,
                           cutlab=f'positivity cut {fm(CUT)} {U}')
             + details('Table view — drift, and the same for the comparators',
                       tbl(['Quantity', 'Value'], [
                           ['Patients with repeat biopsies', LO['n_patients']],
                           ['Samples', LO['n_samples']],
                           ['Median log₂ fold-change, first to last',
                            fm(LO['log2fc']['median'], 3)],
                           ['Lost ≥2-fold', fm(LO['pct_drop_2fold'], 1) + '%'],
                           ['Gained ≥2-fold', fm(LO['pct_gain_2fold'], 1) + '%'],
                           ['Crossed below the positivity cut',
                            fm(LO['pct_cross_below_cut'], 1) + '%'],
                           ['Crossed above the positivity cut',
                            fm(LO['pct_cross_above_cut'], 1) + '%'],
                           ['Positive at first biopsy', LO['n_pos_at_first']],
                           ['Wilcoxon signed-rank, first vs last',
                            pv(LO['paired_test']['p']) if LO.get('paired_test') else '—']])
                       + tbl(['Gene', 'Median log₂FC', 'Lost ≥2-fold',
                              'Gained ≥2-fold', 'n'],
                             [[g, fm(v['median_log2fc'], 3),
                               fm(v['pct_drop_2fold'], 1) + '%',
                               fm(v['pct_gain_2fold'], 1) + '%', v['n']]
                              for g, v in cd.items()])
                       + details('Per-patient trajectories',
                                 tbl(['Patient', 'Biopsies', f'{U}', 'Positive fraction',
                                      'Cells', 'Platform'],
                                     [[t['patient'], ', '.join(fm(b, 0) for b in t['biopsy']),
                                       ' → '.join(fm(x) for x in t['tmm']),
                                       ' → '.join(fm(100 * x, 1) + '%' for x in t['props']),
                                       ' → '.join(fm(c, 0) for c in t['cells']),
                                       ', '.join(dict.fromkeys(t['platform']))]
                                      for t in LO['trajectories']]))),
             cap(cohort=f"{LO['n_patients']} patients with 2–3 biopsies "
                        f"({LO['n_samples']} samples)", unit=LU,
                 test='Wilcoxon signed-rank, first vs last biopsy',
                 statistic=(f"median log₂FC {fm(LO['log2fc']['median'], 3)}, "
                            f"{peq(LO['paired_test']['p']) if LO.get('paired_test') else '—'}; "
                            f"{fm(LO['pct_drop_2fold'], 0)}% lost ≥2-fold, "
                            f"{fm(LO['pct_cross_below_cut'], 0)}% crossed below the cut"),
                 correction='none', note=esc(LO['note']))),
    ])

# ===================================================== Platform sensitivity
BPn = R['by_platform']
# Order must be total, not just sorted by q: several variables share a q value,
# and building the candidate list from a set made the tie order depend on
# PYTHONHASHSEED, so the page differed byte-for-byte between runs on identical
# inputs. Iterate F (insertion-ordered from the JSON) and break ties by name.
_bp_cols = {c for b in BPn.values() for c in b['vars']}
pooled = sorted((c for c in F if c in _bp_cols),
                key=lambda c: (F[c].get('q', 1), c))
section('Sensitivity', 'Every core comparison repeated within each platform', [
    card('Pooled versus within-platform p-values',
         tbl(['Variable', 'Pooled p', 'Pooled q']
             + [f'{m} p · n={BPn[m]["n"]}' for m in BPn],
             [[F[c]['label'], pv(F[c]['p']), pv(F[c].get('q'))]
              + [pv(BPn[m]['vars'][c]['p']) if c in BPn[m]['vars'] else '—'
                 for m in BPn] for c in pooled])
         + details('Table view — full within-platform results',
                   tbl(['Platform', 'Variable', 'n', 'Test', 'p', 'Effect',
                        f'Medians ({U})'],
                       [[m, v['label'], v['n'], v['test'], pv(v['p']),
                         fm(v.get('effect'), 3),
                         ' / '.join(f'{k}: {fm(x)}'
                                    for k, x in (v.get('median_tmm') or {}).items())]
                        for m, blk in BPn.items() for c, v in blk['vars'].items()])
                   + tbl(['Platform', 'n', f'{T} median {U}'],
                         [[m, BPn[m]['n'], fm(BPn[m]['target']['median'])] for m in BPn])),
         cap(cohort=' / '.join(f'{m} n={BPn[m]["n"]}' for m in BPn), unit=LU,
             test='same test as the pooled analysis, run within each platform',
             statistic=f"{T} median "
                       f"{' vs '.join(fm(BPn[m]['target']['median']) for m in BPn)} {U}",
             correction='none — post-hoc', note=esc(R['by_platform_note']))),
])

# ===================================================== render
CSS = open(HERE / 'mars_fcrl2_style.css').read()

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

body = []
toc = []
for si, (eyebrow, heading, cards) in enumerate(SEC, 1):
    body.append(f'<p class="eyebrow" id="s{si}">{esc(eyebrow)}</p>'
                f'<h2>{esc(heading)}</h2>' + ''.join(cards))
    toc.append(f'<a href="#s{si}">{esc(heading)}</a>')

html_out = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{T} target profile — MARS/SPID malignant pseudobulk</title>
<style>{CSS}</style></head>
<body><div id="tt"></div><div class="wrap">
<header>
<div class="kicker">MARS-seq &amp; SPID · plate-based 3&#8242;-UMI · malignant plasma-cell pseudobulk · TMM-normalised</div>
<h1>{T} as a candidate immunotherapy target in multiple myeloma</h1>
<p class="sub">Figures-only edition. {NPAT} patients — the first available biopsy from
each — profiling {T} against four established or clinical-stage myeloma surface
targets and mapping its expression onto clinical, transcriptional and genomic
strata. Every card states its own cohort, unit, test and statistic; none states an
interpretation. Companion to the CoMMpass bulk edition.</p>
</header>
<nav class="toc">{''.join(toc)}</nav>
{''.join(body)}
<footer>Built by <code>mars_fcrl2_make_report.py</code> from
<code>mars_fcrl2_results.json</code> and <code>mars_fcrl2_deconfound_results.json</code>.
Unit is TMM-CPM recomputed from the <code>counts</code> layer, except the Benchmark
section, which uses plain CPM for cross-gene abundance. Transcript, not surface
protein. All associations are observational and exploratory.</footer>
</div><script>{JS}</script></body></html>'''

OUT.write_text(html_out)
print(f'wrote {OUT}  {OUT.stat().st_size:,} bytes  '
      f'({len(SEC)} sections, {sum(len(c) for _, _, c in SEC)} cards)')
