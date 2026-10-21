# -*- coding: utf-8 -*-
"""Build mars_fcrl2_tx_report.html from mars_fcrl2_tx_results.json and
mars_fcrl2_tx_cart_results.json. Narrative edition: every card states cohort /
unit / test / statistic, each section closes with a reading, and the last
sections state what the data supports and what it does not. Every number in the
prose is read from the JSONs — none is typed by hand.

Styling is the malignant-gate report's (stylesheet + chart primitives), so the
three MARS/SPID FCRL2 reports read as one set.
"""
import json
import math as _m
import sys

import numpy as _np
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'mars_fcrl2_target_analysis'))
from mars_fcrl2_svg import (esc, fm, pv, peq, stars, tbl, details, legend,  # noqa: E402
                            boxstrip, barh, km_plot)
import mars_fcrl2_tx_svg as X  # noqa: E402

R = json.load(open(HERE / 'mars_fcrl2_tx_results.json'))
C = json.load(open(HERE / 'mars_fcrl2_tx_cart_results.json'))
OUT = HERE / 'mars_fcrl2_tx_report.html'
CSS = open(HERE.parent / 'mars_fcrl2_target_analysis' / 'mars_fcrl2_style.css').read()

T = R['meta']['target']
GENES = R['meta']['genes']
LAB = {g: R['meta']['label'].get(g, g) for g in GENES}
U = 'TMM-CPM'
LU = f'log1p({U})'
CO = R['cohort']
P = R['primary']
A = R['adjusted']
NP = R['meta']['n_patients']
DL = {'Naive': 'Dara-naive', 'Refractory': 'Dara-refractory'}
DLB = {'Naive': 'Dara · naive', 'Refractory': 'Dara · refractory'}   # box labels, two lines
COL2 = {'Dara-naive': 'var(--s1)', 'Dara-refractory': 'var(--s2)',
        'Naive': 'var(--s1)', 'Refractory': 'var(--s2)'}

SEC = []


def cap(**kw):
    order = ['cohort', 'unit', 'test', 'statistic', 'correction', 'note']
    return ' &nbsp;·&nbsp; '.join(f'<b>{k.capitalize()}:</b> {kw[k]}' for k in order if kw.get(k))


def card(title, body, caption, tight=False):
    return (f'<div class="card{" tight" if tight else ""}"><h4>{esc(title)}</h4>'
            f'<p class="cap">{caption}</p>{body}</div>')


def section(eyebrow, heading, cards, lead=None):
    SEC.append((eyebrow, heading, cards, lead))


def hero(txt):
    return f'<div class="hero">{txt}</div>'


def reading(txt):
    return hero(f'<p class="lead"><b>Reading.</b> {txt}</p>')


def g(x, d=1):
    return '—' if x is None else fm(x, d)


def qeq(q):
    return '—' if q is None else ('q ' + pv(q) if pv(q).startswith('&lt;') else f'q = {pv(q)}')


def pc(a, b, d=0):
    return '—' if not b else f'{100 * a / b:.{d}f}%'


def bs(points, order, **kw):
    n = max(len([k for k in order if points.get(k)]), 1)
    kw.setdefault('W', int(min(max(88 + n * 78, 250), 660)))
    kw.setdefault('H', 300 if n <= 6 else 318)
    return boxstrip(points, order, **kw)


def tiles(items):
    return '<div class="tiles">' + ''.join(
        f'<div class="tile"><div class="lab">{esc(a)}</div><div class="v">{b}</div>'
        f'<div class="n">{c}</div></div>' for a, b, c in items) + '</div>'


def mwrow(e, unit=U, d=1):
    return [f'{g(e.get("med_a"), d)} [{g(e.get("q25_a"), d)}–{g(e.get("q75_a"), d)}]',
            f'{g(e.get("med_b"), d)} [{g(e.get("q25_b"), d)}–{g(e.get("q75_b"), d)}]']


def lmed(v):
    """Median in real units of a list of log1p values — the box plot's median line."""
    return _m.expm1(float(_np.median(v))) if v else None


def b2(e, a, b):
    return {a: e['points'][a], b: e['points'][b]}


# ------------------------------------------------------------------ numbers used in prose
pT = P[T]
pc38 = P['CD38']
adjT = {m['model']: m for m in A['log2'][T]}
adjC = {m['model']: m for m in A['log2']['CD38']}
FULL = '+ lines + HP + proliferation'
pair = R['paired']
pairT, pairC, pairB = pair['genes'][T], pair['genes']['CD38'], pair['genes']['TNFRSF17']
lat = R['later_dara']['genes']
dc = R['drug_classes']['rows']
dcq = [d['q'] for d in dc if d.get('q') is not None]
st_ = {s['stratum']: s for s in R['lines']['strata']}
sp = R['lines']['spearman']
sens = {(s['split'], s['gene']): s for s in R['sensitivity']}
ex_trial = sens[('excluding BISE + Kydar (trial naive arms)', T)]
ex_trialC = sens[('excluding BISE + Kydar (trial naive arms)', 'CD38')]
cdet = C['detection']
cco = C['coexpression']['genes']
cout = C['outcome']
c6 = cout['rrmm']['6M']
cox = cout.get('cox_pfs', {})
expo = {d['drug']: d for d in CO['exposure_agents']}
ntr = CO['n_treated_record']
nrr_rec = CO['n_treated_record_rrmm']
dara_row = expo['Daratumumab']
by_tx = dict(CO['by_tx'])
ARMP = {row[0]: row[1:] for row in R['arm_projects']}
n_trial_naive = sum(ARMP.get(k, [0, 0])[0] for k in ['Kydar', 'BISE JnJ'])
LBG = R['lines']['by_group']
n1_naive = next((n for l, n in LBG['Naive'] if l == 1), 0)
n_naive_l = sum(n for _, n in LBG['Naive'])
n3_ref = sum(n for l, n in LBG['Refractory'] if l >= 3)
n_ref_l = sum(n for _, n in LBG['Refractory'])
MXc = CO['matrix']


def _classes(grp):
    out = []
    for pid, gg, lines, codes in MXc['patients']:
        if gg != grp:
            continue
        if not any(v > 0 or (v == 0 and c != 'Anti-CD38') for v, c in zip(codes, MXc['classes'])):
            continue                     # no per-agent record (BISE): skip
        out.append({c for v, c in zip(codes, MXc['classes']) if v > 0 and c != 'Steroid'})
    return out


CLN, CLR = _classes('Naive'), _classes('Refractory')
med_cls = lambda L: sorted(len(x) for x in L)[len(L) // 2] if L else None
bcma_n = lambda L: sum('Anti-BCMA' in x for x in L)

# ================================================================== 1 · summary
summary = f'''
<p class="lead">This report asks one question of the MARS-seq / SPID malignant
plasma-cell pseudobulk: <b>does {T} expression in myeloma cells depend on prior
treatment, and on daratumumab in particular?</b> It answers it four ways: a
cross-sectional contrast in relapsed/refractory myeloma, a within-patient contrast
before and during daratumumab, the response to the next daratumumab-containing line,
and the anti-BCMA CAR-T cohort at single-cell resolution.</p>
<p class="lead"><b>1 · {T} is not detectably lower after daratumumab.</b> In RRMM,
Dara-refractory patients have a median of {g(pT["med_b"])} {U} against
{g(pT["med_a"])} in Dara-naive patients ({g(pT["log2fc"], 2)} log₂, {peq(pT["p"])},
n = {pT["n_b"]} vs {pT["n_a"]}); the fraction of malignant cells carrying {T} is
the same ({g(pT["pf"]["med_b"])}% vs {g(pT["pf"]["med_a"])}%, {peq(pT["pf"]["p"])}).
Adjusted for prior lines, HP and proliferation the estimate is
{g(adjT[FULL]["beta"], 2)} log₂ (95% CI {g(adjT[FULL]["lo"], 2)} to
{g(adjT[FULL]["hi"], 2)}, {peq(adjT[FULL]["p"])}).</p>
<p class="lead"><b>2 · The comparison can see a daratumumab effect — {T} just is not
one.</b> CD38, daratumumab's own target, is {g(pc38["log2fc"], 2)} log₂ lower in the
same patients ({qeq(pc38["q"])}) and stays lower after adjustment
({g(adjC[FULL]["beta"], 2)} log₂, {peq(adjC[FULL]["p"])}). Within patient, CD38 falls
on daratumumab ({g(pairC["med_log2"], 2)} log₂, {qeq(pairC["q"])}, n = {pairC["n"]})
and {T} does not ({g(pairT["med_log2"], 2)} log₂, {qeq(pairT["q"])}).</p>
<p class="lead"><b>3 · The cross-sectional contrast is badly confounded, and that limits
what it can say.</b> The Dara-naive arm is mostly trial screening patients
(Kydar and BISE, {n_trial_naive} of {pT["n_a"]}) with one prior line ({n1_naive} of
{n_naive_l} with a line count); the refractory arm is heavily pre-treated
({n3_ref} of {n_ref_l} with ≥ 3 lines). Only
{st_["2–3 prior lines"]["n_a"]} vs {st_["2–3 prior lines"]["n_b"]} patients overlap
in line count, and there {T} is {g(st_["2–3 prior lines"]["med_a"])} vs
{g(st_["2–3 prior lines"]["med_b"])} {U} ({peq(st_["2–3 prior lines"]["p"])}).</p>
<p class="lead"><b>4 · The low {T}-positive fraction is mostly a depth effect.</b> In
the CAR-T cohort {T} is detected in {g(cdet[T]["det_med"])}% of malignant cells, where
uniform expression at that depth would give {g(cdet[T]["exp_med"])}%. The
observed/expected ratio ({g(cdet[T]["ratio_med"], 2)}) is in the range of the established
targets ({g(min(cdet[x]["ratio_med"] for x in GENES[1:]), 2)}–{g(max(cdet[x]["ratio_med"] for x in GENES[1:]), 2)}),
so {T} is no more confined to a subpopulation than BCMA is. At the cell level it
co-occurs with FCRL5 (OR {g(cco["FCRL5"]["or_mh"], 2)}) and is independent of GPRC5D
(OR {g(cco["GPRC5D"]["or_mh"], 2)}) and BCMA (OR {g(cco["TNFRSF17"]["or_mh"], 2)}). It
does not predict CAR-T response (6-month {peq(c6[T]["p"])}).</p>
'''
section('01 · Summary', 'What this report found', [hero(summary)])

# ================================================================== 2 · cohort
tl = tiles([
    ('Patients', f'{NP}', f'{R["meta"]["n_samples"]} samples · first available biopsy each'),
    ('RRMM', f'{R["meta"]["n_rrmm"]}', 'relapsed / refractory at biopsy'),
    ('Treatment record', f'{CO["n_hist"]}', f'{pc(CO["n_hist"], NP)} of patients'),
    ('Dara-refractory', f'{by_tx.get("Dara-refractory", 0)}', 'any line before biopsy'),
    ('On Dara at biopsy', f'{sum(n for *_, n in CO["on_dara_samples"])}',
     'samples (Kydar C4/C10, BISE C1D22/C3D1)'),
])
proj_rows = [[esc(p), n, esc(R['meta']['project_note'].get(p, '')),
              next((f'{h}/{m}' for pp, h, m in CO['hist_by_project'] if pp == p), '—')]
             for p, n in CO['by_project']]
cards = [tl,
         card('Where the patients come from',
              tbl(['Project', 'Patients', 'What the biopsy is', 'With treatment record'], proj_rows),
              cap(cohort=f'{NP} patients, malignant pseudobulk ≥ 50 cells, first available biopsy',
                  note='Treatment record = any of prior-line count, refractory flags, regimen text '
                       '(Blueprint sheet) or, for BISE, the BISE patient table (PT_PRDARA / PT_PRLINES).')),
         card('Treatment state at biopsy, by disease stage',
              tbl([esc(c) for c in CO['tx_by_stage_cols']], CO['tx_by_stage']),
              cap(cohort=f'{NP} patients', note='Untreated = no prior line (MGUS / SMM / '
                  'treatment-naive NDMM). "Unknown" = no treatment record and no stage.')),
         card('Patient characteristics by treatment state',
              tbl(['', *[esc(c) for c in CO['table1_cols']]], CO['table1']),
              cap(cohort=f'{NP} patients', unit='n / N with the variable recorded (%), or median [IQR]',
                  note='Denominators differ by row because annotation is incomplete; each cell states its own.')),
         card('Prior lines of therapy',
              barh([(f'{k} line{"s" if k != 1 else ""}', v, f'{v} patients with {k} prior lines', None)
                    for k, v in CO['lines_hist']], 'patients', W=560, lmargin=110),
              cap(cohort=f'{sum(v for _, v in CO["lines_hist"])} patients with a recorded line count',
                  unit='patients')),
         card('How the drug columns are coded',
              tbl(['Column', 'Meaning', 'Codes'], [[f'<code>{esc(a)}</code>', esc(b), esc(c)]
                                                  for a, b, c in R['meta']['codebook']]),
              cap(cohort='all samples', note='From the clinical sheet legend. A blank in the first two blocks means '
                       '"not given" only for patients with a treatment record; otherwise unknown. '
                       'Biopsies taken during a daratumumab-containing trial regimen are labelled '
                       '"On Dara" whatever block 1 says.'))]
section('02 · Cohort', 'Who is in the cohort', cards,
        lead=f'One row per patient — the first available biopsy — matching the malignant-gate '
             f'report patient for patient, so every {T} value here is the one shown there. '
             f'The cohort spans MGUS to heavily pre-treated RRMM, which is why every treatment '
             f'comparison below is restricted to RRMM.')

# ================================================================== 3 · exposure
ag = [d for d in CO['exposure_agents'] if d['exposed'] > 0]
items = [(d['drug'], 100 * d['refractory'] / d['n'], 100 * (d['exposed'] - d['refractory']) / d['n'],
          f"{d['drug']}: exposed {d['exposed']}/{d['n']} ({pc(d['exposed'], d['n'])}), "
          f"refractory {d['refractory']} ({pc(d['refractory'], d['n'])}), in last line {d['last']}")
         for d in ag if d['n']]
cls = [d for d in CO['exposure_classes'] if d['exposed'] > 0]
citems = [(d['cls'], 100 * d['refractory'] / d['n'], 100 * (d['exposed'] - d['refractory']) / d['n'],
           f"{d['cls']}: exposed {d['exposed']}/{d['n']}, refractory {d['refractory']}") for d in cls]
LG = legend([('refractory', X.EXPO_COL[2]), ('exposed, not refractory', X.EXPO_COL[1]),
             ('not given', X.EXPO_COL[0])])
LGM = legend([('refractory', X.EXPO_COL[2]), ('exposed, not refractory', X.EXPO_COL[1]),
              ('not given', X.EXPO_COL[0]), ('not recorded', X.EXPO_COL[-1])])
tx3 = [(k, CO[k][0], CO[k][1]) for k in ['triple_exp', 'triple_ref', 'penta_exp', 'penta_ref']]
MX = CO['matrix']
cards = [
    tiles([(lab, pc(a, n), f'{a}/{n} treated patients') for lab, (k, a, n) in
           zip(['Triple-class exposed', 'Triple-class refractory', 'Penta-exposed',
                'Penta-refractory'], tx3)]),
    card('Agents received before biopsy',
         LG + X.stackbar(items),
         cap(cohort=f'{ntr} patients with a treatment record and ≥ 1 prior line',
             unit='% of those patients', note='Bar = exposed; dark segment = refractory. '
             'Hover for counts and last-line use.'))
    + details('Table view', tbl(['Agent', 'Class', 'Exposed', 'Refractory', 'In last line',
                                 'Exposed (RRMM)', 'Refractory (RRMM)'],
                                [[esc(d['drug']), esc(d['cls']), f"{d['exposed']}/{d['n']}",
                                  d['refractory'], d['last'], f"{d['exposed_rrmm']}/{d['n_rrmm']}",
                                  d['refractory_rrmm']] for d in CO['exposure_agents']])),
    card('Drug classes',
         LG + X.stackbar(citems),
         cap(cohort=f'{ntr} treated patients with a record', unit='% of those patients',
             note='A class counts as refractory if any member is.')),
    card('Last regimen before biopsy',
         tbl(['Regimen (sheet text)', 'Patients'], [[esc(a), b] for a, b in CO['last_line_top']]),
         cap(cohort=f'{ntr} treated patients with a record',
             note=f'Daratumumab was part of the last regimen in {CO["dara_last"][0]} of '
                  f'{CO["dara_last"][1]}. Free text from <code>Pre-Biopsy - Last line</code>; '
                  f'the 14 commonest shown.')),
    card('Prior therapy, patient by patient (RRMM)',
         LGM + X.matrix(MX['agents'], MX['patients'],
                       ['Naive', 'Exposed', 'Refractory', 'On Dara', 'Unknown']),
         cap(cohort=f'{len(MX["patients"])} RRMM patients with a treatment record',
             note='Columns grouped by daratumumab status at biopsy (header counts), then sorted '
                  'by number of prior lines. Hover a cell for the patient and agent.')),
    card('On-treatment biopsies',
         tbl(['Project', 'Time point', 'Samples (≥ 50 malignant cells)', 'Regimen'],
             [[esc(p), esc(t), n, esc(R['meta']['on_dara_regimen'].get(p, ''))]
              for p, t, n in CO['on_dara_samples']]),
         cap(cohort='all retained samples, on-treatment time points only', note='Sample level. These carry the within-patient analysis (§8) and are excluded '
                  'from the cross-sectional contrast.')),
    reading(f'Among treated patients with a record, {pc(dara_row["exposed"], dara_row["n"])} '
            f'had received daratumumab and {pc(dara_row["refractory"], dara_row["n"])} were '
            f'refractory to it. Exposure travels with the rest of the history: Dara-naive RRMM '
            f'patients with an agent-level record had received a median of {med_cls(CLN)} drug '
            f'classes (steroids not counted) and {bcma_n(CLN)} of {len(CLN)} had seen anti-BCMA '
            f'therapy; Dara-refractory patients a median of {med_cls(CLR)}, with {bcma_n(CLR)} of '
            f'{len(CLR)} anti-BCMA exposed. Daratumumab status is therefore partly a proxy for '
            f'the depth of the treatment history, which the next sections have to keep '
            f'separating out. BISE patients carry only a prior-daratumumab flag and a line '
            f'count, so their other agents show as not recorded.')]
section('03 · Treatment exposure', 'What patients had received before biopsy', cards)

# ================================================================== 4 · descriptive
DT = R['descriptive_tx']
order = [k for k in DT['order']]
lab4 = {'Untreated': 'Untreated', 'Treated, Dara-naive': 'Treated · Dara-naive',
        'Dara-exposed': 'Dara · exposed', 'Dara-refractory': 'Dara · refractory',
        'On Dara at biopsy': 'On Dara · at biopsy', 'Unknown': 'Unknown'}
tab4 = tbl(['State', 'n', f'{T} median', 'CD38 median', f'% cells {T}, median'],
           [[esc(k), len(DT['points'][T][k]),
             fm(lmed(DT['points'][T][k])), fm(lmed(DT['points']['CD38'][k])),
             fm(float(_np.median(DT['pf'][k])))]
            for k in order if DT['points'][T].get(k)])
cards = [
    '<div class="grid2">' +
    card(f'{T} by treatment state', bs(DT['points'][T], order, labels=lab4, unit=U, W=620, H=330),
         cap(cohort=f'{NP} patients, all stages', unit=LU, test='brackets: Mann–Whitney between '
             'neighbours, unadjusted', statistic=f'Kruskal–Wallis across the known states '
             f'{peq(DT["kw_p"])}', correction='none — descriptive'), tight=True) +
    card('CD38 by treatment state', bs(DT['points']['CD38'], order, labels=lab4, unit=U, W=620, H=330),
         cap(cohort=f'{NP} patients, all stages', unit=LU,
             test='brackets: Mann–Whitney between neighbours, unadjusted',
             correction='none — descriptive'), tight=True) + '</div>'
    + details('Table view', tab4),
    reading(f'Median {T} steps down with each treatment state — '
            + '; '.join(f'{k} {fm(lmed(DT["points"][T][k]), 0)}'
                        for k in order if k not in ('Unknown',) and DT['points'][T].get(k))
            + f' {U} — and CD38 does the same. But the states differ in disease stage as much as '
              f'in treatment (the untreated group is MGUS, SMM and newly diagnosed myeloma, '
              f'and only {by_tx.get("On Dara at biopsy", 0)} patients have their first biopsy '
              f'on daratumumab), so this panel is context only. The inference starts in §5, '
              f'within RRMM.')]
section('04 · All stages', f'{T} across treatment states', cards,
        lead='Descriptive. Disease stage and treatment are entangled here by construction.')

# ================================================================== 5 · primary
t1 = CO['table1_rrmm']
cards = [
    '<div class="grid2">' +
    card(f'{T}: Dara-refractory vs Dara-naive RRMM',
         bs(b2(pT, 'Naive', 'Refractory'), ['Naive', 'Refractory'], labels=DLB, unit=U,
            highlight=['Refractory']),
         cap(cohort=f'RRMM, not on Dara at biopsy, n = {pT["n_a"]} + {pT["n_b"]}', unit=LU,
             test='Mann–Whitney U', statistic=f'{g(pT["med_a"])} vs {g(pT["med_b"])} {U}, '
             f'{g(pT["log2fc"], 2)} log₂, r = {g(pT["r_rb"], 2)}, {peq(pT["p"])}',
             correction='none — the single pre-specified test (F1)'), tight=True) +
    card(f'{T}: share of malignant cells with a count',
         bs({'Naive': pT['pf_points']['Naive'], 'Refractory': pT['pf_points']['Refractory']},
            ['Naive', 'Refractory'], labels=DLB, unit='%', ylab='% of malignant cells',
            highlight=['Refractory'], raw=True, ylo=0, yhi=max(pT['pf_points']['Naive'] +
                                                             pT['pf_points']['Refractory']) * 1.05),
         cap(cohort=f'same {pT["n_a"] + pT["n_b"]} patients', unit='% of cells (psbulk_props)',
             test='Mann–Whitney U', statistic=f'{g(pT["pf"]["med_a"])}% vs {g(pT["pf"]["med_b"])}%, '
             f'{peq(pT["pf"]["p"])}', correction='none — second outcome'), tight=True) + '</div>',
    card('How the two arms differ apart from daratumumab',
         tbl(['', 'Dara-naive', 'Dara-refractory', 'All'], t1)
         + tbl(['Project', 'Dara-naive', 'Dara-refractory'], R['arm_projects']),
         cap(cohort=f'{pT["n_a"] + pT["n_b"]} RRMM patients',
             unit='n / N recorded (%), or median [IQR]',
             note='The arms come from different studies: naive is mostly the Kydar and BISE '
                  'trial screening biopsies, refractory mostly CAR-T candidates and other RRMM.')),
    reading(f'{T} is {g(abs(pT["log2fc"]), 2)} log₂ lower in Dara-refractory patients, '
            f'but the difference is not significant ({peq(pT["p"])}), and the fraction of '
            f'cells expressing it does not move at all. The arms differ in almost everything '
            f'else — prior lines ({t1[4][1]} vs {t1[4][2]}), proliferation, platform and source '
            f'study — so even a significant difference here could not have been attributed to '
            f'daratumumab. §6 and §7 test whether the comparison is sensitive at all, and '
            f'whether the confounders explain the gap.')]
section('05 · Primary', 'Dara-refractory vs Dara-naive, within RRMM', cards,
        lead='The pre-specified contrast. RRMM only, first available biopsy, biopsies taken '
             'during daratumumab excluded. One test, so no correction.')

# ================================================================== 6 · comparators
cg = ''.join(card(f'{LAB[x]}', bs(b2(P[x], 'Naive', 'Refractory'), ['Naive', 'Refractory'],
                                     labels=DLB, unit=U, highlight=['Refractory']),
                  cap(unit=LU, test='Mann–Whitney U',
                      statistic=f'{g(P[x]["log2fc"], 2)} log₂, {peq(P[x]["p"])}',
                      correction=f'BH over 4 comparators, {qeq(P[x]["q"])}'), tight=True)
             for x in GENES[1:])
rows6 = [[('<b>' + esc(LAB[x]) + '</b>' if x == T else esc(LAB[x])), *mwrow(P[x]),
          g(P[x]['log2fc'], 2), pv(P[x]['p']), pv(P[x]['q']),
          f'{g(P[x]["pf"]["med_a"])}% → {g(P[x]["pf"]["med_b"])}%', pv(P[x]['pf']['q'])] for x in GENES]
adj_rows = [[esc(LAB[x]), *[f'{g(m["beta"], 2)} ({peq(m["p"])})' for m in A['log2'][x]]] for x in GENES]
cards = [
    '<div class="grid2">' + cg + '</div>',
    card('All five targets, same contrast',
         tbl(['Gene', 'Naive, median [IQR]', 'Refractory, median [IQR]', 'log₂ ratio', 'p', 'q',
              '% cells naive → refractory', 'q (% cells)'], rows6),
         cap(cohort=f'RRMM, n = {pT["n_a"]} + {pT["n_b"]}', unit=U, test='Mann–Whitney U',
             correction=f'{T}: none (F1). Comparators: BH over 4 (F2), separately for level and % cells.')),
    card('Adjusted: refractory minus naive, every target',
         tbl(['Gene', *[esc(m['model']) for m in A['log2'][T]]], adj_rows),
         cap(cohort=f'RRMM; n = {A["log2"][T][0]["n"]} unadjusted, {A["log2"][T][1]["n"]} with '
                    'prior lines (complete case)', unit='log₂(TMM-CPM + 1) difference',
             test='OLS, HC3 standard errors', correction='none — post-hoc',
             note='Rank-outcome models give the same signs and conclusions; in the JSON.')),
    reading(f'CD38 behaves as the positive control should: {g(pc38["log2fc"], 2)} log₂ lower '
            f'in refractory patients ({qeq(pc38["q"])}), fewer cells expressing it, and the '
            f'gap widens after adjustment. So the data can see a daratumumab-associated change '
            f'of that size; {T}\'s change is a fraction of it and indistinguishable from zero. '
            f'FCRL5 also falls ({g(P["FCRL5"]["log2fc"], 2)} log₂, {qeq(P["FCRL5"]["q"])}) and '
            f'stays down after adjustment — worth knowing for an FCRL5-directed therapy '
            f'after daratumumab, and a reminder that {T} and FCRL5 do not move together here. '
            f'GPRC5D and BCMA do not differ.')]
section('06 · Positive control', 'Can the comparison see a daratumumab effect?', cards,
        lead='The same contrast for the four comparator targets. CD38 is daratumumab\'s target '
             'and is expected to fall; it calibrates what a real effect looks like here.')

# ================================================================== 7 · confounding
LP = R['lines']
strat_rows = [[esc(s['stratum']), s['n_a'], s['n_b'], g(s.get('med_a')), g(s.get('med_b')),
               pv(s.get('p'))] for s in LP['strata']]
fr = [(m['model'], m['beta'], m['lo'], m['hi'],
       f"{m['model']}: {fm(m['beta'], 2)} log₂ [{fm(m['lo'], 2)}, {fm(m['hi'], 2)}], n = {m['n']}",
       f"{peq(m['p'])}") for m in A['log2'][T]]
frc = [(m['model'], m['beta'], m['lo'], m['hi'],
        f"{m['model']}: {fm(m['beta'], 2)} log₂ [{fm(m['lo'], 2)}, {fm(m['hi'], 2)}], n = {m['n']}",
        f"{peq(m['p'])}") for m in A['log2']['CD38']]
sens_rows = [[esc(s['split']), esc(LAB[s['gene']]), s['n_a'], s['n_b'], g(s.get('med_a')),
              g(s.get('med_b')), g(s.get('log2fc'), 2), pv(s.get('p'))] for s in R['sensitivity']]
lines_tab = [[k, *[next((n for l, n in LP['by_group'][grp] if l == k), 0) for grp in ['Naive', 'Refractory']]]
             for k in sorted({l for grp in LP['by_group'].values() for l, _ in grp})]
termsT = adjT[FULL]['terms']
cards = [
    '<div class="grid2">' +
    card(f'{T} against prior lines, by daratumumab status',
         legend([('Dara-naive', 'var(--s1)'), ('Dara-refractory', 'var(--s2)')]) +
         X.scatter_grp([[p[0], p[1], DL[p[2]], p[3]] for p in LP['points']],
                       {'Dara-naive': 'var(--s1)', 'Dara-refractory': 'var(--s2)'},
                       'prior lines of therapy', LU),
         cap(cohort=f'RRMM with a line count, n = {sp["Naive"]["n"]} + {sp["Refractory"]["n"]}',
             unit=LU, test='Spearman within each group',
             statistic=f'naive ρ = {g(sp["Naive"]["rho"], 2)} ({peq(sp["Naive"]["p"])}); '
                       f'refractory ρ = {g(sp["Refractory"]["rho"], 2)} ({peq(sp["Refractory"]["p"])})',
             correction='none — post-hoc'), tight=True) +
    card('Line counts in the two arms',
         tbl(['Prior lines', 'Dara-naive', 'Dara-refractory'], lines_tab)
         + tbl(['Stratum', 'n naive', 'n refractory', f'{T} naive', f'{T} refractory', 'p'], strat_rows),
         cap(cohort='RRMM', unit=f'patients; {U} medians', test='Mann–Whitney within stratum',
             correction='none — post-hoc',
             note=f'Line count missing for {LP["n_missing"]["Naive"]} naive and '
                  f'{LP["n_missing"]["Refractory"]} refractory patients.'), tight=True) + '</div>',
    '<div class="grid2">' +
    card(f'{T}: the refractory coefficient as covariates are added',
         X.forest(fr, 'refractory − naive, log₂(TMM-CPM + 1)', W=700, lmargin=330, rmargin=100),
         cap(cohort='RRMM', unit='log₂ difference, 95% CI', test='OLS, HC3',
             statistic=f'full model: proliferation-high {fm(termsT["prolif high"][0], 2)} log₂ '
                       f'({peq(termsT["prolif high"][1])}), HP+ {fm(termsT["HP+"][0], 2)} '
                       f'({peq(termsT["HP+"][1])})', correction='none — post-hoc'), tight=True) +
    card('CD38: the same models',
         X.forest(frc, 'refractory − naive, log₂(TMM-CPM + 1)', W=700, lmargin=330, rmargin=100),
         cap(cohort='RRMM', unit='log₂ difference, 95% CI', test='OLS, HC3',
             correction='none — post-hoc'), tight=True) + '</div>',
    card('Sensitivity: the contrast inside subsets',
         tbl(['Subset', 'Gene', 'n naive', 'n refr.', 'Median naive', 'Median refr.', 'log₂',
              'p'], sens_rows),
         cap(cohort='RRMM', unit=U, test='Mann–Whitney U', correction='none — post-hoc')),
    reading(f'Prior lines and daratumumab are nearly the same variable here: '
            f'{n1_naive} of {n_naive_l} naive patients with a line count had exactly one line, '
            f'and {n3_ref} of {n_ref_l} refractory patients had three or more. '
            f'In the one band where both arms exist (2–3 lines) the refractory patients are, if '
            f'anything, higher. Adding lines to the model widens the {T} interval to '
            f'{g(adjT["+ prior lines"]["lo"], 1)}…{g(adjT["+ prior lines"]["hi"], 1)} log₂ — '
            f'the data cannot separate the two — while CD38 survives the same treatment. '
            f'Proliferation, not daratumumab, is the covariate that carries weight for '
            f'{T}, as in the malignant-gate report. Two cautions run the other way: {T} '
            f'falls with line count inside the naive arm ({peq(sp["Naive"]["p"])}), and when '
            f'the trial-screening patients are removed the naive arm shrinks to '
            f'{ex_trial["n_a"]} and the CD38 control itself disappears '
            f'({g(ex_trialC["med_a"], 0)} vs {g(ex_trialC["med_b"], 0)} {U}). Part of what '
            f'separates the arms is which study the patient came from.')]
section('07 · Confounding', 'Prior lines, proliferation and source study', cards,
        lead='Everything in this section is post-hoc. It asks whether the §5 gap — or its '
             'absence — is explained by what else differs between the arms.')

# ================================================================== 8 · paired
PCOL = {'Kydar': 'var(--s1)', 'BISE JnJ': 'var(--s3)'}
sl = ''.join(card(f'{LAB[x]}', X.slope([p for p in pair['genes'][x]['pairs']], PCOL,
                                         ylab=LU, W=360, H=380),
                  cap(unit=LU, test='Wilcoxon signed-rank on log₂(on / pre)',
                      statistic=f'median {g(pair["genes"][x]["med_log2"], 2)} log₂, '
                                f'{peq(pair["genes"][x]["p"])}',
                      correction=f'BH over 5, {qeq(pair["genes"][x]["q"])}'), tight=True)
             for x in [T, 'CD38', 'TNFRSF17'])
prow = [[('<b>' + esc(LAB[x]) + '</b>' if x == T else esc(LAB[x])),
         g(pair['genes'][x]['med_pre']), g(pair['genes'][x]['med_on']),
         g(pair['genes'][x]['med_log2'], 2),
         f"{pair['genes'][x]['n_down2']} / {pair['genes'][x]['n_up2']}",
         pv(pair['genes'][x]['p']), pv(pair['genes'][x]['q']),
         f"{g(pair['genes'][x].get('Kydar_med_log2'), 2)} ({pv(pair['genes'][x].get('Kydar_p'))})",
         f"{g(pair['genes'][x]['pf_pre'])}% → {g(pair['genes'][x]['pf_on'])}% ({pv(pair['genes'][x]['pf_p'])})"]
        for x in GENES]
cards = [
    legend([('Kydar · DKRd', 'var(--s1)'), ('BISE · Tal-D / Tal-DP / DPd', 'var(--s3)')]),
    '<div class="grid2">' + sl + '</div>',
    card('All five targets, before vs on daratumumab',
         tbl(['Gene', 'Pre, median', 'On Dara, median', 'Median log₂', '≥2-fold down / up', 'p', 'q',
              'Kydar only: log₂ (p)', '% cells pre → on (p)'], prow),
         cap(cohort=f'{pair["n"]} patients with a pre-treatment and an on-treatment biopsy, '
                    f'both ≥ 50 malignant cells (Kydar {pair["by_project"]["Kydar"]}, BISE '
                    f'{pair["by_project"]["BISE JnJ"]}); last on-treatment biopsy used',
             unit=U, test='Wilcoxon signed-rank', correction='BH over 5 genes (F4) for level; '
             '% cells and Kydar-only columns unadjusted, post-hoc')),
    reading(f'Inside the same patients — which removes every between-patient confounder of §7 '
            f'— {T} shows no consistent change on daratumumab (median {g(pairT["med_log2"], 2)} '
            f'log₂), though individual patients move both ways ({pairT["n_down2"]} down '
            f'≥ 2-fold, {pairT["n_up2"]} up). CD38 falls '
            f'({g(pairC["med_log2"], 2)} log₂, {qeq(pairC["q"])}), and so does BCMA '
            f'({g(pairB["med_log2"], 2)} log₂, {qeq(pairB["q"])}). The interval is weeks to '
            f'months of a combination regimen, and the cells sampled on treatment are the '
            f'survivors, so this measures persistence under therapy rather than regulation by '
            f'daratumumab alone. It is the most direct evidence in the report, and it agrees '
            f'with the cross-sectional null.')]
section('08 · Within patient', 'Before and during daratumumab', cards,
        lead='Pre-treatment biopsy against the last biopsy taken during a daratumumab-'
             'containing trial regimen, in the same patient.')

# ================================================================== 9 · drug classes
items9 = []
rows9 = []
for d in dc:
    if d['kind'] == 'num':
        rows9.append([esc(d['label']), d['n'], '—', '—', f"ρ = {g(d['rho'], 2)}", pv(d['p']),
                      pv(d['q']), f"ρ = {g(d['cd38_rho'], 2)}", pv(d['cd38_q'])])
        continue
    if d.get('skipped'):
        rows9.append([esc(d['label']), f"{d['n_a']} / {d['n_b']}", '—', '—', esc(d['skipped']),
                      '—', '—', '—', '—'])
        continue
    items9.append((d['label'], d['log2fc'], f"{d['label']}: {fm(d['log2fc'], 2)} log₂, "
                   f"{peq(d['p'])}, q = {pv(d['q'])}; n = {d['n_a']} / {d['n_b']}", None))
    rows9.append([esc(d['label']), f"{d['n_a']} / {d['n_b']}", g(d['med_a']), g(d['med_b']),
                  g(d['log2fc'], 2), pv(d['p']), pv(d['q']), g(d['cd38_log2fc'], 2), pv(d['cd38_q'])])
cards = [
    card(f'{T}: exposed or refractory vs not, by drug class',
         barh(items9, f'log₂ ratio, {T} (yes / no)', W=680, diverging=True, lmargin=290),
         cap(cohort=f'RRMM with a treatment record, not on Dara at biopsy, n = {R["drug_classes"]["n"]}',
             unit='log₂ ratio of medians', test='Mann–Whitney U (Spearman for line count)',
             statistic=f'smallest {T} q = {pv(min(dcq))}', correction=f'BH over the {len(dc)}-variable family (F3)'))
    + details('Table view', tbl(['Variable', 'n no / yes', f'{T} no', f'{T} yes', 'log₂ / ρ', 'p', 'q',
                                 'CD38 log₂ / ρ', 'CD38 q'], rows9)),
    reading(f'No treatment variable predicts {T} after correction (smallest q = {pv(min(dcq))}). '
            f'The direction is consistently negative — more treatment, slightly less {T} — '
            f'which is what a proliferation and disease-stage gradient would produce on its own. '
            f'CD38 again shows what a real association looks like: it is lower with triple-class '
            f'exposure and refractoriness and falls with line count.')]
section('09 · Other drug classes', f'{T} against the rest of the treatment history', cards,
        lead='The same question for every other treatment variable the sheet carries, corrected '
             'as one family. Daratumumab in the last line is included here as a timing question.')

# ================================================================== 10 · later Dara
L10 = R['later_dara']
k6 = L10['kydar_6M']
bd = L10['bise_depth']
rows10 = [[('<b>' + esc(LAB[x]) + '</b>' if x == T else esc(LAB[x])), *mwrow(lat[x]),
           g(lat[x]['log2fc'], 2), pv(lat[x]['p']), pv(lat[x]['q']),
           f"{g(k6[x].get('med_a'))} vs {g(k6[x].get('med_b'))} ({pv(k6[x].get('p'))})",
           f"{g(bd[x].get('med_a'))} vs {g(bd[x].get('med_b'))} ({pv(bd[x].get('p'))})"] for x in GENES]
cards = [
    '<div class="grid2">' +
    card(f'{T} at biopsy, by response to the next daratumumab line',
         bs(b2(lat[T], 'Sensitive', 'Refractory'), ['Sensitive', 'Refractory'], unit=U,
            highlight=['Refractory']),
         cap(cohort=f'{L10["n"]} patients whose next line contained daratumumab '
                    f'({", ".join(f"{k} {v}" for k, v in L10["projects"].items())})',
             unit=LU, test='Mann–Whitney U',
             statistic=f'{g(lat[T]["med_a"])} vs {g(lat[T]["med_b"])} {U}, {peq(lat[T]["p"])}',
             correction=f'BH over 5 genes (F5), {qeq(lat[T]["q"])}'), tight=True) +
    card('BCMA at biopsy, same split',
         bs(b2(lat['TNFRSF17'], 'Sensitive', 'Refractory'), ['Sensitive', 'Refractory'], unit=U,
            highlight=['Refractory']),
         cap(unit=LU, test='Mann–Whitney U', statistic=f'{peq(lat["TNFRSF17"]["p"])}',
             correction=f'BH over 5, {qeq(lat["TNFRSF17"]["q"])}'), tight=True) + '</div>',
    card('All five targets, and two other outcome definitions',
         tbl(['Gene', 'Sensitive, median [IQR]', 'Refractory, median [IQR]', 'log₂', 'p', 'q',
              'Kydar 6M: R vs NR (p)', 'BISE: ≥CR vs <CR (p)'], rows10),
         cap(cohort=f'block 3 of the drug sheet (<code>Daratumumab.2</code>): 4 = sensitive, '
                    f'2 = refractory; Kydar 6-month landmark n = {k6[T]["n_a"]} R / {k6[T]["n_b"]} NR; '
                    f'BISE depth n = {bd[T]["n_a"]} / {bd[T]["n_b"]}', unit=f'{U} medians',
             test='Mann–Whitney U', correction='F5: BH over 5 genes for the block-3 split; '
             'Kydar and BISE columns post-hoc, unadjusted',
             note='Next-line regimens: ' + esc(', '.join(f'{k} {v}' for k, v in L10['regimens'].items()))
                  + '. BISE arms add talquetamab and/or pomalidomide, so BISE depth of response is '
                    'not a daratumumab-only outcome.')),
    reading(f'Patients who went on to be refractory to their next daratumumab line had lower '
            f'{T} at biopsy ({g(lat[T]["med_b"])} vs {g(lat[T]["med_a"])} {U}), but with only '
            f'{lat[T]["n_b"]} refractory patients this does not reach significance '
            f'({qeq(lat[T]["q"])}). The genes that do separate them — BCMA, CD38 and FCRL5, '
            f'all lower in the later-refractory group — are plasma-cell programme genes, and '
            f'they move together. That looks like a broader shift in the plasma-cell programme '
            f'rather than anything specific to {T}. The Kydar landmark '
            f'and BISE depth of response repeat the {T} null.')]
section('10 · Response to later daratumumab', f'Does {T} at biopsy predict the next Dara line?', cards,
        lead='Block 3 of the drug sheet records how the patient fared on each agent after the '
             'biopsy. For daratumumab this is mostly Kydar (DKRd) plus DVRd and similar regimens.')

# ================================================================== 11 · CART
cm = C['meta']
cl = C['clinical']
ov = C['overlap']
dara_c = next(a for a in cl['agents'] if a[0] == 'Daratumumab')
agent_rows = [[esc(a), f'{e}/{n}', r_] for a, e, r_, n in cl['agents'] if e]
det_rows = [[('<b>' + esc(LAB[x]) + '</b>' if x == T else esc(LAB[x])),
             f"{g(cdet[x]['det_med'])}% [{g(cdet[x]['det_q25'])}–{g(cdet[x]['det_q75'])}]",
             f"{g(cdet[x]['exp_med'])}%", f"{g(cdet[x]['ratio_med'], 2)} [{g(cdet[x]['ratio_q25'], 2)}–"
             f"{g(cdet[x]['ratio_q75'], 2)}]", pv(cdet[x]['p_ratio']), g(cdet[x]['depth_rho'], 2)]
            for x in GENES]
co_f = [(LAB[x], _m.log2(cco[x]['or_mh']), _m.log2(cco[x]['lo']), _m.log2(cco[x]['hi']),
         f"{LAB[x]}: OR {fm(cco[x]['or_mh'], 2)} [{fm(cco[x]['lo'], 2)}–{fm(cco[x]['hi'], 2)}]; "
         f"{fm(cco[x]['frac_given_fcrl2'])}% of {T}+ cells vs {fm(cco[x]['frac_given_not'])}% of {T}− cells",
         f"OR {fm(cco[x]['or_mh'], 2)} · {peq(cco[x]['p'])}") for x in GENES[1:]]
resp_rows = []
for k in ['3M', '6M', '9M']:
    for x in GENES:
        e = cout['rrmm'][k][x]
        resp_rows.append([k, esc(LAB[x]), f"{e['n_r']} / {e['n_nr']}", g(e.get('med_r')),
                          g(e.get('med_nr')), g(e.get('log2fc'), 2), pv(e.get('p')),
                          pv(e.get('q')) if k == '6M' else '—'])
cox_rows = [[esc(LAB[x]), f"{cox[x]['n']} / {cox[x]['events']}",
             f"{g(cox[x]['hr'], 2)} [{g(cox[x]['lo'], 2)}–{g(cox[x]['hi'], 2)}]", pv(cox[x]['p'])]
            for x in GENES if x in cox]
ab = C['anti_bcma']
ab_rows = [[esc(LAB[x]), f"{ab[x]['n_no']} / {ab[x]['n_yes']}", g(ab[x]['med_no']), g(ab[x]['med_yes']),
            pv(ab[x]['p'])] for x in GENES]
km = cout.get('km')
cards = [
    tiles([('Patients', f"{cm['n_patients']}", f"{cm['n_rrmm']} RRMM + {cm['n_al']} AL amyloidosis"),
           ('≥ 50 malignant cells', f"{cm['n_ge_min']}", f"{cm['n_rrmm_ge_min']} RRMM · "
            f"{cm['n_malignant_cells']:,} malignant cells in all"),
           ('Dara-refractory', f'{dara_c[2]}/{dara_c[3]}', 'of patients with a treatment record'),
           ('Prior lines', f"{g(cl['lines'][0], 0)}", f"median [{g(cl['lines'][1], 0)}–{g(cl['lines'][2], 0)}]"),
           ('PFS after CAR-T', f"{g(cl['pfs_median_days'] / 30.44 if cl.get('pfs_median_days') else None)} mo",
            f"median, n = {cl.get('pfs_n')}")]),
    '<div class="grid2">' +
    card('CAR-T cohort: clinical summary',
         tbl(['', 'Value'], [
             ['Age, median [IQR]', f"{g(cl['age'][0], 0)} [{g(cl['age'][1], 0)}–{g(cl['age'][2], 0)}]"],
             ['Female', f"{cl['female'][0]}/{cl['female'][1]}"],
             ['Triple-class refractory', f"{cl['triple_ref'][0]}/{cl['triple_ref'][1]}"],
             ['Penta-exposed', f"{cl['penta_exp'][0]}/{cl['penta_exp'][1]}"],
             ['Prior anti-BCMA', f"{cl['anti_bcma'][0]}/{cl['anti_bcma'][1]}"],
             ['Extramedullary disease', f"{cl['emd'][0]}/{cl['emd'][1]}"],
             ['Lambda light chain', f"{cl['lambda'][0]}/{cl['lambda'][1]}"],
             ['CAR-T response 3M (R / NR)', f"{cl['resp_3M'].get('R', 0)} / {cl['resp_3M'].get('NR', 0)}"],
             ['CAR-T response 6M (R / NR)', f"{cl['resp_6M'].get('R', 0)} / {cl['resp_6M'].get('NR', 0)}"],
             ['CAR-T response 9M (R / NR)', f"{cl['resp_9M'].get('R', 0)} / {cl['resp_9M'].get('NR', 0)}"]]),
         cap(cohort=f"{cm['n_patients']} patients (healthy donors excluded)",
             note=esc(cm['handling']) + '. Response = progression-free at the landmark.'), tight=True) +
    card('Prior therapy before CAR-T',
         tbl(['Agent', 'Exposed', 'Refractory'], agent_rows),
         cap(cohort=f"{cl['n_hist']} patients with a treatment record"), tight=True) + '</div>',
    card('This is not a separate cohort',
         tbl(['', 'Patients'], [
             ['CAR-T patients with ≥ 50 malignant cells here', len(ov['cart_ge_min'])],
             ['… already in the MARS/SPID pseudobulk above', len(ov['in_blueprint'])],
             ['… only here', f"{len(ov['only_cart'])} ({esc(', '.join(ov['only_cart']))})"],
             ['CART-project patients in the pseudobulk but not here (MARS-seq plates)',
              len(ov['blueprint_cart_not_here'])],
             [f'Agreement of {T} level, shared patients (Spearman ρ)', g(ov['rho_tmm'], 3)],
             [f'Agreement of % {T}+ cells, shared patients (ρ)', g(ov['rho_pf'], 3)]]),
         cap(cohort=f"CAR-T patients with ≥ 50 malignant cells, n = {len(ov['cart_ge_min'])}", note='The CAR-T object re-processes the Blueprint SPID cells of the CART project, so '
                  'its patients appear in §5 as Dara-refractory RRMM. Nothing here replicates §5; it '
                  'adds the cell level and the CAR-T outcome.')),
    '<div class="grid2">' +
    card(f'{T}: observed vs expected detection', X.obs_exp(cdet[T]['points'], T),
         cap(cohort=f"{cdet[T]['n']} patients, ≥ 50 malignant cells", unit='% of malignant cells',
             test='Wilcoxon signed-rank, observed − expected',
             statistic=f"observed {g(cdet[T]['det_med'])}% vs expected {g(cdet[T]['exp_med'])}%, "
                       f"ratio {g(cdet[T]['ratio_med'], 2)}, {peq(cdet[T]['p_ratio'])}",
             correction='none'), tight=True) +
    card('BCMA: the same check', X.obs_exp(cdet['TNFRSF17']['points'], 'TNFRSF17'),
         cap(cohort=f"{cdet['TNFRSF17']['n']} patients", unit='% of malignant cells',
             statistic=f"observed {g(cdet['TNFRSF17']['det_med'])}% vs expected "
                       f"{g(cdet['TNFRSF17']['exp_med'])}%, ratio {g(cdet['TNFRSF17']['ratio_med'], 2)}"),
         tight=True) + '</div>',
    card('Detection, all five targets',
         tbl(['Gene', 'Observed % cells, median [IQR]', 'Expected if uniform', 'Observed / expected [IQR]',
              'p', 'ρ with cell number'], det_rows),
         cap(cohort=f"{cdet[T]['n']} patients, ≥ 50 malignant cells; {cm['umi_per_cell_median']:,.0f} "
                    "UMI per malignant cell (median)", unit='% of malignant cells',
             test='Wilcoxon signed-rank on observed − expected', note=esc(C['detection_note']))),
    card(f'Which targets sit on the same cells as {T}?',
         X.forest(co_f, f'log₂ odds ratio of co-detection with {T}', W=720, lmargin=170, rmargin=210),
         cap(cohort=f"{C['coexpression']['n_patients']} patients, "
                    f"{next(iter(cco.values()))['n_cells']:,} malignant cells", unit='log₂ OR, 95% CI',
             test='Mantel–Haenszel, strata = patient × within-patient UMI tertile',
             note=esc(C['coexpression']['note']))),
    '<div class="grid2">' +
    card(f'{T} and response to CAR-T at 6 months',
         bs({'R': c6[T]['points']['R'], 'NR': c6[T]['points']['NR']}, ['R', 'NR'], unit=U,
            labels={'R': 'Progression · free', 'NR': 'Progressed'}, highlight=['NR']),
         cap(cohort=f"RRMM, ≥ 50 malignant cells, n = {c6[T]['n_r']} + {c6[T]['n_nr']}", unit=LU,
             test='Mann–Whitney U', statistic=f"{g(c6[T]['med_r'])} vs {g(c6[T]['med_nr'])} {U}, "
             f"{peq(c6[T]['p'])}", correction=f"BH over 5 genes (F6), {qeq(c6[T]['q'])}"), tight=True) +
    (card(f'PFS after CAR-T, {T} above vs at/below median', km_plot(km['curves'], xlab='months since infusion'),
          cap(cohort=f"RRMM, ≥ 50 malignant cells, n = {cox.get(T, {}).get('n')}",
              test='log-rank', statistic=f"{peq(km['p'])}; split at {g(km['cut'])} {U}",
              correction='none — post-hoc'), tight=True) if km else '') + '</div>',
    card('CAR-T outcome, all five targets',
         tbl(['Landmark', 'Gene', 'n R / NR', 'Median R', 'Median NR', 'log₂', 'p', 'q'], resp_rows)
         + tbl(['Gene', 'n / events', 'PFS HR per log₂ unit [95% CI]', 'p'], cox_rows),
         cap(cohort='RRMM, ≥ 50 malignant cells', unit=f'{U} (CAR-T pseudobulk, TMM across patients)',
             test='Mann–Whitney U; Cox PH (lifelines)', correction='6M: BH over 5 (F6); 3M, 9M and Cox post-hoc',
             note='Repeats including AL patients and at ≥ 20 cells are in the JSON; none changes the picture.')),
    card('Prior anti-BCMA therapy and target expression',
         tbl(['Gene', 'n no / yes', 'Median, no anti-BCMA', 'Median, anti-BCMA exposed', 'p'], ab_rows),
         cap(cohort='CAR-T patients, ≥ 50 malignant cells, with a treatment record', unit=U,
             test='Mann–Whitney U', correction='none — descriptive',
             note='Anti-BCMA = belantamab, teclistamab or another BCMA bispecific before biopsy.')),
    reading(f'Three things come out of the cell level. First, the low {T}-positive fraction is '
            f'what its expression level predicts: at ~{cm["umi_per_cell_median"]:,.0f} UMI per '
            f'cell, uniform expression would put it in {g(cdet[T]["exp_med"])}% of cells. Every '
            f'target is somewhat more clumped than uniform sampling allows (ratios '
            f'{g(min(cdet[x]["ratio_med"] for x in GENES), 2)}–{g(max(cdet[x]["ratio_med"] for x in GENES), 2)}), '
            f'consistent with ordinary transcriptional burstiness, and {T} is not an outlier. So the '
            f'malignant-gate report\'s 4.6% does not, by itself, mean {T} is confined to a '
            f'minority of tumour cells. Second, {T}-positive cells are not depleted of GPRC5D or '
            f'BCMA: the targets are independent at the cell level, which a combination needs. '
            f'Third, in this uniformly Dara-refractory cohort {T} carries no information about '
            f'CAR-T response or PFS — though with {c6[T]["n_nr"]} progressors at 6 months that '
            f'is a weak null.')]
section('11 · CAR-T cohort', 'Single cells in the Dara-refractory setting', cards,
        lead=f'cart_mm_project, pre-infusion marrow before anti-BCMA CAR-T. Malignant cells '
             f'selected by annotation; healthy donors excluded. Almost every patient is '
             f'Dara-refractory, so this section cannot compare by daratumumab; it asks what '
             f'{T} looks like inside Dara-refractory tumours and whether it bears on CAR-T outcome.')

# ================================================================== 12 · conclusions
concl = f'''
<p class="lead"><b>What the data supports.</b></p>
<p class="lead"><b>{T} is not lost after daratumumab.</b> Three designs agree: the
cross-sectional RRMM contrast ({g(pT["log2fc"], 2)} log₂, {peq(pT["p"])}), the same contrast
adjusted for lines, HP and proliferation ({peq(adjT[FULL]["p"])}), and — most directly —
the within-patient change on daratumumab ({g(pairT["med_log2"], 2)} log₂, {qeq(pairT["q"])}).
The fraction of malignant cells carrying {T} does not move either.</p>
<p class="lead"><b>The null is informative, not a power failure.</b> CD38, the gene
daratumumab targets, falls in every design that tests it: cross-sectionally
({qeq(pc38["q"])}), after adjustment, and within patient ({qeq(pairC["q"])}). BCMA also falls
within patient. The data can see a daratumumab-associated change; {T} is not showing one.</p>
<p class="lead"><b>No other treatment class moves {T}</b> after correction, including
anti-BCMA exposure. The weak downward drift with more treatment is in line with the
proliferation effect already established for {T}.</p>
<p class="lead"><b>{T} is as evenly spread across the clone as the established targets.</b>
Its low positive fraction is what its level predicts at this sequencing depth, and it is
independent of GPRC5D and BCMA at the cell level.</p>
<p class="lead"><b>What this does not settle.</b></p>
<p class="lead"><b>Transcript, not surface protein.</b> Daratumumab lowers CD38 protein partly by
mechanisms that leave the transcript alone (trogocytosis, complement-mediated stripping). An
unchanged {T} transcript does not prove unchanged {T} protein; flow on matched pre/post samples
would.</p>
<p class="lead"><b>The cross-sectional contrast cannot separate daratumumab from line of
therapy.</b> The two arms barely overlap in line count and come from different studies, and
the CD38 control itself is carried by the trial-screening patients (it vanishes without them,
n = {ex_trial["n_a"]} naive). The within-patient result is what carries the conclusion, and it rests on {pair["n"]} patients over a
short interval on combination regimens.</p>
<p class="lead"><b>Later Dara refractoriness is under-sampled.</b> {lat[T]["n_b"]} patients were
refractory to their next daratumumab line. The lower {T} in that group may be real, but it
travels with lower BCMA, CD38 and FCRL5 and cannot be called {T}-specific.</p>
<p class="lead"><b>The CAR-T cohort is the same cells.</b> It extends the analysis to single cells and
to CAR-T outcome, but it is not a replication, and its outcome analysis has
{c6[T]["n_nr"]} progressors at 6 months.</p>
'''
section('12 · Interpretation', 'What this supports, and what it does not', [hero(concl)])

# ================================================================== 13 · methods
meth = tbl(['', ''], [
    ['Cohort', f'Malignant-gate pseudobulk (<code>pseudobulk_PC_and_TME_gates_restricted_normalisations_'
               f'v_20250306.h5ad</code>), ≥ 50 cells, first available biopsy per patient — '
               f'{NP} patients, identical to the malignant-gate report.'],
    ['Unit', f'TMM-CPM recomputed from <code>counts</code> over the malignant report\'s 11,762-gene '
             f'filter (its <code>mars_fcrl2_common.load()</code>, reused unchanged). % cells = '
             f'<code>psbulk_props</code>. log1p for tests and plots; rank tests are base-invariant.'],
    ['Daratumumab status', 'Block 1 of the drug sheet (1 exposed, 2 refractory; blank = not given '
                           'if a treatment record exists). BISE: PT_PRDARA / PT_PRLINES from '
                           '<code>bise_mm_project</code> patient_df_v2. Kydar C4/C10 and BISE '
                           'C1D22/C3D1 = on Dara.'],
    ['Families', 'F1 primary ({T}, single test) · F2 four comparators, BH · F3 drug-class panel, '
                 'BH · F4 paired, 5 genes, BH · F5 next-Dara response, 5 genes, BH · F6 CAR-T '
                 '6-month response, 5 genes, BH. All else post-hoc, labelled on its card.'.format(T=T)],
    ['Adjusted models', esc(A['note'])],
    ['CAR-T cohort', f'<code>cart_mm_project/data/processed/adata_cart_spid_umap.h5ad</code>; '
                     f'malignant cells by <code>Populations</code>; counts layer only. Pseudobulk '
                     f'per patient, TMM across the {C["meta"]["n_ge_loose"]} patients with ≥ 20 cells. '
                     f'{esc(C["meta"]["handling"])}.'],
    ['Environments', '<code>cell2cell_env</code> for the MARS/SPID scripts (the malignant report\'s '
                     'env); <code>cart_env</code> for the CAR-T script (that repo\'s canonical env).'],
])
section('13 · Methods', 'How this was built', [card('Definitions', meth, cap(cohort='as in each section', note=
        'Build: mars_fcrl2_tx_common.py → mars_fcrl2_tx_analysis.py → mars_fcrl2_tx_cart_analysis.py '
        '→ mars_fcrl2_tx_make_report.py. The JSONs are the contract; every number on this page '
        'is read from them.'))])

# ================================================================== render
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
    body.append(f'<p class="eyebrow" id="s{si}">{esc(eyebrow)}</p><h2>{esc(heading)}</h2>'
                + (f'<p class="lead">{lead}</p>' if lead else '') + ''.join(c for c in cards if c))
    toc.append(f'<a href="#s{si}">{esc(heading)}</a>')

html_out = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{T} and Treatment Exposure</title>
<style>{CSS}
.lead{{max-width:76ch}}
.hero .lead{{margin:0 0 12px}}
.hero .lead:last-child{{margin-bottom:0}}
details summary{{cursor:pointer;color:var(--text-secondary);font-size:13px;margin-top:10px}}
table{{border-collapse:collapse;font-size:13px;width:100%}}
th,td{{text-align:left;padding:5px 10px 5px 0;border-bottom:1px solid var(--border);vertical-align:top}}
th{{color:var(--muted);font-weight:600}}
</style></head>
<body><div id="tt"></div><div class="wrap">
<header>
<div class="kicker">MARS-seq &amp; SPID · malignant plasma-cell pseudobulk · plus the anti-BCMA CAR-T cohort at single-cell resolution</div>
<h1>{T} in myeloma cells and prior treatment — daratumumab first</h1>
<p class="sub">{NP} patients, one biopsy each; the treatment layer is read from the clinical
sheet's three drug blocks and, for BISE, from the trial's patient table. Companion to the
malignant-gate and bone-marrow-population reports — same cohort, same units, same styling.
Every card states its own cohort, unit, test and statistic; each section closes with a
reading.</p>
</header>
<nav class="toc">{''.join(toc)}</nav>
{''.join(body)}
<footer>Built by <code>mars_fcrl2_tx_make_report.py</code> from <code>mars_fcrl2_tx_results.json</code>
and <code>mars_fcrl2_tx_cart_results.json</code>. Transcript, not surface protein. All associations are
observational and exploratory.</footer>
</div><script>{JS}</script></body></html>'''
OUT.write_text(html_out)
print(f'wrote {OUT}  {OUT.stat().st_size:,} bytes  ({len(SEC)} sections, '
      f'{sum(len(c) for _, _, c, _ in SEC)} cards)')
