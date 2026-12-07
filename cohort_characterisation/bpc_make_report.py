# -*- coding: utf-8 -*-
"""bpc_results.json -> bpc_report.html (local, full document) and
bpc_report_artifact.html (same page without the document skeleton, for the
claude.ai artifact). Every number in the prose is read from the JSON.

Patient codes are the existing pseudonymised Hospital.Code values; no calendar
dates are present anywhere in the inputs.
"""
import json
from pathlib import Path

import bpc_svg as S
from bpc_config import Cfg, from_args
from bpc_svg import esc, fm, pct, tip

HERE = Path(__file__).resolve().parent
CSS = (HERE / 'bpc_style.css').read_text()
R = ENT = COLS = NCOL = T1 = CART = SURV = QC = None


def setup(cfg):
    """Load one cohort's results into the module globals the sections read."""
    global R, ENT, COLS, NCOL, T1, CART, SURV, QC
    R = json.loads(cfg.results.read_text())
    ENT, COLS, NCOL = R['meta']['entities'], R['cols'], R['meta']['n_cols']
    T1, CART, SURV, QC = R['table1'], R['cart'], R['survival'], R['qc']
    return R


ENT_C = {'MGUS': 'var(--e-mgus)', 'SMM': 'var(--e-smm)', 'NDMM naive': 'var(--e-ndmm-n)',
         'NDMM post-induction': 'var(--e-ndmm-p)', 'RRMM': 'var(--e-rrmm)', 'AL': 'var(--e-al)',
         'Other': 'var(--e-other)', 'Unknown': 'var(--e-unknown)'}
MM_KM = ['NDMM naive', 'NDMM post-induction', 'RRMM', 'AL']
TRIAL_C = {'Kydar (DKRd)': 'var(--st-kydar)', 'BISE (Tal-D / Tal-DP / DPd)': 'var(--st-bise)',
           'CAR-T trial': 'var(--st-cart)', 'Other care': 'var(--st-other)'}
ENT_C['All'] = 'var(--text-secondary)'
ST_C = {'Kydar': 'var(--st-kydar)', 'BISE': 'var(--st-bise)', 'CAR-T': 'var(--st-cart)',
        'Transplant': 'var(--st-trans)', 'Other cohorts': 'var(--st-other)'}
BR_C = {'sCR': 'var(--br-scr)', 'CR': 'var(--br-cr)', 'MRDneg': 'var(--br-mrd)', 'VGPR': 'var(--br-vgpr)',
        'PR': 'var(--br-pr)', 'MR': 'var(--br-mr)', 'SD': 'var(--br-sd)', 'PD': 'var(--br-pd)'}
EXPO_LV = ['Not given', 'Exposed', 'Refractory']
EXPO_LAB = {'Not given': 'Not given', 'Exposed': 'Exposed, not refractory', 'Refractory': 'Refractory'}
EXPO_C = {'Not given': 'var(--x0)', 'Exposed': 'var(--x1)', 'Refractory': 'var(--x2)'}
ORD3 = lambda lv: {k: f'var(--o{i + 1})' for i, k in enumerate(lv)}
LINES_C = {k: f'var(--l{i})' for i, k in enumerate(['0', '1', '2', '3', '≥ 4'])}
SER = ['var(--s1)', 'var(--s2)', 'var(--s3)', 'var(--s4)', 'var(--s5)']
RESP_C = {'R': 'var(--r)', 'NR': 'var(--nr)', 'Sensitive': 'var(--r)', 'Refractory': 'var(--nr)',
          'Unknown': 'var(--unk)'}


def rows_of(blocks, skip=('Unknown',)):
    return [dict(label=b['group'], n=b['n'], counts=b['counts'], missing=b['missing'])
            for b in blocks if b['group'] not in skip]


def legend_levels(levels, colors, labels=None, missing=True):
    items = [((labels or {}).get(lv, lv), colors[lv]) for lv in levels]
    if missing:
        items.append(('Not recorded', 'var(--surface-1)', 'miss'))
    return S.legend(items)


def card(title, cap, body, table=None, cls=''):
    tv = S.tableview(table) if table else ''
    return (f'<div class="card {cls}"><h4>{esc(title)}</h4>'
            + (f'<p class="cap">{cap}</p>' if cap else '') + body + tv + '</div>')


def stack_table(rows, levels, labels=None):
    head = ['Group', 'n'] + [(labels or {}).get(lv, lv) for lv in levels] + ['Not recorded']
    body = []
    for r in rows:
        known = sum(r['counts'].values())
        body.append([esc(r['label']), r['n']] +
                    [f'{r["counts"].get(lv, 0)} <span class="pc">({pct(r["counts"].get(lv, 0), known)})</span>'
                     for lv in levels] + [r.get('missing', 0)])
    return S.tbl(head, body)


def t1_row(rows, rclass, label, cells, note=None):
    lab = esc(label) + (f'<span class="thn">{esc(note)}</span>' if note else '')
    rows.append(f'<tr class="{rclass}"><td>{lab}</td>' +
                ''.join(f'<td class="num">{c}</td>' for c in cells) + '</tr>')


def npct(n, d):
    if not d:
        return '—'
    return f'{n} <span class="pc">({100 * n / d:.0f}%)</span>'


def num_cell(c, d=1):
    if not c.get('n'):
        return '—'
    return f'{fm(c["med"], d)} <span class="pc">[{fm(c["q1"], d)}–{fm(c["q3"], d)}]</span>'


# ---------------------------------------------------------------- Table 1
def table1_html(T, cols, ncol, colors):
    head = '<th>Characteristic</th>' + ''.join(
        f'<th class="num"><span class="swh" style="--c:{colors.get(c, "var(--text-primary)")}"></span>'
        f'{esc(c)}<span class="thn">n = {ncol[c]}</span></th>' for c in cols)
    rows = []
    for sec in T:
        rows.append(f'<tr class="sec"><td colspan="{len(cols) + 1}">{esc(sec["title"])}</td></tr>')
        for r in sec['rows']:
            k = r['kind']
            nomiss = r['label'] == 'Diagnosis detail'
            if k == 'num':
                unit = f', {r["unit"]}' if r.get('unit') else ''
                t1_row(rows, 'var', f'{r["label"]}{unit}, median [IQR]',
                       [num_cell(r['cells'][c], 1 if r.get('unit') else 0) for c in cols], r.get('note'))
                miss = [r['cells'][c].get('miss', 0) for c in cols]
                if any(miss):
                    t1_row(rows, 'mis', 'not recorded', [m or '' for m in miss])
            elif k == 'cat':
                cells = r['cells']
                if len(r['levels']) == 1:
                    lv = r['levels'][0]
                    t1_row(rows, 'var', r['label'], [npct(cells[c]['counts'][lv], cells[c]['d']) for c in cols],
                           r.get('note'))
                else:
                    t1_row(rows, 'var', r['label'], ['' for _ in cols], r.get('note'))
                    for lv in r['levels']:
                        vals = [npct(cells[c]['counts'][lv], cells[c]['d']) for c in cols]
                        if all(v == '—' or v.startswith('0 ') for v in vals) and nomiss:
                            continue
                        t1_row(rows, 'lvl', lv, vals)
                miss = [cells[c]['miss'] for c in cols]
                if any(miss) and not nomiss:
                    t1_row(rows, 'mis', 'not recorded', [m or '' for m in miss])
            elif k == 'flag':
                t1_row(rows, 'var', r['label'], [npct(r['cells'][c]['n'], r['cells'][c]['d']) for c in cols])
            elif k == 'expo':
                cells = r['cells']
                t1_row(rows, 'lvl', f'{r["label"]}, exposed',
                       [npct(cells[c]['counts']['Exposed'] + cells[c]['counts']['Refractory'], cells[c]['d'])
                        for c in cols])
                t1_row(rows, 'lvl', f'{r["label"]}, refractory',
                       [npct(cells[c]['counts']['Refractory'], cells[c]['d']) for c in cols])
            elif k == 'surv':
                cells = r['cells']
                t1_row(rows, 'var', 'Median follow-up, months', [fm(cells[c]['fu'], 1) for c in cols],
                       'reverse Kaplan–Meier on OS')
                t1_row(rows, 'lvl', 'Progression events / with PFS data',
                       [f'{cells[c]["pfs_events"]} / {cells[c]["n_pfs"]}' for c in cols])
                t1_row(rows, 'lvl', 'Deaths / with OS data',
                       [f'{cells[c]["deaths"]} / {cells[c]["n_os"]}' for c in cols])
                t1_row(rows, 'lvl', 'Median PFS, months',
                       [fm(cells[c]['pfs'], 1, 'NR') if cells[c]['n_pfs'] else '—' for c in cols])
                t1_row(rows, 'lvl', 'Median OS, months',
                       [fm(cells[c]['os'], 1, 'NR') if cells[c]['n_os'] else '—' for c in cols])
    return (f'<div class="tw"><table class="t1"><thead><tr>{head}</tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table></div>')


# ---------------------------------------------------------------- sections
def total_cell(label, sec_title=None):
    for sec in T1:
        if sec_title and sec['title'] != sec_title:
            continue
        for r in sec['rows']:
            if r['label'] == label:
                return r['cells']
    return None


def sec_header(eid, eyebrow, title, lead=None):
    return (f'<p class="eyebrow" id="{eid}">{esc(eyebrow)}</p><h2>{esc(title)}</h2>'
            + (f'<p class="lead">{lead}</p>' if lead else ''))


def kpis():
    age = total_cell('Age at biopsy')['Total']
    lines = total_cell('Prior lines of therapy')['RRMM']
    fu = next(f for f in SURV['followup'] if f['group'] == 'All')
    n = R['meta']['n_patients']
    nr = NCOL['RRMM']
    tiles = [
        ('Patients', f'{n}', f'one biopsy each · {QC["n_repeat"]} later biopsies set aside'),
        ('Relapsed / refractory MM', f'{nr}', f'{100 * nr / n:.0f}% of patients'),
        ('Age at biopsy', f'{age["med"]:.0f} y', f'median · IQR {age["q1"]:.0f}–{age["q3"]:.0f} · n={age["n"]}'),
        ('Prior lines, RRMM', f'{lines["med"]:.0f}', f'median · IQR {lines["q1"]:.0f}–{lines["q3"]:.0f} · n={lines["n"]}'),
        ('Follow-up', f'{fu["fu"]:.1f} mo', f'median from biopsy · {fu["deaths"]} deaths'),
        ('CAR-T cohort', f'{CART["n"]}', f'{CART["disease"].get("RRMM", 0)} RRMM · {CART["disease"].get("AL", 0)} AL · ≥ 50 malignant cells'),
    ]
    return '<div class="tiles">' + ''.join(
        f'<div class="tile"><div class="lab">{esc(a)}</div><div class="v">{esc(b)}</div>'
        f'<div class="n">{esc(c)}</div></div>' for a, b, c in tiles) + '</div>'


def section_cohort():
    q = QC
    crf = q['crf']
    inc = R['inclusion']
    items = []
    for st in inc['steps']:
        val, unit = ((st['patients'], 'patients') if st.get('patients') is not None else
                     (st['samples'], 'samples') if st.get('samples') is not None else (st.get('note'), ''))
        items.append(f'<div class="fb"><b>{esc(f"{val:,}" if isinstance(val, int) else val)}</b>'
                     f'<span><b style="font-size:14px;color:var(--text-primary)">{esc(st["rule"])}</b> '
                     f'<span class="thn">{esc(unit)}</span><br>{esc(st["detail"])}</span></div>')
    rules = ''.join(f'<li>{esc(x)}</li>' for x in inc['rules'])
    plat = ', '.join(f'{k} {v}' for k, v in inc['platform'].items())
    tis = ', '.join(f'{k} {v}' for k, v in inc['tissue'].items())
    flow = (f'<div class="flowbox" style="max-width:none">{"".join(items)}</div>'
            f'<ul class="plain">{rules}<li>The {R["meta"]["n_patients"]} biopsies used, by platform: {esc(plat)}; by tissue: {esc(tis)}.</li></ul>')
    sx = R['study_x_entity']
    rows = [dict(label=e, n=sum(sx['n'][i]), counts=dict(zip(sx['cols'], sx['n'][i])), missing=0)
            for i, e in enumerate(sx['rows'])]
    ch = (S.legend([(s, ST_C[s]) for s in sx['cols']]) +
          S.hstack(rows, sx['cols'], ST_C, show_missing=False, pct_of_known=True))
    es = R['entity_src']
    tab = S.tbl(['Entity'] + es['cols'], [[e] + es['n'][i] for i, e in enumerate(es['rows'])])
    n_crf = q['entity_src'].get('CRF', 0)
    n_bise = q['entity_src'].get('BISE trial (RRMM by eligibility)', 0)
    n_ann = q['entity_src'].get('cell annotation', 0)
    src = f'''<ul class="plain">
<li><b>Hospital CRF</b> (<code>{esc(crf["crf_file"])}</code>) for {n_crf} patients, joined on code and biopsy sequence. It is the CRF already merged into the object plus a few filled cells; its follow-up cut-off is unchanged. {len(q["diffs"])} cells differ from the object and are listed under <a href="#qc">Data sources and QC</a>.</li>
<li><b>BISE trial patient table</b> for the {n_bise} BISE JnJ patients: age, sex, ISS / R-ISS, trial-defined high-risk cytogenetics, prior lines and prior PI / IMiD / daratumumab, best response (IRC) and PFS / OS. They are RRMM by trial eligibility.</li>
<li><b>No clinical record</b> for {n_ann} patients. Their entity comes from the cell annotation <code>Disease</code> label; all other variables are missing.</li>
</ul>'''
    return (sec_header('cohort', 'Cohort', 'Who is in the cohort',
                       f'The cohort is every Blueprint patient with a sample meeting the rule '
                       f'<i>{esc(R["meta"]["label"])}</i>, described at their first qualifying biopsy.') +
            card('Inclusion criteria', 'Applied in order; the number on the left is what remains after each step.', flow) +
            '<div class="two">' +
            card('Disease entity by study', 'Patients per entity, split by the study they were sampled in. '
                 '"Other cohorts" pools TLV, Pilot, KPT, PPIA, CSA, EMD, MGUS and the hospital series.',
                 ch, stack_table(rows, sx['cols'])) +
            card('Where the clinical data come from', None, src,
                 '<p class="cap">Source of the disease entity, by entity.</p>' + tab) + '</div>')


def section_table1():
    t = table1_html(T1, COLS, NCOL, ENT_C)
    notes = '''<ul class="plain">
<li>Percentages are of patients with the variable recorded in that column; the muted <i>not recorded</i> row gives the count missing.</li>
<li>Entities follow the CRF dyscrasia field. NDMM is split: naive = code 10 (Naïve_NDMM), post-induction = code 0, or the cell labels NDMM / non_naive_NDMM without a CRF row. AL pools newly diagnosed and relapsed AL amyloidosis. MGUS includes the CRF diagnoses solitary plasmacytoma (NDSPC) and MGRS (see Diagnosis detail). Unknown = no CRF row and an <code>MM_Unknown</code> cell annotation.</li>
<li>Drug classes use block 1 of the drug sheet (all lines before biopsy; 1 = exposed, 2 = refractory). "Exposed" includes refractory. A blank counts as "not given" only when the patient has a treatment record; otherwise it is missing. BISE patients carry prior PI / IMiD / daratumumab exposure from the trial table, with refractoriness not recorded.</li>
<li>Best response and the R / NR labels refer to the line after biopsy. BISE best response is the IRC assessment.</li>
<li>Survival runs from the biopsy date (CRF), except BISE, where it runs from randomisation (trial IRC PFS). Medians are Kaplan–Meier; NR = not reached.</li>
</ul>'''
    return (sec_header('table1', 'Table 1', 'Baseline characteristics by disease entity',
                       'Descriptive only: counts with percentages, medians with interquartile range, '
                       'and missingness for every variable. No between-group tests.') +
            f'<div class="card">{t}{notes}</div>')


def section_demo():
    ages = [g for g in R['age'] if g['v'] and g['e'] != 'Unknown']
    agec = total_cell('Age at biopsy')
    a = card('Age at biopsy', 'Each dot is a patient; the bar is the median and the grey band the interquartile range. '
             'Patients without a CRF row have no age.',
             S.strip(ages, ENT_C, lo=40, hi=90, lmargin=150),
             S.tbl(['Entity', 'n', 'Median [IQR]', 'Range', 'Not recorded'],
                   [[c, agec[c]['n'], num_cell(agec[c]), f'{fm(agec[c].get("lo"), 0)}–{fm(agec[c].get("hi"), 0)}',
                     agec[c]['miss']] for c in COLS if c != 'Unknown']))
    db = R['disease_bars']
    out = []
    for key, title, lv, cols, labs in [
            ('iss', 'ISS stage', ['I', 'II', 'III'], ORD3(['I', 'II', 'III']), None),
            ('riss', 'R-ISS stage', ['I', 'II', 'III'], ORD3(['I', 'II', 'III']), None),
            ('heavy', 'Heavy-chain isotype', ['IgG', 'IgA', 'IgD', 'IgM', 'Light-chain only'],
             dict(zip(['IgG', 'IgA', 'IgD', 'IgM', 'Light-chain only'], SER)), None),
            ('light', 'Light chain', ['Kappa', 'Lambda'], dict(zip(['Kappa', 'Lambda'], SER)), None)]:
        rows = rows_of(db[key])
        out.append(card(title, None, legend_levels(lv, cols) + S.hstack(rows, lv, cols, W=560, lmargin=150),
                        stack_table(rows, lv)))
    sex = total_cell('Sex')
    lead = (f'Median age at biopsy was {total_cell("Age at biopsy")["Total"]["med"]:.0f} years and '
            f'{sex["Total"]["counts"]["Female"]} of {sex["Total"]["d"]} patients with a record were female. '
            f'ISS and isotype are recorded mainly for NDMM and RRMM.')
    return (sec_header('demographics', 'Demographics and disease', 'Age, stage and isotype', lead) + a +
            '<div class="two">' + ''.join(out) + '</div>')


def section_fish():
    F = R['fish']
    cols = [e for e in ENT if e != 'Unknown'] + ['Total']
    cells = {}
    for row in F['prev']:
        cells[row['abn']] = {}
        for c in cols:
            x = row['cells'][c]
            if not x['d']:
                cells[row['abn']][c] = dict(v=None, txt='—')
            else:
                cells[row['abn']][c] = dict(v=x['pos'] / x['d'], txt=f'{x["pos"]}/{x["d"]}',
                                            tip=[f'{100 * x["pos"] / x["d"]:.0f}%', f'{row["abn"]} · {c}',
                                                 f'{x["pos"]} positive of {x["d"]} tested'])
    prev = S.heat_table([r['abn'] for r in F['prev']], cols, cells, 'Abnormality')
    abn = F['abn']
    co = {}
    mx = max(F['cooc'][i][j]['n'] for i in range(len(abn)) for j in range(len(abn)) if i != j) or 1
    for i, a in enumerate(abn):
        co[a] = {}
        for j, b in enumerate(abn):
            x = F['cooc'][i][j]
            if i == j:
                co[a][b] = dict(v=None, txt=f'{x["n"]}')
            else:
                co[a][b] = dict(v=x['n'] / mx if x['n'] else 0, txt=str(x['n']),
                                tip=[f'{x["n"]} patients', f'{a} + {b}', f'{x["d"]} tested for both'])
    cooc = S.heat_table(abn, abn, co, '')
    risk = rows_of(F['risk'])
    rk = ['Standard Risk', 'Single Hit', '2+ Hits']
    hr = total_cell('High-risk FISH')['Total']
    t = total_cell('FISH performed')['Total']
    lead = (f'Clinical FISH was performed in {t["n"]} of {t["d"]} patients. '
            f'{hr["counts"]["Yes"]} of {hr["d"]} patients tested for all four classic high-risk lesions '
            f'(del(17p), t(4;14), t(14;16), t(14;20)) carried at least one.')
    return (sec_header('fish', 'Cytogenetics', 'Clinical FISH', lead) +
            card('Prevalence by entity', 'Positive / tested in each cell; shading = share positive. '
                 'A dash means nobody in that column was tested for the lesion.', prev) +
            '<div class="two">' +
            card('Co-occurrence', 'Patients positive for both lesions; the diagonal gives the number positive for '
                 'each lesion. Shading is relative to the largest off-diagonal count.', cooc) +
            card('Cytogenetic risk (Cyto_Risk)', 'Hit count as stored in the object annotation.',
                 legend_levels(rk, ORD3(rk)) + S.hstack(risk, rk, ORD3(rk), W=560, lmargin=150),
                 stack_table(risk, rk)) + '</div>')


def section_prior():
    E = R['exposure']
    lines = rows_of(R['lines'])
    lv = ['0', '1', '2', '3', '≥ 4']
    c1 = card('Prior lines by entity', 'Number of treatment regimens before the biopsy.',
              legend_levels(lv, LINES_C, {k: f'{k} lines' if k not in ('1',) else '1 line' for k in lv}) +
              S.hstack(lines, lv, LINES_C), stack_table(lines, lv))
    h = R['lines_rrmm_hist']
    items = [(k, v) for k, v in sorted(h.items(), key=lambda kv: int(kv[0]))]
    ls = R['lines_by_study_rrmm']
    c2 = card('RRMM: prior lines', f'Patients with relapsed / refractory MM and a recorded line count '
              f'(n = {sum(h.values())}).',
              S.vbars(items, 'patients', xlab='prior lines of therapy'),
              S.tbl(['Study', 'n', 'Median [IQR]', 'Range', 'Not recorded'],
                    [[s['study'], s.get('n', 0), num_cell(s, 0) if s.get('n') else '—',
                      f'{fm(s.get("lo"), 0)}–{fm(s.get("hi"), 0)}' if s.get('n') else '—', s.get('miss', 0)]
                     for s in ls]))
    rr = [dict(label=c['name'], n=c['d'] + c['miss'], counts=c['counts'], missing=c['miss'])
          for c in E['classes']['RRMM']]
    rr = [r for r in rr if sum(r['counts'][k] for k in ('Exposed', 'Refractory'))]
    c3 = card('RRMM: exposure by drug class', 'Block 1 (all lines before biopsy). Bars show exposed but not '
              'refractory, refractory, and not given; the outlined end is patients with no treatment record.',
              legend_levels(EXPO_LV, EXPO_C, EXPO_LAB) + S.hstack(rr, EXPO_LV, EXPO_C, lmargin=150),
              stack_table(rr, EXPO_LV, EXPO_LAB))
    ag = [dict(label=a['name'], n=a['d'] + a['miss'], counts=a['counts'], missing=a['miss'])
          for a in E['agents']['RRMM']]
    ag = [a for a in ag if a['counts']['Exposed'] + a['counts']['Refractory']]
    ag.sort(key=lambda a: -(a['counts']['Exposed'] + a['counts']['Refractory']))
    c4 = card('RRMM: exposure by agent', 'Same coding per agent, ordered by how many patients were exposed. '
              'Dexamethasone appears as recorded in the sheet.',
              legend_levels(EXPO_LV, EXPO_C, EXPO_LAB) + S.hstack(ag, EXPO_LV, EXPO_C, lmargin=150, rowh=26),
              stack_table(ag, EXPO_LV, EXPO_LAB))
    # class x entity heat table
    ents = [e for e in ENT if e not in ('Unknown',)] + ['Total']
    classes = [c['name'] for c in E['classes']['Total']]
    cells = {}
    for i, cname in enumerate(classes):
        cells[cname] = {}
        for e in ents:
            c = E['classes'][e][i]
            ex = c['counts']['Exposed'] + c['counts']['Refractory']
            if not c['d']:
                cells[cname][e] = dict(v=None, txt='—')
            else:
                cells[cname][e] = dict(v=ex / c['d'], txt=f'{ex}/{c["d"]}',
                                       tip=[f'{100 * ex / c["d"]:.0f}% exposed', f'{cname} · {e}',
                                            f'{c["counts"]["Refractory"]} refractory · {c["miss"]} no record'])
    c5 = card('Exposure by drug class, all entities', 'Exposed (including refractory) / patients with a treatment '
              'record. Hover a cell for the refractory count.', S.heat_table(classes, ents, cells, 'Drug class'))
    rf = R['refractory_flags']
    labs = {'triple_exp': 'Triple-class exposed', 'triple_ref': 'Triple-class refractory',
            'penta_exp': 'Penta-drug exposed', 'penta_ref': 'Penta-drug refractory'}
    fl = {}
    for k, lab in labs.items():
        fl[lab] = {}
        for e in ents:
            c = rf[e][k]
            fl[lab][e] = (dict(v=None, txt='—') if not c['d'] else
                          dict(v=c['counts']['Yes'] / c['d'], txt=f'{c["counts"]["Yes"]}/{c["d"]}',
                               tip=[f'{100 * c["counts"]["Yes"] / c["d"]:.0f}%', f'{lab} · {e}',
                                    f'{c["miss"]} not recorded']))
    c6 = card('Triple- and penta-class status', 'Triple = PI + IMiD + anti-CD38; penta = two PIs, two IMiDs and '
              'an anti-CD38 antibody (CRF flags; BISE triple-exposure from the trial table).',
              S.heat_table(list(labs.values()), ents, fl, ''))
    lc = R['last_class']
    lorder = [c for c in R['last_order'] if any(r['counts'].get(c) for r in lc)]
    lcells = {}
    for c in lorder:
        lcells[c] = {}
        for r in lc:
            if r['group'] == 'Unknown':
                continue
            n, d = r['counts'].get(c, 0), r['n']
            lcells[c][r['group']] = dict(v=n / d if d else None, txt=str(n),
                                         tip=[f'{n} patients ({pct(n, d)})', f'{c} · {r["group"]}'])
    lents = [r['group'] for r in lc if r['group'] != 'Unknown']
    c7 = card('Last line before biopsy', 'Class of the last pre-biopsy regimen, from the block 2 flags. A '
              'regimen with a T-cell redirecting or anti-BCMA agent counts as such, then anti-CD38, then ASCT, '
              'then PI / IMiD. Shading = share of the entity.', S.heat_table(lorder, lents, lcells, 'Last line'))
    M = R['matrix']
    mx = S.matrix(M['agents'], M['rows'], ENT_C, lmargin=150)
    leg = S.legend([('Not given', 'var(--x0)'), ('Exposed, not refractory', 'var(--x1)'),
                    ('Refractory', 'var(--x2)')]) + \
        '<div class="lg"><span class="lgi"><i class="sw dotl"></i>in the last line before biopsy</span>' \
        '<span class="lgi"><i class="sw rect miss"></i>not recorded</span></div>'
    mtab = S.tbl(['Patient', 'Entity', 'Lines'] + M['agents'],
                 [[r['p'], r['e'], fm(r['l'], 0)] +
                  [{0: '·', 1: 'E', 2: 'R', -1: '?'}[s] + ('*' if la else '') for s, la in zip(r['st'], r['last'])]
                  for r in M['rows']], num_from=99)
    c8 = card('Every treated patient, every agent', f'{len(M["rows"])} patients with at least one prior line. Rows '
              'are grouped by entity and sorted by number of prior lines (right margin). In the table view E = exposed, '
              'R = refractory, * = in the last line.',
              leg + f'<div class="chwrap">{mx}</div>', mtab)
    tri = rf['RRMM']['triple_ref']
    dara = [c for c in E['classes']['RRMM'] if c['name'] == 'Anti-CD38'][0]
    lead = (f'RRMM patients had a median of {total_cell("Prior lines of therapy")["RRMM"]["med"]:.0f} prior lines. '
            f'{dara["counts"]["Refractory"]} of {dara["d"]} RRMM patients with a treatment record were '
            f'anti-CD38 refractory and {tri["counts"]["Yes"]} of {tri["d"]} were triple-class refractory.')
    rg = R['regimens']
    def reg_card(key, title, cap):
        x = rg[key]
        items = x['items'] + ([dict(name=f'Other ({x["other_kinds"]} regimens)', n=x['other'], color='var(--st-other)')]
                              if x['other'] else [])
        return card(title, cap + f' {x["missing"]} of {x["n"]} RRMM patients have none recorded.',
                    S.hbars(items, W=560, lmargin=150, denom=x['n'] - x['missing']),
                    S.tbl(['Regimen', 'Patients'], [[esc(i['name']), i['n']] for i in items]))
    c9 = reg_card('last', 'RRMM: last line before biopsy (regimen)',
                  'CRF "Pre-Biopsy - Last line", as written (e.g. VCd, VTd ASCT); top 12. Earlier lines are recorded only as a '
                  'count and an unordered list of agents, so their regimens cannot be shown.')
    ls = R['lines_by_study_rrmm_stack']
    lsr = [dict(label=r['group'], n=r['n'], counts=r['counts'], missing=r['missing']) for r in ls]
    c10 = card('RRMM: prior lines by study', 'Same bins as above, within RRMM only.',
               legend_levels(lv, LINES_C, {k: f'{k} lines' if k != '1' else '1 line' for k in lv}) +
               S.hstack(lsr, lv, LINES_C, W=560, lmargin=120), stack_table(lsr, lv))
    DN = R['denominators']
    c0 = card(f'Which RRMM patients each chart counts ({DN["n"]} RRMM)',
              'Every chart uses the RRMM patients who have that variable recorded, so denominators differ. The BISE trial '
              'table records only prior PI / IMiD / daratumumab exposure (no other drugs, no refractoriness, no regimen names).',
              S.tbl(['Denominator', 'Patients', 'Hospital CRF', 'BISE trial table', 'Used for'],
                    [[esc(r['label']), r['n'], r['by_source']['Hospital CRF'], r['by_source']['BISE trial table'],
                      esc(r['used'])] for r in DN['rows']], num_from=1))
    return (sec_header('prior', 'Treatment before biopsy', 'Prior therapy', lead) + c0 +
            '<div class="two">' + c1 + c2 + '</div><div class="two">' + c10 + c9 + '</div>' + c3 + c4 + c5 +
            '<div class="two">' + c6 + c7 + '</div>' + c8)


def section_after():
    pe = R['post_by_entity']
    order = [g for g in R['post_order'] if any(r['counts'].get(g) for r in pe)]
    ents = [r['group'] for r in pe if r['group'] != 'Unknown']
    cells = {}
    for g in order:
        cells[g] = {}
        for r in pe:
            if r['group'] == 'Unknown':
                continue
            n, d = r['counts'].get(g, 0), r['n']
            cells[g][r['group']] = dict(v=n / d if d else None, txt=str(n),
                                        tip=[f'{n} patients ({pct(n, d)})', f'{g} · {r["group"]}'])
    c1 = card('Line after biopsy, by entity', 'Shading = share of the entity. Kydar (DKRd), CAR-T and '
              'Transplant patients without a recorded line take their study regimen; BISE patients take their '
              'randomised arm.', S.heat_table(order, ents, cells, 'Regimen'))
    F = R['flow']
    c2 = card('From the last line before biopsy to the line after it', 'Band width = patients. Hover a band for '
              'the count. "Not recorded" on the left = no treatment record; "None recorded" on the right = no '
              'post-biopsy line in the sheet.',
              f'<div class="chwrap">{S.flow(F["left"], F["right"], F["links"], F["nleft"], F["nright"])}</div>',
              S.tbl(['Last before biopsy', 'Line after biopsy', 'Patients'],
                    [[l['s'], l['t'], l['n']] for l in F['links']], num_from=2))
    b3 = R['block3']
    rows = [dict(label=r['name'], n=r['n'], counts=r['counts'], missing=0) for r in b3['rows']]
    lv = ['Sensitive', 'Refractory', 'Unknown']
    krd = b3['krd']
    c3 = card('Outcome per agent given after biopsy', 'Block 3 of the drug sheet: sensitive = responded, '
              'refractory, or unknown. Counts are patients who received the agent after biopsy. '
              f'The KRd regimen field adds {krd.get("Sensitive", 0)} sensitive and {krd.get("Refractory", 0)} '
              'refractory Kydar patients.',
              S.legend([(k, RESP_C[k]) for k in lv]) + S.hstack(rows, lv, RESP_C, show_missing=False, rowh=26),
              stack_table(rows, lv))
    nn = F['nright'].get('None recorded', 0)
    lead = (f'{R["meta"]["n_patients"] - nn} of {R["meta"]["n_patients"]} patients have a recorded line '
            f'after biopsy. The largest groups are DKRd in Kydar ({F["nright"].get("DKRd (Kydar)", 0)}), '
            f'CAR-T ({F["nright"].get("CAR-T", 0)}) and the BISE arms '
            f'({F["nright"].get("Tal-D / Tal-DP (BISE)", 0) + F["nright"].get("DPd (BISE)", 0)}).')
    BA = R['before_after']
    pb = S.paired_bars(BA['rows'], BA['d_before'], BA['d_after'], BA['trials'], TRIAL_C, W=760, lmargin=140)
    c4 = card('RRMM: each agent before and after the biopsy',
              f'Top bar: share of the {BA["d_before"]} RRMM patients with a treatment record exposed before biopsy '
              f'(any prior line). Bottom bar: share of the {BA["d_after"]} with a recorded post-biopsy line who received '
              f'it after biopsy, split by the trial that gave it (Kydar {BA["d_after_by_trial"]["Kydar (DKRd)"]}, '
              f'BISE {BA["d_after_by_trial"]["BISE (Tal-D / Tal-DP / DPd)"]}, CAR-T {BA["d_after_by_trial"]["CAR-T trial"]}, '
              f'other care {BA["d_after_by_trial"]["Other care"]} patients). Steroids left out.',
              S.legend([('Before biopsy', 'var(--pre)')] + [(t, TRIAL_C[t]) for t in BA['trials']]) +
              f'<div class="chwrap">{pb}</div>',
              S.tbl(['Agent', 'Before', 'After, total'] + BA['trials'],
                    [[esc(r['name']), r['before'], r['after_n']] + [r['after'].get(t, 0) for t in BA['trials']]
                     for r in BA['rows']]))
    x = R['regimens']['first_after']
    items = x['items'] + ([dict(name=f'Other ({x["other_kinds"]} regimens)', n=x['other'], color='var(--st-other)')]
                          if x['other'] else [])
    c5 = card('RRMM: line after biopsy (Post-Biopsy TL), named',
              f'CRF "Post-Biopsy TL" (one line per biopsy; later lines are not named), BISE arm or study regimen where blank. '
              f'Top 12; {x["missing"]} of {x["n"]} RRMM patients have none recorded.',
              S.hbars(items, W=560, lmargin=150, denom=x['n'] - x['missing']),
              S.tbl(['Regimen', 'Patients'], [[esc(i['name']), i['n']] for i in items]))
    return (sec_header('after', 'Treatment after biopsy', 'What came next', lead) + c4 + c1 + c2 + c5 + c3)


def section_response():
    RS = R['response']
    lv = ['sCR', 'CR', 'MRDneg', 'VGPR', 'PR', 'MR', 'SD', 'PD']
    be = [b for b in RS['best_by_entity'] if sum(b['counts'].values()) and b['group'] != 'Unknown']
    rows = rows_of(be, skip=())
    c1 = card('Best response, by entity', 'Best response to the line after biopsy. MRDneg is the sheet\'s '
              'own category (MRD-negative response). Blues are deeper responses, oranges and reds shallower.',
              legend_levels(lv, BR_C) + S.hstack(rows, lv, BR_C), stack_table(rows, lv))
    bp = rows_of(RS['best_by_post'], skip=())
    c2 = card('Best response, by line after biopsy', 'Groups with at least 3 patients.',
              legend_levels(lv, BR_C) + S.hstack(bp, lv, BR_C, lmargin=190), stack_table(bp, lv))
    dtab = []
    for d in RS['definitions']:
        counts = ' · '.join(f'{k} {v}' for k, v in d['counts'].items())
        dtab.append([esc(d['label']), f'<code>{esc(d["col"])}</code>', esc(counts), d['n'], d['miss']])
    c3 = card('Every response definition in the annotation', 'All labels side by side, none treated as primary. '
              'Landmark labels: R = progression-free at the landmark; the censored versions drop patients '
              'censored before it.',
              S.tbl(['Definition', 'Column', 'Counts', 'With data', 'Missing'], dtab, num_from=3))
    ag = []
    for a in RS['agreement']:
        cells = {}
        tot = max(1, max(max(r) for r in a['n']))
        for i, rl in enumerate(a['rows']):
            cells[rl] = {}
            for j, cl in enumerate(a['cols']):
                n = a['n'][i][j]
                cells[rl][cl] = dict(v=n / tot if n else 0, txt=str(n),
                                     tip=[f'{n} patients', f'{a["alab"]}: {rl}', f'{a["blab"]}: {cl}'])
        ag.append(card(f'{a["alab"]} × {a["blab"]}', f'{a["pairs"]} patients with both labels.',
                       S.heat_table(a['rows'], a['cols'], cells, '')))
    allb = next(b for b in RS['best_by_entity'] if b['group'] == 'All')
    k = sum(allb['counts'].values())
    ge_vgpr = sum(allb['counts'][x] for x in ['sCR', 'CR', 'MRDneg', 'VGPR'])
    lead = (f'{k} patients have a best response to the post-biopsy line; {ge_vgpr} ({100 * ge_vgpr / k:.0f}%) '
            f'reached VGPR or better.')
    return (sec_header('response', 'Response', 'Response to the post-biopsy line', lead) + c1 + c2 + c3 +
            '<h3>How the definitions agree</h3><div class="two">' + ''.join(ag) + '</div>')


def km_card(title, cap, curves, colors, xlab='months from biopsy', ylab='Progression-free', table=True,
            xmax=72, ticks=None):
    ticks = ticks or SURV['ticks']
    svg = S.km(curves, colors, ticks, xlab=xlab, ylab=ylab, xmax=xmax)
    tb = S.tbl(['Group', 'n', 'Events', 'Median, mo [95% CI]', '12 mo', '24 mo', '36 mo'],
               [[c['group'], c['n'], c['events'],
                 f'{fm(c["median"], 1, "NR")} [{fm(c["median_lo"], 1, "NR")}–{fm(c["median_hi"], 1, "NR")}]',
                 pct(c['at']['12'] * 100, 100) if c['at'].get('12') is not None else '—',
                 pct(c['at']['24'] * 100, 100) if c['at'].get('24') is not None else '—',
                 pct(c['at']['36'] * 100, 100) if c['at'].get('36') is not None else '—']
                for c in curves]) if table else None
    return card(title, cap, f'<div class="chwrap">{svg}</div>', tb)


def section_survival():
    fu = SURV['followup']
    ftab = S.tbl(['Entity', 'Patients', 'With follow-up', 'Excluded', 'Median follow-up, mo',
                  'Longest, mo', 'Progression events', 'Deaths'],
                 [[f['group'], f['n'], f['n_surv'], f['zero'], fm(f['fu'], 1), fm(f['fu_max'], 1),
                   f['pfs_events'], f['deaths']] for f in fu])
    allf = next(f for f in fu if f['group'] == 'All')
    mm_c = {e: ENT_C[e] for e in MM_KM}
    pre_c = {e: ENT_C[e] for e in ['MGUS', 'SMM']}
    c_pfs = km_card('PFS by entity', 'Myeloma and AL only. Shaded bands are 95% confidence intervals; ticks are '
                    'censored patients. Hover for the estimate at any time. The 22 BISE patients in RRMM run from '
                    'randomisation, which follows the screening biopsy closely; everyone else runs from the biopsy.',
                    SURV['pfs_mm'], mm_c)
    c_os = km_card('OS by entity', None, SURV['os_mm'], mm_c, ylab='Alive')
    c_pre = km_card('MGUS and SMM: time to progression', 'For precursor states the PFS field records progression '
                    'to the next stage, a different endpoint from PFS on therapy, so they are shown apart.',
                    SURV['pfs_pre'], pre_c, ylab='Progression-free', xmax=84,
                    ticks=[0, 12, 24, 36, 48, 60, 72, 84])
    st = SURV['pfs_study']
    c_st = km_card('PFS by study', 'BISE PFS is the trial IRC PFS from randomisation; every other study runs from '
                   'the biopsy date.', st, ST_C)
    c_sto = km_card('OS by study', None, SURV['os_study'], ST_C, ylab='Alive')
    mul_p = S.km_multiples(SURV['pfs_post'], SURV['pfs_all'], 'var(--accent)', SURV['ticks'])
    mul_o = S.km_multiples(SURV['os_post'], SURV['os_all'], 'var(--accent)', SURV['ticks'])
    tb_post = S.tbl(['Regimen', 'n', 'PFS events', 'Median PFS, mo', 'OS events', 'Median OS, mo'],
                    [[p['group'], p['n'], p['events'], fm(p['median'], 1, 'NR'), o['events'],
                      fm(o['median'], 1, 'NR')] for p, o in zip(SURV['pfs_post'], SURV['os_post'])])
    c_mul = card('PFS by line after biopsy', 'Each panel shows one regimen group (accent) against all '
                 'patients (grey). Groups with at least 5 patients.', mul_p, tb_post)
    c_mulo = card('OS by line after biopsy', None, mul_o)
    sw = SURV['swimmer']
    sw_rows = [r for r in sw if r['e'] != 'Unknown']
    leg = S.legend([(e, ENT_C[e]) for e in ENT if e != 'Unknown']) + \
        '<div class="lg"><span class="lgi"><i class="sw dia"></i>progression</span>' \
        '<span class="lgi"><i class="sw x"></i>death</span></div>'
    swt = S.tbl(['Patient', 'Entity', 'Follow-up, mo', 'Progressed at, mo', 'Died', 'Line after biopsy'],
                [[r['p'], r['e'], fm(r['os'], 1), fm(r['pfs'], 1) if r['prog'] else '—',
                  'yes' if r['dead'] else '', esc(r['post'] or '')] for r in sw_rows], num_from=2)
    c_sw = card('Every patient\'s follow-up', 'Bar = follow-up from biopsy (OS time). Sorted by follow-up '
                'within entity. Hover a bar for the patient.', leg + S.swimmer(sw_rows, ENT_C, lmargin=150), swt)
    pm = {c['group']: c for c in SURV['pfs_mm']}
    lead = (f'Median follow-up from biopsy was {allf["fu"]:.1f} months, with {allf["pfs_events"]} progression '
            f'events and {allf["deaths"]} deaths. Median PFS was '
            + '; '.join(f'{fm(pm[e]["median"], 1, "not reached")} months in {e}' for e in MM_KM if e in pm) + '.')
    return (sec_header('survival', 'Survival', 'Progression and survival from biopsy', lead) +
            card('Follow-up', 'Median follow-up by reverse Kaplan–Meier on OS. Excluded = zero follow-up or '
                 'PFS longer than OS (listed under Data sources and QC).', ftab) +
            '<div class="two">' + c_pfs + c_os + '</div>' + c_pre +
            '<div class="two">' + c_st + c_sto + '</div>' + c_mul + c_mulo + c_sw)


def section_longitudinal():
    L = R['longitudinal']
    rows = []
    for r in L['rows']:
        chips = ''.join(f'<span class="chip {"base" if s["base"] else ""}">{s["seq"]} · {esc(s["time"])} · '
                        f'{esc(s["method"])} · {s["cells"]} cells'
                        + (f' · Dara {esc(s["dara"]).lower()}' if s.get('dara') else '') + '</span>'
                        for s in r['samples'])
        rows.append([r['p'], r['study'], r['entity'], chips])
    times = ', '.join(f'{k} {v}' for k, v in L['times'].items())
    lead = (f'{L["n_pat"]} patients contribute {L["n_samples"]} samples. The first biopsy (outlined) is the one '
            f'used everywhere else in this report. Later time points: {times}.')
    return (sec_header('longitudinal', 'Repeat biopsies', 'Patients sampled more than once', lead) +
            card('Biopsies per patient', 'Each chip: biopsy sequence · time point · platform · malignant cells '
                 '· daratumumab status at that biopsy.', S.tbl(['Patient', 'Study', 'Entity', 'Biopsies'], rows,
                                                              num_from=99)))


def section_cart():
    C = CART
    m = C['meta']
    cols = C['cols']
    ccol = {'RRMM': ENT_C['RRMM'], 'AL': ENT_C['AL'], 'Total': 'var(--text-primary)'}
    t = table1_html(C['table'], cols, C['n_cols'], ccol)
    ag = C['agents']
    d = ag[0]['d'] if ag else 0
    rows = [dict(label=a['name'], n=a['d'], counts={'Not given': a['d'] - a['exposed'],
                                                     'Exposed': a['exposed'] - a['refractory'],
                                                     'Refractory': a['refractory']}, missing=0) for a in ag]
    rows.sort(key=lambda r: -(r['counts']['Exposed'] + r['counts']['Refractory']))
    c_ag = card('Prior therapy by agent', f'{d} patients with a baseline treatment record; '
                f'{len(C["no_baseline"])} have none ({esc(", ".join(C["no_baseline"]))}).',
                legend_levels(EXPO_LV, EXPO_C, EXPO_LAB, missing=False) +
                S.hstack(rows, EXPO_LV, EXPO_C, show_missing=False, rowh=26),
                stack_table(rows, EXPO_LV, EXPO_LAB))
    M = C['matrix']
    mx = S.matrix(M['agents'], M['rows'], {'RRMM': ENT_C['RRMM'], 'AL': ENT_C['AL']}, cell=16, rowh=12)
    c_mx = card('Every patient, every agent', 'Dot = in the last line before biopsy.',
                S.legend([('Not given', 'var(--x0)'), ('Exposed, not refractory', 'var(--x1)'),
                          ('Refractory', 'var(--x2)')]) + f'<div class="chwrap">{mx}</div>')
    br = C['br_order']
    brc = {k: BR_C[k.split('/')[0]] if k.endswith('-') or k == 'PD' else
           f'color-mix(in oklab, {BR_C[k.split("/")[0]]} 55%, var(--surface-1))' for k in br}
    bro = [dict(label=b['group'], n=b['n'], counts=b['counts'], missing=b['missing']) for b in C['best']]
    c_br = card('Best response to CAR-T', 'IMWG best response with MRD status; MRD-positive responses are the '
                'paler step of each colour.', legend_levels(br, brc) + S.hstack(bro, br, brc, W=560, lmargin=70),
                stack_table(bro, br))
    lm = [dict(label=f'{x["k"][:-1]} months', n=x['R'] + x['NR'] + x['unknown'],
               counts={'R': x['R'], 'NR': x['NR']}, missing=x['unknown']) for x in C['landmarks']]
    c_lm = card('Progression-free at each landmark', 'R = progression-free at the landmark (CART_response_*). '
                'cart_p78 is unknown from 6 months and cart_p80 / cart_p82 at 12 months (CART repo clinical queries).',
                legend_levels(['R', 'NR'], RESP_C, {'R': 'Progression-free (R)', 'NR': 'Progressed (NR)'}) +
                S.hstack(lm, ['R', 'NR'], RESP_C, W=560, lmargin=90, missing_label='Unknown'),
                stack_table(lm, ['R', 'NR']))
    sv = C['surv']
    ticks = sv['ticks']
    allc = {'All': 'var(--accent)'}
    p_all = km_card('PFS from infusion', f'All {C["n"]} patients; cart_p10 is not in this cohort. 95% CI shaded.',
                    sv['pfs'], allc, xlab='months from CAR-T infusion', xmax=36, ticks=ticks)
    o_all = km_card('OS from infusion', None, sv['os'], allc, xlab='months from CAR-T infusion', ylab='Alive',
                    xmax=36, ticks=ticks)
    dzc = {'RRMM': ENT_C['RRMM'], 'AL': ENT_C['AL']}
    p_dz = km_card('PFS by disease', f'{C["disease"].get("AL", 0)} AL patients only; read as description.',
                   sv['pfs_dz'], dzc, xlab='months from CAR-T infusion', xmax=36, ticks=ticks)
    o_dz = km_card('OS by disease', None, sv['os_dz'], dzc, xlab='months from CAR-T infusion', ylab='Alive',
                   xmax=36, ticks=ticks)
    sw = [dict(r, e=r['e'], post=None) for r in C['swimmer']]
    swt = S.tbl(['Patient', 'Disease', 'Best response', 'PFS, mo', 'Progressed', 'Follow-up, mo', 'Died'],
                [[r['p'], r['e'], r['br'] or '—', fm(r['pfs'], 1), 'yes' if r['prog'] else '', fm(r['os'], 1),
                  'yes' if r['dead'] else ''] for r in C['swimmer']], num_from=3)
    c_sw = card('Every patient after infusion', 'Bar = follow-up after infusion; diamond = progression; '
                'cross = death. Sorted by PFS. cart_p10, excluded from continuous PFS in the CART repo, is not '
                'in this cohort.',
                S.legend([('RRMM', ENT_C['RRMM']), ('AL', ENT_C['AL'])]) +
                S.swimmer(sorted(sw, key=lambda r: (r['e'] != 'RRMM', -(r['pfs'] or 0))),
                          {'RRMM': ENT_C['RRMM'], 'AL': ENT_C['AL']}, rowh=11, xlab='months from infusion'),
                swt)
    drop = m['dropped']
    lead = (f'The CAR-T cohort is the SPID object from <code>cart_mm_project</code> ({m["n_patients_object"]} '
            f'patients). After removing healthy donors ({m["n_non_healthy"]} left), {C["n"]} patients have at least '
            f'{m["min_cells"]} malignant cells ({C["disease"].get("RRMM", 0)} RRMM, {C["disease"].get("AL", 0)} AL; '
            f'median {C["cells"]["med"]:.0f} malignant cells, range {C["cells"]["lo"]}–{C["cells"]["hi"]}). '
            f'Outcomes are the CAR-T trial\'s own: best response, landmark PFS and PFS / OS from infusion '
            f'(data cut-off 9 April 2024), with that repo\'s clinical-query handling.')
    nb = C['not_in_bp']
    miss = (f'{esc(", ".join(nb))} {"is" if len(nb) == 1 else "are"} not, because no sample of '
            f'{"theirs" if len(nb) > 1 else "that patient"} meets this cohort\'s rule. ' if nb else '')
    ov = (f'<p class="note">{len(C["overlap"])} of the {C["n"]} patients are also in the Blueprint baseline cohort '
          f'above, from the same SPID cells, so this is not an independent cohort. {miss}'
          f'Median follow-up after infusion was {fm(sv["fu"], 1)} months.</p>')
    dtab = S.tbl(['Patient', 'Disease', 'Malignant cells'],
                 [[x['patient'], x['disease'], x['malignant_cells']] for x in drop])
    return (sec_header('cart', 'CAR-T cohort', 'CAR-T cohort, ≥ 50 malignant cells', lead) + ov +
            card('Baseline characteristics', 'Same conventions as Table 1. Biopsy to infusion is in days.',
                 t, '<p class="cap">Patients left out for fewer than 50 malignant cells.</p>' + dtab) +
            c_ag + c_mx + '<div class="two">' + c_br + c_lm + '</div>' +
            '<div class="two">' + p_all + o_all + '</div><div class="two">' + p_dz + o_dz + '</div>' + c_sw)


def section_qc():
    q = QC
    diffs = S.tbl(['Sample', 'Column', 'Object (h5ad)', 'CRF 2026'],
                  [[d['sample'], esc(d['column']), d['h5ad'] if d['h5ad'] is not None else 'missing',
                    d['crf2026'] if d['crf2026'] is not None else 'missing'] for d in q['diffs']], num_from=99)
    nc = S.tbl(['Patient', 'Study', 'Entity', 'Entity from'],
               [[x['p'], x['study'], x['entity'], x['src']] for x in q['no_clinical_detail']], num_from=99)
    cov = S.tbl(['Variable', 'Patients with data'], [[k, v] for k, v in q['variable_coverage'].items()])
    items = f'''<ul class="plain">
<li><b>CRF code mismatch to check.</b> {esc(q["hmc_query"])}</li>
<li><b>tlv102.</b> {esc(q["tlv102"])}</li>
<li><b>Deaths without a PFS event</b> ({esc(", ".join(q["death_without_pfs_event"]))}): death at or before the PFS time with PFS event = 0. PFS is used as recorded.</li>
<li><b>Zero follow-up, excluded from survival</b> ({esc(", ".join(q["zero_followup"]))}): OS time 0 with no death. Kept, they would add nothing to the curves but pull the reverse-KM follow-up estimate towards 0.</li>
<li><b>PFS longer than OS, excluded from survival</b> ({esc(", ".join(q["pfs_gt_os"]) or "none")}).</li>
<li><b>Time without its event flag, or the reverse</b> (PFS: {esc(", ".join(q["incomplete_pair"].get("pfs", [])) or "none")}; OS: {esc(", ".join(q["incomplete_pair"].get("os", [])) or "none")}): that endpoint is set missing so event counts, curves and at-risk numbers agree.</li>
<li><b>Agents in the last line but blank in all prior lines</b> ({esc("; ".join(f"{k}: {', '.join(v)}" for k, v in q["block2_only"].items()) or "none")}): block 2 is a subset of block 1, so block 1 takes the block-2 value.</li>
<li><b>Empty treatment records treated as missing</b> ({esc(", ".join(q["empty_record"]))}): no line count and no agent recorded. The CRF fills some history flags with 0 for every row, which would otherwise code these patients as "not given" for every drug. The 2026 CRF also blanks their triple / penta flags.</li>
<li><b>BISE screen failures</b> ({esc(", ".join(q["bise_screen_fail"]))}): sampled at screening, no arm, no outcome.</li>
<li><b>Post-biopsy line by study design</b> for {q["post_src"].get("by study design", 0)} patients with no line in the sheet: Kydar → DKRd, CAR-T → CAR-T, Transplant → ASCT.</li>
<li><b>One new CRF match</b> ({esc(", ".join(q["crf"]["crf_new"]) or "none")}) once zero-padding in codes is ignored (trans_tlv29 = trans_TLV029).</li>
<li><b>Colours.</b> House palettes (<code>src/palettes.py</code>) were checked with the dataviz colour-vision validator. The disease-entity colours (including <code>non_naive_NDMM</code> for post-induction NDMM) failed (MGUS and NDMM too pale, RRMM and AL indistinguishable under protanopia) and were moved in lightness and chroma, keeping their hues. The poor-response steps of <code>response_colors</code> were brought into one warm hue band. Study and R / NR colours needed only small shifts.</li>
</ul>'''
    return (sec_header('qc', 'Data sources and QC', 'Data sources and checks') + card('Open questions and handling', None, items) +
            '<div class="two">' +
            card(f'CRF 2026 vs the object ({len(q["diffs"])} cells)', 'Every cell where the 2026 CRF differs from the '
                 'annotation stored in the h5ad, for samples matched before. The CRF value is used.', diffs) +
            card(f'Patients without a clinical record ({len(q["no_clinical_detail"])})', 'Excluding BISE, whose '
                 'clinical data come from the trial table.', nc) + '</div>' +
            card('Coverage of key variables', f'Patients (of {R["meta"]["n_patients"]}) with each variable recorded.', cov))


JS = r'''
(function(){
var tt=document.getElementById('tt');
function place(x,y){var r=tt.getBoundingClientRect();var L=x+14,T=y+14;if(L+r.width>innerWidth-8)L=x-r.width-14;if(T+r.height>innerHeight-8)T=y-r.height-14;tt.style.left=Math.max(4,L)+'px';tt.style.top=Math.max(4,T)+'px';}
function show(el,x,y){var lines=el.getAttribute('data-tip').split('\n');tt.replaceChildren();lines.forEach(function(l,i){var d=document.createElement('div');d.textContent=l;if(i===0)d.className='t1';tt.appendChild(d);});tt.style.opacity='1';place(x,y);}
var cur=null;
document.addEventListener('pointerover',function(e){var el=e.target.closest('[data-tip]');if(!el)return;cur=el;el.classList.add('hov');show(el,e.clientX,e.clientY);});
document.addEventListener('pointermove',function(e){if(cur&&e.target.closest('[data-tip]')===cur)place(e.clientX,e.clientY);});
document.addEventListener('pointerout',function(e){var el=e.target.closest('[data-tip]');if(el){el.classList.remove('hov');if(el===cur){cur=null;tt.style.opacity='0';}}});
document.addEventListener('focusin',function(e){var el=e.target.closest('[data-tip]');if(!el)return;var r=el.getBoundingClientRect();show(el,r.right,r.top);});
document.addEventListener('focusout',function(){tt.style.opacity='0';});
document.querySelectorAll('svg.km').forEach(function(svg){
  var D;try{D=JSON.parse(svg.getAttribute('data-km'));}catch(err){return;}
  var hit=svg.querySelector('.kmhit'),xh=svg.querySelector('.xhair');
  hit.addEventListener('pointermove',function(e){
    var pt=svg.createSVGPoint();pt.x=e.clientX;pt.y=e.clientY;var p=pt.matrixTransform(svg.getScreenCTM().inverse());
    var t=(p.x-D.x0)/(D.x1-D.x0)*D.xmax;if(t<0)t=0;
    xh.setAttribute('x1',p.x);xh.setAttribute('x2',p.x);xh.setAttribute('visibility','visible');
    tt.replaceChildren();var h=document.createElement('div');h.className='t1';h.textContent=t.toFixed(1)+' months';tt.appendChild(h);
    D.c.forEach(function(c){var s=1;for(var i=0;i<c.t.length;i++){if(c.t[i]<=t)s=c.s[i];else break;}
      var past=t>c.t[c.t.length-1];var row=document.createElement('div');row.className='kmr';
      var k=document.createElement('i');k.style.background=c.col;row.appendChild(k);
      var v=document.createElement('b');v.textContent=past?'—':Math.round(100*s)+'%';row.appendChild(v);
      var l=document.createElement('span');l.textContent=c.g;row.appendChild(l);tt.appendChild(row);});
    tt.style.opacity='1';place(e.clientX,e.clientY);});
  hit.addEventListener('pointerleave',function(){xh.setAttribute('visibility','hidden');tt.style.opacity='0';});
});
})();
'''


def build():
    toc = [('cohort', 'Cohort'), ('table1', 'Table 1'), ('demographics', 'Demographics'),
           ('fish', 'Cytogenetics'), ('prior', 'Prior therapy'), ('after', 'After biopsy'),
           ('response', 'Response'), ('survival', 'Survival'), ('longitudinal', 'Repeat biopsies'),
           ('cart', 'CAR-T cohort'), ('qc', 'Data and QC')]
    head = f'''<title>Blueprint Cohort Baseline</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Serif:wght@600&display=swap">
<style>{CSS}</style>'''
    body = f'''<div class="wrap">
<header class="top">
<div class="kicker">Blueprint · {esc(R["meta"]["label"])} · first biopsy per patient</div>
<h1>Blueprint cohort baseline</h1>
<p class="sub">Clinical characteristics, cytogenetics, treatment before and after the biopsy, response and survival for the {R["meta"]["n_patients"]} Blueprint patients selected by the rule <i>{esc(R["meta"]["label"])}</i>, with the CAR-T cohort described in its own final section.</p>
<ul class="toc">{"".join(f'<li><a href="#{a}">{esc(b)}</a></li>' for a, b in toc)}</ul>
</header>
{kpis()}
{section_cohort()}
{section_table1()}
{section_demo()}
{section_fish()}
{section_prior()}
{section_after()}
{section_response()}
{section_survival()}
{section_longitudinal()}
{section_cart()}
{section_qc()}
<footer>Built {R["meta"]["generated"]} by <code>cohort_characterisation/bpc_*.py</code> (rule <code>{esc(R["meta"]["tag"])}</code>) from the Blueprint {esc(QC["source"])}, the hospital CRF, the BISE trial patient table and <code>cart_mm_project</code>'s CAR-T object. Patient codes are the project's pseudonymised codes; the report contains no calendar dates. Descriptive statistics only.</footer>
</div>
<div id="tt" role="tooltip"></div>
<script>{JS}</script>'''
    art = head + '\n' + body
    full = f'<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">\n{head}\n</head>\n<body>\n{body}\n</body>\n</html>\n'
    out, out_art = R_OUT['full'], R_OUT['art']
    out.write_text(full)
    out_art.write_text(art)
    print('wrote', out, f'{out.stat().st_size / 1e3:.0f} kB;', out_art.name)


R_OUT = {}


def main(cfg=Cfg()):
    setup(cfg)
    R_OUT.update(full=cfg.outdir / 'bpc_report.html', art=cfg.outdir / 'bpc_report_artifact.html')
    build()


if __name__ == '__main__':
    main(from_args(desc='Full HTML report for one cohort rule')[0])
