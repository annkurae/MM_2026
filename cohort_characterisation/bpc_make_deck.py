# -*- coding: utf-8 -*-
"""One cohort's bpc_results.json -> a 16:9 HTML slide deck plus every chart as
SVG + PNG for PowerPoint.

    python bpc_make_deck.py --gate Malignant --min-cells 50
    python bpc_make_deck.py --gate all --min-cells 100

Writes out/<tag>/bpc_deck.html (full document, open locally),
out/<tag>/bpc_deck_artifact.html (same page without the document skeleton) and
out/<tag>/charts/NN_<name>.svg|png. Slide headlines are computed from the JSON,
so they stay true for any selection rule.

The deck is deliberately light-only: slides are presented and pasted into
PowerPoint on white, so one validated light palette serves both.
"""
import json
import re
from pathlib import Path

import bpc_deck_svg as DS
import bpc_svg as S
from bpc_config import from_args
from bpc_make_report import (BR_C, ENT_C, EXPO_C, EXPO_LAB, EXPO_LV, JS, LINES_C, MM_KM, ORD3,
                             RESP_C, SER, ST_C, TRIAL_C)
from bpc_svg import esc, fm, pct

HERE = Path(__file__).resolve().parent
W1, W2 = 1168, 570          # full-width and half-width panel, slide px

DECK_CSS = """
:root{--k:1}
html,body{background:var(--plane)}
.deck{display:flex;flex-direction:column;align-items:center;gap:14px;padding-block:14px 40px;
 padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px))}
.bar{display:flex;align-items:center;gap:10px;flex-wrap:wrap;width:100%;max-width:calc((100vh - 96px) * 16 / 9);min-width:min(100%,320px)}
.bar .name{font-family:var(--f-mono);font-size:11px;letter-spacing:.08em;text-transform:uppercase;color:var(--muted);margin-right:auto;min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
.bar button{font:500 13px var(--f-body);color:var(--text-primary);background:var(--card);border:1px solid var(--border);border-radius:8px;padding:6px 12px;cursor:pointer}
.bar button:hover{border-color:var(--accent)}
.bar button:focus-visible{outline:2px solid var(--accent);outline-offset:2px}
.bar .count{font-family:var(--f-mono);font-size:12.5px;color:var(--text-secondary);min-width:64px;text-align:center}
.frames{width:100%;max-width:calc((100vh - 96px) * 16 / 9);min-width:min(100%,320px);display:grid;gap:22px}
.grid-mode .frames{max-width:1100px}
.frame{position:relative;width:100%;aspect-ratio:16/9;overflow:hidden;border-radius:10px;
 box-shadow:0 1px 2px rgba(16,18,17,.08),0 8px 28px rgba(16,18,17,.08);background:var(--card)}
.frame>.slide{position:absolute;left:0;top:0;transform-origin:0 0;transform:scale(var(--k))}
.slide{width:1280px;height:720px;background:var(--card);padding:40px 56px 30px;display:grid;
 grid-template-rows:auto minmax(0,1fr) auto;gap:16px;color:var(--text-primary)}
.s-head{display:grid;gap:4px}
.s-kick{font-family:var(--f-mono);font-size:12px;letter-spacing:.1em;text-transform:uppercase;color:var(--accent)}
.s-title{font-family:var(--f-display);font-weight:600;font-size:30px;line-height:1.15;margin:0;text-wrap:balance;letter-spacing:-.01em}
.s-sub{font-size:16px;color:var(--text-secondary);margin:0;max-width:none}
.s-body{display:grid;gap:28px;min-height:0}
.s-body.c2{grid-template-columns:1fr 1fr}
.s-body.c2w{grid-template-columns:1.25fr 1fr}
.s-body.g4{grid-template-columns:1fr 1fr;grid-template-rows:1fr 1fr;gap:18px 28px}
.panel{display:flex;flex-direction:column;min-height:0;min-width:0;margin:0}
.panel .ph{font-size:16.5px;font-weight:600;margin:0 0 2px}
.panel .pc{font-size:13.5px;color:var(--muted);margin:0 0 6px;max-width:none}
.panel .lg{margin:0 0 6px;font-size:14.5px;gap:4px 18px}
.panel .lg .sw.rect{width:13px;height:13px}
.svgbox{flex:1;min-height:0;display:flex;align-items:flex-start;justify-content:center}
.svgbox>svg{width:100%;height:100%;max-height:100%}
.s-foot{display:flex;justify-content:space-between;gap:20px;font-size:12.5px;color:var(--muted);border-top:1px solid var(--grid);padding-top:8px}
.s-foot .src{max-width:960px}
__DECK_TEXT__
.title-slide{grid-template-rows:auto 1fr auto}
.title-slide .s-title{font-size:46px;max-width:900px}
.title-slide .s-sub{font-size:18px;max-width:900px}
.title-slide .s-body{align-content:end}
.kpis{display:grid;grid-template-columns:repeat(3,1fr);gap:16px;align-content:end}
.kpi{border:1px solid var(--border);border-radius:12px;padding:16px 18px;background:var(--surface-1)}
.kpi .l{font-family:var(--f-mono);font-size:11px;letter-spacing:.08em;text-transform:uppercase;color:var(--muted)}
.kpi .v{font-size:38px;font-weight:600;letter-spacing:-.02em;line-height:1.1;margin-top:4px}
.kpi .n{font-size:13px;color:var(--text-secondary);margin-top:2px}
.ents{display:grid;gap:10px;align-content:start}
.ent{display:grid;grid-template-columns:14px 170px 54px 1fr;gap:10px;align-items:baseline;font-size:15.5px}
.ent i{width:12px;height:12px;border-radius:3px;display:inline-block;background:var(--c);align-self:center}
.ent b{font-variant-numeric:tabular-nums;text-align:right}
.ent span{color:var(--text-secondary);font-size:14px}
.big{font-size:56px;font-weight:600;letter-spacing:-.03em;line-height:1}
.bigsub{font-size:15px;color:var(--text-secondary);margin:6px 0 16px}
ul.rules{margin:4px 0 0;padding-left:18px;font-size:15px;color:var(--text-secondary);display:grid;gap:3px}
ul.notes{margin:0;padding-left:18px;font-size:15.5px;color:var(--text-secondary);display:grid;gap:7px;columns:2;column-gap:40px}
ul.notes li{break-inside:avoid}
.deck:not(.grid-mode) .frame:not(.on){display:none}
@media (max-width:640px){.bar .name{display:none}}
"""

DECK_JS = r"""
(function(){
var deck=document.querySelector('.deck'),frames=[].slice.call(document.querySelectorAll('.frame')),
 cnt=document.getElementById('cnt'),i=0;
function fit(){frames.forEach(function(f){var w=f.clientWidth||f.parentNode.clientWidth;f.style.setProperty('--k',(w/1280).toFixed(5));});}
function go(n){i=Math.max(0,Math.min(frames.length-1,n));frames.forEach(function(f,k){f.classList.toggle('on',k===i);});
 cnt.textContent=(i+1)+' / '+frames.length;try{history.replaceState(null,'','#s'+(i+1));}catch(e){}fit();}
document.getElementById('prev').addEventListener('click',function(){go(i-1);});
document.getElementById('next').addEventListener('click',function(){go(i+1);});
document.getElementById('mode').addEventListener('click',function(e){var g=deck.classList.toggle('grid-mode');
 e.currentTarget.textContent=g?'One slide':'All slides';e.currentTarget.setAttribute('aria-pressed',g?'true':'false');fit();
 if(!g)frames[i].scrollIntoView({block:'nearest'});});
document.addEventListener('keydown',function(e){if(e.target.closest&&e.target.closest('input,textarea'))return;
 if(deck.classList.contains('grid-mode'))return;
 if(['ArrowRight','PageDown',' '].indexOf(e.key)>=0){e.preventDefault();go(i+1);}
 else if(['ArrowLeft','PageUp'].indexOf(e.key)>=0){e.preventDefault();go(i-1);}
 else if(e.key==='Home'){go(0);}else if(e.key==='End'){go(frames.length-1);}});
if(window.ResizeObserver){new ResizeObserver(fit).observe(document.querySelector('.frames'));}
window.addEventListener('resize',fit);
var m=/^#s(\d+)$/.exec(location.hash||'');go(m?parseInt(m[1],10)-1:0);
})();
"""


class Deck:
    def __init__(self, R, cfg):
        self.R, self.cfg = R, cfg
        self.slides = []
        self.charts = cfg.outdir / 'charts'
        for f in self.charts.glob('*.*'):
            f.unlink()
        self.nchart = 0

    # ---------------------------------------------------------- building blocks
    def chart(self, name, svg, title=None, cap=None, legend=None, legend_html=True):
        """Export the chart and return its slide panel."""
        self.nchart += 1
        fname = f'{len(self.slides) + 1:02d}_{name}'
        DS.export(fname, svg, self.charts, legend=legend, title=title)
        lg = S.legend(legend) if (legend and legend_html) else ''
        return (f'<figure class="panel">' + (f'<p class="ph">{esc(title)}</p>' if title else '') +
                (f'<p class="pc">{cap}</p>' if cap else '') + lg +
                f'<div class="svgbox">{svg}</div></figure>')

    def add(self, kick, title, body, layout='', sub=None, foot=None, cls=''):
        self.slides.append(dict(kick=kick, title=title, body=body, layout=layout, sub=sub,
                                foot=foot, cls=cls))

    def html(self):
        R = self.R
        n = len(self.slides)
        out = []
        for k, s in enumerate(self.slides):
            foot = (f'<div class="s-foot"><span class="src">{s["foot"] or ""}</span>'
                    f'<span>{esc(R["meta"]["label"])} · first qualifying biopsy per patient · {k + 1} / {n}</span></div>')
            out.append(
                f'<section class="frame" aria-label="Slide {k + 1}: {esc(re.sub("<[^>]+>", "", s["title"]))}">'
                f'<div class="slide {s["cls"]}"><div class="s-head"><div class="s-kick">{esc(s["kick"])}</div>'
                f'<h2 class="s-title">{s["title"]}</h2>' + (f'<p class="s-sub">{s["sub"]}</p>' if s['sub'] else '') +
                f'</div><div class="s-body {s["layout"]}">{s["body"]}</div>{foot}</div></section>')
        return ''.join(out)


# ------------------------------------------------------------------ helpers
def stacked_rows(blocks, skip=('Unknown',)):
    return [dict(label=b['group'], n=b['n'], counts=b['counts'], missing=b['missing'])
            for b in blocks if b['group'] not in skip and b['n']]


def leg(levels, colors, labels=None, missing='Not recorded'):
    items = [((labels or {}).get(lv, lv), colors[lv]) for lv in levels]
    if missing:
        items.append((missing, 'var(--surface-1)', 'miss'))
    return items


def t1(R, label, sec=None):
    for s in R['table1']:
        if sec and s['title'] != sec:
            continue
        for r in s['rows']:
            if r['label'] == label:
                return r['cells']
    return {}


def heat_cells(rows, cols, get):
    out = {}
    for r in rows:
        out[r] = {}
        for c in cols:
            n, d, extra = get(r, c)
            out[r][c] = (dict(v=None, txt='—') if not d else
                         dict(v=n / d, txt=f'{n}/{d}', tip=[f'{100 * n / d:.0f}%', f'{r} · {c}'] + (extra or [])))
    return out


# ------------------------------------------------------------------ slides
ENT_LM = 175                 # label margin for rows named by entity ('NDMM post-induction')
LLV = ['0', '1', '2', '3', '≥ 4']
LLAB = {k: f'{k} lines' if k != '1' else '1 line' for k in LLV}


def regimen_items(x):
    return x['items'] + ([dict(name=f'Other ({x["other_kinds"]} regimens)', n=x['other'], color='var(--st-other)')]
                         if x['other'] else [])


def build(R, cfg):
    D = Deck(R, cfg)
    m, q = R['meta'], R['qc']
    N = m['n_patients']
    ents = [e for e in m['entities'] if e != 'Unknown']
    ncol = m['n_cols']
    cov = R['coverage']
    n_rec = cov['overall']['Hospital CRF'] + cov['overall']['BISE trial table']
    age = t1(R, 'Age at biopsy')
    lines = t1(R, 'Prior lines of therapy')
    fu_all = next(f for f in R['survival']['followup'] if f['group'] == 'All')
    nr = ncol.get('RRMM', 0)
    E = R['exposure']
    dara = next((c for c in E['classes'].get('RRMM', []) if c['name'] == 'Anti-CD38'), None)
    rl = lines.get('RRMM', {})
    src_note = (f'Blueprint {esc(q["source"])}; hospital CRF (2026 export) and BISE trial table. '
                f'Patients at their first qualifying biopsy.')
    fc = ents + ['Total']

    # ============================================================ cohort
    # 1 -- title
    kp = [('Patients', f'{N}', f'one biopsy each · {q["n_repeat"]} later biopsies set aside'),
          ('Relapsed / refractory MM', f'{nr}', f'{pct(nr, N)} of patients'),
          ('With clinical data', f'{n_rec}', f'{pct(n_rec, N)} of patients'),
          ('Prior lines, RRMM', fm(rl.get('med'), 0),
           f'median · IQR {fm(rl.get("q1"), 0)}–{fm(rl.get("q3"), 0)} · range {fm(rl.get("lo"), 0)}–{fm(rl.get("hi"), 0)}'),
          ('Anti-CD38 refractory, RRMM', f'{dara["counts"]["Refractory"]}' if dara else '—',
           f'of {dara["d"]} with a treatment record ({pct(dara["counts"]["Refractory"], dara["d"])})' if dara else ''),
          ('Follow-up', f'{fm(fu_all["fu"], 1)} mo', f'median from biopsy · {fu_all["deaths"]} deaths')]
    body = '<div></div><div class="kpis">' + ''.join(
        f'<div class="kpi"><div class="l">{esc(a)}</div><div class="v">{esc(b)}</div><div class="n">{esc(c)}</div></div>'
        for a, b, c in kp) + '</div>'
    D.add('Blueprint · baseline characteristics', 'Blueprint cohort: prior lines, regimens and baseline characteristics',
          body, sub=f'Cohort rule: {esc(m["label"])}; each patient at their first qualifying biopsy. Built {esc(m["generated"])}.',
          cls='title-slide', foot=src_note)

    # 2 -- inclusion criteria
    inc = R['inclusion']
    steps = DS.steps_svg(inc['steps'], W=W1, bh=62, gap=10)
    plat = ', '.join(f'{k} {v}' for k, v in inc['platform'].items())
    tis = ', '.join(f'{k} {v}' for k, v in inc['tissue'].items())
    body = (D.chart('inclusion_criteria', steps) +
            f'<ul class="rules">{"".join(f"<li>{esc(x)}</li>" for x in inc["rules"])}'
            f'<li>The {N} biopsies used, by platform: {esc(plat)}; by tissue: {esc(tis)}.</li></ul>')
    D.add('Cohort', f'Inclusion criteria: {N} patients, one biopsy each', body,
          foot='Change the rule with --gate / --min-cells (e.g. --gate all --min-cells 100) and rebuild.')

    # 3 -- clinical data availability
    lv = ['Hospital CRF', 'BISE trial table']
    scol = {'Hospital CRF': 'var(--s1)', 'BISE trial table': 'var(--st-bise)'}
    rows = [dict(label=b['group'], n=b['n'], counts={k: b['counts'][k] for k in lv},
                 missing=b['counts']['No clinical record']) for b in cov['by_entity']]
    c_src = D.chart('clinical_data_source_by_entity',
                    S.hstack(rows, lv, scol, W=W2, lmargin=ENT_LM, missing_label='No clinical record', pct_of_known=False),
                    title='Source of clinical data, by entity', legend=leg(lv, scol, missing='No clinical record'))
    vr = [dict(label=v['label'], n=v['d'], counts={'Recorded': v['n']}, missing=v['d'] - v['n'])
          for v in cov['variables']]
    c_var = D.chart('variable_coverage',
                    S.hstack(vr, ['Recorded'], {'Recorded': 'var(--accent)'}, W=W2, lmargin=200, rowh=26,
                             pct_of_known=False),
                    title='Patients with each variable recorded',
                    legend=[('Recorded', 'var(--accent)'), ('Not recorded', 'var(--surface-1)', 'miss')])
    big = (f'<div><div class="big">{n_rec} <span style="font-size:28px;color:var(--muted)">/ {N}</span></div>'
           f'<p class="bigsub">patients have clinical data ({pct(n_rec, N)}): {cov["overall"]["Hospital CRF"]} from the '
           f'hospital CRF, {cov["overall"]["BISE trial table"]} from the BISE trial table. '
           f'{cov["overall"]["No clinical record"]} have none.</p></div>')
    D.add('Cohort', f'Clinical data are available for {n_rec} of {N} patients ({pct(n_rec, N)})',
          f'<div class="panel">{big}{c_src[len("<figure class=\"panel\">"):-len("</figure>")]}</div>' + c_var, 'c2',
          foot='Recorded = non-missing at the first qualifying biopsy. Survival excludes zero follow-up and PFS > OS.')

    # 4 -- denominators (RRMM): why the numbers differ between charts
    DN = R['denominators']
    dcol = {'Hospital CRF': 'var(--s1)', 'BISE trial table': 'var(--st-bise)', 'No clinical record': 'var(--st-other)'}
    if DN['n']:
        dn = DS.denom_svg(DN['rows'], DN['n'], dcol, W=W1, rowh=40, lmargin=440)
        sn = DN['source_n']
        D.add('Cohort', f'Each RRMM chart counts the patients who have that variable ({DN["n"]} RRMM in total)',
              D.chart('rrmm_denominators', dn, legend=[('Hospital CRF', dcol['Hospital CRF']),
                                                       ('BISE trial table', dcol['BISE trial table']),
                                                       ('No clinical record', dcol['No clinical record']),
                                                       ('Not recorded', 'var(--surface-1)', 'miss')]), '',
              foot=f'RRMM data sources: {sn["Hospital CRF"]} hospital CRF, {sn["BISE trial table"]} BISE trial table '
                   f'(no drug history beyond PI / IMiD / daratumumab, no refractoriness, no regimen names), '
                   f'{sn["No clinical record"]} no clinical record (their line after biopsy, where shown, is the CAR-T study design).')

    # 4 -- entities x study
    sx = R['study_x_entity']
    rows = [dict(label=e, n=sum(sx['n'][i]), counts=dict(zip(sx['cols'], sx['n'][i])), missing=0)
            for i, e in enumerate(sx['rows']) if sum(sx['n'][i])]
    ch = D.chart('entity_by_study', S.hstack(rows, sx['cols'], ST_C, W=760, lmargin=ENT_LM, show_missing=False),
                 title='Patients per disease entity, by study', legend=[(s_, ST_C[s_]) for s_ in sx['cols']])
    dd_ = t1(R, 'Diagnosis detail').get('MGUS', {}).get('counts', {})
    mg_extra = ', '.join(f'{v} {k}' for k, v in dd_.items() if k in ('NDSPC', 'MGRS') and v)
    notes = {'AL': 'newly diagnosed + relapsed AL',
             'MGUS': f'incl. {mg_extra} (CRF)' if mg_extra else '',
             'NDMM naive': 'untreated at biopsy', 'NDMM post-induction': 'after induction (incl. pre-ASCT)',
             'Unknown': 'no CRF, cell label MM_Unknown', 'SMM': 'smouldering MM',
             'RRMM': 'relapsed / refractory MM'}
    lst = '<div class="ents">' + ''.join(
        f'<div class="ent"><i style="--c:{ENT_C[e]}"></i><span style="color:var(--text-primary)">{e}</span>'
        f'<b>{ncol[e]}</b><span>{pct(ncol[e], N)} · {esc(notes.get(e, ""))}</span></div>'
        for e in m['entities']) + '</div>'
    D.add('Cohort', f'{nr} of {N} patients ({pct(nr, N)}) are relapsed / refractory myeloma',
          ch + f'<div class="panel"><p class="ph">Disease entity at biopsy</p>{lst}</div>', 'c2w',
          foot='Entity from the CRF dyscrasia field (NDMM naive = code 10, post-induction = code 0); '
               'BISE patients RRMM by trial eligibility; otherwise the cell annotation.')

    # ============================================================ prior lines and regimens
    # 5 -- prior lines by entity + RRMM histogram
    rr = stacked_rows(R['lines'])
    c_l = D.chart('prior_lines_by_entity', S.hstack(rr, LLV, LINES_C, W=W2, lmargin=ENT_LM),
                  title='Prior lines of therapy, by entity', legend=leg(LLV, LINES_C, LLAB),
                  cap=f'All patients per entity (n at right); outlined = no line count. RRMM with a count: {rl.get("n", 0)}.')
    h = R['lines_rrmm_hist']
    items = [(k, v) for k, v in sorted(h.items(), key=lambda kv: int(kv[0]))]
    c_h = D.chart('rrmm_prior_lines', S.vbars(items, 'patients', W=W2, H=330, xlab='prior lines of therapy'),
                  title=f'RRMM: number of prior lines (n = {sum(h.values())})')
    D.add('Prior lines and regimens',
          f'RRMM patients had a median of {fm(rl.get("med"), 0)} prior lines (IQR {fm(rl.get("q1"), 0)}–'
          f'{fm(rl.get("q3"), 0)}, range {fm(rl.get("lo"), 0)}–{fm(rl.get("hi"), 0)})',
          c_l + c_h, 'c2', foot='Treatment regimens before the biopsy (CRF; BISE from the trial table).')

    # 6 -- prior lines by study (RRMM)
    ls = [dict(label=r['group'], n=r['n'], counts=r['counts'], missing=r['missing'])
          for r in R['lines_by_study_rrmm_stack'] if r['n']]
    c_ls = D.chart('rrmm_prior_lines_by_study', S.hstack(ls, LLV, LINES_C, W=W2 + 80, lmargin=140),
                   title='RRMM: prior lines, by study', legend=leg(LLV, LINES_C, LLAB),
                   cap='RRMM patients per study (n at right); outlined = no line count.')
    st = [x for x in R['lines_by_study_rrmm'] if x.get('n') or x.get('miss')]
    tb = DS.table_svg(['Study', 'n', 'Median [IQR]', 'Range', 'Not rec.'],
                      [[x['study'], str(x.get('n', 0)),
                        f'{fm(x["med"], 0)} [{fm(x["q1"], 0)}–{fm(x["q3"], 0)}]' if x.get('n') else '—',
                        f'{fm(x["lo"], 0)}–{fm(x["hi"], 0)}' if x.get('n') else '—', str(x.get('miss', 0))]
                       for x in st], W=480, first_w=150, rh=34)
    c_tb = D.chart('rrmm_prior_lines_by_study_table', tb, title='Median prior lines in RRMM, by study')
    meds = {x['study']: x.get('med') for x in st if x.get('n')}
    hl = ', '.join(f'{k} {fm(v, 0)}' for k, v in sorted(meds.items(), key=lambda kv: -(kv[1] or 0)))
    D.add('Prior lines and regimens', f'Median prior lines in RRMM by study: {hl}',
          c_ls + c_tb, 'c2w', foot='Study = where the biopsy was taken. CAR-T and BISE enrol after a defined number of lines.')

    # 7 -- named regimens (RRMM)
    rg = R['regimens']
    la, fa = rg['last'], rg['first_after']
    c_la = D.chart('rrmm_last_regimen_named',
                   S.hbars(regimen_items(la), W=W2, lmargin=185, rowh=28, denom=la['n'] - la['missing']),
                   title='Last line before biopsy', cap=f'{la["n"] - la["missing"]} of {la["n"]} RRMM with a named regimen')
    c_fa = D.chart('rrmm_first_regimen_after_named',
                   S.hbars(regimen_items(fa), W=W2, lmargin=185, rowh=28, denom=fa['n'] - fa['missing']),
                   title='Line after biopsy', cap=f'{fa["n"] - fa["missing"]} of {fa["n"]} RRMM with a named regimen')
    tl = f'{la["items"][0]["name"]} ({la["items"][0]["n"]})' if la['items'] else '—'
    tf = f'{fa["items"][0]["name"]} ({fa["items"][0]["n"]})' if fa['items'] else '—'
    D.add('Prior lines and regimens', f'RRMM regimens: most common in the last line before biopsy {tl}; in the line after biopsy {tf}',
          c_la + c_fa, 'c2', foot='The CRF names two regimens per patient: the last line before the biopsy and the line given after it '
                                  '(Post-Biopsy TL; BISE arm / study regimen where blank). Earlier lines are only a count plus an unordered '
                                  'list of agents, so e.g. first-line induction cannot be shown. V bortezomib, R lenalidomide, T thalidomide, '
                                  'C cyclophosphamide, d dex, D daratumumab, K carfilzomib, P pomalidomide, Sel selinexor, Tal talquetamab.')

    # 8 -- agents before vs after (RRMM), after split by trial
    BA = R['before_after']
    pb = S.paired_bars(BA['rows'], BA['d_before'], BA['d_after'], BA['trials'], TRIAL_C, W=W1, lmargin=175, rowh=28)
    dat = BA['d_after_by_trial']
    D.add('Prior lines and regimens', 'RRMM: each agent before the biopsy, and after it by trial',
          D.chart('rrmm_agents_before_after', pb,
                  cap=f'Before: % of {BA["d_before"]} RRMM with a drug history (daratumumab, PI, IMiD incl. BISE; other agents '
                      f'CRF only). After: % of {BA["d_after"]} RRMM with a recorded line after biopsy.',
                  legend=[('Before biopsy (any prior line)', 'var(--pre)')] + [(t, TRIAL_C[t]) for t in BA['trials']]),
          '', foot=f'Before: % of {BA["d_before"]} RRMM patients with a treatment record. After: % of {BA["d_after"]} with a '
                   f'recorded post-biopsy line (Kydar {dat["Kydar (DKRd)"]}, BISE {dat["BISE (Tal-D / Tal-DP / DPd)"]}, '
                   f'CAR-T {dat["CAR-T trial"]}, other care {dat["Other care"]}), from block 3 and the regimen name. Steroids left out.')

    # 9 -- drug class (RRMM) + class x entity
    rr = [dict(label=c['name'], n=c['d'] + c['miss'], counts=c['counts'], missing=c['miss'])
          for c in E['classes'].get('RRMM', []) if c['counts']['Exposed'] + c['counts']['Refractory']]
    dcls = {c['name']: c['d'] for c in E['classes'].get('RRMM', [])}
    c_c = D.chart('rrmm_drug_class', S.hstack(rr, EXPO_LV, EXPO_C, W=W2, lmargin=160, rowh=30),
                  title='RRMM: exposure by drug class', legend=leg(EXPO_LV, EXPO_C, EXPO_LAB, 'No treatment record'),
                  cap=f'PI / IMiD / anti-CD38: n = {dcls.get("PI", 0)} (incl. BISE); other classes: n = '
                      f'{dcls.get("Auto-SCT", 0)} (CRF drug history). Outlined = no record.')
    classes = [c['name'] for c in E['classes']['Total']]
    hc = heat_cells(classes, fc, lambda r, c: (
        lambda x: (x['counts']['Exposed'] + x['counts']['Refractory'], x['d'],
                   [f'{x["counts"]["Refractory"]} refractory'])
    )(E['classes'][c][classes.index(r)]))
    c_ch = D.chart('drug_class_by_entity', DS.heat_svg(classes, fc, hc, W=W2 + 40, lmargin=160, ch=30,
                                                       col_labels={'NDMM naive': 'ND naive', 'NDMM post-induction': 'ND post-ind.'}),
                   title='Exposed / with a treatment record, all entities', cap='Shading = share exposed (incl. refractory)')
    D.add('Prior lines and regimens',
          (f'{dara["counts"]["Refractory"]} of {dara["d"]} RRMM patients with a treatment record were anti-CD38 refractory'
           if dara else 'Exposure by drug class'),
          c_c + c_ch, 'c2', foot='Block 1 of the drug sheet (all lines before biopsy): 1 = exposed, 2 = refractory. '
                                 'Refractory is part of exposed. BISE: exposure only, refractoriness not recorded.')

    # 10 -- agents (RRMM), exposed vs refractory
    ag = [dict(label=a['name'], n=a['d'] + a['miss'], counts=a['counts'], missing=a['miss'])
          for a in E['agents'].get('RRMM', []) if a['counts']['Exposed'] + a['counts']['Refractory']]
    ag.sort(key=lambda a: -(a['counts']['Exposed'] + a['counts']['Refractory']))
    top = [a['label'] for a in ag[:3]]
    D.add('Prior lines and regimens', f'Most common prior agents in RRMM: {", ".join(top)}',
          D.chart('rrmm_agents_refractory', S.hstack(ag, EXPO_LV, EXPO_C, W=W1, lmargin=170, rowh=24),
                  title='RRMM: exposure and refractoriness by agent',
                  cap=f'Daratumumab: n = {next((a["d"] for a in E["agents"]["RRMM"] if a["key"] == "Daratumumab"), 0)} '
                      f'(incl. BISE, refractoriness not recorded there); other agents: n = '
                      f'{next((a["d"] for a in E["agents"]["RRMM"] if a["key"] == "Bortezomib"), 0)} (CRF drug history).',
                  legend=leg(EXPO_LV, EXPO_C, EXPO_LAB, 'No treatment record')), '',
          foot='Ordered by number of exposed patients. Dexamethasone as recorded in the sheet.')

    # 11 -- last regimen class + triple/penta
    rf = R['refractory_flags']
    labs = {'triple_exp': 'Triple-class exposed', 'triple_ref': 'Triple-class refractory',
            'penta_exp': 'Penta-drug exposed', 'penta_ref': 'Penta-drug refractory'}
    hc = heat_cells(list(labs.values()), fc, lambda r, c: (
        lambda x: (x['counts']['Yes'], x['d'], [f'{x["miss"]} not recorded'])
    )(rf[c][{v: k for k, v in labs.items()}[r]]))
    cl = {'NDMM naive': 'ND naive', 'NDMM post-induction': 'ND post-ind.'}
    c_t = D.chart('triple_penta', DS.heat_svg(list(labs.values()), fc, hc, W=W2, lmargin=200, ch=36, col_labels=cl),
                  title='Triple- and penta-class status', cap='Yes / patients with a record in that column')
    lc = [r for r in R['last_class'] if r['group'] != 'Unknown']
    lorder = [c for c in R['last_order'] if any(r['counts'].get(c) for r in lc)]
    lents = [r['group'] for r in lc]
    lcell = {c: {r['group']: (dict(v=r['counts'].get(c, 0) / r['n'], txt=str(r['counts'].get(c, 0)),
                                   tip=[f'{r["counts"].get(c, 0)} patients', f'{c} · {r["group"]}'])
                              if r['n'] else dict(v=None, txt='—')) for r in lc} for c in lorder}
    c_lr = D.chart('last_regimen_class', DS.heat_svg(lorder, lents, lcell, W=W2 + 60, lmargin=250, ch=29, col_labels=cl),
                   title='Last line before biopsy, by regimen class', cap='Patients; shading = share of the entity')
    tri = rf.get('RRMM', {}).get('triple_ref', {'counts': {'Yes': 0}, 'd': 0})
    D.add('Prior lines and regimens',
          f'{tri["counts"]["Yes"]} of {tri["d"]} RRMM patients with a record were triple-class refractory',
          c_lr + c_t, 'c2', foot='Triple = PI + IMiD + anti-CD38. Last-regimen class from block 2; precedence '
                                 'T-cell redirecting / anti-BCMA > anti-CD38 > ASCT > PI / IMiD.')

    # 12 -- matrix
    M = R['matrix']
    mx = DS.matrix_wide(M['agents'], M['rows'], ENT_C, W=W1, rowh=22, lmargin=165)
    D.add('Prior lines and regimens', f'Prior therapy for each of the {len(M["rows"])} treated patients',
          D.chart('patient_by_agent', mx, legend=[('Not given', 'var(--x0)'), ('Exposed, not refractory', 'var(--x1)'),
                                                  ('Refractory', 'var(--x2)'), ('Not recorded', 'var(--surface-1)', 'miss')]
                  + [(f'{e} ({sum(1 for r in M["rows"] if r["e"] == e)})', ENT_C[e])
                     for e in dict.fromkeys(r['e'] for r in M['rows'])]),
          '', foot='One column per patient, grouped by entity and sorted by number of prior lines. '
                   'White dot = agent in the last line before biopsy.')

    # 13 -- flow
    F = R['flow']
    k = min(2.0, 360 / max(1, sum(F['nleft'].values())))
    fl = S.flow(F['left'], F['right'], F['links'], F['nleft'], F['nright'], W=W1, k=k, minsp=34)
    nn = F['nright'].get('None recorded', 0)
    D.add('Prior lines and regimens', f'{N - nn} of {N} patients have a recorded line after the biopsy',
          D.chart('before_after_flow', fl), '',
          foot='Left: class of the last line before biopsy. Right: line after biopsy (CRF, BISE arm, '
               'or by study design for Kydar / CAR-T / Transplant).')

    # 14 -- after biopsy by entity + outcome per agent
    pe = [r for r in R['post_by_entity'] if r['group'] != 'Unknown']
    porder = [g for g in R['post_order'] if any(r['counts'].get(g) for r in pe)]
    pcell = {g: {r['group']: (dict(v=r['counts'].get(g, 0) / r['n'], txt=str(r['counts'].get(g, 0)),
                                   tip=[f'{r["counts"].get(g, 0)} patients', f'{g} · {r["group"]}'])
                              if r['n'] else dict(v=None, txt='—')) for r in pe} for g in porder}
    c_p = D.chart('post_regimen_by_entity', DS.heat_svg(porder, [r['group'] for r in pe], pcell, W=W2 + 60, lmargin=235,
                                                        ch=29, col_labels=cl),
                  title='Line after biopsy, by entity', cap='Patients; shading = share of the entity')
    b3 = R['block3']
    b3r = [dict(label=r['name'], n=r['n'], counts=r['counts'], missing=0) for r in b3['rows'][:12]]
    olv = ['Sensitive', 'Refractory', 'Unknown']
    c_o = D.chart('post_agent_outcome', S.hstack(b3r, olv, RESP_C, W=W2, lmargin=150, rowh=26, show_missing=False),
                  title='Outcome per agent given after biopsy', legend=[(x, RESP_C[x]) for x in olv])
    D.add('Prior lines and regimens', 'Line after biopsy, and how patients did on each agent',
          c_p + c_o, 'c2', foot='Block 3 of the drug sheet: sensitive = responded; counts are patients given the agent after biopsy.')

    # ============================================================ clinical
    # 15 -- demographics
    ages = [g for g in R['age'] if g['v'] and g['e'] != 'Unknown']
    c_age = D.chart('age_by_entity', S.strip(ages, ENT_C, lo=40, hi=90, W=W2 + 160, lmargin=ENT_LM),
                    title='Age at biopsy (years)', cap='Dot = patient; bar = median; band = interquartile range')
    sex = t1(R, 'Sex')
    sr = [dict(label=c, n=ncol[c], counts=sex[c]['counts'], missing=sex[c]['miss']) for c in ents]
    sc_ = {'Female': 'var(--s1)', 'Male': 'var(--s2)'}
    c_sex = D.chart('sex_by_entity', S.hstack(sr, ['Female', 'Male'], sc_, W=W2, lmargin=ENT_LM),
                    title='Sex', legend=leg(['Female', 'Male'], sc_))
    tot = sex['Total']
    D.add('Clinical characteristics',
          f'Median age {fm(age["Total"]["med"], 0)} years; {tot["counts"]["Female"]} of {tot["d"]} patients with a record are female',
          c_age + c_sex, 'c2', foot='Age and sex from the CRF / BISE trial table; patients without a record count as not recorded.')

    # 16 -- stage and isotype
    db = R['disease_bars']
    iso_lv = ['IgG', 'IgA', 'IgD', 'IgM', 'Light-chain only']
    panels = []
    for key, title, lvs, cols in [('iss', 'ISS stage', ['I', 'II', 'III'], ORD3(['I', 'II', 'III'])),
                                  ('riss', 'R-ISS stage', ['I', 'II', 'III'], ORD3(['I', 'II', 'III'])),
                                  ('heavy', 'Heavy-chain isotype', iso_lv, dict(zip(iso_lv, SER))),
                                  ('light', 'Light chain', ['Kappa', 'Lambda'], dict(zip(['Kappa', 'Lambda'], SER)))]:
        rr = stacked_rows(db[key])
        panels.append(D.chart(f'{key}_by_entity', S.hstack(rr, lvs, cols, W=W2, lmargin=ENT_LM, rowh=24),
                              title=title, legend=leg(lvs, cols)))
    iss = t1(R, 'ISS stage')['Total']
    heavy = t1(R, 'Heavy-chain isotype')['Total']
    top_iso = max(heavy['counts'], key=heavy['counts'].get) if heavy['d'] else '—'
    D.add('Clinical characteristics',
          f'ISS is known for {iss["d"]} of {N} patients; {top_iso} is the most common isotype',
          ''.join(panels), 'g4', foot='Stage and isotype recorded mainly for NDMM and RRMM in the CRF.')

    # 17 -- cytogenetics
    Fh = R['fish']
    cells = {}
    for row in Fh['prev']:
        cells[row['abn']] = {}
        for c in fc:
            x = row['cells'][c]
            cells[row['abn']][c] = (dict(v=None, txt='—') if not x['d'] else
                                    dict(v=x['pos'] / x['d'], txt=f'{x["pos"]}/{x["d"]}',
                                         tip=[f'{100 * x["pos"] / x["d"]:.0f}% positive', f'{row["abn"]} · {c}',
                                              f'{x["pos"]} of {x["d"]} tested']))
    c_f = D.chart('fish_prevalence', DS.heat_svg([r['abn'] for r in Fh['prev']], fc, cells, W=700, lmargin=150,
                                                 col_labels=cl),
                  title='Positive / tested, by entity', cap='Shading = share positive; — = nobody tested')
    rk = ['Standard Risk', 'Single Hit', '2+ Hits']
    rr = stacked_rows(Fh['risk'])
    c_r = D.chart('cytogenetic_risk', S.hstack(rr, rk, ORD3(rk), W=480, lmargin=ENT_LM),
                  title='Cytogenetic risk (hit count)', legend=leg(rk, ORD3(rk)))
    hr = t1(R, 'High-risk FISH')['Total']
    fp = t1(R, 'FISH performed')['Total']
    D.add('Clinical characteristics',
          f'{hr["counts"]["Yes"]} of {hr["d"]} patients fully tested carry a high-risk lesion; FISH done in {fp["n"]} of {fp["d"]}',
          c_f + c_r, 'c2w', foot='High-risk = del(17p), t(4;14), t(14;16) or t(14;20); denominator = tested for all four.')

    # 18 -- compact table 1
    cols = m['entities'] + ['Total']

    def cell_num(lab, c, d=0):
        x = t1(R, lab).get(c, {})
        return f'{fm(x["med"], d)} [{fm(x["q1"], d)}–{fm(x["q3"], d)}]' if x.get('n') else '—'

    def cell_cat(lab, lv_, c):
        x = t1(R, lab).get(c, {})
        return f'{x["counts"][lv_]} ({pct(x["counts"][lv_], x["d"])})' if x.get('d') else '—'

    def cell_expo(lab, c, which='Refractory'):
        x = t1(R, lab, 'Treatment before biopsy').get(c, {})
        return f'{x["counts"][which]} ({pct(x["counts"][which], x["d"])})' if x.get('d') else '—'
    surv = t1(R, 'Survival')
    rows = [['Patients'] + [str(ncol[c]) for c in cols],
            ['Demographics'] + [''] * len(cols),
            ['Age, median [IQR]'] + [cell_num('Age at biopsy', c) for c in cols],
            ['Female'] + [cell_cat('Sex', 'Female', c) for c in cols],
            ['Disease'] + [''] * len(cols),
            ['ISS III'] + [cell_cat('ISS stage', 'III', c) for c in cols],
            ['High-risk FISH'] + [cell_cat('High-risk FISH', 'Yes', c) for c in cols],
            ['Treatment'] + [''] * len(cols),
            ['Prior lines, median [IQR]'] + [cell_num('Prior lines of therapy', c) for c in cols],
            ['Anti-CD38 refractory'] + [cell_expo('Anti-CD38', c) for c in cols],
            ['Triple-class refractory'] + [cell_cat('Triple-class refractory', 'Yes', c) for c in cols],
            ['Outcome'] + [''] * len(cols),
            ['Median follow-up, mo'] + [fm(surv[c]['fu'], 1) for c in cols],
            ['PFS events / patients'] + [f'{surv[c]["pfs_events"]} / {surv[c]["n_pfs"]}' for c in cols],
            ['Deaths / patients'] + [f'{surv[c]["deaths"]} / {surv[c]["n_os"]}' for c in cols]]
    head = ['Characteristic'] + [{'NDMM naive': 'ND naive', 'NDMM post-induction': 'ND post-ind.'}.get(c, c) for c in cols]
    tb = DS.table_svg(head, rows, W=W1, first_w=255, rh=28, sections=('Demographics', 'Disease', 'Treatment', 'Outcome'))
    D.add('Clinical characteristics', 'Baseline characteristics by disease entity',
          D.chart('table1_compact', tb), '',
          foot='n (%) of patients with the variable recorded in that column. ND naive / ND post-ind. = NDMM treatment-naive / '
               'after induction. Full Table 1 with missingness in the HTML report.')

    # ============================================================ response and survival
    # 19 -- response
    blv = ['sCR', 'CR', 'MRDneg', 'VGPR', 'PR', 'MR', 'SD', 'PD']
    RS = R['response']
    be = [dict(label=b['group'], n=b['n'], counts=b['counts'], missing=b['missing'])
          for b in RS['best_by_entity'] if sum(b['counts'].values()) and b['group'] != 'Unknown']
    c_b = D.chart('best_response_by_entity', S.hstack(be, blv, BR_C, W=W2, lmargin=ENT_LM),
                  title='Best response, by entity', legend=leg(blv, BR_C))
    bp = [dict(label=b['group'], n=b['n'], counts=b['counts'], missing=b['missing']) for b in RS['best_by_post']]
    c_bp = D.chart('best_response_by_regimen', S.hstack(bp, blv, BR_C, W=W2, lmargin=215),
                   title='Best response, by line after biopsy', legend=leg(blv, BR_C))
    allb = next(b for b in RS['best_by_entity'] if b['group'] == 'All')
    kk = sum(allb['counts'].values())
    gv = sum(allb['counts'][x] for x in ['sCR', 'CR', 'MRDneg', 'VGPR'])
    D.add('Response and survival', f'{gv} of {kk} patients with a best response ({pct(gv, kk)}) reached VGPR or better',
          c_b + c_bp, 'c2', foot='Best response to the line after biopsy (CRF; BISE = IRC). MRDneg is the sheet\'s own category.')

    # 20 -- KM by entity
    SV = R['survival']
    mm = {e: ENT_C[e] for e in MM_KM}

    def km_leg(curves):
        return [(f'{c["group"]} · {c["events"]}/{c["n"]} · median {fm(c["median"], 1) + " mo" if c["median"] is not None else "NR"}',
                 mm.get(c['group'], 'var(--accent)'), 'line') for c in curves]
    kp_ = D.chart('pfs_by_entity', S.km(SV['pfs_mm'], mm, SV['ticks'], W=W2, H=320, label_ends=False, xmax=60),
                  title='Progression-free survival', legend=km_leg(SV['pfs_mm']))
    ko = D.chart('os_by_entity', S.km(SV['os_mm'], mm, SV['ticks'], W=W2, H=320, label_ends=False, ylab='Alive',
                                      xmax=60), title='Overall survival', legend=km_leg(SV['os_mm']))
    pm = {c['group']: c for c in SV['pfs_mm']}
    D.add('Response and survival',
          f'Median PFS {fm(pm.get("RRMM", {}).get("median"), 1, "not reached")} months in RRMM; '
          f'median follow-up {fm(fu_all["fu"], 1)} months', kp_ + ko, 'c2',
          foot='From biopsy (BISE from randomisation). 95% CI shaded; ticks = censored. MGUS / SMM shown in the HTML report as time to progression.')

    # 21 -- PFS by regimen
    D.add('Response and survival', 'Progression-free survival by line after biopsy',
          D.chart('pfs_by_regimen', DS.km_grid(SV['pfs_post'], SV['pfs_all'], 'var(--accent)', SV['ticks'],
                                               ncol=4, pw=292, ph=250),
                  legend=[('Regimen group', 'var(--accent)', 'line'), ('All patients', 'var(--muted)', 'line')]), '',
          foot='Groups with at least 5 patients; months from biopsy. Regimens differ by disease stage and study, so curves are descriptive.')

    # 22 -- notes
    dd = q.get('dedup', {})
    notes_ = [
        f'Cohort rule: {esc(m["label"])}; {N} patients, one biopsy each (the first qualifying one). '
        f'{q["n_repeat"]} later biopsies of the same patients are not used for any baseline number.',
        f'Platform duplicates: {len(dd.get("samples", []))} biopsies sequenced on MARS and SPID count once '
        f'(the copy the pipeline keeps).',
        f'Healthy donors excluded: {len(q["healthy_excluded"])} ({q["n_healthy_samples"]} samples).',
        f'Clinical data: hospital CRF 2026 export ({q["crf"]["matched"]} samples matched; {len(q["diffs"])} cells differ from the object, CRF used). Same follow-up cut-off as the earlier CRF.',
        f'{cov["overall"]["No clinical record"]} patients have no clinical record and count as not recorded.',
        'Entity: CRF dyscrasia field; NDMM split into naive (code 10) and post-induction (code 0); AL pools ND and RR AL; '
        'solitary plasmacytoma and MGRS reported as MGUS.',
        'Drug sheet: block 1 all prior lines, block 2 last line (folded into block 1), block 3 after biopsy. '
        'After-biopsy agents also read from the regimen name (e.g. DKRd, Tal-DP).',
        f'Survival: CRF months from biopsy; BISE IRC PFS / OS from randomisation. Excluded: {len(q["zero_followup"])} zero follow-up, {len(q["pfs_gt_os"])} PFS > OS.',
        'Open data queries: CRF HMC16–HMC20 code / source mismatch; tlv102 biopsy-sequence mismatch.',
        'Descriptive only; no between-entity tests. Colours validated for colour-vision deficiency.',
    ]
    D.add('Notes', 'Definitions and data caveats',
          f'<ul class="notes">{"".join(f"<li>{x}</li>" for x in notes_)}</ul>', '',
          foot='Full tables, every response definition, repeat biopsies and the CAR-T cohort are in the HTML report.')
    return D


def write(D, cfg):
    R = D.R
    css = (HERE / 'bpc_style.css').read_text()
    # light-only deck: drop the two dark-theme blocks
    css = re.sub(r'@media \(prefers-color-scheme:dark\)\{:root:not\(\[data-theme="light"\]\)\{.*?\}\}', '', css, flags=re.S)
    css = re.sub(r':root\[data-theme="dark"\]\{.*?\}', '', css, flags=re.S)
    css += DS.DECK_CHART_CSS + DECK_CSS.replace('__DECK_TEXT__', DS.deck_text_css('.slide '))
    gate = 'All-Cell' if cfg.gate == 'all' else cfg.gate
    title = f'Blueprint {gate} ≥ {cfg.min_cells} Slides'
    head = f'''<title>{title}</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500;600&family=IBM+Plex+Sans:wght@400;500;600;700&family=IBM+Plex+Serif:wght@600&display=swap">
<style>{css}</style>'''
    body = f'''<div class="deck">
<div class="bar"><span class="name">Blueprint cohort · {esc(R["meta"]["label"])}</span>
<button id="prev" type="button" aria-label="Previous slide">←</button><span class="count" id="cnt" aria-live="polite"></span>
<button id="next" type="button" aria-label="Next slide">→</button><button id="mode" type="button" aria-pressed="false">All slides</button></div>
<div class="frames">{D.html()}</div>
</div>
<div id="tt" role="tooltip"></div>
<script>{JS}{DECK_JS}</script>'''
    art = head + '\n' + body
    full = (f'<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            f'<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">\n'
            f'{head}\n</head>\n<body>\n{body}\n</body>\n</html>\n')
    (cfg.outdir / 'bpc_deck.html').write_text(full)
    (cfg.outdir / 'bpc_deck_artifact.html').write_text(art)
    n_svg = len(list(D.charts.glob('*.svg')))
    n_png = len(list(D.charts.glob('*.png')))
    print(f'wrote {cfg.outdir / "bpc_deck.html"} ({len(D.slides)} slides); charts: {n_svg} svg, {n_png} png')


def main(cfg):
    R = json.loads(cfg.results.read_text())
    D = build(R, cfg)
    write(D, cfg)


if __name__ == '__main__':
    main(from_args(desc='16:9 slide deck + chart images for one cohort rule')[0])
