# -*- coding: utf-8 -*-
"""SVG / HTML chart primitives for the baseline report.

Mark specs follow the dataviz skill: bars <= 24 px with a 4 px rounded data end,
2 px surface gaps between touching fills, 2 px lines, >= 8 px markers with a
surface ring, solid hairline grid, text in ink tokens (never the series colour).
Every colour is a CSS custom property defined in bpc_style.css for light and
dark, so nothing here carries a literal hex.

Hover: any element with `data-tip` gets the shared tooltip (bpc_make_report JS);
KM charts carry `data-km` for the crosshair readout. Every chart is paired with
a table view by the report builder.
"""
import html
import json
import math

import numpy as np


def esc(x):
    return html.escape(str(x))


def tip(lines, focus=True):
    if isinstance(lines, str):
        lines = [lines]
    txt = esc(chr(10).join(str(x) for x in lines if x is not None))
    return f'data-tip="{txt}"' + (' tabindex="0"' if focus else '')


def fm(x, d=1, dash='—'):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return dash
    return f'{x:,.{d}f}'


def pct(n, d):
    return f'{100 * n / d:.0f}%' if d else '—'


def tw(s, size=11):
    """Rough text width in px for the report's sans at `size`."""
    return len(str(s)) * size * 0.56


def nice_ticks(lo, hi, n=5):
    if hi <= lo:
        return [lo]
    raw = (hi - lo) / n
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if raw / mag <= m)
    t, out = math.ceil(lo / step) * step, []
    while t <= hi + 1e-9:
        out.append(round(t, 10))
        t += step
    return out


def bar_end(x, y, w, h, r=4):
    """Rect path with only the right-hand (data-end) corners rounded."""
    r = max(0, min(r, w / 2, h / 2))
    return (f'M{x:.1f},{y:.1f} H{x + w - r:.1f} Q{x + w:.1f},{y:.1f} {x + w:.1f},{y + r:.1f} '
            f'V{y + h - r:.1f} Q{x + w:.1f},{y + h:.1f} {x + w - r:.1f},{y + h:.1f} H{x:.1f} Z')


def col_end(x, y, w, h, r=4):
    """Column path with only the top (data-end) corners rounded; baseline square."""
    r = max(0, min(r, w / 2, h / 2))
    return (f'M{x:.1f},{y + h:.1f} V{y + r:.1f} Q{x:.1f},{y:.1f} {x + r:.1f},{y:.1f} '
            f'H{x + w - r:.1f} Q{x + w:.1f},{y:.1f} {x + w:.1f},{y + r:.1f} V{y + h:.1f} Z')


def legend(items, kind='rect'):
    """items: [(label, css colour, extra-class)] -> HTML legend row."""
    out = []
    for it in items:
        lab, col = it[0], it[1]
        cls = it[2] if len(it) > 2 else ''
        sw = (f'<i class="sw {kind} {cls}" style="--c:{col}"></i>')
        out.append(f'<span class="lgi">{sw}{esc(lab)}</span>')
    return f'<div class="lg">{"".join(out)}</div>'


# ================================================================ stacked bars
def hstack(rows, levels, colors, W=720, rowh=30, lmargin=150, missing_label='Not recorded',
           unit='patients', show_missing=True, pct_of_known=True, lab_fn=None):
    """100 % stacked horizontal bars, one per row.

    rows: [{label, n, counts{level: n}, missing}]; colors: {level: css colour}.
    Segment order = `levels`; a trailing outlined segment shows missing.
    """
    bh = min(22, rowh - 8)
    x0, x1 = lmargin, W - 58
    H = 18 + len(rows) * rowh + 6
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Stacked bars">']
    for gx in (0, .25, .5, .75, 1):
        X = x0 + gx * (x1 - x0)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="12" x2="{X:.1f}" y2="{H - 6}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="9" text-anchor="middle">{int(gx * 100)}%</text>')
    for i, r in enumerate(rows):
        y = 18 + i * rowh + (rowh - bh) / 2
        tot = sum(r['counts'].values()) + (r.get('missing', 0) if show_missing else 0)
        known = sum(r['counts'].values())
        lab = lab_fn(r) if lab_fn else r['label']
        s.append(f'<text class="cat" x="{lmargin - 10}" y="{y + bh / 2 + 4:.1f}" text-anchor="end">{esc(lab)}</text>')
        s.append(f'<text class="catn" x="{x1 + 6}" y="{y + bh / 2 + 4:.1f}">n={r["n"]}</text>')
        if not tot:
            continue
        segs = [(lv, r['counts'].get(lv, 0)) for lv in levels]
        if show_missing and r.get('missing'):
            segs.append((missing_label, r['missing']))
        segs = [(lv, n) for lv, n in segs if n]
        x = x0
        for j, (lv, n) in enumerate(segs):
            w = n / tot * (x1 - x0)
            last = j == len(segs) - 1
            gap = 0 if last else 2
            ww = max(w - gap, 0.8)
            miss = lv == missing_label
            col = 'var(--surface-1)' if miss else colors[lv]
            cls = 'seg miss' if miss else 'seg'
            share = (f'{pct(n, known)} of {known} with data' if (pct_of_known and not miss)
                     else f'{pct(n, tot)} of {tot}')
            t = tip([f'{n} {unit}', f'{lv}', f'{r["label"]} · {share}'])
            path = bar_end(x, y, ww, bh) if last else None
            if path:
                s.append(f'<path class="{cls}" d="{path}" style="fill:{col}" {t}/>')
            else:
                s.append(f'<rect class="{cls}" x="{x:.1f}" y="{y:.1f}" width="{ww:.1f}" height="{bh}" style="fill:{col}" {t}/>')
            txt = str(n)
            if ww > tw(txt, 13) + 10:
                ink = 'inv' if (not miss and lv in colors and lv in DARKFILL) else ''
                s.append(f'<text class="segv {ink}" x="{x + ww / 2:.1f}" y="{y + bh / 2 + 3.8:.1f}" text-anchor="middle">{txt}</text>')
            x += w
    s.append('</svg>')
    return ''.join(s)


# Levels whose fill is dark in BOTH themes -> white in-segment label. The report
# builder fills this per palette (anything else gets ink).
DARKFILL = set()


# ================================================================ columns
def vbars(items, ylab='patients', W=520, H=250, color='var(--s1)', xlab=''):
    """Single-series columns. items: [(label, n, tooltip-extra)]."""
    x0, x1, y0, y1 = 44, W - 10, 14, H - 40
    vmax = max(1, max(n for _, n, *_ in items))
    tk = nice_ticks(0, vmax, 4)
    top = max(tk[-1], vmax)
    sy = lambda v: y1 - v / top * (y1 - y0)
    band = (x1 - x0) / len(items)
    bw = min(24, band * 0.6)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch sm" role="img" aria-label="Column chart">']
    for t in tk:
        s.append(f'<line class="grid" x1="{x0}" y1="{sy(t):.1f}" x2="{x1}" y2="{sy(t):.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 6}" y="{sy(t) + 3.5:.1f}" text-anchor="end">{fm(t, 0)}</text>')
    for i, it in enumerate(items):
        lab, n = it[0], it[1]
        extra = it[2] if len(it) > 2 else ''
        cx = x0 + band * (i + .5)
        if n:
            s.append(f'<path class="seg" d="{col_end(cx - bw / 2, sy(n), bw, y1 - sy(n))}" style="fill:{color}" '
                     f'{tip([f"{n} {ylab}", f"{lab} {extra}".strip()])}/>')
        s.append(f'<text class="val" x="{cx:.1f}" y="{sy(n) - 5:.1f}" text-anchor="middle">{n}</text>')
        s.append(f'<text class="tick" x="{cx:.1f}" y="{y1 + 15}" text-anchor="middle">{esc(lab)}</text>')
    s.append(f'<line class="axis" x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}"/>')
    if xlab:
        s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 6}" text-anchor="middle">{esc(xlab)}</text>')
    s.append('</svg>')
    return ''.join(s)


# ================================================================ strip plot
def strip(groups, colors, unit='years', W=720, rowh=40, lmargin=110, lo=None, hi=None):
    """Horizontal dot strips with median + IQR. groups: [{e, v[], p[]}]."""
    vals = [v for g in groups for v in g['v']]
    lo = lo if lo is not None else math.floor(min(vals) / 10) * 10
    hi = hi if hi is not None else math.ceil(max(vals) / 10) * 10
    x0, x1 = lmargin, W - 100
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
    H = 10 + len(groups) * rowh + 30
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Distribution by group">']
    for t in nice_ticks(lo, hi, 6):
        s.append(f'<line class="grid" x1="{sx(t):.1f}" y1="6" x2="{sx(t):.1f}" y2="{H - 26}"/>')
        s.append(f'<text class="tick" x="{sx(t):.1f}" y="{H - 12}" text-anchor="middle">{fm(t, 0)}</text>')
    rnd = np.random.default_rng(7)
    for i, g in enumerate(groups):
        yc = 10 + i * rowh + rowh / 2
        v = np.array(g['v'], float)
        s.append(f'<text class="cat" x="{lmargin - 10}" y="{yc + 4:.1f}" text-anchor="end">{esc(g["e"])}</text>')
        if not len(v):
            continue
        q1, md, q3 = np.percentile(v, [25, 50, 75])
        s.append(f'<line class="iqr" x1="{sx(q1):.1f}" y1="{yc:.1f}" x2="{sx(q3):.1f}" y2="{yc:.1f}"/>')
        for x, p in zip(v, g['p']):
            jy = yc + rnd.uniform(-rowh * .28, rowh * .28)
            s.append(f'<circle class="dot" cx="{sx(x):.1f}" cy="{jy:.1f}" r="4" style="fill:{colors[g["e"]]}" '
                     f'{tip([f"{x:.0f} {unit}", f"{p} · {g["e"]}"])}/>')
        s.append(f'<line class="medl" x1="{sx(md):.1f}" y1="{yc - rowh * .38:.1f}" x2="{sx(md):.1f}" y2="{yc + rowh * .38:.1f}"/>')
        s.append(f'<text class="catn" x="{x1 + 8}" y="{yc + 4:.1f}">{md:.0f} [{q1:.0f}–{q3:.0f}]</text>')
    s.append('</svg>')
    return ''.join(s)


# ================================================================ heat table
def heat_table(rows, cols, cells, head_first='', ramp=7, note_fn=None, col_n=None):
    """HTML table, cell background on the sequential ramp.

    cells[r][c] = dict(v=fraction or None, txt=str, tip=[...])"""
    th = ''.join(f'<th class="num">{esc(c)}' + (f'<span class="thn">n={col_n[c]}</span>' if col_n else '')
                 + '</th>' for c in cols)
    out = [f'<div class="tw"><table class="heat"><thead><tr><th>{esc(head_first)}</th>{th}</tr></thead><tbody>']
    for r in rows:
        tds = []
        for c in cols:
            cell = cells[r][c]
            v = cell.get('v')
            if v is None:
                tds.append(f'<td class="num na">{esc(cell.get("txt", "—"))}</td>')
                continue
            k = 0 if v <= 0 else min(ramp, 1 + int(v * ramp - 1e-9))
            t = tip(cell.get('tip')) if cell.get('tip') else ''
            tds.append(f'<td class="num hq q{k}" {t}>{esc(cell["txt"])}</td>')
        out.append(f'<tr><td>{esc(r)}</td>{"".join(tds)}</tr>')
    out.append('</tbody></table></div>')
    return ''.join(out)


# ================================================================ KM
def km(curves, colors, ticks, xlab='months from biopsy', ylab='Probability', W=720, H=330,
       show_ci=True, label_ends=True, cid='km', risk=True, xmax=None):
    """Step curves with CI wash, censor ticks, direct end labels, at-risk rows,
    and a crosshair hover (JS reads the JSON stored in data-km)."""
    x0, x1, y0, y1 = 56, W - (200 if label_ends else 20), 14, H - 46
    xmax = xmax or max(ticks[-1], 1)
    sx = lambda v: x0 + min(v, xmax) / xmax * (x1 - x0)
    sy = lambda v: y1 - v * (y1 - y0)
    nrisk = len(curves) if risk else 0
    Ht = H + (22 + nrisk * 17 if risk else 0)
    data = dict(x0=x0, x1=x1, y0=y0, y1=y1, xmax=xmax,
                c=[dict(g=c['group'], t=c['t'], s=c['s'], col=colors[c['group']]) for c in curves])
    s = [f'<svg viewBox="0 0 {W} {Ht}" class="ch km" role="img" aria-label="Kaplan-Meier curves" '
         f'data-km="{esc(json.dumps(data, separators=(",", ":")))}">']
    for g in (0, .25, .5, .75, 1):
        s.append(f'<line class="grid" x1="{x0}" y1="{sy(g):.1f}" x2="{x1}" y2="{sy(g):.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{sy(g) + 3.5:.1f}" text-anchor="end">{g:.2f}</text>')
    for t in ticks:
        if t <= xmax:
            s.append(f'<text class="tick" x="{sx(t):.1f}" y="{y1 + 16}" text-anchor="middle">{fm(t, 0)}</text>')
    s.append(f'<line class="axis" x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}"/>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{y1 + 34}" text-anchor="middle">{esc(xlab)}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" text-anchor="middle">{esc(ylab)}</text>')
    ends = []
    for c in curves:
        col = colors[c['group']]
        ts, ss = c['t'], c['s']
        if show_ci and c.get('lo'):
            up, dn = [], []
            prev_hi, prev_lo = 1.0, 1.0
            for t, lo_, hi_ in zip(ts, c['lo'], c['hi']):
                if t > xmax:
                    break
                lo_ = 0 if lo_ is None else lo_
                hi_ = 1 if hi_ is None else hi_
                up += [(sx(t), sy(prev_hi)), (sx(t), sy(hi_))]
                dn += [(sx(t), sy(prev_lo)), (sx(t), sy(lo_))]
                prev_hi, prev_lo = hi_, lo_
            if up:
                pts = up + dn[::-1]
                s.append(f'<path class="ciw" d="M{" L".join(f"{a:.1f},{b:.1f}" for a, b in pts)} Z" style="fill:{col}"/>')
        d, prev = [f'M{sx(0):.1f},{sy(1):.1f}'], 1.0
        tl = 0
        for t, sv in zip(ts, ss):
            if t > xmax:
                break
            d.append(f'H{sx(t):.1f} V{sy(sv):.1f}')
            prev, tl = sv, t
        tend = min(max(ts), xmax)
        d.append(f'H{sx(tend):.1f}')
        s.append(f'<path class="kml" d="{" ".join(d)}" style="stroke:{col}"/>')
        for t in c.get('cens', []):
            if t > xmax or t <= 0:
                continue
            sv = step_at(ts, ss, t)
            s.append(f'<line class="cens" x1="{sx(t):.1f}" y1="{sy(sv) - 4:.1f}" x2="{sx(t):.1f}" y2="{sy(sv) + 4:.1f}" style="stroke:{col}"/>')
        ends.append([sy(prev), c, col, tend])
    if label_ends:
        # de-collide end labels with leader lines
        ends.sort(key=lambda e: e[0])
        ys, last = [], -1e9
        for e in ends:
            yy = max(e[0], last + 26)
            ys.append(yy)
            last = yy
        over = ys[-1] - (y1 - 4) if ys else 0
        if over > 0:
            ys = [y - over for y in ys]
        for (yv, c, col, tend), yy in zip(ends, ys):
            med = c.get('median')
            ml = (f'median {fm(med, 1)} mo' if med is not None else 'median not reached')
            s.append(f'<line class="lead" x1="{sx(tend) + 3:.1f}" y1="{yv:.1f}" x2="{x1 + 8:.1f}" y2="{yy:.1f}"/>')
            s.append(f'<line class="key" x1="{x1 + 10:.1f}" y1="{yy:.1f}" x2="{x1 + 22:.1f}" y2="{yy:.1f}" style="stroke:{col}"/>')
            s.append(f'<text class="endlab" x="{x1 + 26:.1f}" y="{yy - 1:.1f}">{esc(c["group"])}</text>')
            s.append(f'<text class="catn" x="{x1 + 26:.1f}" y="{yy + 11:.1f}">{c["events"]}/{c["n"]} events · {ml}</text>')
    if risk:
        yy = y1 + 52
        s.append(f'<text class="rt" x="{x0 - 50}" y="{yy}">At risk</text>')
        for i, c in enumerate(curves):
            yr = yy + 16 + i * 17
            s.append(f'<line class="key" x1="{x0 - 50}" y1="{yr - 4}" x2="{x0 - 40}" y2="{yr - 4}" style="stroke:{colors[c["group"]]}"/>')
            for t, n in zip(ticks, c.get('risk', [])):
                if t <= xmax:
                    s.append(f'<text class="rn" x="{sx(t):.1f}" y="{yr}" text-anchor="middle">{n}</text>')
    s.append(f'<line class="xhair" x1="0" y1="{y0}" x2="0" y2="{y1}" visibility="hidden"/>')
    s.append(f'<rect class="kmhit" x="{x0}" y="{y0}" width="{x1 - x0}" height="{y1 - y0}" fill="transparent"/>')
    s.append('</svg>')
    return ''.join(s)


def step_at(ts, ss, t):
    v = 1.0
    for a, b in zip(ts, ss):
        if a <= t:
            v = b
        else:
            break
    return v


def km_multiples(curves, overall, color, ticks, xlab='months', W=300, H=200):
    """Small multiples: each group in the accent, all patients in grey behind."""
    out = []
    for c in curves:
        x0, x1, y0, y1 = 34, W - 10, 26, H - 30
        xmax = ticks[-1]
        sx = lambda v: x0 + min(v, xmax) / xmax * (x1 - x0)
        sy = lambda v: y1 - v * (y1 - y0)
        s = [f'<svg viewBox="0 0 {W} {H}" class="ch mini" role="img" aria-label="{esc(c["group"])}">']
        for g in (0, .5, 1):
            s.append(f'<line class="grid" x1="{x0}" y1="{sy(g):.1f}" x2="{x1}" y2="{sy(g):.1f}"/>')
            s.append(f'<text class="tick" x="{x0 - 5}" y="{sy(g) + 3.5:.1f}" text-anchor="end">{g:.1f}</text>')
        for t in ticks[::2]:
            s.append(f'<text class="tick" x="{sx(t):.1f}" y="{y1 + 14}" text-anchor="middle">{fm(t, 0)}</text>')
        for cc, cls, col in ((overall, 'kml ctx', 'var(--muted)'), (c, 'kml', color)):
            d = [f'M{sx(0):.1f},{sy(1):.1f}']
            for t, sv in zip(cc['t'], cc['s']):
                if t > xmax:
                    break
                d.append(f'H{sx(t):.1f} V{sy(sv):.1f}')
            d.append(f'H{sx(min(max(cc["t"]), xmax)):.1f}')
            s.append(f'<path class="{cls}" d="{" ".join(d)}" style="stroke:{col}"/>')
        med = c.get('median')
        s.append(f'<text class="mt" x="{x0}" y="14">{esc(c["group"])}</text>')
        s.append(f'<text class="catn" x="{x1}" y="14" text-anchor="end">n={c["n"]} · {c["events"]} ev · '
                 f'{"med " + fm(med, 1) if med is not None else "NR"}</text>')
        s.append(f'<line class="axis" x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}"/>')
        s.append('</svg>')
        out.append(f'<figure class="mini" {tip([c["group"], f"{c["events"]} events / {c["n"]} patients", "median " + (fm(med, 1) + " mo" if med is not None else "not reached")])}>{"".join(s)}</figure>')
    return f'<div class="minis">{"".join(out)}</div>'


# ================================================================ matrix
def matrix(agents, rows, ent_colors, cell=13, rowh=9, lmargin=86, state_lab=None):
    """Patient x agent grid. st: 0 not given, 1 exposed, 2 refractory, -1 unknown."""
    state_lab = state_lab or {0: 'Not given', 1: 'Exposed', 2: 'Refractory', -1: 'Unknown'}
    top = 96
    W = lmargin + len(agents) * cell + 60
    groups = []
    for r in rows:
        if not groups or groups[-1][0] != r['e']:
            groups.append([r['e'], 0])
        groups[-1][1] += 1
    H = top + len(rows) * rowh + len(groups) * 8 + 10
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch mx" role="img" aria-label="Prior therapy per patient">']
    for j, a in enumerate(agents):
        x = lmargin + j * cell + cell / 2
        s.append(f'<text class="mxh" x="{x:.1f}" y="{top - 6}" transform="rotate(-60 {x:.1f} {top - 6})">{esc(a)}</text>')
    y = top
    gi = 0
    prev = None
    for r in rows:
        if r['e'] != prev:
            if prev is not None:
                y += 8
            n = next(g[1] for g in groups if g[0] == r['e'])
            s.append(f'<rect x="{lmargin - 10}" y="{y:.1f}" width="4" height="{n * rowh - 1:.1f}" rx="2" style="fill:{ent_colors.get(r["e"], "var(--muted)")}"/>')
            s.append(f'<text class="cat" x="{lmargin - 16}" y="{y + 10:.1f}" text-anchor="end">{esc(r["e"])}</text>')
            s.append(f'<text class="catn" x="{lmargin - 16}" y="{y + 22:.1f}" text-anchor="end">n={n}</text>')
            prev = r['e']
        for j, (st, la) in enumerate(zip(r['st'], r['last'])):
            x = lmargin + j * cell
            cls = {0: 'x0', 1: 'x1', 2: 'x2', -1: 'xu'}[st]
            t = tip([f'{agents[j]}: {state_lab[st]}' + (' · in last regimen' if la else ''),
                     f'{r["p"]} · {r["e"]}' + (f' · {int(r["l"])} prior lines' if r.get('l') is not None else '')],
                    focus=False)
            s.append(f'<rect class="mc {cls}" x="{x + 1:.1f}" y="{y + .5:.1f}" width="{cell - 2}" height="{rowh - 1.5}" rx="1.5" {t}/>')
            if la:
                s.append(f'<circle class="lastdot" cx="{x + cell / 2:.1f}" cy="{y + rowh / 2:.1f}" r="1.9"/>')
        if r.get('l') is not None:
            s.append(f'<text class="mxn" x="{lmargin + len(agents) * cell + 6}" y="{y + rowh - 1.5:.1f}">{int(r["l"])}</text>')
        y += rowh
    s.append(f'<text class="mxh" x="{lmargin + len(agents) * cell + 6}" y="{top - 6}">lines</text>')
    s.append('</svg>')
    return ''.join(s)


# ================================================================ flow
def flow(left, right, links, nleft, nright, W=860, k=2.0, gap=8, minsp=26):
    """Two-column alluvial: last line before biopsy -> the line after it.
    k = px per patient; small nodes still get `minsp` px so labels never collide."""
    x0, x1, nw = 295, W - 270, 12

    def place(nodes, counts):
        y, pos = 10, {}
        for nd in nodes:
            h = counts[nd] * k
            pos[nd] = [y, h, y, y]  # top, height, out-cursor, in-cursor
            y += max(h, minsp) + gap
        return pos, y
    (L, hl), (R, hr) = place(left, nleft), place(right, nright)
    H = max(hl, hr) + 6
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch flow" role="img" aria-label="Treatment flow">']
    for ln in sorted(links, key=lambda d: (left.index(d['s']), right.index(d['t']))):
        h = ln['n'] * k
        ya, yb = L[ln['s']][2], R[ln['t']][3]
        L[ln['s']][2] += h
        R[ln['t']][3] += h
        xa, xb = x0 + nw, x1
        mx = (xa + xb) / 2
        d = (f'M{xa},{ya:.1f} C{mx},{ya:.1f} {mx},{yb:.1f} {xb},{yb:.1f} '
             f'L{xb},{yb + h:.1f} C{mx},{yb + h:.1f} {mx},{ya + h:.1f} {xa},{ya + h:.1f} Z')
        s.append(f'<path class="fl" d="{d}" {tip([f"{ln["n"]} patients", f"{ln["s"]} → {ln["t"]}"])}/>')
    for nd in left:
        y, h = L[nd][0], L[nd][1]
        s.append(f'<rect class="fn" x="{x0}" y="{y:.1f}" width="{nw}" height="{max(h, 1.5):.1f}" rx="2" {tip([f"{nleft[nd]} patients", nd, "last line before biopsy"])}/>')
        s.append(f'<text class="cat" x="{x0 - 8}" y="{y + h / 2 + 4:.1f}" text-anchor="end">{esc(nd)}</text>')
        s.append(f'<text class="catn" x="{x0 - 8}" y="{y + h / 2 + 18:.1f}" text-anchor="end">{nleft[nd]}</text>')
    for nd in right:
        y, h = R[nd][0], R[nd][1]
        s.append(f'<rect class="fn" x="{x1}" y="{y:.1f}" width="{nw}" height="{max(h, 1.5):.1f}" rx="2" {tip([f"{nright[nd]} patients", nd, "line after biopsy"])}/>')
        s.append(f'<text class="cat" x="{x1 + nw + 8}" y="{y + h / 2 + 4:.1f}">{esc(nd)}</text>')
        s.append(f'<text class="catn" x="{x1 + nw + 8}" y="{y + h / 2 + 18:.1f}">{nright[nd]}</text>')
    s.append('</svg>')
    return ''.join(s)


# ================================================================ swimmer
def swimmer(rows, ent_colors, W=720, rowh=4.2, lmargin=90, xmax=None, xlab='months from biopsy'):
    """One bar per patient = follow-up; diamond = progression; cross = death."""
    xmax = xmax or max(r['os'] or r['pfs'] or 0 for r in rows)
    ticks = nice_ticks(0, xmax, 6)
    xmax = max(ticks[-1], xmax)
    x0, x1 = lmargin, W - 20
    sx = lambda v: x0 + v / xmax * (x1 - x0)
    groups = []
    for r in rows:
        if not groups or groups[-1][0] != r['e']:
            groups.append([r['e'], 0])
        groups[-1][1] += 1
    H = 10 + len(rows) * rowh + len(groups) * 10 + 34
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch sw" role="img" aria-label="Swimmer plot">']
    for t in ticks:
        s.append(f'<line class="grid" x1="{sx(t):.1f}" y1="6" x2="{sx(t):.1f}" y2="{H - 30}"/>')
        s.append(f'<text class="tick" x="{sx(t):.1f}" y="{H - 16}" text-anchor="middle">{fm(t, 0)}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 2}" text-anchor="middle">{esc(xlab)}</text>')
    y, prev = 10, None
    for r in rows:
        if r['e'] != prev:
            if prev is not None:
                y += 10
            n = next(g[1] for g in groups if g[0] == r['e'])
            s.append(f'<text class="cat" x="{lmargin - 10}" y="{y + 9:.1f}" text-anchor="end">{esc(r["e"])}</text>')
            s.append(f'<text class="catn" x="{lmargin - 10}" y="{y + 21:.1f}" text-anchor="end">n={n}</text>')
            prev = r['e']
        fu = r['os'] if r['os'] is not None else r['pfs']
        col = ent_colors.get(r['e'], 'var(--muted)')
        lines = [f'{r["p"]} · {r["e"]}',
                 f'follow-up {fm(fu, 1)} mo' + (' · died' if r.get('dead') else ''),
                 (f'progressed at {fm(r["pfs"], 1)} mo' if r.get('prog') else
                  f'progression-free to {fm(r["pfs"], 1)} mo' if r.get('pfs') is not None else None),
                 r.get('post') or r.get('br')]
        if fu:
            s.append(f'<rect class="swb" x="{x0}" y="{y:.1f}" width="{max(sx(fu) - x0, 1):.1f}" height="{rowh - 1:.1f}" style="fill:{col}" {tip(lines, focus=False)}/>')
        if r.get('prog') and r.get('pfs') is not None:
            px = sx(r['pfs'])
            s.append(f'<path class="pm" d="M{px:.1f},{y - 1.2:.1f} l2.6,{rowh / 2 + .6:.1f} l-2.6,{rowh / 2 + .6:.1f} l-2.6,{-(rowh / 2 + .6):.1f} Z"/>')
        if r.get('dead') and fu:
            dx = sx(fu)
            s.append(f'<path class="dm" d="M{dx + 1:.1f},{y - .5:.1f} l3.4,{rowh:.1f} M{dx + 4.4:.1f},{y - .5:.1f} l-3.4,{rowh:.1f}"/>')
        y += rowh
    s.append('</svg>')
    return ''.join(s)


# ================================================================ tables
def tbl(head, rows, cls='', num_from=1):
    th = ''.join(f'<th class="{"num" if i >= num_from else ""}">{h}</th>' for i, h in enumerate(head))
    tr = ''.join('<tr>' + ''.join(f'<td class="{"num" if i >= num_from else ""}">{c}</td>'
                                  for i, c in enumerate(r)) + '</tr>' for r in rows)
    return f'<div class="tw"><table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table></div>'


def tableview(inner, label='Table view'):
    return f'<details class="tv"><summary>{esc(label)}</summary>{inner}</details>'


# ================================================================ before / after
def paired_bars(rows, d_before, d_after, seg_levels, seg_colors, W=720, lmargin=140, rowh=34,
                pre_color='var(--pre)'):
    """Per agent: a 'before' bar (% of d_before) above an 'after' bar (% of
    d_after) whose segments say which trial gave the agent. 2 px surface gaps,
    4 px rounded data ends, share printed at the bar tip."""
    bh, gap = 11, 3
    x0, x1 = lmargin, W - 50
    H = 22 + len(rows) * rowh + 6
    sx = lambda f: f * (x1 - x0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Before and after biopsy">']
    for gx in (0, .25, .5, .75, 1):
        X = x0 + gx * (x1 - x0)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="14" x2="{X:.1f}" y2="{H - 4}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="10" text-anchor="middle">{int(gx * 100)}%</text>')
    for i, r in enumerate(rows):
        y = 22 + i * rowh + (rowh - 2 * bh - gap) / 2
        s.append(f'<text class="cat" x="{lmargin - 10}" y="{y + bh + 4:.1f}" text-anchor="end">{esc(r["name"])}</text>')
        nb = r['before']
        if nb and d_before:
            w = sx(nb / d_before)
            s.append(f'<path class="seg" d="{bar_end(x0, y, max(w, 1), bh)}" style="fill:{pre_color}" '
                     f'{tip([f"{pct(nb, d_before)} before biopsy", f"{nb} of {d_before} RRMM patients with a treatment record", r["name"]])}/>')
            s.append(f'<text class="val" x="{x0 + w + 5:.1f}" y="{y + bh - 1.5:.1f}">{pct(nb, d_before)}</text>')
        ya = y + bh + gap
        tot = sum(r['after'].values())
        segs = [(lv, r['after'].get(lv, 0)) for lv in seg_levels if r['after'].get(lv, 0)]
        x = x0
        for j, (lv, n) in enumerate(segs):
            w = sx(n / d_after) if d_after else 0
            last = j == len(segs) - 1
            ww = max(w - (0 if last else 2), .8)
            t = tip([f'{n} patients', f'after biopsy · {lv}', f'{r["name"]} · {pct(n, d_after)} of {d_after} with a post-biopsy record'])
            if last:
                s.append(f'<path class="seg" d="{bar_end(x, ya, ww, bh)}" style="fill:{seg_colors[lv]}" {t}/>')
            else:
                s.append(f'<rect class="seg" x="{x:.1f}" y="{ya:.1f}" width="{ww:.1f}" height="{bh}" style="fill:{seg_colors[lv]}" {t}/>')
            x += w
        if tot and d_after:
            s.append(f'<text class="val" x="{x + 5:.1f}" y="{ya + bh - 1.5:.1f}">{pct(tot, d_after)}</text>')
    s.append('</svg>')
    return ''.join(s)


def hbars(items, W=560, lmargin=150, rowh=26, color='var(--accent)', unit='patients', denom=None):
    """Single-series ranked bars; count (and share of `denom`) at the tip."""
    bh = min(18, rowh - 8)
    x0, x1 = lmargin, W - 84
    vmax = max([1] + [it['n'] for it in items])
    H = len(items) * rowh + 6
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Ranked bars">']
    for i, it in enumerate(items):
        y = 3 + i * rowh + (rowh - bh) / 2
        w = it['n'] / vmax * (x1 - x0)
        col = it.get('color', color)
        lab = f'{it["n"]}' + (f' · {pct(it["n"], denom)}' if denom else '')
        s.append(f'<text class="cat" x="{lmargin - 10}" y="{y + bh / 2 + 4:.1f}" text-anchor="end">{esc(it["name"])}</text>')
        if it['n']:
            s.append(f'<path class="seg {it.get("cls", "")}" d="{bar_end(x0, y, max(w, 1), bh)}" style="fill:{col}" '
                     f'{tip([f"{it["n"]} {unit}", it["name"]] + ([f"{pct(it["n"], denom)} of {denom}"] if denom else []))}/>')
        s.append(f'<text class="val" x="{x0 + w + 6:.1f}" y="{y + bh / 2 + 4:.1f}">{lab}</text>')
    s.append('</svg>')
    return ''.join(s)
