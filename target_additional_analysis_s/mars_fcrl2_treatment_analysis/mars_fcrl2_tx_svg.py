# -*- coding: utf-8 -*-
"""Chart primitives added for the treatment report. Everything else comes from
../mars_fcrl2_target_analysis/mars_fcrl2_svg.py, so the visual language, the
palette tokens (--s*, --q*, --g*) and the CSS classes are the malignant report's.

Exposure states are ordinal (not given < exposed < refractory), so they sit on
the one-hue sequential ramp (--q*) with a neutral grey for "not given", never on
categorical hues.
"""
import sys
from pathlib import Path

import numpy as _np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'mars_fcrl2_target_analysis'))
from mars_fcrl2_svg import (esc, fm, pv, tip, spines, nice_ticks, LLO, LHI,  # noqa: E402,F401
                            LTICKS, SER)

EXPO_COL = {-1: 'var(--plane)', 0: 'var(--g2)', 1: 'var(--q3)', 2: 'var(--q6)'}
EXPO_LAB = {-1: 'not recorded', 0: 'not given', 1: 'exposed, not refractory', 2: 'refractory'}


def stackbar(items, xlab='% of patients', W=680, rowh=24, lmargin=190):
    """items: (label, refractory %, exposed-only %, tooltip). 0-100 axis."""
    H = 40 + len(items) * rowh + 40
    x0, x1, y0 = lmargin, W - 56, 30
    sx = lambda v: x0 + v / 100 * (x1 - x0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="{esc(xlab)}">']
    for t in [0, 25, 50, 75, 100]:
        X = sx(t)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="{y0 - 8}" x2="{X:.1f}" y2="{H - 34}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H - 18}" text-anchor="middle">{t}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 3}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(spines(x0, x1, y0 - 8, H - 34))
    for i, (lab, ref, exo, tp) in enumerate(items):
        y = y0 + i * rowh
        s.append(f'<g {tip(tp)} class="hit"><rect x="0" y="{y - 3}" width="{W}" '
                 f'height="{rowh - 2}" fill="transparent"/>')
        s.append(f'<text class="rlab" x="{x0 - 10}" y="{y + 11}" text-anchor="end">{esc(lab)}</text>')
        xa = x0
        if ref > 0:
            w = max(sx(ref) - x0, 1.5)
            s.append(f'<rect x="{xa:.1f}" y="{y}" width="{w:.1f}" height="14" rx="3" '
                     f'style="fill:{EXPO_COL[2]}"/>')
            xa = x0 + w + (2 if exo > 0 else 0)
        if exo > 0:
            w = max(sx(ref + exo) - xa, 1.5)
            s.append(f'<rect x="{xa:.1f}" y="{y}" width="{w:.1f}" height="14" rx="3" '
                     f'style="fill:{EXPO_COL[1]}"/>')
        tot = ref + exo
        s.append(f'<text class="val" x="{sx(tot) + 7:.1f}" y="{y + 11}">{fm(tot, 0)}%</text></g>')
    s.append('</svg>')
    return ''.join(s)


def forest(rows, xlab, W=640, rowh=30, lmargin=250, rmargin=110):
    """rows: (label, est, lo, hi, tooltip, right-hand text)."""
    H = 40 + len(rows) * rowh + 40
    x0, x1, y0 = lmargin, W - rmargin, 30
    vals = [v for r in rows for v in r[1:4] if v is not None]
    m = max(abs(min(vals + [0])), abs(max(vals + [0]))) * 1.1 or 1
    lo, hi = -m, m
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="{esc(xlab)}">']
    for t in nice_ticks(lo, hi, 6):
        X = sx(t)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="{y0 - 8}" x2="{X:.1f}" y2="{H - 34}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H - 18}" text-anchor="middle">{fm(t, 1)}</text>')
    s.append(f'<line class="thr" x1="{sx(0):.1f}" y1="{y0 - 8}" x2="{sx(0):.1f}" y2="{H - 34}"/>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 3}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(spines(x0, x1, y0 - 8, H - 34))
    for i, (lab, est, l, h, tp, rt) in enumerate(rows):
        y = y0 + i * rowh + 8
        s.append(f'<g {tip(tp)} class="hit"><rect x="0" y="{y - 12}" width="{W}" '
                 f'height="{rowh - 4}" fill="transparent"/>')
        s.append(f'<text class="rlab" x="{x0 - 12}" y="{y + 4}" text-anchor="end">{esc(lab)}</text>')
        if est is not None:
            s.append(f'<line class="whisk hi" x1="{sx(l):.1f}" y1="{y:.1f}" x2="{sx(h):.1f}" '
                     f'y2="{y:.1f}" style="stroke:var(--s1)"/>')
            s.append(f'<circle class="dot" cx="{sx(est):.1f}" cy="{y:.1f}" r="5.5" '
                     f'style="fill:var(--s1)"/>')
        s.append(f'<text class="val" x="{x1 + 12}" y="{y + 4}">{rt}</text></g>')
    s.append('</svg>')
    return ''.join(s)


def slope(pairs, colors, labels=('Pre', 'On Dara'), ylab='log1p(TMM-CPM)', W=430, H=430):
    """pairs: (y_pre, y_on, group, patient) on the shared log1p axis."""
    x0, x1, y0, y1 = 70, W - 70, 22, H - 52
    sy = lambda v: y1 - (v - LLO) / (LHI - LLO) * (y1 - y0)
    xa, xb = x0 + 50, x1 - 50
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch bx" role="img" aria-label="Paired change">']
    for tv, tl in LTICKS:
        Y = sy(tv)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">{tl}</text>')
    s.append(f'<text class="axlab" x="16" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 16 {(y0 + y1) / 2:.0f})" text-anchor="middle">{esc(ylab)}</text>')
    s.append(spines(x0, x1, y0, y1))
    for a, b, g, p in pairs:
        col = colors.get(g, 'var(--s1)')
        t = f'{p} ({g}): {labels[0]} {fm(_np.expm1(a))} → {labels[1]} {fm(_np.expm1(b))} TMM-CPM'
        s.append(f'<g {tip(t)} class="hit"><line class="ln" x1="{xa}" y1="{sy(a):.1f}" '
                 f'x2="{xb}" y2="{sy(b):.1f}" style="stroke:{col};opacity:.75"/>'
                 f'<circle class="dot" cx="{xa}" cy="{sy(a):.1f}" r="4.5" style="fill:{col}"/>'
                 f'<circle class="dot" cx="{xb}" cy="{sy(b):.1f}" r="4.5" style="fill:{col}"/></g>')
    for x, lab in [(xa, labels[0]), (xb, labels[1])]:
        s.append(f'<text class="cat" x="{x}" y="{y1 + 20}" text-anchor="middle">{esc(lab)}</text>')
    s.append('</svg>')
    return ''.join(s)


def matrix(agents, patients, groups_order, W=980, rowh=15, lmargin=150):
    """agents: names (rows). patients: [id, group, lines, [codes per agent]],
    already sorted by group. Codes 0/1/2 = not given / exposed / refractory."""
    n = len(patients)
    top = 40
    cw = max(2.5, min(9.0, (W - lmargin - 16) / max(n, 1)))
    H = top + len(agents) * rowh + 30
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch hm" role="img" aria-label="Prior therapy by patient">']
    # group header
    j = 0
    for gname in groups_order:
        k = sum(1 for p in patients if p[1] == gname)
        if not k:
            continue
        xa = lmargin + j * cw
        xb = lmargin + (j + k) * cw
        s.append(f'<line class="axis" x1="{xa + 1:.1f}" y1="{top - 8}" x2="{xb - 1:.1f}" y2="{top - 8}"/>')
        s.append(f'<text class="catn" x="{(xa + xb) / 2:.1f}" y="{top - 14}" '
                 f'text-anchor="middle">{esc(gname)} · {k}</text>')
        j += k
    for i, ag in enumerate(agents):
        y = top + i * rowh
        s.append(f'<text class="rlab" x="{lmargin - 8}" y="{y + rowh - 4}" text-anchor="end">{esc(ag)}</text>')
        for c, (pid, g, lines, codes) in enumerate(patients):
            v = codes[i]
            col = EXPO_COL.get(v, 'var(--plane)')
            t = f'{pid} · {g} · {fm(lines, 0) if lines is not None else "?"} prior lines · {ag}: {EXPO_LAB.get(v, "unknown")}'
            s.append(f'<rect class="hmc" x="{lmargin + c * cw:.2f}" y="{y + 1}" '
                     f'width="{max(cw - 0.6, 1):.2f}" height="{rowh - 2}" style="fill:{col}" {tip(t)}/>')
    s.append(f'<text class="axlab" x="{lmargin}" y="{H - 8}">each column is one patient '
             f'(RRMM with a treatment record), sorted by daratumumab status then prior lines</text>')
    s.append('</svg>')
    return ''.join(s)


def obs_exp(points, gene, W=400):
    """Observed vs expected % of cells detected; diagonal = uniform expression."""
    x0, y0 = 58, 18
    SIDE = W - x0 - 18
    x1, y1 = x0 + SIDE, y0 + SIDE
    H = y1 + 46
    vmax = max([max(p[0], p[1]) for p in points] + [1]) * 1.06
    sc = lambda v: v / vmax * SIDE
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch bx" role="img" aria-label="{esc(gene)} detection">']
    for t in nice_ticks(0, vmax, 5):
        s.append(f'<line class="grid" x1="{x0}" y1="{y1 - sc(t):.1f}" x2="{x1}" y2="{y1 - sc(t):.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{y1 - sc(t) + 4:.1f}" text-anchor="end">{fm(t, 0)}</text>')
        s.append(f'<text class="tick" x="{x0 + sc(t):.1f}" y="{y1 + 16}" text-anchor="middle">{fm(t, 0)}</text>')
    s.append(f'<line class="ident" x1="{x0}" y1="{y1}" x2="{x1:.1f}" y2="{y0:.1f}"/>')
    s.append(f'<text class="thrl" x="{x1 - 4:.1f}" y="{y0 + 12:.1f}" text-anchor="end">uniform</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 6}" text-anchor="middle">'
             f'expected % of cells (uniform, depth-matched)</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" text-anchor="middle">observed % of cells</text>')
    s.append(spines(x0, x1, y0, y1))
    for e, o, p in points:
        t = f'{p}: observed {fm(o)}% · expected {fm(e)}% of malignant cells'
        s.append(f'<circle class="pt pt2" cx="{x0 + sc(e):.1f}" cy="{y1 - sc(o):.1f}" r="4.5" '
                 f'style="fill:var(--s1)" {tip(t)}/>')
    s.append('</svg>')
    return ''.join(s)


def scatter_grp(points, colors, xlab, ylab, W=520, xint=True):
    """points: (x, y log1p, group, id). Integer x gets a small deterministic jitter."""
    x0, y0, x1 = 64, 20, W - 20
    H = 380
    y1 = H - 52
    xs = [p[0] for p in points if p[0] is not None]
    xlo, xhi = min(xs) - 0.6, max(xs) + 0.6
    sx = lambda v: x0 + (v - xlo) / (xhi - xlo) * (x1 - x0)
    sy = lambda v: y1 - (v - LLO) / (LHI - LLO) * (y1 - y0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch bx" role="img" aria-label="{esc(ylab)} by {esc(xlab)}">']
    for tv, tl in LTICKS:
        Y = sy(tv)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">{tl}</text>')
    for t in range(int(_np.ceil(xlo)), int(_np.floor(xhi)) + 1):
        s.append(f'<text class="tick" x="{sx(t):.1f}" y="{y1 + 18}" text-anchor="middle">{t}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 8}" text-anchor="middle">{esc(xlab)}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" text-anchor="middle">{esc(ylab)}</text>')
    s.append(spines(x0, x1, y0, y1))
    seed = 1
    for x, y, g, pid in points:
        if x is None or y is None:
            continue
        seed = (seed * 1103515245 + 12345) % 2147483648
        jx = (seed / 2147483648 - 0.5) * 0.5 if xint else 0
        off = -0.13 if g == list(colors)[0] else 0.13
        t = f'{pid} · {g} · {fm(x, 0)} prior lines · {fm(_np.expm1(y))} TMM-CPM'
        s.append(f'<circle class="pt pt2" cx="{sx(x + off + jx * 0.4):.1f}" cy="{sy(y):.1f}" r="4" '
                 f'style="fill:{colors.get(g, "var(--s1)")}" {tip(t)}/>')
    s.append('</svg>')
    return ''.join(s)


def scatter_log(points, colors, xlab, ylab, W=440, order=None, highlight=()):
    """Square scatter, both axes log1p on the shared range. points: (x, y, group, id).
    Groups drawn in `order` so the highlighted ones sit on top; only `highlight`
    groups get the large marker."""
    x0, y0 = 58, 18
    SIDE = W - x0 - 18
    x1, y1 = x0 + SIDE, y0 + SIDE
    H = y1 + 46
    sc = lambda v: (v - LLO) / (LHI - LLO) * SIDE
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch bx" role="img" aria-label="{esc(ylab)} versus {esc(xlab)}">']
    for tv, tl in LTICKS:
        s.append(f'<line class="grid" x1="{x0}" y1="{y1 - sc(tv):.1f}" x2="{x1}" y2="{y1 - sc(tv):.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{y1 - sc(tv) + 4:.1f}" text-anchor="end">{tl}</text>')
        s.append(f'<text class="tick" x="{x0 + sc(tv):.1f}" y="{y1 + 16}" text-anchor="middle">{tl}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 6}" text-anchor="middle">{esc(xlab)}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" text-anchor="middle">{esc(ylab)}</text>')
    s.append(spines(x0, x1, y0, y1))
    for grp in (order or list(colors)):
        big = grp in highlight
        for x, y, g, pid in points:
            if g != grp or x is None or y is None:
                continue
            t = f'{pid} · {g} · {xlab.split(",")[0]} {fm(_np.expm1(x))} · {ylab.split(",")[0]} {fm(_np.expm1(y))} TMM-CPM'
            s.append(f'<circle class="pt pt2" cx="{x0 + sc(x):.1f}" cy="{y1 - sc(y):.1f}" '
                     f'r="{5.5 if big else 3.5}" style="fill:{colors[g]}{";opacity:1" if big else ""}" {tip(t)}/>')
    s.append('</svg>')
    return ''.join(s)
