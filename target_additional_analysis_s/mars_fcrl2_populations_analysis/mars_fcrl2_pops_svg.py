# -*- coding: utf-8 -*-
"""SVG primitives in the CoMMpass report's visual language.

Ported from ../mmrf_fcrl2_target_analysis/mmrf_fcrl2_make_report_tmm.py so the
two reports read as one pair: same class names, same box/whisker/strip anatomy,
same canvas shapes, same palette roles.

Palette: the dataviz reference categorical set, --s1..--s8, selected separately
for light and dark. Validated with the skill's six checks in both modes
(worst adjacent CVD dE 9.1 light / 8.4 dark against an 8.0 target; worst
adjacent normal-vision dE 19.6 / 19.3 against a 15.0 floor). Line and bar charts
sit on the ADJACENT pairlist, which this order passes; only scatter/bubble forms
would need the 3-slot all-pairs cap, and none here uses more than three hues.
Three light-mode hues fall below 3:1 on the card surface, so the relief rule
applies — every chart ships direct labels and a table view.
"""
import html
import math as _m

import numpy as _np
from scipy import stats as _st

# log1p axis, shared by every distribution chart so panels are comparable
LTICKS = [(v, str(v)) for v in [0, 2, 4, 6, 8]]
LLO, LHI = -0.35, 8.6

SER = ['var(--s1)', 'var(--s2)', 'var(--s3)', 'var(--s4)', 'var(--s5)', 'var(--s6)']
SER8 = SER + ['var(--s7)', 'var(--s8)']


def esc(x):
    return html.escape(str(x))


def fm(x, d=1):
    if x is None or (isinstance(x, float) and not _np.isfinite(x)):
        return '—'
    return f'{x:,.{d}f}'


def pv(p):
    if p is None or (isinstance(p, float) and not _np.isfinite(p)):
        return '—'
    if p < 1e-15:
        return '&lt; 1e-15'
    if p < 0.001:
        return f'{p:.1e}'.replace('e-0', 'e-')
    return f'{p:.3f}'


def peq(p):
    s = pv(p)
    return f'p {s}' if s.startswith('&lt;') else f'p = {s}'


def stars(p):
    if p is None:
        return '—'
    if p <= 1e-4:
        return '****'
    if p <= 1e-3:
        return '***'
    if p <= 1e-2:
        return '**'
    if p <= 0.05:
        return '*'
    return 'ns'


def tip(s):
    return f'data-tip="{esc(s)}"' if s else ''


def ax_log(x0, x1, lo, hi):
    return lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)


def spines(x0, x1, ytop, ybot):
    """Left and bottom plot borders, drawn on every chart."""
    return (f'<line class="axis" x1="{x0:.1f}" y1="{ytop:.1f}" '
            f'x2="{x0:.1f}" y2="{ybot:.1f}"/>'
            f'<line class="axis" x1="{x0:.1f}" y1="{ybot:.1f}" '
            f'x2="{x1:.1f}" y2="{ybot:.1f}"/>')


def _rng(seed):
    """MMRF's LCG jitter — deterministic, so the report rebuilds identically."""
    s = seed

    def nxt():
        nonlocal s
        s = (s * 1103515245 + 12345) % 2147483648
        return s / 2147483648 - 0.5
    return nxt


def nice_ticks(lo, hi, n=6):
    if not _np.isfinite(lo) or not _np.isfinite(hi) or hi <= lo:
        return [lo]
    raw = (hi - lo) / n
    mag = 10 ** _m.floor(_m.log10(raw)) if raw > 0 else 1
    for m in (1, 2, 2.5, 5, 10):
        if raw / mag <= m:
            step = m * mag
            break
    else:
        step = 10 * mag
    t0 = _m.ceil(lo / step) * step
    out, v = [], t0
    while v <= hi + step * 1e-6:
        out.append(round(v, 10))
        v += step
    return out


# ============ C1: distribution box/whisker on log1p, linear axis ============
def c1(rows, points, unit='CPM', highlight='FCRL2', W=620, H=430):
    """Horizontal one-row-per-gene landscape. rows: list of dicts with
    gene/median/q05/q25/q75/q95/n (raw units); points: {gene: [log1p vals]}."""
    rows = sorted(rows, key=lambda d: -d['median'])
    x0, x1 = 112, W - 52
    sx = ax_log(x0, x1, -0.3, LHI)
    hl_set = highlight if isinstance(highlight, (list, tuple, set)) else {highlight}
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" '
         f'aria-label="Expression distribution by gene">']
    for tv, tl in LTICKS:
        X = sx(tv)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="30" x2="{X:.1f}" y2="{H - 38}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H - 20}" text-anchor="middle">{tl}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 4}" '
             f'text-anchor="middle">log1p({unit})</text>')
    s.append(spines(x0, x1, 30, H - 38))
    band = (H - 38 - 40) / max(len(rows), 1)
    for i, d in enumerate(rows):
        y = 40 + band * i + band / 2
        hl = d['gene'] in hl_set
        cls = 'hi' if hl else 'lo'
        a, b = sx(_m.log1p(d['q05'])), sx(_m.log1p(d['q95']))
        q1, q3 = sx(_m.log1p(d['q25'])), sx(_m.log1p(d['q75']))
        md = sx(_m.log1p(d['median']))
        _n = f" · n={d['n']:,}" if 'n' in d else ''
        t = (f"{d['gene']}{_n}: median {d['median']:,.1f} {unit} "
             f"(log1p {_m.log1p(d['median']):.2f})"
             f" · IQR {d['q25']:,.1f}–{d['q75']:,.1f} · 5–95% {d['q05']:,.1f}–{d['q95']:,.1f}"
             f" · {d.get('pct_gt50', float('nan')):.0f}% above 50 {unit}")
        s.append(f'<g {tip(t)} class="hit">')
        s.append(f'<rect x="{x0 - 96}" y="{y - band / 2:.1f}" width="{x1 - x0 + 148}" '
                 f'height="{band:.1f}" fill="transparent"/>')
        pts = points.get(d['gene'], [])
        if pts:
            nxt = _rng(i * 7919 + 13)
            spread = min(band * 0.62, 26)
            for v in pts:
                s.append(f'<circle class="spt{" hi" if hl else ""}" cx="{sx(v):.1f}" '
                         f'cy="{y + nxt() * spread:.1f}" r="1.6"/>')
        s.append(f'<line class="whisk {cls}" x1="{a:.1f}" y1="{y:.1f}" '
                 f'x2="{b:.1f}" y2="{y:.1f}"/>')
        s.append(f'<rect class="box {cls}" x="{q1:.1f}" y="{y - 9:.1f}" '
                 f'width="{max(q3 - q1, 2):.1f}" height="18" rx="4"/>')
        s.append(f'<line class="med" x1="{md:.1f}" y1="{y - 9:.1f}" '
                 f'x2="{md:.1f}" y2="{y + 9:.1f}"/>')
        s.append(f'<text class="glab{" b" if hl else ""}" x="{x0 - 12}" '
                 f'y="{y + 4:.1f}" text-anchor="end">{esc(d["gene"])}</text>')
        s.append(f'<text class="val" x="{b + 8:.1f}" y="{y + 4:.1f}">'
                 f'{_m.log1p(d["median"]):.1f}</text>')
        s.append('</g>')
    s.append('</svg>')
    return ''.join(s)


# ============ C2: threshold sweep, cut-offs evenly spaced ============
def c2(cuts, data, unit='CPM', pal=None, W=620, H=440):
    x0, x1, y0, y1 = 58, W - 104, 30, H - 56
    pal = pal or SER
    n = len(cuts)
    sx = lambda i: x0 + (i / max(n - 1, 1)) * (x1 - x0)
    sy = lambda v: y1 - (v / 100) * (y1 - y0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" '
         f'aria-label="Share of patients above expression thresholds">']
    for g in range(0, 101, 25):
        Y = sy(g)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">{g}%</text>')
    for i, c in enumerate(cuts):
        s.append(f'<text class="tick" x="{sx(i):.1f}" y="{y1 + 18:.1f}" '
                 f'text-anchor="middle">{c}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 6}" '
             f'text-anchor="middle">Expression cut-off ({unit})</text>')
    s.append(spines(x0, x1, y0, y1))
    ends = []
    for j, (g, vals) in enumerate(data.items()):
        col = pal[j % len(pal)]
        pts = ' '.join(f'{sx(i):.1f},{sy(v):.1f}' for i, v in enumerate(vals))
        s.append(f'<polyline class="ln" points="{pts}" style="stroke:{col}"/>')
        for i, (c, v) in enumerate(zip(cuts, vals)):
            s.append(f'<circle class="dot hit" cx="{sx(i):.1f}" cy="{sy(v):.1f}" r="4.5" '
                     f'style="fill:{col}" '
                     f'{tip(f"{g}: {v:.1f}% of patients above {c} {unit}")}/>')
        ends.append([sy(vals[-1]), g, col])

    # De-collide the end labels. Series that finish at the same value would
    # otherwise stack their labels on one baseline — common here, where several
    # FCRLs bottom out at 0%. Push them apart, then draw a leader to the line.
    GAP = 13.0
    ends.sort(key=lambda e: e[0])
    for i in range(1, len(ends)):
        if ends[i][0] - ends[i - 1][0] < GAP:
            ends[i][0] = ends[i - 1][0] + GAP
    overflow = ends[-1][0] - (y1 + 4) if ends else 0
    if overflow > 0:                       # keep the block inside the canvas
        for e in ends:
            e[0] -= overflow
    for yy, g, col in ends:
        ty = sy(dict(data)[g][-1])
        if abs(ty - yy) > 1.5:
            s.append(f'<line class="thr" x1="{x1 + 2:.1f}" y1="{ty:.1f}" '
                     f'x2="{x1 + 8:.1f}" y2="{yy - 4:.1f}"/>')
        s.append(f'<text class="endlab" x="{x1 + 10}" y="{yy:.1f}">{esc(g)}</text>')
    s.append('</svg>')
    return ''.join(s)


def legend(items):
    return ('<div class="lg">' + ''.join(
        f'<span class="lgi"><i style="background:{c}"></i>{esc(n)}</span>'
        for n, c in items) + '</div>')


# ============ C3: box + strip, vertical, one group per band ============
def boxstrip(points, order, labels=None, unit='TMM-CPM', ylab=None,
             W=640, H=470, highlight=None, brackets=True,
             ylo=None, yhi=None, yticks=None, raw=False):
    """Vertical box + strip, one band per group.

    Defaults to the shared log1p axis so panels stay comparable. Pass
    ylo/yhi/yticks (and raw=True) for a chart whose values are NOT log1p —
    percentages, for instance — otherwise the marks land off-canvas.
    """
    ks_all = [k for k in order if k in points and len(points[k]) > 0]
    rows_needed = 2 if len(ks_all) > 6 else 1
    band = (26 + rows_needed * 17) if (brackets and len(ks_all) > 1) else 26
    H = H + (band - 26)
    _multi = any('·' in ((labels or {}).get(k, k)) for k in ks_all)
    H = H + (13 if _multi else 0)
    x0, x1, y0, y1 = 64, W - 24, band, H - 58 - (13 if _multi else 0)
    lo = LLO if ylo is None else ylo
    hi = LHI if yhi is None else yhi
    ticks = yticks if yticks is not None else (
        LTICKS if (ylo is None and yhi is None)
        else [(t, fm(t, 0)) for t in nice_ticks(lo, hi, 5)])
    sy = lambda v: y1 - (v - lo) / (hi - lo) * (y1 - y0)
    n = max(len(order), 1)
    band_w = (x1 - x0) / n
    ylab = ylab or f'log1p({unit})'
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="{esc(ylab)} by group">']
    for tv, tl in ticks:
        Y = sy(tv)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">{tl}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" '
             f'text-anchor="middle">{esc(ylab)}</text>')
    s.append(spines(x0, x1, y0, y1))
    for i, k in enumerate(order):
        v = sorted(points.get(k, []))
        if not v:
            continue
        cx = x0 + band_w * i + band_w / 2
        q1 = v[int(.25 * (len(v) - 1))]
        q3 = v[int(.75 * (len(v) - 1))]
        md = float(_np.median(v))
        p5 = v[int(.05 * (len(v) - 1))]
        p95 = v[int(.95 * (len(v) - 1))]
        hl = bool(highlight and k in highlight)
        col = 'var(--s2)' if hl else 'var(--s1)'
        nxt = _rng(i * 7919 + 1)
        for x in v:
            s.append(f'<circle class="pt" cx="{cx + nxt() * min(band_w * 0.52, 30):.1f}" '
                     f'cy="{sy(x):.1f}" r="2" style="fill:{col}"/>')
        bw = min(band_w * 0.44, 34)
        s.append(f'<line class="whisk hi" x1="{cx:.1f}" y1="{sy(p95):.1f}" x2="{cx:.1f}" '
                 f'y2="{sy(p5):.1f}" style="stroke:{col}"/>')
        s.append(f'<rect class="boxo" x="{cx - bw / 2:.1f}" y="{sy(q3):.1f}" '
                 f'width="{bw:.1f}" height="{max(sy(q1) - sy(q3), 3):.1f}" rx="4" '
                 f'style="stroke:{col}"/>')
        s.append(f'<line class="med2" x1="{cx - bw / 2:.1f}" y1="{sy(md):.1f}" '
                 f'x2="{cx + bw / 2:.1f}" y2="{sy(md):.1f}" style="stroke:{col}"/>')
        lab = (labels or {}).get(k, k)
        if raw:
            t = (f"{lab}: n={len(v)} · median {md:.1f} {unit} "
                 f"· IQR {q1:.1f}–{q3:.1f} · 5–95% {p5:.1f}–{p95:.1f}")
        else:
            t = (f"{lab}: n={len(v)} · median {_m.expm1(md):.1f} {unit} "
                 f"· IQR {_m.expm1(q1):.1f}–{_m.expm1(q3):.1f} · log1p median {md:.2f}")
        s.append(f'<rect class="hit" x="{x0 + band_w * i:.1f}" y="{y0}" '
                 f'width="{band_w:.1f}" height="{y1 - y0:.1f}" fill="transparent" {tip(t)}/>')
        parts = [p.strip() for p in lab.split('·')] if '·' in lab else _wrapc(lab)
        for li, part in enumerate(parts):
            s.append(f'<text class="cat" x="{cx:.1f}" y="{y1 + 18 + li * 13:.1f}" '
                     f'text-anchor="middle">{esc(part)}</text>')
        s.append(f'<text class="catn" x="{cx:.1f}" '
                 f'y="{y1 + 32 + (len(parts) - 1) * 13:.1f}" text-anchor="middle">n={len(v)}</text>')
    if brackets and len(ks_all) > 1:
        idx = {k: i for i, k in enumerate(order) if k in points}
        for j in range(len(ks_all) - 1):
            a, b = ks_all[j], ks_all[j + 1]
            try:
                _, p = _st.mannwhitneyu(points[a], points[b], alternative='two-sided')
            except ValueError:
                continue
            ca = x0 + band_w * idx[a] + band_w / 2
            cb = x0 + band_w * idx[b] + band_w / 2
            yb = 12 + (j % rows_needed) * 17
            for xx in (ca, cb):
                s.append(f'<line class="brk" x1="{xx:.1f}" y1="{yb + 5:.1f}" '
                         f'x2="{xx:.1f}" y2="{yb + 9:.1f}"/>')
            s.append(f'<line class="brk" x1="{ca:.1f}" y1="{yb + 5:.1f}" '
                     f'x2="{cb:.1f}" y2="{yb + 5:.1f}"/>')
            stt = stars(float(p))
            cls = 'pv sig' if stt != 'ns' else 'pv'
            dy = 2 if stt == 'ns' else 0
            s.append(f'<text class="{cls}" x="{(ca + cb) / 2:.1f}" y="{yb + 1 + dy:.1f}" '
                     f'text-anchor="middle" '
                     f'{tip(f"{a} vs {b}: Wilcoxon rank-sum p = {p:.3g} {stt} "
                            f"(unadjusted, neighbouring groups only)")}>{stt}</text>')
    s.append('</svg>')
    return ''.join(s)


def _wrapc(label, width=13):
    words = str(label).replace('/', '/ ').split()
    lines, cur = [], ''
    for w in words:
        if len(cur) + len(w) + 1 > width and cur:
            lines.append(cur)
            cur = w
        else:
            cur = (cur + ' ' + w).strip()
    if cur:
        lines.append(cur)
    return lines[:3] or [str(label)]


# ============ C5: horizontal bars (q-values, effect sizes) ============
def barh(items, xlab, W=660, ref=None, reflab='', diverging=False,
         rowh=22, lmargin=228):
    """items: (label, value, tooltip, colour-or-None)."""
    H = 48 + len(items) * rowh + 40
    x0, x1, y0 = lmargin, W - 62, 34
    vals = [v for _, v, _, _ in items if v is not None and _np.isfinite(v)]
    if not vals:
        return '<p class="cap">no data</p>'
    if diverging:
        m = max(abs(min(vals)), abs(max(vals))) * 1.08 or 1
        lo, hi = -m, m
    else:
        lo, hi = min(0, min(vals)), max(vals) * 1.06 or 1
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
    zero = sx(0) if lo < 0 < hi else x0
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="{esc(xlab)}">']
    for t in nice_ticks(lo, hi, 5):
        X = sx(t)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="{y0 - 8}" x2="{X:.1f}" y2="{H - 34}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H - 18}" text-anchor="middle">'
                 f'{fm(t, 0 if abs(t) >= 10 else 2)}</text>')
    if ref is not None:
        X = sx(ref)
        s.append(f'<line class="thr" x1="{X:.1f}" y1="{y0 - 8}" x2="{X:.1f}" y2="{H - 34}"/>')
        s.append(f'<text class="thrl" x="{X + 5:.1f}" y="{y0 - 12}">{esc(reflab)}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 4}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(spines(x0, x1, y0 - 8, H - 34))
    for i, (lab, v, tp, col) in enumerate(items):
        y = y0 + i * rowh
        s.append(f'<g {tip(tp)} class="hit"><rect x="0" y="{y - 2}" width="{W}" '
                 f'height="{rowh - 4}" fill="transparent"/>')
        s.append(f'<text class="rlab" x="{x0 - 10}" y="{y + 11}" text-anchor="end">'
                 f'{esc(lab)}</text>')
        if v is None or not _np.isfinite(v):
            s.append(f'<text class="val" x="{zero + 6:.1f}" y="{y + 11}">—</text></g>')
            continue
        c = col or 'var(--s1)'
        xa, xb = min(zero, sx(v)), max(zero, sx(v))
        s.append(f'<rect x="{xa:.1f}" y="{y}" width="{max(xb - xa, 1.5):.1f}" '
                 f'height="13" rx="4" style="fill:{c}"/>')
        s.append(f'<text class="val" x="{xb + 7:.1f}" y="{y + 11}">'
                 f'{fm(v, 0 if abs(v) >= 10 else 2)}</text></g>')
    if lo < 0 < hi:
        s.append(f'<line class="thr" x1="{zero:.1f}" y1="{y0 - 8}" x2="{zero:.1f}" '
                 f'y2="{H - 34}"/>')
    s.append('</svg>')
    return ''.join(s)


# ============ C6: square scatter ============
def scatter(points, xlab, ylab, groups=None, metas=None, fit=True, W=560, square=True):
    pts = _np.asarray([[p[0], p[1]] for p in points], float)
    ok = _np.isfinite(pts).all(1)
    pts = pts[ok]
    if len(pts) == 0:
        return '<p class="cap">no data</p>'
    x0, y0 = 64, 24
    SIDE = W - x0 - 20
    H = y0 + SIDE + 56 if square else 420
    x1, y1 = x0 + SIDE, y0 + SIDE
    xs, ys = pts[:, 0], pts[:, 1]
    xlo, xhi = float(xs.min()), float(xs.max())
    pad = (xhi - xlo) * 0.05 or 1
    xlo, xhi = xlo - pad, xhi + pad
    ylo = float(min(0, ys.min()))
    yhi = float(ys.max() * 1.05) or 1
    sx = lambda v: x0 + (v - xlo) / (xhi - xlo) * SIDE
    sy = lambda v: y1 - (v - ylo) / (yhi - ylo) * SIDE
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" '
         f'aria-label="{esc(ylab)} versus {esc(xlab)}">']
    for t in nice_ticks(ylo, yhi):
        Y = sy(t)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">'
                 f'{fm(t, 0 if abs(t) >= 10 else 1)}</text>')
    for t in nice_ticks(xlo, xhi):
        s.append(f'<text class="tick" x="{sx(t):.1f}" y="{y1 + 18:.1f}" '
                 f'text-anchor="middle">{fm(t, 0 if abs(t) >= 10 else 2)}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 8}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" '
             f'text-anchor="middle">{esc(ylab)}</text>')
    s.append(spines(x0, x1, y0, y1))
    gi = None
    uq = []
    if groups is not None:
        g = _np.asarray(groups)[ok]
        uq = list(dict.fromkeys(g))
        gi = [uq.index(v) for v in g]
    mt = _np.asarray(metas)[ok] if metas is not None else None
    for i in range(len(pts)):
        col = SER[gi[i] % len(SER)] if gi else 'var(--s1)'
        s.append(f'<circle class="pt pt2" cx="{sx(xs[i]):.1f}" cy="{sy(ys[i]):.1f}" '
                 f'r="4" style="fill:{col}" {tip(mt[i] if mt is not None else "")}/>')
    if fit and len(pts) > 3:
        b, a = _np.polyfit(xs, ys, 1)
        s.append(f'<line class="ident" x1="{sx(xlo):.1f}" y1="{sy(a + b * xlo):.1f}" '
                 f'x2="{sx(xhi):.1f}" y2="{sy(a + b * xhi):.1f}"/>')
    s.append('</svg>')
    return ''.join(s)


# ============ histogram + mixture density ============
def hist_density(edges, counts, curves=None, vline=None, xlab='', vlabel='',
                 W=620, H=430):
    x0, x1, y0, y1 = 64, W - 24, 26, H - 56
    yhi = max(counts) * 1.12 or 1
    xlo, xhi = edges[0], edges[-1]
    sx = lambda v: x0 + (v - xlo) / (xhi - xlo) * (x1 - x0)
    sy = lambda v: y1 - (v / yhi) * (y1 - y0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Distribution">']
    for t in nice_ticks(0, yhi, 5):
        Y = sy(t)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">'
                 f'{fm(t, 0)}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" '
             f'text-anchor="middle">patients</text>')
    for i, c in enumerate(counts):
        xa, xb = sx(edges[i]), sx(edges[i + 1])
        s.append(f'<rect x="{xa:.1f}" y="{sy(c):.1f}" width="{max(xb - xa - 1.5, 1):.1f}" '
                 f'height="{max(sy(0) - sy(c), 0):.1f}" rx="2" style="fill:var(--s1)" '
                 f'opacity="0.5" '
                 f'{tip(f"{c} patients · {edges[i]:.2f}–{edges[i + 1]:.2f}")}/>')
    if curves:
        for ci, (lab, xsv, ysv) in enumerate(curves):
            sc = yhi * 0.92 / (max(ysv) or 1)
            d = ' '.join(f'{"M" if i == 0 else "L"}{sx(xv):.1f},{sy(yv * sc):.1f}'
                         for i, (xv, yv) in enumerate(zip(xsv, ysv)))
            col = SER[(ci + 1) % len(SER)]
            s.append(f'<path class="tl" d="{d}" style="stroke:{col}"/>')
            s.append(f'<text class="endlab" x="{x1 - 6}" y="{y0 + 12 + ci * 15}" '
                     f'text-anchor="end" style="fill:{col}">{esc(lab)}</text>')
    if vline is not None:
        s.append(f'<line class="thr" x1="{sx(vline):.1f}" y1="{y0}" '
                 f'x2="{sx(vline):.1f}" y2="{sy(0):.1f}"/>')
        s.append(f'<text class="thrl" x="{sx(vline) + 6:.1f}" y="{y0 + 12}">'
                 f'{esc(vlabel)}</text>')
    for t in nice_ticks(xlo, xhi):
        s.append(f'<text class="tick" x="{sx(t):.1f}" y="{y1 + 18:.1f}" '
                 f'text-anchor="middle">{fm(t, 1)}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 6}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(spines(x0, x1, y0, y1))
    s.append('</svg>')
    return ''.join(s)


# ============ Kaplan-Meier ============
def km_plot(curves, xlab='months since biopsy', ylab='progression-free',
            W=560, H=470):
    x0, x1, y0, y1 = 64, W - 132, 26, H - 56
    xhi = max(max(c['t']) for c in curves.values() if c['t']) * 1.02
    sx = lambda v: x0 + v / xhi * (x1 - x0)
    sy = lambda v: y1 - v * (y1 - y0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Survival curves">']
    for g in [0, .25, .5, .75, 1.0]:
        Y = sy(g)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">'
                 f'{g:.2f}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" '
             f'text-anchor="middle">{esc(ylab)}</text>')
    for ci, (lab, c) in enumerate(curves.items()):
        col = SER[ci % len(SER)]
        d, prev = [], 1.0
        for t, sv in zip(c['t'], c['s']):
            d.append(f'L{sx(t):.1f},{sy(prev):.1f}')
            d.append(f'L{sx(t):.1f},{sy(sv):.1f}')
            prev = sv
        s.append(f'<path class="tl" d="M{x0:.1f},{sy(1.0):.1f} {" ".join(d)}" '
                 f'style="stroke:{col}"/>')
        s.append(f'<text class="endlab" x="{x1 + 10}" y="{y0 + 16 + ci * 32}" '
                 f'style="fill:{col}">{esc(lab)}</text>')
        s.append(f'<text class="catn" x="{x1 + 10}" y="{y0 + 30 + ci * 32}">'
                 f'median {fm(c.get("median"))} mo</text>')
    for t in nice_ticks(0, xhi):
        s.append(f'<text class="tick" x="{sx(t):.1f}" y="{y1 + 18:.1f}" '
                 f'text-anchor="middle">{fm(t, 0)}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 6}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(spines(x0, x1, y0, y1))
    s.append('</svg>')
    return ''.join(s)


# ============ longitudinal trajectories ============
def traj_plot(trajs, unit='TMM-CPM', cut=None, cutlab='', W=560, H=470):
    x0, x1, y0, y1 = 64, W - 24, 26, H - 56
    sy = lambda v: y1 - (v - LLO) / (LHI - LLO) * (y1 - y0)
    maxb = int(max(max(t['biopsy']) for t in trajs))
    sx = lambda b: x0 + (b - 1) / max(maxb - 1, 1) * (x1 - x0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" '
         f'aria-label="Per-patient trajectories">']
    for tv, tl in LTICKS:
        Y = sy(tv)
        s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0 - 8}" y="{Y + 4:.1f}" text-anchor="end">{tl}</text>')
    s.append(f'<text class="axlab" x="14" y="{(y0 + y1) / 2:.0f}" '
             f'transform="rotate(-90 14 {(y0 + y1) / 2:.0f})" '
             f'text-anchor="middle">log1p({unit})</text>')
    if cut is not None:
        Y = sy(_m.log1p(cut))
        s.append(f'<line class="thr" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="thrl" x="{x1 - 6}" y="{Y - 6:.1f}" text-anchor="end">'
                 f'{esc(cutlab)}</text>')
    # Direction is polarity, so it takes the diverging pair with a neutral middle.
    for t in trajs:
        b, v = t['biopsy'], t['log']
        d = (v[-1] - v[0]) / _m.log(2)
        col = 'var(--neg)' if d <= -1 else ('var(--s1)' if d >= 1 else 'var(--grey)')
        pth = ' '.join(f'{"M" if i == 0 else "L"}{sx(bb):.1f},{sy(vv):.1f}'
                       for i, (bb, vv) in enumerate(zip(b, v)))
        tp = (f"{t['patient']}: {_m.expm1(v[0]):.1f} → {_m.expm1(v[-1]):.1f} {unit}"
              f" · log2FC {d:+.2f}")
        s.append(f'<g {tip(tp)} class="hit">')
        s.append(f'<path class="tl" d="{pth}" style="stroke:{col}" opacity="0.8"/>')
        for bb, vv in zip(b, v):
            s.append(f'<circle class="tp" cx="{sx(bb):.1f}" cy="{sy(vv):.1f}" r="3" '
                     f'style="fill:{col}"/>')
        s.append('</g>')
    s.append(spines(x0, x1, y0, y1))
    for i in range(1, maxb + 1):
        s.append(f'<text class="cat" x="{sx(i):.1f}" y="{y1 + 20:.1f}" '
                 f'text-anchor="middle">biopsy {i}</text>')
    s.append('</svg>')
    return ''.join(s)


# ============ dumbbell: two group medians per gene ============
def dumbbell(rows, xlab, labels=('A', 'B'), W=620, rowh=30):
    H = 44 + len(rows) * rowh + 42
    x0, x1, y0 = 150, W - 70, 34
    vals = [v for r in rows for v in (r['a'], r['b']) if v is not None]
    lo, hi = min(vals + [0]), max(vals) * 1.06
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="{esc(xlab)}">']
    for t in nice_ticks(lo, hi, 5):
        X = sx(t)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="{y0 - 8}" x2="{X:.1f}" y2="{H - 36}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H - 20}" text-anchor="middle">'
                 f'{fm(t, 1)}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 5}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(spines(x0, x1, y0 - 8, H - 36))
    for i, r in enumerate(rows):
        y = y0 + i * rowh + 6
        a, b = sx(r['a']), sx(r['b'])
        s.append(f'<g {tip(r.get("tip", ""))} class="hit">')
        s.append(f'<rect x="0" y="{y - 12}" width="{W}" height="{rowh - 4}" fill="transparent"/>')
        s.append(f'<line class="conn" x1="{a:.1f}" y1="{y:.1f}" x2="{b:.1f}" y2="{y:.1f}"/>')
        s.append(f'<circle class="dot" cx="{a:.1f}" cy="{y:.1f}" r="6" style="fill:var(--s1)"/>')
        s.append(f'<circle class="dot" cx="{b:.1f}" cy="{y:.1f}" r="6" style="fill:var(--s2)"/>')
        s.append(f'<text class="rlab" x="{x0 - 12}" y="{y + 4:.1f}" text-anchor="end">'
                 f'{esc(r["gene"])}</text>')
        s.append(f'<text class="val" x="{max(a, b) + 10:.1f}" y="{y + 4:.1f}">'
                 f'{r.get("note", "")}</text></g>')
    s.append('</svg>')
    return ''.join(s)


# ============ tables ============
def tbl(head, rows, cls=''):
    th = ''.join(f'<th>{h}</th>' for h in head)
    tr = ''.join('<tr>' + ''.join(f'<td>{c}</td>' for c in r) + '</tr>' for r in rows)
    return f'<div class="tw"><table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table></div>'


def details(summary, inner):
    return f'<details><summary>{esc(summary)}</summary>{inner}</details>'


# ---------------------------------------------------------------- heatmap
# Added for the cross-population report. The malignant report had nothing that
# showed one value per (gene x gate); everything there was a single gate.
QRAMP = ['var(--q1)', 'var(--q2)', 'var(--q3)', 'var(--q4)', 'var(--q5)',
         'var(--q6)', 'var(--q7)']
GRAMP = ['var(--g1)', 'var(--g2)', 'var(--g3)', 'var(--g4)', 'var(--g5)',
         'var(--g6)', 'var(--g7)']


def _ramp_pick(frac, ramp):
    """Index a discrete sequential ramp. frac in 0..1."""
    if frac is None or not _m.isfinite(frac):
        return 'var(--plane)'
    k = int(round(max(0.0, min(1.0, frac)) * (len(ramp) - 1)))
    return ramp[k]


def heatmap(rows, cols, values, rowlab=None, collab=None, unit='CPM',
            scale='row', ramp=None, cellw=46, cellh=25, left=132, top=104,
            fmt=lambda v: fm(v, 0), title_note='', zero_is_blank=True):
    """Discrete-ramp heatmap, one cell per (row, col).

    values : dict[(row, col)] -> float or None

    scale='row'    each row normalised to its own max (compare gates within a
                   gene; the default, because genes differ by 100x in absolute
                   level and a shared scale would render every low-abundance
                   gene as a blank strip)
    scale='global' one scale for the whole grid

    Values are ranked on log1p so the ramp is not dominated by one huge cell.
    Every cell carries its number as text, so the ramp is redundant encoding
    and the chart survives colour-vision deficiency and greyscale printing.
    """
    ramp = ramp or QRAMP
    W = left + cellw * len(cols) + 16
    H = top + cellh * len(rows) + 34
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" '
         f'aria-label="{esc(unit)} by gene and population">']

    gmax = 0.0
    for v in values.values():
        if v is not None and _m.isfinite(v):
            gmax = max(gmax, _m.log1p(max(v, 0)))

    # column headers, rotated so long gate names fit a narrow cell
    for j, c in enumerate(cols):
        x = left + cellw * j + cellw / 2
        lab = (collab or {}).get(c, c)
        s.append(f'<text class="cat" x="{x:.1f}" y="{top - 8}" '
                 f'transform="rotate(-42 {x:.1f} {top - 8})" '
                 f'text-anchor="start">{esc(lab)}</text>')

    for i, r in enumerate(rows):
        y = top + cellh * i
        rlab = (rowlab or {}).get(r, r)
        s.append(f'<text class="glab b" x="{left - 8}" y="{y + cellh / 2 + 4:.1f}" '
                 f'text-anchor="end">{esc(rlab)}</text>')
        rmax = 0.0
        for c in cols:
            v = values.get((r, c))
            if v is not None and _m.isfinite(v):
                rmax = max(rmax, _m.log1p(max(v, 0)))
        denom = (rmax if scale == 'row' else gmax) or 1.0
        for j, c in enumerate(cols):
            x = left + cellw * j
            v = values.get((r, c))
            if v is None or not _m.isfinite(v):
                fill, txt = 'var(--plane)', ''
            elif zero_is_blank and v <= 0:
                fill, txt = 'var(--plane)', '0'
            else:
                fill = _ramp_pick(_m.log1p(max(v, 0)) / denom, ramp)
                txt = fmt(v)
            # ink contrast: the top third of either ramp is dark enough to need
            # the inverted text token
            dark = fill in (ramp[-1], ramp[-2])
            tcol = 'var(--ink-hi)' if dark else 'var(--ink-lo)'
            s.append(f'<rect x="{x + 1}" y="{y + 1}" width="{cellw - 2}" '
                     f'height="{cellh - 2}" rx="3" style="fill:{fill}" '
                     f'{tip(f"{rlab} in {(collab or {}).get(c, c)}: "
                            f"{(fmt(v) if v is not None else "not measured")} {unit}")}/>')
            if txt:
                s.append(f'<text class="cellv" x="{x + cellw / 2:.1f}" '
                         f'y="{y + cellh / 2 + 4:.1f}" text-anchor="middle" '
                         f'style="fill:{tcol}">{esc(txt)}</text>')
    note = title_note or (
        'shaded within each row (log1p), darker = higher' if scale == 'row'
        else 'one shared scale (log1p), darker = higher')
    s.append(f'<text class="tick" x="{left}" y="{H - 12}">{esc(unit)} — {esc(note)}</text>')
    s.append('</svg>')
    return ''.join(s)


# ---------------------------------------------------------------- panel strip
# One row per gene, one sub-row per gate: jittered per-patient points behind a
# horizontal box (IQR + 5-95% whiskers + median). Reproduces the layout of the
# reference figure.
#
# UNIT IS log1p(CPM), the report's cross-gate unit. The reference figure used
# log TMM; cross-gate TMM is not valid here because TMM assumes most genes are
# unchanged between the samples compared, which is false between a B cell and a
# plasma cell. The gate ordering is unaffected.
PANEL_COL = {'Malignant': 'var(--s2)', 'Normal_PC': 'var(--s1)',
             'B': 'var(--grey)'}


def _swarm(xs, r=2.0, band=30.0):
    """Deterministic beeswarm offsets: every point gets its own slot where the
    band allows it, so overlapping values stay individually visible instead of
    stacking into one opaque blob.

    Returns a list of y-offsets aligned with the input order.
    """
    n = len(xs)
    order = sorted(range(n), key=lambda i: (xs[i], i))
    step = 2 * r + 0.55
    lim = band / 2 - r
    placed = []                      # (x, offset)
    off = [0.0] * n
    for i in order:
        x = xs[i]
        # candidate offsets fanning out from the centre line
        k, cand = 0, 0.0
        while True:
            hit = False
            for px, po in placed:
                if abs(px - x) < 2 * r + 0.4 and abs(po - cand) < step - 0.1:
                    hit = True
                    break
            if not hit:
                break
            k += 1
            mag = ((k + 1) // 2) * step
            if mag > lim:
                # band is full at this x: wrap back through the slots so the
                # remaining points stay inside the row rather than escaping it
                cand = ((k * step) % (2 * lim)) - lim
                break
            cand = mag if k % 2 else -mag
        off[i] = cand
        placed.append((x, cand))
    return off


def panelstrip(genes, pops, points, labels=None, unit='CPM', xlab=None,
               W=720, gap=26, colours=None, dot_r=2.0, dot_op=0.78,
               square=True, subh=None):
    """genes: row order. pops: sub-row order. points: dict[(gene, pop)] -> list
    of log1p values (one per patient).

    Each sub-row draws every patient as a beeswarm dot, then an unfilled box:
    5-95% whisker, IQR box, median rule. The box is unfilled so no point is
    hidden behind it.

    square=True sizes the sub-row height so the canvas comes out roughly as
    tall as it is wide.
    """
    colours = colours or PANEL_COL
    labels = labels or {}
    left, right = 104, 30
    top, bot = 18, 56

    if subh is None:
        if square:
            rowh = max((W - top - bot) / max(len(genes), 1), 54.0)
            subh = max((rowh - gap) / max(len(pops), 1), 17.0)
        else:
            subh = 21.0
    rowh = len(pops) * subh + gap
    H = top + len(genes) * rowh + bot
    x0, x1 = left, W - right

    vals = [v for k in points for v in points[k]]
    hi = (max(vals) if vals else 1.0) * 1.03
    lo = -hi * 0.02
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)

    xlab = xlab or f'expression, log1p({unit})'
    s = [f'<svg viewBox="0 0 {W} {H:.0f}" class="ch" role="img" '
         f'aria-label="{esc(xlab)} by gene and gate">']

    for tv in nice_ticks(0, hi, 6):
        X = sx(tv)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="{top}" x2="{X:.1f}" '
                 f'y2="{H - bot + 6:.1f}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H - bot + 22:.1f}" '
                 f'text-anchor="middle">{fm(tv, 0)}</text>')
    s.append(f'<text class="axlab" x="{(x0 + x1) / 2:.0f}" y="{H - 8:.0f}" '
             f'text-anchor="middle">{esc(xlab)}</text>')
    s.append(spines(x0, x1, top, H - bot + 6))

    for gi, gname in enumerate(genes):
        ytop = top + gi * rowh + gap / 2
        ymid = ytop + len(pops) * subh / 2
        if gi % 2 == 0:
            s.append(f'<rect x="{x0}" y="{ytop - gap / 2 + 1:.1f}" '
                     f'width="{x1 - x0}" height="{rowh - 2:.1f}" rx="5" '
                     f'style="fill:var(--wash);opacity:.5"/>')
        s.append(f'<text class="glab b" x="{left - 14}" y="{ymid + 4:.1f}" '
                 f'text-anchor="end">{esc(gname)}</text>')
        for pi, p in enumerate(pops):
            y = ytop + pi * subh + subh / 2
            col = colours.get(p, 'var(--s1)')
            v = sorted(points.get((gname, p), []))
            if not v:
                continue
            lab = labels.get(p, p)
            n = len(v)
            q1 = v[int(.25 * (n - 1))]
            q3 = v[int(.75 * (n - 1))]
            md = float(_np.median(v))
            p5 = v[int(.05 * (n - 1))]
            p95 = v[int(.95 * (n - 1))]

            px = [sx(x) for x in v]
            offs = _swarm(px, r=dot_r, band=subh * 0.94)
            for X, dy in zip(px, offs):
                s.append(f'<circle cx="{X:.1f}" cy="{y + dy:.1f}" '
                         f'r="{dot_r}" style="fill:{col};opacity:{dot_op}"/>')

            bh = subh * 0.80
            s.append(f'<line class="whisk" x1="{sx(p5):.1f}" y1="{y:.1f}" '
                     f'x2="{sx(p95):.1f}" y2="{y:.1f}" '
                     f'style="stroke:var(--text-primary);stroke-width:1"/>')
            s.append(f'<rect x="{sx(q1):.1f}" y="{y - bh / 2:.1f}" '
                     f'width="{max(sx(q3) - sx(q1), 2):.1f}" height="{bh:.1f}" '
                     f'rx="3" style="fill:none;stroke:var(--text-primary);'
                     f'stroke-width:1.4"/>')
            s.append(f'<line x1="{sx(md):.1f}" y1="{y - bh / 2:.1f}" '
                     f'x2="{sx(md):.1f}" y2="{y + bh / 2:.1f}" '
                     f'style="stroke:var(--text-primary);stroke-width:2.6"/>')
            t = (f'{gname} in {lab}: n = {n} \u00b7 median {_m.expm1(md):.1f} '
                 f'{unit} \u00b7 IQR {_m.expm1(q1):.1f}-{_m.expm1(q3):.1f} '
                 f'\u00b7 5-95% {_m.expm1(p5):.1f}-{_m.expm1(p95):.1f}')
            s.append(f'<rect class="hit" x="{x0}" y="{y - subh / 2:.1f}" '
                     f'width="{x1 - x0}" height="{subh:.1f}" fill="transparent" '
                     f'{tip(t)}/>')
    s.append('</svg>')
    return ''.join(s)
