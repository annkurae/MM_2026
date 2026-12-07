# -*- coding: utf-8 -*-
"""Slide-only chart pieces and the chart exporter for bpc_make_deck.

Everything here is SVG so a chart can leave the deck as a standalone file:
heat tables and Table 1 are drawn as SVG (not HTML) for that reason. Mark and
colour rules are bpc_svg's (dataviz skill specs, validated palette tokens).

export(): resolves the CSS custom properties to the light-theme values in
bpc_style.css, embeds the chart CSS, draws the legend into the SVG, strips the
hover layer, and writes <name>.svg plus <name>.png (rsvg-convert, 2x). Fonts
name IBM Plex first, then DejaVu (what the server has, for the PNG) and Arial
(what PowerPoint will have, for the SVG).
"""
import math
import re
import shutil
import subprocess
from pathlib import Path

import bpc_svg as S
from bpc_svg import esc, fm, tip

HERE = Path(__file__).resolve().parent
RSVG = shutil.which('rsvg-convert') or '/home/projects/amit/annaku/miniconda3/bin/rsvg-convert'
SANS = "'IBM Plex Sans','DejaVu Sans Condensed',Arial,Helvetica,sans-serif"
MONO = "'IBM Plex Mono','DejaVu Sans Mono',Menlo,Consolas,monospace"

# Slide-size text: applied under .slide in the deck and to every exported chart,
# so a pasted image reads the same as the slide.
DECK_TEXT = {
    '.cat': 'font-size:15px', '.tick': 'font-size:13px', '.catn': 'font-size:12.5px',
    '.val': 'font-size:13px', '.segv': 'font-size:13px', '.axlab': 'font-size:13.5px',
    '.endlab': 'font-size:15px', '.rt': 'font-size:13px', '.rn': 'font-size:12.5px',
    '.mt': 'font-size:15px', '.mxh': 'font-size:12px',
    '.hct': 'font-size:14px', '.hch': 'font-size:13.5px', '.hcr': 'font-size:14.5px',
    '.tbh': 'font-size:12.5px', '.tbc': 'font-size:14px', '.tbl0': 'font-size:15px', '.tbsec': 'font-size:15px',
    '.stt': 'font-size:17px', '.std': 'font-size:14px', '.stv': 'font-size:25px', '.stu': 'font-size:12.5px',
    '.stn': 'font-size:15px', '.lgt': 'font-size:14px', '.ctitle': 'font-size:16px',
}


def deck_text_css(prefix=''):
    return ''.join(f'{prefix}{k}{{{v}}}' for k, v in DECK_TEXT.items())


# classes used only by the pieces below (appended to the chart CSS in the deck)
DECK_CHART_CSS = """
.hc{stroke:var(--card);stroke-width:2}
.hct{font-family:var(--f-mono);font-size:12px;font-variant-numeric:tabular-nums}
.hch{fill:var(--text-secondary);font-size:12px;font-weight:600}
.hcr{fill:var(--text-primary);font-size:12.5px}
.tbh{fill:var(--text-secondary);font-family:var(--f-mono);font-size:11px;font-weight:600;letter-spacing:.04em}
.tbc{fill:var(--text-secondary);font-family:var(--f-mono);font-size:12.5px;font-variant-numeric:tabular-nums}
.tbl0{fill:var(--text-primary);font-size:13px;font-weight:500}
.tbsec{fill:var(--text-primary);font-size:13px;font-weight:700}
.tbr{stroke:var(--grid);stroke-width:1}
.tbr.hd{stroke:var(--axis)}
.stb{fill:var(--surface-1);stroke:var(--border);stroke-width:1}
.stn{fill:var(--accent);font-size:13px;font-weight:700;font-family:var(--f-mono)}
.stt{fill:var(--text-primary);font-size:15px;font-weight:600}
.std{fill:var(--text-secondary);font-size:12px}
.stv{fill:var(--text-primary);font-size:22px;font-weight:700;font-variant-numeric:tabular-nums}
.stu{fill:var(--muted);font-size:11px;font-family:var(--f-mono)}
.stl{stroke:var(--axis);stroke-width:1.5}
.lgt{fill:var(--text-secondary);font-size:12px}
.ctitle{fill:var(--text-primary);font-size:14px;font-weight:600}
"""


# ================================================================ heat table
def heat_svg(rows, cols, cells, W=620, ch=30, lmargin=200, head=34, col_labels=None):
    """Grid of shaded cells. cells[r][c] = dict(v=0..1 or None, txt, tip)."""
    cw = (W - lmargin) / max(1, len(cols))
    labs = []
    for c in cols:
        lab = (col_labels or {}).get(c, c)
        if S.tw(lab, 13.5) > cw - 6 and ' ' in lab:
            k = lab.rfind(' ', 0, len(lab) // 2 + 3)
            k = k if k > 0 else lab.find(' ')
            labs.append([lab[:k], lab[k + 1:]])
        else:
            labs.append([lab])
    if any(len(x) > 1 for x in labs):
        head += 16
    H = head + len(rows) * ch + 4
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Heat table">']
    for j, lines in enumerate(labs):
        x = lmargin + j * cw + cw / 2
        for k, line in enumerate(lines):
            yy = head - 12 - 16 * (len(lines) - 1 - k)
            s.append(f'<text class="hch" x="{x:.1f}" y="{yy}" text-anchor="middle">{esc(line)}</text>')
    for i, r in enumerate(rows):
        y = head + i * ch
        s.append(f'<text class="hcr" x="{lmargin - 10}" y="{y + ch / 2 + 4.5:.1f}" text-anchor="end">{esc(r)}</text>')
        for j, c in enumerate(cols):
            cell = cells[r][c]
            x = lmargin + j * cw
            v = cell.get('v')
            if v is None:
                s.append(f'<text class="hct" x="{x + cw / 2:.1f}" y="{y + ch / 2 + 4.5:.1f}" text-anchor="middle" '
                         f'style="fill:var(--muted)">{esc(cell.get("txt", "—"))}</text>')
                continue
            k = 0 if v <= 0 else min(7, 1 + int(v * 7 - 1e-9))
            fill = 'var(--surface-1)' if k == 0 else f'var(--q{k})'
            ink = 'var(--text-secondary)' if k == 0 else f'var(--qt{k})'
            t = tip(cell.get('tip')) if cell.get('tip') else ''
            s.append(f'<rect class="hc" x="{x:.1f}" y="{y:.1f}" width="{cw:.1f}" height="{ch}" rx="5" '
                     f'style="fill:{fill}" {t}/>')
            s.append(f'<text class="hct" x="{x + cw / 2:.1f}" y="{y + ch / 2 + 4.5:.1f}" text-anchor="middle" '
                     f'style="fill:{ink};pointer-events:none">{esc(cell["txt"])}</text>')
    s.append('</svg>')
    return ''.join(s)


# ================================================================ table
def table_svg(head, rows, W=1180, rh=27, first_w=300, sections=()):
    """Plain table as SVG. rows: list of lists (first cell = label); a row whose
    label is in `sections` is drawn as a bold section header."""
    ncol = len(head) - 1
    cw = (W - first_w) / max(1, ncol)
    H = 30 + len(rows) * rh + 6
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Table">']
    s.append(f'<text class="tbh" x="0" y="18">{esc(head[0]).upper()}</text>')
    for j, h in enumerate(head[1:]):
        s.append(f'<text class="tbh" x="{first_w + (j + 1) * cw - 8:.1f}" y="18" text-anchor="end">{esc(h)}</text>')
    s.append(f'<line class="tbr hd" x1="0" y1="26" x2="{W}" y2="26"/>')
    for i, r in enumerate(rows):
        y = 30 + i * rh
        sec = r[0] in sections
        s.append(f'<text class="{"tbsec" if sec else "tbl0"}" x="{0 if sec else 8}" y="{y + rh / 2 + 4.5:.1f}">{esc(r[0])}</text>')
        for j, v in enumerate(r[1:]):
            s.append(f'<text class="tbc" x="{first_w + (j + 1) * cw - 8:.1f}" y="{y + rh / 2 + 4.5:.1f}" text-anchor="end">{esc(v)}</text>')
        s.append(f'<line class="tbr" x1="0" y1="{y + rh:.1f}" x2="{W}" y2="{y + rh:.1f}"/>')
    s.append('</svg>')
    return ''.join(s)


# ================================================================ inclusion steps
def steps_svg(steps, W=1180, bh=74, gap=16):
    """Numbered inclusion steps with the samples / patients left after each.
    Each box grows with its wrapped detail text (bh = minimum height)."""
    wrapped = [_wrap(st['detail'], int((W - 210) / 7.8)) for st in steps]
    hs = [max(bh, 50 + 19 * len(w) + 10) for w in wrapped]
    H = sum(hs) + gap * (len(steps) - 1)
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Inclusion criteria">']
    y = 0
    for i, st in enumerate(steps):
        bh_i = hs[i]
        s.append(f'<rect class="stb" x="0" y="{y}" width="{W}" height="{bh_i}" rx="10"/>')
        s.append(f'<text class="stn" x="22" y="{y + 32}">{i + 1}</text>')
        s.append(f'<text class="stt" x="52" y="{y + 32}">{esc(st["rule"])}</text>')
        for k, line in enumerate(wrapped[i]):
            s.append(f'<text class="std" x="52" y="{y + 57 + k * 19}">{esc(line)}</text>')
        if st.get('patients') is not None:
            val, unit = st['patients'], 'patients'
        elif st.get('samples') is not None:
            val, unit = st['samples'], 'samples'
        else:   # free-text note such as '9 biopsies' / '2,005 pseudobulk profiles'
            val, _, unit = str(st.get('note') or '').partition(' ')
        s.append(f'<text class="stv" x="{W - 22}" y="{y + 40}" text-anchor="end">{esc(f"{val:,}" if isinstance(val, int) else val)}</text>')
        if unit:
            s.append(f'<text class="stu" x="{W - 22}" y="{y + 60}" text-anchor="end">{unit}</text>')
        if i < len(steps) - 1:
            s.append(f'<line class="stl" x1="30" y1="{y + bh_i}" x2="30" y2="{y + bh_i + gap}"/>')
        y += bh_i + gap
    s.append('</svg>')
    return ''.join(s)


def _wrap(text, n):
    out, cur = [], ''
    for w in str(text).split():
        if len(cur) + len(w) + 1 > n:
            out.append(cur)
            cur = w
        else:
            cur = (cur + ' ' + w).strip()
    if cur:
        out.append(cur)
    return out


# ================================================================ wide matrix
def matrix_wide(agents, rows, ent_colors, W=1180, rowh=21, lmargin=150, top=34):
    """Patient x agent grid with patients as COLUMNS (fits 16:9). st: 0 not given,
    1 exposed, 2 refractory, -1 unknown; dot = in the last line."""
    groups = []
    for r in rows:
        if not groups or groups[-1][0] != r['e']:
            groups.append([r['e'], 0])
        groups[-1][1] += 1
    gpx = 10
    cw = (W - lmargin - gpx * (len(groups) - 1)) / max(1, len(rows))
    H = top + len(agents) * rowh + 6
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Prior therapy per patient">']
    for i, a in enumerate(agents):
        s.append(f'<text class="cat" x="{lmargin - 10}" y="{top + i * rowh + rowh / 2 + 4:.1f}" text-anchor="end">{esc(a)}</text>')
    x, prev = lmargin, None
    for r in rows:
        if r['e'] != prev:
            if prev is not None:
                x += gpx
            n = next(g[1] for g in groups if g[0] == r['e'])
            s.append(f'<rect x="{x:.1f}" y="{top - 12}" width="{n * cw:.1f}" height="4" rx="2" '
                     f'style="fill:{ent_colors.get(r["e"], "var(--muted)")}"/>')
            lab = f'{r["e"]} · {n}'
            gw = n * cw
            if S.tw(lab, 15) <= gw + 4:
                anchor, lx = ('end', x + gw) if x + S.tw(lab, 15) > W else ('start', x)
                s.append(f'<text class="cat" x="{lx:.1f}" y="{top - 18}" text-anchor="{anchor}">{esc(lab)}</text>')
            elif S.tw(r['e'], 15) <= gw + 4:
                s.append(f'<text class="cat" x="{x:.1f}" y="{top - 18}">{esc(r["e"])}</text>')
            prev = r['e']
        for i, (st, la) in enumerate(zip(r['st'], r['last'])):
            cls = {0: 'x0', 1: 'x1', 2: 'x2', -1: 'xu'}[st]
            lab = {0: 'Not given', 1: 'Exposed', 2: 'Refractory', -1: 'Unknown'}[st]
            t = tip([f'{agents[i]}: {lab}' + (' · last line' if la else ''),
                     f'{r["p"]} · {r["e"]}' + (f' · {int(r["l"])} prior lines' if r.get('l') is not None else '')],
                    focus=False)
            gap = 1 if cw > 3 else 0.3
            s.append(f'<rect class="mc {cls}" x="{x + gap / 2:.2f}" y="{top + i * rowh + 1.5:.1f}" '
                     f'width="{max(cw - gap, .6):.2f}" height="{rowh - 3}" rx="1" {t}/>')
            if la and cw >= 3:
                s.append(f'<circle class="lastdot" cx="{x + cw / 2:.2f}" cy="{top + i * rowh + rowh / 2:.1f}" r="{min(2.2, cw / 2.6):.2f}"/>')
        x += cw
    s.append('</svg>')
    return ''.join(s)


# ================================================================ KM grid
def km_grid(curves, overall, color, ticks, ncol=4, pw=290, ph=220):
    """Small multiples in ONE svg (exportable): group in the accent, all in grey."""
    nrow = math.ceil(len(curves) / ncol)
    W, H = ncol * pw, nrow * ph
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Small multiples">']
    xmax = ticks[-1]
    for k, c in enumerate(curves):
        ox, oy = (k % ncol) * pw, (k // ncol) * ph
        x0, x1, y0, y1 = ox + 38, ox + pw - 16, oy + 34, oy + ph - 34
        sx = lambda v: x0 + min(v, xmax) / xmax * (x1 - x0)
        sy = lambda v: y1 - v * (y1 - y0)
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
        s.append(f'<text class="mt" x="{x0}" y="{oy + 16}">{esc(c["group"])}</text>')
        s.append(f'<text class="catn" x="{x0}" y="{oy + 30}">n={c["n"]} · {c["events"]} ev · median '
                 f'{fm(med, 1) if med is not None else "NR"}</text>')
        s.append(f'<line class="axis" x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}"/>')
    s.append('</svg>')
    return ''.join(s)


# ================================================================ export
def _tokens():
    css = (HERE / 'bpc_style.css').read_text()
    root = css[css.index(':root{'):css.index('}', css.index(':root{'))]
    return dict(re.findall(r'--([\w-]+):([^;]+);', root)), css


def chart_css():
    """Chart-class rules from bpc_style.css plus the deck pieces' rules."""
    _, css = _tokens()
    return css[css.index('.grid{'):css.index('.lg{')] + DECK_CHART_CSS + deck_text_css()


def resolve(s, tok):
    s = re.sub(r'color-mix\(in oklab, var\(--([\w-]+)\) (\d+)%, var\(--surface-1\)\)',
               lambda m: _mix(tok.get(m.group(1), '#888888').strip(), tok['surface-1'].strip(),
                              int(m.group(2)) / 100), s)
    for _ in range(3):
        s = re.sub(r'var\(--([\w-]+)\)', lambda m: tok.get(m.group(1), '#888888').strip(), s)
    return s


def _mix(a, b, w):
    ha = [int(a[i:i + 2], 16) for i in (1, 3, 5)]
    hb = [int(b[i:i + 2], 16) for i in (1, 3, 5)]
    return '#' + ''.join(f'{round(w * x + (1 - w) * y):02x}' for x, y in zip(ha, hb))


def standalone(svg, legend=None, title=None):
    """Self-contained SVG: resolved colours, embedded CSS, legend + title drawn in."""
    tok, _ = _tokens()
    tok['f-body'], tok['f-mono'], tok['f-display'] = SANS, MONO, SANS
    css = resolve(chart_css(), tok)
    css = re.sub(r'font-family:[^;}]*IBM Plex Mono[^;}]*', f'font-family:{MONO}', css)
    css += f'text{{font-family:{SANS}}}'
    m = re.match(r'<svg viewBox="0 0 ([\d.]+) ([\d.]+)"([^>]*)>', svg)
    W, H = float(m.group(1)), float(m.group(2))
    body = svg[m.end():-len('</svg>')]
    body = re.sub(r'\s(data-tip|data-km)="[^"]*"', '', body)
    body = re.sub(r'\stabindex="0"', '', body)
    body = re.sub(r'<line class="xhair"[^>]*/>|<rect class="kmhit"[^>]*/>', '', body)
    top, head = 0, []
    if title:
        head.append(f'<text class="ctitle" x="0" y="16">{esc(title)}</text>')
        top = 26
    if legend:
        x, y = 0, top + 12
        for lab, col, *kind in legend:
            k = kind[0] if kind else 'rect'
            wlab = S.tw(lab, 14) + 34
            if x + wlab > W and x > 0:
                x, y = 0, y + 24
            if k == 'line':
                head.append(f'<line x1="{x}" y1="{y}" x2="{x + 16}" y2="{y}" style="stroke:{col};stroke-width:3;stroke-linecap:round"/>')
            elif k == 'miss':
                head.append(f'<rect x="{x}" y="{y - 6}" width="12" height="12" rx="3" class="seg miss"/>')
            else:
                head.append(f'<rect x="{x}" y="{y - 6}" width="12" height="12" rx="3" style="fill:{col}"/>')
            head.append(f'<text class="lgt" x="{x + 20}" y="{y + 4}">{esc(lab)}</text>')
            x += wlab
        top = y + 18
    out = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 {-6 if not top else -4} {W:.0f} {H + top + 10:.0f}" '
           f'width="{W:.0f}" height="{H + top + 10:.0f}"><style>{css}</style>'
           f'{"".join(head)}<g transform="translate(0,{top})">{body}</g></svg>')
    return resolve(out, tok)


def export(name, svg, outdir, legend=None, title=None, png=True):
    outdir.mkdir(parents=True, exist_ok=True)
    p = outdir / f'{name}.svg'
    p.write_text(standalone(svg, legend, title))
    if png and Path(RSVG).exists():
        subprocess.run([RSVG, '-z', '2', '-b', 'white', '-o', str(outdir / f'{name}.png'), str(p)],
                       check=True)
    return p


# ================================================================ denominators
def denom_svg(rows, total, colors, W=1180, rowh=43, lmargin=430):
    """One row per denominator: name + what it is used for on the left, a bar of
    patients with the data split by source, scaled to all `total` patients."""
    x0, x1 = lmargin, W - 170
    H = 20 + len(rows) * rowh
    s = [f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Denominators">']
    for t in S.nice_ticks(0, total, 5):
        X = x0 + t / total * (x1 - x0)
        s.append(f'<line class="grid" x1="{X:.1f}" y1="14" x2="{X:.1f}" y2="{H}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="10" text-anchor="middle">{t:g}</text>')
    srcs = list(colors)
    for i, r in enumerate(rows):
        y = 20 + i * rowh
        bh = 20
        yb = y + (rowh - bh) / 2
        s.append(f'<text class="cat" x="{lmargin - 14}" y="{yb + 8:.1f}" text-anchor="end" style="font-weight:600">{esc(r["label"])}</text>')
        s.append(f'<text class="catn" x="{lmargin - 14}" y="{yb + 25:.1f}" text-anchor="end">{esc(r["used"])}</text>')
        s.append(f'<rect x="{x0}" y="{yb:.1f}" width="{x1 - x0}" height="{bh}" rx="4" class="seg miss"/>')
        x = x0
        segs = [(k, r['by_source'].get(k, 0)) for k in srcs if r['by_source'].get(k, 0)]
        for j, (k, n) in enumerate(segs):
            w = n / total * (x1 - x0)
            last = j == len(segs) - 1
            ww = max(w - (0 if last else 2), .8)
            t = tip([f'{n} patients', f'{r["label"]} · {k}'])
            if last:
                s.append(f'<path class="seg" d="{S.bar_end(x, yb, ww, bh)}" style="fill:{colors[k]}" {t}/>')
            else:
                s.append(f'<rect class="seg" x="{x:.1f}" y="{yb:.1f}" width="{ww:.1f}" height="{bh}" style="fill:{colors[k]}" {t}/>')
            if ww > S.tw(str(n), 13) + 10:
                s.append(f'<text class="segv" x="{x + ww / 2:.1f}" y="{yb + bh / 2 + 4.5:.1f}" text-anchor="middle">{n}</text>')
            x += w
        s.append(f'<text class="val" x="{x1 + 12}" y="{yb + bh / 2 + 4.5:.1f}" style="font-weight:600">{r["n"]} of {total}</text>')
    s.append('</svg>')
    return ''.join(s)
