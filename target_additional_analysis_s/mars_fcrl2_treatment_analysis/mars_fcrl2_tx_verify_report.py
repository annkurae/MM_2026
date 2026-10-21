# -*- coding: utf-8 -*-
"""Structural checks on the built HTML (ported unchanged from the malignant report). The generator emitting a file is not
evidence the page is correct."""
import math, re, sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
F = HERE / 'mars_fcrl2_tx_report.html'
h = F.read_text()
fail, warn = [], []


def chk(cond, msg):
    (fail if not cond else warn).append(msg) if not cond else None


# 1. balanced tags
for tag in ['svg', 'g', 'text', 'div', 'table', 'tbody', 'thead', 'tr', 'td', 'th',
            'details', 'summary', 'section', 'p', 'nav', 'style', 'script',
            'ul', 'li', 'h1', 'h2', 'body', 'html', 'head']:
    o = len(re.findall(rf'<{tag}[\s>]', h))
    c = len(re.findall(rf'</{tag}>', h))
    if o != c:
        fail.append(f'unbalanced <{tag}>: {o} open, {c} close')

# 2. every CSS variable referenced is defined
defined = set(re.findall(r'(--[a-z0-9-]+)\s*:', h))
used = set(re.findall(r'var\((--[a-z0-9-]+)\)', h))
missing = used - defined
if missing:
    fail.append(f'CSS variables used but never defined: {sorted(missing)}')
unused = defined - used
if unused:
    warn.append(f'defined but unused: {sorted(unused)}')

# 3. no literal escape sequences in the stylesheet
css = re.search(r'<style>(.*?)</style>', h, re.S)
if css and re.search(r'\\[nrt]', css.group(1)):
    fail.append('literal backslash escape inside <style> — the rule will not apply')

# 4. every SVG mark resolves to a fill or stroke — inline, or via a class the
#    stylesheet actually paints. An unpainted <rect> renders black.
_css = re.search(r'<style>(.*?)</style>', h, re.S)
_csstext = _css.group(1) if _css else ''
painted = set()
for sel, blk in re.findall(r'([^{}]+)\{([^{}]*)\}', _csstext):
    if not re.search(r'\b(fill|stroke)\s*:', blk):
        continue
    for part in sel.split(','):
        for cls in re.findall(r'\.([a-zA-Z][\w-]*)', part.strip()):
            painted.add(cls)
for tag in ['rect', 'circle', 'path', 'line', 'polyline']:
    for m in re.finditer(rf'<{tag}\b[^>]*>', h):
        s = m.group(0)
        if 'style=' in s or 'fill=' in s or 'stroke=' in s:
            continue
        cl = re.search(r'class="([^"]*)"', s)
        if cl and any(c in painted for c in cl.group(1).split()):
            continue
        fail.append(f'<{tag}> resolves to no fill/stroke: {s[:110]}')
        break

# 5. dark-mode: no colour token defined ONLY inside a media query
if css:
    c = css.group(1)
    root = re.search(r':root\s*\{([^}]*)\}', c)
    root_vars = set(re.findall(r'(--[a-z0-9-]+)\s*:', root.group(1))) if root else set()
    for blk in re.findall(r'@media[^{]*\{(.*?)\n\}', c, re.S):
        for v in set(re.findall(r'(--[a-z0-9-]+)\s*:', blk)):
            if v not in root_vars:
                fail.append(f'{v} defined only inside a media query')

# 6. body has an explicit background
if not re.search(r'body\s*\{[^}]*background', css.group(1) if css else ''):
    fail.append('body has no explicit background — it will borrow the host theme')

# 7. dark theme covers both routes
for pat in [r'prefers-color-scheme:\s*dark', r'\[data-theme="dark"\]']:
    if not re.search(pat, h):
        fail.append(f'missing dark-mode route: {pat}')

# 8. no unresolved placeholders / stray None / nan in visible text
vis = re.sub(r'<(script|style)[^>]*>.*?</\1>', '', h, flags=re.S)
# <code> spans hold verbatim .obs column names — one of which literally contains
# "None=4". They are quoted identifiers, not unresolved values, so drop them
# before scanning for placeholder leakage.
vis = re.sub(r'<code>.*?</code>', ' ', vis, flags=re.S)
vis = re.sub(r'<[^>]+>', ' ', vis)
for bad in ['None', 'nan', 'NaN', '{}', 'TODO', 'FIXME']:
    n = len(re.findall(rf'(?<![A-Za-z]){re.escape(bad)}(?![A-Za-z])', vis))
    if n:
        fail.append(f'"{bad}" appears {n}x in visible text')
# "undefined" is legitimate English in the 1q panel; only flag it where a value
# should be — a bare cell or a key: undefined pair.
for m in re.findall(r'>\s*undefined\s*<|:\s*undefined\b', h):
    fail.append(f'stray undefined value: {m!r}')

# 9. every card carries its own caption; every chart is backed by a table view
#    somewhere in its section. Compact cards laid out in a grid deliberately
#    share one combined table rather than repeating a two-row table each — the
#    "no value reachable only by tooltip" rule is satisfied at that scope.
cards = re.findall(r'<div class="card[ "].*?(?=<div class="card[ "]|<p class="eyebrow"|<footer)', h, re.S)
for i, s_ in enumerate(cards, 1):
    ttl = re.search(r'<h4>(.*?)</h4>', s_)
    ttl = ttl.group(1)[:44] if ttl else f'#{i}'
    if 'class="cap"' not in s_:
        fail.append(f'card {i} ({ttl}) has no caption')
    if '<b>Cohort:</b>' not in s_ and '<b>Unit:</b>' not in s_:
        fail.append(f'card {i} ({ttl}) caption states neither cohort nor unit')

sec_blocks = re.split(r'(?=<p class="eyebrow" id="s\d+">)', h)
for blk in sec_blocks:
    m = re.search(r'<p class="eyebrow" id="s\d+">(.*?)</p>', blk)
    if not m:
        continue
    if '<svg' in blk and '<table' not in blk:
        fail.append(f'section "{m.group(1)}" has charts but no table view anywhere')

# 10. TOC entries match sections
secs = re.findall(r'<p class="eyebrow" id="s\d+">', h)
toc = len(re.findall(r'<a href="#s\d+"', h))
if toc != len(secs):
    fail.append(f'TOC has {toc} entries but there are {len(secs)} sections')

# 11. anchors resolve
for a in set(re.findall(r'href="#(s\d+)"', h)):
    if f'id="{a}"' not in h:
        fail.append(f'TOC link #{a} has no target')

# 12. no external resource requests (must be self-contained)
for m in re.findall(r'(?:src|href)="(https?://[^"]+)"', h):
    fail.append(f'external resource: {m}')

# 13. numeric sanity — no absurd axis values leaking through
if re.search(r'>\s*-?\d{10,}\s*<', h):
    warn.append('a very large number appears as an axis label')

# 14. no NaN/inf leaking into SVG coordinates
for m in re.finditer(r'(?:cx|cy|x|y|x1|x2|y1|y2|width|height|points|d)="([^"]*)"', h):
    if re.search(r'nan|inf(?!inity-none)|None', m.group(1), re.I):
        fail.append(f'non-finite SVG coordinate: {m.group(0)[:90]}')
        break
if re.search(r'(?:width|height)="-', h):
    fail.append('negative width/height on an SVG mark')

# 15. marks must land inside their own viewBox. Catches a chart fed values on a
#     different scale than its axis (percentages into a log1p axis, say) — the
#     generator is silent about it and the marks simply vanish off-canvas.
for cd in re.split(r'(?=<div class="card[ "])', h):
    ttl = re.search(r'<h4>(.*?)</h4>', cd)
    if not ttl:
        continue
    for w, hh, bd in re.findall(r'<svg[^>]*viewBox="0 0 (\d+) (\d+)"(.*?)</svg>', cd, re.S):
        w, hh, off = int(w), int(hh), 0
        for c in re.finditer(r'cx="(-?[\d.]+)" cy="(-?[\d.]+)"', bd):
            x, y = float(c.group(1)), float(c.group(2))
            if not (-25 <= x <= w + 25 and -25 <= y <= hh + 25):
                off += 1
        for r_ in re.finditer(r'<rect[^>]*\sx="(-?[\d.]+)" y="(-?[\d.]+)" '
                              r'width="([\d.]+)" height="([\d.]+)"', bd):
            x, y, ww, hhh = map(float, r_.groups())
            if x < -25 or y < -25 or x + ww > w + 25 or y + hhh > hh + 35:
                off += 1
        if off:
            fail.append(f'{off} marks outside the {w}x{hh} viewBox in '
                        f'"{ttl.group(1)[:50]}" — check the axis scale')

# 16. text labels must not collide. Estimates each <text> run's box from its
#     class font-size and anchor, then looks for horizontal overlap between
#     labels sharing a baseline (and vertical overlap between stacked rows).
FS = {'tick': 10.5, 'cat': 12, 'catn': 10, 'axlab': 11.5, 'glab': 13,
      'rlab': 12.5, 'val': 11, 'endlab': 11.5, 'pv': 10, 'thrl': 10.5,
      'cellv': 11}
CHARW = 0.56          # mean advance width / font-size for this sans stack


def _fs(cls):
    if 'pv' in cls and 'sig' in cls:
        return 13.0
    for c in cls.split():
        if c in FS:
            return FS[c]
    return 11.0


def _extent(m):
    """(start_x, start_y, angle_rad, width, font_size, text, class) or None.

    Handles rotate(a cx cy): the label's box is not axis-aligned, so the
    collision test below works in the label's own frame instead of assuming
    every label sits on a horizontal baseline.
    """
    tag = m.group(0)
    cls = re.search(r'class="([^"]*)"', tag)
    cls = cls.group(1) if cls else ''
    x = re.search(r'\sx="(-?[\d.]+)"', tag)
    y = re.search(r'\sy="(-?[\d.]+)"', tag)
    if not x or not y:
        return None
    txt = re.sub(r'<[^>]+>', '', m.group(1))
    txt = re.sub(r'&[a-z]+;|&#\d+;', 'x', txt).strip()
    if not txt:
        return None
    fs = _fs(cls)
    w = len(txt) * fs * CHARW
    anc = re.search(r'text-anchor="(\w+)"', tag)
    anc = anc.group(1) if anc else 'start'
    xv, yv = float(x.group(1)), float(y.group(1))
    rot = re.search(r'rotate\((-?[\d.]+)', tag)
    ang = math.radians(float(rot.group(1))) if rot else 0.0
    # offset of the text start from the anchor point, along the text direction
    off = -w if anc == 'end' else (-w / 2 if anc == 'middle' else 0.0)
    sx_ = xv + off * math.cos(ang)
    sy_ = yv + off * math.sin(ang)
    return (sx_, sy_, ang, w, fs, txt, cls)


def _collide(a, b):
    """True if two label boxes overlap. Labels at different angles are not
    compared - in this report that never happens within one chart."""
    if abs(a[2] - b[2]) > 1e-6:
        return False
    ang = a[2]
    dx, dy = a[0] - b[0], a[1] - b[1]
    # perpendicular separation between the two parallel baselines
    perp = abs(-dx * math.sin(ang) + dy * math.cos(ang))
    if perp > max(a[4], b[4]) * 0.85:
        return False
    # along-baseline extents
    pa = dx * math.cos(ang) + dy * math.sin(ang)
    a0, a1 = 0.0, a[3]
    b0, b1 = -pa, -pa + b[3]
    return a0 < b1 - 1.0 and b0 < a1 - 1.0


for cd in re.split(r'(?=<div class="card[ "])', h):
    ttl = re.search(r'<h4>(.*?)</h4>', cd)
    if not ttl:
        continue
    for svgtag, w_, hh_, bd in re.findall(
            r'<svg([^>]*)viewBox="0 0 (\d+) (\d+)"(.*?)</svg>', cd, re.S):
        # .ch.hm overrides .cat/.rlab to 14px. Without accounting for it the
        # estimated box is ~15% too narrow and a real collision could slip past.
        svgcls = re.search(r'class="([^"]*)"', svgtag)
        hm = 'hm' in (svgcls.group(1).split() if svgcls else [])
        boxes = []
        for m in re.finditer(r'(?s)<text\b[^>]*>(.*?)</text>', bd):
            e = _extent(m)
            if not e:
                continue
            if hm and ({'cat', 'rlab'} & set(e[6].split())):
                e = (e[0], e[1], e[2], e[3] * 14.0 / e[4], 14.0, e[5], e[6])
            boxes.append(e)
        boxes = [b for b in boxes if 'axlab' not in b[6]]
        hits = []
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                if _collide(boxes[i], boxes[j]):
                    hits.append(f'{boxes[i][5]!r}/{boxes[j][5]!r}')
        if hits:
            fail.append(f'{len(hits)} overlapping label pair(s) in '
                        f'"{ttl.group(1)[:46]}": {"; ".join(hits[:4])}')

print(f'{F.name}: {len(h):,} bytes, {len(secs)} sections, {len(cards)} cards')
print(f'  SVG figures : {len(re.findall(r"<svg", h))}')
print(f'  tables      : {len(re.findall(r"<table", h))}')
print(f'  tooltips    : {len(re.findall(r"data-tip=", h))}')
if warn:
    print('\nWARN')
    for w in warn:
        print('  ·', w)
if fail:
    print('\nFAIL')
    for f_ in fail:
        print('  ✗', f_)
    sys.exit(1)
print('\nAll structural checks passed.')
