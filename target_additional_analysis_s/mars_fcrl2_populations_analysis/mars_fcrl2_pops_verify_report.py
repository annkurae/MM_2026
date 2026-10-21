# -*- coding: utf-8 -*-
"""Structural checks on the built cross-population report. Exits 1 on failure.

The generator emitting a file is not evidence the page is correct. These checks
are the same family as the malignant report's, minus the ones specific to charts
that report does not share, plus three for the heatmap this one adds.

Run after every build.
"""
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
HTML = (HERE / 'mars_fcrl2_pops_report.html').read_text()
CSS = (HERE / 'mars_fcrl2_pops_style.css').read_text()

fails, checks = [], []


def check(name, ok, detail=''):
    checks.append((name, ok, detail))
    if not ok:
        fails.append(f'{name}: {detail}')


# 1 tag balance
for tag in ['svg', 'g', 'text', 'div', 'table', 'tr', 'td', 'details', 'rect']:
    o = len(re.findall(rf'<{tag}[\s>]', HTML))
    c = len(re.findall(rf'</{tag}>', HTML))
    if tag == 'rect':          # rects self-close
        o = len(re.findall(rf'<{tag}[\s>]', HTML))
        c = o
    check(f'01 balanced <{tag}>', o == c, f'{o} open, {c} close')

# 2 every CSS variable referenced is defined
used = set(re.findall(r'var\((--[a-z0-9-]+)\)', HTML))
defined = set(re.findall(r'(--[a-z0-9-]+)\s*:', CSS))
check('02 css vars resolve', used <= defined, f'undefined: {sorted(used - defined)}')

# 3 no literal escape sequences in the inlined stylesheet
check('03 no literal \\n in css', '\\n' not in CSS, 'stray backslash-n in CSS')

# 4 every painted mark has a fill or stroke, inline or via a painted class
painted_classes = set()
for m in re.finditer(r'\.([a-z0-9]+)\s*\{([^}]*)\}', CSS):
    if 'fill:' in m.group(2) or 'stroke:' in m.group(2):
        painted_classes.add(m.group(1))
unpainted = 0
for m in re.finditer(r'<(rect|circle|line|path)\b([^>]*)>', HTML):
    a = m.group(2)
    if 'style=' in a and ('fill:' in a or 'stroke:' in a):
        continue
    if 'fill="' in a or 'stroke="' in a:
        continue
    cls = re.search(r'class="([^"]*)"', a)
    if cls and any(c in painted_classes for c in cls.group(1).split()):
        continue
    unpainted += 1
check('04 all marks painted', unpainted == 0, f'{unpainted} unpainted marks')

# 5 both dark-mode routes present
check('05 dark via media query', 'prefers-color-scheme:dark' in CSS)
check('06 dark via attribute', '[data-theme="dark"]' in CSS)

# 7 body has an explicit background token
check('07 body background', re.search(r'body\{[^}]*background:var\(', CSS) is not None)

# 8 every card has a caption
ncards = HTML.count('<div class="card')
ncaps = HTML.count('<p class="cap">')
check('08 caption per card', ncaps >= ncards, f'{ncards} cards, {ncaps} captions')

# 9 every anchor in the TOC resolves
anchors = set(re.findall(r'href="#([^"]+)"', HTML))
ids = set(re.findall(r'id="([^"]+)"', HTML))
check('09 anchors resolve', anchors <= ids, f'dangling: {sorted(anchors - ids)}')

# 10 self-contained: no external requests
ext = re.findall(r'(?:src|href)="(https?:)?//[^"]+"', HTML)
check('10 self-contained', not ext, f'external refs: {ext[:3]}')

# 11 no non-finite coordinates
bad = re.findall(r'(?:cx|cy|x|y|x1|y1|x2|y2|width|height)="(nan|inf|-inf|None)"',
                 HTML, re.I)
check('11 no non-finite coords', not bad, f'{len(bad)} bad coords')

# 12 no negative rect dimensions
neg = re.findall(r'(?:width|height)="(-[\d.]+)"', HTML)
check('12 no negative dims', not neg, f'{len(neg)} negative dims')

# 13 marks lie inside their own viewBox
oob = 0
for sv in re.findall(r'<svg viewBox="0 0 ([\d.]+) ([\d.]+)".*?</svg>', HTML, re.S):
    pass
for sv in re.finditer(r'<svg viewBox="0 0 ([\d.]+) ([\d.]+)"(.*?)</svg>', HTML, re.S):
    W, H, inner = float(sv.group(1)), float(sv.group(2)), sv.group(3)
    for c in re.finditer(r'<circle[^>]*cx="([-\d.]+)"[^>]*cy="([-\d.]+)"', inner):
        x, y = float(c.group(1)), float(c.group(2))
        if not (-8 <= x <= W + 8 and -8 <= y <= H + 8):
            oob += 1
check('13 marks inside viewBox', oob == 0, f'{oob} marks outside canvas')

# 14 no unrendered f-string or None leaking into prose
leak = re.findall(r'>\s*None\s*<', HTML) + re.findall(r'\{[a-z_]+\[', HTML)
check('14 no template leakage', not leak, f'{len(leak)} leaks: {leak[:3]}')

# 15 heatmap cells: every rect inside a heatmap carries a fill
hm_bad = 0
for sv in re.finditer(r'<svg[^>]*aria-label="[^"]*by gene and population"(.*?)</svg>',
                      HTML, re.S):
    for r in re.finditer(r'<rect([^>]*)>', sv.group(1)):
        if 'style="fill:' not in r.group(1):
            hm_bad += 1
check('15 heatmap cells filled', hm_bad == 0, f'{hm_bad} unfilled heatmap cells')

# 16 every section has a lead paragraph (this is the interpretation edition)
nsec = len(re.findall(r'<p class="eyebrow"', HTML))
nlead = len(re.findall(r'<p class="lead">', HTML))
check('16 lead per section', nlead >= nsec, f'{nsec} sections, {nlead} leads')

# 17 the units are named on the page and TPM is not used
check('17 units declared', 'TMM-CPM' in HTML and 'CPM' in HTML)
check('18 TPM not used as a unit',
      'TPM layer' in HTML and not re.search(r'Unit:</b> TPM', HTML))

# 19 every table has a header row
tabs = re.findall(r'<table[^>]*>(.*?)</table>', HTML, re.S)
noheader = sum(1 for t in tabs if '<thead>' not in t)
check('19 tables have headers', noheader == 0, f'{noheader} headerless tables')

# 20 tier B never presented as a corrected result
check('20 tier B labelled descriptive', 'descriptive only' in HTML)


# 21 label collisions. Estimates each <text> run's box from its class font-size
#    and anchor, then looks for horizontal overlap between labels sharing a
#    baseline. Ported from the malignant report's check 16, which caught two
#    real bugs there. Rotated labels (heatmap column headers, axis titles) are
#    excluded -- their boxes are not axis-aligned, so check 22 handles them.
FS = {'tick': 10.5, 'cat': 12, 'catn': 10, 'axlab': 11.5, 'glab': 13,
      'rlab': 12.5, 'val': 11, 'endlab': 11.5, 'pv': 10, 'thrl': 10.5,
      'cellv': 11}
CHARW = 0.56


def _fs(cls):
    if 'pv' in cls and 'sig' in cls:
        return 13.0
    for c in cls.split():
        if c in FS:
            return FS[c]
    return 11.0


def _extent(tag, inner):
    if 'transform=' in tag:
        return None
    cm = re.search(r'class="([^"]*)"', tag)
    cls = cm.group(1) if cm else ''
    if 'axlab' in cls:
        return None
    x = re.search(r'\sx="(-?[\d.]+)"', tag)
    y = re.search(r'\sy="(-?[\d.]+)"', tag)
    if not x or not y:
        return None
    txt = re.sub(r'<[^>]+>', '', inner)
    txt = re.sub(r'&[a-z]+;|&#\d+;', 'x', txt).strip()
    if not txt:
        return None
    fs = _fs(cls)
    w = len(txt) * fs * CHARW
    am = re.search(r'text-anchor="(\w+)"', tag)
    anc = am.group(1) if am else 'start'
    xv = float(x.group(1))
    x0 = xv - w if anc == 'end' else (xv - w / 2 if anc == 'middle' else xv)
    return (x0, x0 + w, float(y.group(1)), fs, txt)


collisions = []
for cd in re.split(r'(?=<div class="card[ "])', HTML):
    ttl = re.search(r'<h4>(.*?)</h4>', cd)
    if not ttl:
        continue
    for _w, _h, bd in re.findall(
            r'<svg[^>]*viewBox="0 0 ([\d.]+) ([\d.]+)"(.*?)</svg>', cd, re.S):
        boxes = []
        for m in re.finditer(r'<text\b([^>]*)>(.*?)</text>', bd, re.S):
            e = _extent(m.group(1), m.group(2))
            if e:
                boxes.append(e)
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                a, b = boxes[i], boxes[j]
                if abs(a[2] - b[2]) > max(a[3], b[3]) * 0.85:
                    continue
                if a[0] < b[1] - 1.0 and b[0] < a[1] - 1.0:
                    collisions.append(f'{ttl.group(1)[:38]}: {a[4]!r}/{b[4]!r}')
check('21 no label collisions', not collisions,
      f'{len(collisions)}: ' + '; '.join(collisions[:4]))

# 22 rotated heatmap column headers must fit the headroom above the grid
hm_over = []
for m in re.finditer(
        r'<text class="cat" x="[\d.]+" y="([\d.]+)" transform="rotate\(-42[^"]*" '
        r'text-anchor="start">(.*?)</text>', HTML, re.S):
    top = float(m.group(1))
    label = re.sub(r'<[^>]+>', '', m.group(2))
    rise = len(label) * 12 * CHARW * 0.669
    if top - rise < 0:
        hm_over.append(f'{label!r} rises {rise:.0f}px from y={top:.0f}')
check('22 heatmap headers fit', not hm_over,
      f'{len(hm_over)}: ' + '; '.join(hm_over[:3]))


w = max(len(n) for n, _, _ in checks)
for n, ok, d in checks:
    print(f'{"PASS" if ok else "FAIL"}  {n:<{w}}  {"" if ok else d}')
print(f'\n{len(checks) - len(fails)}/{len(checks)} passed')
sys.exit(1 if fails else 0)
