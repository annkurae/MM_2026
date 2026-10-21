# -*- coding: utf-8 -*-
import json, math, html
import numpy as _np
from scipy import stats as _st
import os
from pathlib import Path
HERE=Path(__file__).resolve().parent
S=str(HERE)+os.sep
R=json.load(open(S+'mmrf_fcrl2_results_tmm.json')); P=R
Q1=json.load(open(S+'mmrf_fcrl2_1q_results_tmm.json'))
X=json.load(open(S+'mmrf_fcrl2_extra_results_tmm.json'))

def esc(x): return html.escape(str(x))
def fm(x,d=1):
    if x is None: return '—'
    return f'{x:,.{d}f}'
def pv(p):
    if p is None: return '—'
    if p<1e-15: return '< 1e-15'
    if p<0.001: return f'{p:.1e}'.replace('e-0','e-')
    return f'{p:.3f}'

L10=lambda v: math.log10(v+0.1)

# ---------- svg primitives ----------
def ax_log(x0,x1,lo,hi):
    return lambda v: x0+(v-lo)/(hi-lo)*(x1-x0)
import math as _m
TICKS=[(_m.log10(v+0.1),lab) for v,lab in [(0,'0'),(1,'1'),(10,'10'),(100,'100'),(1000,'1,000')]]  # TPM benchmark only
LTICKS=[(v,str(v)) for v in [0,2,4,6,8]]          # log1p(CPM) axis: plain numbers
L1='log1p(TMM-CPM)'
LLO,LHI=-0.35,8.6

def tip(s): return f'data-tip="{esc(s)}"'

def wrap_label(text, maxw, fontpx=12, maxlines=4):
    """Greedy word-wrap so a category label fits the width of its band.
    Splits on the mid-dot separator first, then on spaces; a token that cannot
    fit alone is left long rather than broken mid-word."""
    cw=fontpx*0.52                      # mean glyph width for this sans face
    if '·' in text:
        return [p.strip() for p in text.split('·')][:maxlines]
    words=[]
    for w in text.split(' '):
        if not w: continue
        # a single token wider than the band can still break at a slash
        if len(w)*cw>maxw and '/' in w:
            parts=w.split('/')
            words+= [p+'/' for p in parts[:-1]]+[parts[-1]]
        else:
            words.append(w)
    lines,cur=[],''
    for w in words:
        cand=(cur+' '+w).strip() if cur else w
        if len(cand)*cw<=maxw or not cur: cur=cand
        else: lines.append(cur); cur=w
    if cur: lines.append(cur)
    if len(lines)>maxlines:
        lines=lines[:maxlines-1]+[' '.join(lines[maxlines-1:])]
    return lines

def spines(x0,x1,y0,y1):
    """Left and bottom axis lines, drawn last so they sit over the marks."""
    return (f'<line class="spine" x1="{x0:.1f}" y1="{y0:.1f}" x2="{x0:.1f}" y2="{y1:.1f}"/>'
            f'<line class="spine" x1="{x0:.1f}" y1="{y1:.1f}" x2="{x1:.1f}" y2="{y1:.1f}"/>')

def stars(p):
    """Conventional significance notation: ns / * / ** / *** / ****."""
    if p<=1e-4: return '****'
    if p<=1e-3: return '***'
    if p<=1e-2: return '**'
    if p<=0.05: return '*'
    return 'ns'

# ============ C1: distribution box/whisker on log1p(TPM), linear axis ============
def c1(key='landscape', ptkey='landscape_points', highlight='FCRL2', H=420):
    rows=sorted(R[key],key=lambda d:-d['median'])
    W=620; x0,x1=112,W-52; lo,hi=-0.3,LHI
    sx=ax_log(x0,x1,lo,hi)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Expression distribution">']
    for tv,tl in LTICKS:
        X=sx(tv); s.append(f'<line class="grid" x1="{X:.1f}" y1="30" x2="{X:.1f}" y2="{H-38}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H-20}" text-anchor="middle">{tl}</text>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">log1p(TPM)</text>')
    band=(H-38-40)/len(rows)
    for i,d in enumerate(rows):
        y=40+band*i+band/2
        hl = d['gene'] in (highlight if isinstance(highlight,(list,tuple,set)) else {highlight})
        cls='hi' if hl else 'lo'
        a,b=sx(_m.log1p(d['q05'])),sx(_m.log1p(d['q95']))
        q1,q3=sx(_m.log1p(d['q25'])),sx(_m.log1p(d['q75']))
        md=sx(_m.log1p(d['median']))
        _n=f" · n={d['n']:,}" if 'n' in d else ''
        t=(f"{d['gene']}{_n}: median {d['median']:,.1f} TPM (log1p {_m.log1p(d['median']):.2f})"
           f" · IQR {d['q25']:,.1f}–{d['q75']:,.1f} · 5–95% {d['q05']:,.1f}–{d['q95']:,.1f}"
           f" · {d['pct_gt50']:.0f}% above 50 TPM")
        s.append(f'<g {tip(t)} class="hit">')
        s.append(f'<rect x="{x0-84}" y="{y-band/2}" width="{x1-x0+84}" height="{band}" fill="transparent"/>')
        # every patient as a jittered dot, behind the summary
        pts=R.get(ptkey,{}).get(d['gene'],[])
        if pts:
            seed=i*7919+13; spread=min(band*0.62,26)
            for v in pts:
                seed=(seed*1103515245+12345)%2147483648
                jit=(seed/2147483648-0.5)*spread
                s.append(f'<circle class="spt{" hi" if hl else ""}" cx="{sx(v):.1f}" cy="{y+jit:.1f}" r="1.6"/>')
        s.append(f'<line class="whisk {cls}" x1="{a:.1f}" y1="{y:.1f}" x2="{b:.1f}" y2="{y:.1f}"/>')
        s.append(f'<rect class="box {cls}" x="{q1:.1f}" y="{y-9:.1f}" width="{max(q3-q1,2):.1f}" height="18" rx="4"/>')
        s.append(f'<line class="med" x1="{md:.1f}" y1="{y-9:.1f}" x2="{md:.1f}" y2="{y+9:.1f}"/>')
        s.append(f'<text class="glab{" b" if hl else ""}" x="{x0-12}" y="{y+4:.1f}" text-anchor="end">{d["gene"]}</text>')
        s.append(f'<text class="val" x="{b+8:.1f}" y="{y+4:.1f}">{_m.log1p(d["median"]):.1f}</text>')
        s.append('</g>')
    s.append(spines(x0,x1,30,H-38))
    s.append('</svg>')
    return ''.join(s)

SER =['var(--s1)','var(--s2)','var(--s3)','var(--s4)','var(--s5)','var(--s6)']
SER8=SER+['var(--s7)','var(--s8)']

# ============ C2: threshold sweep, cut-offs evenly spaced (no log axis) ============
def c2(key='threshold_sweep', pal=None, H=420):
    W=620; x0,x1,y0,y1=58,W-104,30,H-56
    cuts=R[key]['cuts']; data=R[key]['data']; pal=pal or SER
    n=len(cuts); sx=lambda i: x0+(i/(n-1))*(x1-x0)
    sy=lambda v: y1-(v/100)*(y1-y0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Share of patients above expression thresholds">']
    for g in range(0,101,25):
        Y=sy(g); s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0-8}" y="{Y+4:.1f}" text-anchor="end">{g}%</text>')
    for i,c in enumerate(cuts):
        s.append(f'<text class="tick" x="{sx(i):.1f}" y="{y1+18:.1f}" text-anchor="middle">{c}</text>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-6}" text-anchor="middle">Expression cut-off (TPM)</text>')
    _ends=[]
    for j,(g,vals) in enumerate(data.items()):
        col=pal[j%len(pal)]
        pts=' '.join(f'{sx(i):.1f},{sy(v):.1f}' for i,v in enumerate(vals))
        s.append(f'<polyline class="ln" points="{pts}" style="stroke:{col}"/>')
        for i,(c,v) in enumerate(zip(cuts,vals)):
            s.append(f'<circle class="dot hit" cx="{sx(i):.1f}" cy="{sy(v):.1f}" r="4.5" style="fill:{col}" {tip(f"{g}: {v:.1f}% of patients above {c} TPM")}/>')
        _ends.append((sy(vals[-1]), g))
    # series can converge at the right edge; push labels apart so none overlap
    _ends.sort()
    _min=12.0
    for _i in range(1,len(_ends)):
        if _ends[_i][0]-_ends[_i-1][0] < _min:
            _ends[_i]=(_ends[_i-1][0]+_min, _ends[_i][1])
    for _y,_g in _ends:
        s.append(f'<text class="endlab" x="{x1+10}" y="{_y+4:.1f}">{_g}</text>')
    s.append(spines(x0,x1,y0,y1))
    s.append('</svg>')
    return ''.join(s)

def legend(items):
    return '<div class="lg">'+''.join(f'<span class="lgi"><i style="background:{c}"></i>{esc(n)}</span>' for n,c in items)+'</div>'

# ============ C3: FCRL2 by group — box + strip, vertical ============
def boxstrip(points, order, labels=None, title_unit='TMM-CPM', W=470, H=360, highlight=None,
             brackets=True):
    ks_all=[k for k in order if k in points and len(points[k])>0]
    # two staggered rows of brackets once the groups get tight, so labels never collide
    rows_needed = 2 if len(ks_all)>6 else 1
    band = (26 + rows_needed*17) if (brackets and len(ks_all)>1) else 26
    H = H + (band-26)
    _bw=(W-24-64)/max(len(order),1)
    _depth=max((len(wrap_label((labels or {}).get(k,k), _bw*0.96, 12)) for k in ks_all), default=1)
    _extra=(_depth-1)*13
    H = H + _extra
    x0,x1,y0,y1=64,W-24,band,H-58-_extra
    lo,hi=LLO,LHI
    sy=lambda v: y1-(v-lo)/(hi-lo)*(y1-y0)
    n=len(order); band_w=(x1-x0)/n
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for tv,tl in LTICKS:
        Y=sy(tv); s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick bs" x="{x0-8}" y="{Y+4:.1f}" text-anchor="end">{tl}</text>')
    s.append(f'<text class="axlab bs" x="14" y="{(y0+y1)/2:.0f}" transform="rotate(-90 14 {(y0+y1)/2:.0f})" text-anchor="middle">FCRL2, log1p({title_unit})</text>')
    import statistics as st
    for i,k in enumerate(order):
        v=sorted(points[k]); cx=x0+band_w*i+band_w/2
        if not v: continue
        q1=v[int(.25*(len(v)-1))]; q3=v[int(.75*(len(v)-1))]; md=st.median(v)
        p5=v[int(.05*(len(v)-1))]; p95=v[int(.95*(len(v)-1))]
        hl = (highlight and k in highlight)
        col='var(--s1)' if not hl else 'var(--s2)'
        # strip
        seed=i*7919
        for j,x in enumerate(v):
            seed=(seed*1103515245+12345)%2147483648
            jit=(seed/2147483648-0.5)*min(band_w*0.60,26)
            s.append(f'<circle class="pt" cx="{cx+jit:.1f}" cy="{sy(x):.1f}" r="2" style="fill:{col}"/>')
        bw=min(band_w*0.66,44)
        s.append(f'<line class="whisk hi" x1="{cx:.1f}" y1="{sy(p95):.1f}" x2="{cx:.1f}" y2="{sy(p5):.1f}" style="stroke:{col}"/>')
        s.append(f'<rect class="boxo" x="{cx-bw/2:.1f}" y="{sy(q3):.1f}" width="{bw:.1f}" height="{max(sy(q1)-sy(q3),3):.1f}" rx="4" style="stroke:{col}"/>')
        s.append(f'<line class="med2" x1="{cx-bw/2:.1f}" y1="{sy(md):.1f}" x2="{cx+bw/2:.1f}" y2="{sy(md):.1f}" style="stroke:{col}"/>')
        labels=labels or {}
        t=f"{labels.get(k,k)}: n={len(v)} · median {_m.expm1(md):.1f} CPM · IQR {_m.expm1(q1):.1f}–{_m.expm1(q3):.1f} · log1p median {md:.2f}"
        s.append(f'<rect class="hit" x="{x0+band_w*i:.1f}" y="{y0}" width="{band_w:.1f}" height="{y1-y0:.1f}" fill="transparent" {tip(t)}/>')
        lab=(labels or {}).get(k,k)
        parts=wrap_label(lab, band_w*0.96, 12)
        for li,part in enumerate(parts):
            s.append(f'<text class="cat" x="{cx:.1f}" y="{y1+18+li*13:.1f}" text-anchor="middle">{esc(part)}</text>')
        s.append(f'<text class="catn" x="{cx:.1f}" y="{y1+32+(len(parts)-1)*13:.1f}" text-anchor="middle">n={len(v)}</text>')
    # ---- neighbour-only significance brackets across the top ----
    if brackets and len(ks_all)>1:
        idx={k:i for i,k in enumerate(order) if k in points}
        for j in range(len(ks_all)-1):
            a,b=ks_all[j],ks_all[j+1]
            try: _,p=_st.mannwhitneyu(points[a],points[b],alternative='two-sided')
            except ValueError: continue
            ca=x0+band_w*idx[a]+band_w/2; cb=x0+band_w*idx[b]+band_w/2
            yb=12+(j%rows_needed)*17
            s.append(f'<line class="brk" x1="{ca:.1f}" y1="{yb+5:.1f}" x2="{ca:.1f}" y2="{yb+9:.1f}"/>')
            s.append(f'<line class="brk" x1="{cb:.1f}" y1="{yb+5:.1f}" x2="{cb:.1f}" y2="{yb+9:.1f}"/>')
            s.append(f'<line class="brk" x1="{ca:.1f}" y1="{yb+5:.1f}" x2="{cb:.1f}" y2="{yb+5:.1f}"/>')
            st=stars(float(p))
            cls='pv sig' if st!='ns' else 'pv'
            dy = 2 if st=='ns' else 0        # asterisks sit high in the em-box; nudge 'ns' down
            s.append(f'<text class="{cls}" x="{(ca+cb)/2:.1f}" y="{yb+1+dy:.1f}" text-anchor="middle" '
                     f'{tip(f"{a} vs {b}: Wilcoxon rank-sum p = {p:.3g} {st} (unadjusted, neighbouring groups only)")}>{st}</text>')
    s.append(spines(x0,x1,y0,y1))
    s.append('</svg>')
    return ''.join(s)

# ============ C5: driver chart -log10 q ============
# Bars are sorted by q, so any two domains can be vertically adjacent -> all-pairs pairlist.
# Slots 1-3 are the documented all-pairs-safe set; slot 4 (yellow) beside slot 2 (orange)
# fails the normal-vision floor in both modes, so treatment shares the clinical hue.
DOM={'molecular':'var(--s1)','genomic':'var(--s2)','clinical':'var(--s3)','treatment':'var(--s3)'}
def c5():
    ts=sorted([t for t in R['group_tests']],key=lambda t:t['q'])
    W=660; H=48+len(ts)*22+40; x0,x1=228,W-62; y0=34
    mx=max(-math.log10(max(t['q'],1e-40)) for t in ts)
    sx=lambda v: x0+v/mx*(x1-x0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for g in range(0,int(mx)+1,5):
        X=sx(g); s.append(f'<line class="grid" x1="{X:.1f}" y1="{y0-8}" x2="{X:.1f}" y2="{H-34}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H-18}" text-anchor="middle">{g}</text>')
    Xs=sx(-math.log10(0.05))
    s.append(f'<line class="thr" x1="{Xs:.1f}" y1="{y0-8}" x2="{Xs:.1f}" y2="{H-34}"/>')
    s.append(f'<text class="thrl" x="{Xs+5:.1f}" y="{y0-12}">FDR 0.05</text>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">−log₁₀ FDR q-value</text>')
    for i,t in enumerate(ts):
        y=y0+i*22
        v=-math.log10(max(t['q'],1e-40)); w=max(sx(v)-x0,1.5)
        lv=t['levels']; rng=f"{min(l['median_tpm'] for l in lv):.0f}–{max(l['median_tpm'] for l in lv):.0f} CPM"
        tt=f"{t['name']} — {t['test']}, n={t['n']}, q={t['q']:.2g}; group medians {rng}"
        s.append(f'<g {tip(tt)} class="hit"><rect x="0" y="{y-2}" width="{W}" height="18" fill="transparent"/>')
        s.append(f'<rect class="barr" x="{x0}" y="{y}" width="{w:.1f}" height="13" rx="4" style="fill:{DOM[t[chr(34)+chr(34)] if False else t[chr(115)+chr(111)+chr(117)+chr(114)+chr(99)+chr(101)]]}"/>')
        s.append(f'<text class="rlab" x="{x0-10}" y="{y+11}" text-anchor="end">{esc(t["name"])}</text>')
        s.append(f'<text class="val" x="{x0+w+7:.1f}" y="{y+11}">{("%.0f"%v) if v>=1 else "%.1f"%v}</text></g>')
    s.append('</svg>')
    return ''.join(s)

# ============ C6: scatter FCRL2 vs GPRC5D by HRD ============
def scat(key,ylab,xlab,note=''):
    # Both axes are the SAME quantity (TMM-CPM) on the SAME log1p scale over the SAME range,
    # and the plot area is square, so one log unit spans identical pixels on x and y.
    W,H=430,430; x0,y0=56,18; SIDE=W-x0-16
    x1=x0+SIDE; y1=y0+SIDE
    lo,hi=LLO,LHI
    sx=ax_log(x0,x1,lo,hi); sy=lambda v: y1-(v-lo)/(hi-lo)*(y1-y0)
    cols={'HP':'var(--s2)','non-HP':'var(--s1)','NA':'var(--axis)'}
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for tv,tl in LTICKS:
        s.append(f'<line class="grid" x1="{sx(tv):.1f}" y1="{y0}" x2="{sx(tv):.1f}" y2="{y1}"/>')
        s.append(f'<text class="tick" x="{sx(tv):.1f}" y="{y1+18:.1f}" text-anchor="middle">{tl}</text>')
        s.append(f'<line class="grid" x1="{x0}" y1="{sy(tv):.1f}" x2="{x1}" y2="{sy(tv):.1f}"/>')
        s.append(f'<text class="tick" x="{x0-8}" y="{sy(tv)+4:.1f}" text-anchor="end">{tl}</text>')
    for a,b,c in P[key]:
        if c=='NA': s.append(f'<circle class="pt2" cx="{sx(a):.1f}" cy="{sy(b):.1f}" r="2.6" style="fill:{cols[c]}" opacity="0.5"/>')
    for a,b,c in P[key]:
        if c!='NA': s.append(f'<circle class="pt2 hit" cx="{sx(a):.1f}" cy="{sy(b):.1f}" r="3.4" style="fill:{cols[c]}" {tip(f"{c} · FCRL2 {_m.expm1(a):.1f} CPM · {xlab} {_m.expm1(b):.1f} CPM")}/>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{y1+40:.0f}" text-anchor="middle">FCRL2, log1p(TMM-CPM)</text>')
    s.append(spines(x0,x1,y0,y1))
    s.append(f'<text class="axlab" x="14" y="{(y0+y1)/2:.0f}" transform="rotate(-90 14 {(y0+y1)/2:.0f})" text-anchor="middle">{ylab}</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ C7: subtype x target heatmap ============
SEQ=['var(--q1)','var(--q2)','var(--q3)','var(--q4)','var(--q5)','var(--q6)','var(--q7)']
def c7():
    m=R['multi_target']['UAMS/Zhan subtype']; order=m['order']; data=m['data']
    genes=[d['gene'] for d in R['landscape']]
    W,H=680,60+len(genes)*56+40; x0=104; cw=(W-x0-20)/len(order)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for j,k in enumerate(order):
        s.append(f'<text class="cat" x="{x0+cw*j+cw/2:.1f}" y="36" text-anchor="middle">{esc(k)}</text>')
    for i,g in enumerate(genes):
        vals=[data[g][k] for k in order]; mx=max(vals)
        y=48+i*46
        s.append(f'<text class="rlab" x="{x0-12}" y="{y+27}" text-anchor="end">{esc(g)}</text>')
        for j,k in enumerate(order):
            v=data[g][k]; frac=v/mx
            ci=min(int(frac*7),6); col=SEQ[ci]
            ink='hi2' if ci>=4 else 'lo'
            s.append(f'<rect class="cell hit" x="{x0+cw*j+1:.1f}" y="{y+1}" width="{cw-2:.1f}" height="40" rx="3" style="fill:{col}" {tip(f"{g} in {k}: median {v:,.0f} CPM ({frac*100:.0f}% of this target’s highest subtype)")}/>')
            s.append(f'<text class="cellv {ink}" x="{x0+cw*j+cw/2:.1f}" y="{y+26}" text-anchor="middle">{v:,.0f}</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ C8: KM curves ============
ORD=['var(--o1)','var(--o2)','var(--o3)']
def km(ep):
    d=R['survival'][ep]; W,H=560,340; x0,x1,y0,y1=58,W-26,24,H-56
    tmax=max(max(c['t']) for c in d['curves']); tmax=min(tmax,96)
    sx=lambda v: x0+min(v,tmax)/tmax*(x1-x0); sy=lambda v: y1-v*(y1-y0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for g in range(0,101,25):
        Y=sy(g/100); s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0-8}" y="{Y+4:.1f}" text-anchor="end">{g}%</text>')
    for t in range(0,int(tmax)+1,12):
        s.append(f'<text class="tick" x="{sx(t):.1f}" y="{y1+18:.1f}" text-anchor="middle">{t}</text>')
    for i,c in enumerate(d['curves']):
        pts=[]; prev=1.0
        for t,v in zip(c['t'],c['s']):
            if t>tmax: break
            pts.append(f'{sx(t):.1f},{sy(prev):.1f}'); pts.append(f'{sx(t):.1f},{sy(v):.1f}'); prev=v
        s.append(f'<polyline class="ln" points="{" ".join(pts)}" style="stroke:{ORD[i]}"/>')
        pass
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-6}" text-anchor="middle">Months from study enrolment</text>')
    s.append(spines(x0,x1,y0,y1))
    s.append(f'<text class="axlab" x="14" y="{(y0+y1)/2:.0f}" transform="rotate(-90 14 {(y0+y1)/2:.0f})" text-anchor="middle">Proportion event-free</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ C10: marker correlation ============
def c10():
    items=[d for d in R['fcrl2_marker_corr'] if d['gene']!='MS4A1'][:0]
    seen=set(); rows=[]
    for d in R['fcrl2_marker_corr']:
        if d['gene'] in seen: continue
        seen.add(d['gene']); rows.append(d)
    rows=rows[:12]
    W=520; H=30+len(rows)*26+34; x0,x1=126,W-22; cx=(x0+x1)/2
    mx=max(abs(d['rho']) for d in rows)*1.15
    sx=lambda v: cx+v/mx*(x1-x0)/2
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for g in [-0.4,-0.2,0,0.2,0.4]:
        if abs(g)>mx: continue
        s.append(f'<line class="grid" x1="{sx(g):.1f}" y1="20" x2="{sx(g):.1f}" y2="{H-30}"/>')
        s.append(f'<text class="tick" x="{sx(g):.1f}" y="{H-14}" text-anchor="middle">{g:g}</text>')
    for i,d in enumerate(rows):
        y=24+i*26; v=d['rho']
        col='var(--s1)' if v>=0 else 'var(--neg)'
        a,b=(cx,sx(v)) if v>=0 else (sx(v),cx)
        s.append(f'<g {tip(f"FCRL2 vs {d[chr(39)+chr(39)] if False else d[chr(103)+chr(101)+chr(110)+chr(101)]}: Spearman ρ = {v:+.3f}, p = {pv(d[chr(112)])}")} class="hit"><rect x="0" y="{y-2}" width="{W}" height="18" fill="transparent"/>')
        s.append(f'<rect class="barr" x="{a:.1f}" y="{y}" width="{max(b-a,1.5):.1f}" height="13" rx="4" style="fill:{col}"/>')
        s.append(f'<text class="rlab" x="{x0-92}" y="{y+11}">{esc(d["gene"])}</text>')
        lx=b+7 if v>=0 else a-7
        anc='start' if v>=0 else 'end'
        s.append(f'<text class="val" x="{lx:.1f}" y="{y+11}" text-anchor="{anc}">{v:+.2f}</text></g>')
    s.append(f'<text class="axlab" x="{cx:.0f}" y="{H-2}" text-anchor="middle">Spearman ρ with FCRL2 (rank correlation)</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ C4: cytogenetic positivity ============
def c4():
    rows=sorted(P['cyto_positivity'],key=lambda d:-d['pct_pos_tpm'])
    W=470; PITCH=40; TOP=24; BOT=42
    H=TOP+len(rows)*PITCH+BOT; x0,x1=160,W-94
    sx=lambda v: x0+v/100*(x1-x0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for g in range(0,101,25):
        s.append(f'<line class="grid" x1="{sx(g):.1f}" y1="{TOP-8}" x2="{sx(g):.1f}" y2="{H-BOT+4}"/>')
        s.append(f'<text class="tick bs" x="{sx(g):.1f}" y="{H-BOT+22}" text-anchor="middle">{g}%</text>')
    for i,d in enumerate(rows):
        y=TOP+i*PITCH; hl = d['group']=='All genotyped'
        col='var(--grey)' if hl else 'var(--s1)'
        s.append(f'<g {tip(f"{d[chr(103)+chr(114)+chr(111)+chr(117)+chr(112)]} (n={d[chr(110)]}): {d['pct_pos_tpm']:.1f}% above 26 TPM; median FCRL2 {d['med_tpm']:.1f} TPM")} class="hit"><rect x="0" y="{y-6}" width="{W}" height="34" fill="transparent"/>')
        s.append(f'<rect class="barr" x="{x0}" y="{y}" width="{max(sx(d["pct_pos_tpm"])-x0,2):.1f}" height="20" rx="4" style="fill:{col}"/>')
        s.append(f'<text class="rlab cy" x="{x0-12}" y="{y+13}" text-anchor="end">{esc(d["group"])}</text>')
        s.append(f'<text class="catn cy" x="{x0-12}" y="{y+26}" text-anchor="end">n={d["n"]}</text>')
        s.append(f'<text class="val cy" x="{sx(d["pct_pos_tpm"])+8:.1f}" y="{y+14}">{d["pct_pos_tpm"]:.0f}% · {d["med_tpm"]:.0f} TPM</text></g>')
    s.append(spines(x0,x1,TOP-8,H-BOT+4))
    s.append(f'<text class="axlab bs" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">Patients above {R["cyto_tpm_cut"]:.0f} TPM</text>')
    s.append('</svg>')
    return ''.join(s)


# ============ NEW: HRD vs non-HRD dumbbell across targets ============
def hrd_dumbbell(key='hrd', lo_field='nhrd_med', hi_field='hrd_med'):
    g=R[key]['genes']; W,H=640,360; x0,x1=110,W-104; lo,hi=_m.log1p(10),_m.log1p(1400)
    sx=ax_log(x0,x1,lo,hi)
    order=sorted(g,key=lambda k:-g[k][lo_field])
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for tv,tl in LTICKS:
        if tv<lo-0.01 or tv>hi+0.01: continue
        s.append(f'<line class="grid" x1="{sx(tv):.1f}" y1="26" x2="{sx(tv):.1f}" y2="{H-40}"/>')
        s.append(f'<text class="tick" x="{sx(tv):.1f}" y="{H-22}" text-anchor="middle">{tl}</text>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">Median expression, log1p(TMM-CPM)</text>')
    band=(H-40-36)/len(order)
    for i,k in enumerate(order):
        d=g[k]; y=36+band*i+band/2
        a,b=sx(_m.log1p(d[lo_field])),sx(_m.log1p(d[hi_field]))
        sig='' if d['p']<0.05 else ' (ns)'
        t=f"{k}: {d[lo_field]:,.0f} → {d[hi_field]:,.0f} CPM · {d['log2fc']:+.2f} log₂ · p = {d['p']:.1e}{sig}"
        s.append(f'<g {tip(t)} class="hit"><rect x="0" y="{y-band/2}" width="{W}" height="{band}" fill="transparent"/>')
        s.append(f'<line class="conn" x1="{min(a,b):.1f}" y1="{y:.1f}" x2="{max(a,b):.1f}" y2="{y:.1f}"/>')
        s.append(f'<circle class="dot" cx="{a:.1f}" cy="{y:.1f}" r="6" style="fill:var(--s1)"/>')
        s.append(f'<circle class="dot" cx="{b:.1f}" cy="{y:.1f}" r="6" style="fill:var(--s2)"/>')
        bold=' b' if k=='FCRL2' else ''
        s.append(f'<text class="glab{bold}" x="{x0-12}" y="{y+4:.1f}" text-anchor="end">{k}</text>')
        s.append(f'<text class="val" x="{max(a,b)+12:.1f}" y="{y+4:.1f}">{d["log2fc"]:+.2f} log₂{sig}</text></g>')
    s.append('</svg>')
    return ''.join(s)

# ============ NEW: longitudinal trajectories ============
def traj(gene):
    d=R['trajectories'][gene]; W,H=560,380; x0,x1,y0,y1=62,W-108,24,H-52
    vmax=max(max(l['v']) for l in d['lines']); vmax=max(vmax,3)
    sx=lambda v:x0+(v-1)/(vmax-1)*(x1-x0)
    lo,hi=LLO,LHI
    sy=lambda v:y1-(v-lo)/(hi-lo)*(y1-y0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for tv,tl in LTICKS:
        s.append(f'<line class="grid" x1="{x0}" y1="{sy(tv):.1f}" x2="{x1}" y2="{sy(tv):.1f}"/>')
        s.append(f'<text class="tick" x="{x0-8}" y="{sy(tv)+4:.1f}" text-anchor="end">{tl}</text>')
    for v in range(1,vmax+1):
        s.append(f'<text class="tick" x="{sx(v):.1f}" y="{y1+18:.1f}" text-anchor="middle">{v}</text>')
    Y50=sy(_m.log1p(38.0))
    s.append(f'<line class="thr" x1="{x0}" y1="{Y50:.1f}" x2="{x1}" y2="{Y50:.1f}"/>')
    s.append(f'<text class="thrl" x="{x1+6:.1f}" y="{Y50-5:.1f}">38 CPM</text>')
    L2=1.0/_m.log(2)   # natural-log units -> log2
    def cls(l):
        ch=(l['y'][-1]-l['y'][0])*L2
        return ('up','var(--s1)') if ch>=1 else (('down','var(--s2)') if ch<=-1 else ('flat','var(--grey)'))
    for want in ['flat','down','up']:
        for l in d['lines']:
            k,col=cls(l)
            if k!=want: continue
            pts=' '.join(f'{sx(v):.1f},{sy(yy):.1f}' for v,yy in zip(l['v'],l['y']))
            ch=(l['y'][-1]-l['y'][0])*L2
            t=f"{l['p']} · {len(l['v'])} biopsies · {_m.expm1(l['y'][0]):,.0f} → {_m.expm1(l['y'][-1]):,.0f} CPM ({ch:+.1f} log₂)"
            op='0.30' if k=='flat' else '0.75'
            s.append(f'<polyline class="tl hit" points="{pts}" style="stroke:{col}" opacity="{op}" {tip(t)}/>')
            for v,yy in zip(l['v'],l['y']):
                s.append(f'<circle class="tp" cx="{sx(v):.1f}" cy="{sy(yy):.1f}" r="2.6" style="fill:{col}" opacity="{op}"/>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-6}" text-anchor="middle">Biopsy (CoMMpass visit number)</text>')
    s.append(spines(x0,x1,y0,y1))
    s.append(f'<text class="axlab" x="14" y="{(y0+y1)/2:.0f}" transform="rotate(-90 14 {(y0+y1)/2:.0f})" text-anchor="middle">{gene}, log1p(TMM-CPM)</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ NEW: change-magnitude summary bars ============
def traj_summary():
    W,H=560,190; x0,x1=200,W-70
    rows=[('≥2-fold decrease','pct_2fold_down','var(--s2)'),('Within 2-fold','stable','var(--grey)'),('≥2-fold increase','pct_2fold_up','var(--s1)')]
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    sx=lambda v:x0+v/60*(x1-x0)
    for g in range(0,61,20):
        s.append(f'<line class="grid" x1="{sx(g):.1f}" y1="18" x2="{sx(g):.1f}" y2="{H-34}"/>')
        s.append(f'<text class="tick" x="{sx(g):.1f}" y="{H-18}" text-anchor="middle">{g}%</text>')
    i=0
    for gene in ['FCRL2','FCRL5']:
        d=R['trajectories'][gene]
        for lab,key,col in rows:
            v=d[key] if key!='stable' else 100-d['pct_2fold_down']-d['pct_2fold_up']
            y=22+i*24
            s.append(f'<g {tip(f"{gene}: {v:.1f}% of {d[chr(110)]} patients — {lab.lower()} between first and last biopsy")} class="hit"><rect x="0" y="{y-3}" width="{W}" height="20" fill="transparent"/>')
            s.append(f'<rect class="barr" x="{x0}" y="{y}" width="{max(sx(v)-x0,2):.1f}" height="14" rx="4" style="fill:{col}"/>')
            s.append(f'<text class="rlab" x="{x0-10}" y="{y+12}" text-anchor="end">{gene} · {lab}</text>')
            s.append(f'<text class="val" x="{sx(v)+7:.1f}" y="{y+12}">{v:.0f}%</text></g>')
            i+=1
        i+=0.4
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">Share of the {R["n_traj"]} patients with a repeat biopsy</text>')
    s.append('</svg>')
    return ''.join(s)


# ============ NEW: 1q gain effect per gene, with dosage controls ============
def q1_effect():
    rows=sorted(Q1['genes'],key=lambda d:-d['log2fc'])
    W=620; H=34+len(rows)*30+40; x0=196; cx=None
    lo=min(0,min(d['log2fc'] for d in rows))-0.08; hiv=max(d['log2fc'] for d in rows)+0.08
    x1=W-92
    sx=lambda v:x0+(v-lo)/(hiv-lo)*(x1-x0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for g in [-0.2,0,0.2,0.4,0.6,0.8,1.0]:
        if g<lo or g>hiv: continue
        s.append(f'<line class="grid" x1="{sx(g):.1f}" y1="20" x2="{sx(g):.1f}" y2="{H-34}"/>')
        s.append(f'<text class="tick" x="{sx(g):.1f}" y="{H-18}" text-anchor="middle">{g:g}</text>')
    z=sx(0); s.append(f'<line class="thr" x1="{z:.1f}" y1="20" x2="{z:.1f}" y2="{H-34}"/>')
    for i,d in enumerate(rows):
        y=26+i*30; v=d['log2fc']
        col='var(--s2)' if d['on1q'] else 'var(--s1)'
        a,b=(z,sx(v)) if v>=0 else (sx(v),z)
        star='' if d['p']<0.05 else ' ns'
        t=f"{d['gene']} ({d['band']}): {d['neutral_med']:,.0f} → {d['gained_med']:,.0f} CPM with 1q21 gain · {v:+.2f} log₂ · p = {d['p']:.1e}"
        s.append(f'<g {tip(t)} class="hit"><rect x="0" y="{y-3}" width="{W}" height="20" fill="transparent"/>')
        s.append(f'<rect class="barr" x="{a:.1f}" y="{y}" width="{max(b-a,1.5):.1f}" height="14" rx="4" style="fill:{col}"/>')
        bold=' b' if d['gene'] in ('FCRL2','GPRC5D') else ''
        s.append(f'<text class="glab{bold}" x="{x0-96}" y="{y+12}">{d["gene"]}</text>')
        s.append(f'<text class="catn" x="{x0-10}" y="{y+12}" text-anchor="end">{d["band"]}</text>')
        s.append(f'<text class="val" x="{b+7:.1f}" y="{y+12}">{v:+.2f}{star}</text></g>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">log₂ fold-change, 1q21-gained vs 1q21-neutral</text>')
    s.append('</svg>')
    return ''.join(s)


# ============ NEW: FCRL2 co-expression module heatmap (diverging) ============
POSR=['var(--q1)','var(--q2)','var(--q3)','var(--q4)','var(--q5)','var(--q6)','var(--q7)']
NEGR=['var(--n1)','var(--n2)','var(--n3)','var(--n4)','var(--n5)','var(--n6)','var(--n7)']
def div_col(v):
    # positive correlation -> red arm, negative -> blue arm
    a=abs(v)
    if a<0.10: return 'var(--dmid)',False
    i=min(int((a-0.10)/0.90*7),6)
    return (NEGR[i] if v>0 else POSR[i]), i>=4
def module_heat():
    g=X['module_genes']; M=X['module_matrix']; n=len(g)
    left=104; top=104; cell=(760-left-14)/n; H=top+n*cell+18
    s=[f'<svg viewBox="0 0 760 {H:.0f}" class="ch">']
    for j,gn in enumerate(g):
        x=left+cell*j+cell/2
        s.append(f'<text class="cat mh" x="{x:.1f}" y="{top-8:.1f}" transform="rotate(-55 {x:.1f} {top-8:.1f})" text-anchor="start">{esc(gn)}</text>')
    for i,gi in enumerate(g):
        y=top+cell*i
        w='650' if gi=='FCRL2' else '400'
        s.append(f'<text class="rlab mh" x="{left-8}" y="{y+cell*0.66:.1f}" text-anchor="end" font-weight="{w}">{esc(gi)}</text>')
        for j,gj in enumerate(g):
            v=M[i][j]; col,dark=div_col(v)
            t=f"{gi} vs {gj}: Spearman ρ = {v:+.2f}"
            s.append(f'<rect class="cell hit" x="{left+cell*j+0.8:.1f}" y="{y+0.8:.1f}" width="{cell-1.6:.1f}" height="{cell-1.6:.1f}" rx="2" style="fill:{col}" {tip(t)}/>')
    s.append('</svg>')
    return ''.join(s)
def div_legend():
    out=['<div class="lg" style="gap:0 4px;align-items:center;font-size:13.5px">','<span class="lgi" style="margin-right:6px">ρ −1</span>']
    for c in reversed(POSR): out.append(f'<i style="background:{c};width:16px;height:11px;border-radius:2px;display:inline-block"></i>')
    out.append('<i style="background:var(--dmid);width:16px;height:11px;border-radius:2px;display:inline-block"></i>')
    for c in NEGR: out.append(f'<i style="background:{c};width:16px;height:11px;border-radius:2px;display:inline-block"></i>')
    out.append('<span class="lgi" style="margin-left:6px">+1</span></div>')
    return ''.join(out)

# ============ NEW: bimodality histogram ============
def bimodal_hist(key='bimodal', unit='TMM-CPM'):
    b=X[key]; cnt=b['hist']; ed=b['edges']
    W,H=560,270; x0,x1,y0,y1=54,W-20,24,H-52
    lo,hi=LLO,LHI
    sx=lambda v:x0+(v-lo)/(hi-lo)*(x1-x0)
    mx=max(cnt); sy=lambda v:y1-v/mx*(y1-y0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for gv in range(0,mx+1,20):
        s.append(f'<line class="grid" x1="{x0}" y1="{sy(gv):.1f}" x2="{x1}" y2="{sy(gv):.1f}"/>')
        s.append(f'<text class="tick" x="{x0-8}" y="{sy(gv)+4:.1f}" text-anchor="end">{gv}</text>')
    for tv,tl in LTICKS:
        s.append(f'<text class="tick" x="{sx(tv):.1f}" y="{y1+18:.1f}" text-anchor="middle">{tl}</text>')
    bw=(sx(ed[1])-sx(ed[0]))
    for i,c in enumerate(cnt):
        if c==0: continue
        s.append(f'<rect class="barr hit" x="{sx(ed[i])+1:.1f}" y="{sy(c):.1f}" width="{max(bw-2,1):.1f}" height="{y1-sy(c):.1f}" rx="3" style="fill:var(--s1)" {tip(f"{_m.expm1(ed[i]):,.1f}–{_m.expm1(ed[i+1]):,.1f}: {c} patients")}/>')
    cut=_m.log1p(b['cut_tpm'][0])
    s.append(f'<line class="thr" x1="{sx(cut):.1f}" y1="{y0}" x2="{sx(cut):.1f}" y2="{y1}"/>')
    s.append(f'<text class="thrl" x="{sx(cut)+6:.1f}" y="{y0+10}">natural cut {b["cut_tpm"][0]:.0f}</text>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-6}" text-anchor="middle">FCRL2, log1p({unit})</text>')
    s.append(spines(x0,x1,y0,y1))
    s.append(f'<text class="axlab" x="12" y="{(y0+y1)/2:.0f}" transform="rotate(-90 12 {(y0+y1)/2:.0f})" text-anchor="middle">Patients</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ NEW: combination coverage ============
def coverage_chart():
    rows=X['coverage']; W=660; H=30+len(rows)*30+38; x0,x1=182,W-84
    sx=lambda v:x0+v/100*(x1-x0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for gv in range(0,101,25):
        s.append(f'<line class="grid" x1="{sx(gv):.1f}" y1="18" x2="{sx(gv):.1f}" y2="{H-32}"/>')
        s.append(f'<text class="tick" x="{sx(gv):.1f}" y="{H-16}" text-anchor="middle">{gv}%</text>')
    for i,d in enumerate(rows):
        y=24+i*26
        col='var(--s2)' if d['kind']=='pair' else 'var(--s1)'
        s.append(f'<g {tip(f"{d[chr(115)+chr(101)+chr(116)]}: {d[chr(112)+chr(99)+chr(116)]:.1f}% of patients above 50 TPM (cross-gene comparison, so TPM)")} class="hit"><rect x="0" y="{y-4}" width="{W}" height="24" fill="transparent"/>')
        s.append(f'<rect class="barr" x="{x0}" y="{y}" width="{max(sx(d["pct"])-x0,2):.1f}" height="16" rx="4" style="fill:{col}"/>')
        s.append(f'<text class="rlab" x="{x0-10}" y="{y+13}" text-anchor="end">{esc(d["set"])}</text>')
        s.append(f'<text class="val" x="{sx(d["pct"])+7:.1f}" y="{y+13}">{d["pct"]:.1f}%</text></g>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-2}" text-anchor="middle">Patients with at least one target above 50 TPM</text>')
    s.append('</svg>')
    return ''.join(s)


# ============ pairwise Wilcoxon rank-sum between every pair of groups ============
def pairwise_wilcoxon(points, order, note=''):
    """Unadjusted two-sided Wilcoxon rank-sum (Mann-Whitney U) for every pair."""
    ks=[k for k in order if k in points and len(points[k])>0]
    rows=[]
    for i,a in enumerate(ks):
        for b in ks[i+1:]:
            u,p=_st.mannwhitneyu(points[a],points[b],alternative='two-sided')
            ma,mb=_m.expm1(_np.median(points[a])),_m.expm1(_np.median(points[b]))
            rows.append([esc(a),esc(b),f"{len(points[a])} vs {len(points[b])}",
                         f"{ma:,.1f} vs {mb:,.1f}",pv(float(p)),
                         '<strong>yes</strong>' if p<0.05 else 'no'])
    tbl_html=tbl(['Group A','Group B','n','Median CPM (A vs B)','Wilcoxon p','p &lt; 0.05'],rows)
    word='pair' if len(rows)==1 else 'pairs'
    cap=(f'<p class="cap" style="margin-top:12px">Two-sided Wilcoxon rank-sum (Mann–Whitney U) for every pair, '
         f'<strong>unadjusted for multiple comparisons</strong>{note}. {len(rows)} {word}.</p>')
    return details(f'Pairwise Wilcoxon p-values ({len(rows)} {word}, unadjusted)',cap+tbl_html)

def nlab(points,order=None):
    ks=order or list(points)
    tot=sum(len(points[k]) for k in ks if k in points)
    return f"N = {tot:,} patients across {len([k for k in ks if k in points])} groups"

# ---------- tables ----------
def tbl(head,rows,cls=''):
    h=''.join(f'<th>{c}</th>' for c in head)
    b=''.join('<tr>'+''.join(f'<td>{c}</td>' for c in r)+'</tr>' for r in rows)
    return f'<div class="tw"><table class="{cls}"><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'

def details(sumry,inner):
    return f'<details><summary>{sumry}</summary>{inner}</details>'


CSS=r'''
:root{color-scheme:light;--surface-1:#fcfcfb;--plane:#f4f6f9;--text-primary:#0d1117;--text-secondary:#4a525e;--muted:#818b99;--grid:#e2e6ec;--axis:#c0c7d1;--border:rgba(13,17,23,0.10);--series-1:#2a78d6;--series-2:#eb6834;--series-3:#1baf7a;--card:#ffffff;--wash:#eaf0f9;--s1:#2a78d6;--s2:#eb6834;--s3:#1baf7a;--s4:#eda100;--s5:#e87ba4;--s6:#008300;--neg:#e34948;--grey:#818b99;--q1:#cde2fb;--q2:#9ec5f4;--q3:#6da7ec;--q4:#3987e5;--q5:#256abf;--q6:#184f95;--q7:#0d366b;--ink:#2b2b28;--ink-soft:#a8a8a4;--go1:#a8a8a4;--go2:#5f5f5c;--go3:#1c1c1a;--g1:#e8e8e4;--g2:#d2d2cd;--g3:#b5b5b0;--g4:#949491;--g5:#6f6f6c;--g6:#4a4a47;--g7:#232321;--s7:#4a3aa7;--s8:#e34948;--o1:#86b6ef;--o2:#2a78d6;--o3:#0d366b;--ink-lo:#0d1117;--ink-hi:#ffffff;--n1:#fbd9d9;--n2:#f5b3b3;--n3:#ee8c8c;--n4:#e34948;--n5:#c33232;--n6:#9c2525;--n7:#761b1b;--dmid:#f0efec}
@media (prefers-color-scheme:dark){:root:where(:not([data-theme="light"])){color-scheme:dark;--surface-1:#1a1a19;--plane:#0b0e12;--text-primary:#fff;--text-secondary:#b8c0cc;--muted:#818b99;--grid:#272b31;--axis:#363b43;--border:rgba(255,255,255,0.10);--series-1:#3987e5;--series-2:#d95926;--series-3:#199e70;--card:#161a1f;--wash:#141c28;--s1:#3987e5;--s2:#d95926;--s3:#199e70;--s4:#c98500;--s5:#d55181;--s6:#008300;--neg:#e66767;--grey:#818b99;--q1:#0d366b;--q2:#184f95;--q3:#256abf;--q4:#2a78d6;--q5:#3987e5;--q6:#5598e7;--q7:#86b6ef;--ink:#e8e8e3;--ink-soft:#6f6f6c;--go1:#5f5f5c;--go2:#a8a8a4;--go3:#e4e4df;--g1:#232321;--g2:#3a3a37;--g3:#55554f;--g4:#75756f;--g5:#96968f;--g6:#bcbcb5;--g7:#e4e4df;--s7:#9085e9;--s8:#e66767;--o1:#184f95;--o2:#3987e5;--o3:#9ec5f4;--ink-lo:#ffffff;--ink-hi:#0d1117;--n1:#761b1b;--n2:#9c2525;--n3:#c33232;--n4:#e34948;--n5:#ee8c8c;--n6:#f5b3b3;--n7:#fbd9d9;--dmid:#383835}}
:root[data-theme="dark"]{color-scheme:dark;--surface-1:#1a1a19;--plane:#0b0e12;--text-primary:#fff;--text-secondary:#b8c0cc;--muted:#818b99;--grid:#272b31;--axis:#363b43;--border:rgba(255,255,255,0.10);--series-1:#3987e5;--series-2:#d95926;--series-3:#199e70;--card:#161a1f;--wash:#141c28;--s1:#3987e5;--s2:#d95926;--s3:#199e70;--s4:#c98500;--s5:#d55181;--s6:#008300;--neg:#e66767;--grey:#818b99;--q1:#0d366b;--q2:#184f95;--q3:#256abf;--q4:#2a78d6;--q5:#3987e5;--q6:#5598e7;--q7:#86b6ef;--ink:#e8e8e3;--ink-soft:#6f6f6c;--go1:#5f5f5c;--go2:#a8a8a4;--go3:#e4e4df;--g1:#232321;--g2:#3a3a37;--g3:#55554f;--g4:#75756f;--g5:#96968f;--g6:#bcbcb5;--g7:#e4e4df;--s7:#9085e9;--s8:#e66767;--o1:#184f95;--o2:#3987e5;--o3:#9ec5f4;--ink-lo:#ffffff;--ink-hi:#0d1117;--n1:#761b1b;--n2:#9c2525;--n3:#c33232;--n4:#e34948;--n5:#ee8c8c;--n6:#f5b3b3;--n7:#fbd9d9;--dmid:#383835}
*{box-sizing:border-box}
body{margin:0;background:var(--plane);color:var(--text-primary);font-family:"IBM Plex Sans",system-ui,-apple-system,"Segoe UI",sans-serif;line-height:1.6;font-size:15px;-webkit-font-smoothing:antialiased}
.wrap{max-width:1080px;margin:0 auto;padding:40px 20px 80px}
header{border-bottom:1px solid var(--border);padding-bottom:22px;margin-bottom:8px}
.kicker{font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:11px;letter-spacing:.11em;text-transform:uppercase;color:var(--muted);font-weight:500}
.eyebrow{font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:11px;letter-spacing:.13em;text-transform:uppercase;color:var(--series-1);font-weight:500;margin:56px 0 0}
h1{font-family:"IBM Plex Serif",Georgia,serif;font-size:35px;text-wrap:balance;line-height:1.15;margin:8px 0 6px;font-weight:650;letter-spacing:-0.01em}
.sub{color:var(--text-secondary);max-width:70ch;margin:0}
h2{font-family:"IBM Plex Serif",Georgia,serif;font-size:22px;text-wrap:balance;margin:52px 0 4px;font-weight:640;letter-spacing:-0.01em}
h2{margin-top:6px}
h3{font-size:15px;margin:26px 0 2px;font-weight:640}
p{max-width:68ch;color:var(--text-secondary)}
p.lead{color:var(--text-primary)}
.card{background:var(--card);border:1px solid var(--border);border-radius:12px;padding:20px 20px 14px;margin:16px 0}
.card h4{margin:0 0 2px;font-size:15px;font-weight:640;color:var(--text-primary)}
.card .cap{margin:0 0 14px;font-size:13px;color:var(--muted);max-width:74ch}
.ch{width:100%;height:auto;display:block;overflow:visible;max-width:620px;margin:0 auto}
.grid{stroke:var(--grid);stroke-width:1}
.tick,.val,.catn,.cellv{font-family:"IBM Plex Mono",ui-monospace,monospace}
.tick{fill:var(--muted);font-size:10.5px;font-variant-numeric:tabular-nums}
.cat{fill:var(--text-secondary);font-size:12px;font-weight:600}
.catn{fill:var(--muted);font-size:10px;font-variant-numeric:tabular-nums}
.axlab{fill:var(--muted);font-size:11.5px}
.glab{fill:var(--text-secondary);font-size:13px}.glab.b{fill:var(--text-primary);font-weight:660}
.rlab{fill:var(--text-secondary);font-size:12.5px}
.val{fill:var(--text-secondary);font-size:11px;font-variant-numeric:tabular-nums}
.endlab{fill:var(--text-secondary);font-size:11.5px}
.cellv{font-size:11px;font-variant-numeric:tabular-nums}
.cellv.lo{fill:var(--ink-lo)}
.cellv.hi2{fill:var(--ink-hi)}
.box{fill:var(--muted);opacity:.9}.box.hi{fill:var(--series-1);opacity:1}
.spt{fill:var(--muted);opacity:.34}
.spt.hi{fill:var(--s1);opacity:.40}
.whisk{stroke:var(--muted);stroke-width:2;stroke-linecap:round}.whisk.hi{stroke:var(--series-1)}
.med{stroke:var(--surface-1);stroke-width:2}
.boxo{fill:none;stroke-width:2}
.med2{stroke-width:2.5}
.pt{opacity:.60}
.pt2{stroke:var(--surface-1);stroke-width:1.2}
.ln{fill:none;stroke-width:2;stroke-linejoin:round;stroke-linecap:round}
.conn{stroke:var(--axis);stroke-width:2}
.tl{fill:none;stroke-width:1.6;stroke-linejoin:round;stroke-linecap:round}
.tp{stroke:none}
.dot{stroke:var(--surface-1);stroke-width:2}
.thr{stroke:var(--axis);stroke-width:1}
.spine{stroke:var(--text-primary);stroke-width:1.2}
.tick.bs{fill:var(--text-primary);font-size:12.5px}
.cat.mh,.rlab.mh{fill:var(--text-primary);font-size:14px}
.rlab.cy{fill:var(--text-primary);font-size:13px}
.meth-note{background:var(--wash);border:1px solid var(--border);border-radius:10px;padding:14px 16px;margin:14px 0;font-size:13.5px;color:var(--text-secondary)}
.meth-note p{margin:0 0 9px;max-width:76ch}
.meth-note p:last-child{margin-bottom:0}
.catn.cy,.val.cy{fill:var(--text-primary);font-size:11.5px}
.axlab.bs{fill:var(--text-primary);font-size:13.5px}
.brk{stroke:var(--axis);stroke-width:1}
.pv{fill:var(--muted);font-size:10px;letter-spacing:.04em}
.pv.sig{fill:var(--text-primary);font-size:13px;font-weight:600;letter-spacing:.06em}
.ident{stroke:var(--axis);stroke-width:1;stroke-dasharray:none;opacity:.7}
.thrl{fill:var(--muted);font-size:10.5px}
.hit{cursor:default}
.lg{font-family:"IBM Plex Sans",system-ui,sans-serif;display:flex;flex-wrap:wrap;gap:6px 18px;margin:10px 0 2px;font-size:12.5px;color:var(--text-secondary)}
.lgi{display:inline-flex;align-items:center;gap:7px}
.lgi i{width:11px;height:11px;border-radius:3px;display:inline-block}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(168px,1fr));gap:12px;margin:22px 0 4px}
.tile{background:var(--card);border:1px solid var(--border);border-radius:12px;padding:15px 16px}
.tile .lab{font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:10.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--muted);margin-bottom:6px}
.tile .v{font-size:29px;font-weight:640;letter-spacing:-0.02em;line-height:1.1}
.tile .n{font-size:12px;color:var(--text-secondary);margin-top:3px}
.hero{background:var(--wash);border:1px solid var(--border);border-radius:14px;padding:22px 24px;margin:24px 0}
.hero .hv{font-family:"IBM Plex Sans",system-ui,sans-serif;font-size:52px;font-weight:660;letter-spacing:-0.025em;line-height:1}
.hero .hl{color:var(--text-secondary);max-width:62ch;margin:10px 0 0;font-size:14.5px}
.two{display:grid;grid-template-columns:1fr 1fr;gap:16px}
@media(max-width:820px){.two{grid-template-columns:1fr}}
.tw{overflow-x:auto;margin-top:10px}
table{border-collapse:collapse;width:100%;font-size:13px;min-width:520px}
th{font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:10.5px;letter-spacing:.06em;text-transform:uppercase;text-align:left;font-weight:620;color:var(--text-secondary);border-bottom:1px solid var(--axis);padding:7px 10px 7px 0;white-space:nowrap}
td{font-size:12.5px;padding:6px 10px 6px 0;border-bottom:1px solid var(--grid);color:var(--text-secondary);font-variant-numeric:tabular-nums}
td:first-child{color:var(--text-primary)}
details{margin-top:12px;border-top:1px solid var(--grid);padding-top:8px}
summary{cursor:pointer;font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--muted)}
summary:focus-visible,a:focus-visible{outline:2px solid var(--series-1);outline-offset:3px;border-radius:3px}
@media(prefers-reduced-motion:reduce){*{transition:none!important;animation:none!important}}
ul{color:var(--text-secondary);max-width:68ch}li{margin:5px 0}
.note{border-left:3px solid var(--series-2);padding:2px 0 2px 14px;margin:22px 0;color:var(--text-secondary);font-size:14px;max-width:68ch}
.kv{font-variant-numeric:tabular-nums;color:var(--text-primary);font-weight:600}
#tt{position:fixed;pointer-events:none;background:var(--text-primary);color:var(--plane);padding:7px 10px;border-radius:7px;font-size:12px;max-width:280px;line-height:1.4;opacity:0;transition:opacity .1s;z-index:99}
footer{margin-top:64px;max-width:80ch;line-height:1.7;border-top:1px solid var(--border);padding-top:16px;font-size:12.5px;color:var(--muted)}
'''

JS=r'''
const tt=document.getElementById('tt');
document.addEventListener('mouseover',e=>{const t=e.target.closest('[data-tip]');if(!t||!t.getAttribute('data-tip'))return;tt.textContent=t.getAttribute('data-tip');tt.style.opacity=1;});
document.addEventListener('mousemove',e=>{if(tt.style.opacity!="1")return;const r=tt.getBoundingClientRect();let x=e.clientX+14,y=e.clientY+16;if(x+r.width>innerWidth-8)x=e.clientX-r.width-14;if(y+r.height>innerHeight-8)y=e.clientY-r.height-14;tt.style.left=x+'px';tt.style.top=y+'px';});
document.addEventListener('mouseout',e=>{if(e.target.closest('[data-tip]'))tt.style.opacity=0;});
'''


FAM=[d['gene'] for d in R['fcrl_landscape']]
FAMCUTS=['&gt;%s TPM'%c for c in R['fcrl_threshold_sweep']['cuts']]
land={d['gene']:d for d in R['landscape']}
f=land['FCRL2']
gt={t['name']:t for t in R['group_tests']}
Q=R['qc']; HR=R['hrd']; TR=R['trajectories']; PR=R['prolif']; HX=R['hp_prolif']; H3=R['hp_prolif_1q']

tbl_land=tbl(['Target','Median TPM','IQR','5th–95th pct','% &gt;10 TPM','% &gt;50 TPM','% &gt;100 TPM','IQR fold-range'],
 [[d['gene'],fm(d['median']),f"{fm(d['q25'])}–{fm(d['q75'])}",f"{fm(d['q05'])}–{fm(d['q95'])}",
   fm(d['pct_gt10']),fm(d['pct_gt50']),fm(d['pct_gt100']),f"{d['iqr_fold']:.1f}×"]
  for d in sorted(R['landscape'],key=lambda x:-x['median'])])
tbl_groups=tbl(['Variable','Domain','n','Test','Group medians (CPM)','p','FDR q'],
 [[esc(t['name']),t['source'],t['n'],t['test'],' · '.join(f"{l['label']} {l['median_tpm']:.0f}" for l in t['levels']),pv(t['p']),pv(t['q'])]
  for t in sorted(R['group_tests'],key=lambda x:x['q'])])
tbl_corr=tbl(['Pair','Spearman ρ','p'],[[f"{d['a']} – {d['b']}",f"{d['rho']:+.3f}",pv(d['p'])] for d in sorted(R['target_corr'],key=lambda d:-abs(d['rho']))])
tbl_cox=tbl(['Target','PFS HR (95% CI)','PFS p','OS HR (95% CI)','OS p'],
 [[d['gene'],f"{d['PFS']['hr']:.3f} ({d['PFS']['ci'][0]:.3f}–{d['PFS']['ci'][1]:.3f})",pv(d['PFS']['p']),
   f"{d['OS']['hr']:.3f} ({d['OS']['ci'][0]:.3f}–{d['OS']['ci'][1]:.3f})",pv(d['OS']['p'])] for d in R['target_cox']])
tbl_subpos=tbl(['UAMS subtype','n','FCRL2 median (CPM)','FCRL2 positive','GPRC5D median (CPM)','GPRC5D positive'],
 [[r['group'],r['n'],fm(r['fcrl2_med']),f"{r['FCRL2']:.0f}%",fm(r['gprc5d_med']),f"{r['GPRC5D']:.0f}%"] for r in R['positivity_by_subtype']])
tbl_hrd=tbl(['Target','non-HP median (CPM)','HP median (CPM)','log₂ fold-change','Rank-biserial r','Mann–Whitney p'],
 [[g,fm(d['nhrd_med'],0),fm(d['hrd_med'],0),f"{d['log2fc']:+.2f}",f"{d['rbc']:+.2f}",pv(d['p'])] for g,d in sorted(HR['genes'].items(),key=lambda kv:kv[1]['log2fc'])])
tbl_traj=tbl(['Target','n patients','First-biopsy median (CPM)','Last-biopsy median (CPM)','Median paired change (log₂)','% ≥2-fold down','% ≥2-fold up','Wilcoxon p'],
 [[g,d['n'],fm(d['first_med']),fm(d['last_med']),f"{d['med_log2fc']:+.2f}",f"{d['pct_2fold_down']:.0f}%",f"{d['pct_2fold_up']:.0f}%",pv(d['p'])]
  for g,d in TR.items()])
fam=tbl(['Gene','Median TPM','IQR','95th pct'],[[d['gene'],fm(d['median']),f"{fm(d['q25'])}–{fm(d['q75'])}",fm(d['q95'])] for d in R['fcrl_family']])
tbl_cyto=tbl(['Group','n','Median FCRL2 (TPM)','% &gt;26 TPM','Median FCRL2 (CPM)','% &gt;38 CPM','Median GPRC5D (TPM)'],
 [[d['group'],d['n'],fm(d['med_tpm']),f"{d['pct_pos_tpm']:.1f}%",fm(d['med']),f"{d['pct_pos']:.1f}%",fm(d['gprc5d_med_tpm'])] for d in sorted(R['cyto_positivity'],key=lambda x:-x['pct_pos'])])
tri=R['trisomy']
tbl_tri=tbl(['Trisomies among chr 3,5,7,9,11,15,19,21','n','Median FCRL2 (CPM)','IQR'],
 [[l['label'],l['n'],fm(l['median_tpm']),f"{fm(l['q25'])}–{fm(l['q75'])}"] for l in tri['levels']])

H=f'''<title>FCRL2 as a Myeloma Target (TMM)</title>
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&amp;family=IBM+Plex+Sans:wght@400;500;600;650&amp;family=IBM+Plex+Serif:wght@500;600&amp;display=swap">
<style>{CSS}</style>
<div id="tt"></div>
<div class="wrap">
<header>
<div class="kicker">MMRF CoMMpass · bulk RNA-seq of CD138⁺ cells · treatment-naive cohort · TMM-normalised</div>
<h1>FCRL2 as a candidate immunotherapy target in multiple myeloma</h1>
<p class="sub">A target-profiling analysis of <span class="kv">{Q['n_base']}</span> treatment-naive CoMMpass patients — the pre-treatment (visit 1) CD138-selected marrow biopsy from each — benchmarking FCRL2 against four established or clinical-stage myeloma surface targets and mapping its expression onto clinical, transcriptional and cytogenetic strata. Post-treatment biopsies are excluded here and analysed separately, as trajectories.</p>
</header>

<div class="hero">
<div class="hv">{f['median']:,.0f} TPM</div>
<p class="hl">Median FCRL2 in CD138⁺ myeloma cells — roughly <strong>5–13× lower</strong> than FCRL5, GPRC5D, CD38 and BCMA, but with by far the widest patient-to-patient spread of the five ({f['iqr_fold']:.1f}× across the interquartile range alone). FCRL2 is not a pan-myeloma antigen; it is a <strong>subtype-restricted</strong> one.</p>
</div>

<div class="tiles">
<div class="tile"><div class="lab">Patients above 50 TPM</div><div class="v">{f['pct_gt50']:.0f}%</div><div class="n">vs 90–100% for the other four targets</div></div>
<div class="tile"><div class="lab">Dynamic range (5th–95th pct)</div><div class="v">{f['p95_p05']:.0f}×</div><div class="n">{f['q05']:.1f} → {f['q95']:.0f} TPM</div></div>
<div class="tile"><div class="lab">HP vs not</div><div class="v">{HR['genes']['FCRL2']['log2fc']:+.1f} log₂</div><div class="n">{HR['genes']['FCRL2']['hrd_med']:.0f} vs {HR['genes']['FCRL2']['nhrd_med']:.0f} TPM · p = {HR['genes']['FCRL2']['p']:.0e}</div></div>
<div class="tile"><div class="lab">Correlation with GPRC5D</div><div class="v">ρ {[d['rho'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','GPRC5D'])][0]:.2f}</div><div class="n">statistically independent</div></div>
</div>

<p class="lead">The headline finding is that FCRL2 behaves like a <strong>genotype-selected</strong> antigen rather than a universal one. Its expression is set almost entirely by the primary molecular lesion: high in translocation-defined, non-HP disease — t(11;14), t(14;20), t(4;14) — and progressively lower with each additional odd-chromosome trisomy. Because that axis is orthogonal to GPRC5D, the two antigens are close to statistically independent, which makes FCRL2 most interesting as a <em>complement</em> to the current target set in specific genomic subgroups rather than as a replacement for it.</p>

<div class="note"><strong>How the cohort is defined.</strong> The expression matrix holds {Q['n_all']} samples from {Q['n_patients']} patients. Every cross-sectional analysis below uses the <strong>visit-1 biopsy only</strong> (n = {Q['n_base']}, one per patient) — the sample taken at enrolment, before first-line therapy, so the cohort is <strong>treatment-naive</strong>. {Q['n_dropped_no_visit1']} patients whose earliest sequenced sample is visit 2 or later were already treated at that point and are excluded from every cross-sectional analysis rather than being folded in at a post-treatment timepoint. The {Q['n_repeat']} remaining biopsies appear only in the trajectory section, where post-treatment sampling is the point.</p>
<p style="margin-top:10px"><strong>Two units, used deliberately.</strong> This edition normalises with <strong>TMM</strong> (edgeR) rather than TPM wherever the question is <em>how one gene differs between patients</em> — every group comparison, correlation, survival split and trajectory below is on <strong>TMM-normalised CPM</strong>. TMM rescales each library by a trimmed mean of log-ratios, which is the right correction here because clonal immunoglobulin transcripts take a median 24% of a CD138⁺ library (up to 53%) and the dominant Ig gene differs per patient.<br><br>One section is the exception. CPM is <em>not</em> transcript-length normalised, so it cannot be used to compare different genes' abundance to each other — GPRC5D reads as 336 TPM but 118 CPM purely because its transcript is long. The <strong>Benchmark</strong> section, which ranks the six targets against one another, therefore stays on <strong>TPM</strong> and is labelled as such. Every chart states its unit.<br><br>FCRL2 positivity is called at <strong>38 CPM</strong> throughout — the boundary between the two components of its bimodal distribution on this scale, rather than a round number chosen by hand.</p>
<p style="margin-top:10px"><strong>What the underlying counts are.</strong> TMM values were computed from the IA21 STAR gene counts with edgeR: STAR's four alignment counters were removed (they carry 43.5% of the file's rows and would corrupt every library size), Ensembl IDs were aggregated to symbols, <code>filterByExpr</code> kept 16,129 of 56,181 genes, and <code>calcNormFactors(method="TMM")</code> was run with Ig genes excluded from factor estimation. Excluding them barely matters (r = 0.997 against Ig-included factors), which is itself evidence that TMM's trimming already absorbs the clonal Ig burden.</div>

<p class="eyebrow">Benchmark · TPM</p>
<h2>Where FCRL2 sits among myeloma surface targets</h2>
<p>All six transcripts come from the same TPM matrix. <strong>This section alone uses TPM</strong>, because comparing different genes' abundance requires transcript-length normalisation, which CPM does not provide. Values are shown as log1p(TPM) on a linear axis. FCRL2 is the lowest-expressed and by a wide margin the most variable.</p>

<div class="card">
<h4>Expression distribution, FCRL2 split by HP status</h4>
<p class="cap">The same benchmark view, but FCRL2 appears as two rows — HP (HP) and non-HP patients separately — so its median in each ploidy group reads directly against the un-split comparator targets. Rows ordered by median; comparators pool all patients. Unit: log1p(TPM); the label at each row is the log1p median. The two FCRL2 rows exclude patients without a ploidy call: n = {[d['n'] for d in R['landscape_split'] if d['gene']=='FCRL2 (non-HP)'][0]:,} non-HP and {[d['n'] for d in R['landscape_split'] if d['gene']=='FCRL2 (HP)'][0]:,} HP, of {Q['n_base']:,} total.</p>
{c1('landscape_split','landscape_split_points', highlight=['FCRL2 (non-HP)','FCRL2 (HP)'])}
{details('Table view — FCRL2 by ploidy vs comparators',tbl(['Row','n','Median TPM','IQR','5th–95th pct','% &gt;10 TPM','% &gt;50 TPM','% &gt;100 TPM'],
 [[d['gene'],f"{d['n']:,}",fm(d['median']),f"{fm(d['q25'])}–{fm(d['q75'])}",f"{fm(d['q05'])}–{fm(d['q95'])}",
   fm(d['pct_gt10']),fm(d['pct_gt50']),fm(d['pct_gt100'])] for d in sorted(R['landscape_split'],key=lambda x:-x['median'])]))}
</div>

<div class="card">
<h4>Expression distribution across {Q['n_base']} treatment-naive patients</h4>
<p class="cap">Box = interquartile range, line = median, whiskers = 5th–95th percentile, all on <strong>log1p(TPM)</strong> with a linear axis (0 = zero expression). FCRL2 highlighted; comparator targets in grey. The label at each row is the log1p median. N = {Q['n_base']:,} patients, 5 targets.</p>
{c1()}
</div>

<div class="card">
<h4>The same view across the whole FCRL family</h4>
<p class="cap">The six surface FCRL receptors on the identical scale (FCRLA and FCRLB are intracellular/secreted and excluded). FCRL5 dominates the family and FCRL2 is a distant second; FCRL1, FCRL3, FCRL4 and FCRL6 are near-absent in myeloma. N = {Q['n_base']:,} patients, 6 genes.</p>
{c1('fcrl_landscape','fcrl_landscape_points', highlight='FCRL2')}
{details('Table view — FCRL family distribution',tbl(['Gene','Median TPM','IQR','5th–95th pct','% &gt;10 TPM','% &gt;50 TPM','% &gt;100 TPM'],
 [[d['gene'],fm(d['median']),f"{fm(d['q25'])}–{fm(d['q75'])}",f"{fm(d['q05'])}–{fm(d['q95'])}",
   fm(d['pct_gt10']),fm(d['pct_gt50']),fm(d['pct_gt100'])] for d in sorted(R['fcrl_landscape'],key=lambda x:-x['median'])]))}
</div>

<div class="card">
<h4>Share of patients above a given expression cut-off</h4>
<p class="cap">The practical question for a target is not the average but how many patients clear a threshold. FCRL2's curve falls away early: about three-quarters exceed 10 TPM, fewer than half exceed 50, and only {f['pct_gt100']:.0f}% exceed 100 TPM — a level essentially every patient reaches for BCMA. N = {Q['n_base']:,} patients.</p>
{legend(list(zip(['FCRL2','FCRL5','GPRC5D','CD38','TNFRSF17 (BCMA)'],SER)))}
{c2()}
{details('Table view — distribution statistics',tbl_land)}
</div>

<div class="card">
<h4>The same cut-off curve across the whole FCRL family</h4>
<p class="cap">Only FCRL5 and FCRL2 clear meaningful thresholds at all; the rest of the family is undetectable as a target. N = {Q['n_base']:,} patients, 6 genes.</p>
{legend(list(zip(FAM,SER)))}
{c2('fcrl_threshold_sweep', pal=SER)}
{details('Table view — FCRL family, share above each cut-off',tbl(
 ['Gene']+FAMCUTS,
 [[g]+[f"{v:.1f}%" for v in vals] for g,vals in R['fcrl_threshold_sweep']['data'].items()]))}
</div>

<div class="note"><strong>Read this as relative, not absolute.</strong> TPM is transcript abundance, not surface protein density, and the TPM-to-epitope relationship differs per gene. A 5-fold lower transcript level does not by itself disqualify a target — BCMA is a low-density antigen with highly effective therapeutics — but the <em>within-target</em> spread across patients does translate fairly directly into heterogeneity of antigen availability.</div>

<p class="eyebrow">Stratification</p>
<h2>Expression across clinical, transcriptional and genomic groups</h2>
<p>{R['n_tests']} annotated variables were tested against log₂ FCRL2 (Kruskal–Wallis or Mann–Whitney, Benjamini–Hochberg FDR across all {R['n_tests']} tests). Molecular and genomic subtype dominate; conventional clinical staging contributes little.</p>

<div class="card">
<h4>What predicts FCRL2 expression</h4>
<p class="cap">Bars are −log₁₀ of the FDR-adjusted q-value; colour marks the annotation domain; the exact domain of every variable is in the table below. Everything right of the FDR-0.05 rule is significant. The top five bars are all subtype or karyotype variables. N = {Q['n_base']:,} patients; {R['n_tests']} variables tested.</p>
{legend([('Transcriptional subtype','var(--s1)'),('Genomic / cytogenetic','var(--s2)'),('Clinical & treatment','var(--s3)')])}
{c5()}
{details(f'Table view — all {R["n_tests"]} tests',tbl_groups)}
</div>

<h3>Skerget refined RNA subtypes</h3>
<p>The twelve-class RNA taxonomy from Skerget et al. gives the sharpest resolution of any annotation in the dataset, and it separates FCRL2 across a <span class="kv">12-fold</span> range of medians (q = {gt['Skerget RNA subtype']['q']:.1e}, n = {gt['Skerget RNA subtype']['n']}). The three HP classes occupy the bottom of the ranking; the CD2 classes and MAF sit at the top.</p>
<div class="card">
<h4>FCRL2 by Skerget RNA subtype</h4>
<p class="cap">Each dot is one patient, ordered by median. {nlab(R['skerget_points'],R['skerget_order'])}. Note that "Low purity" is a technical class in this taxonomy, not a biological subtype.</p>
{boxstrip(R['skerget_points'],R['skerget_order'],None,W=560,H=400)}
{pairwise_wilcoxon(R['skerget_points'],R['skerget_order'])}
</div>
<div class="card">
<h4>FCRL2 by Skerget copy-number subtype</h4>
<p class="cap">The same signal seen through the CNA taxonomy (q = {gt['Skerget CNA subtype']['q']:.1e}): +1q/−13 and diploid classes high, every HP class low. {nlab(R['cna_points'],R['cna_order'])}.</p>
{boxstrip(R['cna_points'],R['cna_order'],None,W=580,H=390)}
{pairwise_wilcoxon(R['cna_points'],R['cna_order'])}
</div>

<h3>Blueprint NMF archetypes and UAMS classes</h3>
<p>The internally derived NMF archetypes reproduce the same structure independently (q = {gt['Blueprint NMF archetype']['q']:.1e}): MM1 is the highest-FCRL2 archetype at {gt['Blueprint NMF archetype']['levels'][0]['median_tpm']:.0f} TPM and MM4 the lowest at {gt['Blueprint NMF archetype']['levels'][3]['median_tpm']:.0f} TPM, a 7-fold span. In the UAMS/Zhan scheme the maximum is CD2 and the minimum is HP.</p>
<div class="two">
<div class="card">
<h4>FCRL2 by Blueprint NMF archetype</h4>
<p class="cap">Ambiguously assigned samples excluded. {nlab(R['arch_points'],['MM1','MM2','MM3','MM4','MM5'])}.</p>
{boxstrip(R['arch_points'],['MM1','MM2','MM3','MM4','MM5'],None,W=380,H=360)}
{pairwise_wilcoxon(R['arch_points'],['MM1','MM2','MM3','MM4','MM5'])}
</div>
<div class="card">
<h4>FCRL2 by UAMS/Zhan subtype</h4>
<p class="cap">{nlab(R['subtype_points'],['CD1','CD2','HP','LB','MF','MS','PR'])}.</p>
{boxstrip(R['subtype_points'],['CD1','CD2','HP','LB','MF','MS','PR'],None,W=430,H=360)}
{pairwise_wilcoxon(R['subtype_points'],['CD1','CD2','HP','LB','MF','MS','PR'])}
</div>
</div>

<h3>Proliferative program</h3>
<p>The <code>Prolif_inferred</code> annotation splits patients by whether the proliferative transcriptional program is active. It is one of the {R['n_tests']} variables in the corrected family above; these panels show it directly.</p>
<div class="two">
<div class="card">
<h4>FCRL2 by proliferative status</h4>
<p class="cap">Each dot is one patient. Medians {PR['genes']['FCRL2']['nonprol_med']:.1f} vs {PR['genes']['FCRL2']['prol_med']:.1f} CPM, {PR['genes']['FCRL2']['log2fc']:+.2f} log₂, rank-biserial r = {PR['genes']['FCRL2']['rbc']:+.2f}, Mann–Whitney p = {pv(PR['genes']['FCRL2']['p'])} (FDR q = {gt['Proliferative program']['q']:.1e}). N = {PR['n_nonprol']+PR['n_prol']:,} ({PR['n_nonprol']:,} non-proliferative, {PR['n_prol']:,} proliferative).</p>
{boxstrip({'Non-proliferative':PR['nonprol_pts'],'Proliferative':PR['prol_pts']},['Non-proliferative','Proliferative'],None,W=300,H=350)}
{pairwise_wilcoxon({'Non-proliferative':PR['nonprol_pts'],'Proliferative':PR['prol_pts']},['Non-proliferative','Proliferative'])}
</div>
<div class="card">
<h4>All five targets, by proliferative status</h4>
<p class="cap">Each row connects the two group medians for one target; the value is the log₂ difference (proliferative − non-proliferative). ns = p ≥ 0.05. N = {PR['n_nonprol']+PR['n_prol']:,}.</p>
{legend([('Non-proliferative','var(--s1)'),('Proliferative','var(--s2)')])}
{hrd_dumbbell('prolif','nonprol_med','prol_med')}
{details('Table view — proliferation effect per target',tbl(['Target','Non-proliferative median (CPM)','Proliferative median (CPM)','log₂ fold-change','Rank-biserial r','Mann–Whitney p'],
 [[g,fm(d['nonprol_med'],0),fm(d['prol_med'],0),f"{d['log2fc']:+.2f}",f"{d['rbc']:+.2f}",pv(d['p'])]
  for g,d in sorted(PR['genes'].items(),key=lambda kv:kv[1]['log2fc'])]))}
</div>
</div>

<div class="note">FCRL2's separation by proliferative status ({PR['genes']['FCRL2']['log2fc']:+.2f} log₂) is several times larger than any comparator's, and GPRC5D and BCMA show no significant difference. Note this axis is not independent of ploidy — proliferative disease is enriched among non-hyperdiploid patients — and under TPM part of this gap was a compositional artefact of ribosomal/translational genes dominating proliferative libraries. These panels use TMM, where that artefact is absent (see the co-expression section).</div>

<div class="card">
<h4>FCRL2 by HP status and proliferative status jointly</h4>
<p class="cap">The two factors cross-stratified into four cells, so the proliferation effect can be read <em>within</em> each ploidy group. Kruskal–Wallis p = {HX['kw_p']:.1e} across the four cells. Patients without a ploidy call are excluded. N = {sum(HX['n'].values()):,} — cell sizes {', '.join(f"{k} {HX['n'][k]}" for k in HX['order'])}.</p>
{boxstrip(HX['points'],HX['order'],None,W=470,H=380)}
{pairwise_wilcoxon(HX['points'],HX['order'])}
{details('Table view — cell medians',tbl(['HP status · proliferative status','n','Median FCRL2 (CPM)'],
 [[k,f"{HX['n'][k]:,}",fm(HX['median'][k])] for k in HX['order']]))}
</div>

<p>Both factors contribute independently. Fitting them together on log₂ FCRL2 (n = {HX['ols_n']:,}) gives HP {HX['ols'][0]['coef']:+.2f} log₂ (p = {pv(HX['ols'][0]['p'])}) and proliferative program {HX['ols'][1]['coef']:+.2f} log₂ (p = {pv(HX['ols'][1]['p'])}), with ploidy carrying roughly {abs(HX['ols'][0]['coef']/HX['ols'][1]['coef']):.1f}× the weight. The interaction term is not significant (coefficient {HX['interaction']['coef']:+.2f}, p = {HX['interaction']['p']:.3f}), so the proliferation effect is not demonstrably different in size between the two ploidy groups.</p>

<p>Within each stratum separately: among non-HP patients FCRL2 falls from {HX['within'][0]['nonprol_med']:.1f} to {HX['within'][0]['prol_med']:.1f} CPM with the proliferative program ({HX['within'][0]['log2fc']:+.2f} log₂, p = {pv(HX['within'][0]['p'])}, n = {HX['within'][0]['n_nonprol']}/{HX['within'][0]['n_prol']}), and among HP patients from {HX['within'][1]['nonprol_med']:.1f} to {HX['within'][1]['prol_med']:.1f} CPM ({HX['within'][1]['log2fc']:+.2f} log₂, p = {pv(HX['within'][1]['p'])}, n = {HX['within'][1]['n_nonprol']}/{HX['within'][1]['n_prol']}).</p>

<div class="note"><strong>This behaves differently from 1q21 gain.</strong> The 1q effect vanished entirely on a hyperdiploid background, which marked it as confounding rather than an independent axis. Proliferation remains significant inside <em>both</em> ploidy strata, so it carries information about FCRL2 beyond what ploidy already gives. The practical consequence is that the highest-FCRL2 group in the cohort is non-HP <em>and</em> non-proliferative ({HX['median'][HX['order'][0]]:.0f} CPM), roughly {HX['median'][HX['order'][0]]/HX['median'][HX['order'][3]]:.0f}× the HP-and-proliferative group ({HX['median'][HX['order'][3]]:.0f} CPM). Note the non-HP · proliferative cell holds only {HX['n']['non-HP · prolif']} patients, so its median is the least stable of the four.</div>

<div class="card">
<h4>FCRL2 by HP status, proliferative status and 1q21 jointly</h4>
<p class="cap">All three factors crossed into eight cells, ordered HP → proliferative → 1q21. Kruskal–Wallis p = {H3['kw_p']:.1e}. Every cell clears the n ≥ {H3['min_n']} minimum. Patients without a ploidy or 1q21 call are excluded. N = {H3['n_total']:,}; cell sizes {', '.join(str(H3['n'][k]) for k in H3['order'])} in plot order.</p>
{boxstrip(H3['points'],H3['order'],None,W=680,H=430)}
{pairwise_wilcoxon(H3['points'],H3['order'])}
{details('Table view — cell medians',tbl(['HP · proliferative · 1q21','n','Median FCRL2 (CPM)'],
 [[k,f"{H3['n'][k]:,}",fm(H3['median'][k])] for k in H3['order']]))}
</div>

<p>Fitting all three together on log₂ FCRL2 (n = {H3['ols_n']:,}): HP {H3['ols'][0]['coef']:+.2f} log₂ (p = {pv(H3['ols'][0]['p'])}), proliferative program {H3['ols'][1]['coef']:+.2f} (p = {pv(H3['ols'][1]['p'])}), 1q21 gain {H3['ols'][2]['coef']:+.2f} (p = {pv(H3['ols'][2]['p'])}). Each remains significant with the other two held constant, and the two chromosomal factors pull in opposite directions — hyperdiploidy down, 1q21 gain up.</p>

<div class="note"><strong>The 1q21 effect is confined to non-HP disease, and this panel shows why the earlier stratified result looked the way it did.</strong> Among non-HP patients 1q21 gain raises FCRL2 in both proliferative states ({H3['median']['non-HP · non-prolif · 1q neutral']:.0f} → {H3['median']['non-HP · non-prolif · 1q gain']:.0f} CPM when non-proliferative, {H3['median']['non-HP · prolif · 1q neutral']:.0f} → {H3['median']['non-HP · prolif · 1q gain']:.0f} when proliferative). Among HP patients it does nothing or slightly reverses ({H3['median']['HP · non-prolif · 1q neutral']:.0f} → {H3['median']['HP · non-prolif · 1q gain']:.0f} and {H3['median']['HP · prolif · 1q neutral']:.0f} → {H3['median']['HP · prolif · 1q gain']:.0f}). The highest-FCRL2 cell in the whole cohort is <strong>non-HP, non-proliferative, 1q21-gained at {H3['median']['non-HP · non-prolif · 1q gain']:.0f} CPM</strong> — roughly {H3['median']['non-HP · non-prolif · 1q gain']/H3['median']['HP · prolif · 1q gain']:.0f}× the lowest cell. The two proliferative non-HP cells hold only {H3['n']['non-HP · prolif · 1q neutral']} and {H3['n']['non-HP · prolif · 1q gain']} patients, so their medians are the least stable of the eight.</div>

<h3>Clinical variables</h3>
<p>Only ISS stage reached significance among clinical variables, and the effect is small: median FCRL2 falls from <span class="kv">{gt['ISS stage']['levels'][0]['median_tpm']:.0f} TPM</span> in ISS I to <span class="kv">{gt['ISS stage']['levels'][2]['median_tpm']:.0f} TPM</span> in ISS III (q = {gt['ISS stage']['q']:.3f}). Sex, age band, ECOG status, IMWG risk class, first-line therapy class, transplant receipt and best response to first-line therapy were all non-significant after correction. Cytogenetic high risk was associated with <em>higher</em> FCRL2 ({gt['Cytogenetic high risk']['levels'][1]['median_tpm']:.0f} vs {gt['Cytogenetic high risk']['levels'][0]['median_tpm']:.0f} TPM), which follows from the t(4;14)/t(14;16)/t(14;20) composition of that category rather than an independent risk effect.</p>

<p class="eyebrow">Ploidy</p>
<h2>HP versus non-HP myeloma</h2>
<p class="note" style="margin-top:0"><strong>HP</strong> = hyperdiploid (≥2 gained odd chromosomes, from the CoMMpass <code>Hyperdiploid_Call</code>); <strong>non-HP</strong> = not hyperdiploid.</p>
<p>HP status is the single strongest binary discriminator of FCRL2 in the cohort, and the effect is <strong>specific to FCRL2</strong> rather than a general property of HP transcriptomes.</p>

<div class="card">
<h4>FCRL2 by HP status</h4>
<p class="cap">Direct two-group comparison. Each dot is one patient; box = IQR, line = median, whiskers = 5th–95th percentile. Bracket is a two-sided Wilcoxon rank-sum test. Medians {HR['genes']['FCRL2']['nhrd_med']:.1f} vs {HR['genes']['FCRL2']['hrd_med']:.1f} CPM, {HR['genes']['FCRL2']['log2fc']:+.2f} log₂, rank-biserial r = {HR['genes']['FCRL2']['rbc']:+.2f}, p = {pv(HR['genes']['FCRL2']['p'])}. N = {HR['n_nhrd']+HR['n_hrd']:,} ({HR['n_nhrd']:,} non-HP, {HR['n_hrd']:,} HP).</p>
{boxstrip({'non-HP':HR['nhrd_pts'],'HP':HR['hrd_pts']},['non-HP','HP'],None,W=300,H=350)}
{pairwise_wilcoxon({'non-HP':HR['nhrd_pts'],'HP':HR['hrd_pts']},['non-HP','HP'])}
</div>

<div class="card">
<h4>All five targets, HP vs non-HP</h4>
<p class="cap">Each row connects the two group medians for one target; the gap is the effect. N = {HR['n_nhrd']+HR['n_hrd']:,} patients with a ploidy call. FCRL2's separation ({HR['genes']['FCRL2']['log2fc']:+.2f} log₂) is four times that of the next-largest target, while GPRC5D and BCMA show no significant difference at all. n = {HR['n_nhrd']} non-HP, {HR['n_hrd']} HP.</p>
{legend([('non-HP','var(--s1)'),('HP','var(--s2)')])}
{hrd_dumbbell()}
{details('Table view — HP status effect per target',tbl_hrd)}
</div>

<p>Only {HR['genes']['FCRL2']['hrd_pos']:.0f}% of HP patients carry FCRL2 above 50 TPM, versus {HR['genes']['FCRL2']['nhrd_pos']:.0f}% of non-HP patients. Since HP status accounts for a little over half of the genotyped cohort, this one lesion explains most of the cohort-wide "half the patients are negative" picture.</p>

<div class="card">
<h4>FCRL2 declines with each additional trisomy</h4>
<p class="cap">Patients binned by how many of the eight odd chromosomes (3, 5, 7, 9, 11, 15, 19, 21) are gained. The gradient is monotonic across all four bins — {tri['levels'][0]['median_tpm']:.0f} → {tri['levels'][1]['median_tpm']:.0f} → {tri['levels'][2]['median_tpm']:.0f} → {tri['levels'][3]['median_tpm']:.0f} TPM (Kruskal–Wallis p = {tri['p']:.0e}). N = {tri['n']:,} patients. This is a follow-up analysis of the HP status result, so it is reported outside the {R['n_tests']}-test FDR family.</p>
{boxstrip(R['trisomy_points'],['0','1-2','3-4','5+'],None,W=340,H=350)}
{pairwise_wilcoxon(R['trisomy_points'],['0','1-2','3-4','5+'])}
{details('Table view — FCRL2 by trisomy count',tbl_tri)}
</div>

<p>A dose–response of this shape argues the association is structural rather than incidental to some co-occurring subtype label: FCRL2 sits on chromosome 1q23.1, which is <em>not</em> one of the HP trisomies, so this is not a gene-dosage effect but a difference in the transcriptional program of HP disease (1q copy number is examined separately below). Practically, it means ploidy status — routinely available — is a usable first-pass screen for FCRL2 eligibility.</p>

<div class="card">
<h4>FCRL2 positivity by primary cytogenetic lesion</h4>
<p class="cap">Proportion of each group above the {R['cyto_tpm_cut']:.0f} TPM positivity cut, with the group's median FCRL2 beside it. <strong>This section is in TPM</strong>; the cut is FCRL2's bimodal boundary on the TPM scale. Group sizes under each label. N = {[c['n'] for c in R['cyto_positivity'] if c['group']=='All genotyped'][0]:,} genotyped patients.</p>
{c4()}
{details('Table view — FCRL2 and GPRC5D by cytogenetic group',tbl_cyto)}
</div>

<div class="card">
<h4>FCRL2 distribution within each cytogenetic group</h4>
<p class="cap">The same groups shown as distributions rather than one positivity rate. Each dot is a patient; brackets are two-sided Wilcoxon rank-sum between neighbouring groups (unadjusted). Because the groups overlap, these tests are descriptive rather than a partition of the cohort. N = {sum(len(v) for v in R['cyto_points'].values()):,} group memberships across {[c['n'] for c in R['cyto_positivity'] if c['group']=='All genotyped'][0]:,} patients.</p>
{boxstrip(R['cyto_points_tpm'],R['cyto_order'],None,W=680,H=400,title_unit='TPM')}
{pairwise_wilcoxon(R['cyto_points_tpm'],R['cyto_order'])}
</div>

<div class="card">
<h4>FCRL2 by cytogenetic group, lesions disentangled</h4>
<p class="cap">The same lesions, but each patient counted once. The first groups are patients carrying <strong>that lesion alone</strong>; then the three common co-occurring pairs; then the cohort reference. Patients with any other combination, and those with none of the five, are excluded from the lesion groups ({R['cyto_clean_excluded']} patients) though they remain in "All genotyped". Clean groups ordered by median. Unit: log1p(TPM); positivity cut {R['cyto_tpm_cut']:.0f} TPM. N = {[d['n'] for d in R['cyto_clean'] if d['group']=='All genotyped'][0]:,} genotyped.</p>
{boxstrip(R['cyto_clean_points'],R['cyto_clean_order'],None,W=760,H=430,title_unit='TPM')}
{pairwise_wilcoxon(R['cyto_clean_points'],R['cyto_clean_order'])}
{details('Table view — disentangled groups',tbl(['Group','n','Median FCRL2 (TPM)','% &gt;26 TPM'],
 [[d['group'],f"{d['n']:,}",fm(d['med_tpm']),f"{d['pct_pos_tpm']:.1f}%"] for d in R['cyto_clean']]))}
</div>

<div class="note"><strong>MYC translocation is almost never the only lesion.</strong> Just {[d['n'] for d in R['cyto_clean'] if d['group']=='MYC tx only'][0]} of the {[c['n'] for c in R['cyto_positivity'] if c['group']=='MYC translocation'][0]} MYC-translocated patients carry it alone — below the n ≥ 8 minimum used elsewhere in this report, so that box is shown for completeness but its median should not be relied on. {[d['n'] for d in R['cyto_clean'] if d['group']=='HP · MYC tx'][0]} of them are also hyperdiploid. The low FCRL2 of the pooled MYC group in the previous figure is therefore largely the hyperdiploid effect: HP-and-MYC sits at {[d['med_tpm'] for d in R['cyto_clean'] if d['group']=='HP · MYC tx'][0]:.0f} TPM, close to HP alone at {[d['med_tpm'] for d in R['cyto_clean'] if d['group']=='HP only'][0]:.0f} TPM.<br><br>Read the other way, the translocation groups hold up once cleaned: t(11;14) alone reaches {[d['med_tpm'] for d in R['cyto_clean'] if d['group']=='t(11;14) only'][0]:.0f} TPM and t(4;14) alone {[d['med_tpm'] for d in R['cyto_clean'] if d['group']=='t(4;14) only'][0]:.0f} TPM, both above their pooled values. Adding hyperdiploidy pulls them down sharply — t(4;14) with HP falls to {[d['med_tpm'] for d in R['cyto_clean'] if d['group']=='t(4;14) · HP'][0]:.0f} TPM — which is the same ploidy-dominates pattern seen throughout this report.</div>

<div class="meth-note">
<p><strong>What the median is, and in what unit.</strong> The median across <em>all</em> patients in the group, not only the positive ones — a group can sit below the cut while a substantial minority are above it. <strong>This section reports TPM</strong>, so the numbers are directly comparable with TPM values quoted elsewhere in the literature. The positivity cut is {R['cyto_tpm_cut']:.0f} TPM, FCRL2's bimodal boundary on the TPM scale (the equivalent cut on the TMM-CPM scale used by the other between-patient panels is 38 CPM, and the two classify a near-identical share of the cohort as positive). CPM values for the same groups are in the table above.</p>
<p><strong>Where the labels come from.</strong> All calls are from <code>ann_public_mmrf_paper_2024.csv</code> and are <strong>sequencing-derived, not FISH</strong>. The translocation calls (<code>CCND1_Tx_Call</code>, <code>WHSC1_Tx_Call</code>, <code>MAF_Tx_Call</code>, <code>MAFB_Tx_Call</code>, <code>MYC_Tx_Call</code>) come from <strong>whole-genome structural-variant detection</strong>: their missing values coincide exactly with <code>WGS_STR_Release = 0</code> (139 samples). <code>Hyperdiploid_Call</code> comes from <strong>whole-genome copy number</strong>, its missing values matching <code>WGS_CNA_Release = 0</code> (119 samples). This annotation contains no FISH columns; the only orthogonal ploidy measure present is <code>Flow_DNA_Index</code>, which is not used here.</p>
<p><strong>How the groups were defined.</strong> Each is the corresponding call equal to 1 — t(11;14) = <code>CCND1_Tx_Call</code>, t(4;14) = <code>WHSC1_Tx_Call</code>, t(14;16)/t(14;20) = <code>MAF_Tx_Call</code> <em>or</em> <code>MAFB_Tx_Call</code>, HP = <code>Hyperdiploid_Call</code>, MYC translocation = <code>MYC_Tx_Call</code>. <strong>The groups are not mutually exclusive</strong>: a patient carrying both t(4;14) and a MYC translocation is counted in both. "All genotyped" is every patient with a hyperdiploidy call and serves as the cohort reference.</p>
</div>

<p class="eyebrow">1q status</p>
<h2>1q21 gain and amplification</h2>
<p>FCRL2 sits at <strong>chr1:157.75 Mb (1q23.1)</strong>, inside the FCRL cluster on the long arm of chromosome 1 — as does FCRL5 (1q23.1), while GPRC5D (12p13.3), CD38 (4p15.32) and BCMA (16p13.13) are elsewhere in the genome. Gain of 1q is therefore both a clinical risk marker and a potential gene-dosage effect for FCRL2, and the two need separating.</p>

<div class="card">
<h4>FCRL2 by 1q21 copy number</h4>
<p class="cap">N = {sum(Q1['n'].values()):,} patients with a 1q21 call. Three states from the CoMMpass copy-number calls: neutral (n = {Q1['n']['Neutral']}), gain to three copies (n = {Q1['n']['Gain (3 copies)']}), and amplification to four or more (n = {Q1['n']['Amplification (≥4)']}). Median rises {Q1['genes'][0]['Neutral'] if False else ''}{[d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['Neutral']:.0f} → {[d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['Gain (3 copies)']:.0f} → {[d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['Amplification (≥4)']:.0f} TPM, with the step concentrated at true amplification (trend ρ = {[d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['trend_rho']:.2f}, p = {pv([d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['trend_p'])}).</p>
{boxstrip(Q1['points'],Q1['order'],None,W=330,H=350)}
{pairwise_wilcoxon(Q1['points'],Q1['order'])}
</div>

<p>Taken at face value that looks like dosage. The control genes say otherwise.</p>

<div class="card">
<h4>Effect of 1q21 gain on every target, plus four 1q dosage controls</h4>
<p class="cap">Bars are the log₂ difference between 1q21-gained and 1q21-neutral patients. Orange = the gene lies on 1q; blue = it does not. If this were pure gene dosage, every orange bar would exceed every blue one. N = {sum(Q1['n'].values()):,} patients.</p>
{legend([('Gene on chromosome 1q','var(--s2)'),('Gene elsewhere in the genome','var(--s1)')])}
{q1_effect()}
</div>

<p class="lead">It is not dosage. The four canonical 1q genes behave as expected — CKS1B (1q21.3) {[d for d in Q1['genes'] if d['gene']=='CKS1B'][0]['log2fc']:+.2f} log₂, CD46 {[d for d in Q1['genes'] if d['gene']=='CD46'][0]['log2fc']:+.2f}, MCL1 {[d for d in Q1['genes'] if d['gene']=='MCL1'][0]['log2fc']:+.2f} — but <strong>GPRC5D, which is on chromosome 12, moves more than any of them</strong> ({[d for d in Q1['genes'] if d['gene']=='GPRC5D'][0]['log2fc']:+.2f} log₂), and FCRL2's own shift ({[d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['log2fc']:+.2f}) is smaller than every 1q21 control. What the 1q comparison is mostly picking up is that 1q gain co-segregates with non-HP, translocation-driven disease — the same axis that drives FCRL2 in the first place.</p>

<div class="card">
<h4>Stratifying by ploidy separates the two effects</h4>
<p class="cap">FCRL2 by 1q21 status within each ploidy stratum. The 1q effect exists only on a non-HP background; among HP patients it disappears entirely. {nlab(Q1['strat_points'],Q1['strat_order'])}.</p>
{boxstrip(Q1['strat_points'],Q1['strat_order'],None,W=430,H=380)}
{pairwise_wilcoxon(Q1['strat_points'],Q1['strat_order'])}
</div>

<p>In non-HP patients, 1q21 gain raises median FCRL2 from {Q1['strat'][0]['neut_med']:.0f} to {Q1['strat'][0]['gain_med']:.0f} TPM ({Q1['strat'][0]['log2fc']:+.2f} log₂, p = {pv(Q1['strat'][0]['p'])}). In HP patients it does nothing at all ({Q1['strat'][1]['neut_med']:.0f} vs {Q1['strat'][1]['gain_med']:.0f} TPM, p = {pv(Q1['strat'][1]['p'])}). Fitting both factors together on log₂ FCRL2 (n = {Q1['ols_n']}) gives HP status {Q1['ols'][1]['coef']:+.2f} log₂ (p = {pv(Q1['ols'][1]['p'])}) and 1q21 gain {Q1['ols'][0]['coef']:+.2f} log₂ (p = {pv(Q1['ols'][0]['p'])}) — both independently significant, but ploidy carries roughly three times the weight.</p>

<div class="note"><strong>Practical read.</strong> 1q21 status is a genuine but second-order modifier of FCRL2, useful only within non-HP disease. The subgroup it defines is a favourable one for this target — non-HP patients with 1q21 gain reach a median of {Q1['strat'][0]['gain_med']:.0f} TPM, the highest of any group in this report — but 1q gain should not be used as a selection criterion on its own, because in HP patients it carries no information about FCRL2 at all.</div>

<div class="card">
<h4>All targets by 1q21 copy-number state</h4>
<p class="cap">Median TPM. Genomic location shown for each; note that the other 1q23 target, FCRL5, also responds weakly relative to the 1q21 controls.</p>
{tbl(['Target','Cytoband','1q21 neutral (CPM)','Gain, 3 copies','Amplification, ≥4','log₂ FC (gained vs neutral)','Mann–Whitney p'],
 [[d['gene'],d['band'],fm(d['Neutral'],0),fm(d['Gain (3 copies)'],0),fm(d['Amplification (≥4)'],0),f"{d['log2fc']:+.2f}",pv(d['p'])]
  for d in sorted(Q1['genes'],key=lambda x:-x['log2fc'])])}
</div>

<p class="eyebrow">Complementarity</p>
<h2>Relationship to the established target set</h2>
<p>For a target to add value it has to be expressed where the incumbents are not. Two features matter: correlation structure, and whether the subtype gradients point in the same direction.</p>

<div class="two">
<div class="card">
<h4>FCRL2 vs GPRC5D</h4>
<p class="cap">Spearman ρ = {[d['rho'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','GPRC5D'])][0]:.2f} — no meaningful relationship. Points coloured by HP status. N = {Q['n_base']:,} patients.</p>
{legend([('HP','var(--s2)'),('non-HP','var(--s1)')])}
{scat('scatter_fcrl2_gprc5d','GPRC5D, log1p(TMM-CPM)','GPRC5D')}
</div>
<div class="card">
<h4>FCRL2 vs FCRL5</h4>
<p class="cap">Spearman ρ = {[d['rho'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','FCRL5'])][0]:.2f} — the strongest pairwise correlation involving FCRL2, as expected for two members of the same receptor family. N = {Q['n_base']:,} patients.</p>
{legend([('HP','var(--s2)'),('non-HP','var(--s1)')])}
{scat('scatter_fcrl2_fcrl5','FCRL5, log1p(TMM-CPM)','FCRL5')}
</div>
<div class="card">
<h4>FCRL2 vs CD38</h4>
<p class="cap">Spearman ρ = {[d['rho'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','CD38'])][0]:.2f} (p = {pv([d['p'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','CD38'])][0])}). Points coloured by HP status. N = {Q['n_base']:,} patients.</p>
{legend([('HP','var(--s2)'),('non-HP','var(--s1)')])}
{scat('scatter_fcrl2_cd38','CD38, log1p(TMM-CPM)','CD38')}
</div>
</div>

<div class="card">
<h4>Median expression of all five targets by transcriptional subtype</h4>
<p class="cap">Values are median TPM; colour is scaled <em>within each row</em>, so a dark cell means "high for that target", not "high in absolute terms". Rows compare pattern, not intensity. N = {Q['n_base']:,} patients, 5 targets × 7 subtypes.</p>
{c7()}
{details('Table view — correlations between targets',tbl_corr)}
</div>

<p class="lead">The heatmap makes the complementarity concrete. In <strong>CD2</strong> — where FCRL2 peaks — GPRC5D is at its minimum, roughly a sixth of its level in the MS subtype. The same inversion holds for the NMF archetypes: MM1 has the highest FCRL2 and the lowest GPRC5D, while MM5 has the highest GPRC5D with mid-range FCRL2. Within t(11;14), {R['cyto_positivity'][0]['pct_pos']:.0f}% of patients exceed 50 TPM of FCRL2 while median GPRC5D is only {R['cyto_positivity'][0]['gprc5d_med']:.0f} TPM — the lowest of any cytogenetic group examined.</p>

<div class="card">
<h4>Positivity rate by subtype: FCRL2 vs GPRC5D</h4>
<p class="cap">Percentage of patients above the 38 CPM cut in each UAMS class.</p>
{tbl_subpos}
</div>

<p class="eyebrow">Stability over time</p>
<h2>Longitudinal trajectories</h2>
<p>{R['n_traj']} patients have at least two sequenced CD138⁺ biopsies. These are treatment-exposed intervals, not FCRL2-directed therapy, so they measure natural drift under standard care — the relevant question being whether a baseline measurement still describes the tumour at relapse.</p>

<div class="two">
<div class="card">
<h4>FCRL2 across serial biopsies</h4>
<p class="cap">One line per patient. Orange = fell ≥2-fold, blue = rose ≥2-fold, grey = stable within 2-fold. The rule marks the 38 CPM reference used throughout this report. N = {R['n_traj']} patients with ≥2 biopsies.</p>
{legend([('Fell ≥2-fold','var(--s2)'),('Within 2-fold','var(--grey)'),('Rose ≥2-fold','var(--s1)')])}
{traj('FCRL2')}
</div>
<div class="card">
<h4>FCRL5 across serial biopsies</h4>
<p class="cap">Same patients, same scale. FCRL5's trajectories are visibly tighter — it starts higher and moves less. N = {R['n_traj']} patients.</p>
{legend([('Fell ≥2-fold','var(--s2)'),('Within 2-fold','var(--grey)'),('Rose ≥2-fold','var(--s1)')])}
{traj('FCRL5')}
</div>
</div>

<div class="card">
<h4>How much movement, and in which direction</h4>
<p class="cap">Share of patients whose last biopsy differs from their first by at least two-fold. N = {R['n_traj']} patients.</p>
{traj_summary()}
{details('Table view — paired first-to-last comparison',tbl_traj)}
</div>

<p>Both antigens drift down slightly and significantly at the group level — FCRL2 by {TR['FCRL2']['med_log2fc']:+.2f} log₂ (p = {pv(TR['FCRL2']['p'])}) and FCRL5 by {TR['FCRL5']['med_log2fc']:+.2f} log₂ (p = {pv(TR['FCRL5']['p'])}) — but the group medians hide the more relevant fact, which is the spread of individual trajectories. <strong>{TR['FCRL2']['pct_2fold_down']:.0f}% of patients lose at least half their FCRL2</strong> between first and last biopsy, against {TR['FCRL5']['pct_2fold_down']:.0f}% for FCRL5; {TR['FCRL2']['pct_2fold_up']:.0f}% gain at least two-fold. Most consequentially, {TR['FCRL2']['cross_lo_hi']:.0f}% of patients cross from above 38 CPM to below it, versus {TR['FCRL5']['cross_lo_hi']:.0f}% for FCRL5. A baseline FCRL2 measurement is therefore a reasonable but not a durable guide — roughly one patient in nine would be reclassified at re-biopsy. GPRC5D and CD38 showed no significant group-level change.</p>

<p class="eyebrow">Target properties</p>
<h2>Other target-relevant characteristics</h2>

<h3>Is the signal real, or sorting contamination?</h3>
<p>FCRL2 is a B-lineage receptor, so an obvious concern is that FCRL2-high samples simply carry more contaminating normal B cells. Three lines of evidence argue against that being the main driver.</p>

<div class="two">
<div class="card">
<h4>Correlation of FCRL2 with lineage and plasma-cell markers</h4>
<p class="cap">Spearman rank correlation across all {Q['n_base']} patients.</p>
{c10()}
</div>
<div class="card" style="display:flex;flex-direction:column;justify-content:center">
<h4>Three checks</h4>
<ul>
<li><strong>Tumour purity.</strong> Against exome-derived purity for {R['purity']['n']} matched patients, ρ = {R['purity']['rho']:+.3f} (p = {pv(R['purity']['p'])}) — too weak to explain a {f['p95_p05']:.0f}-fold expression range.</li>
<li><strong>T-cell and myeloid markers are flat.</strong> Generic contamination would move CD3E, LYZ and NKG7 together with FCRL2; none of them moves.</li>
<li><strong>The B-cell association is subtype biology.</strong> The one strong lineage correlation is MS4A1/CD20 (ρ = {R['fcrl2_ms4a1']['rho']:+.2f}), and CD20 positivity defines the CD2 subtype and t(11;14) myeloma — exactly the groups with the highest FCRL2. CD19 is <em>negatively</em> correlated, which a normal-B-cell contaminant would not produce.</li>
</ul>
</div>
</div>

<div class="card">
<h4>FCRL2 vs MS4A1 (CD20)</h4>
<p class="cap">The association is real but loose — plenty of CD20-low patients carry high FCRL2, so FCRL2 is not simply a CD20 read-out. N = {Q['n_base']:,} patients.</p>
{legend([('HP','var(--s2)'),('non-HP','var(--s1)')])}
{scat('scatter_fcrl2_ms4a1','MS4A1 / CD20, log1p(TMM-CPM)','MS4A1')}
</div>

<h3>Prognostic neutrality</h3>
<p>Across {R['survival']['PFS']['n']} patients with follow-up, FCRL2 carried no prognostic signal: continuous Cox HR per log₂ unit was {R['survival']['PFS']['cox_hr']:.3f} for PFS (p = {pv(R['survival']['PFS']['cox_p'])}) and {R['survival']['OS']['cox_hr']:.3f} for OS (p = {pv(R['survival']['OS']['cox_p'])}), with flatly negative tertile log-rank tests. For a target this is favourable — selecting patients on FCRL2 does not implicitly select a prognostic subgroup — and it distinguishes FCRL2 from CD38, which showed significantly better outcomes at higher expression.</p>

<div class="two">
<div class="card">
<h4>Progression-free survival by FCRL2 tertile</h4>
<p class="cap">Log-rank p = {R['survival']['PFS']['logrank_p']:.2f} across three groups. N = {R['survival']['PFS']['n']:,} patients.</p>
{legend([(f"Low · n={R['survival']['PFS']['curves'][0]['n']} · median "+(f"{R['survival']['PFS']['curves'][0]['median']:.0f} mo" if R['survival']['PFS']['curves'][0]['median'] else 'not reached'),'var(--o1)'),(f"Middle · n={R['survival']['PFS']['curves'][1]['n']} · median "+(f"{R['survival']['PFS']['curves'][1]['median']:.0f} mo" if R['survival']['PFS']['curves'][1]['median'] else 'not reached'),'var(--s1)'),(f"High · n={R['survival']['PFS']['curves'][2]['n']} · median "+(f"{R['survival']['PFS']['curves'][2]['median']:.0f} mo" if R['survival']['PFS']['curves'][2]['median'] else 'not reached'),'var(--o3)')])}
{km('PFS')}
</div>
<div class="card">
<h4>Overall survival by FCRL2 tertile</h4>
<p class="cap">Log-rank p = {R['survival']['OS']['logrank_p']:.2f} across three groups. N = {R['survival']['OS']['n']:,} patients.</p>
{legend([(f"Low · n={R['survival']['OS']['curves'][0]['n']} · median "+(f"{R['survival']['OS']['curves'][0]['median']:.0f} mo" if R['survival']['OS']['curves'][0]['median'] else 'not reached'),'var(--o1)'),(f"Middle · n={R['survival']['OS']['curves'][1]['n']} · median "+(f"{R['survival']['OS']['curves'][1]['median']:.0f} mo" if R['survival']['OS']['curves'][1]['median'] else 'not reached'),'var(--s1)'),(f"High · n={R['survival']['OS']['curves'][2]['n']} · median "+(f"{R['survival']['OS']['curves'][2]['median']:.0f} mo" if R['survival']['OS']['curves'][2]['median'] else 'not reached'),'var(--o3)')])}
{km('OS')}
</div>
</div>
<div class="card">
<h4>Univariate Cox models for all five targets</h4>
<p class="cap">Hazard ratio per log₂ TPM increase, one baseline sample per patient. N = {R['survival']['PFS']['n']:,} patients with follow-up.</p>
{tbl_cox}
</div>

<h3>Family context</h3>
<p>Within the FCRL family, FCRL5 is by far the most abundant in myeloma, followed by FCRLA and then FCRL2. FCRL1, FCRL3, FCRL4 and FCRL6 are near-absent. Any FCRL2-directed binder therefore has to be checked for cross-reactivity against FCRL5 specifically, which is present at ~5× higher transcript level in the same cells.</p>
<div class="card">{fam}</div>

<p class="eyebrow">Co-expression</p>
<h2>What FCRL2 travels with</h2>
<p>Ranking all {Q['n_genes']:,} genes by rank correlation with FCRL2 gives a coherent positive module and a negative set that turns out to be mostly technical.</p>

<div class="card">
<h4>FCRL2 and its ten strongest positive and negative correlates</h4>
<p class="cap">Full 21 × 21 Spearman matrix, so the block structure is visible rather than just each gene's correlation with FCRL2. N = {Q['n_base']:,} patients. Red = positive, blue = negative, grey = near zero. Genes ordered FCRL2 first, then the positive set, then the negative set.</p>
{div_legend()}
{module_heat()}
{details('Table view — the twenty genes',tbl(['Gene','Spearman ρ with FCRL2','p','Median TPM','Direction'],
 [[d['gene'],f"{d['rho']:+.3f}",pv(d['p']),fm(d['med']),'positive' if d['sign']=='pos' else 'negative'] for d in X['module_rows']]))}
</div>

<p class="lead">The single strongest correlate in the transcriptome is <strong>FCRL3 (ρ = {[d for d in X['module_rows'] if d['gene']=='FCRL3'][0]['rho']:+.2f})</strong>, which sits about 45 kb from FCRL2 on 1q23.1 — the two genes are essentially co-regulated at the locus level. That is a strong internal consistency check: the top hit is the one gene you would predict from genomic position alone, which is reassuring about the signal and uninformative about biology.</p>

<div class="note"><strong>Switching to TMM removed a real artefact here.</strong> On TPM, 8 of the 10 strongest negative correlates of FCRL2 were ribosomal protein genes — a compositional effect, since ribosomal transcripts take a large and variable share of a TPM library, so anything anti-correlated with the translational program looks anti-correlated with them by construction. On TMM that count is <strong>{X['neg_ribosomal']['n']} of 10</strong>. This is the clearest single demonstration in this report that TMM is the right normalisation for between-patient work in this cohort, and it means the negative correlates listed above can be read as biology rather than discarded.</div>

<p class="eyebrow">Thresholds</p>
<h2>Is there a natural positive/negative boundary?</h2>
<p>Every "% above 50 TPM" figure in this report uses a cut-off I chose. The distribution suggests a better-motivated one.</p>

<div class="two">
<div class="card">
<h4>FCRL2 is bimodal — TMM-CPM</h4>
<p class="cap">A two-component Gaussian mixture fits substantially better than one (ΔBIC = {X['bimodal']['bic1']-X['bimodal']['bic2']:.0f}), with modes at {max(X['bimodal']['means']):.0f} and {min(X['bimodal']['means']):.0f} CPM and a boundary at {X['bimodal']['cut_tpm'][0]:.0f} CPM ({X['bimodal']['pct_above_cut']:.0f}% positive). N = {Q['n_base']:,} patients.</p>
{bimodal_hist('bimodal','TMM-CPM')}
</div>
<div class="card">
<h4>The same, on TPM</h4>
<p class="cap">The bimodality is not an artefact of the normalisation — it is just as clear on TPM (ΔBIC = {X['bimodal_tpm']['bic1']-X['bimodal_tpm']['bic2']:.0f}), with modes at {max(X['bimodal_tpm']['means']):.0f} and {min(X['bimodal_tpm']['means']):.0f} TPM and a boundary at {X['bimodal_tpm']['cut_tpm'][0]:.0f} TPM ({X['bimodal_tpm']['pct_above_cut']:.0f}% positive). N = {Q['n_base']:,} patients.</p>
{bimodal_hist('bimodal_tpm','TPM')}
</div>
</div>

<div class="two">
<div class="card" style="display:flex;flex-direction:column;justify-content:center">
<h4>What this means for patient selection</h4>
<ul>
<li>The two components sit at <strong>{max(X['bimodal']['means']):.0f} TPM</strong> ({max(X['bimodal']['weights'])*100:.0f}% of patients) and <strong>{min(X['bimodal']['means']):.0f} TPM</strong> ({min(X['bimodal']['weights'])*100:.0f}%) — a genuinely separated high and low population, not a continuum.</li>
<li>The boundary between them falls at <strong>{X['bimodal']['cut_tpm'][0]:.0f} TPM</strong>, which classifies <strong>{X['bimodal']['pct_above_cut']:.0f}%</strong> of patients as positive — consistent with the 38 CPM cut used elsewhere here.</li>
<li>Bimodality is itself the argument for FCRL2 as a selectable target: an antigen with a clean on/off split supports a companion-diagnostic strategy far better than one with a smooth unimodal spread.</li>
<li>The caveat is that this is a transcript-level split. Whether it survives at the protein level, and where a clinically actionable cut sits, needs flow cytometry.</li>
</ul>
</div>
</div>

<p class="eyebrow">Combination value</p>
<h2>Does adding FCRL2 expand the treatable population?</h2>
<p>The strategic question for a complementary target is not how many patients express it, but how many patients it reaches that the incumbents miss.</p>

<div class="card">
<h4>Population coverage, single targets and pairs</h4>
<p class="cap">Share of patients with at least one of the named targets above 50 TPM. This chart compares different genes, so it stays on TPM. N = {Q['n_base']:,} patients.</p>
{legend([('Single target','var(--s1)'),('Pair of targets','var(--s2)')])}
{coverage_chart()}
</div>

<p>Adding FCRL2 to GPRC5D lifts coverage from {[c['pct'] for c in X['coverage'] if c['set']=='GPRC5D'][0]:.1f}% to {[c['pct'] for c in X['coverage'] if c['set']=='GPRC5D + FCRL2'][0]:.1f}%. Looked at the other way: {X['rescue']['n_gprc5d_neg']} patients ({X['rescue']['pct_of_cohort']:.1f}% of the cohort) fall below 50 TPM for GPRC5D, and <strong>{X['rescue']['fcrl2_pos_among']:.0f}% of them are FCRL2-positive</strong> — a real rescue rate for a genuinely orthogonal antigen.</p>

<div class="note"><strong>But FCRL2 is not the best rescue partner on these data.</strong> Among the same GPRC5D-negative patients, {X['rescue']['fcrl5_pos_among']:.0f}% are FCRL5-positive and {X['rescue']['cd38_pos_among']:.0f}% are CD38-positive. On transcript abundance alone, an existing target covers that gap better than FCRL2 does. The argument for FCRL2 has to rest on something these numbers cannot show — a distinct epitope, a different resistance profile, or activity in patients who have already failed FCRL5- and CD38-directed therapy — rather than on coverage arithmetic.</div>

<p class="eyebrow">Secretory phenotype</p>
<h2>Immunoglobulin isotype and light chain</h2>
<p>Two further clinical annotations track FCRL2, both consistent with the subtype structure already established.</p>
<div class="two">
<div class="card">
<h4>By heavy-chain isotype</h4>
<p class="cap">IgA vs IgG, Mann–Whitney p = {pv(X['igh']['p'])}, n = {X['igh']['n']}. Other categories (IgM n = 1, IgD, non-secretory) were too small to test.</p>
{boxstrip(X['igh']['points'],[l['label'] for l in X['igh']['levels']],None,W=290,H=350)}
{pairwise_wilcoxon(X['igh']['points'],[l['label'] for l in X['igh']['levels']])}
</div>
<div class="card">
<h4>By light chain</h4>
<p class="cap">Kappa vs lambda, Mann–Whitney p = {pv(X['igl']['p'])}, n = {X['igl']['n']}.</p>
{boxstrip(X['igl']['points'],[l['label'] for l in X['igl']['levels']],None,W=290,H=350)}
{pairwise_wilcoxon(X['igl']['points'],[l['label'] for l in X['igl']['levels']])}
</div>
</div>
<p>IgA patients carry roughly twice the FCRL2 of IgG patients ({[l['median_tpm'] for l in X['igh']['levels'] if l['label']=='IgA'][0]:.0f} vs {[l['median_tpm'] for l in X['igh']['levels'] if l['label']=='IgG'][0]:.0f} TPM), and lambda-restricted disease is modestly higher than kappa ({[l['median_tpm'] for l in X['igl']['levels'] if l['label']=='Lambda'][0]:.0f} vs {[l['median_tpm'] for l in X['igl']['levels'] if l['label']=='Kappa'][0]:.0f} TPM). Neither is likely to be an independent effect — IgA myeloma is enriched for t(4;14) and lambda for t(11;14), both high-FCRL2 groups — so these are best read as further confirmation of the genotype story rather than as separate selection criteria. They were not part of the {R['n_tests']}-test FDR family.</p>

<p class="eyebrow">Assessment</p>
<h2>Interpretation and limitations</h2>
<p class="lead">FCRL2 is a plausible but conditional target. The case rests on three findings and is bounded by three caveats.</p>
<h3>What supports it</h3>
<ul>
<li><strong>A well-defined eligible population, identifiable by routine testing.</strong> About half the cohort clears the 38 CPM cut, and that half is predictable from standard cytogenetics: {R['cyto_positivity'][0]['pct_pos']:.0f}% of t(11;14) and {R['cyto_positivity'][1]['pct_pos']:.0f}% of t(4;14) patients, against {HR['genes']['FCRL2']['hrd_pos']:.0f}% of HP patients — with a clean monotonic decline by trisomy count.</li>
<li><strong>Genuine orthogonality to GPRC5D.</strong> Essentially zero correlation, and subtype gradients running in opposite directions. t(11;14) disease is simultaneously the highest-FCRL2 and lowest-GPRC5D group in the cohort.</li>
<li><strong>No prognostic confounding.</strong> Expression is unrelated to PFS or OS, so an FCRL2-selected population is not a covertly favourable or unfavourable one.</li>
</ul>
<h3>What limits it</h3>
<ul>
<li><strong>Absolute level.</strong> Even in the best subgroup the median is ~100–180 TPM, below every comparator target's cohort-wide median. Transcript is not protein, but this is a real risk for antigen-density-dependent modalities.</li>
<li><strong>Antigen stability is only moderate.</strong> {TR['FCRL2']['pct_2fold_down']:.0f}% of serially biopsied patients lost ≥2-fold and {TR['FCRL2']['cross_lo_hi']:.0f}% crossed below the 38 CPM mark under standard therapy — roughly twice the drift of FCRL5. Baseline status would need re-confirmation at later lines.</li>
<li><strong>Normal-tissue expression is not addressed here, and the data are bulk.</strong> FCRL2 is expressed on memory B cells and is a known CLL antigen; this dataset contains only CD138-selected marrow and cannot speak to on-target/off-tumour B-cell depletion, the central safety question. Bulk RNA also cannot resolve whether FCRL2 is uniform across the tumour clone or confined to a subpopulation — a distinction that matters for escape — so single-cell or flow confirmation on primary cells should precede any development decision. All associations here are observational and exploratory; the FDR correction covers the {R['n_tests']} reported group tests only.</li>
</ul>

<footer>
Source: <code>data/mmrf/processed/</code> — <code>expr_tpm_filtered.csv</code> ({Q['n_all']} samples × {Q['n_genes']:,} genes), <code>ann_filtered.csv</code>, <code>ann_inferred_wide.csv</code>, <code>ann_resp_filtered.csv</code>, <code>ann_public_mmrf_paper_2024.csv</code> (Skerget et al. subtypes, translocation and copy-number calls), and exome purity calls from <code>data/mmrf/purity_files/</code>.
Cohort: treatment-naive visit-1 biopsy only (n = {Q['n_base']} of {Q['n_all']} samples; {Q['n_dropped_no_visit1']} of the {Q['n_patients']} patients have no visit-1 sample and are excluded); the {Q['n_repeat']} remaining biopsies are used only for trajectories. Tests on log₂(TPM+1); Kruskal–Wallis for &gt;2 groups, Mann–Whitney U for 2, Benjamini–Hochberg FDR across the {R['n_tests']} reported group tests; groups with fewer than 8 patients dropped. Spearman for correlations; Wilcoxon signed-rank for paired first-vs-last biopsy; Cox proportional hazards and Kaplan–Meier via lifelines, with survival times converted from days to months at 30.44 days per month.
</footer>
</div>
<script>{JS}</script>
'''
open(S+'mmrf_fcrl2_target_report_tmm.html','w').write(H)
print('wrote',len(H))
