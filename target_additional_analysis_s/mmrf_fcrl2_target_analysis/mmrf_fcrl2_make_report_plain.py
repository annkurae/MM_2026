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

def spines(x0,x1,y0,y1,xt=None,yt=None):
    """Left + bottom spine with outward tick marks (seaborn despine look)."""
    o=[f'<line class="spine" x1="{x0:.1f}" y1="{y0:.1f}" x2="{x0:.1f}" y2="{y1:.1f}"/>',
       f'<line class="spine" x1="{x0:.1f}" y1="{y1:.1f}" x2="{x1:.1f}" y2="{y1:.1f}"/>']
    for X in (xt or []): o.append(f'<line class="tk" x1="{X:.1f}" y1="{y1:.1f}" x2="{X:.1f}" y2="{y1+4:.1f}"/>')
    for Y in (yt or []): o.append(f'<line class="tk" x1="{x0:.1f}" y1="{Y:.1f}" x2="{x0-4:.1f}" y2="{Y:.1f}"/>')
    return ''.join(o)

def stars(p):
    """Conventional significance notation: ns / * / ** / *** / ****."""
    if p<=1e-4: return '****'
    if p<=1e-3: return '***'
    if p<=1e-2: return '**'
    if p<=0.05: return '*'
    return 'ns'

# ============ C1: distribution box/whisker on log1p(TPM), linear axis ============
def c1(key='landscape', ptkey='landscape_points', highlight='FCRL2', H=290):
    rows=sorted(R[key],key=lambda d:-d['median'])
    W=430; x0,x1=92,W-40; lo,hi=-0.3,LHI
    sx=ax_log(x0,x1,lo,hi)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch" role="img" aria-label="Expression distribution">']
    for tv,tl in LTICKS:
        X=sx(tv); s.append(f'<line class="grid" x1="{X:.1f}" y1="30" x2="{X:.1f}" y2="{H-38}"/>')
        s.append(f'<text class="tick" x="{X:.1f}" y="{H-20}" text-anchor="middle">{tl}</text>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">log1p(TPM)</text>')
    band=(H-38-40)/len(rows)
    for i,d in enumerate(rows):
        y=40+band*i+band/2
        hl = d['gene']==highlight
        cls='hi' if hl else 'lo'
        a,b=sx(_m.log1p(d['q05'])),sx(_m.log1p(d['q95']))
        q1,q3=sx(_m.log1p(d['q25'])),sx(_m.log1p(d['q75']))
        md=sx(_m.log1p(d['median']))
        t=(f"{d['gene']}: median {d['median']:,.1f} TPM (log1p {_m.log1p(d['median']):.2f})"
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
    s.append('</svg>')
    return ''.join(s)

SER =['var(--s1)','var(--s2)','var(--s3)','var(--s4)','var(--s5)','var(--s6)']
SER8=SER+['var(--s7)','var(--s8)']

# ============ C2: threshold sweep, cut-offs evenly spaced (no log axis) ============
def c2(key='threshold_sweep', pal=None, H=300):
    W=430; x0,x1,y0,y1=46,W-76,20,H-46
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
    for j,(g,vals) in enumerate(data.items()):
        col=pal[j%len(pal)]
        pts=' '.join(f'{sx(i):.1f},{sy(v):.1f}' for i,v in enumerate(vals))
        s.append(f'<polyline class="ln" points="{pts}" style="stroke:{col}"/>')
        for i,(c,v) in enumerate(zip(cuts,vals)):
            s.append(f'<circle class="dot hit" cx="{sx(i):.1f}" cy="{sy(v):.1f}" r="4.5" style="fill:{col}" {tip(f"{g}: {v:.1f}% of patients above {c} TPM")}/>')
        s.append(f'<text class="endlab" x="{x1+10}" y="{sy(vals[-1])+4:.1f}">{g}</text>')
    s.append('</svg>')
    return ''.join(s)

def legend(items):
    return '<div class="lg">'+''.join(f'<span class="lgi"><i style="background:{c}"></i>{esc(n)}</span>' for n,c in items)+'</div>'

# ============ C3: FCRL2 by group — box + strip, vertical ============
def boxstrip(points, order, labels=None, title_unit='TMM-CPM', W=430, H=310, highlight=None,
             brackets=True):
    ks_all=[k for k in order if k in points and len(points[k])>0]
    # two staggered rows of brackets once the groups get tight, so labels never collide
    rows_needed = 2 if len(ks_all)>6 else 1
    band = (26 + rows_needed*17) if (brackets and len(ks_all)>1) else 26
    H = H + (band-26)
    _multi=any('·' in ((labels or {}).get(k,k)) for k in ks_all)
    H = H + (13 if _multi else 0)
    x0,x1,y0,y1=64,W-24,band,H-58-(13 if _multi else 0)
    lo,hi=LLO,LHI
    sy=lambda v: y1-(v-lo)/(hi-lo)*(y1-y0)
    n=len(order); band_w=(x1-x0)/n
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for tv,tl in LTICKS:
        Y=sy(tv); s.append(f'<line class="grid" x1="{x0}" y1="{Y:.1f}" x2="{x1}" y2="{Y:.1f}"/>')
        s.append(f'<text class="tick" x="{x0-8}" y="{Y+4:.1f}" text-anchor="end">{tl}</text>')
    s.append(spines(x0,x1,y0,y1,yt=[sy(t) for t,_ in LTICKS]))
    s.append(f'<text class="axlab" x="14" y="{(y0+y1)/2:.0f}" transform="rotate(-90 14 {(y0+y1)/2:.0f})" text-anchor="middle">FCRL2, log1p(TMM-CPM)</text>')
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
            jit=(seed/2147483648-0.5)*min(band_w*0.52,30)
            s.append(f'<circle class="pt" cx="{cx+jit:.1f}" cy="{sy(x):.1f}" r="2" style="fill:{col}"/>')
        bw=min(band_w*0.44,34)
        s.append(f'<line class="whisk hi" x1="{cx:.1f}" y1="{sy(p95):.1f}" x2="{cx:.1f}" y2="{sy(p5):.1f}" style="stroke:{col}"/>')
        s.append(f'<rect class="boxo" x="{cx-bw/2:.1f}" y="{sy(q3):.1f}" width="{bw:.1f}" height="{max(sy(q1)-sy(q3),3):.1f}" rx="4" style="stroke:{col}"/>')
        s.append(f'<line class="med2" x1="{cx-bw/2:.1f}" y1="{sy(md):.1f}" x2="{cx+bw/2:.1f}" y2="{sy(md):.1f}" style="stroke:{col}"/>')
        labels=labels or {}
        t=f"{labels.get(k,k)}: n={len(v)} · median {_m.expm1(md):.1f} CPM · IQR {_m.expm1(q1):.1f}–{_m.expm1(q3):.1f} · log1p median {md:.2f}"
        s.append(f'<rect class="hit" x="{x0+band_w*i:.1f}" y="{y0}" width="{band_w:.1f}" height="{y1-y0:.1f}" fill="transparent" {tip(t)}/>')
        lab=(labels or {}).get(k,k)
        parts=[p.strip() for p in lab.split('·')] if '·' in lab else [lab]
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
    s.append('</svg>')
    return ''.join(s)

# ============ C5: driver chart -log10 q ============
# Bars are sorted by q, so any two domains can be vertically adjacent -> all-pairs pairlist.
# Slots 1-3 are the documented all-pairs-safe set; slot 4 (yellow) beside slot 2 (orange)
# fails the normal-vision floor in both modes, so treatment shares the clinical hue.
DOM={'molecular':'var(--s1)','genomic':'var(--s2)','clinical':'var(--s3)','treatment':'var(--s3)'}
def c5():
    ts=sorted([t for t in R['group_tests']],key=lambda t:t['q'])
    W=470; H=34+len(ts)*17+32; x0,x1=196,W-46; y0=34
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
    W,H=380,380; x0,y0=52,16; SIDE=W-x0-14
    x1=x0+SIDE; y1=y0+SIDE
    lo,hi=LLO,LHI
    sx=ax_log(x0,x1,lo,hi); sy=lambda v: y1-(v-lo)/(hi-lo)*(y1-y0)
    cols={'Hyperdiploid':'var(--s2)','Non-hyperdiploid':'var(--s1)','NA':'var(--axis)'}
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
    s.append(f'<text class="axlab" x="14" y="{(y0+y1)/2:.0f}" transform="rotate(-90 14 {(y0+y1)/2:.0f})" text-anchor="middle">{ylab}</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ C7: subtype x target heatmap ============
SEQ=['var(--q1)','var(--q2)','var(--q3)','var(--q4)','var(--q5)','var(--q6)','var(--q7)']
def c7():
    m=R['multi_target']['UAMS/Zhan subtype']; order=m['order']; data=m['data']
    genes=[d['gene'] for d in R['landscape']]
    W,H=470,46+len(genes)*34+28; x0=76; cw=(W-x0-14)/len(order)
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
    d=R['survival'][ep]; W,H=400,290; x0,x1,y0,y1=48,W-20,16,H-46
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
    W=400; H=22+len(rows)*19+30; x0,x1=104,W-18; cx=(x0+x1)/2
    mx=max(abs(d['rho']) for d in rows)*1.15
    sx=lambda v: cx+v/mx*(x1-x0)/2
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for g in [-0.4,-0.2,0,0.2,0.4]:
        if abs(g)>mx: continue
        s.append(f'<line class="grid" x1="{sx(g):.1f}" y1="20" x2="{sx(g):.1f}" y2="{H-30}"/>')
        s.append(f'<text class="tick" x="{sx(g):.1f}" y="{H-14}" text-anchor="middle">{g:g}</text>')
    for i,d in enumerate(rows):
        y=18+i*19; v=d['rho']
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
    rows=sorted(P['cyto_positivity'],key=lambda d:-d['pct_pos'])
    W=470; H=28+len(rows)*30+32; x0,x1=136,W-90
    sx=lambda v: x0+v/100*(x1-x0)
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for g in range(0,101,25):
        s.append(f'<line class="grid" x1="{sx(g):.1f}" y1="20" x2="{sx(g):.1f}" y2="{H-34}"/>')
        s.append(f'<text class="tick" x="{sx(g):.1f}" y="{H-18}" text-anchor="middle">{g}%</text>')
    for i,d in enumerate(rows):
        y=30+i*40; hl = d['group']=='All genotyped'
        col='var(--grey)' if hl else 'var(--s1)'
        s.append(f'<g {tip(f"{d[chr(103)+chr(114)+chr(111)+chr(117)+chr(112)]} (n={d[chr(110)]}): {d[chr(112)+chr(99)+chr(116)+chr(95)+chr(112)+chr(111)+chr(115)]:.1f}% above 38 CPM; median FCRL2 {d[chr(109)+chr(101)+chr(100)]:.1f} CPM")} class="hit"><rect x="0" y="{y-6}" width="{W}" height="34" fill="transparent"/>')
        s.append(f'<rect class="barr" x="{x0}" y="{y}" width="{max(sx(d["pct_pos"])-x0,2):.1f}" height="20" rx="4" style="fill:{col}"/>')
        s.append(f'<text class="rlab" x="{x0-12}" y="{y+15}" text-anchor="end">{esc(d["group"])}</text>')
        s.append(f'<text class="catn" x="{x0-12}" y="{y+28}" text-anchor="end">n={d["n"]}</text>')
        s.append(f'<text class="val" x="{sx(d["pct_pos"])+8:.1f}" y="{y+15}">{d["pct_pos"]:.0f}% · med {d["med"]:.0f} TPM</text></g>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">Patients with FCRL2 above the 38 CPM cut</text>')
    s.append('</svg>')
    return ''.join(s)


# ============ NEW: HRD vs non-HRD dumbbell across targets ============
def hrd_dumbbell():
    g=R['hrd']['genes']; W,H=450,250; x0,x1=88,W-80; lo,hi=_m.log1p(10),_m.log1p(1400)
    sx=ax_log(x0,x1,lo,hi)
    order=sorted(g,key=lambda k:-g[k]['nhrd_med'])
    s=[f'<svg viewBox="0 0 {W} {H}" class="ch">']
    for tv,tl in LTICKS:
        if tv<lo-0.01 or tv>hi+0.01: continue
        s.append(f'<line class="grid" x1="{sx(tv):.1f}" y1="26" x2="{sx(tv):.1f}" y2="{H-40}"/>')
        s.append(f'<text class="tick" x="{sx(tv):.1f}" y="{H-22}" text-anchor="middle">{tl}</text>')
    s.append(f'<text class="axlab" x="{(x0+x1)/2:.0f}" y="{H-4}" text-anchor="middle">Median expression, log1p(TMM-CPM)</text>')
    band=(H-40-36)/len(order)
    for i,k in enumerate(order):
        d=g[k]; y=36+band*i+band/2
        a,b=sx(_m.log1p(d['nhrd_med'])),sx(_m.log1p(d['hrd_med']))
        sig='' if d['p']<0.05 else ' (ns)'
        t=f"{k}: non-hyperdiploid {d['nhrd_med']:,.0f} CPM vs hyperdiploid {d['hrd_med']:,.0f} CPM · {d['log2fc']:+.2f} log₂ · p = {d['p']:.1e}{sig}"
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
    d=R['trajectories'][gene]; W,H=400,300; x0,x1,y0,y1=50,W-74,16,H-44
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
    s.append(f'<text class="axlab" x="14" y="{(y0+y1)/2:.0f}" transform="rotate(-90 14 {(y0+y1)/2:.0f})" text-anchor="middle">{gene}, log1p(TMM-CPM)</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ NEW: change-magnitude summary bars ============
def traj_summary():
    W,H=430,150; x0,x1=180,W-56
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
    W=470; H=26+len(rows)*20+32; x0=158; cx=None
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
        y=20+i*20; v=d['log2fc']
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
    left=74; top=76; cell=(470-left-12)/n; H=top+n*cell+14
    s=[f'<svg viewBox="0 0 760 {H:.0f}" class="ch">']
    for j,gn in enumerate(g):
        x=left+cell*j+cell/2
        s.append(f'<text class="cat" x="{x:.1f}" y="{top-8:.1f}" transform="rotate(-55 {x:.1f} {top-8:.1f})" text-anchor="start">{esc(gn)}</text>')
    for i,gi in enumerate(g):
        y=top+cell*i
        w='650' if gi=='FCRL2' else '400'
        s.append(f'<text class="rlab" x="{left-8}" y="{y+cell*0.66:.1f}" text-anchor="end" font-weight="{w}">{esc(gi)}</text>')
        for j,gj in enumerate(g):
            v=M[i][j]; col,dark=div_col(v)
            t=f"{gi} vs {gj}: Spearman ρ = {v:+.2f}"
            s.append(f'<rect class="cell hit" x="{left+cell*j+0.8:.1f}" y="{y+0.8:.1f}" width="{cell-1.6:.1f}" height="{cell-1.6:.1f}" rx="2" style="fill:{col}" {tip(t)}/>')
    s.append('</svg>')
    return ''.join(s)
def div_legend():
    out=['<div class="lg" style="gap:0 4px;align-items:center">','<span class="lgi" style="margin-right:6px">ρ −1</span>']
    for c in reversed(POSR): out.append(f'<i style="background:{c};width:16px;height:11px;border-radius:2px;display:inline-block"></i>')
    out.append('<i style="background:var(--dmid);width:16px;height:11px;border-radius:2px;display:inline-block"></i>')
    for c in NEGR: out.append(f'<i style="background:{c};width:16px;height:11px;border-radius:2px;display:inline-block"></i>')
    out.append('<span class="lgi" style="margin-left:6px">+1</span></div>')
    return ''.join(out)

# ============ NEW: bimodality histogram ============
def bimodal_hist(key='bimodal', unit='TMM-CPM'):
    b=X[key]; cnt=b['hist']; ed=b['edges']
    W,H=400,250; x0,x1,y0,y1=44,W-16,16,H-44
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
    s.append(f'<text class="axlab" x="12" y="{(y0+y1)/2:.0f}" transform="rotate(-90 12 {(y0+y1)/2:.0f})" text-anchor="middle">Patients</text>')
    s.append('</svg>')
    return ''.join(s)

# ============ NEW: combination coverage ============
def coverage_chart():
    rows=X['coverage']; W=470; H=22+len(rows)*21+30; x0,x1=150,W-62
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
:root{color-scheme:light;
 --plane:#f2f2f2;--card:#ffffff;--text-primary:#1a1a1a;--text-secondary:#3d3d3d;--border:rgba(0,0,0,.14);
 --fig:#ffffff;--figink:#262626;--figmut:#4d4d4d;--grid:#d8d8d8;--spine:#262626;
 --s1:#4C72B0;--s2:#DD8452;--s3:#55A868;--s4:#CCB974;--s5:#DA8BC3;--s6:#937860;--s7:#8172B3;--s8:#C44E52;
 --muted:#8C8C8C;--grey:#8C8C8C;--neg:#C44E52;--axis:#262626;--surface-1:#ffffff;--series-1:#4C72B0;
 --q1:#eff3ff;--q2:#c6dbef;--q3:#9ecae1;--q4:#6baed6;--q5:#4292c6;--q6:#2171b5;--q7:#084594;
 --n1:#fee5d9;--n2:#fcbba1;--n3:#fc9272;--n4:#fb6a4a;--n5:#ef3b2c;--n6:#cb181d;--n7:#99000d;
 --dmid:#f0f0f0;--o1:#9ecae1;--o2:#4292c6;--o3:#084594;--ink-lo:#262626;--ink-hi:#ffffff;--wash:#ffffff}
@media (prefers-color-scheme:dark){:root:where(:not([data-theme="light"])){
 --plane:#161616;--card:#1e1e1e;--text-primary:#f0f0f0;--text-secondary:#c8c8c8;--border:rgba(255,255,255,.16)}}
:root[data-theme="dark"]{
 --plane:#161616;--card:#1e1e1e;--text-primary:#f0f0f0;--text-secondary:#c8c8c8;--border:rgba(255,255,255,.16)}
*{box-sizing:border-box}
body{margin:0;background:var(--plane);color:var(--text-primary);font-family:"IBM Plex Sans",system-ui,-apple-system,"Segoe UI",sans-serif;line-height:1.6;font-size:15px;-webkit-font-smoothing:antialiased}
.wrap{max-width:1000px;margin:0 auto;padding:30px 18px 60px}
header{border-bottom:1px solid var(--border);padding-bottom:14px;margin-bottom:16px}
.kicker{font-family:"DejaVu Sans",Verdana,sans-serif;font-size:11.5px;color:var(--text-secondary);letter-spacing:.02em}
h1{font-family:"DejaVu Sans",Verdana,sans-serif;font-size:23px;margin:6px 0 4px;font-weight:700;color:var(--text-primary)}
.sub{margin:0;color:var(--text-secondary);font-size:13.5px;max-width:80ch}
h2{font-family:"DejaVu Sans",Verdana,sans-serif;font-size:15px;margin:30px 0 10px;font-weight:700;
   color:var(--text-primary);border-bottom:1px solid var(--border);padding-bottom:5px}
.meth{background:var(--card);border:1px solid var(--border);padding:11px 13px;font-size:12.5px;
      color:var(--text-secondary);line-height:1.65;margin:14px 0}
.fig{background:var(--card);border:1px solid var(--border);padding:12px 12px 8px;margin:14px 0}
.cap{margin:9px auto 4px;font-size:12.5px;color:var(--text-secondary);line-height:1.55;max-width:640px}
.cap b{color:var(--text-primary)}
.note{font-size:12.5px;color:var(--text-secondary);margin:10px 0}
.two{display:grid;grid-template-columns:1fr 1fr;gap:14px}
@media(max-width:800px){.two{grid-template-columns:1fr}}
.lg{display:flex;flex-wrap:wrap;gap:4px 14px;margin:2px 0 8px;font-size:12px;color:var(--text-secondary);
    justify-content:center;font-family:"DejaVu Sans",Verdana,sans-serif}
.lgi{display:inline-flex;align-items:center;gap:5px}
.lgi i{width:11px;height:11px;display:inline-block;border:1px solid rgba(0,0,0,.3)}
.tw{overflow-x:auto;margin-top:8px}
table{border-collapse:collapse;width:100%;font-size:12px;min-width:440px;
      font-family:"DejaVu Sans",Verdana,sans-serif}
th{text-align:left;font-weight:700;color:var(--text-primary);border-bottom:1.5px solid var(--text-primary);
   padding:5px 9px 5px 0;white-space:nowrap;font-size:11.5px}
td{padding:4px 9px 4px 0;border-bottom:1px solid var(--border);color:var(--text-secondary);
   font-variant-numeric:tabular-nums}
td:first-child{color:var(--text-primary)}
details{margin-top:8px;border-top:1px solid var(--border);padding-top:6px}
summary{cursor:pointer;font-size:11.5px;color:var(--text-secondary)}
summary:focus-visible{outline:2px solid var(--s1);outline-offset:2px}
@media(prefers-reduced-motion:reduce){*{transition:none!important;animation:none!important}}
footer{margin-top:34px;border-top:1px solid var(--border);padding-top:12px;font-size:11.5px;
       color:var(--text-secondary);line-height:1.6}
code{font-family:"DejaVu Sans Mono",monospace;font-size:11px}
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
Q=R['qc']; HR=R['hrd']; TR=R['trajectories']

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
tbl_hrd=tbl(['Target','Non-hyperdiploid median (CPM)','Hyperdiploid median (CPM)','log₂ fold-change','Rank-biserial r','Mann–Whitney p'],
 [[g,fm(d['nhrd_med'],0),fm(d['hrd_med'],0),f"{d['log2fc']:+.2f}",f"{d['rbc']:+.2f}",pv(d['p'])] for g,d in sorted(HR['genes'].items(),key=lambda kv:kv[1]['log2fc'])])
tbl_traj=tbl(['Target','n patients','First-biopsy median (CPM)','Last-biopsy median (CPM)','Median paired change (log₂)','% ≥2-fold down','% ≥2-fold up','Wilcoxon p'],
 [[g,d['n'],fm(d['first_med']),fm(d['last_med']),f"{d['med_log2fc']:+.2f}",f"{d['pct_2fold_down']:.0f}%",f"{d['pct_2fold_up']:.0f}%",pv(d['p'])]
  for g,d in TR.items()])
fam=tbl(['Gene','Median TPM','IQR','95th pct'],[[d['gene'],fm(d['median']),f"{fm(d['q25'])}–{fm(d['q75'])}",fm(d['q95'])] for d in R['fcrl_family']])
tbl_cyto=tbl(['Group','n','Median FCRL2 (CPM)','% FCRL2 positive','Median GPRC5D (CPM)','% GPRC5D positive'],
 [[d['group'],d['n'],fm(d['med']),f"{d['pct_pos']:.1f}%",fm(d['gprc5d_med']),f"{d['gprc5d_pct']:.1f}%"] for d in sorted(R['cyto_positivity'],key=lambda x:-x['pct_pos'])])
sv=R['survival']
tbl_surv=tbl(['Endpoint','Tertile','n','Events','Median (months)','Log-rank p'],
 [[ep if i==0 else '',c['label'],c['n'],c['events'],
   (f"{c['median']:.1f}" if c['median'] else 'not reached'),
   (f"{sv[ep]['logrank_p']:.2f}" if i==0 else '')]
  for ep in ['PFS','OS'] for i,c in enumerate(sv[ep]['curves'])])
tri=R['trisomy']
tbl_tri=tbl(['Trisomies among chr 3,5,7,9,11,15,19,21','n','Median FCRL2 (CPM)','IQR'],
 [[l['label'],l['n'],fm(l['median_tpm']),f"{fm(l['q25'])}–{fm(l['q75'])}"] for l in tri['levels']])


FIG=[0]
def fignum():
    FIG[0]+=1; return FIG[0]
def cap(text):
    return f'<p class="cap"><b>Figure {fignum()}.</b> {text}</p>'

H=f"""<title>FCRL2 Figures (MMRF CoMMpass)</title>
<style>{CSS}</style>
<div id="tt"></div>
<div class="wrap">
<header>
<div class="kicker">MMRF CoMMpass IA21 · CD138⁺ bulk RNA-seq · treatment-naive (visit 1) · N = {Q['n_base']:,}</div>
<h1>FCRL2 expression — figures and statistics</h1>
<p class="sub">Data-only companion. Every panel states its cohort, unit, test and statistic. No interpretation.</p>
</header>

<div class="meth">
<b>Cohort.</b> Visit-1 biopsy only, one per patient, N = {Q['n_base']:,} of {Q['n_all']:,} samples
({Q['n_patients']:,} patients; {Q['n_dropped_no_visit1']} have no visit-1 sample and are excluded).
{Q['n_repeat']} later biopsies are used only in the trajectory panels (N = {R['n_traj']}).<br>
<b>Units.</b> Between-patient panels use TMM-normalised CPM (edgeR), plotted as log1p on a linear axis.
Cross-gene abundance panels use TPM, which is transcript-length normalised; these are labelled TPM.
FCRL2 positivity cut = 38 CPM.<br>
<b>Tests.</b> Kruskal–Wallis (&gt;2 groups) or Mann–Whitney U (2 groups); BH-FDR across the {R['n_tests']}
variables in Figure 5 only. On-plot brackets are two-sided Wilcoxon rank-sum between
<i>neighbouring</i> groups, unadjusted: **** p≤1e-4, *** p≤1e-3, ** p≤0.01, * p≤0.05, ns p&gt;0.05.
Spearman for correlations; Wilcoxon signed-rank for paired biopsies; Cox PH / Kaplan–Meier via lifelines.
</div>

<h2>Expression level</h2>

<div class="fig">
{c1()}
{cap(f"Distribution of five surface targets, all patients. Box = IQR, line = median, whiskers = 5th–95th percentile, dots = individual patients. Unit: log1p(TPM). N = {Q['n_base']:,}.")}
{details('Table',tbl_land)}
</div>

<div class="fig">
{c1('fcrl_landscape','fcrl_landscape_points', highlight='FCRL2', H=310)}
{cap(f"Distribution of the six surface FCRL genes. Same construction and unit as Figure 1. N = {Q['n_base']:,}.")}
{details('Table',tbl(['Gene','Median TPM','IQR','5th–95th pct','% &gt;10 TPM','% &gt;50 TPM','% &gt;100 TPM'],
 [[d['gene'],fm(d['median']),f"{fm(d['q25'])}–{fm(d['q75'])}",f"{fm(d['q05'])}–{fm(d['q95'])}",
   fm(d['pct_gt10']),fm(d['pct_gt50']),fm(d['pct_gt100'])] for d in sorted(R['fcrl_landscape'],key=lambda x:-x['median'])]))}
</div>

<div class="fig">
{legend(list(zip(['FCRL2','FCRL5','GPRC5D','CD38','TNFRSF17'],SER)))}
{c2()}
{cap(f"Percentage of patients above each expression cut-off, five targets. Unit: TPM. N = {Q['n_base']:,}.")}
</div>

<div class="fig">
{legend(list(zip(FAM,SER)))}
{c2('fcrl_threshold_sweep', pal=SER)}
{cap(f"Percentage of patients above each cut-off, six FCRL genes. Unit: TPM. N = {Q['n_base']:,}.")}
{details('Table',tbl(['Gene']+FAMCUTS,[[g]+[f"{v:.1f}%" for v in vals] for g,vals in R['fcrl_threshold_sweep']['data'].items()]))}
</div>

<h2>Group comparisons</h2>

<div class="fig">
{legend([('Transcriptional subtype','var(--s1)'),('Genomic / cytogenetic','var(--s2)'),('Clinical &amp; treatment','var(--s3)')])}
{c5()}
{cap(f"−log10 BH-adjusted q for {R['n_tests']} variables tested against log2 FCRL2. Dashed rule = FDR 0.05. N = {Q['n_base']:,}.")}
{details('Table',tbl_groups)}
</div>

<div class="fig">
{boxstrip(R['skerget_points'],R['skerget_order'],None,W=560,H=340)}
{cap(f"FCRL2 by Skerget RNA subtype. Kruskal–Wallis q = {gt['Skerget RNA subtype']['q']:.1e}. {nlab(R['skerget_points'],R['skerget_order'])}.")}
{pairwise_wilcoxon(R['skerget_points'],R['skerget_order'])}
</div>

<div class="fig">
{boxstrip(R['cna_points'],R['cna_order'],None,W=520,H=330)}
{cap(f"FCRL2 by Skerget CNA subtype. Kruskal–Wallis q = {gt['Skerget CNA subtype']['q']:.1e}. {nlab(R['cna_points'],R['cna_order'])}.")}
{pairwise_wilcoxon(R['cna_points'],R['cna_order'])}
</div>

<div class="fig">
{boxstrip(R['arch_points'],['MM1','MM2','MM3','MM4','MM5'],None)}
{cap(f"FCRL2 by Blueprint NMF archetype (ambiguous excluded). Kruskal–Wallis q = {gt['Blueprint NMF archetype']['q']:.1e}. {nlab(R['arch_points'],['MM1','MM2','MM3','MM4','MM5'])}.")}
{pairwise_wilcoxon(R['arch_points'],['MM1','MM2','MM3','MM4','MM5'])}
</div>

<div class="fig">
{boxstrip(R['subtype_points'],['CD1','CD2','HP','LB','MF','MS','PR'],None,W=470)}
{cap(f"FCRL2 by UAMS/Zhan subtype. Kruskal–Wallis q = {gt['UAMS/Zhan expression subtype']['q']:.1e}. {nlab(R['subtype_points'],['CD1','CD2','HP','LB','MF','MS','PR'])}.")}
{pairwise_wilcoxon(R['subtype_points'],['CD1','CD2','HP','LB','MF','MS','PR'])}
</div>

<h2>Ploidy and copy number</h2>

<div class="fig">
{legend([('Non-hyperdiploid','var(--s1)'),('Hyperdiploid','var(--s2)')])}
{hrd_dumbbell()}
{cap(f"Median expression by hyperdiploidy status, five targets. Value = log2 fold-change (hyperdiploid − non-hyperdiploid); ns = p ≥ 0.05, Mann–Whitney. N = {HR['n_nhrd']+HR['n_hrd']:,}.")}
{details('Table',tbl_hrd)}
</div>

<div class="fig">
{boxstrip(R['trisomy_points'],['0','1-2','3-4','5+'],None)}
{cap(f"FCRL2 by number of trisomies among chr 3,5,7,9,11,15,19,21. Kruskal–Wallis p = {tri['p']:.1e}. N = {tri['n']:,}.")}
{pairwise_wilcoxon(R['trisomy_points'],['0','1-2','3-4','5+'])}
{details('Table',tbl_tri)}
</div>

<div class="fig">
{c4()}
{cap(f"Percentage of patients above 38 CPM by cytogenetic group (groups not mutually exclusive). N = {[c['n'] for c in R['cyto_positivity'] if c['group']=='All genotyped'][0]:,} genotyped.")}
{details('Table',tbl_cyto)}
</div>

<div class="fig">
{boxstrip(Q1['points'],Q1['order'],None,W=400)}
{cap(f"FCRL2 by 1q21 copy-number state. Neutral n = {Q1['n']['Neutral']}, gain n = {Q1['n']['Gain (3 copies)']}, amplification n = {Q1['n']['Amplification (≥4)']}. Spearman trend rho = {[d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['trend_rho']:.2f}, p = {pv([d for d in Q1['genes'] if d['gene']=='FCRL2'][0]['trend_p'])}.")}
{pairwise_wilcoxon(Q1['points'],Q1['order'])}
</div>

<div class="fig">
{legend([('Gene on chromosome 1q','var(--s2)'),('Gene elsewhere','var(--s1)')])}
{q1_effect()}
{cap(f"log2 fold-change with 1q21 gain, five targets plus three 1q dosage controls. Cytoband shown per gene; ns = p ≥ 0.05. N = {sum(Q1['n'].values()):,}.")}
{details('Table',tbl(['Target','Cytoband','1q21 neutral','Gain (3 copies)','Amplification (≥4)','log2 FC','Mann–Whitney p'],
 [[d['gene'],d['band'],fm(d['Neutral'],0),fm(d['Gain (3 copies)'],0),fm(d['Amplification (≥4)'],0),f"{d['log2fc']:+.2f}",pv(d['p'])]
  for d in sorted(Q1['genes'],key=lambda x:-x['log2fc'])]))}
</div>

<div class="fig">
{boxstrip(Q1['strat_points'],Q1['strat_order'],None,W=470,H=330)}
{cap(f"FCRL2 by 1q21 status within ploidy stratum. Non-hyperdiploid: {Q1['strat'][0]['neut_med']:.0f} → {Q1['strat'][0]['gain_med']:.0f} CPM, {Q1['strat'][0]['log2fc']:+.2f} log2, p = {pv(Q1['strat'][0]['p'])}. Hyperdiploid: {Q1['strat'][1]['neut_med']:.0f} → {Q1['strat'][1]['gain_med']:.0f} CPM, {Q1['strat'][1]['log2fc']:+.2f} log2, p = {pv(Q1['strat'][1]['p'])}. Two-factor OLS on log2 FCRL2: 1q21 gain {Q1['ols'][0]['coef']:+.2f} (p = {pv(Q1['ols'][0]['p'])}), hyperdiploidy {Q1['ols'][1]['coef']:+.2f} (p = {pv(Q1['ols'][1]['p'])}), n = {Q1['ols_n']:,}.")}
{pairwise_wilcoxon(Q1['strat_points'],Q1['strat_order'])}
</div>

<h2>Relationship to other targets</h2>

<div class="two">
<div class="fig">
{legend([('Hyperdiploid','var(--s2)'),('Non-hyperdiploid','var(--s1)')])}
{scat('scatter_fcrl2_gprc5d','GPRC5D, log1p(TMM-CPM)','GPRC5D')}
{cap(f"FCRL2 vs GPRC5D. Spearman rho = {[d['rho'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','GPRC5D'])][0]:+.3f}, p = {pv([d['p'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','GPRC5D'])][0])}. N = {Q['n_base']:,}.")}
</div>
<div class="fig">
{legend([('Hyperdiploid','var(--s2)'),('Non-hyperdiploid','var(--s1)')])}
{scat('scatter_fcrl2_fcrl5','FCRL5, log1p(TMM-CPM)','FCRL5')}
{cap(f"FCRL2 vs FCRL5. Spearman rho = {[d['rho'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','FCRL5'])][0]:+.3f}, p = {pv([d['p'] for d in R['target_corr'] if set([d['a'],d['b']])==set(['FCRL2','FCRL5'])][0])}. N = {Q['n_base']:,}.")}
</div>
</div>

<div class="fig">
{c7()}
{cap(f"Median CPM per target per UAMS subtype. Colour scaled within each row (row max = darkest). N = {Q['n_base']:,}.")}
{details('Table — pairwise correlations between targets',tbl_corr)}
</div>

<div class="fig">
{coverage_chart()}
{cap(f"Percentage of patients with at least one listed target above 50 TPM (cross-gene, so TPM). N = {Q['n_base']:,}.")}
</div>

<h2>Co-expression</h2>

<div class="fig">
{div_legend()}
{module_heat()}
{cap(f"Spearman matrix for FCRL2 and its ten strongest positive and ten strongest negative correlates. Red = positive, blue = negative. N = {Q['n_base']:,}.")}
{details('Table',tbl(['Gene','Spearman rho with FCRL2','p','Median CPM','Sign'],
 [[d['gene'],f"{d['rho']:+.3f}",pv(d['p']),fm(d['med']),d['sign']] for d in X['module_rows']]))}
</div>

<div class="two">
<div class="fig">
{c10()}
{cap(f"Spearman correlation of FCRL2 with lineage and plasma-cell markers. N = {Q['n_base']:,}.")}
</div>
<div class="fig">
{legend([('Hyperdiploid','var(--s2)'),('Non-hyperdiploid','var(--s1)')])}
{scat('scatter_fcrl2_ms4a1','MS4A1 / CD20, log1p(TMM-CPM)','MS4A1')}
{cap(f"FCRL2 vs MS4A1 (CD20). Spearman rho = {R['fcrl2_ms4a1']['rho']:+.3f}. N = {Q['n_base']:,}.")}
</div>
</div>

<p class="note">Tumour purity (exome-derived, n = {R['purity']['n']:,}): Spearman rho = {R['purity']['rho']:+.3f}, p = {pv(R['purity']['p'])}.</p>

<h2>Distribution shape</h2>

<div class="two">
<div class="fig">
{bimodal_hist('bimodal','TMM-CPM')}
{cap(f"FCRL2 histogram, TMM-CPM. Two-component Gaussian mixture on log2: ΔBIC = {X['bimodal']['bic1']-X['bimodal']['bic2']:.0f}, modes {max(X['bimodal']['means']):.0f} and {min(X['bimodal']['means']):.0f} CPM, boundary {X['bimodal']['cut_tpm'][0]:.0f} CPM ({X['bimodal']['pct_above_cut']:.1f}% above). N = {Q['n_base']:,}.")}
</div>
<div class="fig">
{bimodal_hist('bimodal_tpm','TPM')}
{cap(f"FCRL2 histogram, TPM. ΔBIC = {X['bimodal_tpm']['bic1']-X['bimodal_tpm']['bic2']:.0f}, modes {max(X['bimodal_tpm']['means']):.0f} and {min(X['bimodal_tpm']['means']):.0f} TPM, boundary {X['bimodal_tpm']['cut_tpm'][0]:.0f} TPM ({X['bimodal_tpm']['pct_above_cut']:.1f}% above). N = {Q['n_base']:,}.")}
</div>
</div>

<h2>Serial biopsies</h2>

<div class="two">
<div class="fig">
{legend([('Fell ≥2-fold','var(--s2)'),('Within 2-fold','var(--grey)'),('Rose ≥2-fold','var(--s1)')])}
{traj('FCRL2')}
{cap(f"FCRL2 across serial biopsies, one line per patient. Dashed rule = 38 CPM. Median paired change {TR['FCRL2']['med_log2fc']:+.2f} log2, Wilcoxon p = {pv(TR['FCRL2']['p'])}. N = {R['n_traj']}.")}
</div>
<div class="fig">
{legend([('Fell ≥2-fold','var(--s2)'),('Within 2-fold','var(--grey)'),('Rose ≥2-fold','var(--s1)')])}
{traj('FCRL5')}
{cap(f"FCRL5 across serial biopsies, same patients and scale. Median paired change {TR['FCRL5']['med_log2fc']:+.2f} log2, Wilcoxon p = {pv(TR['FCRL5']['p'])}. N = {R['n_traj']}.")}
</div>
</div>

<div class="fig">
{traj_summary()}
{cap(f"Percentage of serially biopsied patients whose last biopsy differs from their first by ≥2-fold. N = {R['n_traj']}.")}
{details('Table',tbl_traj)}
</div>

<h2>Survival</h2>

<div class="two">
<div class="fig">
{legend([(f"Low (n={R['survival']['PFS']['curves'][0]['n']})",'var(--o1)'),(f"Mid (n={R['survival']['PFS']['curves'][1]['n']})",'var(--o2)'),(f"High (n={R['survival']['PFS']['curves'][2]['n']})",'var(--o3)')])}
{km('PFS')}
{cap(f"PFS by FCRL2 tertile. Log-rank p = {R['survival']['PFS']['logrank_p']:.2f}. Continuous Cox HR per log2 unit = {R['survival']['PFS']['cox_hr']:.3f}, p = {pv(R['survival']['PFS']['cox_p'])}. N = {R['survival']['PFS']['n']:,}.")}
</div>
<div class="fig">
{legend([(f"Low (n={R['survival']['OS']['curves'][0]['n']})",'var(--o1)'),(f"Mid (n={R['survival']['OS']['curves'][1]['n']})",'var(--o2)'),(f"High (n={R['survival']['OS']['curves'][2]['n']})",'var(--o3)')])}
{km('OS')}
{cap(f"OS by FCRL2 tertile. Log-rank p = {R['survival']['OS']['logrank_p']:.2f}. Continuous Cox HR = {R['survival']['OS']['cox_hr']:.3f}, p = {pv(R['survival']['OS']['cox_p'])}. N = {R['survival']['OS']['n']:,}.")}
</div>
</div>

<div class="fig">
{tbl_cox}
<p class="cap"><b>Table.</b> Univariate Cox models, hazard ratio per log2 unit increase. N = {R['survival']['PFS']['n']:,}.</p>
{details('Kaplan–Meier summary',tbl_surv)}
</div>

<h2>Immunoglobulin</h2>

<div class="two">
<div class="fig">
{boxstrip(X['igh']['points'],[l['label'] for l in X['igh']['levels']],None,W=330,H=300)}
{cap(f"FCRL2 by heavy-chain isotype. Mann–Whitney p = {pv(X['igh']['p'])}. N = {X['igh']['n']:,}.")}
</div>
<div class="fig">
{boxstrip(X['igl']['points'],[l['label'] for l in X['igl']['levels']],None,W=330,H=300)}
{cap(f"FCRL2 by light chain. Mann–Whitney p = {pv(X['igl']['p'])}. N = {X['igl']['n']:,}.")}
</div>
</div>

<div class="fig">{fam}
<p class="cap"><b>Table.</b> FCRL family expression, TPM. N = {Q['n_base']:,}.</p></div>

<footer>
Source: <code>data/mmrf/processed/</code> — <code>expr_tmm.csv</code>, <code>expr_tpm_filtered.csv</code>,
<code>ann_filtered.csv</code>, <code>ann_inferred_wide.csv</code>, <code>ann_resp_filtered.csv</code>,
<code>ann_public_mmrf_paper_2024.csv</code>; exome purity from <code>data/mmrf/purity_files/</code>.
Generated by <code>mmrf_fcrl2_make_report_plain.py</code>.
</footer>
</div>
<script>{JS}</script>
"""
open(S+'mmrf_fcrl2_target_report_plain.html','w').write(H)
print('wrote',len(H))
