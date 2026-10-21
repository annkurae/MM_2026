import warnings,json; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from scipy import stats
import os
from pathlib import Path
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[1]
D=str(REPO/'data'/'mmrf'/'processed')+os.sep
OUT=str(HERE)+os.sep
TARGETS=['FCRL2','FCRL5','GPRC5D','CD38','TNFRSF17']
CTRL=['CKS1B','MCL1','PBX1','CD46']          # 1q positive controls
LOC={'FCRL2':('1q23.1',True),'FCRL5':('1q23.1',True),
     'GPRC5D':('12p13.3',False),'CD38':('4p15.32',False),'TNFRSF17':('16p13.13',False),
     'CKS1B':('1q21.3',True),'MCL1':('1q21.2',True),'PBX1':('1q23.3',True),'CD46':('1q32.2',True)}
E=pd.read_csv(D+'expr_tmm.csv',sep='\t',index_col=0)
vid=pd.Series(E.index,index=E.index)
PID=vid.str.extract(r'^(MMRF_\d+)')[0]; VN=vid.str.extract(r'^MMRF_\d+_(\d+)')[0].astype(int)
firstv=pd.DataFrame({'p':PID,'v':VN}).groupby('p')['v'].min()
BASE=[i for i in E.index if VN[i]==1]   # visit 1 only = treatment-naive baseline
E=E.loc[BASE]; L=np.log2(E+1)
pub=pd.read_csv(D+'ann_public_mmrf_paper_2024.csv',index_col=0); pub=pub[~pub.index.duplicated()].reindex(BASE)
r={}
# 3-level 1q state
st=pd.Series(np.nan,index=BASE,dtype=object)
st[pub['Cp_1q21_Call']==0]='Neutral'
st[(pub['Cp_1q21_Call']==1)&(pub['Tetra_Cp_1q21']==0)]='Gain (3 copies)'
st[(pub['Cp_1q21_Call']==1)&(pub['Tetra_Cp_1q21']==1)]='Amplification (≥4)'
ORD=['Neutral','Gain (3 copies)','Amplification (≥4)']
bin2=st.map(lambda x:'1q21 neutral' if x=='Neutral' else ('1q21 gained' if isinstance(x,str) else np.nan))
r['n']={k:int((st==k).sum()) for k in ORD}
r['order']=ORD
CTRL=[g for g in CTRL if g in E.columns]   # filterByExpr drops very low-expressed controls (e.g. PBX1)
missing=[g for g in LOC if g not in E.columns]
if missing: print('control/target genes absent from the TMM matrix (dropped by filterByExpr):',missing)
r['dropped_genes']=missing
r['loc']={g:dict(band=LOC[g][0],on1q=LOC[g][1]) for g in TARGETS+CTRL}

rows=[]
for g in TARGETS+CTRL:
    d=dict(gene=g,band=LOC[g][0],on1q=LOC[g][1])
    meds=[]
    for k in ORD:
        v=L[g][st==k]; meds.append(float(2**np.median(v)-1))
        d[k]=float(2**np.median(v)-1)
    a=L[g][bin2=='1q21 gained']; b=L[g][bin2=='1q21 neutral']
    u,p=stats.mannwhitneyu(a,b)
    d.update(log2fc=float(np.median(a)-np.median(b)),p=float(p),
             rbc=float(2*u/(len(a)*len(b))-1),
             gained_med=float(2**np.median(a)-1),neutral_med=float(2**np.median(b)-1),
             pos_gain=float((E[g][bin2=='1q21 gained']>50).mean()*100),
             pos_neut=float((E[g][bin2=='1q21 neutral']>50).mean()*100))
    # 3-level trend: Jonckheere-ish via Spearman on ordinal code
    code=st.map({k:i for i,k in enumerate(ORD)}).dropna()
    rho,pt=stats.spearmanr(code.values,L[g].loc[code.index].values)
    d.update(trend_rho=float(rho),trend_p=float(pt))
    kw=stats.kruskal(*[L[g][st==k].values for k in ORD]); d.update(kw_p=float(kw[1]))
    rows.append(d)
r['genes']=rows
r['points']={k:[round(float(v),3) for v in np.log1p(E['FCRL2'][st==k])] for k in ORD}
r['points_fcrl5']={k:[round(float(v),3) for v in np.log1p(E['FCRL5'][st==k])] for k in ORD}
r['points_gprc5d']={k:[round(float(v),3) for v in np.log1p(E['GPRC5D'][st==k])] for k in ORD}

# independence from hyperdiploidy
hd=pub['Hyperdiploid_Call'].map({0:'non-HP',1:'HP'})
strat=[]
for h in ['non-HP','HP']:
    m=hd==h
    a=L['FCRL2'][m&(bin2=='1q21 gained')]; b=L['FCRL2'][m&(bin2=='1q21 neutral')]
    u,p=stats.mannwhitneyu(a,b)
    strat.append(dict(stratum=h,n_gain=int(len(a)),n_neut=int(len(b)),
        gain_med=float(2**np.median(a)-1),neut_med=float(2**np.median(b)-1),
        log2fc=float(np.median(a)-np.median(b)),p=float(p)))
r['strat']=strat
r['crosstab']=pd.crosstab(hd,bin2).to_dict()
# two-way ordinary least squares to see marginal contributions
import statsmodels.api as sm
df=pd.DataFrame({'y':L['FCRL2'],'g1q':(bin2=='1q21 gained').astype(float),
                 'hrd':(hd=='HP').astype(float)}).dropna()
mres=sm.OLS(df['y'],sm.add_constant(df[['g1q','hrd']])).fit()
r['ols']=[dict(term=t,coef=float(mres.params[t]),ci=[float(mres.conf_int().loc[t,0]),float(mres.conf_int().loc[t,1])],
    p=float(mres.pvalues[t])) for t in ['g1q','hrd']]
r['ols_n']=int(len(df))

# stratified points for the interaction panel
sp={}
for h in ['non-HP','HP']:
    for b in ['1q21 neutral','1q21 gained']:
        m=(hd==h)&(bin2==b)
        sp[f'{h} · {b.replace("1q21 ","")}']=[round(float(v),3) for v in np.log1p(E['FCRL2'][m])]
r['strat_points']=sp
r['strat_order']=[f'{h} · {b}' for h in ['non-HP','HP'] for b in ['neutral','gained']]
json.dump(r,open(OUT+'mmrf_fcrl2_1q_results_tmm.json','w'))
print('n by state:',r['n'])
print()
print(pd.DataFrame(rows)[['gene','band','on1q','Neutral','Gain (3 copies)','Amplification (≥4)','log2fc','p','trend_rho','trend_p']].round(3).to_string())
print('\nstratified:',pd.DataFrame(strat).round(3).to_string())
print('\nOLS (log2 FCRL2):',[(d['term'],round(d['coef'],3),'p=%.2g'%d['p']) for d in r['ols']],'n=',r['ols_n'])
print('\ncrosstab:',r['crosstab'])
