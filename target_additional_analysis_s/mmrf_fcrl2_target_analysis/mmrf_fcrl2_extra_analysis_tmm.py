import warnings,json; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from scipy import stats
import os
from pathlib import Path
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[1]
D=str(REPO/'data'/'mmrf'/'processed')+os.sep
TARGETS=['FCRL2','FCRL5','GPRC5D','CD38','TNFRSF17']
Etpm=pd.read_csv(D+'expr_tpm_filtered.csv',sep='\t',index_col=0)
E=pd.read_csv(D+'expr_tmm.csv',sep='\t',index_col=0).loc[Etpm.index]
vid=pd.Series(E.index,index=E.index)
PID=vid.str.extract(r'^(MMRF_\d+)')[0]; VN=vid.str.extract(r'^MMRF_\d+_(\d+)')[0].astype(int)
fv=pd.DataFrame({'p':PID,'v':VN}).groupby('p')['v'].min()
BASE=[i for i in E.index if VN[i]==1]   # visit 1 only = treatment-naive baseline
B=E.loc[BASE]; L=np.log2(B+1)
pub=pd.read_csv(D+'ann_public_mmrf_paper_2024.csv',index_col=0);pub=pub[~pub.index.duplicated()].reindex(BASE)
inf=pd.read_csv(D+'ann_inferred_wide.csv',index_col=0).reindex(BASE)
r={}
print('t(14;20) median FCRL2:',B['FCRL2'][pub['MAFB_Tx_Call']==1].median(),'n=',int((pub['MAFB_Tx_Call']==1).sum()))
print('t(14;16) median:',B['FCRL2'][pub['MAF_Tx_Call']==1].median(),'n=',int((pub['MAF_Tx_Call']==1).sum()))

# ---------- 1. correlation module: top10 / bottom10 ----------
V=L.loc[:,L.std()>0.3]
rho=V.corrwith(L['FCRL2'],method='spearman').dropna().drop('FCRL2',errors='ignore')
top=rho.sort_values(ascending=False).head(10); bot=rho.sort_values().head(10)
genes=['FCRL2']+list(top.index)+list(bot.index)
M=L[genes].corr(method='spearman')
r['module_genes']=genes
r['module_matrix']=[[round(float(x),3) for x in row] for row in M.values]
def pval(g): 
    return float(stats.spearmanr(L['FCRL2'],L[g])[1])
r['module_rows']=[dict(gene=g,rho=round(float(rho[g]),3),p=pval(g),
                       med=float(B[g].median()),sign='pos' if rho[g]>0 else 'neg')
                  for g in list(top.index)+list(bot.index)]
# how many of the negatives are ribosomal
neg=list(bot.index); rib=[g for g in neg if g.startswith(('RPL','RPS'))]
r['neg_ribosomal']=dict(n=len(rib),of=len(neg),genes=rib)
pos=list(top.index); r['pos_genes']=pos
print('\ntop10:',[(g,round(rho[g],3)) for g in pos])
print('bot10:',[(g,round(rho[g],3)) for g in neg],'ribosomal:',len(rib),'/10')

# ---------- 2. combination coverage ----------
TH=50
cov=[]   # cross-gene comparison: stays on TPM
def pct(mask): return float(mask.mean()*100)
Btpm=Etpm.loc[BASE]
singles={g:(Btpm[g]>TH) for g in TARGETS}
for g,m in singles.items(): cov.append(dict(set=g,pct=pct(m),kind='single'))
pairs=[('GPRC5D','FCRL2'),('GPRC5D','FCRL5'),('GPRC5D','CD38'),('FCRL2','FCRL5'),('TNFRSF17','FCRL2')]
for a,b in pairs: cov.append(dict(set=f'{a} + {b}',pct=pct(singles[a]|singles[b]),kind='pair'))
r['coverage']=cov
# the useful marginal: among GPRC5D-negative, how many are FCRL2-positive
gneg=~singles['GPRC5D']
r['rescue']=dict(n_gprc5d_neg=int(gneg.sum()),pct_of_cohort=pct(gneg),
    fcrl2_pos_among=pct(singles['FCRL2'][gneg]),
    fcrl5_pos_among=pct(singles['FCRL5'][gneg]),
    cd38_pos_among=pct(singles['CD38'][gneg]))
print('\ncoverage:',[(c['set'],round(c['pct'],1)) for c in cov])
print('rescue:',{k:(round(v,1) if isinstance(v,float) else v) for k,v in r['rescue'].items()})

# ---------- 3. Ig isotype / light chain ----------
iso=pub['Clinical_Ig_Status'] if 'Clinical_Ig_Status' in pub else None
print('\nIg status:',pub['Clinical_Ig_Status'].value_counts(dropna=False).to_dict())
print('IgH:',pub['Clinical_IgH'].value_counts(dropna=False).to_dict())
print('IgL:',pub['Clinical_IgL'].value_counts(dropna=False).to_dict())
def grp(labels,order,minn=8):
    s=labels.dropna(); s=s[s.isin(order)]
    vc=s.value_counts(); s=s[s.isin(vc[vc>=minn].index)]
    lev=[l for l in order if l in set(s)]
    gs=[L['FCRL2'].loc[s[s==l].index].values for l in lev]
    if len(gs)<2: return None
    st,p=(stats.mannwhitneyu(*gs) if len(gs)==2 else stats.kruskal(*gs))
    return dict(test='Mann-Whitney U' if len(gs)==2 else 'Kruskal-Wallis',p=float(p),n=int(len(s)),
        levels=[dict(label=str(l),n=int(len(g)),median_tpm=float(2**np.median(g)-1),
            q25=float(2**np.percentile(g,25)-1),q75=float(2**np.percentile(g,75)-1)) for l,g in zip(lev,gs)],
        points={str(l):[round(float(v),3) for v in np.log1p(2**g-1)] for l,g in zip(lev,gs)})
igh=grp(pub['Clinical_IgH'],['IgA','IgG'])
igl=grp(pub['Clinical_IgL'],['Kappa','Lambda'])
r['igh']=igh; r['igl']=igl
if igh: print('IgH test:',igh['test'],'p=%.3g'%igh['p'],[(l['label'],l['n'],round(l['median_tpm'],1)) for l in igh['levels']])
if igl: print('IgL test:',igl['test'],'p=%.3g'%igl['p'],[(l['label'],l['n'],round(l['median_tpm'],1)) for l in igl['levels']])

# ---------- 4. bimodality / natural cut-point ----------
x=np.log2(B['FCRL2']+1).values
from sklearn.mixture import GaussianMixture
g1=GaussianMixture(1,random_state=0).fit(x.reshape(-1,1)); g2=GaussianMixture(2,random_state=0).fit(x.reshape(-1,1))
r['bimodal']=dict(bic1=float(g1.bic(x.reshape(-1,1))),bic2=float(g2.bic(x.reshape(-1,1))),
    means=[float(2**m[0]-1) for m in g2.means_],weights=[float(w) for w in g2.weights_],
    dip_note='BIC lower = better fit')
# decision boundary between the two Gaussian components
gs=np.linspace(x.min(),x.max(),20001)
lab=g2.predict(gs.reshape(-1,1)); hi=int(np.argmax(g2.means_.ravel()))
cross=gs[np.where(np.diff((lab==hi).astype(int))!=0)[0]]
r['bimodal']['cut_tpm']=[float(2**c-1) for c in cross]
r['bimodal']['pct_above_cut']=float((B['FCRL2']>(2**cross[0]-1)).mean()*100) if len(cross) else None
r['bimodal']['hist']=np.histogram(np.log1p(B['FCRL2']),bins=np.arange(0,8.4,0.25))[0].tolist()
r['bimodal']['edges']=[round(float(e),3) for e in np.arange(0,8.4,0.25)]
print('\nGMM BIC 1-comp %.1f vs 2-comp %.1f'%(r['bimodal']['bic1'],r['bimodal']['bic2']),
      'means(TPM)',[round(m,1) for m in r['bimodal']['means']],'weights',[round(w,2) for w in r['bimodal']['weights']])
# ---------- bimodality on the TPM scale, for side-by-side comparison ----------
Btpm2=Etpm.loc[BASE]
xt=np.log2(Btpm2['FCRL2']+1).values.reshape(-1,1)
t1=GaussianMixture(1,random_state=0).fit(xt); t2=GaussianMixture(2,random_state=0).fit(xt)
gst=np.linspace(xt.min(),xt.max(),20001); labt=t2.predict(gst.reshape(-1,1)); hit=int(np.argmax(t2.means_.ravel()))
crosst=gst[np.where(np.diff((labt==hit).astype(int))!=0)[0]]
r['bimodal_tpm']=dict(bic1=float(t1.bic(xt)),bic2=float(t2.bic(xt)),
    means=[float(2**m[0]-1) for m in t2.means_],weights=[float(w) for w in t2.weights_],
    cut_tpm=[float(2**c-1) for c in crosst],
    pct_above_cut=float((Btpm2['FCRL2']>(2**crosst[0]-1)).mean()*100) if len(crosst) else None,
    hist=np.histogram(np.log1p(Btpm2['FCRL2']),bins=np.arange(0,8.4,0.25))[0].tolist(),
    edges=[round(float(e),3) for e in np.arange(0,8.4,0.25)])
print('TPM bimodal: dBIC %.0f  modes %s  cut %.1f  %%above %.1f'%(
    r['bimodal_tpm']['bic1']-r['bimodal_tpm']['bic2'],
    [round(m,1) for m in r['bimodal_tpm']['means']],
    r['bimodal_tpm']['cut_tpm'][0],r['bimodal_tpm']['pct_above_cut']))
json.dump(r,open(str(HERE/'mmrf_fcrl2_extra_results_tmm.json'),'w'))
print('\nwritten')
