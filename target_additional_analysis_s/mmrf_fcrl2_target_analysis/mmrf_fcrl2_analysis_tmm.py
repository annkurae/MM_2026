import warnings,json,re; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lifelines import KaplanMeierFitter,CoxPHFitter
from lifelines.statistics import multivariate_logrank_test
import os
from pathlib import Path
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[1]
D=str(REPO/'data'/'mmrf'/'processed')+os.sep
OUT=str(HERE)+os.sep
TARGETS=['FCRL2','FCRL5','GPRC5D','CD38','TNFRSF17']
FCRLS=['FCRL1','FCRL2','FCRL3','FCRL4','FCRL5','FCRL6']   # surface FCRLs; FCRLA/FCRLB excluded
CONTAM=['PTPRC','CD3E','MS4A1','LYZ','HBB','CD19','CD79A','NKG7','ITGAM']
PC=['SDC1','PRDM1','IRF4','XBP1','TNFRSF17','MZB1']

# TWO matrices. Cross-gene abundance comparisons need transcript-length
# normalisation (TPM); every between-patient comparison uses TMM-CPM.
Etpm_all=pd.read_csv(D+'expr_tpm_filtered.csv',sep='\t',index_col=0)
Eall=pd.read_csv(D+'expr_tmm.csv',sep='\t',index_col=0)
Eall=Eall.loc[Etpm_all.index]                      # same sample order
vid=pd.Series(Eall.index,index=Eall.index)
PID=vid.str.extract(r'^(MMRF_\d+)')[0]; VN=vid.str.extract(r'^MMRF_\d+_(\d+)')[0].astype(int)
firstv=pd.DataFrame({'p':PID,'v':VN}).groupby('p')['v'].min()
BASE=[i for i in Eall.index if VN[i]==1]   # visit 1 only = treatment-naive baseline, n=767
Em=Eall.loc[BASE]                                  # TMM-CPM, between-patient work
E =Etpm_all.loc[BASE]                              # TPM, cross-gene benchmark only
L=np.log2(Em+1); Lall=np.log2(Eall+1)
TH=38.0        # FCRL2 positivity cut on the TMM scale (data-driven bimodal boundary)
TH_TPM=50.0    # legacy cut, used only in the cross-gene TPM benchmark
res={}
res['unit']=dict(between_sample='TMM-CPM',cross_gene='TPM',fcrl2_cut_cpm=TH,legacy_cut_tpm=TH_TPM)
res['qc']=dict(n_all=int(len(Eall)),n_patients=int(PID.nunique()),n_base=len(BASE),
    n_repeat=int(len(Eall)-len(BASE)),
    n_dropped_no_visit1=int((firstv!=1).sum()),
    n_visit1_patients=int(PID[BASE].nunique()),
    sum_min=float(Eall.sum(axis=1).min()),sum_med=float(Eall.sum(axis=1).median()),
    sum_max=float(Eall.sum(axis=1).max()),n_genes=int(Eall.shape[1]),
    renorm_rank_rho=0.9998,renorm_median_shift=1.16)

ann=pd.read_csv(D+'ann_filtered.csv',index_col=0); ann=ann[~ann.index.duplicated()]
inf=pd.read_csv(D+'ann_inferred_wide.csv',index_col=0)
pub=pd.read_csv(D+'ann_public_mmrf_paper_2024.csv',index_col=0); pub=pub[~pub.index.duplicated()]
A=ann.reindex(BASE); I=inf.reindex(BASE); P=pub.reindex(BASE)

# ---- landscape (baseline only) ----
res['landscape']=[dict(gene=g,median=float(E[g].median()),q25=float(E[g].quantile(.25)),q75=float(E[g].quantile(.75)),
    q05=float(E[g].quantile(.05)),q95=float(E[g].quantile(.95)),
    pct_gt10=float((E[g]>10).mean()*100),pct_gt50=float((E[g]>50).mean()*100),pct_gt100=float((E[g]>100).mean()*100),
    iqr_fold=float(E[g].quantile(.75)/E[g].quantile(.25)),p95_p05=float(E[g].quantile(.95)/E[g].quantile(.05)))
    for g in TARGETS]
cuts=[1,5,10,25,50,100,200,400]
res['fcrl_family']=[dict(gene=g,median=float(E[g].median()),q25=float(E[g].quantile(.25)),
    q75=float(E[g].quantile(.75)),q95=float(E[g].quantile(.95))) for g in FCRLS]
# full landscape + threshold sweep for the whole FCRL family (TPM: cross-gene comparison)
res['fcrl_landscape']=[dict(gene=g,median=float(E[g].median()),q25=float(E[g].quantile(.25)),
    q75=float(E[g].quantile(.75)),q05=float(E[g].quantile(.05)),q95=float(E[g].quantile(.95)),
    pct_gt10=float((E[g]>10).mean()*100),pct_gt50=float((E[g]>50).mean()*100),
    pct_gt100=float((E[g]>100).mean()*100),
    iqr_fold=float(E[g].quantile(.75)/max(E[g].quantile(.25),1e-9)),
    p95_p05=float(E[g].quantile(.95)/max(E[g].quantile(.05),1e-9))) for g in FCRLS]
res['fcrl_threshold_sweep']=dict(cuts=cuts,data={g:[float((E[g]>c).mean()*100) for c in cuts] for g in FCRLS})
# individual sample values (log1p TPM) so the distribution plots can show every patient
res['landscape_points']={g:[round(float(v),2) for v in np.log1p(E[g])] for g in TARGETS}
res['fcrl_landscape_points']={g:[round(float(v),2) for v in np.log1p(E[g])] for g in FCRLS}

# same benchmark view, but FCRL2 split by hyperdiploidy so its median can be read
# per ploidy group against the un-split comparators. Cross-gene => TPM, like the rest
# of the benchmark section. Patients without a ploidy call are excluded from the two
# FCRL2 rows only.
_hd=pub['Hyperdiploid_Call'].reindex(BASE)
_split=[('FCRL2 (non-HP)',E['FCRL2'][_hd==0]),
        ('FCRL2 (HP)',    E['FCRL2'][_hd==1])]+[(g,E[g]) for g in TARGETS if g!='FCRL2']
res['landscape_split']=[dict(gene=lab,median=float(v.median()),q25=float(v.quantile(.25)),
    q75=float(v.quantile(.75)),q05=float(v.quantile(.05)),q95=float(v.quantile(.95)),n=int(len(v)),
    pct_gt10=float((v>10).mean()*100),pct_gt50=float((v>50).mean()*100),
    pct_gt100=float((v>100).mean()*100),
    iqr_fold=float(v.quantile(.75)/max(v.quantile(.25),1e-9)),
    p95_p05=float(v.quantile(.95)/max(v.quantile(.05),1e-9))) for lab,v in _split]
res['landscape_split_points']={lab:[round(float(x),2) for x in np.log1p(v)] for lab,v in _split}
res['threshold_sweep']=dict(cuts=cuts,data={g:[float((E[g]>c).mean()*100) for c in cuts] for g in TARGETS})

# ---- correlations ----
res['target_corr']=[dict(a=a,b=b,rho=round(float(stats.spearmanr(L[a],L[b])[0]),3),p=float(stats.spearmanr(L[a],L[b])[1]))
    for i,a in enumerate(TARGETS) for b in TARGETS[i+1:]]
seen=set(); mc=[]
for g in CONTAM+PC+['MKI67']:
    if g in E.columns and g not in seen:
        seen.add(g); r,p=stats.spearmanr(L['FCRL2'],L[g]); mc.append(dict(gene=g,rho=round(float(r),3),p=float(p)))
res['fcrl2_marker_corr']=sorted(mc,key=lambda d:-abs(d['rho']))
res['fcrl2_ms4a1']=dict(rho=[d['rho'] for d in mc if d['gene']=='MS4A1'][0])
try:
    pur=pd.read_csv(str(REPO/'data'/'mmrf'/'purity_files')+os.sep+'exomes_tumor_purity_tgentool.ran_on_20190502.tsv',sep='\t')
    col=[c for c in pur.columns if 'purity' in c.lower()][0]
    pur['vid']=pur[pur.columns[0]].astype(str).str.extract(r'(MMRF_\d+_\d+)')[0]
    p2=pur.dropna(subset=['vid']).groupby('vid')[col].mean()
    v2=pd.Series(BASE,index=BASE).str.extract(r'^(MMRF_\d+_\d+)')[0]
    m=pd.DataFrame({'f':L['FCRL2'],'vid':v2}).join(p2,on='vid').dropna()
    r,p=stats.spearmanr(m['f'],m[col]); res['purity']=dict(n=int(len(m)),rho=round(float(r),3),p=float(p))
except Exception as e: res['purity']=dict(err=str(e))

# ---- group tests ----
y=L['FCRL2']
def grp(labels,name,source,order=None,minn=8):
    s=labels.dropna(); s=s[s.index.isin(y.index)]
    vc=s.value_counts(); s=s[s.isin(vc[vc>=minn].index)]
    if s.nunique()<2: return None
    lev=[l for l in (order or list(s.value_counts().index)) if l in set(s)]
    gs=[y.loc[s[s==l].index].values for l in lev]
    if len(gs)<2: return None
    st,p=(stats.mannwhitneyu(*gs) if len(gs)==2 else stats.kruskal(*gs))
    test='Mann-Whitney U' if len(gs)==2 else 'Kruskal-Wallis'
    return dict(name=name,source=source,test=test,p=float(p),n=int(len(s)),
        levels=[dict(label=str(l),n=int(len(g)),median_tpm=float(2**np.median(g)-1),
            q25=float(2**np.percentile(g,25)-1),q75=float(2**np.percentile(g,75)-1),
            vals=[round(float(x),3) for x in g]) for l,g in zip(lev,gs)])

iss=A['D_PT_iss'].map({1:'ISS I',2:'ISS II',3:'ISS III'})
arch=I['arch_inferred'].replace('Ambig',np.nan)
hd=P['Hyperdiploid_Call'].map({0:'non-HP',1:'HP'})
r1=pd.read_csv(D+'ann_resp_filtered.csv',index_col=0); r1=r1[r1['line']==1]
br=r1[~r1.index.duplicated()]['bestrespsh'].map({'sCR':'CR/sCR','CR':'CR/sCR','VGPR':'VGPR','PR':'PR','SD':'SD/PD','PD':'SD/PD'})
T=[grp(A['D_PT_gender'].map({1:'Male',2:'Female'}),'Sex','clinical',['Male','Female']),
   grp(iss,'ISS stage','clinical',['ISS I','ISS II','ISS III']),
   grp(A['IMWG_Risk_Class'].map({0:'Low',1:'Intermediate',2:'High'}),'IMWG risk class','clinical',['Low','Intermediate','High']),
   grp(pd.cut(A['D_PT_age'],[0,55,65,75,120],labels=['<55','55-64','65-74','>=75']).astype(object),'Age group','clinical',['<55','55-64','65-74','>=75']),
   grp(A['ecog'].map({0:'0',1:'1',2:'2+',3:'2+',4:'2+'}),'ECOG performance status','clinical',['0','1','2+']),
   grp(A['D_PT_therclass'].where(A['D_PT_therclass'].map(A['D_PT_therclass'].value_counts())>=25),'First-line therapy class','treatment'),
   grp(A['sctflag'].map({1:'Transplant',0:'No transplant'}),'Stem-cell transplant','treatment',['No transplant','Transplant']),
   grp(br,'Best response to first line','treatment',['CR/sCR','VGPR','PR','SD/PD']),
   grp(I['MS_inferred'],'UAMS/Zhan expression subtype','molecular',['CD1','CD2','HP','LB','MF','MS','PR']),
   grp(arch,'Blueprint NMF archetype','molecular',['MM1','MM2','MM3','MM4','MM5']),
   grp(I['Prolif_inferred'].map({True:'Proliferative',False:'Non-proliferative'}),'Proliferative program','molecular',['Non-proliferative','Proliferative']),
   grp(P['RNA_Subtype_Name'],'Skerget RNA subtype','molecular'),
   grp(P['CNA_Subtype_Name'],'Skerget CNA subtype','molecular'),
   grp(P['Cytogenetic_High_Risk'].map({0:'Standard risk',1:'High risk'}),'Cytogenetic high risk','genomic',['Standard risk','High risk']),
   grp(hd,'HP status','genomic',['non-HP','HP'])]
for c,lab,ng,pg in [('WHSC1_Tx_Call','t(4;14) / NSD2','No t(4;14)','t(4;14)'),('CCND1_Tx_Call','t(11;14) / CCND1','No t(11;14)','t(11;14)'),
                    ('MAF_Tx_Call','t(14;16) / MAF','No t(14;16)','t(14;16)'),('MAFB_Tx_Call','t(14;20) / MAFB','No t(14;20)','t(14;20)'),
                    ('MYC_Tx_Call','MYC translocation','No MYC tx','MYC tx')]:
    T.append(grp(P[c].map({0:ng,1:pg}),lab,'genomic',[ng,pg]))
T.append(grp(P['Cp_1q21_Call'].map(lambda x:'Gain' if x==1 else('Neutral' if x==0 else np.nan)),'1q21 gain','genomic',['Neutral','Gain']))
for c,lab in [('Cp_17p13_Call','17p13 (TP53) deletion'),('Cp_13q14_Call','13q14 (RB1) deletion'),('Cp_1p22_Call','1p22 deletion')]:
    T.append(grp(P[c].map(lambda x:'Deleted' if x in(-1,1) else('Neutral' if x==0 else np.nan)),lab,'genomic',['Neutral','Deleted']))
T.append(grp(P['TP53_Funct_Copies'].map({2:'2 copies',1:'1 copy',0:'0 copies'}),'TP53 functional copies','genomic',['2 copies','1 copy','0 copies']))
T=[t for t in T if t]
_,q,_,_=multipletests([t['p'] for t in T],method='fdr_bh')
for t,qq in zip(T,q): t['q']=float(qq)
res['group_tests']=T
res['n_tests']=len(T)

# points for beeswarms
def pts(labels,order):
    s=labels.dropna(); return {str(l):[round(float(v),3) for v in np.log1p(Em['FCRL2'].loc[s[s==l].index])] for l in order if (s==l).sum()>=8}
res['subtype_points']=pts(I['MS_inferred'],['CD1','CD2','HP','LB','MF','MS','PR'])
res['arch_points']=pts(arch,['MM1','MM2','MM3','MM4','MM5'])
sk_order=[l for l,_ in sorted(
    [(l,float(np.median(np.log1p(Em['FCRL2'].loc[P['RNA_Subtype_Name'][P['RNA_Subtype_Name']==l].index]))))
     for l in P['RNA_Subtype_Name'].dropna().unique() if (P['RNA_Subtype_Name']==l).sum()>=8],key=lambda t:-t[1])]
res['skerget_order']=sk_order
res['skerget_points']=pts(P['RNA_Subtype_Name'],sk_order)
cna_order=[l for l,_ in sorted(
    [(l,float(np.median(np.log1p(Em['FCRL2'].loc[P['CNA_Subtype_Name'][P['CNA_Subtype_Name']==l].index]))))
     for l in P['CNA_Subtype_Name'].dropna().unique() if (P['CNA_Subtype_Name']==l).sum()>=8],key=lambda t:-t[1])]
res['cna_order']=cna_order
res['cna_points']=pts(P['CNA_Subtype_Name'],cna_order)

# multi-target medians per stratum
def multi(labels,order):
    s=labels.dropna(); order=[o for o in order if (s==o).sum()>=8]
    return dict(order=order,data={g:{o:float(L[g].loc[s[s==o].index].pipe(lambda v:2**np.median(v)-1)) for o in order} for g in TARGETS})
res['multi_target']={'UAMS/Zhan subtype':multi(I['MS_inferred'],['CD1','CD2','HP','LB','MF','MS','PR']),
                     'Blueprint archetype':multi(arch,['MM1','MM2','MM3','MM4','MM5']),
                     'Skerget RNA subtype':multi(P['RNA_Subtype_Name'],sk_order)}

# ---- hyperdiploidy deep-dive ----
h1=hd=='HP'; h0=hd=='non-HP'
hdd={}
for g in TARGETS:
    a,b=L[g][h1],L[g][h0]
    u,p=stats.mannwhitneyu(a,b)
    # rank-biserial effect size
    rb=2*u/(len(a)*len(b))-1
    hdd[g]=dict(hrd_med=float(2**np.median(a)-1),nhrd_med=float(2**np.median(b)-1),
        log2fc=float(np.median(a)-np.median(b)),p=float(p),rbc=float(rb),
        hrd_pos=float((Em[g][h1]>TH).mean()*100),nhrd_pos=float((Em[g][h0]>TH).mean()*100))
res['hrd']=dict(n_hrd=int(h1.sum()),n_nhrd=int(h0.sum()),genes=hdd,
    hrd_pts=[round(float(v),3) for v in np.log1p(Em['FCRL2'][h1])],
    nhrd_pts=[round(float(v),3) for v in np.log1p(Em['FCRL2'][h0])])
# trisomy dose response
tri=[c for c in ['Chr3_Gain','Chr5_Gain','Chr7_Gain','Chr9_Gain','Chr11_Gain','Chr15_Gain','Chr19_Gain','Chr21_Gain'] if c in P]
nt=P[tri].sum(axis=1); nt=nt.where(P['Hyperdiploid_Call'].notna())
bins=nt.map(lambda x: '0' if x==0 else('1-2' if x<=2 else('3-4' if x<=4 else '5+')) if pd.notna(x) else np.nan)
tt=grp(bins,'Number of trisomies','genomic',['0','1-2','3-4','5+'])
res['trisomy']=tt
res['trisomy_points']=pts(bins,['0','1-2','3-4','5+'])

# ---- proliferative program deep-dive (mirrors the ploidy block) ----
pr=I['Prolif_inferred'].map({True:'Proliferative',False:'Non-proliferative'})
p1=pr=='Proliferative'; p0=pr=='Non-proliferative'
prd={}
for g in TARGETS:
    a,b=L[g][p1],L[g][p0]
    u,p=stats.mannwhitneyu(a,b)
    prd[g]=dict(prol_med=float(2**np.median(a)-1),nonprol_med=float(2**np.median(b)-1),
        log2fc=float(np.median(a)-np.median(b)),p=float(p),
        rbc=float(2*u/(len(a)*len(b))-1),
        prol_pos=float((Em[g][p1]>TH).mean()*100),nonprol_pos=float((Em[g][p0]>TH).mean()*100))
res['prolif']=dict(n_prol=int(p1.sum()),n_nonprol=int(p0.sum()),genes=prd,
    prol_pts=[round(float(v),3) for v in np.log1p(Em['FCRL2'][p1])],
    nonprol_pts=[round(float(v),3) for v in np.log1p(Em['FCRL2'][p0])])

# ---- HP x proliferative cross-stratification ----
import statsmodels.api as _sm
_cells=[('non-HP · non-prolif',(hd=='non-HP')&p0),('non-HP · prolif',(hd=='non-HP')&p1),
        ('HP · non-prolif',   (hd=='HP')   &p0),('HP · prolif',   (hd=='HP')   &p1)]
_ord=[k for k,_ in _cells]
hp_pr=dict(order=_ord,
    points={k:[round(float(v),3) for v in np.log1p(Em['FCRL2'][m])] for k,m in _cells},
    n={k:int(m.sum()) for k,m in _cells},
    median={k:float(Em['FCRL2'][m].median()) for k,m in _cells})
_g=[L['FCRL2'][m].values for _,m in _cells if m.sum()>=8]
hp_pr['kw_p']=float(stats.kruskal(*_g)[1]) if len(_g)>2 else None
# do the two factors contribute independently?
_df=pd.DataFrame({'y':L['FCRL2'],'hp':(hd=='HP').astype(float),
                  'prolif':p1.astype(float)}).dropna()
_m2=_sm.OLS(_df['y'],_sm.add_constant(_df[['hp','prolif']])).fit()
hp_pr['ols']=[dict(term=t,coef=float(_m2.params[t]),p=float(_m2.pvalues[t]),
    ci=[float(_m2.conf_int().loc[t,0]),float(_m2.conf_int().loc[t,1])]) for t in ['hp','prolif']]
hp_pr['ols_n']=int(len(_df))
# interaction: is the proliferation effect different inside each ploidy group?
_df['inter']=_df['hp']*_df['prolif']
_m3=_sm.OLS(_df['y'],_sm.add_constant(_df[['hp','prolif','inter']])).fit()
hp_pr['interaction']=dict(coef=float(_m3.params['inter']),p=float(_m3.pvalues['inter']))
# proliferation effect within each ploidy stratum
hp_pr['within']=[]
for lab,mm in [('non-HP',hd=='non-HP'),('HP',hd=='HP')]:
    a,b=L['FCRL2'][mm&p1],L['FCRL2'][mm&p0]
    hp_pr['within'].append(dict(stratum=lab,n_prol=int(len(a)),n_nonprol=int(len(b)),
        prol_med=float(2**np.median(a)-1),nonprol_med=float(2**np.median(b)-1),
        log2fc=float(np.median(a)-np.median(b)),p=float(stats.mannwhitneyu(a,b)[1])))
res['hp_prolif']=hp_pr

# ---- three-way: HP x proliferative x 1q21 ----
_q1=P['Cp_1q21_Call']
_q_gain=_q1==1; _q_neut=_q1==0
_cells3=[]
for hlab,hm in [('non-HP',hd=='non-HP'),('HP',hd=='HP')]:
    for plab,pm in [('non-prolif',p0),('prolif',p1)]:
        for qlab,qm in [('1q neutral',_q_neut),('1q gain',_q_gain)]:
            _cells3.append((f'{hlab} · {plab} · {qlab}', hm&pm&qm))
_MIN=8
_kept=[(k,m) for k,m in _cells3 if int(m.sum())>=_MIN]
_dropped={k:int(m.sum()) for k,m in _cells3 if int(m.sum())<_MIN}
res['hp_prolif_1q']=dict(
    order=[k for k,_ in _kept],
    points={k:[round(float(v),3) for v in np.log1p(Em['FCRL2'][m])] for k,m in _kept},
    n={k:int(m.sum()) for k,m in _kept},
    median={k:float(Em['FCRL2'][m].median()) for k,m in _kept},
    dropped=_dropped, min_n=_MIN,
    kw_p=float(stats.kruskal(*[L['FCRL2'][m].values for _,m in _kept])[1]) if len(_kept)>2 else None,
    n_total=int(sum(int(m.sum()) for _,m in _kept)))
# all three factors together on log2 FCRL2
_d3=pd.DataFrame({'y':L['FCRL2'],'hp':(hd=='HP').astype(float),
                  'prolif':p1.astype(float),'q1q':_q_gain.astype(float)}).dropna()
_m4=_sm.OLS(_d3['y'],_sm.add_constant(_d3[['hp','prolif','q1q']])).fit()
res['hp_prolif_1q']['ols']=[dict(term=t,coef=float(_m4.params[t]),p=float(_m4.pvalues[t]))
                            for t in ['hp','prolif','q1q']]
res['hp_prolif_1q']['ols_n']=int(len(_d3))
print('3-way cells kept:',len(_kept),'dropped(<%d):'%_MIN,_dropped)

# ---- cytogenetic positivity ----
defs={'t(11;14)':P['CCND1_Tx_Call']==1,'t(4;14)':P['WHSC1_Tx_Call']==1,
      't(14;16) / t(14;20)':(P['MAF_Tx_Call']==1)|(P['MAFB_Tx_Call']==1),
      'HP':P['Hyperdiploid_Call']==1,'MYC translocation':P['MYC_Tx_Call']==1,
      'All genotyped':P['Hyperdiploid_Call'].notna()}
res['cyto_points']={k:[round(float(v),3) for v in np.log1p(Em['FCRL2'][m.fillna(False)])]
                    for k,m in defs.items()}
# TPM view of the same groups. TPM is length-normalised, so it is the unit to use when a
# reader wants to compare this gene's level against other genes' published TPM values.
TH_TPM=26.0   # bimodal boundary for FCRL2 on the TPM scale (see the distribution-shape section)
res['cyto_tpm_cut']=TH_TPM
res['cyto_points_tpm']={k:[round(float(v),3) for v in np.log1p(E['FCRL2'][m.fillna(False)])]
                        for k,m in defs.items()}
res['cyto_order']=list(defs)

# ---- disentangled cytogenetic groups: each lesion alone, then the common co-occurring
# pairs, then the cohort reference. Patients with any other combination are excluded, so a
# patient appears at most once among the clean/pair groups (unlike res['cyto_points']).
_les={'t(11;14)':P['CCND1_Tx_Call']==1,'t(4;14)':P['WHSC1_Tx_Call']==1,
      't(14;16)/t(14;20)':(P['MAF_Tx_Call']==1)|(P['MAFB_Tx_Call']==1),
      'HP':P['Hyperdiploid_Call']==1,'MYC tx':P['MYC_Tx_Call']==1}
_M=pd.DataFrame({k:v.fillna(False) for k,v in _les.items()})
_geno=P['Hyperdiploid_Call'].notna().fillna(False)
_cnt=_M.sum(axis=1)
_clean={f'{k} only':(_M[k]&(_cnt==1)&_geno) for k in _les}
_pairs={f'{a} · {b}':(_M[a]&_M[b]&(_cnt==2)&_geno) for a,b in
        [('HP','MYC tx'),('t(4;14)','HP'),('t(11;14)','HP')]}
_med=lambda m: float(E['FCRL2'][m].median())
_clean_ord=sorted(_clean,key=lambda k:-_med(_clean[k]))          # clean groups by median
_groups=[(k,_clean[k]) for k in _clean_ord]+list(_pairs.items())+[('All genotyped',_geno)]
res['cyto_clean_order']=[k for k,_ in _groups]
res['cyto_clean_points']={k:[round(float(v),3) for v in np.log1p(E['FCRL2'][m])] for k,m in _groups}
res['cyto_clean']=[dict(group=k,n=int(m.sum()),med_tpm=_med(m),
    pct_pos_tpm=float((E['FCRL2'][m]>TH_TPM).mean()*100)) for k,m in _groups]
_keep=_geno&((_cnt==1)|pd.concat(list(_pairs.values()),axis=1).any(axis=1))
res['cyto_clean_excluded']=int((_geno&~_keep).sum())
res['cyto_clean_small']=[k for k,m in _groups if int(m.sum())<8]
print('clean/pair groups:',[(k,int(m.sum())) for k,m in _groups])
print('excluded (other combinations or no lesion):',res['cyto_clean_excluded'])
res['cyto_positivity']=[dict(group=k,n=int(m.fillna(False).sum()),
    pct_pos=float((Em['FCRL2'][m.fillna(False)]>TH).mean()*100),med=float(Em['FCRL2'][m.fillna(False)].median()),
    med_tpm=float(E['FCRL2'][m.fillna(False)].median()),
    pct_pos_tpm=float((E['FCRL2'][m.fillna(False)]>TH_TPM).mean()*100),
    gprc5d_med_tpm=float(E['GPRC5D'][m.fillna(False)].median()),
    gprc5d_med=float(Em['GPRC5D'][m.fillna(False)].median()),
    gprc5d_pct=float((Em['GPRC5D'][m.fillna(False)]>TH).mean()*100)) for k,m in defs.items()]
res['positivity_by_subtype']=[dict(group=l,n=int((I['MS_inferred']==l).sum()),
    fcrl2_med=float(Em['FCRL2'][I['MS_inferred']==l].median()),FCRL2=float((Em['FCRL2'][I['MS_inferred']==l]>TH).mean()*100),
    gprc5d_med=float(Em['GPRC5D'][I['MS_inferred']==l].median()),GPRC5D=float((Em['GPRC5D'][I['MS_inferred']==l]>TH).mean()*100))
    for l in ['CD1','CD2','HP','LB','MF','MS','PR']]

# ---- scatters ----
hdl=hd.fillna('NA').tolist()
def sc(a,b): return [[round(float(x),3),round(float(z),3),c] for x,z,c in zip(np.log1p(Em[a]),np.log1p(Em[b]),hdl)]
res['scatter_fcrl2_gprc5d']=sc('FCRL2','GPRC5D'); res['scatter_fcrl2_fcrl5']=sc('FCRL2','FCRL5')
res['scatter_fcrl2_cd38']=sc('FCRL2','CD38'); res['scatter_fcrl2_ms4a1']=sc('FCRL2','MS4A1')

# ---- survival (baseline set) ----
sa=A.copy(); sa['FCRL2']=y
sa=sa.dropna(subset=['FCRL2','PFS','PFS_FLAG','OS','OS_FLAG']); sa=sa[(sa['OS']>0)&(sa['PFS']>0)]
sa['tert']=pd.qcut(sa['FCRL2'],3,labels=['Low','Mid','High'])
sv={}
for ep,fl in [('PFS','PFS_FLAG'),('OS','OS_FLAG')]:
    cur=[]
    for lv in ['Low','Mid','High']:
        d=sa[sa['tert']==lv]; k=KaplanMeierFitter().fit(d[ep]/30.44,d[fl]); sf=k.survival_function_.reset_index()
        cur.append(dict(label=lv,n=int(len(d)),events=int(d[fl].sum()),
            median=float(k.median_survival_time_) if np.isfinite(k.median_survival_time_) else None,
            t=[round(float(x),2) for x in sf.iloc[:,0]],s=[round(float(x),4) for x in sf.iloc[:,1]]))
    lr=multivariate_logrank_test(sa[ep]/30.44,sa['tert'],sa[fl])
    c=CoxPHFitter().fit(sa[['FCRL2',ep,fl]].rename(columns={ep:'T',fl:'Ev'}),'T','Ev')
    sv[ep]=dict(curves=cur,logrank_p=float(lr.p_value),cox_hr=float(np.exp(c.params_['FCRL2'])),
        cox_p=float(c.summary.loc['FCRL2','p']),n=int(len(sa)))
res['survival']=sv
tc=[]
for g in TARGETS:
    row=dict(gene=g)
    for ep,fl in [('PFS','PFS_FLAG'),('OS','OS_FLAG')]:
        d=A.copy(); d[g]=L[g]; d=d.dropna(subset=[g,ep,fl]); d=d[d[ep]>0]
        c=CoxPHFitter().fit(d[[g,ep,fl]].rename(columns={ep:'T',fl:'Ev'}),'T','Ev')
        row[ep]=dict(hr=float(np.exp(c.params_[g])),ci=[float(np.exp(c.confidence_intervals_.loc[g]).iloc[0]),
            float(np.exp(c.confidence_intervals_.loc[g]).iloc[1])],p=float(c.summary.loc[g,'p']))
    tc.append(row)
res['target_cox']=tc

# ---- longitudinal trajectories ----
traj={}
mult=[p for p,n in PID.value_counts().items() if n>=2]
for g in ['FCRL2','FCRL5','GPRC5D','CD38']:
    lines=[]
    for p in mult:
        idx=[i for i in Eall.index if PID[i]==p]
        idx=sorted(idx,key=lambda i:VN[i])
        lines.append(dict(p=p,v=[int(VN[i]) for i in idx],y=[round(float(np.log1p(Eall[g][i])),3) for i in idx]))
    a=np.array([l['y'][0] for l in lines]); b=np.array([l['y'][-1] for l in lines])
    # values are log1p (natural log) here; convert paired change to log2
    st,pp=stats.wilcoxon(a,b)
    traj[g]=dict(lines=lines,n=len(lines),
        first_med=float(np.expm1(np.median(a))),last_med=float(np.expm1(np.median(b))),
        med_log2fc=float(np.median((b-a))/np.log(2)),p=float(pp),
        pct_up=float((b>a).mean()*100),
        pct_2fold_down=float((((a-b)/np.log(2))>=1).mean()*100),
        pct_2fold_up=float((((b-a)/np.log(2))>=1).mean()*100),
        cross_lo_hi=float((( np.expm1(a)>TH ) & ( np.expm1(b)<=TH )).mean()*100))
res['trajectories']=traj
res['n_traj']=len(mult)
json.dump(res,open(OUT+'mmrf_fcrl2_results_tmm.json','w'))
print('baseline n=',len(BASE),'| tests',len(T),'| traj patients',len(mult))
for t in sorted(T,key=lambda x:x['q'])[:10]: print('  %-32s q=%.2g'%(t['name'],t['q']),[(l['label'],l['n'],round(l['median_tpm'],1)) for l in t['levels']][:6])
print('HRD:',{k:(round(v['hrd_med'],1),round(v['nhrd_med'],1),round(v['log2fc'],2),'%.1e'%v['p']) for k,v in hdd.items()})
print('trisomy:',[(l['label'],l['n'],round(l['median_tpm'],1)) for l in tt['levels']],'q-pending p=%.2g'%tt['p'])
print('traj FCRL2:',{k:v for k,v in traj['FCRL2'].items() if k!='lines'})
print('traj FCRL5:',{k:v for k,v in traj['FCRL5'].items() if k!='lines'})
