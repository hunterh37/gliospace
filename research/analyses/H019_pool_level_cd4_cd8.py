"""H019: class II CD4 vs class I CD8 response rate, unit = pool x draw. Local data only."""
import json, numpy as np, pandas as pd
from scipy.stats import fisher_exact, binomtest
import statsmodels.api as sm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT="research/out/H019/"
rng=np.random.default_rng(19)
d=pd.read_csv("data/dan/4 Immune monitoring/immune_monitoring_peptide_responses_v1.0.csv")
assert d.tested.all()
# pool x draw x class x cell_type unit; pool result is shared by its peptides
g=d.groupby(['timepoint','pool','hla_class','cell_type'])
P=g.agg(n_pep=('peptide_no','nunique'),resp=('responder_SI_ge_2','max'),consistent=('responder_SI_ge_2','nunique'),
        si=('stimulation_index','max')).reset_index()
# class purity of pools
pur=d.groupby(['timepoint','pool'])['hla_class'].nunique()
P['resp']=P.resp.astype(int)
print("mixed-class pools:",int((pur>1).sum()),"| pools with discordant peptide calls:",int((P.consistent>1).sum()))
def wilson(k,n,z=1.96):
    p=k/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return c-h,c+h
def cmp(a,b,label):
    ka,na,kb,nb=a.resp.sum(),len(a),b.resp.sum(),len(b)
    odds,p=fisher_exact([[ka,na-ka],[kb,nb-kb]])
    la,ua=wilson(ka,na); lb,ub=wilson(kb,nb)
    # newcombe diff CI
    pa,pb=ka/na,kb/nb
    dl=pa-pb-np.sqrt((pa-la)**2+(ub-pb)**2); du=pa-pb+np.sqrt((ua-pa)**2+(pb-lb)**2)
    return dict(analysis=label,k_classII_CD4=int(ka),n_classII_CD4=na,rate_II=pa,k_classI_CD8=int(kb),n_classI_CD8=nb,rate_I=pb,
                diff_pp=100*(pa-pb),diff_ci_lo_pp=100*dl,diff_ci_hi_pp=100*du,fisher_p=p,odds_ratio=odds)
A=P[(P.hla_class=='II')&(P.cell_type=='CD4')]; B=P[(P.hla_class=='I')&(P.cell_type=='CD8')]
rows=[cmp(A,B,"all pools")]
rows.append(cmp(A[A.n_pep==1],B[B.n_pep==1],"single-peptide pools only"))
# matched size: stratify by pool size, stratified permutation + CMH-like pooled over sizes
sz_rows=[]
for s in sorted(set(A.n_pep)&set(B.n_pep)):
    r=cmp(A[A.n_pep==s],B[B.n_pep==s],f"pool size {s}"); sz_rows.append(r)
rows+=sz_rows
# matched-size resample: for each size stratum use min(nA,nB) pools per arm, 10000 draws
common=sorted(set(A.n_pep)&set(B.n_pep)); diffs=[]
for _ in range(10000):
    ra=rb=na=nb=0
    for s in common:
        a=A[A.n_pep==s].resp.values; b=B[B.n_pep==s].resp.values; m=min(len(a),len(b))
        ra+=rng.choice(a,m,replace=False).sum(); rb+=rng.choice(b,m,replace=False).sum(); na+=m
    diffs.append((ra-rb)/na)
matched=dict(mean_diff_pp=100*np.mean(diffs),lo=100*np.percentile(diffs,2.5),hi=100*np.percentile(diffs,97.5),frac_ge30=float(np.mean(np.array(diffs)>=.3)),strata=common)
# CD4-only class II vs CD8 calls on class II (reported separately)
II8=P[(P.hla_class=='II')&(P.cell_type=='CD8')]; I4=P[(P.hla_class=='I')&(P.cell_type=='CD4')]
rows.append(cmp(II8,B,"control: class II pools scored CD8 vs class I CD8"))
rows.append(cmp(A,II8,"class II CD4 vs class II CD8 (same pools)"))
rows.append(cmp(I4,B,"control: class I pools CD4 vs class I CD8 (off-target)"))
T=pd.DataFrame(rows); T.to_csv(OUT+"H019_pool_level_tests.csv",index=False)
P.to_csv(OUT+"H019_pool_x_draw_matrix.csv",index=False)
# Peptide-level view (parent H005 unit) for reference
pep=d.drop_duplicates(['timepoint','peptide_no','cell_type'])
# mixed model: GEE logistic with draw as cluster (random-effect proxy), plus draw fixed effects
X=pd.concat([A.assign(cls=1),B.assign(cls=0)]);
Xd=pd.get_dummies(X.timepoint,drop_first=True,dtype=float)
M=sm.GEE(X.resp,sm.add_constant(pd.concat([X[['cls']].astype(float),Xd],axis=1)),groups=X.timepoint,family=sm.families.Binomial(),cov_struct=sm.cov_struct.Exchangeable()).fit()
# draw as 4 clusters is too few for robust GEE SE; add draw-fixed-effect logit with Firth-free penalty check
try:
    L=sm.Logit(X.resp,sm.add_constant(pd.concat([X[['cls']].astype(float),Xd],axis=1))).fit(disp=0)
    logit=dict(coef=float(L.params['cls']),se=float(L.bse['cls']),p=float(L.pvalues['cls']),OR=float(np.exp(L.params['cls'])))
except Exception as e: logit=dict(err=str(e))
# Method 2: per-draw paired difference + permutation of class labels (pool labels) 10000x
per=[]
for t in ['V3','V7','V10','V13']:
    a=A[A.timepoint==t]; b=B[B.timepoint==t]
    per.append(dict(draw=t,n_II=len(a),k_II=int(a.resp.sum()),rate_II=a.resp.mean(),n_I=len(b),k_I=int(b.resp.sum()),rate_I=b.resp.mean(),diff_pp=100*(a.resp.mean()-b.resp.mean())))
PD=pd.DataFrame(per); PD.to_csv(OUT+"H019_per_draw.csv",index=False)
obs=A.resp.mean()-B.resp.mean()
# permutation: shuffle class label across pools within draw (keeps draw structure)
Z=pd.concat([A.assign(cls=1),B.assign(cls=0)]).reset_index(drop=True)
cnt=0; pd_cnt=0; pdobs=PD.diff_pp.mean()
for _ in range(10000):
    lab=Z.cls.copy()
    for t,ix in Z.groupby('timepoint').groups.items(): lab.loc[ix]=rng.permutation(Z.loc[ix,'cls'].values)
    df=Z.resp[lab==1].mean()-Z.resp[lab==0].mean()
    cnt+= df>=obs
    pdm=np.mean([ (Z.resp[(Z.timepoint==t)&(lab==1)].mean()-Z.resp[(Z.timepoint==t)&(lab==0)].mean()) for t in ['V3','V7','V10','V13']])
    pd_cnt+= pdm>=pdobs/100
perm=dict(obs_diff_pp=100*obs,p_perm_pooled=(cnt+1)/10001,mean_per_draw_diff_pp=pdobs,p_perm_per_draw_mean=(pd_cnt+1)/10001,n_draws_positive=int((PD.diff_pp>0).sum()))
# known-positive check: V3 class II pool 7 has SI 68 on both CD4 and CD8 (lab "++++"); strong calls recur
kp=P[P.si>=10].shape[0]
# negative control: pools tested with CD4/CD8 at class mismatched -> false-positive proxy = class I CD4 + class II CD8 rates
fp=dict(classI_CD4=f"{int(I4.resp.sum())}/{len(I4)}",classII_CD8=f"{int(II8.resp.sum())}/{len(II8)}")
# sensitivity: drop V10,V13 (low-sensitivity flagged)
S=cmp(A[A.timepoint.isin(['V3','V7'])],B[B.timepoint.isin(['V3','V7'])],"V3+V7 only (no low-sensitivity flag)")
pd.DataFrame([S]).to_csv(OUT+"H019_sensitivity_unflagged_draws.csv",index=False)
res=dict(main=rows[0],single=rows[1],matched_resample=matched,logit_draw_fixed=logit,permutation=perm,
         offtarget_control=fp,sens_V3V7=S,mixed_class_pools=int((pur>1).sum()),n_strong_pools=int(kp))
json.dump(res,open(OUT+"H019_results.json","w"),indent=1,default=float)
# chain export for viz: per draw per peptide class/cell-type response, pool membership
chain=dict(description="H019 chain: pool x draw units; edges peptide->pool per draw",
  draws=[dict(draw=t,units=[dict(pool=int(r.pool),cls=r.hla_class,cell=r.cell_type,n_pep=int(r.n_pep),resp=int(r.resp),si=None if pd.isna(r.si) else float(r.si)) for r in P[P.timepoint==t].itertuples()]) for t in ['V3','V7','V10','V13']],
  summary=dict(rate_classII_CD4=float(A.resp.mean()),rate_classI_CD8=float(B.resp.mean()),diff_pp=float(100*obs),fisher_p=float(rows[0]['fisher_p'])))
json.dump(chain,open(OUT+"chain.json","w"),indent=1)
json.dump(dict(units="pool x draw",value_ranges=dict(resp=[0,1]),n_units=len(P)),open(OUT+"chain.meta.json","w"))
# figure
fig,ax=plt.subplots(1,2,figsize=(10,4))
lab=["Class II\nCD4","Class II\nCD8","Class I\nCD4","Class I\nCD8"]; sets=[A,II8,I4,B]
for i,s in enumerate(sets):
    k,n=s.resp.sum(),len(s); lo,hi=wilson(k,n); ax[0].bar(i,k/n,color="#1f77b4" if i in(0,3) else "#bbbbbb"); ax[0].errorbar(i,k/n,[[k/n-lo],[hi-k/n]],color="k",capsize=3); ax[0].text(i,hi+.02,f"{k}/{n}",ha="center")
ax[0].set_xticks(range(4)); ax[0].set_xticklabels(lab); ax[0].set_ylim(0,1.1); ax[0].set_ylabel("pool x draw response rate (SI>=2)"); ax[0].set_title("Pool-level rates, Wilson 95% CI")
x=np.arange(4); ax[1].bar(x-.2,PD.rate_II,.4,label="class II CD4"); ax[1].bar(x+.2,PD.rate_I,.4,label="class I CD8"); ax[1].set_xticks(x); ax[1].set_xticklabels(PD.draw); ax[1].legend(); ax[1].set_title("Per draw"); ax[1].set_ylim(0,1.1)
plt.tight_layout(); plt.savefig(OUT+"H019_pool_rates.png",dpi=150)
pd.set_option('display.width',250); print(T.round(4).to_string()); print(json.dumps({k:v for k,v in res.items() if k not in('main','single')},indent=1,default=float)); print(PD)
