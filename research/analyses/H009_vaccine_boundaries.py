"""H009: vaccine response SI before vs after pembrolizumab (15 Apr 2026); dexamethasone and lymphocyte context. Local data only."""
import json, re, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT="research/out/H009/"; D="data/dan/"
rng=np.random.default_rng(9); NB=10000
PEMBRO=pd.Timestamp("2026-04-15")
d=pd.read_csv(D+"4 Immune monitoring/immune_monitoring_peptide_responses_v1.0.csv",parse_dates=['blood_draw','last_vacc_date'])
# unit = pool x draw x class x cell_type (pool result shared by its peptides); keys include pool_peptides
P=d.groupby(['blood_draw','timepoint','pool','hla_class','pool_peptides','cell_type']).agg(
    si=('stimulation_index','max'),resp=('responder_SI_ge_2','max'),low=('low_sensitivity_flag','max'),
    n_pep=('peptide_no','nunique')).reset_index()
P['post']=P.blood_draw>PEMBRO
P['resp']=P.resp.astype(bool)
print("pool units",len(P),"responding",P.resp.sum())
R=P[P.resp].copy()
def fold(a,b): return np.mean(b)/np.mean(a)
def boot(pre,post,n=NB):
    f=[fold(rng.choice(pre,len(pre)),rng.choice(post,len(post))) for _ in range(n)]
    return np.percentile(f,[2.5,97.5])
rows=[]
def summarize(label,sub):
    pre=sub[~sub.post].si.values; post=sub[sub.post].si.values
    if len(pre)==0 or len(post)==0: return
    f=fold(pre,post); lo,hi=boot(pre,post)
    fl=np.mean(pre)/np.mean(post)
    rows.append(dict(subset=label,n_pre=len(pre),n_post=len(post),mean_pre=pre.mean(),mean_post=post.mean(),
      median_pre=np.median(pre),median_post=np.median(post),fold_post_over_pre=f,ci_lo=lo,ci_hi=hi,
      fold_max_direction=max(f,1/f),mwu_p=mannwhitneyu(pre,post).pvalue))
summarize("all responding pools",R)
summarize("CD4 only",R[R.cell_type=="CD4"])
summarize("CD8 only (n post=1)",R[R.cell_type=="CD8"])
summarize("class II",R[R.hla_class=="II"]); summarize("class I",R[R.hla_class=="I"])
summarize("V10 (last pre) vs V13",R[R.timepoint.isin(["V10","V13"])])
summarize("log-scale geometric mean, all",R.assign(si=np.log(R.si)))  # geometric; fold = exp(diff) computed below
T=pd.DataFrame(rows)
g=T.subset=="log-scale geometric mean, all"
T.loc[g,['mean_pre','mean_post']]=np.exp(T.loc[g,['mean_pre','mean_post']].values)
T.loc[g,'fold_post_over_pre']=T.loc[g,'mean_post']/T.loc[g,'mean_pre']
T.loc[g,['ci_lo','ci_hi']]=np.nan  # log-ratio form not comparable
T.loc[g,['median_pre','median_post','fold_max_direction','mwu_p']]=[np.nan]*4
T.to_csv(OUT+"fold_change_pre_post.csv",index=False); print(T.round(3).to_string())
# per-draw descriptive table
pd_=P.groupby(['timepoint','blood_draw']).agg(pools=('resp','size'),responding=('resp','sum'),low_flag=('low','max')).reset_index()
pd_["mean_SI_responders"]=[R[R.timepoint==t].si.mean() for t in pd_.timepoint]
pd_["median_SI_responders"]=[R[R.timepoint==t].si.median() for t in pd_.timepoint]
pd_["mean_SI_responders_CD4"]=[R[(R.timepoint==t)&(R.cell_type=="CD4")].si.mean() for t in pd_.timepoint]
pd_["mean_SI_responders_CD8"]=[R[(R.timepoint==t)&(R.cell_type=="CD8")].si.mean() for t in pd_.timepoint]
# last dose, days since last dose
pd_["last_dose_no"]=[d[d.timepoint==t].last_vacc_no.iloc[0] for t in pd_.timepoint]
pd_["days_since_last_dose"]=[(b-d[d.timepoint==t].last_vacc_date.iloc[0]).days for t,b in zip(pd_.timepoint,pd_.blood_draw)]
# lab context: lymphocytes, dexamethasone
L=pd.read_csv(D+"6 Clinical/Lab-results_full_2023-11_to_2026-12.csv",parse_dates=['Date'])
A=L[L.Test.str.contains("bs.*ymph|ymphocyte.*bsolute|ymphocytes Absolute",case=False,regex=True)].copy()
A['v']=pd.to_numeric(A.Value,errors='coerce'); A['K_uL']=np.where(A.Unit.str.contains("cells/uL"),A.v/1000,A.v)
A=A.dropna(subset=['K_uL']).sort_values('Date')[['Date','Lab','K_uL']]
A.to_csv(OUT+"lymphocytes_abs.csv",index=False)
def nearest(dt):
    k=(A.Date-dt).abs().idxmin(); return A.loc[k,'Date'],A.loc[k,'K_uL']
for i,r in pd_.iterrows():
    dt,v=nearest(r.blood_draw); pd_.loc[i,'nearest_lymph_date']=dt; pd_.loc[i,'lymph_K_uL']=v
    pd_.loc[i,'lymph_gap_days']=(dt-r.blood_draw).days
# dexamethasone/steroid mentions from notes
dex=[]
for l in open(D+"6 Clinical/Clinical-notes_all_2023-12_to_2026-11.jsonl"):
    r=json.loads(l)
    for m in re.finditer(r'(?i)(dexameth|decadron|prednis|medrol|steroids?:\s*\w+|hydrocort)',r['text']):
        dex.append(dict(date=r['date'],specialty=r['specialty'],ctx=r['text'][max(0,m.start()-80):m.end()+100].replace('\n',' ')))
X=pd.DataFrame(dex); X.to_csv(OUT+"steroid_mentions.csv",index=False)
# dexamethasone intervals: systemic course ended with taper (last rx 2024-01-31 notes); single 8 mg intra-op dose 2025-01-21
dex_events=[("2023-12-19","2024-02-15","systemic dexamethasone with taper (last note listing 2024-01-31); end date upper bound"),
            ("2025-01-21","2025-01-21","single 8 mg intra-op dose, thyroid surgery"),
            ("2023-12-28","2023-12-28","intra-op dose, craniotomy")]
doses=[("2025-04-01",1),("2025-04-02",2),("2025-04-03",3),("2025-04-04",4),("2025-05-14",5),("2025-06-25",6),("2025-07-23",7),
       ("2025-09-24",8),("2025-11-18",9),("2026-01-19",10),("2026-04-21",11),("2026-07-20",12),("2026-10-20",13)]
# dose numbering in the timeline: draw V3 follows dose 2, V13 labels dose 13 same day; CSV says last_vacc_no 12 before V13
dd=[]
for dt,n in doses:
    t=pd.Timestamp(dt); hit=[e for e in dex_events if (t-pd.Timestamp(e[1])).days<=14 and (t-pd.Timestamp(e[0])).days>=0 and not(pd.Timestamp(e[1])>t)]
    prev=[(t-pd.Timestamp(e[1])).days for e in dex_events if pd.Timestamp(e[1])<=t]
    dd.append(dict(dose=n,date=dt,steroid_within_14d=bool(hit),days_since_last_steroid=min(prev) if prev else np.nan,
                   lymph_K_uL=nearest(t)[1],lymph_gap_days=(nearest(t)[0]-t).days))
DD=pd.DataFrame(dd); DD.to_csv(OUT+"doses_steroid_lymph.csv",index=False); print(DD.to_string())
pd_.to_csv(OUT+"per_draw_table.csv",index=False); print(pd_.round(2).to_string())
# 14 days before each draw as well
chk_draw=[]
for _,r in pd_.iterrows():
    chk_draw.append(dict(draw=r.timepoint,steroid_within_14d_of_last_dose=any(
        0<=(d[d.timepoint==r.timepoint].last_vacc_date.iloc[0]-pd.Timestamp(e[1])).days<=14 for e in dex_events)))
print(chk_draw)
# ---- controls ----
# C1 permutation: shuffle post label across responding pools keeping n_post fixed
pre=R[~R.post].si.values; post=R[R.post].si.values; obs=fold(pre,post)
allv=R.si.values; npost=len(post)
perm=np.array([ (lambda s: s[:npost].mean()/s[npost:].mean())(rng.permutation(allv)) for _ in range(NB)])
p_perm=(np.sum(np.abs(np.log(perm))>=abs(np.log(obs)))+1)/(NB+1)
# C2 alternative cut points: fold between draws before and after each boundary
cuts=[]
for k,tp in enumerate(["V3","V7","V10","V13"][1:],1):
    b=R.timepoint.isin(["V3","V7","V10","V13"][k:])
    a,bb=R[~b].si.values,R[b].si.values
    cuts.append(dict(cut_before=tp,n_a=len(a),n_b=len(bb),fold=bb.mean()/a.mean(),mwu_p=mannwhitneyu(a,bb).pvalue))
C=pd.DataFrame(cuts); C.to_csv(OUT+"control_alternative_cuts.csv",index=False); print(C.round(3).to_string())
# C3 negative control: no-response pools cannot be graded for SI; count lab-called "no response" pools per draw and
#    check the SI is blank for all of them (no SI inflation from non-responders)
nr=P[~P.resp]; print("non-responding pools with SI value:",int(nr.si.notna().sum()),"of",len(nr))
# C4 known positive: IDH1 R132H CD4 response (report: strong CD4 to IDH1 R132H at V7, V10)
idh=d[(d.gene=="IDH1")&(d.cell_type=="CD4")][['timepoint','pool','pool_peptides','stimulation_index','response_category']].drop_duplicates()
idh.to_csv(OUT+"control_known_positive_idh1.csv",index=False); print(idh.to_string())
# C5 class-matched control: class I CD8 pools over same draws
cls=R.groupby(['timepoint','hla_class','cell_type']).si.agg(['count','mean','median']).reset_index(); cls.to_csv(OUT+"control_by_class_draw.csv",index=False)
print(cls.to_string())
# ---- second method: rank-based, per matched peptide-set pool across draws ----
# pools with the same peptide set and class in pre and post: Mann-Whitney over all tested pools (non-responders ties at bottom rank)
Q=P.copy(); Q['rank_si']=Q.si.fillna(0)  # SI blank = no response, rank below all graded SI (graded trend SI<2 exists, set to its value)
u=mannwhitneyu(Q[~Q.post].rank_si,Q[Q.post].rank_si); 
# matched pairs: same pool_peptides string, class, cell_type in V10 and V13
m=Q[Q.timepoint.isin(["V10","V13"])].pivot_table(index=['pool_peptides','hla_class','cell_type'],columns='timepoint',values='rank_si',aggfunc='max').dropna()
from scipy.stats import wilcoxon
try: w=wilcoxon(m.V13,m.V10); wp=w.pvalue
except Exception as e: wp=np.nan
mm=m[(m.V10>0)|(m.V13>0)]
rk=dict(mwu_all_pools_p=u.pvalue,rank_biserial=1-2*u.statistic/(len(Q[~Q.post])*len(Q[Q.post])),
        matched_pairs=len(m),matched_nonzero=len(mm),matched_V13_higher=int((mm.V13>mm.V10).sum()),matched_V13_lower=int((mm.V13<mm.V10).sum()),wilcoxon_p=wp)
print(rk)
# responder-rate (pools) pre vs post as an independent summary
rate=P.groupby('post').resp.agg(['sum','count']); print(rate)
# decision
r0=T.iloc[0]; res=dict(obs_fold=obs,ci=[r0.ci_lo,r0.ci_hi],perm_p=p_perm,n_pre=len(pre),n_post=len(post),rank=rk,
    steroid_any_within14=bool(DD.steroid_within_14d.any()),responder_rate=rate.to_dict())
json.dump(res,open(OUT+"summary.json","w"),indent=1,default=float)
# ---- figures ----
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
cols={"CD4":"#1f77b4","CD8":"#d62728"}
for tp,x in zip(["V3","V7","V10","V13"],range(4)):
    for ct in ["CD4","CD8"]:
        v=R[(R.timepoint==tp)&(R.cell_type==ct)].si.values
        ax[0].scatter(np.full(len(v),x)+rng.uniform(-.1,.1,len(v))+(0.12 if ct=="CD8" else -0.12),v,c=cols[ct],label=ct if x==0 else None,s=22,alpha=.8)
ax[0].set_yscale("log"); ax[0].set_xticks(range(4)); ax[0].set_xticklabels(["V3\nApr25","V7\nJul25","V10\nJan26","V13\nOct26"])
ax[0].axvline(2.5,color="k",ls="--"); ax[0].text(2.55,ax[0].get_ylim()[0]*1.2,"pembrolizumab\n15 Apr 2026",fontsize=8)
ax[0].set_ylabel("stimulation index, responding pools"); ax[0].legend(frameon=False); ax[0].set_title("Responding pools per draw")
ax[1].hist(np.log2(perm),bins=60,color="#bbb"); ax[1].axvline(np.log2(obs),color="r"); ax[1].axvline(np.log2(1.5),color="k",ls=":"); ax[1].axvline(-np.log2(1.5),color="k",ls=":")
ax[1].set_xlabel("log2 fold change post/pre under label permutation"); ax[1].set_title(f"Permutation, observed {obs:.2f}x, p={p_perm:.2f}")
plt.tight_layout(); plt.savefig(OUT+"fig1_si_by_draw_permutation.png",dpi=130)
fig,ax=plt.subplots(figsize=(8,3.4)); ax.plot(A.Date,A.K_uL,".-",c="#555"); ax.axhline(1.0,c="r",ls=":"); 
for dt,n in doses: ax.axvline(pd.Timestamp(dt),c="#1f77b4",alpha=.4)
for tp,b in zip(pd_.timepoint,pd_.blood_draw): ax.axvline(b,c="g",ls="--",alpha=.6)
ax.axvline(PEMBRO,c="k"); ax.set_ylabel("abs lymphocytes, K/uL"); ax.set_title("Lymphocytes; blue doses, green draws, black pembrolizumab")
plt.tight_layout(); plt.savefig(OUT+"fig2_lymphocytes_doses_draws.png",dpi=130)
# ---- timeline export ----
tl=dict(draws=[dict(label=r.timepoint,date=str(r.blood_draw.date()),pools=int(r.pools),responding=int(r.responding),
        mean_SI_responders=float(r.mean_SI_responders),low_sensitivity=bool(r.low_flag),lymph_K_uL=float(r.lymph_K_uL)) for r in pd_.itertuples()],
        doses=[dict(n=int(r.dose),date=r.date,steroid_within_14d=bool(r.steroid_within_14d),lymph_K_uL=float(r.lymph_K_uL)) for r in DD.itertuples()],
        events=[dict(date="2026-04-15",label="pembrolizumab start")],
        fold_post_over_pre=float(obs),fold_ci=[float(r0.ci_lo),float(r0.ci_hi)])
json.dump(tl,open(OUT+"timeline.json","w"),indent=1)
open(OUT+"timeline.json.md","w").write("Timeline export for H009. draws: SI summary per immune-monitoring draw (responding pools = SI>=2, unit pool x class x cell type). "
 "doses: vaccine doses with steroid flag and nearest absolute lymphocyte count (K/uL, gap up to weeks). events: pembrolizumab. Source: immune_monitoring_peptide_responses_v1.0.csv, Timeline CSV, notes JSONL, lab CSV. Script research/analyses/H009_vaccine_boundaries.py.\n")
