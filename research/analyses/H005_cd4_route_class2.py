"""H005: CD4 route open. Class II machinery in myeloid cells (scRNA Flex) and class II vs class I vaccine peptide responses.
Prereg prediction/kill criteria are in the ledger and are not edited here.
Myeloid = 'Microglia' annotation (doublet classes excluded; 'Microglia' is the only myeloid label).
Controls: malignant cells and T/NK cells for same genes; permutation of class labels for the peptide test; housekeeping gene.
Second method: bulk RNA TPM (CeGaT) for the same genes; per-draw rates and sign test for peptides.
"""
import json, warnings, glob
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc
from scipy.stats import fisher_exact, binomtest
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
ROOT = Path("/Users/hunter/Dev/OpenAstro"); D = ROOT/"data/dan/3 Single cell/Single-cell transcriptomics data"
OUT = ROOT/"research/out/H005"; OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261206)
GENES = ["HLA-DRA","CD74","CIITA"]; EXTRA = ["HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","PTPRC","CD3E","AIF1","ACTB"]
def wilson(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return c-h,c+h

# ---------- scRNA
ad = sc.read_10x_h5(D/"sample_filtered_feature_bc_matrix.h5"); ad.var_names_make_unique()
ann = pd.read_csv(D/"DanS_singlecell_celltype_annotation.csv", index_col=0)["Celltype annotation"]
ann = ann.str.replace(r"\s+"," ",regex=True).str.strip().replace({"Dividing cells (NPC/OPC-like)":"Dividing"}).fillna("Unannotated")
ad = ad[ad.obs_names.isin(ann.index)].copy(); ad.obs["ct"]=ann.loc[ad.obs_names].values
present = {g:(g in ad.var_names) for g in GENES+EXTRA}; print("probes", present)
pd.Series(present,name="probe_present").to_csv(OUT/"probe_presence.csv")
raw = ad.X.tocsc(); sc.pp.normalize_total(ad,target_sum=1e4); sc.pp.log1p(ad)
grp = {"Myeloid (Microglia)":["Microglia"],"Malignant":["NPC-like","OPC-like","AC-like","MES-like","Dividing"],
       "T/NK":["T / NK cells"],"Oligodendrocyte":["Mature oligodendrocytes"],"Endothelium":["Vascular endothelium (BBB)"]}
rows=[]
for gname,cts in grp.items():
    m = ad.obs.ct.isin(cts).values; n=int(m.sum())
    for g in [x for x in GENES+EXTRA if present[x]]:
        j = ad.var_names.get_loc(g); umi = np.asarray(raw[m][:,j].todense()).ravel(); lx = np.asarray(ad.X[m][:,j].todense()).ravel()
        k=int((umi>0).sum()); lo,hi=wilson(k,n)
        bs=[(rng.choice(umi,n)>0).mean() for _ in range(500)]
        rows.append(dict(group=gname,gene=g,n_cells=n,n_detect=k,detect_rate=k/n,wilson_lo=lo,wilson_hi=hi,boot_lo=np.percentile(bs,2.5),boot_hi=np.percentile(bs,97.5),mean_log=lx.mean()))
sct = pd.DataFrame(rows); sct.to_csv(OUT/"scrna_detection.csv",index=False); print(sct[sct.gene.isin(GENES+["ACTB"])].round(3).to_string())

# permutation control: detection rate in myeloid vs random equal-size cell sets
my = ad.obs.ct.eq("Microglia").values; perm=[]
for g in [x for x in GENES if present[x]]:
    j=ad.var_names.get_loc(g); u=(np.asarray(raw[:,j].todense()).ravel()>0); obs=u[my].mean()
    nulls=[u[rng.choice(len(u),my.sum(),replace=False)].mean() for _ in range(500)]
    perm.append(dict(gene=g,myeloid_rate=obs,null_mean=np.mean(nulls),null_p95=np.percentile(nulls,95),p_perm=(1+sum(x>=obs for x in nulls))/501))
pd.DataFrame(perm).to_csv(OUT/"scrna_permutation_control.csv",index=False); print(pd.DataFrame(perm).round(4))

# ---------- second method: bulk RNA
bulk_note="not run"; brow=[]
try:
    f=glob.glob(str(ROOT/"data/dan/1 Genomics/Exome + RNA, CeGaT/DS-CeGaT-Raw-RNA-Sequencing-TPM.csv"))[0]
    b=pd.read_csv(f,encoding="utf-8-sig",thousands=","); b.columns=[c.strip() for c in b.columns]
    gc="Gene Name"; tc="Transcripts per Million"
    b=pd.to_numeric(b.set_index(gc)[tc].astype(str).str.replace(",","").str.strip(),errors="coerce"); b=b[~b.index.duplicated()]
    q=lambda g:(b<b[g]).mean() if g in b.index else np.nan
    for g in GENES+["HLA-DRB1","PTPRC","CD3E","ACTB"]:
        brow.append(dict(gene=g,tpm=b.get(g,np.nan),pct_rank_of_genes=q(g)))
    bulk_note="ok"
except Exception as e: bulk_note=f"failed: {e}"
bt=pd.DataFrame(brow); bt.to_csv(OUT/"bulk_rna_class2.csv",index=False); print(bulk_note); print(bt.round(2))

# ---------- immune monitoring
im = pd.read_csv(glob.glob(str(ROOT/"data/dan/4*/immune_monitoring_peptide_responses_v1.0.csv"))[0])
im["resp"]=im.responder_SI_ge_2.astype(bool)   # SI>=2; 'trend (SI<2)' not counted
def rate(df):
    pp=df.groupby(["hla_class","peptide_no"]).resp.any().reset_index()
    out={}
    for c in ["I","II"]:
        x=pp[pp.hla_class==c].resp; out[c]=(int(x.sum()),len(x))
    return out
res=[]
def cmp(label,df):
    r=rate(df); (k1,n1),(k2,n2)=r["I"],r["II"]; p=fisher_exact([[k2,n2-k2],[k1,n1-k1]])[1]
    l1,h1=wilson(k1,n1); l2,h2=wilson(k2,n2)
    res.append(dict(analysis=label,classI=f"{k1}/{n1}",rateI=k1/n1,I_lo=l1,I_hi=h1,classII=f"{k2}/{n2}",rateII=k2/n2,II_lo=l2,II_hi=h2,diff_II_minus_I=k2/n2-k1/n1,fisher_p=p))
cmp("primary: any CD4/CD8 response, any draw, SI>=2",im)
cmp("matched: classI->CD8, classII->CD4, any draw",im[((im.hla_class=="I")&(im.cell_type=="CD8"))|((im.hla_class=="II")&(im.cell_type=="CD4"))])
cmp("any response, SI>=2, high-sensitivity wells only",im[~im.low_sensitivity_flag.astype(bool)])
# per-draw (second method)
dr=[]
for d,g in im.groupby("blood_draw"):
    r=rate(g); (k1,n1),(k2,n2)=r["I"],r["II"]; dr.append(dict(draw=d,classI=f"{k1}/{n1}",rateI=k1/n1,classII=f"{k2}/{n2}",rateII=k2/n2,diff=k2/n2-k1/n1))
    cmp(f"per-draw {d}",g)
dr=pd.DataFrame(dr); dr.to_csv(OUT/"peptide_rates_per_draw.csv",index=False)
nonzero=dr[dr["diff"]!=0]; ge=int((nonzero["diff"]>0).sum()); sign_p=binomtest(ge,len(nonzero),0.5).pvalue if len(nonzero) else np.nan
# permutation control on primary: shuffle class labels across 18 peptides
pp=im.groupby(["hla_class","peptide_no"]).resp.any().reset_index(); obs=pp[pp.hla_class=="II"].resp.mean()-pp[pp.hla_class=="I"].resp.mean()
lab=pp.hla_class.values.copy(); nd=[]
for _ in range(5000):
    l=rng.permutation(lab); nd.append(pp.resp[l=="II"].mean()-pp.resp[l=="I"].mean())
perm_p=(1+sum(abs(x)>=abs(obs) for x in nd))/5001
pr=pd.DataFrame(res); pr.to_csv(OUT/"peptide_class_rates.csv",index=False); print(pr.round(3).to_string()); print(dr); print("sign",ge,len(nonzero),sign_p,"perm",perm_p)
im.groupby(["blood_draw","hla_class","peptide_no","peptide","gene","protein_change","cell_type"]).agg(si=("stimulation_index","max"),resp=("resp","any")).reset_index().to_csv(OUT/"peptide_responses_tidy.csv",index=False)

# ---------- verdict
mrow=sct[(sct.group=="Myeloid (Microglia)")&sct.gene.isin(GENES)].set_index("gene")
prim=pr.iloc[0]
PG=[g for g in GENES if present[g]]
c_rate=all(mrow.loc[g,"detect_rate"]>=0.5 for g in PG)
kill_sc=any(mrow.loc[g,"detect_rate"]<0.20 for g in ["HLA-DRA","CD74"] if present[g])
c_pep=prim.rateII>=prim.rateI; kill_pep=prim.rateI-prim.rateII>=0.20
summ=dict(myeloid_detect={g:float(mrow.loc[g,"detect_rate"]) for g in PG},probes_absent=[g for g in GENES if not present[g]],myeloid_n=int(mrow.n_cells.iloc[0]),
 primary=prim.to_dict(),sign_test=dict(draws_II_ge_I=ge,nonzero_draws=len(nonzero),p=float(sign_p)),perm_p=float(perm_p),
 prediction_part1=bool(c_rate),prediction_part2=bool(c_pep),kill_sc=bool(kill_sc),kill_pep=bool(kill_pep),bulk=bulk_note)
json.dump(summ,open(OUT/"summary.json","w"),indent=1,default=float); print(json.dumps(summ,indent=1,default=float))

# ---------- figures
fig,ax=plt.subplots(1,2,figsize=(11,4))
gs=[g for g in GENES if present[g]]+["ACTB"]; sub=sct[sct.gene.isin(gs)]; w=0.16
for i,(gn,df) in enumerate(sub.groupby("group")):
    df=df.set_index("gene").loc[gs]; ax[0].bar(np.arange(len(gs))+i*w,df.detect_rate,w,yerr=[df.detect_rate-df.wilson_lo,df.wilson_hi-df.detect_rate],label=gn)
ax[0].axhline(.5,ls="--",c="k",lw=.8); ax[0].axhline(.2,ls=":",c="r",lw=.8); ax[0].set_xticks(np.arange(len(gs))+2*w); ax[0].set_xticklabels(gs); ax[0].set_ylabel("fraction of cells UMI>0"); ax[0].legend(fontsize=7)
ax[0].set_title("Class II genes by cell group")
x=np.arange(len(dr)); ax[1].bar(x-.2,dr.rateI,.4,label="class I (10)"); ax[1].bar(x+.2,dr.rateII,.4,label="class II (8)")
ax[1].set_xticks(x); ax[1].set_xticklabels(dr.draw,fontsize=7); ax[1].set_ylabel("peptides with response (SI>=2)"); ax[1].legend(); ax[1].set_title("Responses per draw")
plt.tight_layout(); plt.savefig(OUT/"H005_class2_overview.png",dpi=150)
