"""H002: class I antigen presentation expression by tumor cell state (Dan, 10x Flex single-cell).

Follows the preregistered analysis_plan in the ledger. Deviations, all documented in the output:
  * HLA-A/HLA-B/HLA-C, GAPDH, RPLP0 and HLA-E have no probes in this Flex panel. The preregistered
    5-gene score cannot be computed. Results are reported for (a) the preregistered set restricted to
    present genes (B2M, TAP1) and (b) a class I pathway substitute set fixed before looking at state
    differences (B2M, TAP1, TAP2, TAPBP, PSMB8, PSMB9, NLRC5). Neither is the preregistered score.
  * leidenalg/igraph are not installed; k-means on the provided PCs within state stands in for
    Leiden subclusters (about 250 cells each).
"""
import json, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc
from scipy.stats import mannwhitneyu
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

ROOT = Path("/Users/hunter/Dev/OpenAstro")
D = ROOT / "data/dan/3 Single cell/Single-cell transcriptomics data"
OUT = ROOT / "research/out/H002"; (OUT / "genes").mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261206)

PREREG = ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1"]
SUBST = ["B2M", "TAP1", "TAP2", "TAPBP", "PSMB8", "PSMB9", "NLRC5"]
HK_PREREG = ["ACTB", "GAPDH", "RPLP0"]
HK_SUBST = ["ACTB", "PPIA", "UBC", "YWHAZ", "HPRT1", "TBP"]
LOW = ["NPC-like", "OPC-like"]; HIGH = ["MES-like", "AC-like"]
STATES = ["NPC-like", "OPC-like", "AC-like", "MES-like", "Dividing"]

# ---- load
ad = sc.read_10x_h5(D / "sample_filtered_feature_bc_matrix.h5"); ad.var_names_make_unique()
ann = pd.read_csv(D / "DanS_singlecell_celltype_annotation.csv", index_col=0)["Celltype annotation"]
ann = ann.str.replace(r"\s+", " ", regex=True).str.strip()
ann = ann.replace({"Dividing cells (NPC/OPC-like)": "Dividing"}).fillna("Unannotated")
ad = ad[ad.obs_names.isin(ann.index)].copy()
ad.obs["state"] = ann.loc[ad.obs_names].values
ad.obs["umi"] = np.asarray(ad.X.sum(1)).ravel()
print("cells", ad.n_obs, "genes", ad.n_vars)
present = {g: g in ad.var_names for g in sorted(set(PREREG + SUBST + HK_PREREG + HK_SUBST + ["HLA-E"]))}
print("probe presence", present)
pd.Series(present, name="in_features").to_csv(OUT / "probe_presence.csv")
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
ad.X = sp.csc_matrix(ad.X)  # fast column access
mal = ad[ad.obs.state.isin(LOW + HIGH + ["Dividing"])].copy()
print("tumor cells", mal.n_obs, "(expected 37706)")
comp = mal[mal.obs.state.isin(LOW + HIGH)].copy()   # NPC/OPC vs MES/AC
mal.X = sp.csc_matrix(mal.X); comp.X = sp.csc_matrix(comp.X)
comp.obs["grp"] = np.where(comp.obs.state.isin(LOW), "low", "high")
print(comp.obs.state.value_counts().to_dict())

def dense(a, g):
    x = a[:, g].X
    return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()

# z-score each gene over comparison cells, score = mean z
def zscore_mat(a, genes):
    M = np.column_stack([dense(a, g) for g in genes]).astype(float)
    return (M - M.mean(0)) / (M.std(0) + 1e-12)
def score(a, genes): return zscore_mat(a, genes).mean(1)

def cohen_d(lo, hi):  # positive when low group is lower than high group
    sp_ = np.sqrt(((len(lo)-1)*lo.var(ddof=1)+(len(hi)-1)*hi.var(ddof=1))/(len(lo)+len(hi)-2))
    return (hi.mean()-lo.mean())/sp_
def compare(s, grp, boot=1000):
    lo, hi = s[grp == "low"], s[grp == "high"]
    d = cohen_d(lo, hi)
    p = mannwhitneyu(lo, hi, alternative="two-sided").pvalue
    bs = [cohen_d(rng.choice(lo, len(lo)), rng.choice(hi, len(hi))) for _ in range(boot)]
    return dict(d=d, p=p, ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5),
                mean_low=lo.mean(), mean_high=hi.mean())
grp = comp.obs.grp.values
umi = np.log(comp.obs.umi.values)

def resid(s, x):
    A = np.column_stack([np.ones_like(x), x]); b = np.linalg.lstsq(A, s, rcond=None)[0]; return s - A @ b

rows = []
def run(name, genes, kind):
    genes = [g for g in genes if g in comp.var_names]
    if not genes: return
    s = score(comp, genes)
    r = compare(s, grp); r2 = compare(resid(s, umi), grp, boot=300)
    rows.append(dict(set=name, kind=kind, genes=",".join(genes), n_genes=len(genes), **r,
                     d_umi_resid=r2["d"], p_umi_resid=r2["p"]))
    return s

s_prereg_present = run("prereg_present_only", PREREG, "primary_restricted")
s_subst = run("class1_pathway_substitute", SUBST, "primary_substitute")
run("housekeeping_prereg_present", HK_PREREG, "control")
run("housekeeping_substitute", HK_SUBST, "control")
for g in SUBST: run(f"single_{g}", [g], "single")
for g in HK_SUBST: run(f"single_{g}", [g], "control_single")
# pairwise subsets
for st in [("NPC-like","AC-like"),("NPC-like","MES-like"),("OPC-like","AC-like"),("OPC-like","MES-like")]:
    pass

# negative control: random gene sets of size 7, matched to substitute set by mean-expression bin
means = np.asarray(comp.X.mean(0)).ravel(); varn = np.array(comp.var_names)
ok = means > 0.05
sub_idx = [list(varn).index(g) for g in SUBST if g in varn]
cand = np.where(ok)[0]
null_d = []
for _ in range(1000):
    picks = []
    for i in sub_idx:  # one random gene with mean within +-25% of each real gene
        pool = cand[(np.abs(means[cand]-means[i]) <= 0.25*means[i]) & ~np.isin(cand, sub_idx)]
        picks.append(rng.choice(pool))
    s = np.column_stack([dense(comp, varn[j]) for j in picks]).astype(float)
    s = ((s - s.mean(0)) / (s.std(0)+1e-12)).mean(1)
    null_d.append(cohen_d(s[grp=="low"], s[grp=="high"]))
null_d = np.array(null_d)
d_sub = [r for r in rows if r["set"]=="class1_pathway_substitute"][0]["d"]
p_null = (np.sum(np.abs(null_d) >= abs(d_sub)) + 1) / (len(null_d) + 1)
print("matched random-set null: mean d %.3f sd %.3f; observed %.3f; empirical p %.4f" % (null_d.mean(), null_d.std(), d_sub, p_null))
pd.DataFrame({"null_d": null_d}).to_csv(OUT / "null_random_gene_sets.csv", index=False)

# permutation of state labels (cell level), substitute score
perm = []
for _ in range(1000):
    pg = rng.permutation(grp); perm.append(cohen_d(s_subst[pg=="low"], s_subst[pg=="high"]))
perm = np.array(perm); p_perm = (np.sum(np.abs(perm) >= abs(d_sub)) + 1)/(len(perm)+1)
print("label permutation p", p_perm, "perm d sd", perm.std())

# detection fraction (>0 counts), third view
det = {}
for g in SUBST + ["ACTB"]:
    if g in comp.var_names:
        x = dense(comp, g) > 0
        det[g] = {st: x[comp.obs.state.values == st].mean() for st in STATES[:4]}
pd.DataFrame(det).T.to_csv(OUT / "detection_fraction_by_state.csv")

# per-state means
sm = {}
for g in SUBST + ["ACTB"]:
    if g in mal.var_names:
        x = dense(mal, g); sm[g] = {st: x[mal.obs.state.values == st].mean() for st in STATES}
pd.DataFrame(sm).T.to_csv(OUT / "mean_log_expr_by_state.csv")

# second method: pseudobulk on k-means subclusters within state
pcs = pd.read_csv(D / "analysis/pca/gene_expression_10_components/projection.csv", index_col=0)
from sklearn.cluster import KMeans
sub_rows = []
sset = [g for g in SUBST if g in comp.var_names]
Z = zscore_mat(comp, sset); Zhk = zscore_mat(comp, [g for g in HK_SUBST if g in comp.var_names])
for st in LOW + HIGH:
    m = comp.obs.state.values == st
    P = pcs.loc[comp.obs_names[m]].values
    k = max(4, int(round(m.sum()/250)))
    lab = KMeans(k, n_init=3, random_state=0).fit_predict(P)
    for c in range(k):
        mm = lab == c
        sub_rows.append(dict(state=st, sub=f"{st}_{c}", n=int(mm.sum()),
                             score=Z[m][mm].mean(), hk=Zhk[m][mm].mean(),
                             umi=float(np.log(comp.obs.umi.values[m][mm]).mean()),
                             grp="low" if st in LOW else "high"))
sub = pd.DataFrame(sub_rows); sub.to_csv(OUT / "pseudobulk_subclusters.csv", index=False)
lo, hi = sub[sub.grp=="low"].score.values, sub[sub.grp=="high"].score.values
pb_p = mannwhitneyu(lo, hi, alternative="two-sided").pvalue
pb_d = cohen_d(lo, hi)
# subcluster-level permutation
sp_ = []
g_ = sub.grp.values
for _ in range(10000):
    pg = rng.permutation(g_); sp_.append(cohen_d(sub.score.values[pg=="low"], sub.score.values[pg=="high"]))
pb_perm = (np.sum(np.abs(sp_) >= abs(pb_d)) + 1)/(len(sp_)+1)
lo2, hi2 = sub[sub.grp=="low"].hk.values, sub[sub.grp=="high"].hk.values
pb_hk_d = cohen_d(lo2, hi2); pb_hk_p = mannwhitneyu(lo2, hi2).pvalue
print(f"pseudobulk subclusters n={len(sub)}: d={pb_d:.2f} MWU p={pb_p:.2e} perm p={pb_perm:.4f}; hk d={pb_hk_d:.2f} p={pb_hk_p:.2e}")

res = pd.DataFrame(rows); res.to_csv(OUT / "state_comparison.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(res[["set","kind","n_genes","d","ci_lo","ci_hi","p","d_umi_resid","p_umi_resid"]].round(4).to_string())

# per-state score table (substitute) incl Dividing
s_all = score(mal, sset)
ps = pd.DataFrame({"state": mal.obs.state.values, "score": s_all}).groupby("state").score.agg(["mean","std","count"])
ps.to_csv(OUT / "substitute_score_by_state.csv"); print(ps.round(3))

summary = dict(
    probes_present=present, n_comp_cells=int(comp.n_obs), n_tumor_cells=int(mal.n_obs),
    prereg_five_gene_score_computable=all(present[g] for g in PREREG),
    null_random_sets=dict(mean=float(null_d.mean()), sd=float(null_d.std()), p=float(p_null)),
    label_perm_p=float(p_perm),
    pseudobulk=dict(n_sub=int(len(sub)), d=float(pb_d), mwu_p=float(pb_p), perm_p=float(pb_perm), hk_d=float(pb_hk_d), hk_p=float(pb_hk_p)),
)
json.dump(summary, open(OUT / "summary.json", "w"), indent=1, default=float)

# ---- figures
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
order = ["NPC-like", "OPC-like", "AC-like", "MES-like", "Dividing"]
for a, (title, genes) in zip(ax[:2], [("Class I pathway substitute score", SUBST), ("Housekeeping control (6 genes)", HK_SUBST)]):
    s = score(mal, [g for g in genes if g in mal.var_names])
    data = [s[mal.obs.state.values == st] for st in order]
    a.violinplot(data, showmedians=True); a.set_xticks(range(1, 6)); a.set_xticklabels(order, rotation=30)
    a.set_title(title); a.set_ylabel("mean z per cell")
ax[2].hist(null_d, bins=40, color="0.7", label="matched random 7-gene sets")
ax[2].axvline(d_sub, color="r", label=f"class I set d={d_sub:.2f}"); ax[2].legend(); ax[2].set_xlabel("Cohen d (high minus low)")
plt.tight_layout(); plt.savefig(OUT / "fig_state_scores.png", dpi=130); plt.close()

fig, ax = plt.subplots(figsize=(9, 4.5))
sr = res[res.kind.isin(["single", "control_single"])].sort_values("d")
ax.barh(sr.set.str.replace("single_", ""), sr.d, xerr=[sr.d-sr.ci_lo, sr.ci_hi-sr.d],
        color=["0.6" if k == "control_single" else "C0" for k in sr.kind])
ax.axvline(0.3, ls="--", c="k"); ax.axvline(0, c="k", lw=.5); ax.set_xlabel("Cohen d (MES+AC minus NPC+OPC), 95% bootstrap CI")
plt.tight_layout(); plt.savefig(OUT / "fig_gene_effects.png", dpi=130); plt.close()

# ---- cells3d export: 3D UMAP of all cells
import umap
allc = pd.read_csv(D / "analysis/pca/gene_expression_10_components/projection.csv", index_col=0)
allc = allc.loc[ad.obs_names]
xyz = umap.UMAP(n_components=3, n_neighbors=30, min_dist=0.3, random_state=0).fit_transform(allc.values).astype("<f4")
cats = ["NPC-like","OPC-like","AC-like","MES-like","Dividing"] + sorted(set(ad.obs.state) - set(STATES))
idx = np.array([cats.index(s) for s in ad.obs.state], dtype="u1")
xyz.tofile(OUT / "cells.xyz.f32.tmp")
with open(OUT / "cells.bin", "wb") as f:
    f.write(xyz.tobytes()); f.write(idx.tobytes())
json.dump(dict(n_cells=int(ad.n_obs), layout="float32 xyz [n,3] then uint8 state index [n]", states=cats,
               xyz_min=xyz.min(0).tolist(), xyz_max=xyz.max(0).tolist(), source="3D UMAP (umap-learn) on 10 provided PCs, seed 0",
               barcodes_file="cells_barcodes.txt"), open(OUT / "cells.json", "w"), indent=1)
(OUT / "cells.xyz.f32.tmp").unlink()
(OUT / "cells_barcodes.txt").write_text("\n".join(ad.obs_names))
for g in sset + ["ACTB"]:
    if g in ad.var_names:
        v = dense(ad, g).astype("<f4"); v.tofile(OUT / "genes" / f"{g}.bin")
        json.dump(dict(n_cells=int(len(v)), unit="log1p(CP10K)", min=float(v.min()), max=float(v.max())),
                  open(OUT / "genes" / f"{g}.json", "w"))
print("done")
