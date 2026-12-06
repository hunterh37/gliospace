"""H006: is the bulk NK estimate (BostonGene 7.72%) a neural-lineage artifact?

Follows the preregistered analysis_plan. Documented choices:
  * The vendor NK signature is not published. The bulk NK set is the preregistered 7 genes plus a
    vendor-style extension (NCR3,KLRC1,KLRB1,FCGR3A,XCL1,XCL2,PRF1,GZMB,GZMA,CD7,FCER1G,CD247,TYROBP)
    fixed here before looking at results. Primary result uses the preregistered 7 only.
  * Probe presence in the Flex panel: KLRD1,NKG7,NCR1,KLRF1 etc. checked; absent genes are reported, not imputed.
  * "Malignant NPC/OPC-like" = NPC-like + OPC-like (strict). Sensitivity adds Dividing (NPC/OPC-like) and the
    tumor doublet classes.
  * Bulk score = mean percentile rank of the set among all genes in the file (ties averaged). Two bulk datasets:
    BostonGene TPM (20,062 genes) and CeGaT TPM (62,700 rows, "-" = not detected).
"""
import json, warnings
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

ROOT = Path("/Users/hunter/Dev/OpenAstro")
D = ROOT / "data/dan/3 Single cell/Single-cell transcriptomics data"
OUT = ROOT / "research/out/H006"; (OUT / "genes").mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261206)

PRE = ["NCAM1", "B3GAT1", "KLRD1", "NCR1", "GNLY", "NKG7", "KLRF1"]
EXT = ["NCR3", "KLRC1", "KLRB1", "FCGR3A", "XCL1", "XCL2", "PRF1", "GZMB", "GZMA", "CD7", "FCER1G", "CD247", "TYROBP"]
NKSET = PRE + EXT
TSET = ["CD3E", "CD3D", "CD2"]
NEURAL_POS = ["SOX2", "OLIG2", "GFAP", "SOX11", "DCX"]      # known-positive for malignant/neural origin
IMMUNE_POS = ["PTPRC", "CD74", "CSF1R", "C1QA"]              # known immune, should not be malignant-dominated
MAL = ["NPC-like", "OPC-like"]
MAL_WIDE = MAL + ["Dividing", "Tumor/oligodendrocyte doublets?", "Microglia/tumor doublets"]

# ---------------- single cell
ad = sc.read_10x_h5(D / "sample_filtered_feature_bc_matrix.h5"); ad.var_names_make_unique()
ann = pd.read_csv(D / "DanS_singlecell_celltype_annotation.csv", index_col=0)["Celltype annotation"]
ann = ann.str.replace(r"\s+", " ", regex=True).str.strip()
ann = ann.replace({"Dividing cells (NPC/OPC-like)": "Dividing"}).fillna("Unannotated")
ad = ad[ad.obs_names.isin(ann.index)].copy()
state = ann.loc[ad.obs_names].values
cats = sorted(set(state)); print("cells", ad.n_obs, dict(pd.Series(state).value_counts()))
allg = NKSET + TSET + NEURAL_POS + IMMUNE_POS
present = {g: g in ad.var_names for g in allg}
pd.Series(present, name="probe_in_flex_panel").to_csv(OUT / "probe_presence.csv")
print("absent probes:", [g for g, p in present.items() if not p])
X = ad.X.tocsc()
def umi(g): return np.asarray(X[:, ad.var_names.get_loc(g)].todense()).ravel().astype(float)

rows = []
for g in [g for g in allg if present[g]]:
    u = umi(g); tot = u.sum()
    r = dict(gene=g, total_umi=tot, cells_detected=int((u > 0).sum()))
    for s in cats:
        m = state == s
        r[f"umi_share_{s}"] = u[m].sum() / tot if tot else np.nan
        r[f"det_rate_{s}"] = (u[m] > 0).mean()
    r["umi_share_malignant_NPC_OPC"] = u[np.isin(state, MAL)].sum() / tot if tot else np.nan
    r["umi_share_malignant_wide"] = u[np.isin(state, MAL_WIDE)].sum() / tot if tot else np.nan
    r["umi_share_TNK"] = u[state == "T / NK cells"].sum() / tot if tot else np.nan
    # method 2: per-cell detection rate, NPC/OPC vs T/NK; and label permutation of malignant share
    mm = np.isin(state, MAL); n_m = mm.sum()
    perm = np.array([u[rng.permutation(len(u))[:n_m]].sum() / tot for _ in range(2000)]) if tot else np.array([np.nan])
    r["perm_null_share_mean"] = perm.mean(); r["perm_p_enrich"] = (np.sum(perm >= r["umi_share_malignant_NPC_OPC"]) + 1) / (len(perm) + 1)
    r["det_rate_ratio_mal_vs_TNK"] = r["det_rate_NPC-like"] / r["det_rate_T / NK cells"] if r["det_rate_T / NK cells"] > 0 else np.inf
    rows.append(r)
sc_df = pd.DataFrame(rows).set_index("gene"); sc_df.to_csv(OUT / "scrna_gene_celltype_shares.csv")
mal_share = sc_df["umi_share_malignant_NPC_OPC"]
print(sc_df[["total_umi", "umi_share_malignant_NPC_OPC", "umi_share_malignant_wide", "umi_share_TNK", "perm_p_enrich"]].round(3).to_string())

# gene list to drop: preregistered rule, >=50% UMI from malignant NPC/OPC
def to_drop(genes, share=mal_share, thr=0.5):
    return [g for g in genes if g in share.index and share[g] >= thr]
drop_pre = to_drop(PRE); drop_ext = to_drop(NKSET); drop_t = to_drop(TSET)
print("drop prereg set:", drop_pre, " drop ext set:", drop_ext, " drop T:", drop_t)

# ---------------- bulk
def load_bg():
    d = pd.read_excel(ROOT / "data/dan/1 Genomics/Exome + RNA, BostonGene/DanS_valius_integrated_gene_expression_data.xlsx", sheet_name="Data")
    return d.groupby("gene").tpm.max().astype(float)
def load_cg():
    c = pd.read_csv(ROOT / "data/dan/1 Genomics/Exome + RNA, CeGaT/DS-CeGaT-Raw-RNA-Sequencing-TPM.csv", encoding="utf-8-sig")
    c.columns = ["gene", "tpm"]
    c["tpm"] = pd.to_numeric(c.tpm.astype(str).str.replace(",", "").str.strip().replace({"-": "0"}), errors="coerce").fillna(0)
    return c.groupby("gene").tpm.max().astype(float)
bulk = {"BostonGene": load_bg(), "CeGaT": load_cg()}
bg_genes = set(bulk["BostonGene"].index)
bulk["CeGaT_BGgenes"] = bulk["CeGaT"][bulk["CeGaT"].index.isin(bg_genes)]

def pct(tpm): return tpm.rank(pct=True, method="average") * 100
def score(p, genes):
    g = [x for x in genes if x in p.index]
    return p[g].mean() if g else np.nan

res = []; perm_rows = []
for bn, tpm in bulk.items():
    p = pct(tpm)
    for sname, genes, drop in [("NK_prereg7", PRE, drop_pre), ("NK_extended", NKSET, drop_ext), ("T_control", TSET, drop_t)]:
        s0 = score(p, genes); kept = [g for g in genes if g not in drop]; s1 = score(p, kept)
        # TPM-sum proxy of NK-lineage abundance
        t0 = tpm.reindex([g for g in genes]).fillna(0).sum(); t1 = tpm.reindex(kept).fillna(0).sum()
        res.append(dict(bulk=bn, set=sname, n_genes=len(genes), dropped=",".join(drop), n_in_bulk=sum(g in p.index for g in genes),
                        score_before=s0, score_after=s1, rel_drop_pct=100 * (s0 - s1) / s0 if s0 else np.nan,
                        tpm_sum_before=t0, tpm_sum_after=t1, tpm_rel_drop_pct=100 * (t0 - t1) / t0 if t0 else np.nan))
    # permutation: drop same number of random genes from the prereg set and from the extended set
    for sname, genes, drop in [("NK_prereg7", PRE, drop_pre), ("NK_extended", NKSET, drop_ext)]:
        g = [x for x in genes if x in p.index]; k = len(drop); s0 = p[g].mean(); null = []
        for _ in range(5000):
            kept = rng.choice(g, len(g) - k, replace=False); null.append(100 * (s0 - p[kept].mean()) / s0)
        obs = [r for r in res if r["bulk"] == bn and r["set"] == sname][0]["rel_drop_pct"]
        perm_rows.append(dict(bulk=bn, set=sname, k_dropped=k, observed_rel_drop=obs, null_mean=np.mean(null),
                              null_p95=np.percentile(null, 95), perm_p=(np.sum(np.array(null) >= obs) + 1) / 5001))
    # matched random gene-set control: random sets of same size drawn from genes with >0 TPM, same drop procedure by their sc share
bulk_df = pd.DataFrame(res); bulk_df.to_csv(OUT / "bulk_nk_score_before_after.csv", index=False)
pd.DataFrame(perm_rows).to_csv(OUT / "bulk_drop_permutation.csv", index=False)
print(bulk_df.round(2).to_string()); print(pd.DataFrame(perm_rows).round(3).to_string())

# negative control gene set: random 7-gene sets from genes in scRNA; apply same drop rule; distribution of NK-like rel drop
allsc = [g for g in ad.var_names if g in bulk["BostonGene"].index]
Xcsc = X; tot_all = np.asarray(Xcsc.sum(0)).ravel(); mm = np.isin(state, MAL)
mal_all = np.asarray(Xcsc[mm].sum(0)).ravel(); share_all = pd.Series(np.divide(mal_all, tot_all, out=np.full(len(tot_all), np.nan), where=tot_all > 0), index=ad.var_names)
frac_ge50 = float((share_all[tot_all > 50] >= 0.5).mean())
print("transcriptome-wide: fraction of genes (UMI>50) with >=50% malignant NPC/OPC share:", round(frac_ge50, 3))
pbg = pct(bulk["BostonGene"]); ctrl = []
elig = [g for g in allsc if tot_all[ad.var_names.get_loc(g)] > 50]
for _ in range(2000):
    gs = list(rng.choice(elig, 7, replace=False)); d = [g for g in gs if share_all[g] >= .5]
    s0 = pbg[gs].mean(); s1 = pbg[[g for g in gs if g not in d]].mean() if len(d) < 7 else np.nan
    ctrl.append(dict(n_dropped=len(d), rel_drop=100 * (s0 - s1) / s0))
ctrl = pd.DataFrame(ctrl); ctrl.to_csv(OUT / "control_random_sets.csv", index=False)
print("random 7-gene sets: mean drop", ctrl.rel_drop.mean().round(2), "mean n_dropped", ctrl.n_dropped.mean().round(2))


# ---------------- post-hoc sensitivity (NOT preregistered): broader malignant definition
TUMOR = ["NPC-like", "OPC-like", "AC-like", "MES-like", "Dividing"]
sc_df["umi_share_all_tumor_states"] = [umi(g)[np.isin(state, TUMOR)].sum() / umi(g).sum() for g in sc_df.index]
sc_df.to_csv(OUT / "scrna_gene_celltype_shares.csv")
sens = []
for label, col in [("NPC_OPC_prereg", "umi_share_malignant_NPC_OPC"), ("wide_incl_tumor_doublets", "umi_share_malignant_wide"), ("all_tumor_states", "umi_share_all_tumor_states")]:
    for bn in ["BostonGene", "CeGaT_BGgenes"]:
        p_ = pct(bulk[bn])
        for sname, genes in [("NK_prereg7", PRE), ("NK_extended", NKSET), ("T_control", TSET)]:
            d = [g for g in genes if g in sc_df.index and sc_df.loc[g, col] >= .5]
            s0 = score(p_, genes); s1 = score(p_, [g for g in genes if g not in d])
            sens.append(dict(definition=label, bulk=bn, set=sname, dropped=",".join(d), rel_drop_pct=100 * (s0 - s1) / s0))
sens = pd.DataFrame(sens); sens.to_csv(OUT / "sensitivity_malignant_definition.csv", index=False)
print(sens.round(1).to_string())
print(sc_df.loc[["NCAM1","B3GAT1"],["umi_share_all_tumor_states"]])

# ---------------- figures
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
gs_ = [g for g in PRE + TSET + NEURAL_POS + IMMUNE_POS if g in sc_df.index]
cols = ["#1b6ca8" if g in PRE else "#999999" if g in TSET else "#c0392b" if g in NEURAL_POS else "#2e8b57" for g in gs_]
ax[0].barh(gs_, [mal_share[g] for g in gs_], color=cols); ax[0].axvline(.5, ls="--", c="k"); ax[0].invert_yaxis()
ax[0].set_xlabel("share of gene UMI from NPC-like + OPC-like cells"); ax[0].set_title("scRNA UMI share (blue NK, grey T, red neural, green immune)")
b = bulk_df[bulk_df.bulk.isin(["BostonGene", "CeGaT_BGgenes"]) & bulk_df.set.isin(["NK_prereg7", "NK_extended", "T_control"])]
lab = [f"{r.bulk}\n{r.set}" for r in b.itertuples()]
ax[1].bar(range(len(b)), b.rel_drop_pct, color="#1b6ca8"); ax[1].axhline(50, ls="--", c="k"); ax[1].axhline(20, ls=":", c="r")
ax[1].set_xticks(range(len(b))); ax[1].set_xticklabels(lab, fontsize=6); ax[1].set_ylabel("relative drop in score (%)")
ax[1].set_title("bulk score drop after removing neural-expressed genes")
plt.tight_layout(); plt.savefig(OUT / "fig_h006_summary.png", dpi=130); plt.close()

# ---------------- cells3d export, reuse H002 layout (same barcodes, same order)
h2 = ROOT / "research/out/H002"
bar = (h2 / "cells_barcodes.txt").read_text().split()
if len(bar) and set(bar) <= set(ad.obs_names):
    idx = ad.obs_names.get_indexer(bar)
    for f in ["cells.bin", "cells.json", "cells_barcodes.txt"]: (OUT / f).write_bytes((h2 / f).read_bytes())
    gl = [g for g in PRE + TSET + ["PTPRC", "SOX2"] if present.get(g)]
    Xn = X.copy().astype(float); lib = np.asarray(Xn.sum(1)).ravel()
    for g in gl:
        v = np.log1p(umi(g)[idx] / lib[idx] * 1e4).astype("<f4"); v.tofile(OUT / "genes" / f"{g}.bin")
        json.dump(dict(n_cells=int(len(v)), unit="log1p(CP10K)", min=float(v.min()), max=float(v.max()), gene=g),
                  open(OUT / "genes" / f"{g}.json", "w"))
    print("cells3d exported", len(bar), "cells,", len(gl), "genes")
else:
    print("H002 barcode file unusable; cells3d not exported")

# ---------------- summary
summ = dict(
    n_cells=int(ad.n_obs), n_NPC_OPC=int(mm.sum()), n_TNK=int((state == "T / NK cells").sum()),
    probes_absent=[g for g, p in present.items() if not p],
    ncam1_share=float(mal_share.get("NCAM1", np.nan)), b3gat1_share=float(mal_share.get("B3GAT1", np.nan)),
    ncam1_ncam1_tnk=float(sc_df.loc["NCAM1", "umi_share_TNK"]), b3gat1_tnk=float(sc_df.loc["B3GAT1", "umi_share_TNK"]),
    drop_prereg=drop_pre, drop_ext=drop_ext, transcriptome_frac_genes_ge50=frac_ge50,
    bulk=bulk_df.to_dict("records"), perm=perm_rows)
json.dump(summ, open(OUT / "summary.json", "w"), indent=1, default=float)
