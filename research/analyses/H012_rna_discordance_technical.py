"""H012: is the CeGaT vs BostonGene bulk RNA disagreement technical?

Follows the preregistered analysis_plan. Documented choices (fixed before results):
  * Join on gene symbol. Both TPM tables renormalised to 1e6 over the shared symbol set (the two labs use
    different gene universes: BostonGene 20,062 genes, CeGaT 62,700 rows incl. non-coding; "-" = 0).
    Duplicate symbols: max.
  * Discordant = shared gene with max(TPM_a, TPM_b) >= 5 and fold = (a+1)/(b+1) > 10 or < 0.1.
  * Probe-present = symbol in the Flex filtered_feature_bc_matrix features list.
  * Pseudobulk = summed UMI over all filtered cells, CPM over probe-present shared genes.
  * Covariates from Ensembl release 115 (GTF gene span, cDNA FASTA): longest-transcript length, its GC fraction,
    genomic span. Only gene names left this machine's pipeline; no patient values were sent anywhere.
  * Controls: (1) concordant genes (|log2 fold|<1), expression matched to discordant set, same statistics;
    (2) permutation of covariate (10,000) for the covariate rho; (3) random same-size gene draws for the pseudobulk
    Spearman difference; (4) known-positive: pseudobulk vs each lab over all probe genes should correlate.
  * Second method: quantile-normalised (rank-gauss between labs) discordance with ranks, plus bootstrap CIs (2,000).
"""
import gzip, json, re, warnings
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc
from scipy.stats import spearmanr, rankdata, norm, binomtest
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

ROOT = Path("/Users/hunter/Dev/OpenAstro")
OUT = ROOT / "research/out/H012"; OUT.mkdir(parents=True, exist_ok=True)
ENS = ROOT / "data/public/ensembl"
D = ROOT / "data/dan/3 Single cell/Single-cell transcriptomics data"
rng = np.random.default_rng(20261206)
NB = 2000; NP = 10000

# ---------- bulk
bg = pd.read_excel(ROOT / "data/dan/1 Genomics/Exome + RNA, BostonGene/DanS_valius_integrated_gene_expression_data.xlsx", sheet_name="Data")
bg = bg.groupby("gene").tpm.max().astype(float)
c = pd.read_csv(ROOT / "data/dan/1 Genomics/Exome + RNA, CeGaT/DS-CeGaT-Raw-RNA-Sequencing-TPM.csv", encoding="utf-8-sig")
c.columns = ["gene", "tpm"]
c["tpm"] = pd.to_numeric(c.tpm.astype(str).str.replace(",", "").str.strip().replace({"-": "0"}), errors="coerce").fillna(0)
cg = c.groupby("gene").tpm.max().astype(float)
shared = bg.index.intersection(cg.index)
print("BG", len(bg), "CG", len(cg), "shared", len(shared))
bgs = bg[shared] / bg[shared].sum() * 1e6
cgs = cg[shared] / cg[shared].sum() * 1e6

# ---------- single cell pseudobulk
ad = sc.read_10x_h5(D / "sample_filtered_feature_bc_matrix.h5"); ad.var_names_make_unique()
ann = pd.read_csv(D / "DanS_singlecell_celltype_annotation.csv", index_col=0)
ad = ad[ad.obs_names.isin(ann.index)].copy()
umi = pd.Series(np.asarray(ad.X.sum(0)).ravel(), index=ad.var_names)
print("cells", ad.n_obs, "probe genes", len(umi))
probe = set(umi.index)
df = pd.DataFrame({"bg": bgs, "cg": cgs})
df["probe"] = df.index.isin(probe)
df["umi"] = umi.reindex(df.index).fillna(0)
pg = df[df.probe].copy()
pg["pb"] = pg.umi / pg.umi.sum() * 1e6
df["pb"] = pg.pb.reindex(df.index)
df["log2fc"] = np.log2((df.cg + 1) / (df.bg + 1))
df["maxtpm"] = df[["bg", "cg"]].max(axis=1)
df["disc"] = (df.maxtpm >= 5) & (df.log2fc.abs() > np.log2(10))
print("discordant total", int(df.disc.sum()), " with probes", int((df.disc & df.probe).sum()))

# ---------- covariates
cov_f = OUT / "gene_covariates.csv"
if not cov_f.exists():
    rec = {}
    name = None; seq = []
    def flush():
        if name and seq:
            s = "".join(seq).upper(); L = len(s)
            if name not in rec or L > rec[name][0]:
                rec[name] = (L, (s.count("G") + s.count("C")) / L)
    with gzip.open(ENS / "Homo_sapiens.GRCh38.cdna.all.fa.gz", "rt") as fh:
        for line in fh:
            if line[0] == ">":
                flush(); seq = []
                m = re.search(r"gene_symbol:(\S+)", line); name = m.group(1) if m else None
            else:
                seq.append(line.strip())
        flush()
    cv = pd.DataFrame(rec, index=["tx_len", "gc"]).T
    span = {}
    with gzip.open(ENS / "Homo_sapiens.GRCh38.115.gtf.gz", "rt") as fh:
        for line in fh:
            if line[0] == "#": continue
            f = line.split("\t", 8)
            if f[2] != "gene": continue
            m = re.search(r'gene_name "([^"]+)"', f[8])
            if m: span[m.group(1)] = int(f[4]) - int(f[3]) + 1
    cv["gene_span"] = pd.Series(span)
    cv.to_csv(cov_f)
cv = pd.read_csv(cov_f, index_col=0)
df = df.join(cv)
df["has_cov"] = df.tx_len.notna()
print("covariate coverage among shared", df.has_cov.mean())

def boot(fn, n, idx_len, nb=NB):
    r = []
    for _ in range(nb):
        i = rng.integers(0, idx_len, idx_len); r.append(fn(i))
    return np.nanpercentile(r, [2.5, 97.5])

def pb_stats(sub, label):
    """sub: probe-present gene table. Spearman of pseudobulk vs each lab and the difference."""
    x = sub.pb.values; a = sub.cg.values; b = sub.bg.values
    f = lambda i: spearmanr(x[i], a[i])[0] - spearmanr(x[i], b[i])[0]
    rc = spearmanr(x, a)[0]; rb = spearmanr(x, b)[0]
    ci = boot(f, NB, len(sub))
    # per-gene closeness in log space (ties dropped)
    lp = np.log2(x + 1); dc = np.abs(lp - np.log2(a + 1)); db = np.abs(lp - np.log2(b + 1))
    nc = int((dc < db).sum()); nb_ = int((db < dc).sum())
    bt = binomtest(nc, nc + nb_, 0.5).pvalue if nc + nb_ else np.nan
    return dict(set=label, n=len(sub), rho_pb_cg=rc, rho_pb_bg=rb, diff_cg_minus_bg=rc - rb,
                diff_ci_lo=ci[0], diff_ci_hi=ci[1], n_closer_cg=nc, n_closer_bg=nb_, sign_test_p=bt)

def cov_stats(sub, label, y="absfc"):
    rows = []
    for cv_ in ["tx_len", "gc", "gene_span"]:
        s = sub.dropna(subset=[cv_])
        xv = np.log10(s[cv_]) if cv_ != "gc" else s[cv_]
        yv = s.log2fc.abs() if y == "absfc" else s.log2fc
        rho = spearmanr(xv, yv)[0]
        ci = boot(lambda i: spearmanr(xv.values[i], yv.values[i])[0], NB, len(s), 1000)
        perm = np.array([spearmanr(rng.permutation(xv.values), yv.values)[0] for _ in range(1000)])
        p = (np.sum(np.abs(perm) >= abs(rho)) + 1) / (len(perm) + 1)
        rows.append(dict(set=label, outcome=("|log2fc|" if y == "absfc" else "signed log2fc CG/BG"), covariate=cv_,
                         n=len(s), rho=rho, ci_lo=ci[0], ci_hi=ci[1], perm_p=p))
    return rows

disc = df[df.disc]; disc_p = df[df.disc & df.probe]
res = {}
res["n_discordant"] = int(len(disc)); res["n_discordant_probe"] = int(len(disc_p))
res["n_disc_cg_high"] = int((disc.log2fc > 0).sum()); res["n_disc_bg_high"] = int((disc.log2fc < 0).sum())

# known positive: all probe genes with expression
allp = df[df.probe & (df.maxtpm >= 1)]
kp = pb_stats(allp, "KNOWN-POSITIVE all probe genes maxTPM>=1")

# primary pseudobulk
pb_rows = [kp]
if len(disc_p) >= 5:
    pb_rows.append(pb_stats(disc_p, "discordant probe-present"))
    for nm, s in [("discordant CG-high", disc_p[disc_p.log2fc > 0]), ("discordant BG-high", disc_p[disc_p.log2fc < 0])]:
        if len(s) >= 5: pb_rows.append(pb_stats(s, nm))

# control A: concordant, expression matched (nearest on log mean TPM, without replacement)
conc = df[df.probe & (df.maxtpm >= 5) & (df.log2fc.abs() < 1)].copy()
conc["lm"] = np.log10((conc.cg + conc.bg) / 2 + 1)
if len(disc_p):
    dm = np.log10((disc_p.cg + disc_p.bg) / 2 + 1)
    pool = conc.copy(); pick = []
    for g, v in dm.sort_values().items():
        j = (pool.lm - v).abs().idxmin(); pick.append(j); pool = pool.drop(j)
    cm = conc.loc[pick]
    pb_rows.append(pb_stats(cm, "CONTROL concordant expression-matched"))
    # control B: random same-size draws
    pool_all = df[df.probe & (df.maxtpm >= 5)]
    xs = pool_all.pb.values; aa = pool_all.cg.values; bb = pool_all.bg.values
    d = []
    for _ in range(2000):
        i = rng.choice(len(pool_all), len(disc_p), replace=False)
        d.append(spearmanr(xs[i], aa[i])[0] - spearmanr(xs[i], bb[i])[0])
    d = np.array(d)
    obs = [r for r in pb_rows if r["set"] == "discordant probe-present"][0]["diff_cg_minus_bg"]
    res["random_draw_diff_mean"] = float(d.mean()); res["random_draw_diff_sd"] = float(d.std())
    res["random_draw_p_two_sided"] = float((np.sum(np.abs(d) >= abs(obs)) + 1) / (len(d) + 1))
pbt = pd.DataFrame(pb_rows); pbt.to_csv(OUT / "pseudobulk_vs_labs.csv", index=False)
print(pbt.to_string())

# covariates
cvrows = []
sub = disc[disc.has_cov]
cvrows += cov_stats(sub, "discordant (all)", "absfc")
cvrows += cov_stats(sub, "discordant (all)", "signed")
if len(disc_p): cvrows += cov_stats(disc_p[disc_p.has_cov], "discordant probe-present", "absfc")
# control: concordant expression matched, |log2fc| vs covariates; and all expressed genes
ctrl = df[(df.maxtpm >= 5) & (df.log2fc.abs() < 1) & df.has_cov]
cvrows += cov_stats(ctrl, "CONTROL concordant (all)", "absfc")
allex = df[(df.maxtpm >= 5) & df.has_cov]
cvrows += cov_stats(allex, "all expressed shared genes (maxTPM>=5)", "absfc")
cvt = pd.DataFrame(cvrows); cvt.to_csv(OUT / "covariate_correlations.csv", index=False)
print(cvt.to_string())

# second method: rank-based. Quantile-normalise the two labs jointly over shared genes, discordance = rank difference.
q = df[["bg", "cg"]].copy()
rb_ = rankdata(q.bg) / (len(q) + 1); rc_ = rankdata(q.cg) / (len(q) + 1)
df["rank_diff"] = rc_ - rb_            # >0: CG ranks gene higher
df["z_diff"] = norm.ppf(rc_) - norm.ppf(rb_)
rk = df[(df.maxtpm >= 5)].copy()
thr = rk.rank_diff.abs().quantile(0.95)
rk["rdisc"] = rk.rank_diff.abs() >= thr
rows2 = []
rd = rk[rk.rdisc]
for cv_ in ["tx_len", "gc", "gene_span"]:
    s = rd.dropna(subset=[cv_]); xv = np.log10(s[cv_]) if cv_ != "gc" else s[cv_]
    rho = spearmanr(xv, s.rank_diff.abs())[0]
    ci = boot(lambda i: spearmanr(xv.values[i], s.rank_diff.abs().values[i])[0], NB, len(s), 1000)
    rows2.append(dict(method="rank-based top5% |rank diff|", covariate=cv_, n=len(s), rho=rho, ci_lo=ci[0], ci_hi=ci[1]))
    s2 = rk.dropna(subset=[cv_]); xv2 = np.log10(s2[cv_]) if cv_ != "gc" else s2[cv_]
    rows2.append(dict(method="rank-based all expressed (|rank diff|)", covariate=cv_, n=len(s2),
                      rho=spearmanr(xv2, s2.rank_diff.abs())[0], ci_lo=np.nan, ci_hi=np.nan))
rdp = rd[rd.probe]
if len(rdp) >= 5:
    x = rdp.pb.values; a = rdp.cg.values; b = rdp.bg.values
    f = lambda i: spearmanr(x[i], a[i])[0] - spearmanr(x[i], b[i])[0]
    ci = boot(f, NB, len(rdp))
    rows2.append(dict(method="rank-based discordant probe-present: Spearman diff pb~CG minus pb~BG", covariate="pseudobulk", n=len(rdp),
                      rho=f(np.arange(len(rdp))), ci_lo=ci[0], ci_hi=ci[1]))
t2 = pd.DataFrame(rows2); t2.to_csv(OUT / "rank_based_second_method.csv", index=False); print(t2.to_string())

# biotype / universe note: how many discordant genes are CG-high non-coding-like names
df.loc[df.disc].sort_values("log2fc").to_csv(OUT / "discordant_genes.csv")
json.dump(res, open(OUT / "summary.json", "w"), indent=1); print(res)

# figures
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
ax[0].scatter(np.log2(df.bg + 1), np.log2(df.cg + 1), s=2, c="#bbbbbb")
ax[0].scatter(np.log2(disc.bg + 1), np.log2(disc.cg + 1), s=5, c="#c0392b", label=f"discordant n={len(disc)}")
ax[0].plot([0, 14], [0, 14], "k-", lw=.5); ax[0].set_xlabel("log2(BostonGene TPM+1)"); ax[0].set_ylabel("log2(CeGaT TPM+1)"); ax[0].legend()
ax[0].set_title("Shared genes")
if len(disc_p):
    ax[1].scatter(np.log2(disc_p.pb + 1), disc_p.log2fc, s=8, c="#2c3e50")
    ax[1].set_xlabel("log2(pseudobulk CPM+1)"); ax[1].set_ylabel("log2 fold CeGaT/BostonGene"); ax[1].axhline(0, c="k", lw=.5)
    ax[1].set_title(f"Discordant probe genes n={len(disc_p)}")
for k, (cv_, lab) in enumerate([("tx_len", "log10 longest transcript length")]):
    s = disc.dropna(subset=[cv_]); ax[2].scatter(np.log10(s[cv_]), s.log2fc, s=6, c="#c0392b", label="discordant")
    s = ctrl.sample(min(1500, len(ctrl)), random_state=1); ax[2].scatter(np.log10(s[cv_]), s.log2fc, s=3, c="#aaaaaa", label="concordant")
    ax[2].set_xlabel(lab); ax[2].set_ylabel("log2 fold CG/BG"); ax[2].legend(); ax[2].set_title("Length vs fold")
plt.tight_layout(); plt.savefig(OUT / "H012_overview.png", dpi=140)
fig, ax = plt.subplots(figsize=(5, 4.6))
s = disc.dropna(subset=["gc"]); ax.scatter(s.gc, s.log2fc, s=6, c="#c0392b"); ax.set_xlabel("GC fraction"); ax.set_ylabel("log2 fold CG/BG")
plt.tight_layout(); plt.savefig(OUT / "H012_gc.png", dpi=140)
