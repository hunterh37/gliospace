"""H001: is class I / TAP1 loss explained by a genetic lesion?

Reads CeGaT and BostonGene exome calls (hg38). Tests three preregistered conjuncts:
  (1) no PASS damaging somatic variant in HLA-A/B/C, TAP1, TAP2, B2M, NLRC5, JAK1, JAK2
  (2) no CNV segment with log2 < -0.4 over those genes, 6p21.3, 15q21 (B2M), 9p24 (JAK2)
  (3) 6p21 germline-het SNP allele fractions within 0.35-0.65 for >=80% of informative sites
Controls: known-positive variants and CNVs, random 9-gene null sets, 17p allelic-imbalance check.
Second method: BostonGene vs CeGaT concordance; bulk RNA TPM as an orthogonal readout.
Run: .venv/bin/python research/analyses/H001_class1_genetic_lesions.py
"""
import json, re
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
G = ROOT / "data/dan/1 Genomics"
CG = G / "Exome + RNA, CeGaT"
BG = G / "Exome + RNA, BostonGene"
OUT = ROOT / "research/out/H001"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(1)
import hashlib
for _f in [CG/"DanielS_December_2023_CeGaT_cnv.cns", BG/"DanielS_December_2023_BG_cnv.cns",
           CG/"Somatic-SNV-indel_CeGaT-exome_tissue-2023-12_all-calls.vcf",
           BG/"Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_all-calls.vcf",
           BG/"Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_PASS_VEP.vcf",
           CG/"DS-CeGaT-Raw-RNA-Sequencing-TPM.csv"]:
    print("sha256", hashlib.sha256(_f.read_bytes()).hexdigest()[:16], _f.name)

GENES = ["HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2", "B2M", "NLRC5", "JAK1", "JAK2"]
LOG2_CUT = -0.4
MHC = ("chr6", 29_600_000, 33_200_000)  # 6p21.3 class I/II window, hg38

# ---------------------------------------------------------------- CNV tables
cg_cns = pd.read_csv(CG / "DanielS_December_2023_CeGaT_cnv.cns", sep="\t")
bg_cns = pd.read_csv(BG / "DanielS_December_2023_BG_cnv.cns", sep="\t")
bg_cns = bg_cns[["chromosome", "start", "end", "gene", "log2", "cn"]]
gene_pos = bg_cns[bg_cns.gene.isin(GENES + ["TP53", "IDH1", "ATRX", "CDKN2A"])].drop_duplicates("gene").set_index("gene")
# CDKN2A / IDH1 / ATRX may be absent from the BG list; fill hg38 coordinates for those only
extra = {"IDH1": ("chr2", 208236227, 208266074), "ATRX": ("chrX", 77504878, 77786215),
         "CDKN2A": ("chr9", 21967751, 21995324)}
coords = {g: (r.chromosome, int(r.start), int(r.end)) for g, r in gene_pos.iterrows()}
for g, v in extra.items():
    coords.setdefault(g, v)


def seg_log2(chrom, s, e, cns=cg_cns):
    """Length-weighted log2 and the segment(s) overlapping [s, e]."""
    d = cns[(cns.chromosome == chrom) & (cns.end >= s) & (cns.start <= e)]
    if d.empty:
        return np.nan, d
    ov = (np.minimum(d.end, e) - np.maximum(d.start, s)).clip(lower=0)
    return float(np.average(d.log2, weights=ov + 1)), d


# ----------------------------------------------------------------- VCF parse
def parse_vcf(path):
    rows = []
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        fmt = f[8].split(":")
        n = dict(zip(fmt, f[9].split(":")))
        t = dict(zip(fmt, f[10].split(":")))
        info = f[7]
        rows.append(dict(chrom=f[0], pos=int(f[1]), ref=f[3], alt=f[4], filter=f[6],
                         n_ad=n.get("AD", ""), t_ad=t.get("AD", ""), info=info))
    d = pd.DataFrame(rows)

    def ad(s, i):
        p = s.split(",")
        try:
            return float(p[i])
        except (IndexError, ValueError):
            return np.nan
    d["n_ref"] = d.n_ad.map(lambda s: ad(s, 0)); d["n_alt"] = d.n_ad.map(lambda s: ad(s, 1))
    d["t_ref"] = d.t_ad.map(lambda s: ad(s, 0)); d["t_alt"] = d.t_ad.map(lambda s: ad(s, 1))
    d["n_dp"] = d.n_ref + d.n_alt; d["t_dp"] = d.t_ref + d.t_alt
    d["n_vaf"] = d.n_alt / d.n_dp; d["t_vaf"] = d.t_alt / d.t_dp
    return d


cg_all = parse_vcf(CG / "Somatic-SNV-indel_CeGaT-exome_tissue-2023-12_all-calls.vcf")
bg_all = parse_vcf(BG / "Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_all-calls.vcf")
cg_all["vendor"] = "CeGaT"; bg_all["vendor"] = "BostonGene"

HIGH = re.compile(r"frameshift|stop_gained|splice_acceptor|splice_donor|start_lost|stop_lost")


def annotate_cegat(info):
    m = re.search(r"ANN=([^\t]*)", info)
    if not m:
        return ("", "", "", "")
    for a in m.group(1).split(","):
        p = a.split("|")
        if len(p) > 10:
            return (p[3], p[1], p[2], p[10])  # gene, consequence, impact, HGVSp
    return ("", "", "", "")


cg_all[["ann_gene", "csq", "impact", "hgvsp"]] = cg_all["info"].apply(lambda s: pd.Series(annotate_cegat(s)))

# BostonGene VEP annotation for PASS calls (CSQ), keyed by position
vep_hdr = None
bg_ann = {}
for line in open(BG / "Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_PASS_VEP.vcf"):
    if line.startswith("##INFO=<ID=CSQ"):
        vep_hdr = re.search(r"Format: ([^\"]+)", line).group(1).split("|")
    if line[0] == "#":
        continue
    f = line.split("\t")
    csq = re.search(r"CSQ=([^;\t\n]*)", f[7]).group(1).split(",")
    recs = [dict(zip(vep_hdr, c.split("|"))) for c in csq]
    order = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
    can = [r for r in recs if r.get("SYMBOL") in GENES + list(extra) + ["TP53"]] or recs
    r = sorted(can, key=lambda r: order.get(r["IMPACT"], 9))[0]
    bg_ann[(f[0], int(f[1]), f[3], f[4])] = r
for col in ["ann_gene", "csq", "impact", "hgvsp", "sift", "polyphen"]:
    bg_all[col] = ""
for i, r in bg_all.iterrows():
    a = bg_ann.get((r.chrom, r.pos, r.ref, r.alt))
    if a:
        bg_all.loc[i, ["ann_gene", "csq", "impact", "hgvsp", "sift", "polyphen"]] = [
            a["SYMBOL"], a["Consequence"], a["IMPACT"], a["HGVSp"], a.get("SIFT", ""), a.get("PolyPhen", "")]
cg_all["sift"] = ""; cg_all["polyphen"] = ""
allv = pd.concat([cg_all, bg_all], ignore_index=True)


def in_gene(r):
    for g, (c, s, e) in coords.items():
        if r.chrom == c and s <= r.pos <= e:
            return g
    return ""


allv["gene_by_coord"] = allv.apply(in_gene, axis=1)
allv["is_pass"] = allv["filter"] == "PASS"


def classify(r):
    if not r.is_pass:
        return "filtered"
    if r.impact == "":
        return "pass_unannotated"
    if HIGH.search(r.csq):
        return "damaging_high_impact"
    if "missense" in r.csq:
        return "missense_unscored"  # CADD not available offline; see summary
    return "non_damaging"


allv["class"] = allv.apply(classify, axis=1)
cols = ["vendor", "gene_by_coord", "chrom", "pos", "ref", "alt", "filter", "csq", "impact", "hgvsp", "sift", "polyphen",
        "n_dp", "n_alt", "t_dp", "t_alt", "t_vaf", "class"]
vg = allv[allv.gene_by_coord.isin(GENES)][cols].sort_values(["gene_by_coord", "vendor", "pos"])
vg.to_csv(OUT / "variants_in_listed_genes.csv", index=False)
pass_vg = vg[vg["class"].isin(["damaging_high_impact", "missense_unscored"])]
n_high = int((vg["class"] == "damaging_high_impact").sum())
print("variants in listed genes (any filter):", len(vg), " PASS:", int(vg["filter"].eq("PASS").sum()))
print("PASS HIGH-impact:", n_high, " PASS missense (CADD unscored):", int((vg["class"] == "missense_unscored").sum()))
print(pass_vg.to_string())

# ----------------------------------------------------------------- CNV test
rows = []
for g in GENES:
    c, s, e = coords[g]
    l2, d = seg_log2(c, s, e)
    bgc = bg_cns[bg_cns.gene == g].iloc[0]
    rows.append(dict(gene=g, chrom=c, start=s, end=e, cegat_log2=round(l2, 3),
                     cegat_cn=int(d.cn.iloc[0]) if len(d) else None, cegat_segments=len(d),
                     bostongene_log2=bgc.log2, bostongene_cn=bgc.cn,
                     cegat_below_cut=bool(l2 < LOG2_CUT), bg_loss_call=bool(bgc.log2 < LOG2_CUT)))
cnv_gene = pd.DataFrame(rows)
cnv_gene.to_csv(OUT / "cnv_by_gene.csv", index=False)
print(cnv_gene.to_string())

# regions named in the kill criterion
reg = {"6p21.3 window": MHC, "15q21 B2M": coords["B2M"], "9p24 JAK2": coords["JAK2"]}
rr = []
for n, (c, s, e) in reg.items():
    d = cg_cns[(cg_cns.chromosome == c) & (cg_cns.end >= s) & (cg_cns.start <= e)]
    rr.append(dict(region=n, chrom=c, start=s, end=e, min_cegat_log2=d.log2.min(),
                   segments=";".join(f"{a}-{b}:{l:.3f}" for a, b, l in zip(d.start, d.end, d.log2)),
                   bg_genes_with_loss_call=int(((bg_cns.chromosome == c) & (bg_cns.end >= s) & (bg_cns.start <= e) &
                                                (bg_cns.log2 < LOG2_CUT)).sum())))
cnv_reg = pd.DataFrame(rr)
cnv_reg.to_csv(OUT / "cnv_kill_regions.csv", index=False)
print(cnv_reg.to_string())

# ---------------------------------------------- purity and detection limits
pass_all = allv[allv.is_pass]
idh1 = pass_all[(pass_all.chrom == "chr2") & (pass_all.pos == 208248388)].set_index("vendor")
purity_idh1 = {v: round(2 * float(idh1.loc[v, "t_vaf"]), 3) for v in idh1.index}
arm_loss = cg_cns[(cg_cns.chromosome.isin(["chr12", "chr21", "chr8"])) & (cg_cns.cn == 1) & (cg_cns.probes > 1000)]
purity_cn = round(float(2 * (1 - 2 ** arm_loss.log2.median())), 3)  # clonal one-copy loss => p; lower bound on purity
print("IDH1 R132H VAF-based purity (het, diploid):", purity_idh1, " CN-based (chr8p/12/21 loss):", purity_cn)


def min_clonal_fraction(p, cut=LOG2_CUT):
    """Fraction of tumor cells that must carry a single-copy loss to reach log2 < cut at purity p."""
    need = 2 * (1 - 2 ** cut) / p
    return need  # >1 means undetectable


det = []
for label, p in [("purity_idh1_cegat", purity_idh1.get("CeGaT", np.nan)), ("purity_idh1_bg", purity_idh1.get("BostonGene", np.nan)),
                 ("purity_cn_cegat", purity_cn)]:
    det.append(dict(basis=label, purity=p, min_cell_fraction_for_log2_cut=round(min_clonal_fraction(p), 3),
                    log2_if_clonal_one_copy_loss=round(float(np.log2(1 - p / 2)), 3)))
# observed shifts at listed genes expressed as implied cell fraction with one-copy loss
for g in GENES:
    l2 = float(cnv_gene.set_index("gene").loc[g, "cegat_log2"])
    for label, p in [("p=0.70", 0.70)]:
        det.append(dict(basis=f"{g} observed log2 {l2} at {label}", purity=p,
                        min_cell_fraction_for_log2_cut=np.nan,
                        log2_if_clonal_one_copy_loss=round(float(np.log2(1 - p / 2)), 3),
                        implied_one_copy_loss_fraction=round(max(0.0, 2 * (1 - 2 ** l2) / p), 3)))
pd.DataFrame(det).to_csv(OUT / "detection_limit_cnv.csv", index=False)
print(pd.DataFrame(det).to_string())

neutral = cg_cns[(cg_cns.cn == 2) & (cg_cns.probes.between(200, 400))]
hla_a_log2 = float(cnv_gene.set_index("gene").loc["HLA-A", "cegat_log2"])
rank_hla_a = float((neutral.log2 <= hla_a_log2).mean())
print(f"neutral 200-400 probe segments: n={len(neutral)}, sd={neutral.log2.std():.3f}, "
      f"fraction <= HLA-A segment log2 {hla_a_log2}: {rank_hla_a:.3f}")

# variant detection limit: smallest PASS VAF and typical clonal VAF
vaf_stats = pass_all.groupby("vendor").agg(n_pass=("t_vaf", "size"), min_pass_vaf=("t_vaf", "min"),
                                           median_tumor_dp=("t_dp", "median"))
vaf_stats.to_csv(OUT / "variant_detection_limit.csv")
print(vaf_stats)

# ------------------------------------------- allelic imbalance (conjunct 3)
snv = allv[(allv.ref.str.len() == 1) & (allv.alt.str.len() == 1)]
inf = snv[(snv.n_dp >= 20) & (snv.t_dp >= 20) & snv.n_vaf.between(0.35, 0.65)].copy()
inf["region"] = "other"
inf.loc[(inf.chrom == MHC[0]) & inf.pos.between(MHC[1], MHC[2]), "region"] = "6p21.3"
inf.loc[(inf.chrom == "chr6") & (inf.pos < 60_000_000) & (inf.region == "other"), "region"] = "6p other"
inf.loc[(inf.chrom == "chr17") & (inf.pos < 25_000_000), "region"] = "17p"
inf["outside"] = ~inf.t_vaf.between(0.35, 0.65)
ab = inf.groupby("region").agg(n_informative=("pos", "size"), n_outside=("outside", "sum")).reset_index()
ab_total = pd.DataFrame([dict(region="all SNVs with normal VAF 0.35-0.65", n_informative=len(inf), n_outside=int(inf.outside.sum()))])
pd.concat([ab, ab_total]).to_csv(OUT / "allelic_imbalance.csv", index=False)
inf[["vendor", "chrom", "pos", "ref", "alt", "filter", "n_dp", "n_vaf", "t_dp", "t_vaf", "region"]].to_csv(
    OUT / "informative_het_sites.csv", index=False)
n_6p = int((inf.region == "6p21.3").sum()); n_17p = int((inf.region == "17p").sum())
print(pd.concat([ab, ab_total]).to_string())
print("het SNV sites in 6p21.3:", n_6p, " in 17p (copy-neutral LOH control):", n_17p)
print("Mutect2 sites with normal depth>=20 and normal VAF 0.35-0.65 are 'germline' calls kept by chance; "
      "somatic VCFs carry no genome-wide het-SNP set.")

# --------------------------------------------------------------- controls
# Known-positive variants
kp = pass_all[((pass_all.chrom == "chr2") & (pass_all.pos == 208248388)) |
              ((pass_all.chrom == "chrX") & (pass_all.pos == 77684937)) |
              ((pass_all.chrom == "chr17") & (pass_all.pos == 7673803))]
kp_tab = kp[["vendor", "chrom", "pos", "ref", "alt", "csq", "hgvsp", "t_dp", "t_alt", "t_vaf", "class"]]
kp_tab.to_csv(OUT / "control_known_positive_variants.csv", index=False)
print(kp_tab.to_string())

# Known-positive CNV: arms with large one-copy loss are called by the same thresholding
kp_cnv = cg_cns[(cg_cns.log2 < LOG2_CUT) & (cg_cns.probes > 500)][["chromosome", "start", "end", "log2", "cn", "probes"]]
kp_cnv.to_csv(OUT / "control_known_positive_cnv.csv", index=False)
print("known-positive CNV segments below cut (probes>500):", len(kp_cnv))

# Random gene-set null: how often does a random 9-gene set contain a PASS HIGH-impact variant
# or a gene under log2 < cut in CeGaT?
all_genes = bg_cns[(bg_cns.end - bg_cns.start > 1000) & (~bg_cns.gene.str.match(r"^(OR\d|MIR|SNOR|LINC|RNU|RN7|Y_RNA)"))
                   & (~bg_cns.chromosome.isin(["chrX", "chrY"]))].drop_duplicates("gene").reset_index(drop=True)
all_genes["log2"] = [seg_log2(r.chromosome, r.start, r.end)[0] for r in all_genes.itertuples()]
cg_high = allv[(allv.vendor == "CeGaT") & (allv["class"] == "damaging_high_impact")]
bg_high = allv[(allv.vendor == "BostonGene") & (allv["class"] == "damaging_high_impact")]
hit_genes = set(cg_high.ann_gene) | set(bg_high.ann_gene)
all_genes["has_high"] = all_genes.gene.isin(hit_genes)
all_genes["lost"] = all_genes.log2 < LOG2_CUT
rand_rows = []
for i in range(5000):
    s = all_genes.sample(9, random_state=int(rng.integers(1e9)))
    rand_rows.append(dict(i=i, any_high=bool(s.has_high.any()), any_lost=bool(s.lost.any()),
                          either=bool(s.has_high.any() or s.lost.any())))
rand = pd.DataFrame(rand_rows)
rand.to_csv(OUT / "control_random_gene_sets.csv", index=False)
p_any_high = float(rand.any_high.mean()); p_any_lost = float(rand.any_lost.mean()); p_either = float(rand.either.mean())
print(f"random 9-gene sets with >=1 PASS HIGH variant: {p_any_high:.3f}; >=1 gene log2<cut: {p_any_lost:.3f}; either: {p_either:.3f}")
frac_genome_lost = float(all_genes.lost.mean())

# ---------------------------------- second method: vendor concordance + RNA
m = all_genes.merge(bg_cns[["gene", "log2"]].drop_duplicates("gene").rename(columns={"log2": "bg_log2"}), on="gene")
m["bg_lost"] = m.bg_log2 < LOG2_CUT
conc = pd.crosstab(m.lost, m.bg_lost)
agree = float((m.lost == m.bg_lost).mean())
conc.to_csv(OUT / "cnv_vendor_concordance.csv")
print(conc, "agreement", round(agree, 3))
# truncal variants seen by both vendors
shared = pass_all.groupby(["chrom", "pos", "ref", "alt"]).vendor.nunique()
n_shared = int((shared == 2).sum())
print("PASS variants in both vendors:", n_shared, "of CeGaT PASS", int((pass_all.vendor == "CeGaT").sum()),
      "BG PASS", int((pass_all.vendor == "BostonGene").sum()))

tpm = pd.read_csv(CG / "DS-CeGaT-Raw-RNA-Sequencing-TPM.csv", encoding="utf-8-sig")
tpm.columns = ["gene", "tpm"]
tpm["tpm"] = pd.to_numeric(tpm.tpm.astype(str).str.replace(",", "").str.strip(), errors="coerce")
tpm = tpm.groupby("gene").tpm.sum()
rna = pd.DataFrame({"gene": GENES, "tpm": [tpm.get(g, np.nan) for g in GENES]})
rna["tpm_percentile_of_expressed_genes"] = [round(float((tpm[tpm > 1] < t).mean() * 100), 1) if t == t else np.nan for t in rna.tpm]
rna.to_csv(OUT / "bulk_rna_tpm_listed_genes.csv", index=False)
print(rna.to_string())

# ------------------------------------------------------------------ figures
chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
lens = {}
for line in open(CG / "Somatic-SNV-indel_CeGaT-exome_tissue-2023-12_all-calls.vcf"):
    if line.startswith("##contig"):
        mm = re.search(r"ID=(\w+),length=(\d+)", line)
        lens[mm.group(1)] = int(mm.group(2))
    if line[0] != "#":
        break
off, x = {}, 0
for c in chroms:
    off[c] = x; x += lens[c]

fig, ax = plt.subplots(figsize=(14, 4))
for r in cg_cns.itertuples():
    if r.chromosome in off:
        ax.plot([off[r.chromosome] + r.start, off[r.chromosome] + r.end], [r.log2, r.log2], lw=2,
                color="#c0392b" if r.log2 < LOG2_CUT else ("#2c3e50" if abs(r.log2) < 0.2 else "#7f8c8d"))
ax.axhline(LOG2_CUT, ls="--", lw=0.8, color="#c0392b"); ax.axhline(0, lw=0.5, color="k")
for g in GENES:
    c, s, e = coords[g]
    ax.axvline(off[c] + s, lw=0.6, color="#2980b9", alpha=0.7)
    ax.text(off[c] + s, 0.85, g, rotation=90, fontsize=7, va="top", ha="right", color="#2980b9")
for c in chroms:
    ax.axvline(off[c], lw=0.3, color="#bbb")
    ax.text(off[c] + lens[c] / 2, -1.05, c[3:], ha="center", fontsize=7)
ax.set_ylim(-1.1, 0.9); ax.set_xlim(0, x); ax.set_xticks([]); ax.set_ylabel("CeGaT log2 ratio")
ax.set_title("H001 CNV segments, CeGaT exome; antigen-presentation genes marked; dashed line = kill cut (-0.4)")
fig.tight_layout(); fig.savefig(OUT / "fig1_genome_cnv.png", dpi=140); plt.close(fig)

fig, ax = plt.subplots(2, 1, figsize=(11, 6), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
lo, hi = 25_000_000, 36_000_000
d = cg_cns[(cg_cns.chromosome == "chr6") & (cg_cns.end > lo) & (cg_cns.start < hi)]
for r in d.itertuples():
    ax[0].plot([max(r.start, lo), min(r.end, hi)], [r.log2, r.log2], lw=3, color="#2c3e50")
ax[0].axhline(LOG2_CUT, ls="--", color="#c0392b", lw=0.8); ax[0].axhline(0, color="k", lw=0.5)
ax[0].set_ylabel("log2"); ax[0].set_title("6p21 close-up: CeGaT segments, listed genes, PASS variants")
for g in ["HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2"]:
    c, s, e = coords[g]
    ax[1].barh(0, e - s, left=s, height=0.4, color="#2980b9"); ax[1].text(s, 0.35, g, fontsize=8, rotation=45)
v6 = vg[(vg.chrom == "chr6") & vg["filter"].eq("PASS")]
for r in v6.itertuples():
    ax[1].plot([r.pos], [-0.5], marker="v", color="#c0392b" if r.vendor == "CeGaT" else "#27ae60", ms=6)
ax[1].set_ylim(-0.8, 1); ax[1].set_yticks([]); ax[1].set_xlim(lo, hi)
ax[1].set_xlabel("chr6 position (hg38)")
fig.tight_layout(); fig.savefig(OUT / "fig2_6p21_zoom.png", dpi=140); plt.close(fig)

fig, a = plt.subplots(1, 2, figsize=(11, 4))
a[0].bar(["any PASS HIGH\nvariant", "any gene\nlog2<-0.4", "either"], [p_any_high, p_any_lost, p_either], color="#7f8c8d")
a[0].axhline(0, color="#c0392b"); a[0].set_ylabel("fraction of random 9-gene sets")
a[0].set_title("Negative control: random sets (5000 draws)\nlisted set: 0 HIGH, 0 lost")
a[1].hist(neutral.log2, bins=40, color="#95a5a6")
a[1].axvline(hla_a_log2, color="#c0392b", label=f"HLA-A segment {hla_a_log2}")
a[1].set_title("Neutral 200-400 probe segments (cn=2)"); a[1].set_xlabel("log2"); a[1].legend()
fig.tight_layout(); fig.savefig(OUT / "fig3_controls.png", dpi=140); plt.close(fig)

# --------------------------------------------------------- karyotype export
seg_json = [dict(chrom=r.chromosome, start=int(r.start), end=int(r.end), log2=round(float(r.log2), 4), cn=int(r.cn))
            for r in cg_cns.itertuples() if r.chromosome in off]
marks = []
for g in GENES:
    c, s, e = coords[g]
    row = cnv_gene.set_index("gene").loc[g]
    marks.append(dict(gene=g, chrom=c, start=s, end=e, cegat_log2=float(row.cegat_log2), bostongene_cn=int(row.bostongene_cn),
                      pass_variants=[dict(vendor=r.vendor, pos=int(r.pos), consequence=r.csq, vaf=round(float(r.t_vaf), 4), cls=r["class"])
                                     for _, r in vg[(vg.gene_by_coord == g) & vg["filter"].eq("PASS")].iterrows()]))
kary = dict(hypothesis="H001", genome="GRCh38", log2_cut=LOG2_CUT, chromosomes=[dict(chrom=c, length=lens[c]) for c in chroms],
            segments=seg_json, markers=marks,
            sources=["data/dan/1 Genomics/Exome + RNA, CeGaT/DanielS_December_2023_CeGaT_cnv.cns",
                     "data/dan/1 Genomics/Exome + RNA, BostonGene/DanielS_December_2023_BG_cnv.cns",
                     "research/analyses/H001_class1_genetic_lesions.py"])
(OUT / "karyotype.json").write_text(json.dumps(kary, indent=1))
(OUT / "karyotype.json.md").write_text(
    "# karyotype.json\n\nShape chosen by H001 (viz/SPEC.md lists `karyotype` as a JSON table).\n\n"
    "- `chromosomes`: chrom, length (GRCh38 bp).\n- `segments`: CeGaT CNVkit segments, chrom, start, end (bp), log2, cn.\n"
    "- `markers`: listed gene coordinates, CeGaT log2 over the gene, BostonGene cn call, PASS variants "
    "(vendor, pos, consequence, tumor VAF, class).\n- `log2_cut`: preregistered kill cut.\n"
    "Source files and script are in `sources`.\n")

# -------------------------------------------------------------- summary json
summary = dict(
    n_variants_listed_genes_any_filter=int(len(vg)), n_pass_in_listed_genes=int(vg["filter"].eq("PASS").sum()),
    n_pass_high_impact=n_high, n_pass_missense_unscored=int((vg["class"] == "missense_unscored").sum()),
    pass_missense_genes=sorted(set(vg[vg["class"] == "missense_unscored"].gene_by_coord)),
    cnv_any_gene_below_cut=bool(cnv_gene.cegat_below_cut.any() or cnv_gene.bg_loss_call.any()),
    min_cegat_log2_listed=float(cnv_gene.cegat_log2.min()),
    kill_regions=cnv_reg[["region", "min_cegat_log2"]].to_dict("records"),
    purity_idh1=purity_idh1, purity_cn=purity_cn,
    min_cell_fraction_at_purity_cn=round(min_clonal_fraction(purity_cn), 3),
    het_sites_6p21=n_6p, het_sites_17p=n_17p, het_sites_total=int(len(inf)),
    random_set_p_any_high=p_any_high, random_set_p_any_lost=p_any_lost, random_set_p_either=p_either,
    genome_gene_fraction_lost=frac_genome_lost, vendor_cnv_agreement=agree, shared_pass_variants=n_shared,
    hla_a_segment_log2=hla_a_log2, hla_a_rank_among_neutral_segments=rank_hla_a)
(OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
print(json.dumps(summary, indent=1, default=str))
