"""H004: peptide visibility chain for the 10 class I vaccine peptides (Dan, CeGaT 18-peptide vaccine).

Follows the preregistered analysis_plan in the ledger. Links, in the order the prediction lists them:
  L1 clonality   : CCF < 0.8 in either exome block (CeGaT block B3, BostonGene) = FAIL
  L2 expression  : source gene TPM < 1 in bulk RNA (CeGaT or BostonGene) = FAIL
  L3 binder      : predicted binder (rank < 2%) only to an allele lost, or to none = FAIL
  L4 cell state  : source gene detected in < DET_CUT of malignant cells that express B2M = FAIL
First failing link per peptide is the first FAIL in that order.

Fixed before running (not tuned after):
  * purity: vendor value (CeGaT 0.60 FFPE block B3 HE estimate; BostonGene 0.66 NGS tumor content, Tumor Portrait p.?).
  * CCF = x / m with x = VAF * (p*CN + 2*(1-p)) / p, m = round(x) clipped to [1, max(CN,1)] when x >= 1, else m = 1.
  * DET_CUT = 5% of B2M+ malignant cells with >=1 UMI of the gene ("not detected" is not defined in the
    prereg; strict zero is also reported, with 1% and 10%).
Deviations / limits, all written to summary.json:
  * L3: no vendor prediction table with ranks exists in the data (neoepitope PDF lists the selected allele only; the
    full table is "requested" in DATA_NOTES.md). No NetMHCpan in the environment. L3 therefore uses the vendor-assigned
    allele plus chr6 copy number; allele-specific loss is not resolvable from CNVkit segments. L3 never fails unless
    total copy number at the HLA locus is < 2 in a block.
  * MT-ND4 (peptides 5, 9): no chrM calls in the VCFs. Clonality is heteroplasmy (vendor NAF 0.11), not a CCF.
    Primary scoring treats it as not evaluable (no L1 fail); sensitivity scoring counts it as a fail.
Controls: (1) known positive: IDH1 R132H and TP53 R273C (truncal events) through the same links; (2) class II peptides on
the same links; (3) permutation: 10 random PASS missense variants present in both blocks, 5000 draws;
(4) matched-TPM random gene sets for the scRNA detection link.
Second method: block-vs-block concordance of the L1 call, BostonGene vs CeGaT bulk TPM, scRNA vs bulk for L2/L4.
"""
import json, re, warnings
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc
from scipy.stats import beta, spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

ROOT = Path("/Users/hunter/Dev/OpenAstro")
DAN = ROOT / "data/dan"
CG = DAN / "1 Genomics/Exome + RNA, CeGaT"
BG = DAN / "1 Genomics/Exome + RNA, BostonGene"
SCD = DAN / "3 Single cell/Single-cell transcriptomics data"
OUT = ROOT / "research/out/H004"; OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261206)

PURITY = {"CeGaT": 0.60, "BostonGene": 0.66}
CCF_CUT = 0.8; TPM_CUT = 1.0; DET_CUT = 0.05
STATES = ["NPC-like", "OPC-like", "AC-like", "MES-like", "Dividing"]
LINKS = ["L1_clonality", "L2_expression", "L3_binder", "L4_cell_state"]

# ---------------------------------------------------------------- peptides
pep = pd.read_csv(DAN / "4 Immune monitoring/immune_monitoring_peptide_responses_v1.0.csv")
pep = pep[["peptide_no", "peptide", "gene", "protein_change", "NAF_DNA", "NAF_RNA", "HLA", "hla_class", "mixture"]].drop_duplicates()
pep = pep.reset_index(drop=True)
pep["is_mito"] = pep.gene.eq("MT-ND4")

# ---------------------------------------------------------------- variants, both blocks
cg = pd.read_csv(CG / "DanielS_December_2023_CeGaT_snvs.csv")
cg = cg[cg.FILTER == "PASS"].copy()
cg["tot"] = cg.TotalTumor; cg["alt"] = cg.AltTumor
cg["key"] = cg.CHROM + ":" + cg.POS.astype(str) + ":" + cg.REF + ":" + cg.ALT

def gene_of(ann, want=None):
    """gene symbol and protein change of the first missense entry of an ANN string"""
    for e in ann.split(","):
        f = e.split("|")
        if len(f) > 10 and "missense_variant" in f[1] and (want is None or f[3] == want):
            return f[3], f[10]
    return None, None
cg_g = cg.ANN.map(lambda a: gene_of(a)); cg["gene"] = [g for g, _ in cg_g]; cg["prot"] = [p for _, p in cg_g]

rows = []
with open(BG / "Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_PASS_VEP.vcf") as fh:
    for ln in fh:
        if ln.startswith("#"): continue
        f = ln.rstrip("\n").split("\t")
        fmt = f[8].split(":"); t = f[10].split(":")
        ad = [int(x) for x in t[fmt.index("AD")].split(",")]
        csq = f[7].split("CSQ=")[1] if "CSQ=" in f[7] else ""
        gene = None
        for e in csq.split(","):
            q = e.split("|")
            if len(q) > 5 and "missense_variant" in q[1]:
                gene = q[3]; break
        rows.append(dict(key=f"{f[0]}:{f[1]}:{f[3]}:{f[4]}", gene=gene, tot=sum(ad), alt=ad[1]))
bg = pd.DataFrame(rows)
bg["is_missense"] = bg.gene.notna()
import hashlib
for _f in [CG/"DanielS_December_2023_CeGaT_snvs.csv", BG/"Somatic-SNV-indel_BostonGene-exome_tissue-2023-12_PASS_VEP.vcf",
           CG/"DanielS_December_2023_CeGaT_cnv.cns", BG/"DanielS_December_2023_BG_cnv.cns", CG/"DS-CeGaT-Raw-RNA-Sequencing-TPM.csv",
           BG/"DanS_valius_integrated_gene_expression_data.xlsx", DAN/"4 Immune monitoring/immune_monitoring_peptide_responses_v1.0.csv"]:
    print("sha256", hashlib.sha256(_f.read_bytes()).hexdigest()[:16], _f.name)
print("variants PASS: CeGaT", len(cg), "BostonGene", len(bg))

# ---------------------------------------------------------------- copy number
cns = pd.read_csv(CG / "DanielS_December_2023_CeGaT_cnv.cns", sep="\t")
bgc = pd.read_csv(BG / "DanielS_December_2023_BG_cnv.cns", sep="\t")
bg_cn_gene = bgc.groupby("gene").cn.first()
def cn_cegat(chrom, pos):
    m = cns[(cns.chromosome == chrom) & (cns.start <= pos) & (cns.end >= pos)]
    return (float(m.cn.iloc[0]), float(m.log2.iloc[0])) if len(m) else (2.0, 0.0)

# ---------------------------------------------------------------- expression, bulk
t = pd.read_csv(CG / "DS-CeGaT-Raw-RNA-Sequencing-TPM.csv", encoding="utf-8-sig"); t.columns = ["gene", "tpm"]
t["tpm"] = pd.to_numeric(t.tpm.astype(str).str.replace(",", "").str.strip(), errors="coerce")
tpm_cg = t.groupby("gene").tpm.sum()
x = pd.read_excel(BG / "DanS_valius_integrated_gene_expression_data.xlsx", sheet_name="Data")
tpm_bg = x.groupby("gene").tpm.sum()

# ---------------------------------------------------------------- CCF
def ccf(vaf, cn, p):
    xx = vaf * (p * cn + 2 * (1 - p)) / p
    m = 1 if xx < 1 else int(np.clip(round(xx), 1, max(int(round(cn)), 1)))
    return xx / m, m
def ccf_ci(alt, tot, cn, p):
    lo = beta.ppf(0.025, alt, tot - alt + 1) if alt > 0 else 0.0
    hi = beta.ppf(0.975, alt + 1, tot - alt)
    m = ccf(alt / tot, cn, p)[1]          # multiplicity fixed at the point estimate so the interval is monotone
    f = lambda v: v * (p * cn + 2 * (1 - p)) / p / m
    return f(lo), f(hi)

def score_variant(chrom, pos, key, gene, block, purity=None):
    p = purity if purity is not None else PURITY[block]
    d = (cg if block == "CeGaT" else bg)
    r = d[d.key == key]
    if not len(r): return None
    r = r.iloc[0]
    if block == "CeGaT": cn, l2 = cn_cegat(chrom, pos)
    else: cn = float(bg_cn_gene.get(gene, 2.0)); l2 = np.nan
    vaf = r.alt / r.tot
    c, m = ccf(vaf, cn, p); lo, hi = ccf_ci(r.alt, r.tot, cn, p)
    return dict(block=block, alt=int(r.alt), depth=int(r.tot), vaf=vaf, cn=cn, log2=l2, purity=p, mult=m, ccf=c, ccf_lo=lo, ccf_hi=hi)

# vaccine variant positions from the CeGaT table (match by gene + protein change, same in BG by position/allele)
VAC = {}
for g, aa3 in [("TP53", "Arg273Cys"), ("PPP2R2B", "Val370Ile"), ("RFC1", "Ala980Thr"), ("AGTPBP1", "Ser330Thr"),
               ("ALS2", "Glu76Asp"), ("BCL11A", "Arg335Gln"), ("CFAP418", "Lys102Glu"), ("WNK2", "Pro802Ala"),
               ("IDH1", "Arg132His"), ("NKD1", "Arg288His")]:
    r = cg[(cg.gene == g) & cg.prot.str.contains(aa3)]
    assert len(r) == 1, (g, len(r))
    r = r.iloc[0]; VAC[g] = (r.CHROM, int(r.POS), r.key)

def clonality_table(purity_override=None, tag="vendor_purity"):
    out = []
    for g, (ch, pos, key) in VAC.items():
        for block in ["CeGaT", "BostonGene"]:
            pur = None
            if purity_override: pur = purity_override[block]
            s = score_variant(ch, pos, key, g, block, pur)
            if s is None: continue
            s.update(gene=g, key=key, purity_mode=tag); out.append(s)
    return pd.DataFrame(out)

clon = clonality_table()
# IDH1-calibrated purity: IDH1 R132H heterozygous clonal at CN 2 => purity = 2*VAF. Sensitivity only.
idh = clon[clon.gene == "IDH1"].set_index("block")
pur_idh = {b: float(min(2 * idh.loc[b, "vaf"], 1.0)) for b in ["CeGaT", "BostonGene"]}
clon_idh = clonality_table(pur_idh, "idh1_calibrated_purity")
clon_all = pd.concat([clon, clon_idh]); clon_all.to_csv(OUT / "clonality_detail.csv", index=False)
print("purity vendor", PURITY, "IDH1-calibrated", pur_idh)
print(clon[["gene", "block", "vaf", "cn", "mult", "ccf", "ccf_lo", "ccf_hi"]].round(3).to_string())

# ---------------------------------------------------------------- single cell
ad = sc.read_10x_h5(SCD / "sample_filtered_feature_bc_matrix.h5"); ad.var_names_make_unique()
ann = pd.read_csv(SCD / "DanS_singlecell_celltype_annotation.csv", index_col=0)["Celltype annotation"]
ann = ann.str.replace(r"\s+", " ", regex=True).str.strip().replace({"Dividing cells (NPC/OPC-like)": "Dividing"})
ad = ad[ad.obs_names.isin(ann.index)].copy(); ad.obs["state"] = ann.loc[ad.obs_names].values
mal = ad[ad.obs.state.isin(STATES)].copy(); mal.X = sp.csc_matrix(mal.X)
print("malignant cells", mal.n_obs)
b2m = np.asarray(mal[:, "B2M"].X.todense()).ravel() > 0
print("B2M+ malignant", int(b2m.sum()), "of", mal.n_obs)
gidx = {g: i for i, g in enumerate(mal.var_names)}
def det_frac(g, mask=None):
    if g not in gidx: return np.nan
    v = np.asarray(mal.X[:, gidx[g]].todense()).ravel() > 0
    return float(v[b2m if mask is None else (b2m & mask)].mean()) if (b2m if mask is None else (b2m & mask)).any() else np.nan
st = mal.obs.state.values
det_rows = []
vac_genes = list(VAC) + ["MT-ND4", "B2M"]
for g in vac_genes:
    r = dict(gene=g, all_b2m_pos=det_frac(g), all_malignant=float((np.asarray(mal.X[:, gidx[g]].todense()).ravel() > 0).mean()))
    for s_ in STATES: r[s_] = det_frac(g, st == s_)
    det_rows.append(r)
det = pd.DataFrame(det_rows).set_index("gene"); det.to_csv(OUT / "sc_detection_by_state.csv")
print(det.round(3).to_string())
b2m_by_state = {s_: float((b2m & (st == s_)).sum() / (st == s_).sum()) for s_ in STATES}

# ---------------------------------------------------------------- L3 binder (limits stated in header)
HLA_CN = {}
for h in ["HLA-A", "HLA-B", "HLA-C"]:
    row = bgc[bgc.gene == h].iloc[0]
    mseg = cns[(cns.chromosome == "chr6") & (cns.start <= row.start) & (cns.end >= row.start)].iloc[0]
    HLA_CN[h] = dict(bg_cn=float(row.cn), cegat_cn=float(mseg.cn), cegat_log2=float(mseg.log2),
                     max_lost_cell_frac=float(min(1.0, (1 - 2 ** mseg.log2) * 2 / PURITY["CeGaT"] / 1) if mseg.log2 < 0 else 0.0))
# fraction of tumor cells with one copy lost, if the log2 shift is a 1-copy loss: log2 = log2((p*(1-f)*... ) simplified:
for h, v in HLA_CN.items():
    r = 2 ** v["cegat_log2"]; f = (1 - r) * 2 / PURITY["CeGaT"]    # 2 - p*f*1 = 2*r
    v["max_lost_cell_frac"] = float(max(0.0, min(1.0, f)))
MOTIF = {  # anchor sanity, information only (class C not scored)
    "A*02:01": (set("LMIVAT QS".replace(" ", "")), set("VLIMAT")),
    "A*24:02": (set("YFWM"), set("FLIWM")),
    "B*18:01": (set("ED"), set("YFLWM")),
}
def motif_ok(pept, allele):
    a = allele.split(",")[0].strip()
    if a not in MOTIF: return "not_scored"
    p2, pc = MOTIF[a]
    return "consistent" if (pept[1] in p2 and pept[-1] in pc) else "inconsistent"

def link_table(clonality, hetero_fail=False):
    rows = []
    for _, r in pep.iterrows():
        g = r.gene; cls1 = r.hla_class == "I"
        rec = dict(peptide_no=r.peptide_no, peptide=r.peptide, gene=g, protein=r.protein_change, hla_class=r.hla_class, hla=r.HLA)
        # L1
        if r.is_mito:
            rec.update(L1_clonality="FAIL" if hetero_fail else "NA", L1_detail=f"mtDNA heteroplasmy NAF_DNA {r.NAF_DNA} (no chrM calls); not a CCF")
        else:
            c = clonality[clonality.gene == g].set_index("block")
            vals = {b: c.loc[b, "ccf"] for b in c.index}
            sub = [b for b, v in vals.items() if v < CCF_CUT]
            rec.update(L1_clonality="FAIL" if sub else "PASS",
                       L1_detail="; ".join(f"{b} CCF {v:.2f} [{c.loc[b,'ccf_lo']:.2f}-{c.loc[b,'ccf_hi']:.2f}] VAF {c.loc[b,'vaf']:.2f} CN {c.loc[b,'cn']:.0f}" for b, v in vals.items()))
            rec["ccf_cegat"] = vals.get("CeGaT"); rec["ccf_bg"] = vals.get("BostonGene")
        # L2
        a, b_ = tpm_cg.get(g, np.nan), tpm_bg.get(g, np.nan)
        rec.update(tpm_cegat=a, tpm_bg=b_, L2_expression="FAIL" if (a < TPM_CUT or b_ < TPM_CUT) else "PASS")
        # L3 (class I only)
        if cls1:
            al = r.HLA.split(",")[0].strip(); loc = "HLA-" + al[0]
            v = HLA_CN[loc]
            lost = v["bg_cn"] < 2 or v["cegat_cn"] < 2
            rec.update(L3_binder="FAIL" if lost else "PASS",
                       L3_detail=f"vendor-selected {r.HLA}; {loc} CN BG {v['bg_cn']:.0f} CeGaT {v['cegat_cn']:.0f} log2 {v['cegat_log2']:.2f} "
                                 f"(<= {v['max_lost_cell_frac']*100:.0f}% of tumor cells could lack 1 unresolved copy); rank not available; motif {motif_ok(r.peptide, r.HLA)}")
        else:
            rec.update(L3_binder="NA", L3_detail="class II, allele not resolved by vendor")
        # L4
        d = det.loc[g, "all_b2m_pos"]
        rec.update(sc_detect_b2mpos=d, L4_cell_state="FAIL" if d < DET_CUT else "PASS")
        order = LINKS if True else None
        fails = [l for l in LINKS if rec[{"L1_clonality": "L1_clonality", "L2_expression": "L2_expression", "L3_binder": "L3_binder", "L4_cell_state": "L4_cell_state"}[l]] == "FAIL"]
        rec["first_failing_link"] = fails[0] if fails else "none"; rec["n_failing_links"] = len(fails)
        rows.append(rec)
    return pd.DataFrame(rows)

T = link_table(clon); T.to_csv(OUT / "peptide_chain.csv", index=False)
T_idh = link_table(clon_idh); T_idh.to_csv(OUT / "peptide_chain_idh1_calibrated.csv", index=False)
T_mito = link_table(clon, hetero_fail=True)
c1 = T[T.hla_class == "I"]; c2 = T[T.hla_class == "II"]
n_fail_primary = int((c1.n_failing_links > 0).sum())
n_fail_idh = int((T_idh[T_idh.hla_class == "I"].n_failing_links > 0).sum())
n_fail_mito = int((T_mito[T_mito.hla_class == "I"].n_failing_links > 0).sum())
print(c1[["peptide_no", "gene"] + LINKS + ["first_failing_link"]].to_string())
print("class I with any failing link: primary", n_fail_primary, "idh1-calibrated", n_fail_idh, "mito-as-fail", n_fail_mito)

# detection threshold sensitivity (L4 only changes)
sens = []
for cut_name, cut in [("strict_zero", 1e-12), ("1pct", 0.01), ("5pct_primary", 0.05), ("10pct", 0.10)]:
    for mode, TT, hf in [("vendor_purity", clon, False), ("vendor_purity_mito_fail", clon, True), ("idh1_purity", clon_idh, False)]:
        tt = link_table(TT, hf)
        tt["L4_cell_state"] = np.where(tt.sc_detect_b2mpos < cut, "FAIL", "PASS")
        tt["nf"] = (tt[LINKS] == "FAIL").sum(1)
        k = tt[tt.hla_class == "I"]
        sens.append(dict(det_cut=cut_name, clonality_mode=mode, n_class1_any_fail=int((k.nf > 0).sum()),
                         n_L1=int((k.L1_clonality == "FAIL").sum()), n_L2=int((k.L2_expression == "FAIL").sum()),
                         n_L3=int((k.L3_binder == "FAIL").sum()), n_L4=int((k.L4_cell_state == "FAIL").sum())))
sens = pd.DataFrame(sens); sens.to_csv(OUT / "sensitivity.csv", index=False); print(sens.to_string())

# ---------------------------------------------------------------- controls
# (1) known positives, same links
kp = clon[clon.gene.isin(["IDH1", "TP53"])][["gene", "block", "vaf", "cn", "ccf", "ccf_lo", "ccf_hi"]]
kp_idh = clon_idh[clon_idh.gene.isin(["TP53", "NKD1"])][["gene", "block", "vaf", "cn", "ccf"]]
kp.to_csv(OUT / "control_known_positive_clonality.csv", index=False)
idh_ccf_vendor = {b: float(clon[(clon.gene == "IDH1") & (clon.block == b)].ccf.iloc[0]) for b in ["CeGaT", "BostonGene"]}
known_pos_pass = all(v >= CCF_CUT for v in idh_ccf_vendor.values())
# (2) class II on same links
cls2_any = int((c2.n_failing_links > 0).sum()); cls2_n = len(c2)
# (3) permutation over random shared PASS missense variants
cg_m = cg[cg.gene.notna()].set_index("key"); bg_m = bg[bg.is_missense].set_index("key")
shared = sorted(set(cg_m.index) & set(bg_m.index) - {v[2] for v in VAC.values()})
bgd = []
for k in shared:
    ch, pos, ref, alt_ = k.split(":"); g = cg_m.loc[k, "gene"]
    sc_ = score_variant(ch, int(pos), k, g, "CeGaT"); sb_ = score_variant(ch, int(pos), k, g, "BostonGene")
    if sc_ is None or sb_ is None: continue
    bgd.append(dict(key=k, gene=g, ccf_cg=sc_["ccf"], ccf_bg=sb_["ccf"], tpm_cg=tpm_cg.get(g, np.nan), tpm_bg=tpm_bg.get(g, np.nan),
                    det=det_frac(g)))
bgd = pd.DataFrame(bgd).dropna(subset=["det", "tpm_cg", "tpm_bg"]).drop_duplicates("gene")
bgd["f1"] = (bgd.ccf_cg < CCF_CUT) | (bgd.ccf_bg < CCF_CUT); bgd["f2"] = (bgd.tpm_cg < TPM_CUT) | (bgd.tpm_bg < TPM_CUT)
bgd["f4"] = bgd.det < DET_CUT; bgd["any"] = bgd.f1 | bgd.f2 | bgd.f4
bgd.to_csv(OUT / "control_background_shared_missense.csv", index=False)
nuc = c1[~c1.gene.eq("MT-ND4")]
obs_any_nonmito = int(((nuc[["L1_clonality", "L2_expression", "L4_cell_state"]] == "FAIL").any(axis=1)).sum())
N = 5000; perm = []
for _ in range(N):
    s = bgd.sample(len(nuc), replace=False, random_state=int(rng.integers(1e9)))
    perm.append(int(s["any"].sum()))
perm = np.array(perm)
p_perm_ge = float((perm >= obs_any_nonmito).mean()); p_perm_le = float((perm <= obs_any_nonmito).mean())
pd.DataFrame({"n_with_any_fail": perm}).to_csv(OUT / "control_permutation_counts.csv", index=False)
bg_rate = float(bgd["any"].mean())
# (4) matched-TPM gene sets for L4
allg = [g for g in mal.var_names if g in tpm_cg.index]
tp = tpm_cg.reindex(allg)
fail_nuc_L4 = int((nuc.L4_cell_state == "FAIL").sum())
matched = []
for g in nuc.gene:
    tv = tpm_cg.get(g, np.nan)
    pool = [h for h in allg if h not in vac_genes and tv / 2 <= tp[h] <= tv * 2]
    matched.append(pool)
fr = np.asarray(mal.X[b2m]).mean(0) if False else None
Xb = (mal.X[np.where(b2m)[0]] > 0).astype(np.float32).tocsc()
det_all = pd.Series(np.asarray(Xb.mean(0)).ravel(), index=mal.var_names)
null_fail = []
for _ in range(2000):
    n = 0
    for pool in matched:
        h = pool[int(rng.integers(len(pool)))]
        n += int(det_all[h] < DET_CUT)
    null_fail.append(n)
null_fail = np.array(null_fail)
pd.DataFrame({"n_L4_fail_of_8_matched_tpm_genes": null_fail}).to_csv(OUT / "control_matched_tpm_L4.csv", index=False)

# ---------------------------------------------------------------- second method
conc = []
for g in VAC:
    a = clon[(clon.gene == g) & (clon.block == "CeGaT")].iloc[0]; b = clon[(clon.gene == g) & (clon.block == "BostonGene")].iloc[0]
    conc.append(dict(gene=g, vaf_cegat=a.vaf, vaf_bg=b.vaf, ccf_cegat=a.ccf, ccf_bg=b.ccf,
                     call_cegat="subclonal" if a.ccf < CCF_CUT else "clonal", call_bg="subclonal" if b.ccf < CCF_CUT else "clonal"))
conc = pd.DataFrame(conc); conc["agree"] = conc.call_cegat == conc.call_bg
conc.to_csv(OUT / "block_concordance.csv", index=False)
rho_vaf = spearmanr(conc.vaf_cegat, conc.vaf_bg)
rho_ccf = spearmanr(conc.ccf_cegat, conc.ccf_bg)
tp_pairs = pd.DataFrame({"cegat": tpm_cg.reindex(list(VAC)), "bg": tpm_bg.reindex(list(VAC))})
tp_pairs.to_csv(OUT / "bulk_tpm_two_vendors.csv")
shared_genes = tpm_cg.index.intersection(tpm_bg.index); shared_genes = shared_genes[(tpm_cg[shared_genes] > 0) & (tpm_bg[shared_genes] > 0)]
rho_tpm_all = spearmanr(tpm_cg[shared_genes], tpm_bg[shared_genes])
# scRNA vs bulk
sc_vs_bulk = spearmanr(det.loc[list(VAC), "all_b2m_pos"], tp_pairs.cegat)

# ---------------------------------------------------------------- figures
colmap = {"PASS": "#4c9f70", "FAIL": "#c0392b", "NA": "#bdbdbd"}
fig, ax = plt.subplots(figsize=(8.5, 5.5))
show = T.copy(); show["lab"] = show.peptide_no.astype(str) + " " + show.gene + " " + show.peptide.str[:12]
for i, (_, r) in enumerate(show.iterrows()):
    for j, l in enumerate(LINKS):
        ax.add_patch(plt.Rectangle((j, -i), 0.95, 0.9, color=colmap[r[l]]))
        ax.text(j + 0.47, -i + 0.42, r[l], ha="center", va="center", fontsize=7, color="white")
ax.set_xlim(0, 4); ax.set_ylim(-len(show) + 0.5, 1)
ax.set_yticks([-i + 0.45 for i in range(len(show))]); ax.set_yticklabels(show.lab, fontsize=7)
ax.set_xticks([j + 0.47 for j in range(4)]); ax.set_xticklabels(["clonal both blocks", "bulk TPM >= 1", "binder, retained allele", "detected in B2M+ tumor cells"], fontsize=7)
ax.axhline(-9.05, color="k", lw=1); ax.set_title("H004 peptide visibility chain (class I above line, class II control below)", fontsize=9)
fig.tight_layout(); fig.savefig(OUT / "fig1_chain_matrix.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 4.5))
cc = clon.copy(); cc["lab"] = cc.gene
for k, (b, mk) in enumerate([("CeGaT", "o"), ("BostonGene", "s")]):
    d = cc[cc.block == b].reset_index(drop=True)
    xs = np.arange(len(d)) + (k - 0.5) * 0.25
    ax.errorbar(xs, d.ccf, yerr=[d.ccf - d.ccf_lo, d.ccf_hi - d.ccf], fmt=mk, label=f"{b} (purity {PURITY[b]:.2f})", capsize=2)
ax.axhline(CCF_CUT, color="r", ls="--", lw=1); ax.set_xticks(range(len(VAC))); ax.set_xticklabels(list(VAC), rotation=45, fontsize=8)
ax.set_ylabel("CCF (95% binomial interval)"); ax.legend(fontsize=8); ax.set_title("Clonality by block, vendor purity", fontsize=9)
fig.tight_layout(); fig.savefig(OUT / "fig2_ccf_by_block.png", dpi=150); plt.close(fig)

fig, axs = plt.subplots(1, 3, figsize=(12, 3.8))
axs[0].hist(perm, bins=np.arange(-0.5, len(nuc) + 1.5, 1), color="#888"); axs[0].axvline(obs_any_nonmito, color="r")
axs[0].set_title(f"random shared variants, any fail (n={len(nuc)})\nobserved {obs_any_nonmito}", fontsize=8)
axs[1].hist(null_fail, bins=np.arange(-0.5, 9.5, 1), color="#888"); axs[1].axvline(fail_nuc_L4, color="r")
axs[1].set_title("L4 fails among 8 matched-TPM random genes\nred = vaccine genes", fontsize=8)
dd = det.loc[list(VAC) + ["MT-ND4"], "all_b2m_pos"]
axs[2].bar(dd.index, dd.values); axs[2].axhline(DET_CUT, color="r", ls="--"); axs[2].tick_params(axis="x", rotation=60, labelsize=7)
axs[2].set_title("detection among B2M+ tumor cells", fontsize=8)
fig.tight_layout(); fig.savefig(OUT / "fig3_controls.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- chain export for viz
chain = {"hypothesis": "H004", "links": LINKS, "thresholds": dict(ccf=CCF_CUT, tpm=TPM_CUT, detection=DET_CUT),
         "peptides": []}
for _, r in T.iterrows():
    chain["peptides"].append({k: (None if (isinstance(v, float) and np.isnan(v)) else (v.item() if hasattr(v, "item") else v))
                              for k, v in r.items()})
(OUT / "chain.json").write_text(json.dumps(chain, indent=1, default=str))
(OUT / "chain.json.md").write_text(
    "# chain.json\n\nOne object per vaccine peptide (18 rows, class I first) under `peptides`.\n"
    "Fields: peptide_no, peptide, gene, protein, hla_class, hla, L1_clonality, L1_detail, ccf_cegat, ccf_bg, tpm_cegat, tpm_bg,\n"
    "L2_expression, L3_binder, L3_detail, sc_detect_b2mpos (fraction 0-1), L4_cell_state, first_failing_link, n_failing_links.\n"
    "Link values: PASS, FAIL, NA. `links` gives the chain order; `thresholds` the cut values. No patient identifiers.\n"
    "Source script: research/analyses/H004_peptide_visibility_chain.py.\n")

# ---------------------------------------------------------------- summary
first = c1.first_failing_link.value_counts().to_dict()
summ = dict(
    n_class1=int(len(c1)), n_class1_any_fail_primary=n_fail_primary, n_class1_any_fail_idh1_purity=n_fail_idh,
    n_class1_any_fail_mito_as_fail=n_fail_mito, first_failing_link_counts_primary=first,
    n_L1_fail=int((c1.L1_clonality == "FAIL").sum()), n_L2_fail=int((c1.L2_expression == "FAIL").sum()),
    n_L3_fail=int((c1.L3_binder == "FAIL").sum()), n_L4_fail=int((c1.L4_cell_state == "FAIL").sum()),
    class2_any_fail=cls2_any, class2_n=cls2_n,
    purity_vendor=PURITY, purity_idh1_calibrated=pur_idh, idh1_ccf_vendor_purity=idh_ccf_vendor, known_positive_idh1_passes_ccf=known_pos_pass,
    permutation=dict(observed_nuclear_any_fail=obs_any_nonmito, n_nuclear=int(len(nuc)), background_rate_per_variant=bg_rate,
                     background_n=int(len(bgd)), mean_random=float(perm.mean()), p_random_ge_obs=p_perm_ge, p_random_le_obs=p_perm_le),
    matched_tpm_L4=dict(observed_L4_fail_nuclear=fail_nuc_L4, null_mean=float(null_fail.mean()), p_ge=float((null_fail >= fail_nuc_L4).mean())),
    second_method=dict(block_call_agreement=f"{int(conc.agree.sum())}/{len(conc)}", spearman_vaf=[float(rho_vaf.statistic), float(rho_vaf.pvalue)],
                       spearman_ccf=[float(rho_ccf.statistic), float(rho_ccf.pvalue)],
                       spearman_bulk_tpm_all_shared_genes=float(rho_tpm_all.statistic), n_genes=int(len(shared_genes)),
                       spearman_sc_detect_vs_bulk_tpm_vaccine_genes=[float(sc_vs_bulk.statistic), float(sc_vs_bulk.pvalue)]),
    hla_cn=HLA_CN, b2m_pos_fraction_by_state=b2m_by_state, n_malignant=int(mal.n_obs), n_b2m_pos_malignant=int(b2m.sum()),
    limits=["no vendor binding-rank table in data; L3 uses vendor-selected allele and total copy number only",
            "MT-ND4 clonality not a CCF; chrM not in VCFs", "vendor purity is a histology/NGS estimate; IDH1-calibrated purity reported as sensitivity",
            "CNVkit total copy number only, allele-specific loss not resolvable", "Flex probe-based scRNA: detection depends on probe sensitivity"],
)
(OUT / "summary.json").write_text(json.dumps(summ, indent=1, default=str))
print(json.dumps(summ, indent=1, default=str))
