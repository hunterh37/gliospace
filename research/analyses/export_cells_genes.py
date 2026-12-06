"""Viz export only (no hypothesis). Adds per-cell gene vectors for the demo story to research/out/H002/genes,
aligned to cells_barcodes.txt. Same normalization as H002: log1p(CP10K)."""
import hashlib, json
from pathlib import Path
import numpy as np, scanpy as sc

ROOT = Path("/Users/hunter/Dev/OpenAstro")
D = ROOT / "data/dan/3 Single cell/Single-cell transcriptomics data"
OUT = ROOT / "research/out/H002"
GENES = ["CD74", "CIITA", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DRB1", "HLA-DMA", "HLA-DMB",
         "PTPRC", "CD4", "CD8A", "CD3E", "P2RY12", "CX3CR1", "SOX2", "OLIG2", "MKI67", "IDH1"]
h5 = D / "sample_filtered_feature_bc_matrix.h5"
print("input", h5.name, hashlib.sha256(h5.read_bytes()).hexdigest()[:16])
ad = sc.read_10x_h5(h5); ad.var_names_make_unique()
bc = (OUT / "cells_barcodes.txt").read_text().split("\n")
ad = ad[bc].copy()
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
written, absent = [], []
for g in GENES:
    if g not in ad.var_names: absent.append(g); continue
    v = np.asarray(ad[:, g].X.todense()).ravel().astype("<f4")
    v.tofile(OUT / "genes" / f"{g}.bin")
    json.dump(dict(n_cells=int(len(v)), unit="log1p(CP10K)", min=float(v.min()), max=float(v.max()),
                   source="research/analyses/export_cells_genes.py"), open(OUT / "genes" / f"{g}.json", "w"))
    written.append(g)
print("written", written); print("no probe", absent)
