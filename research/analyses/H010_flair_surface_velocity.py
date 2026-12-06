"""H010: FLAIR lesion surface velocity vs segmentation-disagreement band.

Plan (ledger analysis_plan): two threshold segmentations per FLAIR (normal-tissue 2 SD and 3 SD),
band = 95th percentile of distance between the two segmentations' surfaces on the same scan,
signed distance between consecutive mask surfaces, connected-component patch areas.
Controls: pre-baseline intervals (known movement), contralateral (left) hemisphere (negative),
synthetic injected bulge (known positive). Second method: volume time series with a
shell-volume band, compared with the viewer's published volumes (independent measurement).

Baseline = 2024-04-23 (first scan after chemoradiation ended 2024-03-28).
Run: .venv/bin/python research/analyses/H010_flair_surface_velocity.py
"""
import json, os, sys
import numpy as np, pandas as pd, nibabel as nib
from scipy import ndimage as ndi
from skimage import measure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D = os.path.join(ROOT, "data/dan/5 Imaging/MRI NIfTI (aligned, face removed)/")
OUT = os.path.join(ROOT, "research/out/H010/")
os.makedirs(OUT, exist_ok=True)
AREA_MIN = 100.0  # mm^2 = 1 cm^2
BASELINE = "2024-04-23"
KS = (2, 3)
rng = np.random.default_rng(10)

import hashlib
def _h(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()[:12]
vv = pd.read_csv(D + "viewer_volumes.csv")
for _p in [D + "viewer_volumes.csv", D + "masks/brainmask.nii.gz"] + [D + f"scans/{d}_flair.nii.gz" for d in vv.date]:
    print("sha256", os.path.basename(_p), _h(_p))
dates = list(vv.date)
bmimg = nib.load(D + "masks/brainmask.nii.gz")
A = bmimg.affine
bm = bmimg.get_fdata() > 0
ii, jj, kk = np.indices(bm.shape)
X = A[0, 0] * ii + A[0, 1] * jj + A[0, 2] * kk + A[0, 3]
cx = X[bm].mean()
left = bm & (X < cx)
core = ndi.binary_erosion(left, iterations=5)
inner = ndi.binary_erosion(bm, iterations=3)


def hist_mode(v):
    h, e = np.histogram(v, bins=200)
    h = ndi.gaussian_filter1d(h.astype(float), 3)
    i = h.argmax()
    return 0.5 * (e[i] + e[i + 1])


def segment(date):
    f = nib.load(D + f"scans/{date}_flair.nii.gz").get_fdata().astype(np.float32)
    v = f[core]
    v = v[v > 0.6 * np.median(v)]  # drop CSF-dark voxels
    mu = hist_mode(v)
    sd = 1.4826 * np.median(np.abs(v - mu))
    z = (f - mu) / sd
    masks = {}
    for k in KS:
        m = (z > k) & inner
        lab, n = ndi.label(m)
        if n:
            sz = ndi.sum(m, lab, range(1, n + 1))
            keep = np.isin(lab, 1 + np.flatnonzero(sz >= 100))  # >= 0.1 mL
            m = keep
        masks[k] = m
    return masks, mu, sd


def sdf(m):
    """signed distance in mm: positive outside, negative inside."""
    return (ndi.distance_transform_edt(~m) - ndi.distance_transform_edt(m)).astype(np.float32)


def mesh(m, step=1):
    f = ndi.gaussian_filter(m.astype(np.float32), 0.75)
    if f.max() <= 0.5:
        return np.zeros((0, 3), np.float32), np.zeros((0, 3), np.int64)
    v, fc, _, _ = measure.marching_cubes(f, 0.5, step_size=step)
    return v.astype(np.float32), fc.astype(np.int64)


def world(v):
    return (A[:3, :3] @ v.T).T + A[:3, 3]


def tri_area(v, fc):
    p = v[fc]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def samp(S, v):
    return ndi.map_coordinates(S, v.T, order=1, mode="nearest")


def patches(v, fc, bad, roi_v):
    """largest connected patch area (mm^2) of faces whose 3 vertices are bad and inside roi."""
    ok = bad & roi_v
    fm = ok[fc].all(axis=1)
    if not fm.any():
        return 0.0, 0, None
    ff = fc[fm]
    ar = tri_area(v, fc)[fm]
    # connected components over vertices
    uniq, inv = np.unique(ff.ravel(), return_inverse=True)
    inv = inv.reshape(ff.shape)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n = len(uniq)
    r = np.concatenate([inv[:, 0], inv[:, 1], inv[:, 2]])
    c = np.concatenate([inv[:, 1], inv[:, 2], inv[:, 0]])
    g = coo_matrix((np.ones(len(r)), (r, c)), shape=(n, n))
    nc, lab = connected_components(g, directed=False)
    fl = lab[inv[:, 0]]
    areas = np.bincount(fl, weights=ar, minlength=nc)
    big = int(areas.argmax())
    return float(areas.max()), int((areas >= AREA_MIN).sum()), (ff[fl == big], v)


# ---------- segment all scans ----------
seg, norm = {}, {}
for d in dates:
    m, mu, sd = segment(d)
    seg[d] = m
    norm[d] = (mu, sd)
    print(d, round(mu), round(sd), {k: round(m[k].sum() / 1e3, 1) for k in KS}, flush=True)

right = bm & (X >= cx)
# ---- lesion ROI: persistent right-hemisphere 3SD signal (post-baseline), opened, dilated 15 mm; mirrored for control
acc = np.zeros(bm.shape, np.float32)
for d in dates:
    seg[d] = {k: ndi.binary_opening(seg[d][k], iterations=1) for k in KS}
    if d >= BASELINE:
        acc += seg[d][3] & right
acc /= sum(d >= BASELINE for d in dates)
lab, nlab = ndi.label(acc >= 0.2)
szs = ndi.sum(acc >= 0.2, lab, range(1, nlab + 1))
core_roi = lab == (1 + int(np.argmax(szs)))
ROI_R = ndi.binary_dilation(core_roi, structure=ndi.generate_binary_structure(3, 1), iterations=15) & right
# mirror across x = cx in world coordinates
Ainv = np.linalg.inv(A)
wx = np.stack([X, A[1, 0] * ii + A[1, 1] * jj + A[1, 2] * kk + A[1, 3], A[2, 0] * ii + A[2, 1] * jj + A[2, 2] * kk + A[2, 3]], 0)
mir = wx.copy(); mir[0] = 2 * cx - mir[0]
vox = np.tensordot(Ainv[:3, :3], mir, axes=(1, 0)) + Ainv[:3, 3][:, None, None, None]
ROI_L = (ndi.map_coordinates(ROI_R.astype(np.float32), vox, order=1) > 0.5) & left
ROI_ALL = ROI_R | ROI_L
ROI_IN = ndi.binary_erosion(ROI_ALL, iterations=3).astype(np.float32)
print("ROI_R ml", ROI_R.sum() / 1e3, "ROI_L ml", ROI_L.sum() / 1e3, "core ml", core_roi.sum() / 1e3, flush=True)
for d in dates:
    seg[d] = {k: seg[d][k] & ROI_ALL for k in KS}


def inroi(v):
    return samp(ROI_IN, v) > 0.5


vol_rows = []
for d in dates:
    r = dict(date=d)
    for k in KS:
        r[f"V{k}sd_R_ml"] = (seg[d][k] & right).sum() / 1e3
        r[f"V{k}sd_L_ml"] = (seg[d][k] & left).sum() / 1e3
        r[f"V{k}sd_all_ml"] = seg[d][k].sum() / 1e3
    vol_rows.append(r)
vol = pd.DataFrame(vol_rows).merge(vv, on="date")

# ---------- band per scan, meshes ----------
meshes, band = {}, {}
band_rows = []
for d in dates:
    s2 = sdf(seg[d][2]); s3 = sdf(seg[d][3])
    v3, f3 = mesh(seg[d][3]); v2, f2 = mesh(seg[d][2])
    meshes[d] = {3: (v3, f3), 2: (v2, f2)}
    # 3SD surface vertices measured against the 2SD surface and vice versa
    d32 = np.abs(samp(s2, v3)) if len(v3) else np.array([])
    d23 = np.abs(samp(s3, v2)) if len(v2) else np.array([])
    for hemi, sel in (("R", lambda v: (world(v)[:, 0] >= cx) & inroi(v)), ("L", lambda v: (world(v)[:, 0] < cx) & inroi(v))):
        a = d32[sel(v3)] if len(v3) else d32
        b = d23[sel(v2)] if len(v2) else d23
        both = np.concatenate([a, b])
        band_rows.append(dict(date=d, hemi=hemi, band_mm=float(np.percentile(both, 95)) if len(both) else np.nan,
                              median_mm=float(np.median(both)) if len(both) else np.nan))
    print("band", d, [round(r["band_mm"], 2) for r in band_rows[-2:]], flush=True)
bdf = pd.DataFrame(band_rows)
bdf.to_csv(OUT + "band_per_scan.csv", index=False)
bandR = dict(zip(bdf[bdf.hemi == "R"].date, bdf[bdf.hemi == "R"].band_mm))
bandL = dict(zip(bdf[bdf.hemi == "L"].date, bdf[bdf.hemi == "L"].band_mm))


def interval(da, db, k, hemi, band_mm, S_a=None, S_b=None, seg_b=None, mesh_b=None):
    va, fa = meshes[da][k]
    vb, fb = meshes[db][k] if mesh_b is None else mesh_b
    if S_a is None:
        S_a = sdf(seg[da][k])
    if S_b is None:
        S_b = sdf(seg[db][k])
    sel = (lambda v: (world(v)[:, 0] >= cx) & inroi(v)) if hemi == "R" else (lambda v: (world(v)[:, 0] < cx) & inroi(v))
    out = {}
    # growth: vertices of b outside a ; recession: vertices of a outside b
    sdg = samp(S_a, vb) if len(vb) else np.zeros(0)
    sdr = samp(S_b, va) if len(va) else np.zeros(0)
    ag, ng, pg = patches(vb, fb, sdg > band_mm, sel(vb)) if len(vb) else (0.0, 0, None)
    ar, nr, pr = patches(va, fa, sdr > band_mm, sel(va)) if len(va) else (0.0, 0, None)
    return dict(grow_area_mm2=ag, grow_n_ge1cm2=ng, rec_area_mm2=ar, rec_n_ge1cm2=nr,
                max_area_mm2=max(ag, ar), sd_grow=sdg, sd_rec=sdr, vb=vb, fb=fb)


rows = []
sd_cache = {}


def get_sdf(d, k):
    if (d, k) not in sd_cache:
        sd_cache.clear()
        sd_cache[(d, k)] = sdf(seg[d][k])
    return sd_cache[(d, k)]


pairs = list(zip(dates[:-1], dates[1:]))
export_sd = {}
for da, db in pairs:
    for k in KS:
        Sa = sdf(seg[da][k]); Sb = sdf(seg[db][k])
        for hemi, bd in (("R", bandR), ("L", bandL)):
            bmax = max(bd[da], bd[db]); bmin = min(bd[da], bd[db])
            res = interval(da, db, k, hemi, bmax, Sa, Sb)
            res_lo = interval(da, db, k, hemi, bmin, Sa, Sb)
            rows.append(dict(date_a=da, date_b=db, days=(pd.Timestamp(db) - pd.Timestamp(da)).days,
                             phase="post_baseline" if da >= BASELINE else "pre_baseline",
                             seg=f"{k}SD", hemi=hemi, band_mm=bmax, band_min_mm=bmin,
                             grow_area_mm2=res["grow_area_mm2"], rec_area_mm2=res["rec_area_mm2"],
                             max_area_mm2=res["max_area_mm2"],
                             max_area_mm2_lowband=res_lo["max_area_mm2"],
                             n_patches_ge1cm2=res["grow_n_ge1cm2"] + res["rec_n_ge1cm2"]))
            if k == 3 and hemi == "R":
                export_sd[db] = res["sd_grow"]
        print("interval", da, db, k, flush=True)
iv = pd.DataFrame(rows)
iv.to_csv(OUT + "interval_patches.csv", index=False)

# ---------- known-positive: injected bulge ----------
inj = []
for da, db in pairs[4:]:
    k = 3
    m = seg[da][k]
    va, fa = meshes[da][k]
    vw = world(va)
    selv = np.flatnonzero((vw[:, 0] >= cx) & inroi(va))
    if len(selv) == 0:
        continue
    c = va[rng.choice(selv)]
    bmax = max(bandR[da], bandR[db])
    r = bmax + 4.0
    g = np.indices(m.shape).astype(np.float32)
    ball = ((g[0] - c[0]) ** 2 + (g[1] - c[1]) ** 2 + (g[2] - c[2]) ** 2) <= r ** 2
    mb = (m | ball) & ROI_ALL
    vb, fb = mesh(mb)
    Sa = sdf(m); Sb = sdf(mb)
    saved = meshes.get(db + "_inj")
    sdg = samp(Sa, vb)
    sel = (world(vb)[:, 0] >= cx) & inroi(vb)
    a, n, _ = patches(vb, fb, sdg > bmax, sel)
    inj.append(dict(date_a=da, injected_radius_mm=r, band_mm=bmax, detected_area_mm2=a, detected=bool(a >= AREA_MIN)))
inj = pd.DataFrame(inj)
inj.to_csv(OUT + "control_injected_bulge.csv", index=False)
print(inj)

# ---------- second method: volume series ----------
shell = []
for d in dates:
    S = sdf(seg[d][3])
    b = bandR[d]
    shell.append(dict(date=d, V3_ml=(S <= 0).sum() / 1e3,
                      shell_up_ml=(S <= b).sum() / 1e3 - (S <= 0).sum() / 1e3,
                      shell_dn_ml=(S <= 0).sum() / 1e3 - (S <= -b).sum() / 1e3))
sh = pd.DataFrame(shell)
vol = vol.merge(sh, on="date")
vol["dV3_ml"] = vol.V3_ml.diff()
vol["dV3_R_ml"] = vol.V3sd_R_ml.diff()
vol["dV3_L_ml"] = vol.V3sd_L_ml.diff()
vol["vol_band_ml"] = np.maximum(vol.shell_up_ml, vol.shell_dn_ml)
vol["exceeds_vol_band"] = vol.dV3_R_ml.abs() > vol.vol_band_ml
vol.to_csv(OUT + "volume_series.csv", index=False)
r_strict = np.corrcoef(vol.V3sd_all_ml[1:], vol.flair_signal_ml_strict_99_5th[1:])[0, 1]
r_broad = np.corrcoef(vol.V2sd_all_ml[1:], vol.flair_signal_ml_broad_96th[1:])[0, 1]
# post-baseline only
pb = vol[vol.date >= BASELINE]
r_strict_pb = np.corrcoef(pb.V3sd_all_ml, pb.flair_signal_ml_strict_99_5th)[0, 1]
print("corr own3SD vs viewer strict:", r_strict, " post-baseline:", r_strict_pb, " 2SD vs broad:", r_broad)

# ---------- summaries ----------
post = iv[iv.phase == "post_baseline"]
summ = {}
for (sg, hemi), g in post.groupby(["seg", "hemi"]):
    summ[f"{sg}_{hemi}"] = dict(n_intervals=len(g), n_over=int((g.max_area_mm2 >= AREA_MIN).sum()),
                                 n_over_lowband=int((g.max_area_mm2_lowband >= AREA_MIN).sum()),
                                 max_area_mm2=float(g.max_area_mm2.max()),
                                 median_area_mm2=float(g.max_area_mm2.median()))
pre = iv[(iv.phase == "pre_baseline") & (iv.hemi == "R")]
summ["pre_baseline_R"] = {f"{r.seg}_{r.date_a}_{r.date_b}": float(r.max_area_mm2) for r in pre.itertuples()}
summ["injected_detected"] = f"{int(inj.detected.sum())}/{len(inj)}"
summ["corr_own3SD_vs_viewer_strict_all"] = float(r_strict)
summ["corr_own3SD_vs_viewer_strict_postbaseline"] = float(r_strict_pb)
summ["corr_own2SD_vs_viewer_broad_all"] = float(r_broad)
summ["bands_R_mm"] = {k: round(v, 2) for k, v in bandR.items()}
summ["vol_exceed_dates"] = list(vol[(vol.date > BASELINE) & vol.exceeds_vol_band].date)
json.dump(summ, open(OUT + "summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))

# ---------- figures ----------
fig, ax = plt.subplots(1, 2, figsize=(13, 4.5), sharey=True)
for a_, sg in zip(ax, ("3SD", "2SD")):
    for hemi, col in (("R", "#1b4f9c"), ("L", "#888888")):
        g = iv[(iv.seg == sg) & (iv.hemi == hemi)]
        x = pd.to_datetime(g.date_b)
        a_.plot(x, g.max_area_mm2 / 100, "o-", color=col, label=f"{'right (lesion)' if hemi=='R' else 'left (control)'}")
    a_.axhline(1, color="#c0392b", ls="--", label="1 cm2 kill line")
    a_.axvline(pd.Timestamp(BASELINE), color="k", ls=":", label="baseline")
    a_.set_yscale("symlog", linthresh=0.1)
    a_.set_title(f"largest patch beyond band, {sg} segmentation")
    a_.set_ylabel("cm2"); a_.tick_params(axis="x", rotation=45)
ax[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig(OUT + "patch_area_by_interval.png", dpi=130); plt.close()

fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
x = pd.to_datetime(vol.date)
ax[0].plot(x, vol.V3sd_all_ml, "o-", label="own 3SD"); ax[0].plot(x, vol.flair_signal_ml_strict_99_5th, "s--", label="viewer strict")
ax[0].plot(x, vol.V2sd_all_ml, "o-", alpha=.5, label="own 2SD"); ax[0].plot(x, vol.flair_signal_ml_broad_96th, "s--", alpha=.5, label="viewer broad")
ax[0].set_yscale("log"); ax[0].set_title("FLAIR signal volume, mL"); ax[0].legend(fontsize=7); ax[0].tick_params(axis="x", rotation=45)
ax[1].plot(x, vol.V3sd_R_ml, "o-", color="#1b4f9c", label="right 3SD"); ax[1].plot(x, vol.V3sd_L_ml, "o-", color="#888", label="left 3SD")
ax[1].errorbar(x, vol.V3sd_R_ml, yerr=[vol.shell_dn_ml, vol.shell_up_ml], fmt="none", ecolor="#1b4f9c", alpha=.3)
ax[1].set_title("hemisphere 3SD volume, bars = band shell"); ax[1].legend(fontsize=8); ax[1].tick_params(axis="x", rotation=45)
ax[2].plot(x, [bandR[d] for d in dates], "o-", label="right"); ax[2].plot(x, [bandL[d] for d in dates], "o-", color="#888", label="left")
ax[2].set_title("band (95th pct 2SD vs 3SD distance), mm"); ax[2].legend(fontsize=8); ax[2].tick_params(axis="x", rotation=45)
plt.tight_layout(); plt.savefig(OUT + "volume_and_band.png", dpi=130); plt.close()

# ---------- viz export (scan) ----------
prev = None
for d in dates:
    v, fc = meshes[d][3]
    pos = world(v).astype(np.float32)
    if d in export_sd and len(v):
        # scalar on current mesh: signed distance to previous scan's 3SD mask
        S_prev = sdf(seg[prev][3])
        sc = samp(S_prev, v).astype(np.float32)
        sc[world(v)[:, 0] < cx] = np.float32("nan") if False else sc[world(v)[:, 0] < cx]
    else:
        sc = np.full(len(v), np.nan, np.float32)
    for label, (pv, pf, ps) in {"flair": (pos, fc, sc)}.items():
        with open(OUT + f"mesh_{d}_{label}.bin", "wb") as fh:
            fh.write(pv.astype("<f4").tobytes()); fh.write(pf.astype("<u4").tobytes()); fh.write(ps.astype("<f4").tobytes())
        json.dump(dict(label=label, study=d, n_vertices=int(len(pv)), n_triangles=int(len(pf)),
                       layout="float32 xyz[n_vertices*3], uint32 idx[n_triangles*3], float32 scalar[n_vertices]",
                       units="mm, scanner RAS (nib affine of aligned 1 mm grid)",
                       scalar="signed distance (mm) to previous study's 3SD FLAIR surface; positive = grown outward; NaN for first study",
                       scalar_range=[float(np.nanmin(ps)) if np.isfinite(ps).any() else None, float(np.nanmax(ps)) if np.isfinite(ps).any() else None],
                       band_mm_right=float(bandR[d]), source="research/analyses/H010_flair_surface_velocity.py",
                       note="enhancing and cavity meshes not produced by this analysis"),
                  open(OUT + f"mesh_{d}_{label}.json", "w"), indent=1)
    if d == dates[0] or True:
        bv, bf, _, _ = measure.marching_cubes(ndi.gaussian_filter(bm.astype(np.float32), 1.0), 0.5, step_size=2)
        bp = world(bv).astype(np.float32)
        if d == dates[0]:
            bcache = (bp, bf.astype(np.uint32))
        bp, bfc = bcache
        with open(OUT + f"mesh_{d}_brain.bin", "wb") as fh:
            fh.write(bp.astype("<f4").tobytes()); fh.write(bfc.astype("<u4").tobytes()); fh.write(np.full(len(bp), np.nan, "<f4").tobytes())
        json.dump(dict(label="brain", study=d, n_vertices=int(len(bp)), n_triangles=int(len(bfc)),
                       layout="float32 xyz, uint32 idx, float32 scalar (all NaN)", units="mm, scanner RAS"),
                  open(OUT + f"mesh_{d}_brain.json", "w"), indent=1)
    prev = d
print("done")
