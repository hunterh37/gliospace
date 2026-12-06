"""Export 2 mm uint8 volumes of every NIfTI study/sequence for the OpenAstro app.
Writes only to research/out/scan_volume/. Input: data/dan/5 Imaging/MRI NIfTI (aligned, face removed)/scans.
vol_<date>_<seq>.bin = uint8, x fastest (index = (z*ny + y)*nx + x), plus .json sidecar."""
import hashlib, json, sys
from pathlib import Path
import numpy as np
import nibabel as nib

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/dan/5 Imaging/MRI NIfTI (aligned, face removed)/scans"
OUT = ROOT / "research/out/scan_volume"
SEQS = ("flair", "t1post", "adc")

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    files = sorted(SRC.glob("*.nii.gz"))
    n = 0
    for p in files:
        date, seq = p.name[:-7].split("_", 1)
        if seq not in SEQS:
            continue
        img = nib.load(str(p))
        a = np.asarray(img.dataobj, dtype=np.float32)
        if a.ndim == 4:
            a = a[..., 0]
        a = np.nan_to_num(a)
        nx, ny, nz = (s // 2 * 2 for s in a.shape)
        a = a[:nx, :ny, :nz]
        d = a.reshape(nx // 2, 2, ny // 2, 2, nz // 2, 2).mean(axis=(1, 3, 5))
        vox = d[d > 0]
        lo, hi = (float(x) for x in np.percentile(vox, [1, 99.5]))
        u = np.clip((d - lo) / (hi - lo), 0, 1) * 255
        u = np.rint(u).astype(np.uint8)
        arr = np.ascontiguousarray(u.transpose(2, 1, 0))  # z, y, x
        arr.tofile(OUT / f"vol_{date}_{seq}.bin")
        step = np.array([[2, 0, 0, 0.5], [0, 2, 0, 0.5], [0, 0, 2, 0.5], [0, 0, 0, 1]])
        aff = img.affine @ step
        digest = sha256(p)
        side = {"study": date, "sequence": seq, "dims": list(d.shape), "spacing_mm": [2.0, 2.0, 2.0],
                "affine": aff.tolist(), "axcodes": "".join(nib.aff2axcodes(aff)),
                "window": {"low": lo, "high": hi, "percentiles": [1, 99.5], "of": "nonzero voxels"},
                "source_file": p.name, "source_sha256": digest, "voxel_order": "x fastest, then y, then z"}
        (OUT / f"vol_{date}_{seq}.json").write_text(json.dumps(side))
        print(f"{digest}  {p.name}  dims={list(d.shape)} axcodes={side['axcodes']}")
        n += 1
    print(f"exported {n} volumes of {len(files)} inputs to {OUT}")

if __name__ == "__main__":
    sys.exit(main())
