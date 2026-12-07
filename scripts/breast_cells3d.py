#!/usr/bin/env python
"""Map Xenium rep1/rep2 cells into the VALIS-aligned unified 3D coordinate frame.

Coordinate chain per rep:
  cells.parquet (x_centroid, y_centroid in microns)
    -> / 0.2125                      (Xenium morphology pixels)
    -> @ inv(he_homography).T        (full-res H&E pixels of that rep)
    -> slide.warp_xy(crop=True)      (VALIS warped + cropped frame of rep1)
  z: rep1 = 0 px, rep2 = 5um / 0.363788 um/px = 13.74 px

Outputs (results/):
  cells3d.bin   N x 6 float32: x, y, z, r_nucleus, r_cell, type_id
  cells3d.json  meta: type names/colors/counts, slide dims, um/px
  qc_cells3d_overlay.png  cells overlaid on the warped slides, colored by type
"""
import gzip, json, os, sys
import numpy as np
import pandas as pd

BASE = "/mnt/storage/bzhang/breast3d"
DATA = os.path.join(BASE, "data", "xenium")
REG_PICKLE = os.path.join(BASE, "valis_out", "valis_in", "data", "valis_in_registrar.pickle")
SLIDES_DIR = os.path.join(BASE, "valis_out", "slides")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

XENIUM_UM_PER_PX = 0.2125
HE_UM_PER_PX = 0.363788
Z_STEP_PX = 5.0 / HE_UM_PER_PX  # 13.74

TYPES = [
    "Unlabeled", "Invasive_Tumor", "Prolif_Invasive_Tumor", "DCIS_1", "DCIS_2",
    "Myoepi_ACTA2+", "Myoepi_KRT15+", "Endothelial", "Perivascular-Like",
    "Stromal", "Stromal_&_T_Cell_Hybrid", "Macrophages_1", "Macrophages_2",
    "CD4+_T_Cells", "CD8+_T_Cells", "B_Cells", "T_Cell_&_Tumor_Hybrid",
    "IRF7+_DCs", "LAMP3+_DCs", "Mast_Cells",
]
# H&E-flavored palette (hex)
COLORS = {
    "Unlabeled": "#9ca3af", "Invasive_Tumor": "#7e22ce",
    "Prolif_Invasive_Tumor": "#a855f7", "DCIS_1": "#c084fc", "DCIS_2": "#d8b4fe",
    "Myoepi_ACTA2+": "#f59e0b", "Myoepi_KRT15+": "#fbbf24",
    "Endothelial": "#dc2626", "Perivascular-Like": "#f87171",
    "Stromal": "#3b82f6", "Stromal_&_T_Cell_Hybrid": "#60a5fa",
    "Macrophages_1": "#16a34a", "Macrophages_2": "#4ade80",
    "CD4+_T_Cells": "#06b6d4", "CD8+_T_Cells": "#0891b2", "B_Cells": "#0e7490",
    "T_Cell_&_Tumor_Hybrid": "#e879f9", "IRF7+_DCs": "#84cc16",
    "LAMP3+_DCs": "#65a30d", "Mast_Cells": "#fb7185",
}
type_id = {t: i for i, t in enumerate(TYPES)}

print("loading registrar...", flush=True)
from valis import registration
reg = registration.load_registrar(REG_PICKLE)
print("slides:", list(reg.slide_dict.keys()), flush=True)

def load_rep(rep, slide_key, z):
    rep_dir = os.path.join(DATA, rep)
    outs = os.path.join(rep_dir, "outs", "outs")
    with gzip.open(os.path.join(rep_dir, "he_homography.csv.gz"), "rt") as f:
        H = np.linalg.inv(np.loadtxt(f, delimiter=",").reshape(3, 3))
    cells = pd.read_parquet(os.path.join(outs, "cells.parquet"))
    xy_um = cells[["x_centroid", "y_centroid"]].to_numpy()
    xy_px = xy_um / XENIUM_UM_PER_PX
    hom = np.concatenate([xy_px, np.ones((len(xy_px), 1))], axis=1) @ H.T
    xy_he = hom[:, :2] / hom[:, 2:3]

    slide = reg.slide_dict[slide_key]
    warped = np.empty_like(xy_he)
    CH = 40000
    for i in range(0, len(xy_he), CH):
        chunk = xy_he[i:i + CH]
        try:
            w = slide.warp_xy(chunk, non_rigid=True, crop=True)
        except Exception as e:
            if i == 0:
                print(f"  {rep}: non_rigid warp failed ({e}), falling back to rigid", flush=True)
            w = slide.warp_xy(chunk, non_rigid=False, crop=True)
        warped[i:i + CH] = w
        print(f"  {rep}: warped {min(i + CH, len(xy_he))}/{len(xy_he)}", flush=True)

    sup = pd.read_csv(os.path.join(rep_dir, "supervised.csv.gz"))
    lab = np.zeros(len(cells), dtype=np.int64)  # 0 = Unlabeled
    idx = sup["Barcode"].to_numpy().astype(np.int64) - 1
    ok = (idx >= 0) & (idx < len(cells))
    cl = sup["Cluster"].to_numpy()[ok]
    lab[idx[ok]] = np.array([type_id.get(c, 0) for c in cl], dtype=np.int64)

    r_nuc = np.sqrt(cells["nucleus_area"].to_numpy() / np.pi) / HE_UM_PER_PX
    r_cell = np.sqrt(cells["cell_area"].to_numpy() / np.pi) / HE_UM_PER_PX
    r_nuc = np.nan_to_num(r_nuc, nan=2.0)
    r_cell = np.nan_to_num(r_cell, nan=4.0)
    r_cell = np.maximum(r_cell, r_nuc * 1.15)  # cytoplasm must enclose nucleus

    n = len(cells)
    arr = np.empty((n, 6), dtype=np.float32)
    arr[:, 0:2] = warped
    arr[:, 2] = z
    arr[:, 3] = r_nuc
    arr[:, 4] = r_cell
    arr[:, 5] = lab
    print(f"{rep}: {n} cells, labels ok {ok.sum()}, "
          f"x [{warped[:,0].min():.0f},{warped[:,0].max():.0f}] "
          f"y [{warped[:,1].min():.0f},{warped[:,1].max():.0f}]", flush=True)
    return arr

a1 = load_rep("rep1", "01_rep1", 0.0)
a2 = load_rep("rep2", "02_rep2", Z_STEP_PX)
allc = np.concatenate([a1, a2], axis=0)

bin_path = os.path.join(OUT, "cells3d.bin")
allc.tofile(bin_path)

import tifffile
def slide_thumb(name):
    with tifffile.TiffFile(os.path.join(SLIDES_DIR, name)) as tf:
        s = tf.series[0]
        lvl = s.levels[-1]
        t = lvl.asarray()
        sc = lvl.shape[1] / s.shape[1]
    if t.ndim == 3 and t.shape[0] in (3, 4):
        t = np.moveaxis(t, 0, -1)
    return t[..., :3], sc, (s.shape[1], s.shape[0])

th1, sc1, dim1 = slide_thumb("01_rep1.ome.tiff")
th2, sc2, dim2 = slide_thumb("02_rep2.ome.tiff")
print(f"warped slide dims: rep1 {dim1}, rep2 {dim2}; thumb scale {sc1:.5f}/{sc2:.5f}")

counts = {t: int((allc[:, 5] == type_id[t]).sum()) for t in TYPES}
meta = {
    "n_cells": int(len(allc)),
    "n_rep1": int(len(a1)), "n_rep2": int(len(a2)),
    "types": TYPES, "colors": COLORS, "counts": counts,
    "z_step_px": Z_STEP_PX, "he_um_per_px": HE_UM_PER_PX,
    "slide_w": int(dim1[0]), "slide_h": int(dim1[1]),
    "format": "float32 Nx6: x,y,z,r_nucleus,r_cell,type_id",
    "source": "10x Xenium breast cancer rep1/rep2, supervised cell types, VALIS-aligned",
}
with open(os.path.join(OUT, "cells3d.json"), "w") as f:
    json.dump(meta, f, indent=1)

# QC overlay
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axes = plt.subplots(1, 2, figsize=(20, 10), dpi=110)
for ax, th, sc, arr, name in [
    (axes[0], th1, sc1, a1, "rep1 (z=0)"),
    (axes[1], th2, sc2, a2, "rep2 (z=5um)"),
]:
    ax.imshow(th)
    for t in TYPES:
        tid = type_id[t]
        m = arr[:, 5] == tid
        if m.sum():
            ax.scatter(arr[m, 0] * sc, arr[m, 1] * sc, s=0.2, alpha=0.45,
                       color=COLORS[t], rasterized=True)
    ax.set_title(f"{name}: {len(arr)} cells on VALIS-warped slide")
    ax.axis("off")
fig.savefig(os.path.join(OUT, "qc_cells3d_overlay.png"), bbox_inches="tight")
print(json.dumps({k: v for k, v in counts.items() if v}, indent=1))
print("CELLS3D_DONE", flush=True)
