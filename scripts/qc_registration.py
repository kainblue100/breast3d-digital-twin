#!/usr/bin/env python
"""QC: register Xenium cell centroids onto the post-Xenium H&E image.

Pipeline gate #1 for breast3d: verify that the 10x-provided homography
(Xenium morphology pixels -> H&E pixels) lands cell centroids on tissue.

Outputs (into results/):
  qc_<rep>_overlay.png  H&E thumbnail with cell centroids colored by cluster
  qc_<rep>_stats.json   counts + in-bounds ratio + cluster histogram
"""
import argparse, gzip, json, os
import numpy as np
import pandas as pd
import tifffile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

XENIUM_UM_PER_PX = 0.2125  # 10x Xenium morphology_focus pixel size

ap = argparse.ArgumentParser()
ap.add_argument("--rep", default="rep1")
ap.add_argument("--data", default="/mnt/storage/bzhang/breast3d/data/xenium")
ap.add_argument("--out", default="/mnt/storage/bzhang/breast3d/results")
args = ap.parse_args()

rep_dir = os.path.join(args.data, args.rep)
outs = os.path.join(rep_dir, "outs", "outs")

# 1. homography: the 10x bundle maps H&E px -> Xenium px, so invert it
with gzip.open(os.path.join(rep_dir, "he_homography.csv.gz"), "rt") as f:
    H = np.linalg.inv(np.loadtxt(f, delimiter=",").reshape(3, 3))
print("homography (xenium->H&E):\n", H)

# 2. cell centroids (microns) -> morphology px -> H&E px
cells = pd.read_parquet(os.path.join(outs, "cells.parquet"))
xcol = "x_centroid" if "x_centroid" in cells.columns else "x_centroid_um"
ycol = "y_centroid" if "y_centroid" in cells.columns else "y_centroid_um"
xy_um = cells[[xcol, ycol]].to_numpy()
xy_px = xy_um / XENIUM_UM_PER_PX
hom = np.concatenate([xy_px, np.ones((len(xy_px), 1))], axis=1) @ H.T
xy_he = hom[:, :2] / hom[:, 2:3]

# 3. cluster labels (Barcode is 1-based row index into cells.csv order)
sup = pd.read_csv(os.path.join(rep_dir, "supervised.csv.gz"))
lab = np.array(["Unlabeled"] * len(cells), dtype=object)
idx = sup["Barcode"].to_numpy().astype(np.int64) - 1
ok = (idx >= 0) & (idx < len(cells))
lab[idx[ok]] = sup["Cluster"].to_numpy()[ok]
print(f"labels mapped: {ok.sum()}/{len(sup)}")

# 4. H&E thumbnail (last pyramid level)
he_path = os.path.join(rep_dir, "he.ome.tif")
with tifffile.TiffFile(he_path) as tf:
    s = tf.series[0]
    lvl = s.levels[-1]
    thumb = lvl.asarray()
    scale = lvl.shape[1] / s.shape[1]  # thumb px per full-res px
if thumb.ndim == 3 and thumb.shape[0] in (3, 4):
    thumb = np.moveaxis(thumb, 0, -1)
thumb = thumb[..., :3]
xy_th = xy_he * scale
print(f"H&E full {s.shape[1]}x{s.shape[0]}, thumb {thumb.shape[1]}x{thumb.shape[0]}, scale {scale:.6f}")

# 5. stats
h, w = thumb.shape[:2]
inside = (xy_th[:, 0] >= 0) & (xy_th[:, 0] < w) & (xy_th[:, 1] >= 0) & (xy_th[:, 1] < h)
clusters, counts = np.unique(lab, return_counts=True)
stats = {
    "rep": args.rep,
    "n_cells": int(len(cells)),
    "labels_mapped": int(ok.sum()),
    "in_bounds_ratio": float(inside.mean()),
    "cluster_counts": {c: int(n) for c, n in zip(clusters, counts)},
}
print(json.dumps(stats, indent=1))

# 6. overlay figure
fig, ax = plt.subplots(figsize=(12, 12), dpi=150)
ax.imshow(thumb)
palette = plt.cm.tab20(np.linspace(0, 1, max(1, len(clusters))))
for i, c in enumerate(clusters):
    m = (lab == c) & inside
    if m.sum():
        ax.scatter(xy_th[m, 0], xy_th[m, 1], s=0.3, alpha=0.5,
                   color=palette[i], label=f"{c} ({m.sum()})", rasterized=True)
ax.legend(markerscale=12, fontsize=7, loc="upper right", framealpha=0.8)
ax.set_title(f"{args.rep}: Xenium cells on post-Xenium H&E "
             f"({inside.mean()*100:.1f}% in bounds)")
ax.axis("off")
os.makedirs(args.out, exist_ok=True)
fig.savefig(os.path.join(args.out, f"qc_{args.rep}_overlay.png"), bbox_inches="tight")
with open(os.path.join(args.out, f"qc_{args.rep}_stats.json"), "w") as f:
    json.dump(stats, f, indent=1)
print("QC_DONE")
