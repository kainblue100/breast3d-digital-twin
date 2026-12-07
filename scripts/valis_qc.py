#!/usr/bin/env python
"""QC for VALIS registration: checkerboard overlays of warped slides vs reference."""
import numpy as np
import tifffile
from PIL import Image

D = "/mnt/storage/bzhang/breast3d/valis_out/slides"
import os
print(sorted(os.listdir(D)))

def load_small(p, target=1600):
    t = tifffile.TiffFile(p)
    s = t.series[0]
    lvl = s.levels[-1] if len(s.levels) > 1 else s
    a = lvl.asarray()
    t.close()
    if a.ndim == 3 and a.shape[0] in (3, 4):
        a = np.moveaxis(a, 0, -1)
    a = a[..., :3]
    h, w = a.shape[:2]
    a = np.asarray(Image.fromarray(a).resize((target, int(h * target / w)), Image.BILINEAR))
    return a

def checker(a, b, n=12):
    h = min(a.shape[0], b.shape[0]); w = min(a.shape[1], b.shape[1])
    a, b = a[:h, :w], b[:h, :w]
    out = a.copy()
    ys = np.arange(h) // (h // n); xs = np.arange(w) // (w // n)
    m = ((ys[:, None] + xs[None, :]) % 2).astype(bool)
    out[m] = b[m]
    return out

names = sorted(os.listdir(D))
ref = load_small(os.path.join(D, [n for n in names if "01_rep1" in n][0]))
tiles = []
for n in names:
    if "01_rep1" in n:
        continue
    b = load_small(os.path.join(D, n))
    tiles.append(np.concatenate([ref, b, checker(ref, b)], 1))
qc = np.concatenate(tiles, 0)
Image.fromarray(qc).save("/mnt/storage/bzhang/breast3d/valis_out/qc_checkerboard.png")
print("QC_SAVED", qc.shape)
