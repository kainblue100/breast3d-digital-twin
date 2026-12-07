#!/usr/bin/env python
"""Export web assets for the breast3d viewer:
  he_rep1.jpg / he_rep2.jpg  ~2048px JPEG of the VALIS-warped slides
  cells3d.bin.gz             gzipped cell volume
  cells3d.json               meta (copied)
Output: /mnt/storage/bzhang/breast3d/docs/data/
"""
import json, os, shutil
import numpy as np
import tifffile
from PIL import Image

BASE = "/mnt/storage/bzhang/breast3d"
OUT = os.path.join(BASE, "docs", "data")
os.makedirs(OUT, exist_ok=True)
TARGET_W = 2048

for name, out in [("01_rep1.ome.tiff", "he_rep1.jpg"),
                  ("02_rep2.ome.tiff", "he_rep2.jpg")]:
    p = os.path.join(BASE, "valis_out", "slides", name)
    with tifffile.TiffFile(p) as tf:
        s = tf.series[0]
        best, bd = None, 1e18
        for lvl in s.levels:
            d = abs(lvl.shape[1] - TARGET_W)
            if d < bd:
                bd, best = d, lvl
        img = best.asarray()
    if img.ndim == 3 and img.shape[0] in (3, 4):
        img = np.moveaxis(img, 0, -1)
    img = img[..., :3].astype(np.uint8)
    Image.fromarray(img).save(os.path.join(OUT, out), quality=88)
    print(out, img.shape, "scale", best.shape[1] / s.shape[1])

import gzip
with open(os.path.join(BASE, "results", "cells3d.bin"), "rb") as f, \
     gzip.open(os.path.join(OUT, "cells3d.bin.gz"), "wb", compresslevel=6) as g:
    shutil.copyfileobj(f, g)
shutil.copy(os.path.join(BASE, "results", "cells3d.json"),
            os.path.join(OUT, "cells3d.json"))
for f in sorted(os.listdir(OUT)):
    print(f, os.path.getsize(os.path.join(OUT, f)))
print("EXPORT_DONE")
