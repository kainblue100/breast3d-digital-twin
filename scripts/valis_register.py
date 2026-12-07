#!/usr/bin/env python
"""VALIS serial-section registration of breast cancer H&E slides (Phase 1).

Slides (serial sections of the same FFPE block, 10x human breast cancer):
  01_rep1.ome.tif   Xenium Replicate 1  (24241 x 30786)
  02_rep2.ome.tif   Xenium Replicate 2  (19877 x 30786)
  03_blockA.tif     Visium Block A      (24240 x 24240)

Reference = rep1 (the Xenium anchor with cell segmentation + transcripts).
Rigid + non-rigid registration, then warp all slides (overlap crop) into
pyramidal OME-TIFFs ready for 3D stacking.
"""
import os, sys, time, json
from valis import registration

SRC = "/mnt/storage/bzhang/breast3d/valis_in"
DST = "/mnt/storage/bzhang/breast3d/valis_out"
os.makedirs(DST, exist_ok=True)
t0 = time.time()

registrar = registration.Valis(
    SRC, DST,
    imgs_ordered=True,
    reference_img_f="01_rep1.ome.tif",
    align_to_reference=True,
    max_processed_image_dim_px=2048,
    max_non_rigid_registration_dim_px=3000,
)
print(f"registrar built {time.time()-t0:.0f}s", flush=True)

rigid, nonrigid, err = registrar.register()
print(f"registered {time.time()-t0:.0f}s", flush=True)
print(err.to_string(), flush=True)

registrar.warp_and_save_slides(os.path.join(DST, "slides"), crop="overlap")
print(f"warped {time.time()-t0:.0f}s", flush=True)

summary = {"elapsed_s": round(time.time() - t0, 1),
           "slides": sorted(os.listdir(os.path.join(DST, "slides")))}
with open(os.path.join(DST, "summary.json"), "w") as f:
    json.dump(summary, f, indent=1)
print("VALIS_REG_DONE", flush=True)
