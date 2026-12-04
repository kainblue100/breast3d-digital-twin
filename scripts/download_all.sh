#!/bin/bash
# Download all open breast-cancer spatial datasets (sequential, resumable).
# Budget check first: need ~26GB free on /mnt/storage.
set -u
B=/mnt/storage/bzhang/breast3d/data
LOG=$B/download.log
echo "=== download started $(date) ===" >> $LOG

dl () {  # dl <url> <dest>
  local url="$1" dest="$2"
  if [ -s "$dest.done" ]; then echo "SKIP $dest" >> $LOG; return 0; fi
  echo "GET  $url" >> $LOG
  curl -sL -C - --retry 3 --retry-delay 10 -o "$dest" "$url" && touch "$dest.done" \
    && echo "OK   $dest ($(du -h "$dest" | cut -f1))" >> $LOG \
    || echo "FAIL $dest" >> $LOG
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo

# --- Xenium Rep1 (GSM7780153) ---
mkdir -p $B/xenium/rep1
dl $GEO/samples/GSM7780nnn/GSM7780153/suppl/GSM7780153_Xenium_FFPE_Human_Breast_Cancer_Rep1_outs.zip $B/xenium/rep1/outs.zip
dl $GEO/samples/GSM7780nnn/GSM7780153/suppl/GSM7780153_Post-Xenium_HE_Rep1.ome.tif.gz $B/xenium/rep1/he.ome.tif.gz
dl $GEO/samples/GSM7780nnn/GSM7780153/suppl/GSM7780153_Post-Xenium_IF_Rep1.ome.tif.gz $B/xenium/rep1/if.ome.tif.gz
dl $GEO/samples/GSM7780nnn/GSM7780153/suppl/GSM7780153_Post-Xenium_HE_Rep1_homography.csv.gz $B/xenium/rep1/he_homography.csv.gz
dl $GEO/samples/GSM7780nnn/GSM7780153/suppl/GSM7780153_Xenium_R1_Fig1-5_supervised.csv.gz $B/xenium/rep1/supervised.csv.gz

# --- Xenium Rep2 (GSM7780154) ---
mkdir -p $B/xenium/rep2
dl $GEO/samples/GSM7780nnn/GSM7780154/suppl/GSM7780154_Xenium_FFPE_Human_Breast_Cancer_Rep2_outs.zip $B/xenium/rep2/outs.zip
dl $GEO/samples/GSM7780nnn/GSM7780154/suppl/GSM7780154_Post-Xenium_HE_Rep2.ome.tif.gz $B/xenium/rep2/he.ome.tif.gz
dl $GEO/samples/GSM7780nnn/GSM7780154/suppl/GSM7780154_Post-Xenium_HE_Rep2_homography.csv.gz $B/xenium/rep2/he_homography.csv.gz
dl $GEO/samples/GSM7780nnn/GSM7780154/suppl/GSM7780154_Xenium_R2_Fig1-5_supervised.csv.gz $B/xenium/rep2/supervised.csv.gz

# --- Visium CytAssist + scRNA (same block, GSE243275) ---
mkdir -p $B/visium_cytassist
dl $GEO/series/GSE243nnn/GSE243275/suppl/GSE243275_RAW.tar $B/visium_cytassist/GSE243275_RAW.tar
dl $GEO/series/GSE243nnn/GSE243275/suppl/GSE243275_Barcode_Cell_Type_Matrices.xlsx $B/visium_cytassist/Barcode_Cell_Type_Matrices.xlsx

# --- Wu 2021 atlas (Zenodo 4739739) ---
mkdir -p $B/wu2021
dl "https://zenodo.org/api/records/4739739/files/spatial.tar.gz/content" $B/wu2021/spatial.tar.gz
dl "https://zenodo.org/api/records/4739739/files/filtered_count_matrices.tar.gz/content" $B/wu2021/filtered_count_matrices.tar.gz
dl "https://zenodo.org/api/records/4739739/files/raw_count_matrices.tar.gz/content" $B/wu2021/raw_count_matrices.tar.gz
dl "https://zenodo.org/api/records/4739739/files/metadata.tar.gz/content" $B/wu2021/metadata.tar.gz

# --- Liu 2022 Visium PT+LNM x4 (GSE190811) ---
mkdir -p $B/liu2022
dl $GEO/series/GSE190nnn/GSE190811/suppl/GSE190811_RAW.tar $B/liu2022/GSE190811_RAW.tar

echo "=== ALL_DOWNLOADS_DONE $(date) ===" >> $LOG
df -h /mnt/storage | tail -1 >> $LOG
