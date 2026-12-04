#!/bin/bash
# Wait for ALL_DOWNLOADS_DONE -> unpack Xenium Rep1 outs -> sync repo.
B=/mnt/storage/bzhang/breast3d
cd $B

while ! grep -q ALL_DOWNLOADS_DONE $B/data/download.log 2>/dev/null; do sleep 600; done

# unpack Rep1 outs if not yet unpacked
if [ -f data/xenium/rep1/outs.zip ] && [ ! -d data/xenium/rep1/outs ]; then
  mkdir -p data/xenium/rep1/outs
  unzip -q -o data/xenium/rep1/outs.zip -d data/xenium/rep1/outs \
    >> $B/data/download.log 2>&1
  echo "REP1_OUTS_UNPACKED" >> $B/data/download.log
fi

bash scripts/sync_results.sh breast3d \
  "data: open breast-cancer serial-section + spatial datasets downloaded" \
  >> $B/data/download.log 2>&1

echo BREAST_SYNC_DONE >> $B/data/download.log
