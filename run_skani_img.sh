#!/usr/bin/env bash
# Classify bins against IMG/M genomes (Bacteria + Archaea) with skani.
set -euo pipefail

BASE=/path/to/working/directory/
SKANI=/path/to/skani/binary
TAX=$BASE/img_m_db/genomes_taxonomy.tsv
SKETCH=$BASE/img_m_db/skani_sketch_bac_arc
OUT=$BASE/bin_classification/skani_all_bins_vs_img_m
THREADS=32
NHITS=20
mkdir -p "$OUT"

echo "[$(date)] skani: $($SKANI --version)"

# 1. Reference list: Bacteria + Archaea only (no viruses, plasmids, eukaryotes)
awk -F'\t' 'NR>1 && ($4=="Bacteria" || $4=="Archaea") {print $2}' "$TAX" > "$OUT/img_ref_list.txt"
echo "[$(date)] References: $(wc -l < "$OUT/img_ref_list.txt")"

# 2. Sketch once (reusable)
if [[ ! -f $SKETCH/markers.bin ]]; then
  echo "[$(date)] Sketching references -> $SKETCH"
  $SKANI sketch -l "$OUT/img_ref_list.txt" -o "$SKETCH" -t $THREADS
fi

# 3. Search: one query per bin file, top $NHITS hits each
echo "[$(date)] Searching bins"
$SKANI search -d "$SKETCH" -n $NHITS -t $THREADS \
  -o "$OUT/skani_search_raw.tsv" "$BASE"/bins/all_bins/*.fa

# 4. Filter / summarise
echo "[$(date)] Filtering"
python3 -I "$BASE/bin_classification/filter_skani_img.py" \
  --skani "$OUT/skani_search_raw.tsv" --tax "$TAX" \
  --bins "$BASE/bins/all_bins" --out "$OUT"

echo "[$(date)] DONE"
