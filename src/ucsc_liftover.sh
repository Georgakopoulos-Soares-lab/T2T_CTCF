#!/bin/bash
set -euo pipefail

ucsc_liftover() {
  local input_bed="$1"
  local chain="$2"
  local output_bed="$3"
  local unmapped_bed="$4"

  liftOver -minMatch=1.0 "$input_bed" "$chain" "$output_bed" "$unmapped_bed"
}

outdir="../res/misc/liftover_analysis"
chm13_to_hg38_chain="../data/chm13/chm13v2-grch38.chain"
hg38_to_chm13_chain="../data/hg38/grch38-chm13v2.chain"

for file in chm13_MA0139.2.bed chm13_MA1929.2.bed chm13_MA1930.2.bed; do
  ucsc_liftover \
    "${outdir}/${file}" \
    "$chm13_to_hg38_chain" \
    "${outdir}/${file%.bed}.liftover.hg38.bed" \
    "${outdir}/${file%.bed}.liftover.unmapped.hg38.bed"
done

for file in hg38_MA0139.2.bed hg38_MA1929.2.bed hg38_MA1930.2.bed; do
  ucsc_liftover \
    "${outdir}/${file}" \
    "$hg38_to_chm13_chain" \
    "${outdir}/${file%.bed}.liftover.chm13.bed" \
    "${outdir}/${file%.bed}.liftover.unmapped.chm13.bed"
done