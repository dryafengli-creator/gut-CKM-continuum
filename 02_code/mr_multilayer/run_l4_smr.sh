#!/usr/bin/env bash
# L4 driver: 9 metabolite GWAS x 9 xQTL panels (kidney primary, CVD secondary, plasma protein).
# Parallel over combos (-j 9, each SMR uses 4 threads => 36 cores). Isolated to ~/gutmb_med/.
set -u
OUTROOT=~/gutmb_med/smr
LOGD=~/gutmb_med/logs
mkdir -p "$OUTROOT" "$LOGD"
SUMMARY="$OUTROOT/L4_summary.tsv"
[ -f "$SUMMARY" ] || echo -e "metabolite\tpanel\ttotal_probes\tbonf\tbonf_sig\tbonf_heidi_sig" > "$SUMMARY"

PANELS=(
  "nephqtl2_glom:eqtl_nephqtl2/nephqtl2_glom"
  "nephqtl2_tube:eqtl_nephqtl2/nephqtl2_tube"
  "gtex_kidney_cortex:eqtl_gtex_kidney/Kidney_Cortex.lite"
  "gtex_heart_lv:eqtl_gtex_kidney/Heart_Left_Ventricle.lite"
  "gtex_heart_aa:eqtl_gtex_kidney/Heart_Atrial_Appendage.lite"
  "gtex_artery_aorta:eqtl_gtex_kidney/Artery_Aorta.lite"
  "gtex_artery_coronary:eqtl_gtex_kidney/Artery_Coronary.lite"
  "gtex_artery_tibial:eqtl_gtex_kidney/Artery_Tibial.lite"
  "pqtl_decode:pqtl_decode/decode_pqtl"
)

JOBS=~/gutmb_med/l4_jobs.txt
: > "$JOBS"
for ma in ~/gutmb_med/metab_ma/*.ma; do
  metab=$(basename "$ma" .ma)
  for p in "${PANELS[@]}"; do
    echo -e "${metab}\t${p%%:*}\t${p##*:}" >> "$JOBS"
  done
done
echo "combos=$(wc -l < "$JOBS")"
parallel --colsep '\t' -j 9 bash ~/gutmb_med/l4_one.sh {1} {2} {3} :::: "$JOBS"
echo "=== L4 ALL DONE $(date -u) ==="
sort "$SUMMARY" | column -t
