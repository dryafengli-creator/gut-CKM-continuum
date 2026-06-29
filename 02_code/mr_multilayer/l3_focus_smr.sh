#!/bin/bash
# L3-focused (OURS, independent): gene->outcome SMR restricted to L4-implicated genes.
# Uses public xQTL (GTEx/nephQTL2) x public outcome GWAS (.ma). NOT qjb's unpublished results.
set -u
ROOT=~/gutmb_med
X=~/QJun/paper2_v2/inputs/xqtl
MA=~/QJun/data/00_shared/gwas_ma
LD=~/QJun/data/00_shared/ld_reference/1000G_EUR_Phase3_plink/1000G.EUR.QC
SMR=~/QJun/paper2_v2/tools/smr-1.3.1/smr
OUT=$ROOT/l3focus/out
PL=$ROOT/l3focus/probelists
mkdir -p $OUT $ROOT/l3focus/logs

# panel_label : besd_path
declare -A PANEL=(
 [gtex_kidney_cortex]="$X/eqtl_gtex_kidney/Kidney_Cortex.lite"
 [gtex_heart_aa]="$X/eqtl_gtex_kidney/Heart_Atrial_Appendage.lite"
 [gtex_heart_lv]="$X/eqtl_gtex_kidney/Heart_Left_Ventricle.lite"
 [gtex_artery_aorta]="$X/eqtl_gtex_kidney/Artery_Aorta.lite"
 [gtex_artery_coronary]="$X/eqtl_gtex_kidney/Artery_Coronary.lite"
 [gtex_artery_tibial]="$X/eqtl_gtex_kidney/Artery_Tibial.lite"
 [nephqtl2_glom]="$X/eqtl_nephqtl2/nephqtl2_glom"
 [nephqtl2_tube]="$X/eqtl_nephqtl2/nephqtl2_tube"
)
# outcome_label : ma_file  (renal primary first, cvd secondary)
declare -A OUTC=(
 [eGFR]="$MA/eGFR_EA_Stanzick2021.ma"
 [CKD]="$MA/CKD_EA_Wuttke2019.ma"
 [BUN]="$MA/BUN_EA_Wuttke2019.ma"
 [UACR]="$MA/UACR_EA_Teumer2019.ma"
 [DKD]="$MA/finngen_R12_DM_NEPHROPATHY.ma"
 [CKDfin]="$MA/finngen_R12_N14_CHRONKIDNEYDIS.ma"
 [CHD]="$MA/finngen_R12_I9_CHD.ma"
 [CORATHER]="$MA/finngen_R12_I9_CORATHER.ma"
 [HF]="$MA/finngen_R12_I9_HEARTFAIL.ma"
 [Stroke]="$MA/Stroke_GIGASTROKE2022.ma"
 [AF]="$MA/AF_Nielsen2018.ma"
)

# Build job list: panel x outcome x chr(with focus probes)
JOBS=$ROOT/l3focus/jobs.txt
> $JOBS
for pl in "${!PANEL[@]}"; do
  for oc in "${!OUTC[@]}"; do
    for pf in $PL/chr*.probes; do
      chr=$(basename $pf .probes | sed 's/chr//')
      echo "$pl|$oc|$chr|$pf" >> $JOBS
    done
  done
done
echo "total jobs: $(wc -l < $JOBS)"

run_one(){
  IFS='|' read pl oc chr pf <<< "$1"
  local besd="${PANEL[$pl]}"
  local ma="${OUTC[$oc]}"
  local tag="${pl}__${oc}__chr${chr}"
  [ -f "$OUT/${tag}.smr" ] && return 0
  $SMR --bfile ${LD}.${chr} \
       --beqtl-summary "$besd" \
       --gwas-summary "$ma" \
       --extract-probe "$pf" \
       --maf 0.01 --diff-freq-prop 0.3 --peqtl-smr 5e-8 \
       --thread-num 2 \
       --out "$OUT/$tag" > "$ROOT/l3focus/logs/${tag}.log" 2>&1
}
export -f run_one
export PANEL OUTC OUT ROOT SMR LD
# need associative arrays in subshell -> use declare -p export workaround
export PANEL_STR="$(declare -p PANEL)"
export OUTC_STR="$(declare -p OUTC)"

# parallel can't see assoc arrays; rewrite run_one to rebuild them
run_one2(){
  eval "$PANEL_STR"; eval "$OUTC_STR"
  IFS='|' read pl oc chr pf <<< "$1"
  local besd="${PANEL[$pl]}"; local ma="${OUTC[$oc]}"
  local tag="${pl}__${oc}__chr${chr}"
  [ -f "$OUT/${tag}.smr" ] && return 0
  $SMR --bfile ${LD}.${chr} --beqtl-summary "$besd" --gwas-summary "$ma" \
       --extract-probe "$pf" --maf 0.01 --diff-freq-prop 0.3 --peqtl-smr 5e-8 \
       --thread-num 2 --out "$OUT/$tag" > "$ROOT/l3focus/logs/${tag}.log" 2>&1
}
export -f run_one2
export PANEL_STR OUTC_STR OUT ROOT SMR LD

cat $JOBS | parallel -j9 run_one2 {}
echo "DONE $(date)" > $ROOT/l3focus/l3_done.flag
echo "produced $(ls $OUT/*.smr 2>/dev/null | wc -l) .smr files"
