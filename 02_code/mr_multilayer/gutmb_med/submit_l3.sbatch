#!/usr/bin/env bash
#SBATCH -J l3smr
#SBATCH -o /share/home/fsby1lyf/gutmb_med/logs/l3_%A_%a.log
#SBATCH -c 2
#SBATCH --array=1-11
# L3: tissue gene -> CKM outcome SMR (FDR anchor). One task per outcome; loops panels.
WD=/share/home/fsby1lyf/gutmb_med
MA_DIR=/share/home/fsby1lyf/data/QJun/data/00_shared/gwas_ma
SMR=$WD/tools/smr
LD=$WD/ld/1000G.EUR.allchr
# outcome name<TAB>ma file
OUTS=("T2D	finngen_R12_T2D.ma" "eGFR	eGFR_EA_Stanzick2021.ma" "BUN	BUN_EA_Wuttke2019.ma" \
"UACR	UACR_EA_Teumer2019.ma" "CKD	CKD_EA_Wuttke2019.ma" "DKD	finngen_R12_DM_NEPHROPATHY.ma" \
"CHD	finngen_R12_I9_CHD.ma" "CORATHER	finngen_R12_I9_CORATHER.ma" "HF	finngen_R12_I9_HEARTFAIL.ma" \
"Stroke	Stroke_GIGASTROKE2022.ma" "AF	AF_Nielsen2018.ma")
i=$((SLURM_ARRAY_TASK_ID-1))
entry="${OUTS[$i]}"
oc=$(echo "$entry" | cut -f1); fn=$(echo "$entry" | cut -f2)
MA=$MA_DIR/$fn
OD=$WD/l3_smr/$oc; mkdir -p $OD
while IFS=$'\t' read -r pname pprefix; do
  out=$OD/$pname
  [ -s "$out.smr" ] && continue
  $SMR --beqtl-summary "$pprefix" --gwas-summary "$MA" --bfile "$LD" \
       --diff-freq-prop 0.2 --thread-num 2 --out "$out" >/dev/null 2>&1 || echo "FAIL $oc $pname"
done < $WD/panels_l4.txt
echo "done $oc"
