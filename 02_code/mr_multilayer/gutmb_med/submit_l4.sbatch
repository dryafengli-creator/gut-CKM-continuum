#!/usr/bin/env bash
#SBATCH -J l4smr
#SBATCH -o /share/home/fsby1lyf/gutmb_med/logs/l4_%A_%a.log
#SBATCH -c 2
#SBATCH --array=1-304%50
# L4: metabolite -> tissue gene SMR. One array task per metabolite; loops panels.
WD=/share/home/fsby1lyf/gutmb_med
SMR=$WD/tools/smr
LD=$WD/ld/1000G.EUR.allchr
ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $WD/acc_list.txt)
[ -z "$ACC" ] && exit 0
MA=$WD/ma/$ACC.ma
[ -s "$MA" ] || { echo "no ma for $ACC"; exit 0; }
OD=$WD/l4_smr/$ACC; mkdir -p $OD
while IFS=$'\t' read -r pname pprefix; do
  out=$OD/$pname
  [ -s "$out.smr" ] && continue
  $SMR --beqtl-summary "$pprefix" --gwas-summary "$MA" --bfile "$LD" \
       --diff-freq-prop 0.2 --thread-num 2 --out "$out" >/dev/null 2>&1 || echo "FAIL $ACC $pname"
done < $WD/panels_l4.txt
echo "done $ACC"
