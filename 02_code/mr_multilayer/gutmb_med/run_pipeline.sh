#!/usr/bin/env bash
# Submit the full L1->L2->L4 + L3 + integration pipeline with SLURM dependencies.
# Assumes acc_list.txt has been rebuilt to the set of successfully-downloaded metabolites.
set -e
WD=/share/home/fsby1lyf/gutmb_med
cd $WD
mkdir -p $WD/logs
N=$(wc -l < acc_list.txt)
echo "metabolites to process: $N"

EX=$(sbatch --parsable --array=1-${N}%50 scripts/submit_extract.sbatch)
echo "extract array: $EX"
# afterany (not afterok): one bad metabolite extract must not kill the whole
# pipeline; downstream steps glob whatever extract outputs exist.
L1=$(sbatch --parsable --dependency=afterany:$EX scripts/submit_l1.sbatch)
L2=$(sbatch --parsable --dependency=afterany:$EX scripts/submit_l2.sbatch)
L4=$(sbatch --parsable --dependency=afterany:$EX --array=1-${N}%50 scripts/submit_l4.sbatch)
L3=$(sbatch --parsable scripts/submit_l3.sbatch)
echo "L1=$L1 L2=$L2 L4=$L4 L3=$L3"
INT=$(sbatch --parsable --dependency=afterany:$L1:$L2:$L4:$L3 scripts/submit_integrate.sbatch)
echo "integrate: $INT"
echo "$EX $L1 $L2 $L4 $L3 $INT" > $WD/pipeline_jids.txt
