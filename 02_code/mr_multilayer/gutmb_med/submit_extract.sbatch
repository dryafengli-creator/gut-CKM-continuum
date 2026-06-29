#!/usr/bin/env bash
#SBATCH -J mextract
#SBATCH -o /share/home/fsby1lyf/gutmb_med/logs/extract_%A_%a.log
#SBATCH -c 2
#SBATCH --array=1-304%40
WD=/share/home/fsby1lyf/gutmb_med
mkdir -p $WD/logs
ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $WD/acc_list.txt)
[ -z "$ACC" ] && exit 0
~/software/miniconda3/envs/mr/bin/python $WD/scripts/extract_one_metab.py "$ACC"
