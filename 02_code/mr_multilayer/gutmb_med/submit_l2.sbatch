#!/usr/bin/env bash
#SBATCH -J l2mr
#SBATCH -o /share/home/fsby1lyf/gutmb_med/logs/l2mr_%j.log
#SBATCH -c 4
WD=/share/home/fsby1lyf/gutmb_med
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
~/software/miniconda3/envs/mr/bin/python $WD/scripts/l2_mr.py
