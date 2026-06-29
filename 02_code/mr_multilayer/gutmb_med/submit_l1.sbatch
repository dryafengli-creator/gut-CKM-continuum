#!/usr/bin/env bash
#SBATCH -J l1mr
#SBATCH -o /share/home/fsby1lyf/gutmb_med/logs/l1mr_%j.log
#SBATCH -c 4
WD=/share/home/fsby1lyf/gutmb_med
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
~/software/miniconda3/envs/mr/bin/python $WD/scripts/l1_mr.py
