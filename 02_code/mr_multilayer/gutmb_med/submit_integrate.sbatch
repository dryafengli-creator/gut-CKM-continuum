#!/usr/bin/env bash
#SBATCH -J integrate
#SBATCH -o /share/home/fsby1lyf/gutmb_med/logs/integrate_%j.log
#SBATCH -c 2
WD=/share/home/fsby1lyf/gutmb_med
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
~/software/miniconda3/envs/mr/bin/python $WD/scripts/integrate.py
