#!/bin/bash
#SBATCH --job-name=l0dada2
#SBATCH --output=/share/home/fsby1lyf/gutmb/logs/dada2_%A_%a.log
#SBATCH --error=/share/home/fsby1lyf/gutmb/logs/dada2_%A_%a.log
#SBATCH --cpus-per-task=8
#SBATCH --time=14:00:00
#SBATCH --array=0-4

ACCS=(PRJNA1367528 PRJNA1302436 PRJNA984626 PRJNA734855 PRJNA1106213)
ACC=${ACCS[$SLURM_ARRAY_TASK_ID]}
echo "[$(date)] start $ACC on $(hostname) task=$SLURM_ARRAY_TASK_ID"

source /share/home/fsby1lyf/software/miniconda3/etc/profile.d/conda.sh
conda activate l0amp
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=1

Rscript /share/home/fsby1lyf/gutmb/02_code/process_cohort_dada2.R "$ACC"
echo "[$(date)] finished $ACC rc=$?"
