#!/bin/bash
#SBATCH -p x86_64_8cpu
#SBATCH -J mpa_index
#SBATCH -c 32
#SBATCH -t 24:00:00
#SBATCH -o /share/home/fsby1lyf/gutmb/logs/mpa_index_%j.out
# One-time: build MetaPhlAn bowtie2 large-index from already-downloaded markers,
# fully offline (compute node has the .fna.bz2 locally + huge RAM, no internet).
# Mimics metaphlan database_controller.prepare_indexes(): decompress *_*.fna.bz2,
# join into <index>.fna, then bowtie2-build --large-index.
set -uo pipefail
source $HOME/software/miniconda3/etc/profile.d/conda.sh; conda activate mtg
DB=$HOME/software/bio/db/metaphlan
IDX=mpa_vJan25_CHOCOPhlAnSGB_202503
T=${SLURM_CPUS_PER_TASK:-32}
cd "$DB"
echo "[$(date +%F_%T)] host=$(hostname) building metaphlan index (offline manual)"

# 1) decompress markers (keep .bz2 originals)
for f in ${IDX}_SGB ${IDX}_VSG; do
  if [ -f "${f}.fna.bz2" ] && [ ! -f "${f}.fna" ]; then
    echo "[$(date +%F_%T)] decompress ${f}.fna.bz2"; bunzip2 -k "${f}.fna.bz2"
  fi
done

# 2) join all <index>_*.fna into <index>.fna (matches prepare_indexes glob)
if [ ! -f "${IDX}.fna" ]; then
  echo "[$(date +%F_%T)] joining FASTA databases"; cat ${IDX}_*.fna > "${IDX}.fna"
fi
echo "[$(date +%F_%T)] fna size = $(du -h ${IDX}.fna | cut -f1)"

# 3) build bowtie2 large index
echo "[$(date +%F_%T)] bowtie2-build start (threads=$T)"
bowtie2-build --large-index --threads "$T" "${IDX}.fna" "${IDX}"
NB=$(ls ${IDX}*.bt2l 2>/dev/null | wc -l)
echo "[$(date +%F_%T)] built bt2l files = $NB"
if [ "$NB" -ge 6 ]; then
  echo "OK $(date +%F_%T) bt2l=$NB" > $HOME/gutmb/logs/mpa_index.done
  echo "INDEX_OK"
else
  echo "INDEX_FAIL bt2l=$NB"; exit 1
fi
