#!/usr/bin/env bash
# One L4 SMR combo: <metab> <ptag> <besd_rel>. Runs chr1-22, merges, sig table.
set -u
metab="$1"; ptag="$2"; brel="$3"
SMR=~/QJun/paper2_v2/tools/smr-1.3.1/smr
XQTL=~/QJun/paper2_v2/inputs/xqtl
LDPRE=~/QJun/data/00_shared/ld_reference/1000G_EUR_Phase3_plink/1000G.EUR.QC
MA=~/gutmb_med/metab_ma_chr
OUTROOT=~/gutmb_med/smr
LOGD=~/gutmb_med/logs
SUMMARY=~/gutmb_med/smr/L4_summary.tsv

BESD="$XQTL/$brel"
RDIR="$OUTROOT/${metab}__${ptag}"
LOG="$LOGD/smr_${metab}_${ptag}.log"
MERGED="$RDIR/${metab}_${ptag}_allchr.smr"
mkdir -p "$RDIR"
[ -f "$MERGED" ] && { echo "skip done $metab $ptag"; exit 0; }
echo "=== $metab x $ptag START $(date -u +%H:%M:%S) ===" > "$LOG"
[ -f "${BESD}.besd" ] || { echo "MISSING besd $BESD" >> "$LOG"; exit 0; }

for chr in $(seq 1 22); do
  OP="$RDIR/${metab}_${ptag}_chr${chr}"
  [ -f "${LDPRE}.${chr}.bed" ] || continue
  [ -f "$MA/${metab}.chr${chr}.ma" ] || continue
  "$SMR" --bfile "${LDPRE}.${chr}" --gwas-summary "$MA/${metab}.chr${chr}.ma" \
    --beqtl-summary "$BESD" --out "$OP" --thread-num 4 \
    --maf 0.01 --peqtl-smr 5e-8 --diff-freq-prop 0.3 >> "$LOG" 2>&1 || true
done

first=""
for chr in $(seq 1 22); do [ -f "$RDIR/${metab}_${ptag}_chr${chr}.smr" ] && { first=$chr; break; }; done
if [ -z "$first" ]; then
  echo "no output $metab $ptag" >> "$LOG"
  flock "$SUMMARY.lock" -c "echo -e '$metab\t$ptag\t0\tNA\t0\t0' >> '$SUMMARY'"
  exit 0
fi
head -1 "$RDIR/${metab}_${ptag}_chr${first}.smr" > "$MERGED"
for chr in $(seq 1 22); do [ -f "$RDIR/${metab}_${ptag}_chr${chr}.smr" ] && tail -n +2 "$RDIR/${metab}_${ptag}_chr${chr}.smr" >> "$MERGED"; done
TOTAL=$(tail -n +2 "$MERGED" | wc -l)
BONF=$(python3 -c "print(0.05/$TOTAL)" 2>/dev/null || echo NA)
SIG=$(awk -F'\t' -v t="$BONF" 'NR>1 && $19+0 < t {c++} END{print c+0}' "$MERGED")
HEIDI=$(awk -F'\t' -v t="$BONF" 'NR>1 && $19+0 < t && ($20+0>=0.01 || $20=="NA"){c++} END{print c+0}' "$MERGED")
awk -F'\t' -v t="$BONF" 'NR==1 || ($19+0 < t && ($20+0>=0.01 || $20=="NA"))' "$MERGED" > "$RDIR/${metab}_${ptag}_bonf_heidi_sig.tsv"
echo "TOTAL=$TOTAL BONF=$BONF SIG=$SIG HEIDI=$HEIDI" >> "$LOG"
flock "$SUMMARY.lock" -c "echo -e '$metab\t$ptag\t$TOTAL\t$BONF\t$SIG\t$HEIDI' >> '$SUMMARY'"
rm -f "$RDIR/${metab}_${ptag}_chr"*.smr "$RDIR/${metab}_${ptag}_chr"*.{msmr,log} 2>/dev/null
echo "=== $metab x $ptag DONE $(date -u +%H:%M:%S) ===" >> "$LOG"
