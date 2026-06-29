#!/usr/bin/env bash
# Split 9 Chen-2023 metabolite harmonised GWAS into per-chromosome GCTA .ma files.
# Cuts SMR I/O ~20x: each per-chr SMR call reads only that chr's SNPs instead of
# re-reading the full 4M-row genome-wide .ma 22 times.
# Output: ~/gutmb_med/metab_ma_chr/<name>.chr<N>.ma   (N = 1..22)
set -u
SRC=~/gutmb_med/metab_gwas
OUT=~/gutmb_med/metab_ma_chr
mkdir -p "$OUT"
N=8299
for f in "$SRC"/*.h.tsv.gz; do
  name=$(basename "$f" .h.tsv.gz)
  echo "[split] $name ..."
  rm -f "$OUT/${name}.chr"*.ma
  zcat "$f" | awk -F'\t' -v N="$N" -v out="$OUT" -v name="$name" '
    { sub(/\r$/,"") }
    NR==1 {
      for(i=1;i<=NF;i++){
        if($i=="chromosome")c_chr=i; else if($i=="rsid")c_snp=i;
        else if($i=="effect_allele")c_a1=i; else if($i=="other_allele")c_a2=i;
        else if($i=="effect_allele_frequency")c_f=i; else if($i=="beta")c_b=i;
        else if($i=="standard_error")c_se=i; else if($i=="p_value")c_p=i;
      }
      hdr="SNP\tA1\tA2\tfreq\tb\tse\tp\tN"
      for(c=1;c<=22;c++){ fn=out"/"name".chr"c".ma"; print hdr > fn }
      next
    }
    $(c_chr)+0>=1 && $(c_chr)+0<=22 && $(c_snp) ~ /^rs[0-9]+$/ && $(c_a1)!="" && $(c_a2)!="" && $(c_b)+0==$(c_b) && $(c_se)+0==$(c_se) && $(c_p)!="" {
      freq=($(c_f)==""||$(c_f)=="NA")?"NA":$(c_f)
      fn=out"/"name".chr"($(c_chr)+0)".ma"
      print $(c_snp)"\t"$(c_a1)"\t"$(c_a2)"\t"freq"\t"$(c_b)"\t"$(c_se)"\t"$(c_p)"\t"N >> fn
    }'
  tot=0; for c in $(seq 1 22); do r=$(($(wc -l < "$OUT/${name}.chr${c}.ma")-1)); tot=$((tot+r)); done
  echo "   total_rows=$tot across 22 chr"
done
echo "=== per-chr .ma done ==="
du -sh "$OUT"
