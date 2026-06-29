#!/usr/bin/env bash
# Wait for the metabolite download to finish, rebuild acc_list to the set of
# successfully-downloaded GWAS, then submit the dependency-chained pipeline.
WD=/share/home/fsby1lyf/gutmb_med
cd $WD
echo "[$(date -u)] waiting for download to finish..."
while ! grep -q 'DL DONE' dl.log 2>/dev/null; do sleep 120; done
echo "[$(date -u)] download finished. ok=$(grep -c '^ok' dl.log) fail=$(grep -c '^FAIL' dl.log)"

# rebuild acc_list to valid downloaded accessions (>1MB)
cp -n acc_list.txt acc_list_full.txt
: > acc_list.txt
while read a; do
  f=metab_gwas_eur/$a.h.tsv.gz
  [ -s "$f" ] && [ "$(stat -c%s "$f")" -gt 1000000 ] && echo "$a" >> acc_list.txt
done < acc_list_full.txt
echo "[$(date -u)] valid downloaded: $(wc -l < acc_list.txt) / $(wc -l < acc_list_full.txt)"

bash scripts/run_pipeline.sh > run_pipeline.out 2>&1
echo "[$(date -u)] pipeline submitted:"; cat run_pipeline.out
echo WAIT_LAUNCH_DONE
