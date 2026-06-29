#!/usr/bin/env python3
"""L1: microbe -> metabolite two-sample MR.
For each metabolite, merge its a_<acc>.csv (microbe-IV SNP associations with the
metabolite as outcome) against instruments.csv (microbe IVs), harmonise to the
exposure effect allele, and run MR per taxon. Output mr_l1_microbe_metab.csv.
"""
import os, glob, pandas as pd, numpy as np
sys_path = os.path.dirname(os.path.abspath(__file__))
import sys; sys.path.insert(0, sys_path)
from mr_lib import run_mr

WD = "/share/home/fsby1lyf/gutmb_med"; OUT = f"{WD}/out"
inst = pd.read_csv(f"{OUT}/instruments.csv")
inst["rsID"] = inst["rsID"].astype(str)

rows = []
for af in sorted(glob.glob(f"{OUT}/a_GCST*.csv")):
    acc = os.path.basename(af)[2:-4]
    a = pd.read_csv(af)
    if a.empty:
        continue
    a["rsID"] = a["rsID"].astype(str)
    m = inst.merge(a, on="rsID", how="inner")
    if m.empty:
        continue
    # harmonise outcome beta to exposure effect allele
    def align(r):
        ea_o, oa_o = str(r["ea_out"]).upper(), str(r["oa_out"]).upper()
        eff, ref = str(r["eff"]).upper(), str(r["ref"]).upper()
        if ea_o == eff and oa_o == ref:
            return r["beta_out"]
        if ea_o == ref and oa_o == eff:
            return -r["beta_out"]
        return np.nan
    m["by"] = m.apply(align, axis=1)
    m = m.dropna(subset=["by"])
    for taxon, g in m.groupby("taxon"):
        res = run_mr(g["beta_exp"].values, g["se_exp"].values,
                     g["by"].values, g["se_out"].values)
        if res.get("n_snp", 0) == 0:
            continue
        res.update(taxon=taxon, metab=acc)
        rows.append(res)

df = pd.DataFrame(rows)
if not df.empty:
    df = df.sort_values("p_ivw")
df.to_csv(f"{OUT}/mr_l1_microbe_metab.csv", index=False)
print(f"L1 done: {len(df)} taxon-metabolite pairs; "
      f"taxa {df['taxon'].nunique() if not df.empty else 0}, "
      f"metabs {df['metab'].nunique() if not df.empty else 0}")
