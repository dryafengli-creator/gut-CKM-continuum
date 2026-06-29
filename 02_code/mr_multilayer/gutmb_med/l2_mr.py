#!/usr/bin/env python3
"""L2: metabolite -> CKM outcome two-sample MR.
Concatenate per-metabolite instruments (out/metab_inst_*.csv), stream each
outcome .ma once to pull the instrument SNPs, harmonise to the metabolite effect
allele, and run MR per (metabolite, outcome). Output mr_l2_metab_outcome.csv.
"""
import os, glob, sys, pandas as pd, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mr_lib import run_mr

WD = "/share/home/fsby1lyf/gutmb_med"; OUT = f"{WD}/out"
MA_DIR = "/share/home/fsby1lyf/data/QJun/data/00_shared/gwas_ma"

# 11 CKM endpoints (European-preferred), domain-tagged
OUTCOMES = {
 "T2D":      ("M", "finngen_R12_T2D.ma"),
 "eGFR":     ("K", "eGFR_EA_Stanzick2021.ma"),
 "BUN":      ("K", "BUN_EA_Wuttke2019.ma"),
 "UACR":     ("K", "UACR_EA_Teumer2019.ma"),
 "CKD":      ("K", "CKD_EA_Wuttke2019.ma"),
 "DKD":      ("K", "finngen_R12_DM_NEPHROPATHY.ma"),
 "CHD":      ("C", "finngen_R12_I9_CHD.ma"),
 "CORATHER": ("C", "finngen_R12_I9_CORATHER.ma"),
 "HF":       ("C", "finngen_R12_I9_HEARTFAIL.ma"),
 "Stroke":   ("C", "Stroke_GIGASTROKE2022.ma"),
 "AF":       ("C", "AF_Nielsen2018.ma"),
}

iv = pd.concat([pd.read_csv(f) for f in glob.glob(f"{OUT}/metab_inst_GCST*.csv")
                if os.path.getsize(f) > 0], ignore_index=True)
iv["rsID"] = iv["rsID"].astype(str)
union_rs = set(iv["rsID"])
print(f"metab instruments: {len(iv)} rows, {iv['metab'].nunique()} metabs, "
      f"{len(union_rs)} unique SNPs")

rows = []
for oc, (dom, fn) in OUTCOMES.items():
    path = f"{MA_DIR}/{fn}"
    if not os.path.exists(path):
        print(f"  MISSING outcome {oc} {fn}"); continue
    keep = {}
    for ch in pd.read_csv(path, sep=r"\s+", chunksize=2_000_000,
                          usecols=["SNP", "A1", "A2", "b", "se", "p"],
                          dtype={"SNP": str}):
        sub = ch[ch["SNP"].isin(union_rs)]
        for _, r in sub.iterrows():
            keep[r["SNP"]] = (str(r["A1"]).upper(), str(r["A2"]).upper(),
                              float(r["b"]), float(r["se"]), float(r["p"]))
    od = pd.DataFrame([(k, *v) for k, v in keep.items()],
                      columns=["rsID", "oA1", "oA2", "ob", "ose", "op"])
    m = iv.merge(od, on="rsID", how="inner")
    if m.empty:
        continue

    def align(r):
        eff, ref = str(r["eff"]).upper(), str(r["ref"]).upper()
        if r["oA1"] == eff and r["oA2"] == ref:
            return r["ob"]
        if r["oA1"] == ref and r["oA2"] == eff:
            return -r["ob"]
        return np.nan
    m["by"] = m.apply(align, axis=1)
    m = m.dropna(subset=["by", "ose"])
    for metab, g in m.groupby("metab"):
        res = run_mr(g["beta_exp"].values, g["se_exp"].values,
                     g["by"].values, g["ose"].values)
        if res.get("n_snp", 0) == 0:
            continue
        res.update(metab=metab, outcome=oc, domain=dom)
        rows.append(res)
    print(f"  {oc} ({dom}): metabs tested {m['metab'].nunique()}")

df = pd.DataFrame(rows)
if not df.empty:
    df = df.sort_values("p_ivw")
df.to_csv(f"{OUT}/mr_l2_metab_outcome.csv", index=False)
print(f"L2 done: {len(df)} metabolite-outcome pairs")
