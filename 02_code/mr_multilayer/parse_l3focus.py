#!/usr/bin/env python3
"""Parse L3-focused gene->outcome SMR (OUR independent run on L4-implicated genes).
Merges all l3focus/out/*.smr, annotates gene symbols, applies HEIDI + tiered
significance, and flags renal(primary) vs CVD(secondary) outcomes.
"""
import glob
import os
import pandas as pd

MED = "/home/ubuntu/gutmb/med"
OUTDIR = f"{MED}/l3focus"
RENAL = {"eGFR", "CKD", "BUN", "UACR", "DKD", "CKDfin"}

gene_map = pd.read_csv(f"{MED}/l3focus/probe_gene_map.csv")
g2s = dict(zip(gene_map.probeID, gene_map.gene_sym))

rows = []
for f in glob.glob(f"{OUTDIR}/out/*.smr"):
    base = os.path.basename(f)[:-4]
    panel, outcome, chrtag = base.split("__")
    try:
        df = pd.read_csv(f, sep="\t")
    except Exception:
        continue
    if df.empty:
        continue
    df["panel"] = panel
    df["outcome"] = outcome
    df["tissue_class"] = "kidney" if ("kidney" in panel or "nephqtl2" in panel) else "cardiovascular"
    rows.append(df)

if not rows:
    raise SystemExit("no .smr rows parsed")

L3 = pd.concat(rows, ignore_index=True)
# normalize column names from SMR output
ren = {"probeID": "probeID", "Probe": "probeID", "p_SMR": "p_SMR", "p_HEIDI": "p_HEIDI"}
L3 = L3.rename(columns={k: v for k, v in ren.items() if k in L3.columns})
L3["gene_sym"] = L3["probeID"].map(g2s).fillna(L3.get("Gene"))
L3["heidi_pass"] = (L3["p_HEIDI"].isna()) | (L3["p_HEIDI"] >= 0.01)
L3["renal_or_cvd"] = L3["outcome"].apply(lambda o: "renal" if o in RENAL else "cvd")

# global BH-FDR over SMR p
m = L3["p_SMR"].notna()
L3 = L3.sort_values("p_SMR")
L3.loc[m, "fdr_SMR"] = (L3.loc[m, "p_SMR"].rank() / m.sum()) * L3.loc[m, "p_SMR"].rank().max()
import numpy as np
p = L3.loc[m, "p_SMR"].values
n = len(p)
order = np.argsort(p)
ranked = p[order]
fdr = ranked * n / (np.arange(1, n + 1))
fdr = np.minimum.accumulate(fdr[::-1])[::-1]
out_fdr = np.empty(n)
out_fdr[order] = fdr
L3.loc[m, "fdr_SMR"] = out_fdr

L3["sig_smr_heidi"] = (L3["p_SMR"] < 0.05) & L3["heidi_pass"]
L3["sig_fdr_heidi"] = (L3["fdr_SMR"] < 0.05) & L3["heidi_pass"]

keep = ["gene_sym", "probeID", "panel", "tissue_class", "outcome", "renal_or_cvd",
        "ProbeChr", "topSNP", "b_SMR", "se_SMR", "p_SMR", "fdr_SMR",
        "p_HEIDI", "heidi_pass", "p_GWAS", "p_eQTL", "sig_smr_heidi", "sig_fdr_heidi"]
keep = [c for c in keep if c in L3.columns]
L3 = L3[keep].sort_values(["sig_fdr_heidi", "p_SMR"], ascending=[False, True])
L3.to_csv(f"{OUTDIR}/L3focus_gene_outcome_all.csv", index=False)

sig = L3[L3["sig_smr_heidi"]].copy()
sig.to_csv(f"{OUTDIR}/L3focus_gene_outcome_sig.csv", index=False)

print(f"total SMR tests: {len(L3)}  genes: {L3.gene_sym.nunique()}")
print(f"sig (p<0.05 + HEIDI): {len(sig)}  | FDR<0.05+HEIDI: {int(L3.sig_fdr_heidi.sum())}")
print("\n=== sig gene->outcome (renal primary first) ===")
cols = ["gene_sym", "panel", "outcome", "renal_or_cvd", "b_SMR", "p_SMR", "fdr_SMR", "p_HEIDI"]
print(sig.sort_values(["renal_or_cvd", "p_SMR"])[ [c for c in cols if c in sig.columns] ].head(40).to_string(index=False))
