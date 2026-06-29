#!/usr/bin/env python3
"""Step 1: build genetic instruments for each MiBioGen taxon.
Selection: P.weightedSumZ < 5e-6 (suggestive), F-stat > 10, distance-pruned >500kb."""
import pandas as pd, numpy as np, json

EXP = "/home/ubuntu/work/MBG.allHits.p1e4.txt"
OUT = "/home/ubuntu/work/out"
import os; os.makedirs(OUT, exist_ok=True)

P_THRESH = 1e-5      # locus-wide threshold (MiBioGen field standard)
F_MIN = 10
PRUNE_KB = 500_000   # distance pruning window (bp) as LD-ref-free clumping proxy

df = pd.read_csv(EXP, sep="\t")
df.columns = [c.strip().strip('"') for c in df.columns]
# strip quotes from string cols
for c in ["bac","rsID","ref.allele","eff.allele"]:
    df[c] = df[c].astype(str).str.strip().str.strip('"')
df["eff.allele"] = df["eff.allele"].str.upper()
df["ref.allele"] = df["ref.allele"].str.upper()
df["P.weightedSumZ"] = pd.to_numeric(df["P.weightedSumZ"], errors="coerce")
df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
df["SE"] = pd.to_numeric(df["SE"], errors="coerce")
df["chr"] = pd.to_numeric(df["chr"], errors="coerce")
df["bp"] = pd.to_numeric(df["bp"], errors="coerce")
df = df.dropna(subset=["beta","SE","P.weightedSumZ","chr","bp"])
df["F"] = (df["beta"]/df["SE"])**2

print(f"total rows {len(df)}, taxa {df['bac'].nunique()}")

records = []
for taxon, g in df.groupby("bac"):
    g = g[(g["P.weightedSumZ"] < P_THRESH) & (g["F"] > F_MIN)].copy()
    if g.empty: 
        continue
    # distance pruning: greedily keep lowest-p SNPs >500kb apart within chr
    g = g.sort_values("P.weightedSumZ")
    kept = []
    occupied = {}  # chr -> list of bp kept
    for _, r in g.iterrows():
        c = int(r["chr"]); bp = r["bp"]
        if all(abs(bp - x) > PRUNE_KB for x in occupied.get(c, [])):
            kept.append(r); occupied.setdefault(c, []).append(bp)
    for r in kept:
        records.append({"taxon": taxon, "rsID": r["rsID"], "chr": int(r["chr"]),
                        "bp": int(r["bp"]), "eff": r["eff.allele"], "ref": r["ref.allele"],
                        "beta_exp": r["beta"], "se_exp": r["SE"], "p_exp": r["P.weightedSumZ"],
                        "F": r["F"]})

inst = pd.DataFrame(records)
inst["rsID"] = inst["rsID"].astype(str)
inst = inst[inst["rsID"].str.startswith("rs")]
inst.to_csv(f"{OUT}/instruments.csv", index=False)
nivc = inst.groupby("taxon").size()
print(f"taxa with >=1 IV: {inst['taxon'].nunique()}; total IVs {len(inst)}; "
      f"unique rsIDs {inst['rsID'].nunique()}")
print(f"taxa with >=3 IVs: {(nivc>=3).sum()}; >=2: {(nivc>=2).sum()}")
# dump unique rsID set for extraction
with open(f"{OUT}/instrument_rsids.txt","w") as f:
    f.write("\n".join(sorted(inst["rsID"].unique())))
print("saved instruments.csv + instrument_rsids.txt")
