#!/usr/bin/env python3
"""L1 step-0: build genetic instruments for each MiBioGen taxon from MBG.allHits.p1e4.txt.
Selection: P.weightedSumZ < 1e-5 (suggestive, MiBioGen field standard), F>10,
distance-pruned >500kb (LD-ref-free clumping proxy)."""
import pandas as pd, os

WD  = "/share/home/fsby1lyf/gutmb_med"
EXP = f"{WD}/MBG.allHits.p1e4.txt"
OUT = f"{WD}/out"
os.makedirs(OUT, exist_ok=True)

P_THRESH = 1e-5
F_MIN    = 10
PRUNE_KB = 500_000

df = pd.read_csv(EXP, sep="\t")
df.columns = [c.strip().strip('"') for c in df.columns]
for c in ["bac", "rsID", "ref.allele", "eff.allele"]:
    df[c] = df[c].astype(str).str.strip().str.strip('"')
df["eff.allele"] = df["eff.allele"].str.upper()
df["ref.allele"] = df["ref.allele"].str.upper()
for c in ["P.weightedSumZ", "beta", "SE", "chr", "bp"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")
df = df.dropna(subset=["beta", "SE", "P.weightedSumZ", "chr", "bp"])
df["F"] = (df["beta"] / df["SE"]) ** 2
print(f"total rows {len(df)}, taxa {df['bac'].nunique()}")

records = []
for taxon, g in df.groupby("bac"):
    g = g[(g["P.weightedSumZ"] < P_THRESH) & (g["F"] > F_MIN)].copy()
    if g.empty:
        continue
    g = g.sort_values("P.weightedSumZ")
    kept, occ = [], {}
    for _, r in g.iterrows():
        c, bp = int(r["chr"]), r["bp"]
        if all(abs(bp - x) > PRUNE_KB for x in occ.get(c, [])):
            kept.append(r); occ.setdefault(c, []).append(bp)
    for r in kept:
        records.append({"taxon": taxon, "rsID": r["rsID"], "chr": int(r["chr"]),
                        "bp": int(r["bp"]), "eff": r["eff.allele"], "ref": r["ref.allele"],
                        "beta_exp": r["beta"], "se_exp": r["SE"],
                        "p_exp": r["P.weightedSumZ"], "F": r["F"]})

inst = pd.DataFrame(records)
inst["rsID"] = inst["rsID"].astype(str)
inst = inst[inst["rsID"].str.startswith("rs")]
inst.to_csv(f"{OUT}/instruments.csv", index=False)
nivc = inst.groupby("taxon").size()
print(f"taxa with >=1 IV: {inst['taxon'].nunique()}; total IVs {len(inst)}; "
      f"unique rsIDs {inst['rsID'].nunique()}")
print(f"taxa with >=3 IVs: {(nivc>=3).sum()}; >=2: {(nivc>=2).sum()}")
with open(f"{OUT}/instrument_rsids.txt", "w") as f:
    f.write("\n".join(sorted(inst["rsID"].unique())))
print("saved instruments.csv + instrument_rsids.txt")
