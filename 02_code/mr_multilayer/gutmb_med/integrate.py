#!/usr/bin/env python3
"""Integration + triangulation across layers (run after L1/L2/L3/L4).
Gathers SMR outputs, applies multiple-testing tiering (A/B/C), builds
microbe -> metabolite -> gene -> outcome chains, and scores triangulation.
Outputs to out/: l3_smr_all.csv, l4_smr_all.csv, chains.csv, tier_summary.csv.
"""
import os, glob, sys, pandas as pd, numpy as np
from scipy import stats

WD = "/share/home/fsby1lyf/gutmb_med"; OUT = f"{WD}/out"
cand = pd.read_csv(f"{WD}/metab_candidates.csv").set_index("accession")["trait"].to_dict()


def bh_fdr(p):
    p = np.asarray(p, float); n = len(p)
    order = np.argsort(p); ranked = p[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1)
    return out


def gather_smr(root, key_name):
    rows = []
    for d in sorted(glob.glob(f"{root}/*")):
        if not os.path.isdir(d):
            continue
        key = os.path.basename(d)
        for sf in glob.glob(f"{d}/*.smr"):
            panel = os.path.basename(sf)[:-4]
            try:
                t = pd.read_csv(sf, sep=r"\s+")
            except Exception:
                continue
            if t.empty:
                continue
            t[key_name] = key; t["panel"] = panel
            rows.append(t)
    if not rows:
        return pd.DataFrame()
    return pd.concat(rows, ignore_index=True)


# ---- L3: gene -> outcome (FDR anchor) ----
l3 = gather_smr(f"{WD}/l3_smr", "outcome")
if not l3.empty:
    l3 = l3.dropna(subset=["p_SMR"])
    l3["fdr_SMR"] = bh_fdr(l3["p_SMR"].values)
    l3["heidi_ok"] = (l3["p_HEIDI"] > 0.01) | l3["p_HEIDI"].isna()
    l3.to_csv(f"{OUT}/l3_smr_all.csv", index=False)
    print(f"L3: {len(l3)} gene-outcome SMR tests; FDR<0.05 & HEIDI: "
          f"{((l3['fdr_SMR']<0.05) & l3['heidi_ok']).sum()}")

# ---- L4: metabolite -> gene ----
l4 = gather_smr(f"{WD}/l4_smr", "metab")
if not l4.empty:
    l4 = l4.dropna(subset=["p_SMR"])
    l4["trait"] = l4["metab"].map(cand)
    l4["fdr_SMR"] = bh_fdr(l4["p_SMR"].values)
    l4["heidi_ok"] = (l4["p_HEIDI"] > 0.01) | l4["p_HEIDI"].isna()
    # cross-tissue replication: count tissues per (metab, gene) with p<0.01 & HEIDI
    rep = (l4[(l4["p_SMR"] < 0.01) & l4["heidi_ok"]]
           .groupby(["metab", "Gene"])["panel"].nunique().rename("n_tissue_rep"))
    l4 = l4.merge(rep, on=["metab", "Gene"], how="left")
    l4["n_tissue_rep"] = l4["n_tissue_rep"].fillna(0).astype(int)
    # tiering
    def tier(r):
        if r["fdr_SMR"] < 0.05 and r["heidi_ok"]:
            return "A" if r["p_SMR"] < 0.05 / max(len(l4), 1) else "B"
        if r["p_SMR"] < 0.01 and r["heidi_ok"] and r["n_tissue_rep"] >= 2:
            return "C"
        return ""
    l4["tier"] = l4.apply(tier, axis=1)
    l4.to_csv(f"{OUT}/l4_smr_all.csv", index=False)
    print(f"L4: {len(l4)} metab-gene SMR tests; tiers "
          f"A={sum(l4.tier=='A')} B={sum(l4.tier=='B')} C={sum(l4.tier=='C')}")

# ---- L1 / L2 tiering ----
l1 = pd.read_csv(f"{OUT}/mr_l1_microbe_metab.csv") if os.path.exists(f"{OUT}/mr_l1_microbe_metab.csv") else pd.DataFrame()
l2 = pd.read_csv(f"{OUT}/mr_l2_metab_outcome.csv") if os.path.exists(f"{OUT}/mr_l2_metab_outcome.csv") else pd.DataFrame()
for df, tag in [(l1, "l1"), (l2, "l2")]:
    if not df.empty and "p_ivw" in df:
        df["fdr_ivw"] = bh_fdr(df["p_ivw"].fillna(1).values)

# ---- chains: microbe -> metab -> gene -> outcome ----
chains = []
if not l1.empty and not l4.empty and not l3.empty:
    l4s = l4[l4["tier"] != ""][["metab", "Gene", "panel", "b_SMR", "p_SMR", "fdr_SMR", "tier", "n_tissue_rep"]]
    l3s = l3[(l3["fdr_SMR"] < 0.05) & l3["heidi_ok"]][["outcome", "Gene", "panel", "b_SMR", "p_SMR", "fdr_SMR"]]
    l1s = l1[l1["p_ivw"] < 0.05][["taxon", "metab", "b_ivw", "p_ivw", "fdr_ivw"]]
    mg = l1s.merge(l4s, on="metab", how="inner")
    full = mg.merge(l3s, on="Gene", how="inner", suffixes=("_l4", "_l3"))
    for _, r in full.iterrows():
        chains.append({
            "taxon": r["taxon"], "metab": r["metab"], "trait": cand.get(r["metab"], ""),
            "gene": r["Gene"], "outcome": r["outcome"],
            "L1_b": r["b_ivw"], "L1_p": r["p_ivw"], "L1_fdr": r["fdr_ivw"],
            "L4_tissue": r["panel_l4"], "L4_b": r["b_SMR_l4"], "L4_fdr": r["fdr_SMR_l4"],
            "L4_tier": r["tier"], "L4_n_tissue": r["n_tissue_rep"],
            "L3_tissue": r["panel_l3"], "L3_b": r["b_SMR_l3"], "L3_fdr": r["fdr_SMR_l3"],
        })
chains = pd.DataFrame(chains)
if not chains.empty:
    # L2 directional consistency check
    if not l2.empty:
        l2k = l2.set_index(["metab", "outcome"])["b_ivw"].to_dict()
        chains["L2_b"] = chains.apply(lambda r: l2k.get((r["metab"], r["outcome"]), np.nan), axis=1)
        implied = np.sign(chains["L1_b"] * chains["L4_b"] * chains["L3_b"])
        chains["L2_consistent"] = np.sign(chains["L2_b"]) == implied
    chains.to_csv(f"{OUT}/chains.csv", index=False)
print(f"Integration: {len(chains)} microbe->metab->gene->outcome chains")
