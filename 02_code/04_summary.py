#!/usr/bin/env python3
"""Step 4: robustness flags + cross-organ (gut->multi-organ axis) taxa + summary tables."""
import numpy as np, pandas as pd
OUT = "/home/ubuntu/work/out"
KIDNEY = ["eGFR", "IgAN"]; CARDIO = ["CAD", "HF", "Stroke"]

d = pd.read_csv(f"{OUT}/mr_all.csv")
# robustness
d["sig"] = d["p"] < 0.05
d["dir_consistent"] = np.sign(d["b"]) == np.sign(d.get("wm_b"))
d["no_pleiotropy"] = d["egger_intercept_p"].isna() | (d["egger_intercept_p"] > 0.05)
d["no_hetero"] = d["Qp"].isna() | (d["Qp"] > 0.05)
d["robust"] = d["sig"] & d["dir_consistent"] & d["no_pleiotropy"]
d.to_csv(f"{OUT}/mr_flagged.csv", index=False)

# clean taxon label
def short(t):
    parts = str(t).split(".id.")[0].split(".")
    return ".".join(parts[-2:]) if len(parts) >= 2 else str(t)
d["taxon_short"] = d["taxon"].map(short)

sig = d[d["sig"]].copy()
print("== nominal-significant (IVW/Wald p<0.05) per outcome ==")
print(sig.groupby("outcome").size())
print("\n== robust (p<0.05 + WM same dir + no Egger pleiotropy) per outcome ==")
rob = d[d["robust"]]
print(rob.groupby("outcome").size())

# cross-organ axis taxa: significant in >=1 kidney AND >=1 cardio/cerebro outcome
def organs_hit(group, outcomes):
    return sorted(set(group.loc[group.outcome.isin(outcomes) & group.sig, "outcome"]))
rows = []
for taxon, g in d.groupby("taxon"):
    k = organs_hit(g, KIDNEY); c = organs_hit(g, CARDIO)
    if k and c:
        rows.append({"taxon": taxon, "taxon_short": short(taxon),
                     "kidney_outcomes": ",".join(k), "cardio_outcomes": ",".join(c),
                     "n_organs": len(k)+len(c)})
axis = pd.DataFrame(rows).sort_values("n_organs", ascending=False)
axis.to_csv(f"{OUT}/cross_organ_axis_taxa.csv", index=False)
print(f"\n== gut->multi-organ axis taxa (sig in kidney AND cardio/cerebro): {len(axis)} ==")
for _, r in axis.iterrows():
    print(f"  {r.taxon_short:32} kidney[{r.kidney_outcomes}]  cardio[{r.cardio_outcomes}]")

# wide effect table (beta) for heatmap
wide_b = d.pivot_table(index="taxon_short", columns="outcome", values="b")
wide_p = d.pivot_table(index="taxon_short", columns="outcome", values="p")
wide_b.to_csv(f"{OUT}/effect_matrix_beta.csv")
wide_p.to_csv(f"{OUT}/effect_matrix_p.csv")
print("\nsaved mr_flagged.csv, cross_organ_axis_taxa.csv, effect matrices")
