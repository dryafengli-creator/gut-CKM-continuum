#!/usr/bin/env python3
"""Step 5: key MR figures - cross-organ effect heatmap + significance."""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = "/home/ubuntu/work/out"; FIG = "/home/ubuntu/work/figs"
import os; os.makedirs(FIG, exist_ok=True)

b = pd.read_csv(f"{OUT}/effect_matrix_beta.csv", index_col=0)
p = pd.read_csv(f"{OUT}/effect_matrix_p.csv", index_col=0)
order = ["eGFR","IgAN","CAD","HF","Stroke"]
order = [c for c in order if c in b.columns]
b, p = b[order], p[order]

# taxa significant in >=1 outcome
sigtaxa = p.index[(p < 0.05).any(axis=1)]
b2, p2 = b.loc[sigtaxa], p.loc[sigtaxa]
# order taxa by number of organs hit then by mean |beta|
nhit = (p2 < 0.05).sum(axis=1)
b2 = b2.assign(_n=nhit).sort_values("_n", ascending=False).drop(columns="_n")
p2 = p2.loc[b2.index]

fig, ax = plt.subplots(figsize=(7, max(6, 0.28*len(b2))))
vmax = np.nanpercentile(np.abs(b2.values), 98)
im = ax.imshow(b2.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=0, fontsize=10)
ax.set_yticks(range(len(b2))); ax.set_yticklabels(b2.index, fontsize=7)
for i in range(len(b2)):
    for j in range(len(order)):
        pv = p2.values[i, j]
        if pd.notna(pv) and pv < 0.05:
            ax.text(j, i, "*" if pv >= 0.01 else "**", ha="center", va="center",
                    fontsize=8, color="black")
ax.axvline(1.5, color="k", lw=1.5)  # divide kidney | cardio-cerebro
ax.set_title("MR causal estimates: gut microbiota -> kidney | cardio-cerebrovascular\n(* p<0.05, ** p<0.01)", fontsize=9)
cb = fig.colorbar(im, ax=ax, shrink=0.5); cb.set_label("MR beta (per-SD taxon)", fontsize=8)
plt.tight_layout(); plt.savefig(f"{FIG}/Fig1_MR_cross_organ_heatmap.png", dpi=200)
print(f"saved Fig1 ({len(b2)} taxa x {len(order)} outcomes)")

# count barplot
fig2, ax2 = plt.subplots(figsize=(5,3.2))
cnt = (p < 0.05).sum(axis=0).reindex(order)
colors = ["#3b78b0","#3b78b0","#c0504d","#c0504d","#c0504d"]
ax2.bar(range(len(order)), cnt.values, color=colors)
ax2.set_xticks(range(len(order))); ax2.set_xticklabels(order)
ax2.set_ylabel("# causal taxa (IVW p<0.05)")
ax2.set_title("Causal gut taxa per organ outcome", fontsize=10)
for i,v in enumerate(cnt.values): ax2.text(i, v+0.2, str(int(v)), ha="center", fontsize=9)
plt.tight_layout(); plt.savefig(f"{FIG}/Fig2_causal_counts.png", dpi=200)
print("saved Fig2")
