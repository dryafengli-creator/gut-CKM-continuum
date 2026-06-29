#!/usr/bin/env python3
"""Multi-layer network figure: 菌(taxa) -> 尿毒症毒素 -> 基因(肾/心) -> 结局.
Focus on the metabolites that form a complete chain; highlight genes that
overlap the established CKM causal set (background ref, drawn as squares).
"""
import os
import textwrap
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams["font.sans-serif"] = ["WenQuanYi Zen Hei"]
plt.rcParams["axes.unicode_minus"] = False

MED = "/home/ubuntu/gutmb/med"
OUT = f"{MED}/l4out"
edges = pd.read_csv(f"{OUT}/integration_edges.csv")
hub = pd.read_csv(f"{OUT}/integration_hub_by_metabolite.csv")
L4 = pd.read_csv(f"{OUT}/L4_replicated_metabolite_gene.csv")
T1 = pd.read_csv(f"{MED}/qjun_harvest/tier1_genes_integrated.tsv", sep="\t")
t1genes = set(T1["gene_symbol"].astype(str))

# Focus metabolites = those with a complete chain
focus = hub[(hub.n_taxa_upstream > 0) & (hub.n_outcomes > 0) & (hub.n_genes_L4 > 0)]["metabolite"].tolist()

fig, ax = plt.subplots(figsize=(15, 9))
xL1, xL2, xL3, xL4 = 0.0, 3.0, 6.5, 10.0
col = {"taxa": "#7fb069", "metab": "#e6a532", "gene": "#5b8def",
       "gene_ckm": "#d1495b", "out_renal": "#b15928", "out_cvd": "#6a3d9a"}

ypos = {}


def place(items, x, y0, y1, key):
    n = len(items)
    ys = [(y0 + y1) / 2] if n == 1 else [y1 - (y1 - y0) * i / (n - 1) for i in range(n)]
    for it, y in zip(items, ys):
        ypos[(key, it)] = (x, y)
    return ys


for m in focus:
    g = L4[L4["metabolite"] == m].sort_values("min_p")
    genes = list(dict.fromkeys(g["gene_sym"]))[:8]  # top 8 by p
    g = g[g["gene_sym"].isin(genes)]
    taxa = hub[hub.metabolite == m]["taxa_upstream"].iloc[0]
    taxa = [t.split(".")[1] if "." in t else t for t in str(taxa).split(";")][:5]

mtop = 0.96
mbot = 0.06
mys = place(focus, xL2, mbot, mtop, "metab")

# place taxa, genes, outcomes per metabolite block
gene_seen = {}
out_seen = {}
taxa_seen = {}
for m, my in zip(focus, mys):
    block_h = (mtop - mbot) / len(focus) * 0.9
    g = L4[L4["metabolite"] == m].sort_values("min_p")
    genes = list(dict.fromkeys(g["gene_sym"]))[:8]
    taxa_raw = str(hub[hub.metabolite == m]["taxa_upstream"].iloc[0]).split(";")
    taxa = []
    for t in taxa_raw[:5]:
        parts = t.split(".")
        taxa.append(parts[1] if len(parts) > 1 else t)
    outs = []
    ro = str(hub[hub.metabolite == m]["renal_outcomes"].iloc[0])
    cv = str(hub[hub.metabolite == m]["cvd_outcomes"].iloc[0])
    for o in ro.split(";"):
        if o and o != "nan":
            outs.append((o, "out_renal"))
    for o in cv.split(";"):
        if o and o != "nan":
            outs.append((o, "out_cvd"))
    # taxa
    tys = [my + block_h / 2 - block_h * i / max(len(taxa) - 1, 1) for i in range(len(taxa))]
    for t, y in zip(taxa, tys):
        ax.plot([xL1, xL2], [y, my], color=col["taxa"], lw=0.6, alpha=0.5, zorder=1)
        ax.scatter([xL1], [y], s=40, color=col["taxa"], zorder=2)
        ax.text(xL1 - 0.1, y, t[:16], ha="right", va="center", fontsize=6.5)
    # genes
    gys = [my + block_h / 2 - block_h * i / max(len(genes) - 1, 1) for i in range(len(genes))]
    for gname, y in zip(genes, gys):
        is_ckm = gname in t1genes
        c = col["gene_ckm"] if is_ckm else col["gene"]
        ax.plot([xL2, xL3], [my, y], color=c, lw=0.7, alpha=0.6, zorder=1)
        ax.scatter([xL3], [y], s=55, color=c, marker="s" if is_ckm else "o", zorder=2,
                   edgecolors="black" if is_ckm else "none", linewidths=0.8)
        ax.text(xL3 + 0.12, y, gname[:14] + (" *" if is_ckm else ""),
                ha="left", va="center", fontsize=6.5,
                fontweight="bold" if is_ckm else "normal")
        # gene -> outcome edges if metabolite has outcomes
        for o, oc in outs:
            ax.plot([xL3, xL4], [y, my], color=col[oc], lw=0.3, alpha=0.25, zorder=0)
    # outcomes at L4 x
    oys = [my + block_h / 3 - block_h * 0.66 * i / max(len(outs) - 1, 1) for i in range(len(outs))]
    for (o, oc), y in zip(outs, oys):
        ax.scatter([xL4], [y], s=70, color=col[oc], marker="D", zorder=2)
        ax.text(xL4 + 0.12, y, o, ha="left", va="center", fontsize=7, fontweight="bold")
    # metabolite node
    ax.scatter([xL2], [my], s=160, color=col["metab"], zorder=3, edgecolors="black", linewidths=0.8)
    ax.text(xL2, my + 0.022, m.replace("_", " "), ha="center", va="bottom",
            fontsize=8, fontweight="bold")

for x, lab in [(xL1, "① 肠道菌群\n(taxa)"), (xL2, "尿毒症毒素\n(metabolite)"),
               (xL3, "② 基因 (肾/心组织 xQTL)\nL4: metabolite→gene SMR"),
               (xL4, "结局\n(肾/心血管)")]:
    ax.text(x, 1.005, lab, ha="center", va="bottom", fontsize=9, fontweight="bold",
            transform=ax.get_xaxis_transform())

legend = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=col["taxa"], markersize=8, label="肠道菌 taxon"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=col["metab"], markersize=10, label="尿毒症毒素"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=col["gene"], markersize=8, label="L4 调控基因 (新)"),
    Line2D([0], [0], marker="s", color="w", markerfacecolor=col["gene_ckm"], markeredgecolor="black", markersize=8, label="* 已建立 CKM 因果基因 (背景参照)"),
    Line2D([0], [0], marker="D", color="w", markerfacecolor=col["out_renal"], markersize=8, label="肾结局"),
    Line2D([0], [0], marker="D", color="w", markerfacecolor=col["out_cvd"], markersize=8, label="心血管结局"),
]
ax.legend(handles=legend, loc="lower center", ncol=3, fontsize=7.5, frameon=False,
          bbox_to_anchor=(0.5, -0.06))
ax.set_xlim(-1.8, 11.5)
ax.set_ylim(0, 1.04)
ax.axis("off")
ax.set_title("肠菌 → 尿毒症毒素 → 肾/心基因 → 结局 多层中介网络 (L4 为本研究新增层)",
             fontsize=12, fontweight="bold", pad=22)
plt.tight_layout()
fig.savefig(f"{OUT}/fig_multilayer_network.png", dpi=160, bbox_inches="tight")
print("saved fig_multilayer_network.png")
