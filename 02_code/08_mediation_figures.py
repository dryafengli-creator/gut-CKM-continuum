#!/usr/bin/env python3
"""Phase 3 mediation figures."""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT="/home/ubuntu/gutmb/med/out"; FIG="/home/ubuntu/gutmb/med/fig"
import os; os.makedirs(FIG,exist_ok=True)
BINARY={"IgAN","CAD","HF","Stroke"}

A=pd.read_csv(f"{OUT}/mr_a_microbe_metab.csv")
B=pd.read_csv(f"{OUT}/mr_b_metab_outcome.csv")
med=pd.read_csv(f"{OUT}/mediation_all.csv")

# ---- Fig 1: step-B forest plot (metabolite -> outcome), per-SD effect ----
b=B.dropna(subset=["b","se"]).copy()
b["lab"]=b["metab"]+" → "+b["outcome"]
b=b.sort_values("b")
fig,ax=plt.subplots(figsize=(8,max(4,0.32*len(b))))
y=np.arange(len(b))
ax.errorbar(b["b"],y,xerr=1.96*b["se"],fmt="o",color="#2c3e50",ecolor="#95a5a6",capsize=2,ms=4)
for i,(_,r) in enumerate(b.iterrows()):
    if r["p"]<0.05: ax.plot(r["b"],i,"o",color="#e74c3c",ms=6)
ax.axvline(0,color="k",lw=0.8,ls="--")
ax.set_yticks(y); ax.set_yticklabels(b["lab"],fontsize=7)
ax.set_xlabel("MR effect (IVW beta, per-SD metabolite)  — red: p<0.05")
ax.set_title("Step B: metabolite → outcome (two-sample MR)")
plt.tight_layout(); plt.savefig(f"{FIG}/fig1_stepB_forest.png",dpi=150); plt.close()

# ---- Fig 2: step-A heatmap microbe x metabolite (signed -log10 p of nominal) ----
a=A.copy(); a["signed"]=-np.log10(a["p"].clip(lower=1e-300))*np.sign(a["b"])
top_taxa=a[a["p"]<0.05]["taxon"].value_counts().head(25).index.tolist()
sub=a[a["taxon"].isin(top_taxa)]
piv=sub.pivot_table(index="taxon",columns="metab",values="signed",aggfunc="first")
fig,ax=plt.subplots(figsize=(9,max(4,0.34*len(piv))))
vmax=np.nanmax(np.abs(piv.values)) if piv.size else 1
im=ax.imshow(piv.values,aspect="auto",cmap="RdBu_r",vmin=-vmax,vmax=vmax)
ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels(piv.columns,rotation=45,ha="right",fontsize=7)
ax.set_yticks(range(len(piv.index))); ax.set_yticklabels([t.split(".id")[0] for t in piv.index],fontsize=6)
cbar=plt.colorbar(im,ax=ax,shrink=0.6); cbar.set_label("signed -log10(p)",fontsize=8)
ax.set_title("Step A: microbe → metabolite (taxa with ≥1 nominal hit)")
plt.tight_layout(); plt.savefig(f"{FIG}/fig2_stepA_heatmap.png",dpi=150); plt.close()

# ---- Fig 3: top suggestive mediation pathways ----
both=med[(med["p_a"]<0.05)&(med["p_b"]<0.05)].sort_values("p_sobel").head(12).copy()
both["lab"]=[f"{t.split('.id')[0]}\n→ {m} →\n{o}" for t,m,o in zip(both["taxon"],both["metab"],both["outcome"])]
fig,ax=plt.subplots(figsize=(8,max(4,0.6*len(both))))
y=np.arange(len(both))
ax.barh(y,both["indirect"],color=np.where(both["indirect"]>0,"#c0392b","#2980b9"))
ax.set_yticks(y); ax.set_yticklabels(both["lab"],fontsize=6.5)
for i,(_,r) in enumerate(both.iterrows()):
    ax.text(r["indirect"],i,f"  Sobel p={r['p_sobel']:.3f}",va="center",
            ha="left" if r["indirect"]>0 else "right",fontsize=6)
ax.axvline(0,color="k",lw=0.8)
ax.set_xlabel("indirect effect (b_a × b_b)")
ax.set_title("Suggestive mediation pathways (microbe → metabolite → outcome)\nboth steps nominal p<0.05; none survive FDR")
plt.tight_layout(); plt.savefig(f"{FIG}/fig3_mediation_paths.png",dpi=150); plt.close()
print("figures written:", os.listdir(FIG))
