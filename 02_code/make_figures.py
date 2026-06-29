#!/usr/bin/env python3
"""Generate Figures 1-3 for the CKM manuscript from result tables."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import pandas as pd, numpy as np, re
from matplotlib.lines import Line2D

OUT="/share/home/fsby1lyf/gutmb_med/out"
FIG="/share/home/fsby1lyf/gutmb_med/figures"
import os; os.makedirs(FIG, exist_ok=True)
DCOL={"K":"#2c7fb8","C":"#d7301f","M":"#238b45"}
DOM={"T2D":"M","eGFR":"K","BUN":"K","UACR":"K","CKD":"K","CKDfin":"K","DKD":"K",
     "CHD":"C","CORATHER":"C","HF":"C","Stroke":"C","AF":"C"}

# ---------- Figure 1: six-layer schematic ----------
fig,ax=plt.subplots(figsize=(9,6.6)); ax.axis("off")
layers=[("L0  Disease-cohort dysbiosis","5 public 16S case/control cohorts (C/K/M)","#fde0dd"),
        ("L1  Taxon \u2192 metabolite (MR)","211 taxa \u00d7 304 serum metabolites","#fee8c8"),
        ("L2  Metabolite \u2192 CKM outcome (MR)","11 endpoints across C/K/M","#e0f3db"),
        ("L4  Metabolite \u2192 tissue gene (SMR)","15 eQTL/pQTL panels","#d0d1e6"),
        ("L3  Gene \u2192 CKM outcome (SMR, FDR anchor)","FDR<0.05 + HEIDI","#c7e9c0"),
        ("Integration + L0/L1 triangulation","high-confidence chains","#dadaeb")]
ax.text(4.5,5.95,"A six-layer framework across the CKM continuum",ha="center",
        fontsize=13,weight="bold")
y=5.0
for i,(t,s,c) in enumerate(layers):
    ax.add_patch(mpatches.FancyBboxPatch((0.5,y),8,0.62,boxstyle="round,pad=0.02",
                 fc=c,ec="#444")); ax.text(0.7,y+0.38,t,fontsize=11,weight="bold")
    ax.text(0.7,y+0.12,s,fontsize=9,color="#333")
    if i<len(layers)-1: ax.annotate("",xy=(4.5,y-0.25),xytext=(4.5,y),
                 arrowprops=dict(arrowstyle="-|>",color="#666"))
    y-=0.85
ax.set_xlim(0,9); ax.set_ylim(-0.1,6.2)
fig.savefig(f"{FIG}/Figure1_framework.png",dpi=200,bbox_inches="tight"); plt.close(fig)
print("Figure1 done")

# ---------- Figure 3: forest plot of top FDR L3 gene->outcome effects per domain ----------
l3=pd.read_csv(f"{OUT}/l3_smr_all.csv")
l3=l3[(l3["fdr_SMR"]<0.05)&(l3["heidi_ok"]==True)].copy()
l3["domain"]=l3["outcome"].map(DOM)
# strongest per (gene,outcome): smallest fdr
l3=l3.sort_values("p_SMR").drop_duplicates(["Gene","outcome"])
top=[]
for d in ["K","C","M"]:
    top.append(l3[l3["domain"]==d].nsmallest(8,"p_SMR"))
top=pd.concat(top)
top["lab"]=top["Gene"]+" \u2192 "+top["outcome"]
top["lo"]=top["b_SMR"]-1.96*top["se_SMR"]; top["hi"]=top["b_SMR"]+1.96*top["se_SMR"]
top=top.iloc[::-1]
fig,ax=plt.subplots(figsize=(8,9))
yy=np.arange(len(top))
ax.errorbar(top["b_SMR"],yy,xerr=[top["b_SMR"]-top["lo"],top["hi"]-top["b_SMR"]],
            fmt="o",ms=4,lw=1,color="#333",ecolor="#999",zorder=3)
for i,(_,r) in enumerate(top.iterrows()):
    ax.plot(r["b_SMR"],i,"o",color=DCOL[r["domain"]],ms=6,zorder=4)
ax.axvline(0,color="#bbb",lw=1,ls="--")
ax.set_yticks(yy); ax.set_yticklabels(top["lab"],fontsize=8)
ax.set_xlabel("SMR effect (b_SMR, 95% CI)"); ax.set_title("Top FDR-significant gene \u2192 CKM outcome effects (L3)")
ax.legend(handles=[Line2D([0],[0],marker="o",color="w",markerfacecolor=DCOL[d],
          label={"K":"Kidney","C":"Cardiovascular","M":"Metabolic"}[d],ms=8) for d in ["K","C","M"]],
          loc="lower right",fontsize=9)
fig.savefig(f"{FIG}/Figure3_L3_forest.png",dpi=200,bbox_inches="tight"); plt.close(fig)
print("Figure3 done")

# ---------- Figure 2: triangulated network (top links) ----------
tri=pd.read_csv(f"{OUT}/triangulated_chains.csv")
def genus_of(t):
    m=re.match(r"genus\.([^.]+)\.id",str(t)); 
    return m.group(1) if m else str(t)
tri["g"]=tri["taxon"].map(genus_of)
def clean(s):
    s=re.sub(r"\s*levels?$","",str(s)).strip()
    if len(s)>24: s=s[:23].rsplit(" ",1)[0]+"\u2026"
    return s
# pick top genera by chain count; within each keep top 3 strongest chains (by L3_fdr)
topg=tri["g"].value_counts().head(10).index.tolist()
sub=tri[tri["g"].isin(topg)].copy().sort_values("L3_fdr").groupby("g").head(3)
sub["mlab"]=sub["trait"].map(clean)
H=11.0  # vertical extent
cols=["g","mlab","gene","outcome"]
nodes={c:[] for c in cols}
for _,r in sub.iterrows():
    for c in cols:
        v=str(r[c])
        if v not in nodes[c]: nodes[c].append(v)
fig,ax=plt.subplots(figsize=(13,10.5)); ax.axis("off")
pos={}
for c,x in [("g",0.6),("mlab",4.8),("gene",8.8),("outcome",12.0)]:
    lst=nodes[c]; n=len(lst)
    for i,v in enumerate(lst):
        pos[(c,v)]=(x,H*(1-(i+0.5)/max(n,1)))
for _,r in sub.iterrows():
    col=DCOL[DOM.get(r["outcome"],"K")]
    pts=[pos[("g",str(r["g"]))],pos[("mlab",str(r["mlab"]))],
         pos[("gene",str(r["gene"]))],pos[("outcome",str(r["outcome"]))]]
    for a,b in zip(pts,pts[1:]):
        ax.plot([a[0],b[0]],[a[1],b[1]],color=col,alpha=0.4,lw=0.9,zorder=1)
ncol={"g":"#6a51a3","mlab":"#e6550d","gene":"#3182bd","outcome":"#31a354"}
for c in cols:
    for v in nodes[c]:
        x,y=pos[(c,v)]
        ax.scatter([x],[y],s=70,color=ncol[c],zorder=3,edgecolor="white",linewidth=0.6)
        if c=="g": tx,ha=x-0.22,"right"
        elif c=="outcome": tx,ha=x+0.22,"left"
        else: tx,ha=x,"center"
        dy=0.0 if c in("g","outcome") else 0.17
        ax.text(tx,y+dy,v,fontsize=7.5,ha=ha,va="center" if dy==0 else "bottom",zorder=4,
                bbox=dict(boxstyle="round,pad=0.1",fc="white",ec="none",alpha=0.7) if c in("mlab","gene") else None)
for x,lab in [(0.6,"Genus (L0\u2229L1)"),(4.8,"Metabolite"),(8.8,"Gene"),(12.0,"CKM outcome")]:
    ax.text(x,H+0.5,lab,fontsize=12,weight="bold",ha="center")
ax.set_xlim(-2.2,14.2); ax.set_ylim(-0.5,H+0.9)
ax.set_title("Triangulated microbiota \u2192 metabolite \u2192 gene \u2192 CKM outcome network (top 10 genera)",
             fontsize=13,pad=14)
ax.legend(handles=[mpatches.Patch(color=DCOL[d],label={"K":"Kidney","C":"Cardiovascular","M":"Metabolic"}[d]) for d in ["K","C","M"]],
          loc="upper center",bbox_to_anchor=(0.5,-0.01),ncol=3,fontsize=9,
          frameon=False,title="Outcome domain (edge colour)")
fig.savefig(f"{FIG}/Figure2_network.png",dpi=200,bbox_inches="tight"); plt.close(fig)
print("Figure2 done")
print("ALL FIGURES DONE")
