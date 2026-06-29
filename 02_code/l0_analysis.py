#!/usr/bin/env python3
"""L0: per-cohort case/control differential abundance (genus), cross-cohort
direction voting, and triangulation against L1 upstream taxa from high-conf chains."""
import os, re
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu

GB="/share/home/fsby1lyf/gutmb"
DAD=f"{GB}/03_results/l0_dada2"
META=f"{GB}/01_data/cohort_meta/l0_metadata"
MED="/share/home/fsby1lyf/gutmb_med"; OUT=f"{MED}/out"
COH={"PRJNA1106213":"M","PRJNA1302436":"K","PRJNA1367528":"K",
     "PRJNA984626":"C","PRJNA734855":"C"}

def bh(p):
    p=np.asarray(p,float); n=len(p)
    if n==0: return np.array([])
    o=np.argsort(p); r=p[o]; q=r*n/(np.arange(n)+1)
    q=np.minimum.accumulate(q[::-1])[::-1]
    out=np.empty(n); out[o]=np.clip(q,0,1); return out

allres=[]
for p,dom in COH.items():
    gt=pd.read_csv(f"{DAD}/{p}/{p}_genus.tsv", sep="\t")
    gt=gt.rename(columns={gt.columns[0]:"run"}).set_index("run")
    md=pd.read_csv(f"{META}/{p}_metadata.tsv", sep="\t")
    lab=md.set_index("run")["label"].to_dict()
    gt=gt[gt.index.isin(lab)]
    grp=np.array(gt.index.map(lab))
    ra=gt.div(gt.sum(axis=1).replace(0,np.nan), axis=0).fillna(0)
    case=ra[grp=="case"]; ctrl=ra[grp=="control"]
    if len(case)<3 or len(ctrl)<3:
        print(f"{p}: insufficient ({len(case)} case / {len(ctrl)} ctrl)"); continue
    rows=[]
    for g in ra.columns:
        if (ra[g]>0).mean()<0.10: continue
        a=case[g].values; b=ctrl[g].values
        try: u,pv=mannwhitneyu(a,b,alternative="two-sided")
        except ValueError: continue
        mc,mk=a.mean(),b.mean()
        rows.append((g,mc,mk,np.log2((mc+1e-6)/(mk+1e-6)),pv))
    d=pd.DataFrame(rows,columns=["genus","mean_case","mean_ctrl","log2fc","p"])
    d["fdr"]=bh(d["p"].values)
    d["cohort"]=p; d["domain"]=dom; d["n_case"]=len(case); d["n_ctrl"]=len(ctrl)
    allres.append(d)
    print(f"{p} ({dom}): {len(case)}c/{len(ctrl)}ctrl, {len(d)} genera tested, "
          f"FDR<0.05={int((d['fdr']<0.05).sum())}, p<0.05={int((d['p']<0.05).sum())}")

L0=pd.concat(allres, ignore_index=True)
L0.to_csv(f"{OUT}/l0_diffabund_all.csv", index=False)

# cross-cohort direction voting on nominally-significant genera
sig=L0[L0["p"]<0.05].copy()
sig["dir"]=np.sign(sig["log2fc"])
vote=(sig.groupby("genus")
      .agg(n_cohorts=("cohort","nunique"),
           up=("dir",lambda s:int((s>0).sum())),
           down=("dir",lambda s:int((s<0).sum())),
           domains=("domain",lambda s:"".join(sorted(set(s)))))
      .reset_index())
vote["consistent"]=(vote["up"]==0)|(vote["down"]==0)
vote=vote.sort_values(["n_cohorts","up","down"],ascending=False)
vote.to_csv(f"{OUT}/l0_crosscohort_vote.csv", index=False)
multi=vote[vote["n_cohorts"]>=2]
print(f"L0 nominal-sig genera: {sig['genus'].nunique()}; in >=2 cohorts: {len(multi)}; "
      f"of those direction-consistent: {int(multi['consistent'].sum())}")

# ---- triangulation: L0-significant genera vs L1 upstream taxa in high-conf chains ----
hc=pd.read_csv(f"{OUT}/chains_highconf.csv")
def genus_of(tx):
    m=re.match(r"genus\.([^.]+)\.id", str(tx))
    return m.group(1) if m else None
hc["genus"]=hc["taxon"].map(genus_of)
l0genus=set(sig["genus"])
hc_genus=set(hc["genus"].dropna())
tri_genera=sorted(hc_genus & l0genus)
print(f"high-conf chain genera: {len(hc_genus)}; overlapping L0-sig genera (TRIANGULATED): {len(tri_genera)}")
print("triangulated genera:", tri_genera)
tri=hc[hc["genus"].isin(tri_genera)].copy()
tri.to_csv(f"{OUT}/triangulated_chains.csv", index=False)
print(f"triangulated high-conf chains: {len(tri)} ; unique links "
      f"(genus,metab,gene,outcome): {tri.drop_duplicates(['genus','metab','gene','outcome']).shape[0]}")
print("tri by domain:", tri["domain"].value_counts().to_dict())
