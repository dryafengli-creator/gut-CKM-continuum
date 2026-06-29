#!/usr/bin/env python3
"""Build defensible, manuscript-ready prioritized tables from chains.csv.
Outputs small CSVs to out/ for pulling to the workspace."""
import pandas as pd, numpy as np

WD="/share/home/fsby1lyf/gutmb_med"; OUT=f"{WD}/out"
DOM={"T2D":"M","eGFR":"K","BUN":"K","UACR":"K","CKD":"K","CKDfin":"K","DKD":"K",
     "CHD":"C","CORATHER":"C","HF":"C","Stroke":"C","AF":"C"}

ch=pd.read_csv(f"{OUT}/chains.csv")
ch["domain"]=ch["outcome"].map(DOM)
print("RAW chains:", len(ch))
print("by L4_tier:", ch["L4_tier"].value_counts().to_dict())

# High-confidence: FDR-significant metab->gene (tier A/B) + L2 direction-consistent
hc=ch[(ch["L4_tier"].isin(["A","B"])) & (ch["L2_consistent"]==True)].copy()
print("HIGH-CONF chains (L4 A/B & L2-consistent):", len(hc))
print("HC by domain:", hc["domain"].value_counts().to_dict())
print("HC by outcome:", hc["outcome"].value_counts().to_dict())
print("HC unique taxa:", hc["taxon"].nunique(), "metab:", hc["metab"].nunique(),
      "genes:", hc["gene"].nunique())

# de-duplicate to unique (taxon,metab,gene,outcome) keeping best L3 fdr
hc_u=hc.sort_values("L3_fdr").drop_duplicates(["taxon","metab","gene","outcome"])
print("HC unique (taxon,metab,gene,outcome) links:", len(hc_u))
print("HC_u by domain:", hc_u["domain"].value_counts().to_dict())
hc_u.to_csv(f"{OUT}/chains_highconf.csv", index=False)

# tier-C count (memory-safe: no slice/copy of the 3.2M rows)
print("Tier-C chains:", int((ch["L4_tier"]=="C").sum()))

# metabolite-priority panel: per metab, domains hit + n unique genes + n outcomes (from HC unique)
pan=(hc_u.groupby(["metab","trait"])
     .agg(n_genes=("gene","nunique"),
          n_outcomes=("outcome","nunique"),
          domains=("domain", lambda s: "".join(sorted(set(s)))),
          n_chains=("gene","size"))
     .reset_index().sort_values(["n_chains","n_genes"], ascending=False))
pan.to_csv(f"{OUT}/metab_priority_panel.csv", index=False)
print("PANEL metabolites:", len(pan), "| multi-domain (>=2):",
      (pan["domains"].str.len()>=2).sum())

# gene hubs: genes appearing across most outcomes (HC unique)
hub=(hc_u.groupby("gene")
     .agg(n_outcomes=("outcome","nunique"), n_metab=("metab","nunique"),
          domains=("domain", lambda s: "".join(sorted(set(s)))),
          n_chains=("outcome","size"))
     .reset_index().sort_values(["n_outcomes","n_chains"], ascending=False))
hub.to_csv(f"{OUT}/gene_hubs.csv", index=False)
print("HUB genes:", len(hub), "| cross-domain genes:",
      (hub["domains"].str.len()>=2).sum())

# top chains for Table (sorted: cross-domain metab first, then L3 fdr)
top=hc_u.copy()
top["abs_L3"]=top["L3_fdr"]
top=top.sort_values(["L4_tier","L3_fdr"]).head(60)
top[["taxon","trait","gene","outcome","domain","L1_p","L4_tier","L4_n_tissue",
     "L4_fdr","L3_tissue","L3_fdr"]].to_csv(f"{OUT}/top_chains_table.csv", index=False)
print("wrote chains_highconf.csv, metab_priority_panel.csv, gene_hubs.csv, top_chains_table.csv")
