#!/usr/bin/env python3
"""Integrate the 4-layer mediation chain centred on the 9 uremic-toxin metabolites:
  L1 taxa -> metabolite   (out/mr_a_microbe_metab.csv)
  L2 metabolite -> outcome(l2out/mr_b_metab_outcome.csv)
  L4 metabolite -> gene   (l4out/L4_replicated_metabolite_gene.csv)  [OUR novel layer]
  L3 gene in established CKM causal set (qjun_harvest/tier1_genes_integrated.tsv) [background ref]
Produces a per-metabolite hub table + a long edge list for network/Sankey plotting.
"""
import os
import pandas as pd

MED = "/home/ubuntu/gutmb/med"
OUT = os.path.join(MED, "l4out")

L1 = pd.read_csv(f"{MED}/out/mr_a_microbe_metab.csv")
L2 = pd.read_csv(f"{MED}/l2out/mr_b_metab_outcome.csv")
L4 = pd.read_csv(f"{MED}/l4out/L4_replicated_metabolite_gene.csv")
T1 = pd.read_csv(f"{MED}/qjun_harvest/tier1_genes_integrated.tsv", sep="\t")
t1genes = set(T1["gene_symbol"].astype(str))

RENAL = {"eGFR", "CKD", "BUN", "UACR", "DKD"}

# L1: nominal taxa->metabolite (IVW p<0.05)
def pcol(df):
    return "p" if "p" in df.columns else ("pval" if "pval" in df.columns else "p_value")
l1p = pcol(L1)
mcol = "metab" if "metab" in L1.columns else "metabolite"
tcol = next((c for c in ("exposure", "taxon", "microbe", "taxa") if c in L1.columns), None)
mth = "method" if "method" in L1.columns else None
L1s = L1[(L1[l1p] < 0.05)]
if mth:
    L1s = L1s[L1s[mth].str.contains("IVW", case=False, na=False)]

# L2: nominal metabolite->outcome (IVW p<0.05)
L2s = L2[(L2["method"].str.contains("IVW", case=False, na=False)) & (L2["p"] < 0.05)]

metabs = sorted(set(L4["metabolite"]) | set(L2s["metab"]) | set(L1s[mcol]))

hub_rows = []
edges = []
for m in metabs:
    taxa = sorted(set(L1s[L1s[mcol] == m][tcol])) if tcol else []
    outs = sorted(set(L2s[L2s["metab"] == m]["outcome"]))
    renal_outs = [o for o in outs if o in RENAL]
    cvd_outs = [o for o in outs if o not in RENAL]
    g = L4[L4["metabolite"] == m]
    genes = sorted(set(g["gene_sym"]))
    ckm_genes = sorted(set(g["gene_sym"]) & t1genes)
    hub_rows.append({
        "metabolite": m,
        "n_taxa_upstream": len(taxa),
        "taxa_upstream": ";".join(taxa[:15]),
        "n_outcomes": len(outs),
        "renal_outcomes": ";".join(renal_outs),
        "cvd_outcomes": ";".join(cvd_outs),
        "n_genes_L4": len(genes),
        "genes_L4": ";".join(genes),
        "n_ckm_overlap": len(ckm_genes),
        "ckm_overlap_genes": ";".join(ckm_genes),
    })
    for t in taxa:
        edges.append(["L1", t, m, "taxon->metabolite"])
    for o in outs:
        cls = "renal" if o in RENAL else "cvd"
        edges.append(["L2", m, o, f"metabolite->outcome({cls})"])
    for _, gr in g.iterrows():
        tag = "metabolite->gene"
        if gr["gene_sym"] in t1genes:
            tag += "[CKM-established]"
        edges.append(["L4", m, gr["gene_sym"], tag])

hub = pd.DataFrame(hub_rows).sort_values("n_genes_L4", ascending=False)
hub.to_csv(f"{OUT}/integration_hub_by_metabolite.csv", index=False)
edf = pd.DataFrame(edges, columns=["layer", "source", "target", "edge_type"])
edf.to_csv(f"{OUT}/integration_edges.csv", index=False)

print(f"metabolite hubs: {len(hub)}")
print(hub[["metabolite", "n_taxa_upstream", "renal_outcomes", "cvd_outcomes",
           "n_genes_L4", "n_ckm_overlap", "ckm_overlap_genes"]].to_string(index=False))
print(f"\ntotal edges: {len(edf)} (L1={sum(edf.layer=='L1')}, "
      f"L2={sum(edf.layer=='L2')}, L4={sum(edf.layer=='L4')})")

# full chains: metabolite with >=1 taxon AND >=1 outcome AND >=1 gene
full = hub[(hub.n_taxa_upstream > 0) & (hub.n_outcomes > 0) & (hub.n_genes_L4 > 0)]
print(f"\nmetabolites forming a complete 菌->代谢物->基因 + ->结局 chain: {len(full)}")
print(sorted(full["metabolite"]))
