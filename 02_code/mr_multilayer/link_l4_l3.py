#!/usr/bin/env python3
"""Close the chain: metabolite -(L4)-> gene -(L3-self)-> outcome.
Joins our L4 replicated metabolite->gene pairs with our independent
L3-focused gene->outcome SMR hits to produce the full causal chain
that is OURS (no qjb unpublished results used)."""
import pandas as pd

MED = "/home/ubuntu/gutmb/med"
RENAL = {"eGFR", "CKD", "BUN", "UACR", "DKD", "CKDfin"}

l4 = pd.read_csv(f"{MED}/l4out/L4_replicated_metabolite_gene.csv")
l3 = pd.read_csv(f"{MED}/l3focus/L3focus_gene_outcome_sig.csv")

# best L3 hit per gene-outcome
l3b = (l3.sort_values("p_SMR")
         .drop_duplicates(["gene_sym", "outcome"]))

chain = l4.merge(l3b, on="gene_sym", how="inner",
                 suffixes=("_L4", "_L3"))
chain["renal_or_cvd"] = chain["outcome"].apply(lambda o: "renal" if o in RENAL else "cvd")

keep = ["metabolite", "gene_sym", "in_qjb_tier1",
        "n_panels", "tissues", "min_p", "mean_b", "consistent_dir",
        "outcome", "renal_or_cvd", "panel", "b_SMR", "p_SMR", "fdr_SMR", "p_HEIDI"]
keep = [c for c in keep if c in chain.columns]
chain = chain[keep].sort_values(["renal_or_cvd", "p_SMR"])
chain.to_csv(f"{MED}/l3focus/chain_metab_gene_outcome.csv", index=False)

print(f"closed chains (metab->gene->outcome): {len(chain)}")
print(f"unique metabolites: {chain.metabolite.nunique()}  genes: {chain.gene_sym.nunique()}  outcomes: {chain.outcome.nunique()}")
print(f"renal-endpoint chains: {(chain.renal_or_cvd=='renal').sum()}  cvd: {(chain.renal_or_cvd=='cvd').sum()}")
print("\n=== renal-endpoint closed chains (our novelty, top) ===")
r = chain[chain.renal_or_cvd == "renal"].drop_duplicates(["metabolite", "gene_sym", "outcome"])
print(r[["metabolite", "gene_sym", "outcome", "panel", "b_SMR", "p_SMR", "in_qjb_tier1"]].head(30).to_string(index=False))
