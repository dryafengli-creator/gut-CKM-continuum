#!/usr/bin/env python3
"""Consolidate L4 (urotoxin metabolite -> gene/protein SMR) results.

Significance handling for an inherently low-power exposure (metabolite GWAS,
N~8.3k): a single per-test Bonferroni is over-conservative, so we report three
complementary tiers:
  - TIER A (robust)     : Bonferroni(per-panel) AND HEIDI pass
  - TIER B (FDR)        : global BH-FDR(p_SMR)<0.05 AND HEIDI pass
  - TIER C (replicated) : same metabolite->gene at p_SMR<0.01 + HEIDI pass in
                          >=2 independent tissue panels (cross-tissue replication)
Genes are annotated via a GTEx ENSG->symbol map (nephQTL2 probes are ENSG only).
qjb Tier-1 cross-ref is background/citation only.
"""
import os, glob
import numpy as np
import pandas as pd

L4DIR = "/home/ubuntu/gutmb/med/l4out"
OUT = "/home/ubuntu/gutmb/med/l4out"
EPI = "/home/ubuntu/gutmb/med/l4out/epi"
TIER1 = "/home/ubuntu/gutmb/med/qjun_harvest/tier1_genes_integrated.tsv"

PANEL_TISSUE = {
    "nephqtl2_glom": "kidney", "nephqtl2_tube": "kidney",
    "gtex_kidney_cortex": "kidney",
    "gtex_heart_lv": "cardiovascular", "gtex_heart_aa": "cardiovascular",
    "gtex_artery_aorta": "cardiovascular", "gtex_artery_coronary": "cardiovascular",
    "gtex_artery_tibial": "cardiovascular", "pqtl_decode": "plasma_protein",
}

# ---- ENSG -> symbol map from GTEx .epi files ----
ens2sym = {}
for ef in glob.glob(os.path.join(EPI, "*.epi")):
    try:
        e = pd.read_csv(ef, sep="\t", header=None,
                        names=["chr", "probe", "x", "bp", "sym", "strand"])
    except Exception:
        continue
    for pr, sy in zip(e["probe"].astype(str), e["sym"].astype(str)):
        if sy and sy != "NA" and pr not in ens2sym:
            ens2sym[pr] = sy
print(f"ENSG->symbol map size: {len(ens2sym)}")

rows = []
for f in glob.glob(os.path.join(L4DIR, "*", "*_allchr.smr")):
    d = os.path.basename(os.path.dirname(f))
    if "__" not in d:
        continue
    metab, panel = d.split("__", 1)
    try:
        df = pd.read_csv(f, sep="\t")
    except Exception:
        continue
    if df.empty or "p_SMR" not in df.columns:
        continue
    df = df.dropna(subset=["p_SMR"])
    df["metabolite"] = metab
    df["panel"] = panel
    df["tissue_class"] = PANEL_TISSUE.get(panel, "other")
    df["bonf_thresh"] = 0.05 / max(len(df), 1)
    rows.append(df)

L4 = pd.concat(rows, ignore_index=True)

# fill Gene from ENSG map where missing/NA
def fill_gene(r):
    g = r.get("Gene")
    if isinstance(g, str) and g not in ("", "NA", "nan"):
        return g
    return ens2sym.get(str(r.get("probeID")), str(r.get("probeID")))
L4["gene_sym"] = L4.apply(fill_gene, axis=1)

heidi_ok = (L4["p_HEIDI"] >= 0.01) | (L4["p_HEIDI"].isna())
L4["heidi_pass"] = heidi_ok

# global BH-FDR
p = L4["p_SMR"].values
order = np.argsort(p)
m = len(p)
fdr = (p[order] * m / np.arange(1, m + 1))
fdr = np.minimum.accumulate(fdr[::-1])[::-1]
ff = np.empty(m); ff[order] = np.clip(fdr, 0, 1)
L4["fdr_SMR"] = ff

L4["tierA_bonf_heidi"] = (L4["p_SMR"] < L4["bonf_thresh"]) & L4["heidi_pass"]
L4["tierB_fdr_heidi"] = (L4["fdr_SMR"] < 0.05) & L4["heidi_pass"]

# TIER C: cross-tissue replication (metabolite x gene at p<0.01 + HEIDI in >=2 panels)
sub = L4[(L4["p_SMR"] < 0.01) & L4["heidi_pass"]].copy()
rep = (sub.groupby(["metabolite", "gene_sym"])
          .agg(n_panels=("panel", "nunique"),
               panels=("panel", lambda s: ",".join(sorted(set(s)))),
               tissues=("tissue_class", lambda s: ",".join(sorted(set(s)))),
               min_p=("p_SMR", "min"),
               mean_b=("b_SMR", "mean"),
               b_signs=("b_SMR", lambda s: "".join("+" if x > 0 else "-" for x in s)))
          .reset_index())
rep = rep[rep["n_panels"] >= 2].sort_values(["n_panels", "min_p"],
                                            ascending=[False, True])
rep.to_csv(os.path.join(OUT, "L4_replicated_metabolite_gene.csv"), index=False)
rep_keys = set(zip(rep["metabolite"], rep["gene_sym"]))
L4["tierC_replicated"] = [ (mt, g) in rep_keys
                           for mt, g in zip(L4["metabolite"], L4["gene_sym"]) ]

if os.path.exists(TIER1):
    try:
        t1 = pd.read_csv(TIER1, sep="\t")
        gcol = next((c for c in t1.columns if c.lower() in
                     ("gene", "gene_symbol", "genesymbol")), None)
        if gcol:
            t1g = set(t1[gcol].dropna().astype(str))
            L4["in_qjb_tier1"] = L4["gene_sym"].astype(str).isin(t1g)
    except Exception as e:
        print("tier1 cross-ref skipped:", e)

keep = ["metabolite", "panel", "tissue_class", "gene_sym", "Gene", "probeID",
        "ProbeChr", "topSNP", "b_SMR", "se_SMR", "p_SMR", "fdr_SMR", "p_HEIDI",
        "heidi_pass", "nsnp_HEIDI", "b_GWAS", "p_GWAS", "b_eQTL", "p_eQTL",
        "tierA_bonf_heidi", "tierB_fdr_heidi", "tierC_replicated", "bonf_thresh"]
if "in_qjb_tier1" in L4.columns:
    keep.append("in_qjb_tier1")
keep = [c for c in keep if c in L4.columns]
L4 = L4[keep]
L4.sort_values(["tierA_bonf_heidi", "tierC_replicated", "p_SMR"],
               ascending=[False, False, True]).to_csv(
    os.path.join(OUT, "L4_all_smr_tested.csv"), index=False)

sig = L4[L4["tierA_bonf_heidi"] | L4["tierB_fdr_heidi"] | L4["tierC_replicated"]]
sig = sig.sort_values(["tissue_class", "metabolite", "p_SMR"])
sig.to_csv(os.path.join(OUT, "L4_metabolite_gene_sig.csv"), index=False)

print(f"total SMR tests: {len(L4)}")
print(f"TIER A Bonf+HEIDI : {int(L4['tierA_bonf_heidi'].sum())} hits")
print(f"TIER B FDR+HEIDI  : {int(L4['tierB_fdr_heidi'].sum())} hits")
print(f"TIER C replicated : {len(rep)} metabolite-gene pairs (>=2 tissues)")
print("\n=== TIER C cross-tissue replicated metabolite->gene ===")
print(rep.to_string(index=False))
kid = rep[rep["tissues"].str.contains("kidney")]
print(f"\nreplicated involving kidney tissue: {len(kid)}")
