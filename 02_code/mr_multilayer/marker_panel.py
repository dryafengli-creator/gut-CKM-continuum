#!/usr/bin/env python3
"""Marker-panel table for grant / Mindray IVD: the 9 gut-derived uremic toxins,
each LC-MS/MS-detectable, with their causal evidence (L2 metabolite->outcome IVW)
and downstream gene regulation (L4), to justify a targeted-MS analyte panel.
"""
import pandas as pd

MED = "/home/ubuntu/gutmb/med"
RENAL = {"eGFR", "CKD", "BUN", "UACR", "DKD"}

L2 = pd.read_csv(f"{MED}/l2out/mr_b_metab_outcome.csv")
L4 = pd.read_csv(f"{MED}/l4out/L4_replicated_metabolite_gene.csv")
hub = pd.read_csv(f"{MED}/l4out/integration_hub_by_metabolite.csv")

# analyte metadata (all standard targeted LC-MS/MS analytes in uremic-toxin panels)
META = {
 "TMAO": ("Trimethylamine N-oxide", "76.08", "amine oxide", "肠菌 TMA + 肝 FMO3"),
 "indoxyl_sulfate": ("3-Indoxyl sulfate (IS)", "212.0", "indole 硫酸酯", "色氨酸→吲哚→肝硫酸化"),
 "p_cresol_sulfate": ("p-Cresyl sulfate (PCS)", "187.0", "酚硫酸酯", "酪氨酸→对甲酚→硫酸化"),
 "hippurate": ("Hippuric acid", "180.1", "酰基甘氨酸", "多酚/苯甲酸→甘氨酸结合"),
 "imidazole_propionate": ("Imidazole propionate (ImP)", "141.1", "咪唑衍生物", "组氨酸 (菌 UrdA)"),
 "indolepropionate": ("Indole-3-propionate (IPA)", "190.1", "indole", "色氨酸 (Clostridium)"),
 "phenylacetylglutamine": ("Phenylacetylglutamine (PAG)", "265.1", "酰基谷氨酰胺", "苯丙氨酸→苯乙酸+谷氨酰胺"),
 "kynurenine": ("L-Kynurenine", "209.1", "氨基酸代谢物", "色氨酸 IDO/TDO 通路"),
 "indolelactate": ("Indole-3-lactate (ILA)", "206.1", "indole", "色氨酸 (Lactobacillus)"),
}

L2ivw = L2[L2["method"].str.contains("IVW", case=False, na=False)]
rows = []
for m in META:
    name, mz, cls, origin = META[m]
    s = L2ivw[L2ivw["metab"] == m]
    sig = s[s["p"] < 0.05]
    renal_sig = sig[sig["outcome"].isin(RENAL)]
    cvd_sig = sig[~sig["outcome"].isin(RENAL)]
    def fmt(d):
        return ";".join(f"{r.outcome}(b={r.b:+.3f},p={r.p:.2g})" for r in d.itertuples())
    g = L4[L4["metabolite"] == m]
    hubr = hub[hub.metabolite == m]
    rows.append({
        "metabolite": m,
        "analyte": name,
        "approx_MW": mz,
        "chem_class": cls,
        "biogenesis": origin,
        "LCMS_detectable": "Y",
        "causal_renal_outcomes": fmt(renal_sig) or "-",
        "causal_cvd_outcomes": fmt(cvd_sig) or "-",
        "n_L4_genes": int(hubr["n_genes_L4"].iloc[0]) if len(hubr) else 0,
        "n_CKM_overlap_genes": int(hubr["n_ckm_overlap"].iloc[0]) if len(hubr) else 0,
        "top_L4_genes": ";".join(g.sort_values("min_p")["gene_sym"].head(6)),
    })

panel = pd.DataFrame(rows)
panel["_n"] = panel["causal_renal_outcomes"].ne("-").astype(int) * 2 + panel["causal_cvd_outcomes"].ne("-").astype(int)
panel = panel.sort_values(["_n", "n_L4_genes"], ascending=False).drop(columns="_n")
panel.to_csv(f"{MED}/l4out/marker_panel.csv", index=False)
pd.set_option("display.width", 200)
print(panel[["analyte", "causal_renal_outcomes", "causal_cvd_outcomes", "n_L4_genes", "n_CKM_overlap_genes"]].to_string(index=False))
print(f"\nwrote marker_panel.csv ({len(panel)} analytes)")
