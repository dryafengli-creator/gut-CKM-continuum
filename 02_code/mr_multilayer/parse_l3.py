#!/usr/bin/env python3
"""Parse harvested QJun L3 SMR bonf_heidi_sig.tsv files into a unified
gene/protein -> outcome causal table."""
import os, re, glob
import pandas as pd

ROOT = "/home/ubuntu/gutmb/med/qjun_harvest"
OUT = "/home/ubuntu/gutmb/med/l3out"
os.makedirs(OUT, exist_ok=True)

# dir name: v2_smr_{GWAS}_{PANEL}_{DATE}
pat = re.compile(r"v2_smr_(.+)_([A-Za-z0-9]+)_(\d{8})$")
# panels are camel tokens; split GWAS vs panel by known panel suffix list
PANELS = ["eQTLgen", "GTExKidneyCortex", "GTExHeartLV", "GTExHeartAA",
          "GTExArteryAorta", "GTExArteryCoronary", "GTExArteryTibial",
          "GTExWholeBlood", "NephQTL2Glom", "NephQTL2Tube", "deCODE", "UKBPPP",
          "GoDMC", "sQTLKidneyCortex", "sQTLHeartLV", "sQTLArteryAorta",
          "sQTLWholeBlood", "sQTLLiver", "edqtlKidneyCortex"]

def split_name(dirname):
    base = re.sub(r"^v2_(smr|full)_", "", dirname)
    m = re.match(r"(.+)_(\d{8})$", base)
    if not m:
        return None, None
    core = m.group(1)
    # panel is always the final underscore-delimited token (camelCase, no underscores)
    gwas, panel = core.rsplit("_", 1)
    return gwas, panel

rows = []
for f in glob.glob(os.path.join(ROOT, "**", "*_bonf_heidi_sig.tsv"), recursive=True):
    dirname = os.path.basename(os.path.dirname(f))
    gwas, panel = split_name(dirname)
    if gwas is None:
        continue
    try:
        df = pd.read_csv(f, sep="\t")
    except Exception:
        continue
    if df.empty:
        continue
    df["gwas"] = gwas
    df["panel"] = panel
    rows.append(df)

if not rows:
    raise SystemExit("no L3 rows parsed")
L3 = pd.concat(rows, ignore_index=True)
# normalise columns
keep = ["gwas", "panel", "Gene_Symbol", "probeID", "ProbeChr", "topSNP",
        "b_SMR", "se_SMR", "p_SMR", "p_HEIDI", "Bonf_Sig", "HEIDI_Pass",
        "b_GWAS", "se_GWAS", "p_GWAS", "Gene_Type"]
keep = [c for c in keep if c in L3.columns]
L3 = L3[keep].copy()
L3.to_csv(os.path.join(OUT, "l3_gene_outcome_all.csv"), index=False)

# map QJun GWAS tags -> our outcome tags (renal/CVD focus)
GWAS_MAP = {
    "eGFR_EA": "eGFR", "eGFR_trans": "eGFR", "eGFR_trans_Wuttke": "eGFR",
    "eGFRcys_trans": "eGFR",
    "CKD_EA": "CKD", "CKD_trans": "CKD", "FinnGen_CKD": "CKD",
    "BUN_EA": "BUN", "BUN_trans": "BUN",
    "UACR_EA": "UACR", "UACR_trans": "UACR",
    "FinnGen_DMNeph": "DKD",
    "FinnGen_CHD": "CAD", "FinnGen_CorAther": "CAD",
    "FinnGen_HF": "HF",
    "Stroke": "Stroke", "Stroke_Gigastroke": "Stroke",
    "AF_Nielsen": "AF",
    "FinnGen_T2D": "T2D",
    "FinnGen_HTN": "HTN", "SBP_Evangelou": "BP", "DBP_Evangelou": "BP",
    "PP_Evangelou": "BP",
}
L3["outcome"] = L3["gwas"].map(GWAS_MAP).fillna(L3["gwas"])

# tissue class
def tclass(p):
    pl = p.lower()
    if "kidney" in pl or "nephqtl" in pl:
        return "kidney"
    if "heart" in pl or "artery" in pl:
        return "cardiovascular"
    if p in ("deCODE", "UKBPPP"):
        return "plasma_protein"
    if p == "GoDMC":
        return "methylation"
    if p == "eQTLgen" or "WholeBlood" in p:
        return "blood"
    if "Liver" in p:
        return "liver"
    if pl.startswith("edqtl"):
        return "rna_editing"
    return "other"
L3["tissue_class"] = L3["panel"].apply(tclass)

L3.to_csv(os.path.join(OUT, "l3_gene_outcome_mapped.csv"), index=False)
print(f"L3 total sig gene-probe-outcome rows: {len(L3)}")
print(f"unique genes: {L3['Gene_Symbol'].nunique()}, outcomes: {sorted(L3['outcome'].unique())}")
print("\nby outcome x tissue_class:")
print(pd.crosstab(L3["outcome"], L3["tissue_class"]).to_string())

# kidney-tissue renal-outcome hits (highest priority for mediation)
renal = {"eGFR", "CKD", "BUN", "UACR", "DKD"}
kid = L3[(L3["tissue_class"] == "kidney") & (L3["outcome"].isin(renal))]
kid_genes = sorted(kid["Gene_Symbol"].dropna().unique())
print(f"\nkidney-tissue renal-outcome unique genes: {len(kid_genes)}")
kid.to_csv(os.path.join(OUT, "l3_kidney_renal.csv"), index=False)
with open(os.path.join(OUT, "l3_kidney_renal_genes.txt"), "w") as fh:
    fh.write("\n".join(kid_genes))
