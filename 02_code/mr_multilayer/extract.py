#!/usr/bin/env python3
"""Phase 3 mediation MR — extraction pass.
Single streaming pass over each metabolite GWAS to (1) pull microbe-instrument
SNPs (step a: microbe->metabolite) and (2) build metabolite instruments
(p<5e-8, distance-pruned >500kb) for step b (metabolite->outcome).
Then one streaming pass over each outcome GWAS to pull metabolite-instrument SNPs.
"""
import gzip, os, pandas as pd, numpy as np

D = "/home/ubuntu/gutmb/med"; M = f"{D}/metab"; O = f"{D}/outcome"; OUT = f"{D}/out"
os.makedirs(OUT, exist_ok=True)

METAB = {  # acc -> short name
 "GCST90201333":"TMAO","GCST90202093":"indoxyl_sulfate","GCST90202185":"p_cresol_sulfate",
 "GCST90202074":"hippurate","GCST90201329":"imidazole_propionate","GCST90202129":"indolepropionate",
 "GCST90202201":"phenylacetylglutamine","GCST90202062":"kynurenine","GCST90202084":"indolelactate",
}
P_INST = 1e-5       # metabolite instrument threshold (suggestive, matches Phase 1 microbe IVs)
F_MIN = 10
PRUNE_KB = 500_000

inst = pd.read_csv(f"{OUT}/instruments.csv")
microbe_rs = set(inst["rsID"].astype(str))
print(f"microbe instrument rsIDs: {len(microbe_rs)}")

def prune(rows):
    # rows: list of dict with chr, bp, p ; greedy lowest-p, >500kb apart per chr
    rows = sorted(rows, key=lambda r: r["p"])
    kept, occ = [], {}
    for r in rows:
        c = r["chr"]
        if all(abs(r["bp"]-x) > PRUNE_KB for x in occ.get(c, [])):
            kept.append(r); occ.setdefault(c, []).append(r["bp"])
    return kept

all_metab_inst = []
step_a_rows = {}   # acc -> list of microbe-SNP assoc in this metabolite
for acc, name in METAB.items():
    path = f"{M}/{acc}.tsv.gz"
    a_rows, cand = [], []
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        ix = {c:h.index(c) for c in ["chromosome","base_pair_location","effect_allele",
              "other_allele","effect_allele_frequency","beta","standard_error","p_value","variant_id"]}
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= ix["variant_id"]:
                continue
            rs = p[ix["variant_id"]]
            try:
                pv = float(p[ix["p_value"]])
            except ValueError:
                continue
            in_microbe = rs in microbe_rs
            if not in_microbe and pv >= P_INST:
                continue
            try:
                rec = {"rsID":rs,"ea":p[ix["effect_allele"]].upper(),"oa":p[ix["other_allele"]].upper(),
                       "beta":float(p[ix["beta"]]),"se":float(p[ix["standard_error"]]),"p":pv,
                       "chr":int(p[ix["chromosome"]]),"bp":int(p[ix["base_pair_location"]])}
            except ValueError:
                continue
            if in_microbe:
                a_rows.append({"rsID":rs,"ea_out":rec["ea"],"oa_out":rec["oa"],
                               "beta_out":rec["beta"],"se_out":rec["se"],"p_out":rec["p"]})
            if pv < P_INST and rs.startswith("rs"):
                rec["F"] = (rec["beta"]/rec["se"])**2 if rec["se"]>0 else 0.0
                if rec["F"] > F_MIN:
                    cand.append(rec)
    # step a: microbe-SNP assoc in this metabolite (metabolite as "outcome")
    da = pd.DataFrame(a_rows).drop_duplicates("rsID")
    da.to_csv(f"{OUT}/a_{name}.csv", index=False)
    # metabolite instruments (pruned)
    kept = prune(cand)
    for r in kept:
        all_metab_inst.append({"metab":name,"rsID":r["rsID"],"chr":r["chr"],"bp":r["bp"],
                               "eff":r["ea"],"ref":r["oa"],"beta_exp":r["beta"],
                               "se_exp":r["se"],"p_exp":r["p"]})
    print(f"  {name}: step-a SNPs {len(da)}; metabolite IVs (pruned) {len(kept)}")

mi = pd.DataFrame(all_metab_inst)
mi.to_csv(f"{OUT}/metab_instruments.csv", index=False)
print(f"total metabolite IVs: {len(mi)}; unique rsIDs {mi['rsID'].nunique()}")

# ---- step b: extract metabolite-instrument SNPs from each outcome GWAS ----
metab_rs = set(mi["rsID"].astype(str))
OUTCOMES = {
 "eGFR":   (f"{O}/eGFR.raw", " ", {"rsid":"RSID","ea":"Allele1","oa":"Allele2","beta":"Effect","se":"StdErr","p":"P-value"}),
 "CAD":    (f"{O}/CAD.raw",  "\t",{"rsid":"markername","ea":"effect_allele","oa":"noneffect_allele","beta":"beta","se":"se_dgc","p":"p_dgc"}),
 "HF":     (f"{O}/HF.raw",   "\t",{"rsid":"SNP","ea":"A1","oa":"A2","beta":"b","se":"se","p":"p"}),
 "Stroke": (f"{O}/Stroke.raw","\t",{"rsid":"rsid","ea":"effect_allele","oa":"other_allele","beta":"beta","se":"standard_error","p":"p_value"}),
 "IgAN":   (f"{O}/IgAN.raw", "\t",{"rsid":"rsid","ea":"effect_allele","oa":"other_allele","beta":"beta","se":"standard_error","p":"p_value"}),
}
def opener(path):
    return gzip.open(path,"rt") if path.endswith((".gz",".raw")) and _is_gz(path) else open(path,"rt")
def _is_gz(path):
    with open(path,"rb") as fb: return fb.read(2)==b"\x1f\x8b"
def split(line, delim):
    return line.rstrip("\n").split("\t") if delim=="\t" else line.split()

for name,(path,delim,cm) in OUTCOMES.items():
    with opener(path) as f:
        h = split(f.readline(), delim)
        idx = {k:h.index(v) for k,v in cm.items()}
        rsi = idx["rsid"]; rows=[]
        for line in f:
            p = split(line, delim)
            if len(p)<=rsi: continue
            rs = p[rsi]
            if rs in metab_rs:
                try:
                    rows.append({"rsID":rs,"ea_out":p[idx["ea"]].upper(),"oa_out":p[idx["oa"]].upper(),
                                 "beta_out":float(p[idx["beta"]]),"se_out":float(p[idx["se"]]),
                                 "p_out":float(p[idx["p"]])})
                except ValueError: pass
    d = pd.DataFrame(rows).drop_duplicates("rsID")
    d.to_csv(f"{OUT}/b_{name}.csv", index=False)
    print(f"  outcome {name}: matched {len(d)}/{len(metab_rs)} metabolite IVs")
print("extraction done")
