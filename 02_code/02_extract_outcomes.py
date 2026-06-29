#!/usr/bin/env python3
"""Step 2: extract instrument SNP associations from each outcome GWAS (single streaming pass)."""
import gzip, csv, pandas as pd, os

OUT = "/home/ubuntu/work/out"; GW = "/home/ubuntu/work/gwas"
inst = pd.read_csv(f"{OUT}/instruments.csv")
rsset = set(inst["rsID"].astype(str))
print("instrument rsIDs:", len(rsset))

# (path, delimiter, colmap) ; colmap keys: rsid, ea, oa, beta, se, p
OUTCOMES = {
 "eGFR":   (f"{GW}/eGFR_GCST008059.txt.gz", None,
            {"rsid":"RSID","ea":"Allele1","oa":"Allele2","beta":"Effect","se":"StdErr","p":"P-value"}),
 "IgAN":   (f"{GW}/IgAN_harmonised.tsv.gz", "\t",
            {"rsid":"rsid","ea":"effect_allele","oa":"other_allele","beta":"beta","se":"standard_error","p":"p_value"}),
 "CAD":    (f"{GW}/CAD_GCST003116.h.tsv.gz", "\t",
            {"rsid":"hm_rsid","ea":"hm_effect_allele","oa":"hm_other_allele","beta":"hm_beta","se":"standard_error","p":"p_value"}),
 "HF":     (f"{GW}/HF_GCST009541.h.tsv.gz", "\t",
            {"rsid":"hm_rsid","ea":"hm_effect_allele","oa":"hm_other_allele","beta":"hm_beta","se":"standard_error","p":"p_value"}),
 "Stroke": (f"{GW}/STROKE_GCST90104539.h.tsv.gz", "\t",
            {"rsid":"rsid","ea":"effect_allele","oa":"other_allele","beta":"beta","se":"standard_error","p":"p_value"}),
}

def split_line(line, delim):
    return line.rstrip("\n").split("\t") if delim == "\t" else line.split()

for name, (path, delim, cm) in OUTCOMES.items():
    if not os.path.exists(path):
        print(f"  !! missing {path}"); continue
    with gzip.open(path, "rt") as f:
        header = split_line(f.readline(), delim)
        idx = {k: header.index(v) for k, v in cm.items()}
        rsi = idx["rsid"]
        rows = []
        for line in f:
            parts = split_line(line, delim)
            if len(parts) <= rsi:
                continue
            rs = parts[rsi]
            if rs in rsset:
                try:
                    rows.append({"rsID": rs,
                                 "ea_out": parts[idx["ea"]].upper(),
                                 "oa_out": parts[idx["oa"]].upper(),
                                 "beta_out": parts[idx["beta"]],
                                 "se_out": parts[idx["se"]],
                                 "p_out": parts[idx["p"]]})
                except Exception:
                    pass
    d = pd.DataFrame(rows).drop_duplicates("rsID")
    for c in ["beta_out","se_out","p_out"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=["beta_out","se_out"])
    d.to_csv(f"{OUT}/outcome_{name}.csv", index=False)
    print(f"  {name}: matched {len(d)} / {len(rsset)} instruments")
print("done extracting outcomes")
