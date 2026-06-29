#!/usr/bin/env python3
"""Single streaming pass over ONE metabolite GWAS (EUR harmonised .h.tsv.gz).
Produces, in one read:
  out/a_<name>.csv          : microbe-instrument SNP rows (L1 microbe->metabolite)
  out/metab_inst_<name>.csv : metabolite instruments p<5e-8, F>10, 500kb-pruned (L2)
  ma/<name>.ma              : genome-wide .ma for SMR (L4) [SNP A1 A2 freq b se p N]
Usage: extract_one_metab.py <accession>
"""
import gzip, os, sys, csv, pandas as pd

WD   = "/share/home/fsby1lyf/gutmb_med"
GDIR = f"{WD}/metab_gwas_eur"
OUT  = f"{WD}/out"
MA   = f"{WD}/ma"
os.makedirs(OUT, exist_ok=True); os.makedirs(MA, exist_ok=True)

P_INST   = 5e-8
F_MIN    = 10
PRUNE_KB = 500_000

acc = sys.argv[1]
cand = pd.read_csv(f"{WD}/metab_candidates.csv")
row = cand[cand["accession"] == acc]
if row.empty:
    sys.exit(f"accession {acc} not in candidates")
name = acc  # use accession as stable key; trait kept in candidates csv
N = int(round(float(row.iloc[0]["n_european"])))

inst = pd.read_csv(f"{OUT}/instruments.csv")
microbe_rs = set(inst["rsID"].astype(str))

path = f"{GDIR}/{acc}.h.tsv.gz"
if not os.path.exists(path) or os.path.getsize(path) < 1_000_000:
    print(f"{acc}: missing/truncated GWAS, skip"); sys.exit(0)
a_rows, cand_iv = [], []
ma_path = f"{MA}/{acc}.ma"
with gzip.open(path, "rt") as f, open(ma_path, "w") as mf:
    mf.write("SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n")
    h = f.readline().rstrip("\n").split("\t")
    ix = {c: h.index(c) for c in ["chromosome", "base_pair_location", "effect_allele",
          "other_allele", "effect_allele_frequency", "beta", "standard_error",
          "p_value", "rsid"]}
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) <= ix["rsid"]:
            continue
        rs = p[ix["rsid"]]
        if not rs.startswith("rs"):
            continue
        try:
            beta = float(p[ix["beta"]]); se = float(p[ix["standard_error"]])
            pv = float(p[ix["p_value"]]); eaf = float(p[ix["effect_allele_frequency"]])
        except ValueError:
            continue
        ea = p[ix["effect_allele"]].upper(); oa = p[ix["other_allele"]].upper()
        mf.write(f"{rs}\t{ea}\t{oa}\t{eaf:.6g}\t{beta:.6g}\t{se:.6g}\t{pv:.6g}\t{N}\n")
        if rs in microbe_rs:
            a_rows.append({"rsID": rs, "ea_out": ea, "oa_out": oa,
                           "beta_out": beta, "se_out": se, "p_out": pv})
        if pv < P_INST and se > 0:
            try:
                c = int(p[ix["chromosome"]]); bp = int(p[ix["base_pair_location"]])
            except ValueError:
                continue
            F = (beta / se) ** 2
            if F > F_MIN:
                cand_iv.append({"rsID": rs, "chr": c, "bp": bp, "eff": ea, "ref": oa,
                                "eaf": eaf, "beta_exp": beta, "se_exp": se,
                                "p_exp": pv, "F": F})

a_cols = ["rsID", "ea_out", "oa_out", "beta_out", "se_out", "p_out"]
pd.DataFrame(a_rows, columns=a_cols).drop_duplicates("rsID").to_csv(f"{OUT}/a_{acc}.csv", index=False)

# distance prune metabolite instruments
cand_iv.sort(key=lambda r: r["p_exp"])
kept, occ = [], {}
for r in cand_iv:
    c = r["chr"]
    if all(abs(r["bp"] - x) > PRUNE_KB for x in occ.get(c, [])):
        kept.append(r); occ.setdefault(c, []).append(r["bp"])
for r in kept:
    r["metab"] = acc
iv_cols = ["rsID", "chr", "bp", "eff", "ref", "eaf", "beta_exp", "se_exp", "p_exp", "F", "metab"]
pd.DataFrame(kept, columns=iv_cols).to_csv(f"{OUT}/metab_inst_{acc}.csv", index=False)
print(f"{acc} N={N}: a_rows={len(a_rows)} metab_IVs={len(kept)} ma={ma_path}")
