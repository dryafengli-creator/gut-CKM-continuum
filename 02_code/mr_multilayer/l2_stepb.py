#!/usr/bin/env python3
"""L2: metabolite -> outcome step-b MR using QJun cleaned .ma outcome GWAS.
Runs ON xiyou (qjb home) reading ~/QJun/data/00_shared/gwas_ma/*.ma.
Extracts metabolite-instrument SNPs from each outcome, harmonises, runs MR.
"""
import os, csv, math
import numpy as np
import pandas as pd
from scipy import stats

HOME = os.path.expanduser("~")
MED = os.path.join(HOME, "gutmb_med")
MA_DIR = os.path.join(HOME, "QJun/data/00_shared/gwas_ma")
OUT = os.path.join(MED, "out")
os.makedirs(OUT, exist_ok=True)

# outcome tag -> .ma filename
OUTCOMES = {
    "eGFR":   "eGFR_EA_Stanzick2021.ma",
    "CKD":    "CKD_EA_Wuttke2019.ma",
    "BUN":    "BUN_EA_Wuttke2019.ma",
    "UACR":   "UACR_EA_Teumer2019.ma",
    "DKD":    "finngen_R12_DM_NEPHROPATHY.ma",
    "CAD":    "finngen_R12_I9_CHD.ma",
    "HF":     "finngen_R12_I9_HEARTFAIL.ma",
    "Stroke": "Stroke_GIGASTROKE2022.ma",
    "AF":     "AF_Nielsen2018.ma",
    "T2D":    "finngen_R12_T2D.ma",
}

inst = pd.read_csv(os.path.join(MED, "metab_instruments.csv"))
inst["rsID"] = inst["rsID"].astype(str)
rs_set = set(inst["rsID"])
print(f"metab instruments: {len(inst)} rows, {inst['metab'].nunique()} metabolites, {len(rs_set)} unique rsID")

def extract_ma(tag, fn):
    """stream .ma, keep rows whose SNP in rs_set."""
    path = os.path.join(MA_DIR, fn)
    rows = []
    with open(path) as f:
        header = f.readline().split()
        idx = {c: i for i, c in enumerate(header)}
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[idx["SNP"]] in rs_set:
                rows.append((p[idx["SNP"]], p[idx["A1"]], p[idx["A2"]],
                             p[idx["freq"]], p[idx["b"]], p[idx["se"]],
                             p[idx["p"]], p[idx["N"]]))
    df = pd.DataFrame(rows, columns=["rsID", "A1", "A2", "freq", "b", "se", "p", "N"])
    for c in ["freq", "b", "se", "p", "N"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df.to_csv(os.path.join(OUT, f"b_{tag}.csv"), index=False)
    return df

def harmonise(sub, odf):
    """align outcome beta to metabolite effect allele. sub: instrument rows for one metab."""
    m = sub.merge(odf, on="rsID", suffixes=("", "_o"))
    keep = []
    for _, r in m.iterrows():
        eff, ref = r["eff"].upper(), r["ref"].upper()
        a1, a2 = str(r["A1"]).upper(), str(r["A2"]).upper()
        b_o, se_o = r["b"], r["se"]
        if a1 == eff and a2 == ref:
            bo = b_o
        elif a1 == ref and a2 == eff:
            bo = -b_o
        else:
            continue  # allele mismatch
        if not (np.isfinite(bo) and np.isfinite(se_o) and se_o > 0):
            continue
        keep.append((r["beta_exp"], r["se_exp"], bo, se_o))
    return np.array(keep, dtype=float) if keep else np.empty((0, 4))

def ivw(bx, by, sy):
    w = 1.0 / sy**2
    b = np.sum(w * bx * by) / np.sum(w * bx**2)
    se = math.sqrt(1.0 / np.sum(w * bx**2))
    z = b / se
    return b, se, 2 * stats.norm.sf(abs(z))

def egger(bx, by, sy):
    w = 1.0 / sy**2
    X = np.column_stack([np.ones_like(bx), bx])
    W = np.diag(w)
    XtW = X.T @ W
    beta = np.linalg.solve(XtW @ X, XtW @ by)
    resid = by - X @ beta
    dof = len(bx) - 2
    sigma2 = (resid**2 * w).sum() / dof
    cov = sigma2 * np.linalg.inv(XtW @ X)
    se_slope = math.sqrt(cov[1, 1])
    se_int = math.sqrt(cov[0, 0])
    z = beta[1] / se_slope
    zi = beta[0] / se_int
    return beta[1], se_slope, 2 * stats.t.sf(abs(z), dof), beta[0], 2 * stats.t.sf(abs(zi), dof)

def wmedian(bx, by, sy, nboot=1000):
    ratio = by / bx
    w = (bx**2) / (sy**2)
    def wmed(vals, ws):
        order = np.argsort(vals)
        v, c = vals[order], ws[order]
        cum = np.cumsum(c) - 0.5 * c
        cum /= np.sum(c)
        return np.interp(0.5, cum, v)
    est = wmed(ratio, w)
    boots = []
    rng = np.random.default_rng(42)
    for _ in range(nboot):
        bx_b = rng.normal(bx, 1e-9)
        by_b = rng.normal(by, sy)
        boots.append(wmed(by_b / bx_b, w))
    se = np.std(boots)
    z = est / se
    return est, se, 2 * stats.norm.sf(abs(z))

def cochran_q(bx, by, sy, b_ivw):
    w = 1.0 / sy**2
    q = np.sum(w * (by - b_ivw * bx)**2)
    dof = len(bx) - 1
    return q, dof, stats.chi2.sf(q, dof) if dof > 0 else np.nan

results = []
odata = {}
for tag, fn in OUTCOMES.items():
    odf = extract_ma(tag, fn)
    odata[tag] = odf
    print(f"{tag}: {len(odf)} SNPs matched in outcome")

for tag in OUTCOMES:
    odf = odata[tag]
    for metab, sub in inst.groupby("metab"):
        H = harmonise(sub, odf)
        n = len(H)
        if n == 0:
            continue
        bx, sx, by, sy = H[:, 0], H[:, 1], H[:, 2], H[:, 3]
        row = {"metab": metab, "outcome": tag, "nsnp": n}
        if n == 1:
            b = by[0] / bx[0]
            se = abs(sy[0] / bx[0])
            z = b / se
            row.update(method="Wald", b=b, se=se, p=2 * stats.norm.sf(abs(z)))
        else:
            b, se, p = ivw(bx, by, sy)
            row.update(method="IVW", b=b, se=se, p=p)
            q, qd, qp = cochran_q(bx, by, sy, b)
            row.update(Q=q, Q_df=qd, Q_p=qp)
            if n >= 3:
                eb, ese, ep, ei, eip = egger(bx, by, sy)
                row.update(egger_b=eb, egger_se=ese, egger_p=ep,
                           egger_intercept=ei, egger_intercept_p=eip)
                wb, wse, wp = wmedian(bx, by, sy)
                row.update(wmed_b=wb, wmed_se=wse, wmed_p=wp)
        results.append(row)

res = pd.DataFrame(results)
# BH-FDR per outcome on primary p
res["fdr_outcome"] = np.nan
for tag, g in res.groupby("outcome"):
    pv = g["p"].values
    order = np.argsort(pv)
    m = len(pv)
    fdr = np.empty(m)
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        i = order[rank]
        val = pv[i] * m / (rank + 1)
        prev = min(prev, val)
        fdr[i] = prev
    res.loc[g.index, "fdr_outcome"] = fdr
res = res.sort_values(["outcome", "p"])
res.to_csv(os.path.join(OUT, "mr_b_metab_outcome.csv"), index=False)
print(f"\nstep-b: {len(res)} (metab,outcome) pairs")
print(f"nominal p<0.05: {(res['p']<0.05).sum()}")
print(res[res["p"] < 0.05][["metab", "outcome", "method", "nsnp", "b", "se", "p", "fdr_outcome"]].to_string(index=False))
