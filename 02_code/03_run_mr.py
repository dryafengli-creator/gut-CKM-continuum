#!/usr/bin/env python3
"""Step 3: harmonize + two-sample MR for each taxon x outcome.
Methods: Wald/IVW(fixed+random), MR-Egger (intercept=pleiotropy), weighted median,
Cochran's Q. BH-FDR across taxa per outcome."""
import numpy as np, pandas as pd
from scipy import stats

OUT = "/home/ubuntu/work/out"
BINARY = {"IgAN", "CAD", "HF", "Stroke"}   # eGFR continuous
COMPLEMENT = {"A":"T","T":"A","C":"G","G":"C"}
PALINDROMIC = {frozenset(["A","T"]), frozenset(["C","G"])}

inst = pd.read_csv(f"{OUT}/instruments.csv")
inst["rsID"] = inst["rsID"].astype(str)

def harmonize(g, out):
    m = g.merge(out, on="rsID", how="inner").copy()
    keep = []
    for _, r in m.iterrows():
        e_eff, e_ref = r["eff"], r["ref"]
        o_ea, o_oa = r["ea_out"], r["oa_out"]
        if frozenset([e_eff, e_ref]) in PALINDROMIC:   # drop ambiguous palindromes
            continue
        b_out = r["beta_out"]
        if {o_ea, o_oa} == {e_eff, e_ref}:
            if o_ea == e_eff:
                pass
            else:
                b_out = -b_out
        elif {COMPLEMENT.get(o_ea), COMPLEMENT.get(o_oa)} == {e_eff, e_ref}:  # strand flip
            if COMPLEMENT.get(o_ea) == e_eff:
                pass
            else:
                b_out = -b_out
        else:
            continue
        keep.append({"rsID": r["rsID"], "bx": r["beta_exp"], "sx": r["se_exp"],
                     "by": b_out, "sy": r["se_out"]})
    return pd.DataFrame(keep)

def ivw(bx, by, sy):
    w = 1.0 / sy**2
    b = np.sum(w * bx * by) / np.sum(w * bx**2)
    se_fixed = np.sqrt(1.0 / np.sum(w * bx**2))
    # Cochran Q
    resid = by - b * bx
    Q = np.sum(w * resid**2)
    dfree = len(bx) - 1
    Qp = stats.chi2.sf(Q, dfree) if dfree > 0 else np.nan
    phi = max(1.0, Q / dfree) if dfree > 0 else 1.0
    se_random = se_fixed * np.sqrt(phi)
    se = se_random
    z = b / se
    p = 2 * stats.norm.sf(abs(z))
    return b, se, p, Q, Qp

def egger(bx, by, sy):
    w = 1.0 / sy**2
    X = np.column_stack([np.ones_like(bx), bx])
    W = np.diag(w)
    XtWX = X.T @ W @ X
    try:
        cov = np.linalg.inv(XtWX)
    except np.linalg.LinAlgError:
        return (np.nan,)*6
    coef = cov @ (X.T @ W @ by)
    resid = by - X @ coef
    dfree = len(bx) - 2
    if dfree <= 0:
        return (coef[1], np.nan, np.nan, coef[0], np.nan, np.nan)
    sigma2 = (resid @ W @ resid) / dfree
    se = np.sqrt(np.diag(cov) * sigma2)
    slope, se_slope = coef[1], se[1]
    inter, se_inter = coef[0], se[0]
    p_slope = 2 * stats.t.sf(abs(slope/se_slope), dfree)
    p_inter = 2 * stats.t.sf(abs(inter/se_inter), dfree)
    return slope, se_slope, p_slope, inter, se_inter, p_inter

def weighted_median(bx, by, sy, nboot=1000, seed=0):
    ratios = by / bx
    w = (bx**2) / (sy**2)
    def wmed(vals, weights):
        order = np.argsort(vals)
        vals, weights = vals[order], weights[order]
        cum = np.cumsum(weights) - 0.5 * weights
        cum /= np.sum(weights)
        return np.interp(0.5, cum, vals)
    est = wmed(ratios, w)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(nboot):
        by_b = rng.normal(by, sy)
        boots.append(wmed(by_b / bx, w))
    se = np.std(boots)
    p = 2 * stats.norm.sf(abs(est/se)) if se > 0 else np.nan
    return est, se, p

def run_outcome(name):
    out = pd.read_csv(f"{OUT}/outcome_{name}.csv")
    out["rsID"] = out["rsID"].astype(str)
    res = []
    for taxon, g in inst.groupby("taxon"):
        h = harmonize(g, out)
        n = len(h)
        if n < 1:
            continue
        bx, by, sy = h["bx"].values, h["by"].values, h["sy"].values
        row = {"taxon": taxon, "outcome": name, "n_iv": n}
        if n == 1:
            b = by[0]/bx[0]; se = abs(sy[0]/bx[0]); p = 2*stats.norm.sf(abs(b/se))
            row.update({"method":"Wald","b":b,"se":se,"p":p,"Q":np.nan,"Qp":np.nan,
                        "egger_intercept":np.nan,"egger_intercept_p":np.nan,"wm_p":np.nan})
        else:
            b, se, p, Q, Qp = ivw(bx, by, sy)
            row.update({"method":"IVW","b":b,"se":se,"p":p,"Q":Q,"Qp":Qp})
            if n >= 3:
                sl, sse, sp, inter, ise, ip = egger(bx, by, sy)
                wm_b, wm_se, wm_p = weighted_median(bx, by, sy)
                row.update({"egger_b":sl,"egger_p":sp,"egger_intercept":inter,
                            "egger_intercept_p":ip,"wm_b":wm_b,"wm_p":wm_p})
            else:
                row.update({"egger_intercept":np.nan,"egger_intercept_p":np.nan,"wm_p":np.nan})
        res.append(row)
    d = pd.DataFrame(res)
    d["fdr"] = np.nan
    mask = d["p"].notna()
    d.loc[mask, "fdr"] = bh_fdr(d.loc[mask, "p"].values)
    if name in BINARY:
        d["OR"] = np.exp(d["b"]); d["OR_l"] = np.exp(d["b"]-1.96*d["se"]); d["OR_u"] = np.exp(d["b"]+1.96*d["se"])
    d.to_csv(f"{OUT}/mr_{name}.csv", index=False)
    sig = d[(d["p"]<0.05)]
    print(f"[{name}] taxa tested {len(d)}; p<0.05: {len(sig)}; FDR<0.05: {(d['fdr']<0.05).sum()}")
    return d

def bh_fdr(p):
    p = np.asarray(p); n = len(p); order = np.argsort(p)
    ranked = np.empty(n); ranked[order] = (np.arange(1, n+1))
    q = p * n / ranked
    # enforce monotonicity
    q_sorted = q[order]
    for i in range(n-2, -1, -1):
        q_sorted[i] = min(q_sorted[i], q_sorted[i+1])
    out = np.empty(n); out[order] = np.clip(q_sorted, 0, 1)
    return out

if __name__ == "__main__":
    alld = []
    for name in ["eGFR","IgAN","CAD","HF","Stroke"]:
        alld.append(run_outcome(name))
    comb = pd.concat(alld, ignore_index=True)
    comb.to_csv(f"{OUT}/mr_all.csv", index=False)
    # robust hits: IVW p<0.05, FDR<0.05, no Egger pleiotropy (intercept p>0.05), >=3 IVs
    robust = comb[(comb["n_iv"]>=3) & (comb["p"]<0.05) & (comb["fdr"]<0.05) &
                  ((comb["egger_intercept_p"].isna()) | (comb["egger_intercept_p"]>0.05))]
    robust.to_csv(f"{OUT}/mr_robust.csv", index=False)
    print(f"\nTOTAL robust (FDR<0.05, >=3 IV, no pleiotropy): {len(robust)}")
    print(robust.groupby("outcome").size())
