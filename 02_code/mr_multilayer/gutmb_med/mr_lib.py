#!/usr/bin/env python3
"""Two-sample MR estimators (no external MR package dependency).
All inputs are harmonised to the exposure effect allele:
  b_exp, se_exp : exposure (per-SNP) effect & SE
  b_out, se_out : outcome (per-SNP) effect & SE  (already sign-aligned to exposure EA)
Provides IVW (multiplicative random-effects), MR-Egger, weighted median, and
single-SNP Wald. Returns dict of estimates + heterogeneity + pleiotropy.
"""
import numpy as np
from scipy import stats


def _ivw(bx, by, sy):
    w = 1.0 / sy**2
    b = np.sum(w * bx * by) / np.sum(w * bx**2)
    # multiplicative random-effects SE
    resid = by - b * bx
    dof = len(bx) - 1
    se_fixed = np.sqrt(1.0 / np.sum(w * bx**2))
    if dof > 0:
        Q = np.sum(w * resid**2)
        phi = max(1.0, Q / dof)
        se = se_fixed * np.sqrt(phi)
        Qp = 1 - stats.chi2.cdf(Q, dof)
    else:
        se, Q, Qp = se_fixed, np.nan, np.nan
    p = 2 * stats.norm.sf(abs(b / se))
    return b, se, p, Q, Qp


def _egger(bx, by, sy):
    # weighted regression of by on bx with intercept; orient bx positive
    sign = np.sign(bx)
    bx2 = bx * sign
    by2 = by * sign
    w = 1.0 / sy**2
    X = np.column_stack([np.ones_like(bx2), bx2])
    W = np.diag(w)
    XtW = X.T @ W
    cov = np.linalg.inv(XtW @ X)
    coef = cov @ (XtW @ by2)
    resid = by2 - X @ coef
    dof = len(bx2) - 2
    if dof <= 0:
        return (np.nan,) * 6
    sigma2 = (resid @ (w * resid)) / dof
    cov = cov * max(1.0, sigma2)
    se = np.sqrt(np.diag(cov))
    b_slope, se_slope = coef[1], se[1]
    b_int, se_int = coef[0], se[0]
    p_slope = 2 * stats.t.sf(abs(b_slope / se_slope), dof)
    p_int = 2 * stats.t.sf(abs(b_int / se_int), dof)
    return b_slope, se_slope, p_slope, b_int, se_int, p_int


def _weighted_median(bx, by, sy, n_boot=1000, seed=12345):
    ratios = by / bx
    w = (bx**2) / (sy**2)

    def wm(vals, weights):
        order = np.argsort(vals)
        vals, weights = vals[order], weights[order]
        cw = np.cumsum(weights) - 0.5 * weights
        cw /= np.sum(weights)
        return np.interp(0.5, cw, vals)

    est = wm(ratios, w)
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot)
    m = len(bx)
    for i in range(n_boot):
        bxb = rng.normal(bx, 0)  # exposure treated as fixed
        byb = rng.normal(by, sy)
        boots[i] = wm(byb / bxb, (bxb**2) / (sy**2))
    se = np.std(boots)
    p = 2 * stats.norm.sf(abs(est / se)) if se > 0 else np.nan
    return est, se, p


def run_mr(bx, bxse, by, byse):
    """bx/by aligned to exposure effect allele. Returns dict."""
    bx = np.asarray(bx, float); bxse = np.asarray(bxse, float)
    by = np.asarray(by, float); byse = np.asarray(byse, float)
    ok = np.isfinite(bx) & np.isfinite(by) & np.isfinite(byse) & (byse > 0) & (bx != 0)
    bx, bxse, by, byse = bx[ok], bxse[ok], by[ok], byse[ok]
    n = len(bx)
    res = {"n_snp": n}
    if n == 0:
        return res
    if n == 1:
        b = by[0] / bx[0]
        se = abs(byse[0] / bx[0])
        res.update(method="wald", b_ivw=b, se_ivw=se,
                   p_ivw=2 * stats.norm.sf(abs(b / se)) if se > 0 else np.nan)
        return res
    b, se, p, Q, Qp = _ivw(bx, by, byse)
    res.update(method="ivw", b_ivw=b, se_ivw=se, p_ivw=p, Q=Q, Q_p=Qp)
    if n >= 3:
        es, ese, ep, ei, eise, eip = _egger(bx, by, byse)
        res.update(b_egger=es, se_egger=ese, p_egger=ep,
                   egger_intercept=ei, egger_intercept_se=eise, egger_intercept_p=eip)
        wm_b, wm_se, wm_p = _weighted_median(bx, by, byse)
        res.update(b_wmedian=wm_b, se_wmedian=wm_se, p_wmedian=wm_p)
    return res
