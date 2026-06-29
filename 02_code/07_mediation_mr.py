#!/usr/bin/env python3
"""Phase 3 — two-step (product-of-coefficients) mediation MR.
 step a: microbe (exposure) -> metabolite (mediator)   [b_a]
 step b: metabolite (exposure) -> outcome              [b_b]
 total : microbe -> outcome  (Phase 1, b_c)
 indirect = b_a * b_b ; Sobel SE = sqrt(a^2*se_b^2 + b^2*se_a^2)
 proportion mediated = indirect / b_c
Methods per MR: Wald(1 IV)/IVW(>=2)+Egger+weighted-median(>=3), Cochran Q.
"""
import numpy as np, pandas as pd
from scipy import stats

OUT = "/home/ubuntu/gutmb/med/out"
COMP = {"A":"T","T":"A","C":"G","G":"C"}
PALIN = {frozenset(["A","T"]), frozenset(["C","G"])}
METABS = ["TMAO","indoxyl_sulfate","p_cresol_sulfate","hippurate","imidazole_propionate",
          "indolepropionate","phenylacetylglutamine","kynurenine","indolelactate"]
OUTCOMES = ["eGFR","IgAN","CAD","HF","Stroke"]

def harmonize(g, out):
    m = g.merge(out, on="rsID", how="inner")
    keep=[]
    for _,r in m.iterrows():
        e_eff,e_ref = r["eff"],r["ref"]; o_ea,o_oa = r["ea_out"],r["oa_out"]
        if frozenset([e_eff,e_ref]) in PALIN: continue
        b = r["beta_out"]
        if {o_ea,o_oa}=={e_eff,e_ref}:
            if o_ea!=e_eff: b=-b
        elif {COMP.get(o_ea),COMP.get(o_oa)}=={e_eff,e_ref}:
            if COMP.get(o_ea)!=e_eff: b=-b
        else: continue
        keep.append({"rsID":r["rsID"],"bx":r["beta_exp"],"sx":r["se_exp"],"by":b,"sy":r["se_out"]})
    return pd.DataFrame(keep)

def ivw(bx,by,sy):
    w=1.0/sy**2; b=np.sum(w*bx*by)/np.sum(w*bx**2)
    se_f=np.sqrt(1.0/np.sum(w*bx**2)); resid=by-b*bx; Q=np.sum(w*resid**2)
    dfree=len(bx)-1; Qp=stats.chi2.sf(Q,dfree) if dfree>0 else np.nan
    phi=max(1.0,Q/dfree) if dfree>0 else 1.0; se=se_f*np.sqrt(phi)
    z=b/se; p=2*stats.norm.sf(abs(z)); return b,se,p,Q,Qp

def egger(bx,by,sy):
    w=1.0/sy**2; X=np.column_stack([np.ones_like(bx),bx]); W=np.diag(w)
    try: cov=np.linalg.inv(X.T@W@X)
    except np.linalg.LinAlgError: return (np.nan,)*6
    coef=cov@(X.T@W@by); resid=by-X@coef; dfree=len(bx)-2
    if dfree<=0: return (coef[1],np.nan,np.nan,coef[0],np.nan,np.nan)
    sig2=(resid@W@resid)/dfree; se=np.sqrt(np.diag(cov)*sig2)
    return coef[1],se[1],2*stats.t.sf(abs(coef[1]/se[1]),dfree),coef[0],se[0],2*stats.t.sf(abs(coef[0]/se[0]),dfree)

def wmed(bx,by,sy,nboot=1000,seed=0):
    ratios=by/bx; w=(bx**2)/(sy**2)
    def f(v,wt):
        o=np.argsort(v); v,wt=v[o],wt[o]; cum=np.cumsum(wt)-0.5*wt; cum/=np.sum(wt)
        return np.interp(0.5,cum,v)
    est=f(ratios,w); rng=np.random.default_rng(seed)
    boots=[f(rng.normal(by,sy)/bx,w) for _ in range(nboot)]
    se=np.std(boots); p=2*stats.norm.sf(abs(est/se)) if se>0 else np.nan
    return est,se,p

def bh_fdr(p):
    p=np.asarray(p); n=len(p); order=np.argsort(p); ranked=np.empty(n); ranked[order]=np.arange(1,n+1)
    q=p*n/ranked; qs=q[order]
    for i in range(n-2,-1,-1): qs[i]=min(qs[i],qs[i+1])
    out=np.empty(n); out[order]=np.clip(qs,0,1); return out

def run_mr(exp, out_df):
    """exp grouped already; returns dict of summary stats for one exposure->one outcome."""
    h=harmonize(exp,out_df); n=len(h)
    if n<1: return None
    bx,by,sy=h["bx"].values,h["by"].values,h["sy"].values
    row={"n_iv":n}
    if n==1:
        b=by[0]/bx[0]; se=abs(sy[0]/bx[0]); p=2*stats.norm.sf(abs(b/se))
        row.update({"method":"Wald","b":b,"se":se,"p":p,"Q":np.nan,"Qp":np.nan,
                    "egger_intercept":np.nan,"egger_intercept_p":np.nan,"wm_p":np.nan})
    else:
        b,se,p,Q,Qp=ivw(bx,by,sy); row.update({"method":"IVW","b":b,"se":se,"p":p,"Q":Q,"Qp":Qp})
        if n>=3:
            sl,sse,sp,inter,ise,ip=egger(bx,by,sy); wb,wse,wp=wmed(bx,by,sy)
            row.update({"egger_b":sl,"egger_p":sp,"egger_intercept":inter,"egger_intercept_p":ip,"wm_b":wb,"wm_p":wp})
        else:
            row.update({"egger_intercept":np.nan,"egger_intercept_p":np.nan,"wm_p":np.nan})
    return row

# ---------- STEP A: microbe -> metabolite ----------
inst=pd.read_csv(f"{OUT}/instruments.csv"); inst["rsID"]=inst["rsID"].astype(str)
a_res=[]
for metab in METABS:
    od=pd.read_csv(f"{OUT}/a_{metab}.csv"); od["rsID"]=od["rsID"].astype(str)
    for taxon,g in inst.groupby("taxon"):
        r=run_mr(g,od)
        if r: r.update({"taxon":taxon,"metab":metab}); a_res.append(r)
A=pd.DataFrame(a_res)
A["fdr"]=np.nan
for metab,gi in A.groupby("metab"):
    m=gi["p"].notna(); A.loc[gi.index[m.values],"fdr"]=bh_fdr(gi.loc[m,"p"].values)
A.to_csv(f"{OUT}/mr_a_microbe_metab.csv",index=False)
print(f"STEP A: {len(A)} taxon-metab pairs; p<0.05: {(A['p']<0.05).sum()}; FDR<0.05: {(A['fdr']<0.05).sum()}")

# ---------- STEP B: metabolite -> outcome ----------
mi=pd.read_csv(f"{OUT}/metab_instruments.csv"); mi["rsID"]=mi["rsID"].astype(str)
b_res=[]
for outcome in OUTCOMES:
    od=pd.read_csv(f"{OUT}/b_{outcome}.csv"); od["rsID"]=od["rsID"].astype(str)
    if od.empty: continue
    for metab,g in mi.groupby("metab"):
        r=run_mr(g,od)
        if r: r.update({"metab":metab,"outcome":outcome}); b_res.append(r)
B=pd.DataFrame(b_res)
B["fdr"]=np.nan
for outcome,gi in B.groupby("outcome"):
    m=gi["p"].notna(); B.loc[gi.index[m.values],"fdr"]=bh_fdr(gi.loc[m,"p"].values)
B.to_csv(f"{OUT}/mr_b_metab_outcome.csv",index=False)
print(f"STEP B: {len(B)} metab-outcome pairs; p<0.05: {(B['p']<0.05).sum()}; FDR<0.05: {(B['fdr']<0.05).sum()}")

# ---------- MEDIATION ----------
C=pd.read_csv(f"{OUT}/mr_all_phase1.csv")  # total effect microbe->outcome
C=C[["taxon","outcome","n_iv","b","se","p","fdr"]].rename(columns={"n_iv":"n_iv_c","b":"b_c","se":"se_c","p":"p_c","fdr":"fdr_c"})
a=A[["taxon","metab","n_iv","b","se","p","fdr"]].rename(columns={"n_iv":"n_iv_a","b":"b_a","se":"se_a","p":"p_a","fdr":"fdr_a"})
b=B[["metab","outcome","n_iv","b","se","p","fdr"]].rename(columns={"n_iv":"n_iv_b","b":"b_b","se":"se_b","p":"p_b","fdr":"fdr_b"})
med=a.merge(b,on="metab").merge(C,on=["taxon","outcome"])
med["indirect"]=med["b_a"]*med["b_b"]
med["se_indirect"]=np.sqrt(med["b_a"]**2*med["se_b"]**2 + med["b_b"]**2*med["se_a"]**2)
med["z_sobel"]=med["indirect"]/med["se_indirect"]
med["p_sobel"]=2*stats.norm.sf(np.abs(med["z_sobel"]))
med["prop_mediated"]=med["indirect"]/med["b_c"]
med=med.sort_values("p_sobel")
med.to_csv(f"{OUT}/mediation_all.csv",index=False)

sig=med[(med["p_a"]<0.05)&(med["p_b"]<0.05)&(med["p_sobel"]<0.05)&(med["p_c"]<0.05)].copy()
# coherent: indirect same sign as total effect, prop in (0,1]
sig["coherent"]=(np.sign(sig["indirect"])==np.sign(sig["b_c"]))&(sig["prop_mediated"]>0)&(sig["prop_mediated"]<=1.5)
sig.to_csv(f"{OUT}/mediation_sig.csv",index=False)
print(f"\nMEDIATION: {len(med)} triplets tested")
print(f"  significant (a,b,sobel,total all p<0.05): {len(sig)}")
print(f"  coherent (sign-consistent, 0<prop<=1.5): {sig['coherent'].sum()}")
if len(sig):
    cols=["taxon","metab","outcome","b_a","p_a","b_b","p_b","b_c","indirect","p_sobel","prop_mediated","coherent"]
    print(sig[cols].head(25).to_string(index=False))
