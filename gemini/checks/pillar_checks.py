"""Quick data checks of Gemini's referee objections to the paper pillar
(gemini/logs/d_pillar_critique.md). Writes gemini/results/pillar_checks.csv.

Pillar: at fixed luminosity, metal-poor Galactic LPVs show LSPs more often.
Main sample reproduces stage 1: Gaia DR4 LPV score>=3, d<3 kpc, -5<M_RP<-1,
no MC / ellipsoidal / bulge, XGBoost [M/H].
"""
import math, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402

OUT = ROOT / "gemini" / "results"
AKS_A0 = 0.078
rows = []


def beta(d, y="lsp_dom", lum="M_RP", step=0.25, covs=(), mh="mh_xgboost", tag="", obj=""):
    d = d.dropna(subset=[lum, mh, *covs])
    k = np.digitize(d[lum], np.arange(d[lum].min(), d[lum].max(), step))
    cats = sorted(set(k))
    X = np.column_stack([np.ones(len(d))] + [(k == c).astype(float) for c in cats[1:]]
                        + [d[mh].to_numpy(float), d["phot_g_mean_mag"] - 10,
                           np.log10(d["phot_g_n_obs"].clip(1)) - 2.8]
                        + [d[c].to_numpy(float) for c in covs])
    off = len(cats)
    b, se = logistic_irls(X, d[y].astype(float))
    r = dict(objection=obj, test=tag, n=len(d), n_lsp=int(d[y].sum()), beta=b[off], se=se[off])
    rows.append(r)
    print(f"{obj:5s} {tag:55s} n={len(d):6d} lsp={r['n_lsp']:5d}  beta={b[off]:+.2f} ± {se[off]:.2f}")
    return r


def note(obj, tag, **kw):
    rows.append(dict(objection=obj, test=tag, **kw))
    print(f"{obj:5s} {tag:55s} " + "  ".join(f"{k}={v:.3g}" if isinstance(v, float) else f"{k}={v}" for k, v in kw.items()))


def main():
    s = pd.read_parquet(ROOT / "data" / "stage3_stars.parquet")
    s["ell"] = s["ell"].astype(bool)
    d = s[(~s.mc) & (~s.ell) & (~s.bulge) & (s.dist_pc < 3000) & s.M_RP.between(-5, -1)
          & np.isfinite(s.mh_xgboost)].copy()
    a0 = d.A0_map.fillna(0)
    d["M_Ks"] = d.k_m_2mass - AKS_A0 * a0 + 5 * np.log10(d.parallax / 100)
    d["JK0"] = (d.j_m_2mass - d.k_m_2mass) - (0.282 - 0.078) * 0.0 * a0  # J-K kept raw (A_J-A_K small within 3 kpc)
    main_band = d.M_RP.between(-3.8, -2)

    beta(d, tag="baseline, all L", obj="base")
    beta(d[main_band], tag="baseline, main band -3.8<M_RP<-2", obj="base")

    # --- Obj1: long LSP periods of metal-rich stars truncated by the DR4 baseline
    lsp = d[d.lsp_dom & main_band]
    for lo, hi in [(-2, -0.75), (-0.75, -0.5), (-0.5, -0.25), (-0.25, 0), (0, 0.25), (0.25, 1)]:
        p = lsp[lsp.mh_xgboost.between(lo, hi)].p_dom
        if len(p) < 20:
            continue
        lp = np.log10(p)
        tail = 1 - 0.5 * (1 + math.erf((np.log10(1300) - lp.mean()) / (lp.std() * np.sqrt(2))))
        note("Obj1", f"P_LSP dist [M/H] {lo}..{hi}", n=len(p), med_P=float(np.median(p)),
             frac_gt1000=float((p > 1000).mean()), lognormal_tail_gt1300=float(tail))
    lp = np.log10(lsp.p_dom)
    A = np.column_stack([np.ones(len(lsp)), lsp.mh_xgboost, lsp.M_RP + 3])
    c, *_ = np.linalg.lstsq(A, lp, rcond=None)
    note("Obj1", "dlog10 P_LSP / d[M/H] at fixed M_RP (LSP stars)", slope=float(c[1]))
    # same window for everyone: count LSP only if 200<P<800 d (far from the baseline edge)
    d["lsp_short"] = d.lsp_dom & d.p_dom.between(200, 800)
    beta(d[main_band], y="lsp_short", tag="LSP only if 200<P<800 d", obj="Obj1")

    # --- Obj3: 'dominant period' definition
    beta(d[main_band], y="lsp_any", tag="LSP = any of 3 periods (not only dominant)", obj="Obj3")
    beta(d, y="lsp_any", tag="LSP = any of 3 periods, all L", obj="Obj3")
    non = d[~d.lsp_any & main_band & (d.a_dom > 0)]
    A = np.column_stack([np.ones(len(non)), non.mh_xgboost, non.M_RP + 3])
    c, *_ = np.linalg.lstsq(A, np.log10(non.a_dom), rcond=None)
    note("Obj3", "dlog10 A_puls / d[M/H] (non-LSP, fixed M_RP)", slope=float(c[1]), n=len(non))

    # --- Obj4: bolometric luminosity / distance to the Z-dependent RGB tip
    jk = d.j_m_2mass - d.k_m_2mass
    d["BC_K"] = 0.60 + 2.65 * jk - 0.67 * jk ** 2   # Bessell & Wood 1984, M giants
    d["M_bol"] = d.M_Ks + d.BC_K
    d["dK"] = d.M_Ks - (-6.92 - 0.62 * d.mh_xgboost)  # Ferraro+2006
    ok = np.isfinite(d.M_bol) & jk.between(0.7, 2.0)
    beta(d[ok], lum="M_Ks", tag="fixed M_Ks (2MASS, ext.-corr.) instead of M_RP", obj="Obj4")
    beta(d[ok], lum="M_bol", tag="fixed M_bol (Ks + BC_K(J-K))", obj="Obj4")
    beta(d[ok], lum="dK", tag="fixed distance to Z-dependent RGB tip (dK)", obj="Obj4")
    tipb = ok & d.dK.between(-0.5, 2)
    beta(d[tipb], lum="dK", tag="fixed dK, -0.5<dK<2 only", obj="Obj4")
    d["JK"] = jk
    beta(d[ok], lum="M_bol", covs=("JK",), tag="fixed M_bol + J-K covariate", obj="Obj4")

    # --- Obj8: dust cut manufactures the slope?
    d["KW3"] = d.k_m_2mass - d.w3mpro
    w = d[np.isfinite(d.KW3) & main_band]
    beta(w, tag="main band, all stars with W3 (no dust cut)", obj="Obj8")
    beta(w, covs=("KW3",), tag="main band, Ks-W3 as covariate", obj="Obj8")
    beta(w[w.KW3 > 0.6], tag="main band, dusty only (Ks-W3>0.6)", obj="Obj8")
    lw = w[w.lsp_dom]
    for lo, hi in [(-2, -0.5), (-0.5, -0.25), (-0.25, 0), (0, 1)]:
        g = lw[lw.mh_xgboost.between(lo, hi)]
        note("Obj8", f"LSP stars Ks-W3>0.6 fraction, [M/H] {lo}..{hi}", n=len(g),
             frac_dusty=float((g.KW3 > 0.6).mean()), med_KW3=float(g.KW3.median()))

    # --- APOGEE checks (Obj5 XP bias by LSP; Obj7 C/O)
    a = pd.read_parquet(ROOT / "data" / "stage4_apogee_stars.parquet")
    q = (~a.mc) & (~a.ell.astype(bool)) & (a.SNR >= 70) & ((a.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
        & a.TEFF.between(3200, 4500) & (a.LOGG < 2.0) & np.isfinite(a.FE_H) & (a.FE_H_FLAG == 0)
    carbon = ((a.C_FE - a.O_FE) > 0.2).fillna(False)
    a = a[q & ~carbon & (a.parallax_over_error > 5) & (a.MKs_plx < -4.5)].copy()
    x = a.dropna(subset=["mh_xgboost"]).copy()
    x["res"] = x.mh_xgboost - x.FE_H
    A = np.column_stack([np.ones(len(x)), x.lsp_dom.astype(float), x.FE_H, x.TEFF / 1000 - 3.8, x.JK - 1.2, x.MKs_plx + 6])
    c, *_ = np.linalg.lstsq(A, x.res, rcond=None)
    r = x.res - A @ c
    cov = np.linalg.inv(A.T @ A) * (r ** 2).sum() / (len(x) - A.shape[1])
    note("Obj5", "XGBoost-APOGEE residual: LSP minus non-LSP (fixed FeH,Teff,JK,MKs)",
         diff=float(c[1]), se=float(np.sqrt(cov[1, 1])), n=len(x))
    xl = x[x.lsp_dom & (x.amp_lsp > 0)]
    A = np.column_stack([np.ones(len(xl)), np.log10(xl.amp_lsp), xl.FE_H, xl.TEFF / 1000 - 3.8])
    c, *_ = np.linalg.lstsq(A, xl.res, rcond=None)
    note("Obj5", "XGBoost-APOGEE residual vs log10 A_LSP (LSP stars)", slope=float(c[1]), n=len(xl))
    # what bias would be needed: re-fit with XGBoost [M/H] shifted +delta for LSP stars
    dd = d[main_band].copy()
    for delta in [0.03, 0.05, 0.12]:
        dd["mh_shift"] = dd.mh_xgboost + delta * dd.lsp_dom
        beta(dd, mh="mh_shift", tag=f"main band, LSP stars' [M/H] raised by {delta} dex", obj="Obj5")

    def abeta(df, covs, tag, obj):
        df = df.dropna(subset=covs + ["MKs_plx"])
        k = np.digitize(df.MKs_plx, np.arange(-9, -4.5, 0.25)); cats = sorted(set(k))
        X = np.column_stack([np.ones(len(df))] + [(k == cc).astype(float) for cc in cats[1:]] + [df[cc] for cc in covs])
        b, se = logistic_irls(X, df.lsp_dom.astype(float)); o = len(cats)
        res = dict(objection=obj, test=tag, n=len(df), n_lsp=int(df.lsp_dom.sum()), beta=b[o], se=se[o])
        for i, cc in enumerate(covs[1:], 1):
            res[f"coef_{cc}"] = b[o + i]; res[f"se_{cc}"] = se[o + i]
        rows.append(res)
        print(f"{obj:5s} {tag:55s} n={len(df)}  " + "  ".join(f"{cc}={b[o+i]:+.2f}±{se[o+i]:.2f}" for i, cc in enumerate(covs)))
    e = a[(a.C_FE_FLAG == 0) & (a.O_FE_FLAG == 0) & np.isfinite(a.C_FE) & np.isfinite(a.O_FE)].copy()
    e["CO"] = e.C_FE - e.O_FE  # [C/O]
    abeta(e, ["FE_H"], "APOGEE O-rich, FE_H only (C,O measured)", "Obj7")
    abeta(e, ["FE_H", "CO"], "APOGEE O-rich, FE_H + [C/O]", "Obj7")
    abeta(e, ["FE_H", "CO", "O_FE"], "APOGEE O-rich, FE_H + [C/O] + [O/Fe]", "Obj7")
    abeta(a.dropna(subset=["ALPHA_M"]), ["FE_H", "ALPHA_M"], "APOGEE, FE_H + [alpha/M]", "Obj7")
    note("Obj7", "corr([C/O],[Fe/H]) in APOGEE O-rich sample", r=float(np.corrcoef(e.CO, e.FE_H)[0, 1]), n=len(e))

    pd.DataFrame(rows).to_csv(OUT / "pillar_checks.csv", index=False)


def apogee_null_shift():
    """How large an LSP-specific APOGEE [Fe/H] bias would erase the APOGEE slope?"""
    a = pd.read_parquet(ROOT / "data" / "stage4_apogee_stars.parquet")
    q = (~a.mc) & (~a.ell.astype(bool)) & (a.SNR >= 70) & ((a.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
        & a.TEFF.between(3200, 4500) & (a.LOGG < 2.0) & np.isfinite(a.FE_H) & (a.FE_H_FLAG == 0)
    carbon = ((a.C_FE - a.O_FE) > 0.2).fillna(False)
    a = a[q & ~carbon & (a.parallax_over_error > 5) & (a.MKs_plx < -4.5)].copy()
    k = np.digitize(a.MKs_plx, np.arange(-9, -4.5, 0.25)); cats = sorted(set(k))
    out = []
    for delta in [0.0, 0.02, 0.04, 0.06]:
        mh = a.FE_H + delta * a.lsp_dom
        X = np.column_stack([np.ones(len(a))] + [(k == c).astype(float) for c in cats[1:]] + [mh])
        b, se = logistic_irls(X, a.lsp_dom.astype(float))
        out.append(dict(objection="Obj5", test=f"APOGEE: LSP stars' [Fe/H] raised by {delta} dex", n=len(a),
                        n_lsp=int(a.lsp_dom.sum()), beta=b[-1], se=se[-1]))
        print(out[-1])
    # raw mean difference at fixed MKs (bin-demeaned)
    a["bin"] = k
    a["fe_dm"] = a.FE_H - a.groupby("bin").FE_H.transform("mean")
    dm = a.groupby("lsp_dom").fe_dm.mean()
    out.append(dict(objection="Obj5", test="APOGEE: mean [Fe/H] LSP minus non-LSP at fixed MKs",
                    n=len(a), diff=dm[True] - dm[False], sd_FeH=float(a.FE_H.std())))
    print(out[-1])
    return out


if __name__ == "__main__":
    main()
    extra = apogee_null_shift()
    f = OUT / "pillar_checks.csv"
    pd.concat([pd.read_csv(f), pd.DataFrame(extra)]).to_csv(f, index=False)
