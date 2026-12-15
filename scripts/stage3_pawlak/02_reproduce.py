"""Pawlak+2023 check, step 2: redo their DR3 [Fe/H] comparison and swap one
ingredient at a time to find where the sign flips.

Pawlak et al. 2023 (arXiv:2311.04314), Sect. 3.1 and Fig. 12:
  * LSP sample = stars whose *strongest* period is an LSP;
  * control = for each LSP star, the nearest non-LSP star in the normalised
    (log P_puls, W_JK) plane (P_puls = pulsation period of the LSP star,
    W_JK = K - 0.686 (J-K) made absolute with the Gaia parallax);
  * [Fe/H] = Gaia DR3 value (gaia_source.mh_gspphot) -> LSP stars more metal rich
    (KS p ~ 1e-16).
We emulate this on our Gaia DR4 LPV sample (stage-3 wide sample, MC and
ellipsoidals removed), then vary
  (1) the metallicity scale: DR3 GSP-Phot, DR3 GSP-Spec (no flag cut / strict),
      DR4 GSP-Spec strict, XGBoost (APOGEE-trained XP, Andrae+2023);
  (2) the comparison: control / all non-LSP / logistic regression at fixed M_RP;
  (3) the stars: same stars for every scale (common subset) or each scale's own.
Outputs: results/stage3_pawlak/*.csv
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import ks_2samp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402

OUT = ROOT / "results" / "stage3_pawlak"
OUT.mkdir(parents=True, exist_ok=True)
STARS = Path("/mnt/project-files/stage3_agb/stage3_stars.parquet")


def gspspec_strict(flags):
    f = pd.Series(flags).fillna("").astype(str)
    return (f.str.len() >= 13) & f.str[:13].eq("0" * 13)


def load():
    s = pd.read_parquet(STARS)
    d = pd.read_parquet(ROOT / "data" / "pawlak_dr3.parquet")
    P, A = g_periods_amplitudes(d)
    lsp = is_lsp_period(P, A)
    # pulsation period = largest-amplitude period that is not LSP-like
    Ap = np.where(~lsp & np.isfinite(A), A, -np.inf)
    j = np.argmax(Ap, 1)
    has = np.isfinite(Ap.max(1))
    d["p_puls"] = np.where(has, P[np.arange(len(P)), j], np.nan)
    d["a_puls"] = np.where(has, A[np.arange(len(A)), j], np.nan)
    keep = ["source_id", "p_puls", "a_puls", "mh_gspphot_dr3", "mh_gspspec_dr3",
            "flags_gspspec_dr3", "teff_gspphot_dr3", "is_cstar_dr3"]
    s = s.merge(d[keep], on="source_id", how="inner")
    s["mh_gspspec_dr3_strict"] = np.where(gspspec_strict(s.flags_gspspec_dr3),
                                          s.mh_gspspec_dr3, np.nan)
    s["W_JK"] = (s.k_m_2mass - 0.686 * (s.j_m_2mass - s.k_m_2mass)
                 + 5 * np.log10(s.parallax / 1000) + 5)
    s["E_KW3"] = (s.k_m_2mass - s.w3mpro)
    s = s[~s.mc & ~s.ell].copy()
    return s


def control_sample(lsp, non, rng=None):
    """Pawlak's nearest-neighbour control in normalised (log P, W_JK)."""
    x_all = np.r_[np.log10(lsp.p_puls), np.log10(non.p_dom)]
    y_all = np.r_[lsp.W_JK, non.W_JK]
    nx = lambda v: (v - x_all.min()) / np.ptp(x_all)
    ny = lambda v: (v - y_all.min()) / np.ptp(y_all)
    tree = cKDTree(np.c_[nx(np.log10(non.p_dom)), ny(non.W_JK)])
    _, idx = tree.query(np.c_[nx(np.log10(lsp.p_puls)), ny(lsp.W_JK)])
    return non.iloc[idx]


def logistic_beta(d, mh):
    """Our stage-1 style test: P(LSP dominant) ~ [M/H] + M_RP (+M_RP^2), -3.8<M_RP<-2."""
    import statsmodels.api as sm
    dd = d[(d.M_RP > -3.8) & (d.M_RP < -2) & np.isfinite(d[mh])]
    if len(dd) < 50 or dd.lsp_dom.sum() < 10:
        return np.nan, np.nan, len(dd)
    X = sm.add_constant(np.c_[dd[mh], dd.M_RP, dd.M_RP**2])
    r = sm.Logit(dd.lsp_dom.astype(float).to_numpy(), X).fit(disp=0)
    return r.params[1], r.bse[1], len(dd)


SCALES = {"DR3 GSP-Phot (Pawlak)": "mh_gspphot_dr3",
          "DR3 GSP-Spec, no flag cut": "mh_gspspec_dr3",
          "DR3 GSP-Spec strict flags": "mh_gspspec_dr3_strict",
          "DR4 GSP-Spec strict flags": "mh_gspspec_strict",
          "XGBoost (ours)": "mh_xgboost"}


def compare(d, label):
    base = d[np.isfinite(d.W_JK) & (d.parallax_over_error > 3)]
    lsp = base[base.lsp_dom & np.isfinite(base.p_puls)]
    non = base[~base.lsp_any]
    rows = []
    for name, col in SCALES.items():
        L = lsp[np.isfinite(lsp[col])]
        N = non[np.isfinite(non[col])]
        if len(L) < 20 or len(N) < 20:
            continue
        C = control_sample(L, N)
        b, se, n = logistic_beta(base, col)
        rows.append(dict(sample=label, scale=name, n_lsp=len(L), n_non=len(N),
                         mean_lsp=L[col].mean(), mean_ctrl=C[col].mean(), mean_non=N[col].mean(),
                         d_ctrl=L[col].mean() - C[col].mean(),
                         d_ctrl_se=np.hypot(L[col].std() / np.sqrt(len(L)), C[col].std() / np.sqrt(len(C))),
                         d_non=L[col].mean() - N[col].mean(),
                         ks_p_ctrl=ks_2samp(L[col], C[col]).pvalue,
                         beta_fixedL=b, beta_se=se, n_logit=n))
    return rows


def main():
    s = load()
    print(f"stars {len(s)}  LSP-dominant {s.lsp_dom.sum()}  any-LSP {s.lsp_any.sum()}")
    rows = []
    rows += compare(s, "all (MC/ELL removed)")
    rows += compare(s[~s.bulge], "no bulge")
    # common subset: stars with every scale available
    common = s[np.isfinite(s[["mh_gspphot_dr3", "mh_xgboost"]]).all(axis=1)]
    rows += compare(common, "common: GSP-Phot & XGBoost")
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "pawlak_swap.csv", index=False)
    pd.set_option("display.width", 250)
    print(r.round(3).to_string(index=False))
    diagnose(common)


def diagnose(c):
    """Why GSP-Phot flips: (a) other matchings, (b) GSP-Phot offset of LSP stars
    at fixed XGBoost [M/H] inside Pawlak's matched pairs, (c) how much GSP-Phot
    follows XGBoost at all."""
    import statsmodels.formula.api as smf
    c = c[np.isfinite(c.W_JK)].copy()
    c["bprp"] = c.phot_bp_mean_mag - c.phot_rp_mean_mag
    c["jk"] = c.j_m_2mass - c.k_m_2mass
    L = c[c.lsp_dom & np.isfinite(c.p_puls)]
    N = c[~c.lsp_any]

    def nn(a, b):
        z = [np.r_[u, v] for u, v in zip(a, b)]
        X = np.c_[[(v - v.min()) / np.ptp(v) for v in z]].T
        return N.iloc[cKDTree(X[len(L):]).query(X[:len(L)])[1]]

    opts = {"Pawlak: (log P_puls, W_JK)": ([np.log10(L.p_puls), L.W_JK], [np.log10(N.p_dom), N.W_JK]),
            "W_JK only": ([L.W_JK], [N.W_JK]),
            "M_RP only": ([L.M_RP], [N.M_RP]),
            "M_RP + BP-RP": ([L.M_RP, L.bprp], [N.M_RP, N.bprp])}
    rows = []
    for k, (a, b) in opts.items():
        C = nn(a, b)
        rows.append(dict(matching=k, d_gspphot=L.mh_gspphot_dr3.mean() - C.mh_gspphot_dr3.mean(),
                         d_xgboost=L.mh_xgboost.mean() - C.mh_xgboost.mean(),
                         d_logA=np.log10(L.a_puls).mean() - np.log10(C.a_dom).mean()))
    m = pd.DataFrame(rows)
    m.to_csv(OUT / "pawlak_matching.csv", index=False)
    print(m.round(3).to_string(index=False))
    C = nn(*opts["Pawlak: (log P_puls, W_JK)"])
    P = pd.concat([L.assign(lspd=1), C.assign(lspd=0)])
    rows = []
    for f in ["mh_gspphot_dr3 ~ lspd", "mh_gspphot_dr3 ~ lspd + mh_xgboost",
              "mh_gspphot_dr3 ~ lspd + mh_xgboost + bprp + jk + E_KW3",
              "mh_gspphot_dr3 ~ lspd + mh_xgboost + bprp + jk + E_KW3 + teff_gspphot_dr3"]:
        r = smf.ols(f, P).fit()
        rows.append(dict(formula=f, lsp_offset=r.params.lspd, se=r.bse.lspd))
    r = smf.ols("mh_gspphot_dr3 ~ mh_xgboost", c).fit()
    rows.append(dict(formula="slope of GSP-Phot on XGBoost (all common stars)",
                     lsp_offset=r.params.mh_xgboost, se=r.bse.mh_xgboost))
    rows.append(dict(formula="Pearson r(GSP-Phot, XGBoost)",
                     lsp_offset=np.corrcoef(c.mh_gspphot_dr3, c.mh_xgboost)[0, 1], se=np.nan))
    o = pd.DataFrame(rows)
    o.to_csv(OUT / "gspphot_lsp_offset.csv", index=False)
    print(o.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
