"""Data checks requested by Gemini's adversarial review (gemini/logs/c_critique.md).

Criteria below were written and committed BEFORE running on data (2026-12-14),
because the Gaia archive was down when this was written.

D7  "the flat period ratio (O7) is an artefact of pulsation-mode misidentification"
    Sample : -3.8 < M_RP < -2, not ellipsoidal, LSP star with a pulsation period
             (same definitions as scripts/stage2_metal/08_p1_period_ratio.py).
    Strict 1O: the sequence assignment is redone SEPARATELY in each [M/H] tertile
             (so a metallicity shift of the P-L sequences cannot move stars between
             modes), with posterior > 0.95 for the shorter-period component AND
             |residual - mu_1O| < 1 sd_1O (core of the sequence only).
    Fit    : OLS log10(P_LSP/P_puls) = c0 + c1 [M/H] + c2 (M_RP+3), bootstrap 1000.
    Verdict: Gemini's refutation value was c1 = -0.18 +- 0.03.
             "O7 refuted"  if c1 <= -0.10 and the 95% interval excludes 0;
             "O7 stands"   if the 95% interval includes 0 or c1 > -0.05;
             otherwise "O7 weakened".
D3  "the amplitude slope (O3) is a truncation/detection artefact"
    Sample : LSP stars in -3.8 < M_RP < -2 with A_LSP > A_cut (G semi-amplitude),
             A_cut = 0.10 mag (Gemini's value) and 0.05 mag (more stars).
    Fit    : truncated-normal maximum likelihood
             log10 A ~ N(b0 + b1 [M/H] + b2 (M_RP+3) + b3 (G-10), s), truncated below
             at log10 A_cut; errors from the inverse Hessian, checked by bootstrap (200).
             Extra: the same in |b| > 30 deg and in G < 11 (scanning/crowding control).
    Verdict: Gemini's refutation value was b1 = -0.05 +- 0.04.
             "O3 stands"   if b1 <= -0.20 and the 95% interval excludes 0 (A_cut=0.10, all sky);
             "O3 refuted"  if the 95% interval includes 0 or b1 > -0.10;
             otherwise "O3 weakened".
Metallicity: XGBoost (primary), GSP-Spec strict (secondary), as in stage 2.
Needs data/dr4_lpv_3kpc.parquet and data/xgboost_mh.parquet (scripts/01*, Gaia archive).
Writes gemini/results/check_d7_period_ratio.csv, check_d3_amplitude.csv
"""
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "gemini" / "results"
RNG = np.random.default_rng(20261214)


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


p1 = _load("p1", "scripts/stage2_metal/08_p1_period_ratio.py")
p2 = _load("p2", "scripts/stage2_metal/09_p2_amplitude_threshold.py")


def strict_1o(band, mhcol):
    keep = np.zeros(len(band), bool)
    ok = np.isfinite(band[mhcol]).to_numpy()
    edges = np.nanquantile(band.loc[ok, mhcol], [0, 1 / 3, 2 / 3, 1])
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = ok & (band[mhcol] >= lo).to_numpy() & (band[mhcol] <= hi).to_numpy()
        d = band[m]
        x = d["M_RP"].to_numpy(); y = np.log10(d["P_puls"].to_numpy())
        b, a = np.polyfit(x, y, 1)
        for _ in range(5):
            r = y - (a + b * x); s = 1.4826 * np.median(np.abs(r - np.median(r)))
            k = np.abs(r - np.median(r)) < 2.5 * s
            b, a = np.polyfit(x[k], y[k], 1)
        r = y - (a + b * x)
        mu, sd, w, resp = p1.gmm2(r)
        keep[np.where(m)[0]] = (resp[:, 0] > 0.95) & (np.abs(r - mu[0]) < sd[0])
    return keep


def check_d7(df, xg):
    d = p1.periods(df).merge(xg, on="source_id", how="left")
    f = df["flags_gspspec"].fillna("").astype(str)
    good = f.str.len().ge(13) & f.str[:13].eq("0" * 13)
    d["mh_gspspec_strict"] = np.where(good, df["mh_gspspec"], np.nan)
    band = d[~d["ell"] & (d["M_RP"] > -3.8) & (d["M_RP"] < -2) & np.isfinite(d["P_puls"])].copy()
    band = band[np.isfinite(band["P_lsp"])]
    rows = []
    for mhcol in ["mh_xgboost", "mh_gspspec_strict"]:
        s = band[strict_1o(band, mhcol)]
        r = p1.fit(s, mhcol)
        c1, lo, hi = r["slope"], r["lo95"], r["hi95"]
        v = ("O7 refuted" if c1 <= -0.10 and hi < 0 else
             "O7 stands" if (lo <= 0 <= hi) or c1 > -0.05 else "O7 weakened")
        rows.append(dict(check="D7 strict 1O per-tertile", mh=mhcol, n=r["n"], slope=c1, se=r["se"],
                         lo95=lo, hi95=hi, median_ratio=r["median_ratio"], verdict=v))
    return pd.DataFrame(rows)


def trunc_fit(y, X, ycut):
    def nll(p):
        b, ls = p[:-1], p[-1]; s = np.exp(ls); mu = X @ b
        return -(stats.norm.logpdf(y, mu, s) - stats.norm.logsf(ycut, mu, s)).sum()
    b0 = np.linalg.lstsq(X, y, rcond=None)[0]
    p0 = np.r_[b0, np.log(np.std(y - X @ b0))]
    res = optimize.minimize(nll, p0, method="BFGS")
    return res.x, np.sqrt(np.diag(res.hess_inv))


def check_d3(df, xg):
    rows = []
    for name, src, strict in [("mh_xgboost", "xgboost", False), ("mh_gspspec_strict", "gspspec", True)]:
        d = p2.sample(df, src, strict)
        d = d.merge(df[["source_id", "b"]], on="source_id", how="left")
        d = d[d["lsp_any"] & (d["a_lsp"] > 0)]
        for cut in (0.10, 0.05):
            for sub, m in [("all", np.ones(len(d), bool)), ("|b|>30", (np.abs(d["b"]) > 30).to_numpy()),
                           ("G<11", (d["G"] < 11).to_numpy())]:
                s = d[m & (d["a_lsp"] > cut).to_numpy()]
                if len(s) < 40:
                    continue
                y = np.log10(s["a_lsp"].to_numpy())
                X = np.column_stack([np.ones(len(s)), s["mh"], s["M_RP"] + 3, s["G"] - 10])
                p, e = trunc_fit(y, X, np.log10(cut))
                bs = []
                for _ in range(200):
                    i = RNG.integers(0, len(s), len(s))
                    bs.append(trunc_fit(y[i], X[i], np.log10(cut))[0][1])
                lo, hi = np.quantile(bs, [0.025, 0.975])
                b1 = p[1]
                v = ("O3 stands" if b1 <= -0.20 and hi < 0 else
                     "O3 refuted" if (lo <= 0 <= hi) or b1 > -0.10 else "O3 weakened")
                rows.append(dict(check="D3 truncated MLE", mh=name, A_cut=cut, subset=sub, n=len(s),
                                 slope=b1, se_hess=e[1], se_boot=np.std(bs), lo95=lo, hi95=hi,
                                 verdict=v if (cut == 0.10 and sub == "all") else "(descriptive)"))
    return pd.DataFrame(rows)


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    xg = pd.read_parquet(ROOT / "data" / "xgboost_mh.parquet")[["source_id", "mh_xgboost"]]
    OUT.mkdir(parents=True, exist_ok=True)
    d7 = check_d7(df, xg); d7.to_csv(OUT / "check_d7_period_ratio.csv", index=False)
    print(d7.round(3).to_string(index=False))
    d3 = check_d3(df, xg); d3.to_csv(OUT / "check_d3_amplitude.csv", index=False)
    print(d3.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
