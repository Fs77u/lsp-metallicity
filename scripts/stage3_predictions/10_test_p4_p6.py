"""Stage 3: test of the pre-registered predictions P4-P6 of the leading model
("structural clock + metal-set saturation amplitude"), docs/preregistration_p4_p6.md.

All choices below were fixed and committed BEFORE any [M/H] relation was looked at
(2026-12-14). `--blind` permutes [M/H] so the pipeline can be debugged without
seeing the answer; only the final run is unblinded.

Common sample (same as P2, scripts/stage2_metal/09): -3.8 < M_RP < -2, not
ellipsoidal, n_obs > 0, finite [M/H] and G. [M/H] = XGBoost (judged),
GSP-Spec strict (reported, not judged).
LSP index k = the published period passing Eq. 10 with the largest G
semi-amplitude; a_lsp = its G semi-amplitude.

P4  metallicity-scaled threshold. y = lsp_any AND a_lsp*10^(g/2*[M/H]) > c,
    c = median of a_lsp*10^(g/2*[M/H]) over lsp_any stars. logit y ~ [M/H] +
    (M_RP+3) + (G-10) + (log n_obs-2.8). Scan g = 0..2 (step 0.05); g* = where
    beta crosses 0 (linear interpolation, first crossing).
    Verdict: 0.75 <= g* <= 1.15 pass; g* < 0.45, g* > 1.4 or no crossing fail;
    otherwise grey. Also reported: beta at g = 1.0 (predicted -0.3..+0.4).
P5  RV / light ratio. LSP stars whose RV model has a frequency within 5 % of
    1/P_lsp; K = that RV semi-amplitude. OLS log10(K/a_lsp) ~ [M/H] + (M_RP+3)
    + log10 P_lsp + (BP-RP). Predicted slope 0.
    Verdict (needs SE <= 0.1): |b| <= 0.15 pass, |b| > 0.25 fail, else grey.
    Also reported: slopes of log10 K and log10 a_lsp alone (predicted equal, < 0).
    Robustness (not judged): a_lsp above its median.
P6  colour shape. LSP stars with BP and RP amplitude at index k > 0.
    OLS log10(A_BP/A_RP) ~ [M/H] + (BP-RP) + (M_RP+3) + log10 a_lsp.
    Predicted slope 0. Verdict: |b| <= 0.05 pass, |b| > 0.10 fail, else grey.
Writes results/stage3_predictions/p4_p6_*.csv
"""
from pathlib import Path
import argparse
import importlib.util
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import _as_matrix, g_periods_amplitudes  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

spec = importlib.util.spec_from_file_location("t", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
t = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t)
OUT = ROOT / "results" / "stage3_predictions"


def sample(df, src, strict):
    d = t.prepare(df, src, strict)
    P, A = g_periods_amplitudes(df)
    L = is_lsp_period(P, A)
    k = np.where(L, A, -np.inf).argmax(1)
    has = L.any(1)
    r = np.arange(len(df))
    d["a_lsp"] = np.where(has, A[r, k], 0.0)
    d["p_lsp"] = np.where(has, P[r, k], np.nan)
    bp = _as_matrix(df["model_bp_amplitude"], 6)[:, 0::2]
    rp = _as_matrix(df["model_rp_amplitude"], 6)[:, 0::2]
    d["a_bp"] = np.where(has, bp[r, k], np.nan)
    d["a_rp"] = np.where(has, rp[r, k], np.nan)
    fr = _as_matrix(df["model_rv_frequency"], 8)
    ar = _as_matrix(df["model_rv_amplitude"], 8)
    with np.errstate(invalid="ignore", divide="ignore"):
        rel = np.abs(fr * d["p_lsp"].to_numpy()[:, None] - 1)
    rel = np.where(np.isfinite(rel), rel, np.inf)
    j = rel.argmin(1)
    d["k_rv"] = np.where(rel[r, j] < 0.05, ar[r, j], np.nan)
    d = d[~d["ell"] & (d["M_RP"] > -3.8) & (d["M_RP"] < -2) & (d["n_obs"] > 0)]
    return d[np.isfinite(d[["mh", "G"]]).all(axis=1)].copy()


def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ b
    cov = np.linalg.inv(X.T @ X) * (res @ res) / (len(y) - X.shape[1])
    return b, np.sqrt(np.diag(cov))


def p4(d):
    lsp = d["lsp_any"].to_numpy()
    X = np.column_stack([np.ones(len(d)), d["mh"], d["M_RP"] + 3, d["G"] - 10,
                         np.log10(d["n_obs"]) - 2.8])
    rows = []
    for g in np.round(np.arange(0, 2.0001, 0.05), 2):
        s = d["a_lsp"].to_numpy() * 10 ** (g / 2 * d["mh"].to_numpy())
        c = np.median(s[lsp])
        y = lsp & (s > c)
        b, se = logistic_irls(X, y.astype(float))
        rows.append(dict(gamma_cut=g, c=c, frac=y.mean(), beta=b[1], se=se[1]))
    r = pd.DataFrame(rows)
    sgn = np.sign(r["beta"].to_numpy())
    i = np.where(np.diff(sgn) != 0)[0]
    if len(i):
        a, b = i[0], i[0] + 1
        gs = float(np.interp(0, [r.beta[a], r.beta[b]] if r.beta[a] < r.beta[b] else [r.beta[b], r.beta[a]],
                             [r.gamma_cut[a], r.gamma_cut[b]] if r.beta[a] < r.beta[b] else [r.gamma_cut[b], r.gamma_cut[a]]))
        slope = (r.beta[b] - r.beta[a]) / 0.05
        gs_se = float(r.se[a] / abs(slope))
    else:
        gs, gs_se = np.nan, np.nan
    return r, gs, gs_se


def p5(d, sub="all"):
    m = d["lsp_any"] & np.isfinite(d["k_rv"]) & (d["k_rv"] > 0) & np.isfinite(d["bp_rp"])
    if sub == "a_above_median":
        m &= d["a_lsp"] > d.loc[m, "a_lsp"].median()
    e = d[m]
    X = np.column_stack([np.ones(len(e)), e["mh"], e["M_RP"] + 3, np.log10(e["p_lsp"]), e["bp_rp"]])
    out = dict(subset=sub, n=len(e))
    for name, y in [("ratio", np.log10(e["k_rv"] / e["a_lsp"])), ("logK", np.log10(e["k_rv"])),
                    ("logA", np.log10(e["a_lsp"]))]:
        b, se = ols(y.to_numpy(), X)
        out[f"b_{name}"], out[f"se_{name}"] = b[1], se[1]
    return out


def p6(d):
    m = d["lsp_any"] & (d["a_bp"] > 0) & (d["a_rp"] > 0) & np.isfinite(d["bp_rp"])
    e = d[m]
    X = np.column_stack([np.ones(len(e)), e["mh"], e["bp_rp"], e["M_RP"] + 3, np.log10(e["a_lsp"])])
    b, se = ols(np.log10(e["a_bp"] / e["a_rp"]).to_numpy(), X)
    return dict(n=len(e), b=b[1], se=se[1], median_ratio=float(np.median(e["a_bp"] / e["a_rp"])))


def verdict4(gs):
    if not np.isfinite(gs) or gs < 0.45 or gs > 1.4:
        return "fail"
    return "pass" if 0.75 <= gs <= 1.15 else "grey"


def verdict5(b, se):
    if se > 0.1:
        return "undetermined (SE>0.1)"
    return "pass" if abs(b) <= 0.15 else "fail" if abs(b) > 0.25 else "grey"


def verdict6(b):
    return "pass" if abs(b) <= 0.05 else "fail" if abs(b) > 0.10 else "grey"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blind", action="store_true")
    a = ap.parse_args()
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "_BLIND" if a.blind else ""
    s4, s5, s6 = [], [], []
    for name, d in [("xgboost", sample(df, "xgboost", False)), ("gspspec_strict", sample(df, "gspspec", True))]:
        if a.blind:
            d["mh"] = np.random.default_rng(0).permutation(d["mh"].to_numpy())
        r, gs, gse = p4(d)
        r.insert(0, "mh", name)
        s4.append(r)
        b10 = float(r.loc[np.isclose(r.gamma_cut, 1.0), "beta"].iloc[0])
        print(f"[P4 {name}] n={len(d)} gamma*={gs:.3f}±{gse:.3f} beta(g=1)={b10:.2f} -> {verdict4(gs)}")
        for sub in ("all", "a_above_median"):
            o = p5(d, sub)
            o["mh"] = name
            o["verdict"] = verdict5(o["b_ratio"], o["se_ratio"]) if sub == "all" else "(not judged)"
            s5.append(o)
            print(f"[P5 {name} {sub}] {o}")
        o = p6(d)
        o["mh"], o["verdict"] = name, verdict6(o["b"])
        s6.append(o)
        print(f"[P6 {name}] {o}")
    pd.concat(s4).to_csv(OUT / f"p4_scaled_threshold{tag}.csv", index=False)
    pd.DataFrame(s5).to_csv(OUT / f"p5_rv_ratio{tag}.csv", index=False)
    pd.DataFrame(s6).to_csv(OUT / f"p6_colour_ratio{tag}.csv", index=False)


if __name__ == "__main__":
    main()
