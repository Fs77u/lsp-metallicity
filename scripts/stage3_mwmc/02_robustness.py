"""Stage 3 MW vs MC, step 2 (after step 1 showed the Galactic slope survives the
population split): more ways the Galactic slope could differ from the MC comparison.

  a) amplitudes: d log A / d[M/H] of the pulsation (largest non-LSP period) and the LSP,
     at fixed M_RP (OGLE: SMC O-rich stars have ~half the amplitude of LMC ones)
  b) conditioning on pulsation amplitude, pulsation period and colour (lsp_any)
  c) extinction: only stars at |b| >= 10, 20, 30 deg
  d) kinematic-age quartiles (v_pec) and the coldest thin-disc stars
Writes results/stage3_mwmc/robustness.csv
"""
from __future__ import annotations
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, design, load  # noqa: E402
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402
warnings.simplefilter("ignore")
BANDS = {"MC-matched -3.8..-2.9": (-3.8, -2.9), "faint -2.9..-2": (-2.9, -2.0), "main -3.8..-2": (-3.8, -2.0)}


def ols(q, col):
    X = np.column_stack([np.ones(len(q)), q.mh, q.M_RP + 3, q.G - 10])
    y = np.log10(q[col].to_numpy())
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    se = np.sqrt(np.diag(r.var() * np.linalg.inv(X.T @ X)))
    return b[1], se[1]


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    P, A = g_periods_amplitudes(df)
    L = is_lsp_period(P, A)
    Ap = np.where(~L & np.isfinite(A), A, np.nan)
    has = np.isfinite(Ap).any(1)
    idx = np.argmax(np.where(np.isfinite(Ap), Ap, -1), 1)
    aux = pd.DataFrame({"source_id": df.source_id, "a_pul": np.where(has, Ap[np.arange(len(A)), idx], np.nan),
                        "p_pul": np.where(has, P[np.arange(len(P)), idx], np.nan),
                        "a_lsp": np.nanmax(np.where(L, A, np.nan), 1)})
    d = load("xgboost").merge(aux, on="source_id")
    rows = []

    def logit(test, band, sub, s, extra=(), names=(), flag="lsp_dom"):
        X, nm = design(s, extra, names)
        b, se = logistic_irls(X, s[flag].astype(float))
        r = dict(test=test, band=band, subset=sub, flag=flag, n=len(s), frac=s[flag].mean(),
                 mh_median=s.mh.median(), value=b[1], se=se[1], quantity="beta_mh")
        for k in names:
            r[f"coef_{k}"] = b[nm.index(k)]
        rows.append(r)

    for band, (lo, hi) in BANDS.items():
        B = d[(d.M_RP >= lo) & (d.M_RP < hi)]
        for sub, s in [("all", B), ("thin", B[B["pop"] == "thin"])]:
            for col in ["a_pul", "a_lsp"]:
                q = s[np.isfinite(s[col]) & (s[col] > 0)]
                v, e = ols(q, col)
                rows.append(dict(test="a_amplitude", band=band, subset=sub, n=len(q), value=v, se=e,
                                 quantity=f"dlog10_{col}_dmh", mh_median=q.mh.median()))
        b = B[np.isfinite(B.a_pul) & np.isfinite(B.p_pul) & np.isfinite(B.bp_rp)]
        la, lp, col = np.log10(b.a_pul) + 1.5, np.log10(b.p_pul) - 1.7, b.bp_rp - 3
        for ex, nm in [([], []), ([la], ["log_apul"]), ([lp], ["log_ppul"]), ([col], ["bp_rp"]),
                       ([la, lp, col], ["log_apul", "log_ppul", "bp_rp"])]:
            logit("b_conditioning", band, "+" + "+".join(nm) if nm else "none", b, ex, nm, flag="lsp_any")
        for bc in [10, 20, 30]:
            s = B[np.abs(B.b) >= bc]
            if len(s) > 80:
                logit("c_high_latitude", band, f"|b|>={bc}", s)
        K = B[np.isfinite(B.v_pec)]
        for k, s in K.groupby(pd.qcut(K.v_pec, 4), observed=True):
            logit("d_kinematic_age", band, f"v_pec {k}", s)
        logit("d_kinematic_age", band, "v_pec<25 & |z|<0.25", K[(K.v_pec < 25) & (np.abs(K.z_gc) < 0.25)])
    out = pd.DataFrame(rows)
    p = ROOT / "results" / "stage3_mwmc"
    out.to_csv(p / "robustness.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
