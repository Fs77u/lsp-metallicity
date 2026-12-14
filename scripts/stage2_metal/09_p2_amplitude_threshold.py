"""Stage 2 (metallicity effect), step 9: test of the theory thread's
pre-registered prediction P2 (theory/README.md in PR #2, 2026-12-14).

P2 (saturation-type model): if an LSP only counts when its amplitude exceeds a
threshold, the [M/H] slope of the LSP incidence steepens as the threshold
rises. Predicted beta at thresholds = 25 / 50 / 75 % points of the detected
LSP amplitude: -1.4..-1.7 / -2.0..-2.5 / -2.8..-3.5. If beta at the median cut
is shallower than -1.4 (or flat), the saturation model fails. A growth-rate
model predicts beta ~ unchanged with threshold.

Choices fixed BEFORE looking at any result (written 2026-12-14):
* Sample   : -3.8 < M_RP < -2, not ellipsoidal, n_obs > 0, finite [M/H].
             [M/H] = XGBoost (primary), GSP-Spec strict (secondary).
* A_LSP    : largest G semi-amplitude among the periods passing Eq. 10
             (as a_lsp in scripts/stage2_massloss/03_ir_excess.py, PR #5).
* Threshold: 25/50/75 % quantiles of A_LSP over stars with lsp_any in the
             primary sample (one set of thresholds for the whole band, never
             split by [M/H]); the same numbers are used for the secondary.
* Outcome  : y = lsp_any AND A_LSP > threshold (threshold 0 = stage-1 lsp_any).
* Model    : logit y ~ [M/H] + (M_RP+3) + (G-10) + (log n_obs-2.8)  (stage 1).
* Verdict  : on the median cut, primary [M/H]:
               beta > -1.4           -> falsified
               -2.5 <= beta <= -2.0  -> consistent
               otherwise             -> "steeper than baseline but outside range"
             Shape check: does beta steepen monotonically 0 -> 25 -> 50 -> 75 %?
* Extra (descriptive, not judged): bright stars G < 11 with low thresholds at
             the 5 % and 10 % points.
Writes results/stage2_metal/p2_amplitude_threshold.csv, p2_amplitude_threshold.png
"""
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

spec = importlib.util.spec_from_file_location("t", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
t = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t)


def sample(df, src, strict):
    d = t.prepare(df, src, strict)
    P, A = g_periods_amplitudes(df)
    L = is_lsp_period(P, A)
    al = np.where(L, A, -np.inf).max(1)
    d["a_lsp"] = np.where(np.isfinite(al), al, 0.0)
    d = d[~d["ell"] & (d["M_RP"] > -3.8) & (d["M_RP"] < -2) & (d["n_obs"] > 0)]
    return d[np.isfinite(d[["mh", "G"]]).all(axis=1)].copy()


def beta(d, y):
    X = np.column_stack([np.ones(len(d)), d["mh"], d["M_RP"] + 3, d["G"] - 10,
                         np.log10(d["n_obs"]) - 2.8])
    b, se = logistic_irls(X, y.astype(float))
    return b[1], se[1]


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    prim = sample(df, "xgboost", False)
    q = {f"{int(p * 100)}%": float(np.quantile(prim.loc[prim["lsp_any"], "a_lsp"], p))
         for p in (0.05, 0.10, 0.25, 0.50, 0.75)}
    print("thresholds [mag]:", {k: round(v, 4) for k, v in q.items()})
    pred = {"0 (stage 1)": "-0.85..-1.0", "25%": "-1.4..-1.7", "50%": "-2.0..-2.5", "75%": "-2.8..-3.5"}
    rows = []
    for name, d in [("xgboost", prim), ("gspspec_strict", sample(df, "gspspec", True))]:
        for sub, sel in [("all", np.ones(len(d), bool)), ("G<11", (d["G"] < 11).to_numpy())]:
            dd = d[sel]
            levels = [("0 (stage 1)", 0.0)] + [(k, q[k]) for k in ("25%", "50%", "75%")]
            if sub == "G<11":
                levels = [("0 (stage 1)", 0.0), ("5%", q["5%"]), ("10%", q["10%"])] + levels[1:]
            for lab, thr in levels:
                y = (dd["lsp_any"] & (dd["a_lsp"] > thr)).to_numpy()
                b, se = beta(dd, y)
                rows.append(dict(mh=name, subset=sub, threshold=lab, thr_mag=thr, n=len(dd),
                                 frac=y.mean(), beta=b, se=se, predicted=pred.get(lab, "")))
    out = pd.DataFrame(rows)
    p = ROOT / "results" / "stage2_metal"
    out.to_csv(p / "p2_amplitude_threshold.csv", index=False)
    print(out.round(3).to_string(index=False))
    m = out[(out["mh"] == "xgboost") & (out["subset"] == "all")].set_index("threshold")
    b50 = m.loc["50%", "beta"]
    verdict = ("falsified" if b50 > -1.4 else "consistent" if -2.5 <= b50 <= -2.0
               else "steeper than baseline but outside range")
    mono = bool(np.all(np.diff(m.loc[["0 (stage 1)", "25%", "50%", "75%"], "beta"].to_numpy()) < 0))
    print(f"VERDICT (median cut, XGBoost): beta={b50:.2f} -> {verdict}; monotonic steepening: {mono}")
    plot(out, p / "p2_amplitude_threshold.png")


def plot(out, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4))
    order = ["0 (stage 1)", "25%", "50%", "75%"]
    pr = {"0 (stage 1)": (-1.0, -0.85), "25%": (-1.7, -1.4), "50%": (-2.5, -2.0), "75%": (-3.5, -2.8)}
    for i, k in enumerate(order):
        ax.fill_between([i - 0.3, i + 0.3], *pr[k], color="#bbbbbb", alpha=0.6,
                        label="P2 prediction" if i == 0 else None)
    for mh, c in [("xgboost", "#1f77b4"), ("gspspec_strict", "#d62728")]:
        g = out[(out["mh"] == mh) & (out["subset"] == "all")].set_index("threshold").loc[order]
        ax.errorbar(np.arange(4) + (0.08 if mh != "xgboost" else -0.08), g["beta"], yerr=g["se"],
                    marker="o", capsize=3, color=c, label=mh, ls="none")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xticks(range(4)); ax.set_xticklabels(["detected", "A>25%", "A>50%", "A>75%"])
    ax.set_ylabel("beta = dlogit(LSP)/d[M/H]"); ax.set_title("P2: -3.8<M_RP<-2")
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(path, dpi=150)


if __name__ == "__main__":
    main()
