"""Stage 2 (metallicity effect), step 6: [M/H] slope above / below the RGB tip,
and the LSP amplitude vs [M/H] (requests from the theory thread, 2026-12-14).

Luminosity split (M_RP, no extinction correction): AGB-only M_RP < -3.8,
upper RGB+AGB -3.8 <= M_RP < -2, lower -2 <= M_RP < -1.
Predictions quoted by the theory thread: dust-shell buoyancy -> steep negative
beta only on the AGB; non-dust heating -> negative on upper RGB, positive on
AGB; binary channel -> same beta everywhere.
Amplitude test: among LSP stars, does the G semi-amplitude of the LSP period
scale with [M/H]? (dust obscuration predicts amplitude rising with Z)
Writes results/stage2_metal/split_luminosity.csv, lsp_amplitude_vs_mh.csv
"""
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402

spec = importlib.util.spec_from_file_location("t", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
t = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t)

BANDS = [("AGB M_RP<-3.8", -9, -3.8), ("upper -3.8..-2", -3.8, -2.0), ("lower -2..-1", -2.0, -1.0)]


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    P, A = g_periods_amplitudes(df)
    lspP = np.where(is_lsp_period(P, A), A, np.nan)
    amp_lsp = pd.Series(np.nanmax(np.where(np.isfinite(lspP), lspP, -np.inf), axis=1),
                        index=df["source_id"]).replace(-np.inf, np.nan)
    rows, arows = [], []
    for src, strict in [("xgboost", False), ("gspspec", True)]:
        d = t.prepare(df, src, strict)
        d = d[~d["ell"]]
        d = d[np.isfinite(d[["mh", "M_RP", "G", "n_obs"]]).all(axis=1) & (d["n_obs"] > 0)]
        d["amp_lsp"] = amp_lsp.loc[d["source_id"]].to_numpy()
        tag = src + ("_strict" if strict else "")
        for name, lo, hi in BANDS:
            dd = d[(d["M_RP"] >= lo) & (d["M_RP"] < hi)]
            X = np.column_stack([np.ones(len(dd)), dd["mh"], dd["M_RP"] + 3, dd["G"] - 10,
                                 np.log10(dd["n_obs"]) - 2.8])
            for flag in ["lsp_dom", "lsp_any"]:
                b, se = logistic_irls(X, dd[flag].astype(float))
                rows.append(dict(mh_source=tag, band=name, flag=flag, n=len(dd),
                                 frac=dd[flag].mean(), beta_mh=b[1], se=se[1], z=b[1] / se[1]))
            # amplitude of the LSP among LSP stars: OLS of log10 amp on [M/H], M_RP
            da = dd[dd["lsp_any"] & np.isfinite(dd["amp_lsp"]) & (dd["amp_lsp"] > 0)]
            if len(da) > 20:
                X = np.column_stack([np.ones(len(da)), da["mh"], da["M_RP"] + 3])
                y = np.log10(da["amp_lsp"].to_numpy())
                beta, res, *_ = np.linalg.lstsq(X, y, rcond=None)
                s2 = np.sum((y - X @ beta) ** 2) / (len(y) - X.shape[1])
                se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
                arows.append(dict(mh_source=tag, band=name, n=len(da),
                                  dlog10amp_dmh=beta[1], se=se[1], z=beta[1] / se[1],
                                  median_amp=np.median(da["amp_lsp"])))
    p = ROOT / "results" / "stage2_metal"
    a = pd.DataFrame(rows); a.to_csv(p / "split_luminosity.csv", index=False)
    b = pd.DataFrame(arows); b.to_csv(p / "lsp_amplitude_vs_mh.csv", index=False)
    print(a.round(3).to_string(index=False)); print(b.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
