"""Stage 2 / mass loss, step 6: is the stage-1 LSP-metallicity slope a dust artefact?

Finding of step 3: for dusty LPVs (E(Ks-W3) > 0.3) the XP-based XGBoost [M/H]
reads ~0.37 dex lower than strict GSP-Spec (RVS), while for dust-free stars
the two agree to 0.05 dex. LSP stars carry more dust, so a dust-driven bias
of XGBoost [M/H] could fake part of the negative LSP-[M/H] slope.
Test: re-fit the stage-1 style logistic regression
  lsp_any ~ [M/H] + M_RP + G + log n_obs (+ E_KW3)
(i) adding the IR excess as a covariate and (ii) on dust-free stars only
(E_KW3 < 0.1), in the stage-1 luminosity bands.
Output: results/stage2_massloss/dust_bias_check.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402

spec = importlib.util.spec_from_file_location("ir", ROOT / "scripts" / "stage2_massloss" / "03_ir_excess.py")
ir = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ir)


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc_ir.parquet")
    d = ir.prepare(df)
    d = d.merge(pd.read_parquet(ROOT / "data" / "xgboost_mh.parquet")[["source_id", "mh_xgboost"]],
                on="source_id", how="left")
    d["n_obs"] = df["phot_g_n_obs"].to_numpy()
    d = d[~d["ell"] & (d["M_RP"] < -1)].copy()
    d["E_KW3"] = ir.add_excess(d, "k_w3", "w3_ok")
    rows = []
    bands = {"-5<M_RP<-1": (-5, -1), "M_RP<-3.8": (-9, -3.8), "-3.8<M_RP<-2": (-3.8, -2)}
    for mhcol in ["mh_xgboost", "mh_gspspec_strict"]:
        for band, (lo, hi) in bands.items():
            base = d[(d["M_RP"] > lo) & (d["M_RP"] < hi) & np.isfinite(d[mhcol]) & (d["n_obs"] > 0)]
            withir = base[np.isfinite(base["E_KW3"])]
            cases = {"all (stage-1 style)": (base, False),
                     "has W3": (withir, False),
                     "has W3, +E_KW3 covariate": (withir, True),
                     "dust-free E_KW3<0.1": (withir[withir["E_KW3"] < 0.1], False),
                     "dusty E_KW3>=0.1": (withir[withir["E_KW3"] >= 0.1], False)}
            for case, (x, cov) in cases.items():
                if len(x) < 100:
                    continue
                cols = [np.ones(len(x)), x[mhcol], x["M_RP"] + 3, x["G"] - 10, np.log10(x["n_obs"]) - 2.8]
                if cov:
                    cols.append(x["E_KW3"])
                b, se = logistic_irls(np.column_stack(cols), x["lsp_any"].astype(float))
                rows.append(dict(mh=mhcol, band=band, case=case, beta_mh=b[1], se=se[1], z=b[1] / se[1],
                                 beta_E=b[5] if cov else np.nan, n=len(x), lsp_frac=x["lsp_any"].mean()))
    r = pd.DataFrame(rows)
    out = ROOT / "results" / "stage2_massloss" / "dust_bias_check.csv"
    r.to_csv(out, index=False)
    print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
