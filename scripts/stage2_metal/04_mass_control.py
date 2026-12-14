"""Stage 2 (metallicity effect), step 4: does the [M/H] slope survive mass/age?

Metal-poor stars tend to be older and less massive, so the stage-1 slope could
be a mass effect. Re-fit the stage-1 logistic model adding FLAME mass and/or
age (XP flavour, and the GSP-Spec flavour as a check), on the same stars.
Writes results/stage2_metal/mass_control.csv
"""
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402

spec = importlib.util.spec_from_file_location("t", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
t = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t)


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    fl = pd.read_parquet(ROOT / "data" / "flame.parquet")
    rows = []
    for src, strict in [("xgboost", False), ("gspspec", True)]:
        d = t.prepare(df, src, strict)
        d = d.merge(fl, on="source_id", how="left")
        d = d[~d["ell"]]
        base_ok = np.isfinite(d[["mh", "M_RP", "G", "n_obs"]]).all(axis=1) & (d["M_RP"] < -1) & (d["n_obs"] > 0)
        for massset in ["xp", "spec"]:
            mcol, acol = ("mass_flame", "age_flame") if massset == "xp" else ("mass_flame_spec", "age_flame_spec")
            ok = base_ok & np.isfinite(d[[mcol, acol]]).all(axis=1) & (d[mcol] > 0) & (d[acol] > 0)
            dd = d[ok]
            base = [np.ones(len(dd)), dd["mh"], dd["M_RP"] + 3, dd["G"] - 10, np.log10(dd["n_obs"]) - 2.8]
            lm = np.log10(dd[mcol]); la = np.log10(dd[acol])
            for model, extra in [("base(same stars)", []), ("+log_mass", [lm]), ("+log_age", [la]),
                                 ("+log_mass+log_age", [lm, la])]:
                X = np.column_stack(base + extra)
                for flag in ["lsp_dom", "lsp_any"]:
                    b, se = logistic_irls(X, dd[flag].astype(float))
                    r = dict(mh_source=src + ("_strict" if strict else ""), flame=massset, model=model,
                             flag=flag, n=len(dd), beta_mh=b[1], se_mh=se[1], z_mh=b[1] / se[1])
                    if extra:
                        r["beta_extra1"], r["z_extra1"] = b[5], b[5] / se[5]
                    rows.append(r)
            print(src, massset, "corr(mh, log mass)=%.2f corr(mh, log age)=%.2f" %
                  (np.corrcoef(dd["mh"], lm)[0, 1], np.corrcoef(dd["mh"], la)[0, 1]))
        # kinematic age proxy independent of any stellar model: tangential
        # velocity (older populations are kinematically hotter)
        dk = d[base_ok].copy()
        dk["vtan"] = 4.74 * np.hypot(df.set_index("source_id").loc[dk["source_id"], "pmra"].to_numpy(),
                                     df.set_index("source_id").loc[dk["source_id"], "pmdec"].to_numpy()) \
            / df.set_index("source_id").loc[dk["source_id"], "parallax"].to_numpy()
        base = [np.ones(len(dk)), dk["mh"], dk["M_RP"] + 3, dk["G"] - 10, np.log10(dk["n_obs"]) - 2.8]
        for flag in ["lsp_dom", "lsp_any"]:
            b, se = logistic_irls(np.column_stack(base + [np.log10(dk["vtan"] + 1)]), dk[flag].astype(float))
            rows.append(dict(mh_source=src + ("_strict" if strict else ""), flame="none",
                             model="+log_vtan", flag=flag, n=len(dk), beta_mh=b[1], se_mh=se[1],
                             z_mh=b[1] / se[1], beta_extra1=b[5], z_extra1=b[5] / se[5]))
    out = pd.DataFrame(rows)
    p = ROOT / "results" / "stage2_metal"
    p.mkdir(parents=True, exist_ok=True)
    out.to_csv(p / "mass_control.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
