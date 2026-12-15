"""Stage 3, step 4: build the per-star table (LSP flags, [M/H], sky cuts).

--targets : write data/stage3_targets.parquet (stars with a usable [M/H]),
            the input of steps 2 (IRSA) and 3 (extinction map).
default   : merge IR photometry and the extinction map -> data/stage3_stars.parquet
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import abs_mag, is_ellipsoidal, lsp_flags, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402

D = ROOT / "data"


def gspspec_good(flags):
    f = flags.fillna("").astype(str)
    return f.str.len().ge(13).to_numpy() & f.str[:13].eq("0" * 13).to_numpy()


def sep_deg(ra, dec, ra0, dec0):
    r = np.radians
    c = np.sin(r(dec)) * np.sin(r(dec0)) + np.cos(r(dec)) * np.cos(r(dec0)) * np.cos(r(ra - ra0))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def base_table():
    df = pd.read_parquet(D / "dr4_lpv_wide.parquet").drop_duplicates("source_id")
    x = pd.read_parquet(D / "xgboost_mh_wide.parquet").drop_duplicates("source_id")
    df = df.merge(x[["source_id", "mh_xgboost"]], on="source_id", how="left")
    P, A = g_periods_amplitudes(df)
    a_rv = rv_amplitude(df)
    dom = np.nanargmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
    rows = np.arange(len(A))
    o = pd.DataFrame({"source_id": df["source_id"].to_numpy()})
    o["lsp_dom"], o["lsp_any"] = lsp_flags(P, A)
    o["ell"] = is_ellipsoidal(A[rows, dom], a_rv)
    o["p_dom"], o["a_dom"] = P[rows, dom], A[rows, dom]
    lspA = np.where(is_lsp_period(P, A), A, np.nan)
    o["amp_lsp"] = np.where(np.isfinite(lspA).any(1), np.nanmax(np.where(np.isfinite(lspA), lspA, -1), 1), np.nan)
    for c in ["ra", "dec", "l", "b", "parallax", "parallax_over_error", "ruwe",
              "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "phot_g_n_obs",
              "mh_xgboost"]:
        o[c] = df[c].to_numpy()
    o["mh_gspspec_strict"] = np.where(gspspec_good(df["flags_gspspec"]), df["mh_gspspec"], np.nan)
    o["M_RP"] = abs_mag(df["phot_rp_mean_mag"], df["parallax"])
    o["dist_pc"] = 1000 / o["parallax"]
    lmc = sep_deg(o["ra"], o["dec"], 80.89, -69.76) < 12
    smc = sep_deg(o["ra"], o["dec"], 13.19, -72.83) < 7
    o["mc"] = lmc | smc
    lw = ((o["l"] + 180) % 360) - 180
    o["bulge"] = (np.abs(lw) < 10) & (np.abs(o["b"]) < 10)
    return o


def main():
    o = base_table()
    if "--targets" in sys.argv:
        t = o[~o["mc"] & ~o["ell"] & (np.isfinite(o["mh_xgboost"]) | np.isfinite(o["mh_gspspec_strict"]))]
        t[["source_id", "ra", "dec"]].to_parquet(D / "stage3_targets.parquet")
        print(f"all {len(o)}, MC {o['mc'].sum()}, ELL {o['ell'].sum()}, targets {len(t)} "
              f"(xgb {np.isfinite(o.loc[t.index, 'mh_xgboost']).sum()})")
        return
    ir = pd.read_parquet(D / "stage3_ir.parquet")
    o = o.merge(ir[["source_id", "j_m_2mass", "h_m_2mass", "k_m_2mass", "w1mpro", "w2mpro", "w3mpro",
                    "wise_sep", "cc_flags"]], on="source_id", how="left")
    m = pd.read_parquet(D / "extmap_hp5.parquet")
    m = m[m["n"] >= 5]
    grid = np.full((12288, 50), np.nan)
    grid[m["hp5"].astype(int), m["dbin"].clip(0, 49).astype(int)] = m["a0_mean"]
    g = pd.DataFrame(grid.T).ffill().cummax().bfill().to_numpy().T   # monotone in distance
    hp5 = (o["source_id"].astype(np.int64) // 2**49).to_numpy()
    db = np.floor(10 * np.log10(o["dist_pc"].clip(1))).clip(0, 49).astype(int).to_numpy()
    o["A0_map"] = g[hp5, db]
    o.to_parquet(D / "stage3_stars.parquet")
    print(f"{len(o)} stars, Ks {np.isfinite(o['k_m_2mass']).mean():.3f}, A0_map {np.isfinite(o['A0_map']).mean():.3f}")


if __name__ == "__main__":
    main()
