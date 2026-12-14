"""POST-HOC (not pre-registered) check of P5/P6 after the verdicts were in:
does the known XGBoost [M/H] bias for dusty stars (dusty stars read ~0.37 dex
too metal-poor, PR #5) drive the P5/P6 slopes? Repeats P5/P6 on dust-poor
stars, E(Ks-W3) < 0.1, using the RV-LPV x AllWISE match shared in
/mnt/project-files/anomaly-data/lpv_allwise.csv.gz (anomaly thread).
E(Ks-W3) = Ks-W3 minus the 20th percentile of Ks-W3 in 20 BP-RP quantile bins.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("m", ROOT / "scripts" / "stage3_predictions" / "10_test_p4_p6.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
WISE = Path("/mnt/project-files/anomaly-data/lpv_allwise.csv.gz")


def excess(d):
    ok = np.isfinite(d["k_w3"]) & np.isfinite(d["bp_rp"]) & d["cc_ok"]
    bins = np.quantile(d.loc[ok, "bp_rp"], np.linspace(0, 1, 21))
    idx = np.clip(np.digitize(d["bp_rp"], bins) - 1, 0, 19)
    loc = d[ok].groupby(idx[ok.to_numpy()])["k_w3"].quantile(0.2)
    mid = 0.5 * (bins[1:] + bins[:-1])
    base = np.interp(d["bp_rp"], mid[loc.index], loc.to_numpy())
    return np.where(ok, d["k_w3"] - base, np.nan)


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    w = pd.read_csv(WISE)[["source_id", "k_m_2mass", "w3mpro", "cc_flags"]]
    rows = []
    for name, strict, src in [("xgboost", False, "xgboost"), ("gspspec_strict", True, "gspspec")]:
        d = m.sample(df, src, strict).merge(w, on="source_id", how="left")
        d["k_w3"] = d["k_m_2mass"] - d["w3mpro"]
        d["cc_ok"] = d["cc_flags"].astype(str).str[2].eq("0")
        d["E"] = excess(d)
        for lab, sel in [("has_wise", np.isfinite(d["E"])), ("dust_poor E<0.1", d["E"] < 0.1),
                         ("dusty E>=0.1", d["E"] >= 0.1)]:
            dd = d[sel]
            o5 = m.p5(dd)
            o6 = m.p6(dd)
            rows.append(dict(mh=name, subset=lab, n_p5=o5["n"], b_ratio=o5["b_ratio"], se_ratio=o5["se_ratio"],
                             b_logK=o5["b_logK"], se_logK=o5["se_logK"], b_logA=o5["b_logA"], se_logA=o5["se_logA"],
                             n_p6=o6["n"], b_p6=o6["b"], se_p6=o6["se"]))
    out = pd.DataFrame(rows)
    out.to_csv(m.OUT / "p5_p6_posthoc_dust.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__" and "--p4" not in sys.argv:
    main()


def p4_dust():
    """Also post hoc: P4 gamma* on the AllWISE-matched and dust-poor subsets."""
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    w = pd.read_csv(WISE)[["source_id", "k_m_2mass", "w3mpro", "cc_flags"]]
    d = m.sample(df, "xgboost", False).merge(w, on="source_id", how="left")
    d["k_w3"] = d["k_m_2mass"] - d["w3mpro"]
    d["cc_ok"] = d["cc_flags"].astype(str).str[2].eq("0")
    d["E"] = excess(d)
    rows = []
    for lab, sel in [("has_wise", np.isfinite(d["E"])), ("dust_poor E<0.1", d["E"] < 0.1)]:
        r, gs, gse = m.p4(d[sel])
        rows.append(dict(subset=lab, n=int(sel.sum()), gamma_star=gs, se=gse,
                         beta_g1=float(r.loc[np.isclose(r.gamma_cut, 1.0), "beta"].iloc[0])))
    out = pd.DataFrame(rows)
    out.to_csv(m.OUT / "p4_posthoc_dust.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__" and "--p4" in sys.argv:
    p4_dust()
