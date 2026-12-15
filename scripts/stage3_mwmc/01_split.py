"""Stage 3, MW vs MC discrepancy, step 1: split the Galactic sample by population,
age proxy, [M/H] range and luminosity band.

Why: in the Galaxy (Gaia DR4, 3 kpc) metal-poor LPVs show more LSPs at fixed luminosity
(beta = -0.88/dex in -3.8 < M_RP < -2), but OGLE-III finds the metal-poor SMC with *fewer*
LSPs than the LMC just below the RGB tip (odds ratio 0.6-0.9, PR #9). Candidates:
  H_age   the Galactic slope is age/mass, not metallicity (metal-poor = old thick disc)
  H_range the effect lives at [M/H] > -0.3 and is flat/reversed in the MC range (-1.0..-0.4)
  H_lum   the Galactic effect sits in -2.9 < M_RP < -2, fainter than the OGLE comparison
  H_ext   uncorrected extinction (metal-rich stars sit at low |b|) fakes the slope (step 2)

Decision rules, fixed before running (2026-12-14):
  H_age supported if, in the thin disc alone (Bensby TD/D < 0.1), |beta| < 0.3 or beta is
     within 2 sigma of 0, AND the kinematic-age term (log v_pec) is > 3 sigma with the
     sign "hotter = more LSP" and shrinks |beta| by >= 50 % when added to the full sample.
  H_age rejected if thin-disc beta is within 1.5 sigma of the full-sample beta and the
     age term changes beta by < 25 %.
  H_range supported if beta in -1.1 <= [M/H] < -0.3 is >= 0 (or > 2 sigma shallower
     than in [M/H] >= -0.3).
  H_lum supported if beta in -3.8 < M_RP < -2.9 is > 2 sigma shallower than in
     -2.9 < M_RP < -2 and consistent with 0.
Main [M/H] = XGBoost; strict GSP-Spec repeated as a check. LSP = lsp_dom (stage 1).
Writes results/stage3_mwmc/split.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, design, load  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

BANDS = {"main -3.8..-2": (-3.8, -2.0), "MC-matched -3.8..-2.9": (-3.8, -2.9),
         "faint -2.9..-2": (-2.9, -2.0), "AGB <-3.8": (-9, -3.8)}


def fit(dd, extra=(), names=(), flag="lsp_dom"):
    X, nm = design(dd, extra, names)
    b, se = logistic_irls(X, dd[flag].astype(float))
    return dict(zip(nm, b)), dict(zip(nm, se))


def main():
    rows = []

    def add(tag, band, subset, dd, extra=(), names=(), flag="lsp_dom"):
        if len(dd) < 60 or dd[flag].sum() < 10:
            return
        b, se = fit(dd, extra, names, flag)
        r = dict(mh_source=tag, band=band, subset=subset, flag=flag, n=len(dd),
                 frac_lsp=dd[flag].mean(), mh_median=dd["mh"].median(),
                 beta_mh=b["mh"], se_mh=se["mh"])
        for k in names:
            r[f"beta_{k}"], r[f"se_{k}"] = b[k], se[k]
        rows.append(r)

    for tag, src, strict in [("xgboost", "xgboost", False), ("gspspec_strict", "gspspec", True)]:
        d = load(src, strict)
        print(tag, len(d), d["pop"].value_counts().to_dict())
        for band, (lo, hi) in BANDS.items():
            db = d[(d["M_RP"] >= lo) & (d["M_RP"] < hi)]
            add(tag, band, "all", db)
            kin = db[db["pop"] != "nokin"]
            add(tag, band, "with_kin", kin)
            for p in ["thin", "mid", "thick", "halo"]:
                add(tag, band, f"pop={p}", kin[kin["pop"] == p])
            # age proxies at fixed [M/H]
            lv = np.log10(kin["v_pec"].clip(lower=5))
            add(tag, band, "with_kin +log_vpec", kin, [lv - 1.5], ["log_vpec"])
            add(tag, band, "with_kin +thick", kin, [(kin["pop"].isin(["thick", "halo"])).astype(float)], ["thick"])
            az = np.abs(kin["z_gc"])
            add(tag, band, "with_kin +absz", kin, [az], ["absz"])
            fa = kin[np.isfinite(kin.get("age_flame", np.nan)) & (kin.get("age_flame", 0) > 0)] \
                if "age_flame" in kin else kin.iloc[:0]
            add(tag, band, "flame +log_age", fa, [np.log10(fa["age_flame"]) if len(fa) else []], ["log_age"])
            # [M/H] ranges
            add(tag, band, "mh>=-0.3", db[db["mh"] >= -0.3])
            add(tag, band, "-1.1<=mh<-0.3", db[(db["mh"] >= -1.1) & (db["mh"] < -0.3)])
            add(tag, band, "thin & mh>=-0.3", kin[(kin["pop"] == "thin") & (kin["mh"] >= -0.3)])
            add(tag, band, "thin & -1.1<=mh<-0.3", kin[(kin["pop"] == "thin") & (kin["mh"] >= -1.1) & (kin["mh"] < -0.3)])
    out = pd.DataFrame(rows)
    p = ROOT / "results" / "stage3_mwmc"
    p.mkdir(parents=True, exist_ok=True)
    out.to_csv(p / "split.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(out.drop(columns=[c for c in out.columns if c.startswith("se_") and c != "se_mh"]).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
