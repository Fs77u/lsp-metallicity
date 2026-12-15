"""Bulge step 3: LSP incidence and amplitudes vs XGBoost [M/H] in the old bulge (nearly fixed mass).

Decision rule (from the mixed-model thread, fixed before running, 2026-12-15): in the band just below the
RGB tip (0 <= dK < 1, dK = M_Ks - M_Ks,TRGB([M/H]), Ferraro+2006 M_K,tip = -6.92 - 0.62[M/H] as in PR #11),
  beta_mh (logit lsp_dom per dex, model with dK, field extinction, I) ~ 0  (|beta| < 0.3)  -> metallicity has
     no role at fixed mass: "mass-set drive" is the leading picture;
  beta_mh <= -0.3 (2 sigma)  -> a metallicity (thermostat) term remains: keep the two-layer model;
  beta_mh >= +0.3 (2 sigma)  -> pure metallicity works like the Magellanic Clouds (metal-poor = fewer LSP).
Also reported: dlog A / d[M/H] for the pulsation and the LSP (MCs: +0.47; Milky Way field: -0.34).

LSP from the OGLE catalogue periods (no light curves): P_s = shortest of P1..P3 above 8 d (pulsation);
a period is LSP-like if 150 < P < 3000 d and P >= 5 P_s. lsp_dom: the primary period (largest amplitude,
OGLE P1) is LSP-like; lsp_any: any of the three. Miras and ECL/ELL removed.
Ks extinction: per level-7 pixel, A_K = 0.528 * (median(J-Ks) of the pixel's LPVs - 1.20); DM = 14.50.
Writes results/stage3_bulge/bulge_lsp.csv
"""
from pathlib import Path
import sys, warnings
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402
warnings.simplefilter("ignore")
DM = 14.50


def prepare():
    b = pd.read_parquet(ROOT / "data" / "bulge_lpv_xgb.parquet")
    ir = pd.read_parquet(ROOT / "data" / "bulge_lpv_ir.parquet")[["source_id", "j_m_2mass", "k_m_2mass", "wise_sep"]]
    d = b.merge(ir.rename(columns={"source_id": "id"}), on="id", how="inner")
    d = d[~d.ell_flag & (d.type != "Mira") & d.gaia_mh_xgboost.notna() & d.k_m_2mass.notna() & d.j_m_2mass.notna()].copy()
    d["mh"] = d.gaia_mh_xgboost
    d["jk"] = d.j_m_2mass - d.k_m_2mass
    d["A_K"] = 0.528 * (d.groupby("pix").jk.transform("median") - 1.20)
    d["M_K"] = d.k_m_2mass - d.A_K - DM
    d["dK"] = d.M_K - (-6.92 - 0.62 * d.mh)
    P = d[["P1", "P2", "P3"]].to_numpy(float)
    A = d[["A1", "A2", "A3"]].to_numpy(float)
    Pv = np.where(P > 8, P, np.nan)
    Ps = np.nanmin(Pv, axis=1)
    lspl = (P > 150) & (P < 3000) & (P >= 5 * Ps[:, None])
    d["lsp_dom"] = lspl[:, 0]
    d["lsp_any"] = lspl.any(1)
    d["a_lsp"] = np.nanmax(np.where(lspl, A, np.nan), 1)
    d["a_pul"] = np.nanmax(np.where(~lspl & (P > 8), A, np.nan), 1)
    return d


def main():
    d = prepare()
    print(len(d), "stars; median [M/H]", d.mh.median(), "16-84%", d.mh.quantile([.16, .84]).values,
          "lsp_dom", d.lsp_dom.mean())
    rows = []
    for band, (lo, hi) in {"below tip 0..1": (0, 1), "below tip 0..1.8": (0, 1.8), "1..2 below": (1, 2),
                           "above tip -1..0": (-1, 0)}.items():
        for sub in ["all", "G<16.5", "|b|>3"]:
            s = d[(d.dK >= lo) & (d.dK < hi)]
            if sub == "G<16.5":
                s = s[s.gaia_phot_g_mean_mag < 16.5]
            elif sub == "|b|>3":
                from astropy.coordinates import SkyCoord
                import astropy.units as u
                bb = SkyCoord(s.ra.values * u.deg, s.dec.values * u.deg).galactic.b.deg
                s = s[np.abs(bb) > 3]
            if len(s) < 100:
                continue
            X = np.column_stack([np.ones(len(s)), s.mh, s.dK, s.A_K, s.I - 13])
            r = dict(band=band, subset=sub, n=len(s), mh_median=s.mh.median(), mh_sd=s.mh.std())
            for f in ["lsp_dom", "lsp_any"]:
                b, se = logistic_irls(X, s[f].astype(float))
                r[f"frac_{f}"] = s[f].mean(); r[f"beta_{f}"] = b[1]; r[f"se_{f}"] = se[1]
            for col in ["a_pul", "a_lsp"]:
                q = s[np.isfinite(s[col]) & (s[col] > 0)]
                Xq = np.column_stack([np.ones(len(q)), q.mh, q.dK, q.A_K])
                y = np.log10(q[col]); be, *_ = np.linalg.lstsq(Xq, y, rcond=None)
                res = y - Xq @ be; sq = np.sqrt(np.diag(res.var() * np.linalg.inv(Xq.T @ Xq)))
                r[f"dlog{col}_dmh"], r[f"se_{col}"] = be[1], sq[1]
            rows.append(r)
    out = pd.DataFrame(rows)
    p = ROOT / "results" / "stage3_bulge"; p.mkdir(parents=True, exist_ok=True)
    out.to_csv(p / "bulge_lsp.csv", index=False)
    with pd.option_context("display.width", 250):
        print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
