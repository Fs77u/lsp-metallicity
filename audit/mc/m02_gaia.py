"""MC tension test, step 2 (T1, S1): Gaia DR4 LPVs in the Clouds, LSP defined exactly as in the paper.

Pre-registered in audit/mc/PREREGISTRATION.md. Input: data/mc_lpv.parquet from scripts/stage2_metal/02_fetch_mc_lpv.py
(fetched 2026-12-18 with /root/work/fetch_mc.py = the same query, 4 pixels in parallel).
Membership as in scripts/stage2_metal/07_mc_compare.py. LSP / ELL: audit/auditlib/lspclass.py (independent code).
Writes audit/mc/results/m02_gaia.json and results/mc_sample_summary.csv
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402

CLOUDS = {
    "LMC": dict(ra=80.89, dec=-69.76, r=8.0, pmra=1.85, pmdec=0.30, dm=18.477, arp=0.13),
    "SMC": dict(ra=13.19, dec=-72.83, r=4.0, pmra=0.73, pmdec=-1.23, dm=18.977, arp=0.08),
}
BANDS = {"main": (-3.8, -2.9), "bright_half": (-3.8, -3.35), "agb_low": (-4.5, -3.8)}


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def load():
    df = pd.read_parquet(ROOT / "data" / "mc_lpv.parquet")
    df["cloud"] = None
    for name, c in CLOUDS.items():
        m = ((angsep(df.ra, df.dec, c["ra"], c["dec"]) < c["r"])
             & (np.hypot(df.pmra - c["pmra"], df.pmdec - c["pmdec"]) < 1.0) & ~(df.parallax_over_error > 5))
        df.loc[m, "cloud"] = name
    df = df[df.cloud.notna()].reset_index(drop=True)
    res = []
    for f, amp, arv in zip(df.model_phot_frequency, df.model_g_amplitude, df.model_rv_amplitude):
        P, A, _ = split_fourier(f, amp)
        dom, anyp, i = classify(P, A)
        rv = np.asarray(arv, float).ravel() if arv is not None else np.array([])
        res.append((dom, anyp, A[i] if i >= 0 else np.nan, rv[0] if rv.size else np.nan))
    r = pd.DataFrame(res, columns=["lsp_dom", "lsp_any", "a_dom", "a_rv1"])
    df = pd.concat([df, r], axis=1)
    df["ell"] = eq9(df.a_dom, df.a_rv1)
    df["M_RP"] = df.phot_rp_mean_mag - df.cloud.map({k: v["dm"] for k, v in CLOUDS.items()}) \
        - df.cloud.map({k: v["arp"] for k, v in CLOUDS.items()})
    df["smc"] = (df.cloud == "SMC").astype(float)
    df["is_c"] = df.chemical_type.astype(str).str.strip().str.upper().str.startswith("C")
    df["y"] = df.lsp_dom.astype(float)
    df["lnobs"] = np.log10(df.phot_g_n_obs.clip(lower=1))
    return df[~df.ell & ~df.is_c & np.isfinite(df.a_dom)].copy(), df


def fit(d, lo, covs=("smc",), weights=None):
    lab = np.unique(np.floor((d.M_RP.to_numpy() - lo) / 0.1).astype(int), return_inverse=True)[1]
    X, names, _ = design(d, list(covs), bins=lab)
    r = fit_logit(X, d.y.to_numpy(float), names, weights=weights)
    b, se = r.coef("smc")
    return dict(n_lmc=int((d.smc == 0).sum()), n_smc=int(d.smc.sum()), lsp_frac_lmc=float(d.y[d.smc == 0].mean()),
                lsp_frac_smc=float(d.y[d.smc == 1].mean()), lnOR=b, se=se, OR=float(np.exp(b)), converged=bool(r.converged))


def main():
    d, full = load()
    out = {"chemical_type_values": full.chemical_type.astype(str).value_counts().to_dict(),
           "n_members": full.cloud.value_counts().to_dict(), "n_after_cuts": d.cloud.value_counts().to_dict()}
    apm = pd.read_csv(HERE / "results" / "apogee_mrp_main.csv").M_RP.to_numpy()
    for band, (lo, hi) in BANDS.items():
        b = d[(d.M_RP > lo) & (d.M_RP < hi)].copy()
        out[f"T1_{band}"] = fit(b, lo)
        out[f"T1n_{band}"] = fit(b, lo, covs=("smc", "lnobs"))
        out[f"xgb_median_{band}"] = {c: float(b.loc[b.cloud == c, "mh_xgboost"].median()) for c in CLOUDS}
        out[f"xgb_n_{band}"] = {c: int(b.loc[b.cloud == c, "mh_xgboost"].notna().sum()) for c in CLOUDS}
        out[f"G_median_{band}"] = {c: float(b.loc[b.cloud == c, "phot_g_mean_mag"].median()) for c in CLOUDS}
        if band == "main":
            edges = np.arange(lo, hi + 1e-9, 0.1)
            ha = np.histogram(apm, edges)[0] / len(apm)
            w = np.zeros(len(b))
            k = np.clip(np.digitize(b.M_RP, edges) - 1, 0, len(ha) - 1)
            for c in (0.0, 1.0):
                m = (b.smc == c).to_numpy()
                hc = np.bincount(k[m], minlength=len(ha)) / m.sum()
                w[m] = np.where(hc[k[m]] > 0, ha[k[m]] / hc[k[m]], 0)
            out["T1w_main"] = fit(b, lo, weights=w)
            out["apogee_mrp_hist_main"] = ha.tolist()
    (HERE / "results").mkdir(exist_ok=True)
    json.dump(out, open(HERE / "results" / "m02_gaia.json", "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
