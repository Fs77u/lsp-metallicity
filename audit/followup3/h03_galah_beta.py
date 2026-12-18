"""GALAH DR4 replication (pre-registered, PREREGISTRATION.md). Usage:
python h03_galah_beta.py GALAH.parquet GALAH_LPV.parquet APOGEE_SLIM.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402
from auditlib.sample import STAR_BAD  # noqa: E402

rng = np.random.default_rng(1218)
g = pd.read_parquet(sys.argv[1]); L = pd.read_parquet(sys.argv[2]); a = pd.read_parquet(sys.argv[3])
out = {}
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)]
g = g.sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
L = L[L.score_lpv >= 3].copy()
cls = []
for f, amp, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
    P, A, _ = split_fourier(f, amp)
    dom, anyp, i = classify(P, A)
    rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
    cls.append((dom, anyp, A[i] if i >= 0 else np.nan, P[i] if i >= 0 else np.nan, rv1))
L[["lsp_dom", "lsp_any", "a_dom", "p_dom", "a_rv1"]] = pd.DataFrame(cls, index=L.index)
L["ell"] = eq9(L.a_dom, L.a_rv1)
d = g.merge(L, left_on="gaiadr3_source_id", right_on="source_id", how="inner")
ra, dec = np.radians(d.ra), np.radians(d.dec)
def sep(r0, d0):
    r0, d0 = np.radians(r0), np.radians(d0)
    return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
d["mc"] = (sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)
with np.errstate(invalid="ignore", divide="ignore"):
    d["MKs"] = d.ks_m - np.clip(d.a_ks.fillna(0), 0, None) + 5 * np.log10(d.parallax / 100)
out["counts"] = {"galah_good_giants": int(len(g)), "x DR4 LPV score>=3": int(len(d)), "MC": int(d.mc.sum()), "ELL": int(d.ell.sum())}
d = d[~d.mc & ~d.ell & (d.parallax / d.parallax_error > 5) & (d.MKs < -4.5)].copy()
d["y"] = d.lsp_dom.astype(float); d["FE"] = d.fe_h.astype(float)
out["counts"]["final sample"] = int(len(d)); out["counts"]["LSP"] = int(d.y.sum())
d.drop(columns=[c for c in d.columns if d[c].dtype == object]).to_parquet(sys.argv[4].replace(".json", "_sample.parquet"))


def beta(dd, covs=("FE",), y="y", paper_bins=True):
    if paper_bins:
        lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    else:
        lab = lum_bins(dd.MKs.to_numpy(float), 0.25, -9.0, None, 15)
    X, n, _ = design(dd, list(covs), bins=lab)
    r = fit_logit(X, dd[y].astype(float).to_numpy(), n)
    b, se = r.coef("FE")
    return {"n": int(len(dd)), "n_lsp": int(dd[y].sum()), "beta": b, "se": se, "z": b / se, "converged": bool(r.converged),
            "diff_from_APOGEE_-0.36_in_sigma": (b + 0.36) / np.hypot(se, 0.12)}


def verdict(r):
    return "pass" if r["beta"] < 0 and r["z"] <= -2 else ("gray" if r["beta"] < 0 else "fail")


g1 = beta(d); g1m = beta(d, paper_bins=False)
out["G1 main"] = g1 | {"verdict": verdict(g1)}
out["G1 merged bins (convergence check)"] = g1m
out["G1 lsp_any"] = beta(d, y="lsp_any")
# G2: GALAH-only stars
af = a[(a.GAIAEDR3_SOURCE_ID > 0) & np.isfinite(a.FE_H)]
d2 = d[~d.gaiadr3_source_id.isin(af.GAIAEDR3_SOURCE_ID)]
out["G2 GALAH-only stars"] = beta(d2) | {"verdict": verdict(beta(d2))}
# G4: + Teff, D, offset scan
d["T"] = (d.teff - 3800) / 100
out["G4 +Teff"] = beta(d, covs=("FE", "T"))
E = np.arange(-9.0, -4.5 + 1e-9, 0.25); lab = np.digitize(d.MKs, E)
dm = d.groupby(lab).apply(lambda x: pd.Series({"d": x.FE[x.y == 1].mean() - x.FE[x.y == 0].mean(),
                                                 "w": min((x.y == 1).sum(), (x.y == 0).sum())}), include_groups=False).dropna()
out["G4 D (LSP - nonLSP, same M_Ks bin, weighted)"] = float(np.average(dm.d, weights=dm.w))
scan = {}
for s in np.arange(0, 0.101, 0.005):
    r = beta(d.assign(FE=d.FE + s * d.y))
    scan[f"{s:.3f}"] = [r["beta"], r["se"]]
out["G4 offset scan (LSP stars +s dex)"] = scan
out["G4 offset where 2 sigma is lost"] = next((float(k) for k, (b, se) in scan.items() if b / se > -2), None)
# G3: stars in both surveys
flag = a.ASPCAPFLAG.fillna(0).astype(np.int64)
aa = a[(a.GAIAEDR3_SOURCE_ID > 0) & (a.SNR >= 70) & ((flag & STAR_BAD) == 0) & np.isfinite(a.FE_H) & (a.FE_H_FLAG == 0)]
aa = aa.sort_values("SNR", ascending=False).drop_duplicates("GAIAEDR3_SOURCE_ID")
b3 = d.merge(aa[["GAIAEDR3_SOURCE_ID", "FE_H", "TEFF"]], left_on="gaiadr3_source_id", right_on="GAIAEDR3_SOURCE_ID")
b3["D"] = b3.FE_H - b3.FE
res3 = {"n": int(len(b3)), "n_lsp": int(b3.y.sum())}
if len(b3) >= 10 and 2 <= b3.y.sum() < len(b3) - 1:
    def fit3(bb):
        lab = np.unique(np.digitize(bb.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.5)), return_inverse=True)[1]
        X = np.column_stack([np.eye(lab.max() + 1)[lab], bb.y.to_numpy(float)])
        return np.linalg.lstsq(X, bb.D.to_numpy(float), rcond=None)[0][-1]
    est = fit3(b3); vals = []
    for _ in range(2000):
        bb = b3.iloc[rng.integers(0, len(b3), len(b3))]
        if 0 < bb.y.sum() < len(bb):
            vals.append(fit3(bb))
    se = float(np.std(vals, ddof=1))
    res3.update({"LSP-specific difference of (APOGEE - GALAH) [dex]": float(est), "se": se,
                 "median D LSP / nonLSP": [float(b3.D[b3.y == 1].median()), float(b3.D[b3.y == 0].median())],
                 "corr(FE_H_APOGEE, fe_h_GALAH)": float(np.corrcoef(b3.FE_H, b3.FE)[0, 1]),
                 "APOGEE beta on these stars": beta(b3.assign(FE=b3.FE_H.astype(float))),
                 "GALAH beta on these stars": beta(b3)})
out["G3 overlap APOGEE-GALAH"] = res3
json.dump(out, open(sys.argv[4], "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if "scan" not in k}, indent=1, default=float))
