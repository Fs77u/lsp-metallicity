"""Q1 (quiet-LSP test across three surveys) and Q2 (cut sensitivity), pre-registered in PREREGISTRATION.md.
Usage: python q1_q2.py DR17_FRESH GALAH_RAW GALAH_LPV GALAH_H03_SAMPLE DR19_NEW_SAMPLE DR19_LPV_CACHE OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier, classify  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

b17, graw, glpv, gs, d19, c19, outp = sys.argv[1:8]


def beta(dd, fe="FE", y="y"):
    lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, [fe], bins=lab); r = fit_logit(X, dd[y].astype(float).to_numpy(), n)
    b, se = r.coef(fe)
    return {"n": int(len(dd)), "n_lsp": int(dd[y].sum()), "beta": float(b), "se": float(se)}


s = pd.read_parquet(b17); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})[["MKs", "y", "FE", "a_dom", "TEFF"]]
G = pd.read_parquet(gs)[["MKs", "y", "FE", "a_dom", "teff"]].rename(columns={"teff": "TEFF"})
N = pd.read_parquet(d19)
L = pd.read_parquet(c19)
amp = {}
for sid, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude):
    P, Am, _ = split_fourier(f, a); _, _, i = classify(P, Am); amp[int(sid)] = Am[i] if i >= 0 else np.nan
N["a_dom"] = N.sid.map(amp)
out = {"Q1": {}}
comb = {"all": [], "quiet": [], "loud": []}
for name, D in [("APOGEE_DR17", A), ("GALAH_DR4", G), ("SDSSV_DR19_new", N)]:
    D = D.dropna(subset=["MKs", "y", "FE", "a_dom"])
    lsp = D[D.y == 1]; q1, q2 = lsp.a_dom.quantile([1 / 3, 2 / 3])
    r_all = beta(D)
    r_q = beta(D[(D.y == 0) | (D.a_dom <= q1)])
    r_l = beta(D[(D.y == 0) | (D.a_dom >= q2)])
    out["Q1"][name] = {"all": r_all, "quiet (lowest third of LSP amplitude)": r_q, "loud (top third)": r_l,
                       "LSP amplitude tercile edges [mag]": [float(q1), float(q2)]}
    comb["all"].append(r_all); comb["quiet"].append(r_q); comb["loud"].append(r_l)


def ivw(rs):
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["beta"] for r in rs])
    return {"beta": float((w * b).sum() / w.sum()), "se": float(1 / np.sqrt(w.sum()))}


out["Q1"]["combined"] = {k: ivw(v) for k, v in comb.items()}
c = out["Q1"]["combined"]
zq = c["quiet"]["beta"] / c["quiet"]["se"]
dqa = (c["quiet"]["beta"] - c["all"]["beta"]) / np.hypot(c["quiet"]["se"], c["all"]["se"])  # conservative (ignores overlap)
out["Q1"]["verdict"] = ("does not support bias" if zq <= -2 and abs(dqa) < 2 else
                        "supports bias" if dqa >= 2 else "gray")
out["Q1"]["z_quiet"] = float(zq); out["Q1"]["(quiet-all)/sigma, conservative"] = float(dqa)

# Q2 cut sensitivity
q2 = {}
q2["DR17 paper cuts"] = beta(A)
q2["DR17 Teff 3000-4700"] = beta(base_cuts(s, teff=(3000, 4700)).rename(columns={"FE_H": "FE"}))
q2["DR17 S/N>=50"] = beta(base_cuts(s, snr_min=50).rename(columns={"FE_H": "FE"}))
q2["DR17 Teff 3000-4700 & S/N>=50"] = beta(base_cuts(s, teff=(3000, 4700), snr_min=50).rename(columns={"FE_H": "FE"}))
# GALAH variants: rebuild with relaxed cuts by re-running the h03 construction inline
g = pd.read_parquet(graw); Lg = pd.read_parquet(glpv); Lg = Lg[Lg.score_lpv >= 3].copy()
cls = []
for f, a, arv in zip(Lg.model_phot_frequency, Lg.model_g_amplitude, Lg.model_rv_amplitude):
    P, Am, _ = split_fourier(f, a); dom, anyp, i = classify(P, Am)
    rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
    cls.append((dom, Am[i] if i >= 0 else np.nan, rv1))
Lg[["lsp_dom", "a_dom", "a_rv1"]] = pd.DataFrame(cls, index=Lg.index)
from auditlib.lspclass import eq9  # noqa: E402
Lg["ell"] = eq9(Lg.a_dom, Lg.a_rv1)


def galah(flag_sp=True, teff=(3200, 4500)):
    q = (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(*teff) & (g.gaiadr3_source_id > 0)
    if flag_sp:
        q &= g.flag_sp == 0
    gg = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
    d = gg.merge(Lg, left_on="gaiadr3_source_id", right_on="source_id")
    ra, dec = np.radians(d.ra), np.radians(d.dec)
    def sep(r0, d0):
        r0, d0 = np.radians(r0), np.radians(d0)
        return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
    mc = (sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)
    with np.errstate(invalid="ignore", divide="ignore"):
        d["MKs"] = d.ks_m - np.clip(d.a_ks.fillna(0), 0, None) + 5 * np.log10(d.parallax / 100)
    d = d[~mc & ~d.ell & (d.parallax / d.parallax_error > 5) & (d.MKs < -4.5)].copy()
    d["y"] = d.lsp_dom.astype(float); d["FE"] = d.fe_h.astype(float)
    return beta(d)


q2["GALAH pre-registered cuts"] = galah()
q2["GALAH without flag_sp"] = galah(flag_sp=False)
q2["GALAH Teff 3000-4700"] = galah(teff=(3000, 4700))
q2["GALAH without flag_sp, Teff 3000-4700"] = galah(False, (3000, 4700))
out["Q2"] = q2
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
