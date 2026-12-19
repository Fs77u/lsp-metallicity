"""U1 (pre-registered, audit/referee6/PREREGISTRATION.md, 9a5512e): independent temperature indicators.
Usage: python u1_temperature.py APOGEE_FROM_PROJECT.parquet H03.parquet GALAH_LPV.parquet DR19_NOFLAG.parquet LPV_CACHE_V10.parquet XGB.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "referee5")); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta, ivw, EDGES  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
import t_common as _tc
_b0 = beta
def beta(*a, **k):
    try:
        return _b0(*a, **k)
    except np.linalg.LinAlgError:
        return {"n": int(len(a[0])), "beta": float('nan'), "se": float('nan'), "error": "singular"}

ap, gs, glpv, d19, c19, xg, outp = sys.argv[1:8]
X = pd.read_parquet(xg); TX = dict(zip(X.sid.astype(np.int64), X.teff_xgboost))

s = pd.read_parquet(ap); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
A["AKs"] = A.AK_TARG.clip(lower=0); A["JK0"] = (A.J - A.K) - 1.5 * A.AKs; A["TX"] = A.edr3_id.astype(np.int64).map(TX)
G = pd.read_parquet(gs).rename(columns={"teff": "TEFF"})
G["JK0"] = (G.j_m - G.ks_m) - 1.5 * G.a_ks.clip(lower=0); G["TX"] = G.gaiadr3_source_id.astype(np.int64).map(TX)
N = pd.read_parquet(d19)
with np.errstate(invalid="ignore", divide="ignore"):
    N["AKs"] = (N.k_mag + 5 * np.log10(N.plx / 100) - N.MKs).clip(lower=0)
N["JK0"] = (N.j_mag - N.k_mag) - 1.5 * N.AKs; N["TX"] = N.sid.astype(np.int64).map(TX)
N["flagged"] = N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0)
S = {"APOGEE": A, "GALAH": G, "DR19_noflag": N, "DR19_prereg": N[~N.flagged]}
out = {"n": {k: int(len(v)) for k, v in S.items()},
       "coverage JK0 / XGB Teff": {k: [float(v.JK0.notna().mean()), float(v.TX.notna().mean())] for k, v in S.items()}}

# calibration of the (J-Ks)_0 cut on APOGEE: JK0 where median ASPCAP Teff = 3500 (and 3700) in bins of JK0
def jk_at(T):
    b = np.arange(0.9, 1.6, 0.02); c = 0.5 * (b[1:] + b[:-1]); med = []
    for lo, hi in zip(b[:-1], b[1:]):
        m = A[(A.JK0 >= lo) & (A.JK0 < hi)].TEFF
        med.append(m.median() if len(m) >= 10 else np.nan)
    med = np.array(med); ok = np.isfinite(med)
    return float(np.interp(-T, -med[ok], c[ok]))  # Teff decreases with colour
JK35, JK37 = jk_at(3500), jk_at(3700); out["JK0 cut (ASPCAP median 3500 / 3700 K)"] = [JK35, JK37]

def cub(D):
    z = ((D.JK0 - D.JK0.mean()) / D.JK0.std()).clip(-3, 3); return D.assign(jk1=z, jk2=z**2, jk3=z**3)

ua, ub, uc = {}, {}, {}
for k, D in S.items():
    r = {}
    r["no T, all"] = beta(D)
    Dt = D.dropna(subset=["TEFF"]).assign(t=lambda d: d.TEFF / 100)
    r["survey Teff: same-star no-T"] = beta(Dt); r["survey Teff"] = beta(Dt, covs=("FE", "t"))
    Dj = cub(D.dropna(subset=["JK0"]))
    r["JK0: same-star no-T"] = beta(Dj); r["JK0 linear"] = beta(Dj, covs=("FE", "jk1")); r["JK0 cubic"] = beta(Dj, covs=("FE", "jk1", "jk2", "jk3"))
    Dx = D.dropna(subset=["TX"]).assign(tx=lambda d: d.TX / 100)
    r["XGB: same-star no-T"] = beta(Dx); r["XGB Teff"] = beta(Dx, covs=("FE", "tx"))
    r["JK0+XGB same stars: no-T"] = beta(cub(D.dropna(subset=["JK0", "TX"])))
    ua[k] = r
    c = {}
    for lab, m in [("XGB>3500", D.TX > 3500), ("XGB>3700", D.TX > 3700), ("XGB<=3500", D.TX <= 3500),
                   ("JK0<cut3500 (warm)", D.JK0 < JK35), ("JK0<cut3700 (warm)", D.JK0 < JK37), ("JK0>=cut3500 (cool)", D.JK0 >= JK35),
                   ("survey Teff<=3500 (ref)", D.TEFF <= 3500), ("survey Teff>3500 (ref)", D.TEFF > 3500)]:
        c[lab] = beta(D[m.fillna(False)])
    ub[k] = c
    # (c) LSP - nonLSP temperature difference at fixed M_Ks bin and FE
    d = {}
    for lab, col, sc in [("survey Teff [K]", "TEFF", 1), ("XGB Teff [K]", "TX", 1), ("JK0 [mag]", "JK0", 1)]:
        dd = D.dropna(subset=[col, "FE", "MKs"])
        lab_bins = np.digitize(dd.MKs, EDGES); Bm = pd.get_dummies(lab_bins, prefix="b", drop_first=True).astype(float)
        M = np.column_stack([np.ones(len(dd)), dd.FE, dd.y, Bm.to_numpy()])
        coef, *_ = np.linalg.lstsq(M, dd[col].to_numpy(float), rcond=None)
        res = dd[col].to_numpy(float) - M @ coef; s2 = (res**2).sum() / (len(dd) - M.shape[1])
        cov = s2 * np.linalg.pinv(M.T @ M)
        d[lab] = {"n": int(len(dd)), "LSP-nonLSP": float(coef[2]), "se": float(np.sqrt(cov[2, 2])), "d/d[Fe/H]": float(coef[1])}
    uc[k] = d
out["(a) beta with temperature terms"] = ua; out["(b) cuts by independent indicator"] = ub; out["(c) LSP-nonLSP temperature at fixed M_Ks,[Fe/H]"] = uc

comb = {}
for dr in ("DR19_noflag", "DR19_prereg"):
    for key in ["no T, all", "survey Teff: same-star no-T", "survey Teff", "JK0: same-star no-T", "JK0 linear", "JK0 cubic", "XGB: same-star no-T", "XGB Teff"]:
        comb[f"{dr}: {key}"] = ivw([ua["APOGEE"][key], ua["GALAH"][key], ua[dr][key]])
    for key in ["XGB>3500", "XGB>3700", "JK0<cut3500 (warm)", "JK0<cut3700 (warm)", "JK0>=cut3500 (cool)", "XGB<=3500"]:
        comb[f"{dr}: {key}"] = ivw([ub["APOGEE"][key], ub["GALAH"][key], ub[dr][key]])
out["IVW"] = comb

def rule(r0, r1):
    if not (np.isfinite(r0["beta"]) and np.isfinite(r1["beta"])): return "n/a"
    frac = r1["beta"] / r0["beta"]; excl = abs(r1["beta"]) > 1.96 * r1["se"]
    if abs(frac - 1) <= 0.25 and excl: return f"robust (ratio {frac:.2f})"
    if frac < 0.5 and not excl: return f"temperature confound (ratio {frac:.2f})"
    return f"partial (ratio {frac:.2f})"
out["RULE"] = {"APOGEE JK0 linear": rule(ua["APOGEE"]["JK0: same-star no-T"], ua["APOGEE"]["JK0 linear"]),
               "APOGEE XGB": rule(ua["APOGEE"]["XGB: same-star no-T"], ua["APOGEE"]["XGB Teff"])}
for dr in ("DR19_noflag", "DR19_prereg"):
    out["RULE"][f"IVW({dr}) JK0 linear"] = rule(comb[f"{dr}: JK0: same-star no-T"], comb[f"{dr}: JK0 linear"])
    out["RULE"][f"IVW({dr}) XGB"] = rule(comb[f"{dr}: XGB: same-star no-T"], comb[f"{dr}: XGB Teff"])
cool = [ub["APOGEE"]["XGB<=3500"], ub["APOGEE"]["JK0>=cut3500 (cool)"]]
out["RULE"]["reversal <3500K (APOGEE, XGB / JK0 cool part)"] = [
    ("ASPCAP artefact" if r["beta"] <= 0 else ("real" if r["beta"] > 1.96 * r["se"] else "undecided")) for r in cool]
json.dump(out, open(outp, "w"), indent=1, default=float)
print(json.dumps(out["RULE"], indent=1))
