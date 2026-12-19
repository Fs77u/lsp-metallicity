"""S1-S3 (pre-registered): SDSS-V DR19 astra 0.6.0 ASPCAP (and The Payne) x Gaia DR4 LPV.
Usage: python s1_dr19.py ASPCAP_SLIM.parquet PAYNE_SLIM.parquet DR17_FRESH_BUILD STAGE3_STARS LPV_CACHE.parquet OUT.json
Writes OUT_new_sample.parquet (DR19 stars not in the DR17 main sample) for s4_pooled.py."""
import io, json, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.io.votable import parse_single_table
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

asp, pay, b17, st3, cache, outp = sys.argv[1:7]
out = {}
a = pd.read_parquet(asp)
import os  # noqa: E402
KEEP_BAD = os.environ.get("KEEP_BAD") == "1"   # exploratory variant (s7): do not apply flag_bad / fe_h_flags
TWIDE = os.environ.get("TWIDE") == "1"         # exploratory variant (s7): Teff 3000-4700
q = (a.gaia_dr3_source_id > 0) & np.isfinite(a.fe_h) & (a.snr >= 70) & (a.logg < 2)
q &= a.teff.between(3000, 4700) if TWIDE else a.teff.between(3200, 4500)
if not KEEP_BAD:
    q &= ~a.flag_bad.astype(bool) & (a.fe_h_flags == 0)
a = a[q]
a = a[~((a.c_h - a.o_h) > 0.2).fillna(False)]  # [C/Fe]-[O/Fe] = [C/H]-[O/H]
a = a.sort_values("snr", ascending=False).drop_duplicates("gaia_dr3_source_id")
out["DR19 ASPCAP good cool giants"] = int(len(a)); out["  of which release sdss5 (best spectrum)"] = int((a.release == "sdss5").sum())

# DR4 LPV lookup by DR3 id (cached)
ids = a.gaia_dr3_source_id.astype(np.int64).to_numpy()
if Path(cache).exists():
    L = pd.read_parquet(cache)
else:
    Q = ("SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude, model_rv_amplitude "
         "FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})")
    def one(ch):
        for k in range(6):
            try:
                r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                                  data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=Q.format(",".join(map(str, ch)))))
                r.raise_for_status(); return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
            except Exception as e:  # noqa: BLE001
                print("retry", str(e)[:80], flush=True); time.sleep(8 * (k + 1))
        raise RuntimeError("failed")
    with ThreadPoolExecutor(4) as ex:
        L = pd.concat(list(ex.map(one, np.array_split(ids, len(ids) // 400 + 1))), ignore_index=True).rename(columns=str.lower)
    for c in L.columns:
        if L[c].dtype == object:
            L[c] = L[c].apply(lambda v: None if v is None else (list(np.asarray(v).ravel().astype(float)) if np.ndim(v) else v))
    L.to_parquet(cache)
L = L[L.score_lpv >= 3].copy()
cls = []
for f, amp, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
    P, A, _ = split_fourier(f, amp); dom, anyp, i = classify(P, A)
    rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
    cls.append((dom, anyp, A[i] if i >= 0 else np.nan, P[i] if i >= 0 else np.nan, rv1))
L[["lsp_dom", "lsp_any", "a_dom", "p_dom", "a_rv1"]] = pd.DataFrame(cls, index=L.index)
L["ell"] = eq9(L.a_dom, L.a_rv1)
d = a.merge(L.drop(columns=["model_phot_frequency", "model_g_amplitude", "model_rv_amplitude"]),
            left_on="gaia_dr3_source_id", right_on="source_id")
ra, dec = np.radians(d.ra), np.radians(d.dec)
def sep(r0, d0):
    r0, d0 = np.radians(r0), np.radians(d0)
    return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
d["mc"] = (sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)
w = pd.read_parquet(st3, columns=["source_id", "A0_map"])
d = d.merge(w.rename(columns={"source_id": "sid_w"}), left_on="gaia_dr3_source_id", right_on="sid_w", how="left")
d["AK"] = np.where(np.isfinite(d.A0_map), 0.078 * d.A0_map, 0.31 * d.ebv)  # pre-registered fallback; E(B-V)->A_K 0.31
with np.errstate(invalid="ignore", divide="ignore"):
    d["MKs"] = d.k_mag - np.clip(d.AK.fillna(0), 0, None) + 5 * np.log10(d.plx / 100)
out["x DR4 LPV score>=3"] = int(len(d)); out["  A_K from 3-D map / from E(B-V)"] = [int(np.isfinite(d.A0_map).sum()), int((~np.isfinite(d.A0_map)).sum())]
d = d[~d.mc & ~d.ell.astype(bool) & (d.plx / d.e_plx > 5) & (d.MKs < -4.5)].copy()
d["y"] = d.lsp_dom.astype(float); d["FE"] = d.fe_h.astype(float); d["TEFF"] = d.teff
# DR17 main sample (audit fresh build)
s = pd.read_parquet(b17); s = s[s.score_lpv >= 3]; m17 = base_cuts(s)
d["in_dr17_main"] = d.gaia_dr3_source_id.isin(m17.edr3_id)


def beta(dd, fe="FE", covs=()):
    lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, [fe, *covs], bins=lab); r = fit_logit(X, dd.y.to_numpy(float), n)
    lab2 = lum_bins(dd.MKs.to_numpy(float), 0.25, -9.0, None, 15)
    X2, n2, _ = design(dd, [fe, *covs], bins=lab2); r2 = fit_logit(X2, dd.y.to_numpy(float), n2)
    b, se = r.coef(fe)
    return {"n": int(len(dd)), "n_lsp": int(dd.y.sum()), "beta": b, "se": se, "z": b / se, "converged": bool(r.converged),
            "beta_merged_bins": r2.coef(fe)[0], "se_merged_bins": r2.coef(fe)[1]}


def verdict(r):
    if r["n"] < 300:
        return "gray (underpowered, n<300)" if r["beta"] < 0 else "fail"
    return "pass" if r["beta"] < 0 and r["z"] <= -2 else ("gray" if r["beta"] < 0 else "fail")


new = d[~d.in_dr17_main]
r1 = beta(new); out["S1 main: DR19 stars not in DR17 main sample (ASPCAP)"] = r1 | {"verdict": verdict(r1)}
out["S1 composition: release of best spectrum (sdss5/dr17)"] = new.release.value_counts().to_dict()
out["S1 +Teff"] = beta(new.assign(T=(new.TEFF - 3800) / 100), covs=("T",))
out["S2 all DR19 (ASPCAP)"] = beta(d)
ov = d[d.in_dr17_main].merge(m17[["edr3_id", "FE_H"]], left_on="gaia_dr3_source_id", right_on="edr3_id")
out["S2 overlap with DR17: median [Fe/H]_DR19 - DR17, LSP / non-LSP"] = [float((ov.FE - ov.FE_H)[ov.y == 1].median()),
                                                                      float((ov.FE - ov.FE_H)[ov.y == 0].median())]
out["S2 overlap n"] = int(len(ov))
# S3 The Payne
p = pd.read_parquet(pay)
p = p[(p.gaia_dr3_source_id > 0) & np.isfinite(p.fe_h) & ~p.flag_bad.astype(bool)].sort_values("snr", ascending=False).drop_duplicates("gaia_dr3_source_id")
dp = d.merge(p[["gaia_dr3_source_id", "fe_h"]].rename(columns={"fe_h": "fe_payne"}), on="gaia_dr3_source_id")
dp["FEP"] = dp.fe_payne.astype(float)
out["S3 The Payne, all DR19 stars with Payne"] = beta(dp, fe="FEP")
out["S3 ASPCAP, same stars"] = beta(dp)
dn = dp[~dp.in_dr17_main]
out["S3 The Payne, new stars"] = beta(dn, fe="FEP")
out["S3 ASPCAP, same new stars"] = beta(dn)
out["S3 corr(ASPCAP, Payne) LSP / non-LSP"] = [float(np.corrcoef(dp.FE[dp.y == 1], dp.FEP[dp.y == 1])[0, 1]),
                                               float(np.corrcoef(dp.FE[dp.y == 0], dp.FEP[dp.y == 0])[0, 1])]
new.assign(sid=new.gaia_dr3_source_id.astype(np.int64))[["sid", "MKs", "y", "FE", "TEFF"]].to_parquet(outp.replace(".json", "_new_sample.parquet"))
json.dump(out, open(outp, "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
