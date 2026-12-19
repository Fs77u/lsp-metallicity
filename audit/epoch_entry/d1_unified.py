"""D1 (PREREGISTRATION_EP3.md): one selection with DR4 parallaxes for APOGEE, GALAH and DR19-new.
Usage: python d1_unified.py APOGEE_FROM_PROJECT GALAH_GIANTS GALAH_LPV ASPCAP_SLIM DR19_LPV_CACHE STAGE3_STARS PLX_CACHE OUT.json"""
import io, json, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.io.votable import parse_single_table
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "referee5"))
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
apf, gg, gl, asp, c19, st3, plxc, outp = sys.argv[1:9]
W = pd.read_parquet(st3, columns=["source_id", "A0_map"]).rename(columns={"source_id": "wid"})
def mcflag(d):
    ra, dec = np.radians(d.ra), np.radians(d.dec)
    def sep(r0, d0):
        r0, d0 = np.radians(r0), np.radians(d0)
        return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
    return (sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)
def catclass(L):
    L = L[L.score_lpv >= 3].copy(); cls = []
    for f, amp, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
        P, A, _ = split_fourier(f, amp); dom, anyp, i = classify(P, A)
        rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
        cls.append((float(dom), bool(eq9(A[i] if i >= 0 else np.nan, rv1))))
    L[["y", "ell2"]] = pd.DataFrame(cls, index=L.index); return L[["source_id", "y", "ell2"]]
# APOGEE parent: all quality cuts, no parallax/M_Ks cut
s = pd.read_parquet(apf); s = s[s.score_lpv >= 3]
A = base_cuts(s, poe_min=-np.inf, mks_max=np.inf).rename(columns={"FE_H": "FE"})
A = pd.DataFrame({"id": A.edr3_id.astype("int64"), "K": A.K, "AK_s": A.AK_TARG.clip(lower=0), "FE": A.FE, "y": A.y, "ra": A.RA if "RA" in A else A.ra, "dec": A.DEC if "DEC" in A else A.dec})
# GALAH parent
g = pd.read_parquet(gg)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
g = g.merge(catclass(pd.read_parquet(gl)), left_on="gaiadr3_source_id", right_on="source_id")
g = g[~g.ell2 & ~mcflag(g)]
G = pd.DataFrame({"id": g.gaiadr3_source_id.astype("int64"), "K": g.ks_m, "AK_s": g.a_ks.clip(lower=0), "FE": g.fe_h, "y": g.y, "ra": g.ra, "dec": g.dec})
# DR19 parent (flag-free and flag-passing), new = not in the APOGEE parent
a = pd.read_parquet(asp)
qa = (a.gaia_dr3_source_id > 0) & np.isfinite(a.fe_h) & (a.snr >= 70) & (a.logg < 2) & a.teff.between(3200, 4500)
a = a[qa & ~((a.c_h - a.o_h) > 0.2).fillna(False)].sort_values("snr", ascending=False).drop_duplicates("gaia_dr3_source_id")
a = a.merge(catclass(pd.read_parquet(c19)), left_on="gaia_dr3_source_id", right_on="source_id")
a = a[~a.ell2 & ~mcflag(a)]
a["flagged"] = a.flag_bad.astype(bool) | (a.fe_h_flags != 0)
N = pd.DataFrame({"id": a.gaia_dr3_source_id.astype("int64"), "K": a.k_mag, "AK_s": 0.31 * a.ebv, "FE": a.fe_h, "y": a.y, "ra": a.ra, "dec": a.dec, "flagged": a.flagged})
N = N[~N.id.isin(A.id)]
# DR4 parallaxes
ids = np.unique(np.concatenate([A.id, G.id, N.id]))
if Path(plxc).exists():
    P = pd.read_parquet(plxc)
else:
    Q = "SELECT source_id, parallax, parallax_error, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE source_id IN ({})"
    def one(ch):
        for k in range(6):
            try:
                r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=Q.format(",".join(map(str, ch)))))
                r.raise_for_status(); return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
            except Exception as e:  # noqa: BLE001
                print("retry", str(e)[:80], flush=True); time.sleep(8 * (k + 1))
        raise RuntimeError("failed")
    with ThreadPoolExecutor(4) as ex:
        P = pd.concat(list(ex.map(one, np.array_split(ids, len(ids) // 500 + 1))), ignore_index=True)
    P.columns = [c.lower() for c in P.columns]; P.to_parquet(plxc)
out = {"parents": {"APOGEE": int(len(A)), "GALAH": int(len(G)), "DR19 new": int(len(N))}, "DR4 parallaxes found": int(len(P)), "ids": int(len(ids))}
def unify(D):
    D = D.merge(P, left_on="id", right_on="source_id", how="inner").merge(W, left_on="id", right_on="wid", how="left")
    D["AK"] = np.where(np.isfinite(D.A0_map), 0.078 * D.A0_map, D.AK_s)
    with np.errstate(invalid="ignore", divide="ignore"):
        D["MKs"] = D.K - np.clip(D.AK.fillna(0), 0, None) + 5 * np.log10(D.parallax / 100)
    D["poe"] = D.parallax / D.parallax_error
    return D[(D.poe > 5) & (D.MKs < -4.5) & np.isfinite(D.FE)].copy()
S = {"APOGEE": unify(A), "GALAH": unify(G), "DR19_noflag": unify(N)}; S["DR19_flagpass"] = S["DR19_noflag"][~S["DR19_noflag"].flagged.astype(bool)]
def b(D):
    lab = lum_bins(D.MKs.to_numpy(float), 0.25, -9.0, None, 15); X, n, _ = design(D, ["FE"], bins=lab)
    r = fit_logit(X, D.y.to_numpy(float), n); be, se = r.coef("FE"); return {"n": int(len(D)), "n_lsp": int(D.y.sum()), "beta": be, "se": se}
def meta(rs):
    bb = np.array([r["beta"] for r in rs]); vv = np.array([r["se"] for r in rs]) ** 2; w = 1 / vv
    m = float((w * bb).sum() / w.sum()); Qv = float((w * (bb - m) ** 2).sum()); k = len(bb)
    tau2 = max(0.0, (Qv - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())); ws = 1 / (vv + tau2); mu = float((ws * bb).sum() / ws.sum())
    from scipy import stats
    q = float((ws * (bb - mu) ** 2).sum() / (k - 1)); se_hk = float(np.sqrt(max(q, 1e-12) / ws.sum())); t = stats.t.ppf(0.975, k - 1)
    return {"IVW": m, "IVW se": float(np.sqrt(1 / w.sum())), "Q": Qv, "tau2": tau2, "RE": mu, "RE 95% HK": [mu - t * se_hk, mu + t * se_hk]}
for k, D in S.items():
    out[k] = b(D)
for dr in ("DR19_noflag", "DR19_flagpass"):
    rs = [out["APOGEE"], out["GALAH"], out[dr]]; mm = meta(rs); out[f"meta with {dr}"] = mm
    out[f"D1 rule with {dr}"] = ("heterogeneity produced by the selection" if mm["Q"] < 5.99 and (mm["RE 95% HK"][1] < 0 or mm["RE 95% HK"][0] > 0)
                                else ("heterogeneity not produced by the selection" if mm["Q"] > 5.99 else "descriptive"))
# parallax-precision split in |dK|<0.3
for k, D in S.items():
    D = D.assign(dK=D.MKs - (-6.92 - 0.62 * D.FE)); D = D[D.dK.abs() < 0.3]
    for lab, sel in [("poe>10", D.poe > 10), ("5<poe<=10", D.poe <= 10)]:
        try:
            out[f"|dK|<0.3 {k} {lab}"] = b(D[sel])
        except Exception as e:  # noqa: BLE001
            out[f"|dK|<0.3 {k} {lab}"] = {"n": int(sel.sum()), "error": repr(e)[:60]}
json.dump(out, open(outp, "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
