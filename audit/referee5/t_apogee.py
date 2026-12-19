"""T1, T2, T3, T4 (APOGEE part) and the Eq.10 + Teff check on stars with >=2 periods. Pre-registered (358951d).
Usage: python t_apogee.py BUILD_FRESH.parquet H03_SAMPLE.parquet APOGEE_SLIM.parquet OUT.json"""
import io, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
from scipy.stats import ks_2samp
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta, ivw, apuls, APBINS, in_bin, EDGES  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402
from auditlib.logit import fit_logit, design  # noqa: E402

bf, gs, slim, outp = sys.argv[1:5]
s = pd.read_parquet(bf); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
A["PA"] = [split_fourier(f, a)[:2] for f, a in zip(A.model_phot_frequency, A.model_g_amplitude)]
v = [apuls(pa) for pa in A.PA]; A["Ap"] = [a for a, _ in v]; A["Al"] = [b for _, b in v]
out = {"n": int(len(A)), "beta": beta(A)}

# T1
out["T1"] = {"Teff>3500": beta(A[A.TEFF > 3500]), "Teff>3700": beta(A[A.TEFF > 3700]), "Teff<=3500": beta(A[A.TEFF <= 3500])}
# T2
r = {}
for lab, lo, hi in APBINS:
    sub = A[in_bin(A.Ap, lo, hi)]
    r[lab] = {"n": int(len(sub)), "LSP fraction": float(sub.y.mean()) if len(sub) else None, "beta": beta(sub)}
    if lo >= 0:
        r[lab]["beta +logA_puls"] = beta(sub.assign(lap=np.log10(sub.Ap.clip(1e-4))), covs=("FE", "lap"))
out["T2"] = r

# T3 stars without XP
A["hasxp"] = A.mh_xgboost.notna()
miss = A[~A.hasxp]; has = A[A.hasxp]
out["T3"] = {"n with / without XP": [int(len(has)), int(len(miss))],
             "id changed DR3->DR4 among without / with XP": [int((miss.edr3_id != miss.source_id).sum()), int((has.edr3_id != has.source_id).sum())],
             "beta without XP": beta(miss)}
# extra Gaia columns
try:
    ids = A.source_id.astype(np.int64).to_numpy(); t = Table({"sid": ids}); b = io.BytesIO(); t.write(b, format="votable")
    rr = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                       data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids",
                                 QUERY="SELECT u.sid, g.phot_bp_rp_excess_factor FROM tap_upload.ids AS u JOIN gaiadr4.gaia_source AS g ON g.source_id=u.sid"),
                       files={"ids": ("ids.xml", b.getvalue())})
    rr.raise_for_status(); E = parse_single_table(io.BytesIO(rr.content)).to_table().to_pandas()
    A = A.merge(E.rename(columns={"sid": "source_id"}), on="source_id", how="left")
except Exception as e:  # noqa: BLE001
    out["T3"]["excess factor fetch failed"] = str(e)[:200]; A["phot_bp_rp_excess_factor"] = np.nan
A["G"] = A.phot_g_mean_mag; A["BPRP"] = A.phot_bp_mean_mag - A.phot_rp_mean_mag; A["absb"] = A.b.abs()
ks = {}
for c in ["G", "BPRP", "ruwe", "phot_bp_rp_excess_factor", "absb", "a_dom", "phot_g_n_obs", "FE", "TEFF", "MKs"]:
    x1 = A.loc[A.hasxp, c].dropna(); x0 = A.loc[~A.hasxp, c].dropna()
    if len(x0) > 5 and len(x1) > 5:
        st = ks_2samp(x1, x0); ks[c] = {"median with / without": [float(x1.median()), float(x0.median())], "KS p": float(st.pvalue)}
out["T3"]["KS (Bonferroni threshold 0.005 for 10 variables)"] = ks
# DFBETA
lab = np.unique(np.digitize(A.MKs, EDGES), return_inverse=True)[1]
X, names, _ = design(A, ["FE"], bins=lab); y = A.y.to_numpy(float)
fr = fit_logit(X, y, names); X = np.asarray(X, float); p = 1 / (1 + np.exp(-X @ fr.beta)); C = fr.cov
h = p * (1 - p) * np.einsum("ij,jk,ik->i", X, C, X); k = names.index("FE")
dfb = (X @ C[:, k]) * (y - p) / (1 - h)
top = np.argsort(-np.abs(dfb))[: int(round(0.01 * len(A)))]
A["top_dfbeta"] = False; A.iloc[top, A.columns.get_loc("top_dfbeta")] = True
out["T3"]["top 1% |DFBETA|: n, overlap with no-XP stars"] = [int(A.top_dfbeta.sum()), int((A.top_dfbeta & ~A.hasxp).sum())]
out["T3"]["top 1%: LSP fraction, median FE, median TEFF"] = [float(A[A.top_dfbeta].y.mean()), float(A[A.top_dfbeta].FE.median()), float(A[A.top_dfbeta].TEFF.median())]
out["T3"]["beta without top 1%"] = beta(A[~A.top_dfbeta])
out["T3"]["beta without top 1% and without no-XP stars"] = beta(A[~A.top_dfbeta & A.hasxp])

# T4 overlap with GALAH (rule: keep in GALAH)
a = pd.read_parquet(slim, columns=["GAIAEDR3_SOURCE_ID"]) if False else None
G = pd.read_parquet(gs); gid = set(G.gaiadr3_source_id.astype(np.int64))
ov = A.edr3_id.astype(np.int64).isin(gid)
out["T4"] = {"APOGEE-GALAH overlap": int(ov.sum()), "APOGEE without GALAH stars": beta(A[~ov])}

# Eq.10 + Teff on stars with >=2 fundamental periods
A["nper"] = [int(np.isfinite(pa[0]).sum()) for pa in A.PA]
two = A[A.nper >= 2].assign(T=lambda d: (d.TEFF - 3800) / 100)
out["Eq10 on >=2-period stars"] = {"beta": beta(two), "+Teff": beta(two, covs=("FE", "T"))}
out["sd FE"] = float(A.FE.std())
Path(outp).write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
