"""T7 (pre-registered addendum, commit abcce9a): globular clusters with a pulsation-amplitude control.
Usage: python t7_gc.py GC_MEMBERS.csv LPV_CACHE.parquet OUT.json   (LPV_CACHE is created if missing)"""
import io, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import apuls  # noqa: E402
from auditlib.logit import fit_logit, design, lum_bins, bootstrap  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402

gm, cache, outp = sys.argv[1:4]
d = pd.read_csv(gm)
d = d[d.member & ~d.ell.fillna(False).astype(bool) & np.isfinite(d.feh) & np.isfinite(d.M_RP) & (d.M_RP < -2) & (d.score_lpv >= 3)].copy()
d["lsp"] = d.lsp_dom.fillna(False).astype(float)
if Path(cache).exists():
    L = pd.read_parquet(cache)
else:
    t = Table({"sid": d.source_id.astype(np.int64).to_numpy()}); b = io.BytesIO(); t.write(b, format="votable")
    for k in range(5):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids",
                                        QUERY="SELECT l.source_id, l.model_phot_frequency, l.model_g_amplitude FROM tap_upload.ids AS u JOIN gaiadr4.vari_long_period_variable AS l ON l.source_id=u.sid"),
                              files={"ids": ("ids.xml", b.getvalue())})
            r.raise_for_status(); L = parse_single_table(io.BytesIO(r.content)).to_table().to_pandas(); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:100], flush=True); time.sleep(5 * (k + 1))
    L = L.rename(columns=str.lower)
    for c in ["model_phot_frequency", "model_g_amplitude"]:
        L[c] = L[c].apply(lambda v: None if v is None else list(np.asarray(v).ravel().astype(float)))
    L.to_parquet(cache)
m = {int(s): (f, a) for s, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude)}
d["Ap"] = [apuls(split_fourier(*m[int(s)])[:2])[0] if int(s) in m else np.nan for s in d.source_id]
d = d[np.isfinite(d.Ap)].copy()
d["lap"] = np.log10(d.Ap.clip(0.003)); d["ap0"] = (d.Ap == 0).astype(float)


def fit(dd, covs):
    lab = lum_bins(dd.M_RP.to_numpy(), 0.5, -5.0, -2.0, min_count=15)
    X, n, _ = design(dd, ["feh", *covs], bins=lab)
    return fit_logit(X, dd.lsp.to_numpy(float), n, maxiter=300)


def est(dd, covs=(), nboot=500):
    r = fit(dd, covs); b, se = r.coef("feh")
    def f(idx):
        rr = fit(dd.iloc[idx], covs)
        return rr.coef("feh")[0] if rr.converged else np.nan
    v, fails = bootstrap(f, dd.cluster.to_numpy(), n_boot=nboot, seed=11); v = v[np.isfinite(v)]
    return {"n": int(len(dd)), "n_cl": int(dd.cluster.nunique()), "n_lsp": int(dd.lsp.sum()), "beta": b, "se_hess": se,
            "se_clboot": float(np.std(v, ddof=1)), "boot_fail": int(fails)}


out = {"n with Fourier model": int(len(d)), "A_puls=0 share": float(d.ap0.mean())}
out["reference (no amplitude covariate)"] = est(d)
a = est(d, ("lap", "ap0")); out["(a) + log A_puls + [A_puls=0]"] = a
z = a["beta"] / a["se_clboot"]
out["(a) verdict"] = ("amplitude does not create the cluster slope" if z <= -2 else
                      "cluster slope explained by pulsation amplitude" if abs(z) < 1 else "grey")
pos = d[d.Ap > 0]
out["(b) A_puls<0.02"] = est(pos[pos.Ap < 0.02]); out["(b) A_puls>=0.02"] = est(pos[pos.Ap >= 0.02])
lab = lum_bins(pos.M_RP.to_numpy(), 0.5, -5.0, -2.0, min_count=15)
X = np.column_stack([pd.get_dummies(lab).to_numpy(float), pos.feh.to_numpy()])
cf, *_ = np.linalg.lstsq(X, np.log10(pos.Ap.to_numpy()), rcond=None)
def fsl(idx):
    c, *_ = np.linalg.lstsq(X[idx], np.log10(pos.Ap.to_numpy())[idx], rcond=None); return c[-1]
v, _ = bootstrap(fsl, pos.cluster.to_numpy(), n_boot=500, seed=3)
out["(c) dlog A_puls/d[Fe/H] (A_puls>0)"] = [float(cf[-1]), float(np.std(v, ddof=1))]
Path(outp).write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
