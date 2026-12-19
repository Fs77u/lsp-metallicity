"""U7 (pre-registered 9a5512e): globular clusters with all member giants (not the LPV catalogue) as denominator.
Fetch: every DR4 gaia_source star within VB21 rmax with RP brighter than M_RP=-2 (+0.3 mag margin), left-joined to the DR4
LPV table. Membership, M_RP, Eq. 10 and the logistic model exactly as scripts/stage4_indep/06_gc_recheck.py.
Usage: python u7_gc_denominator.py CACHE_DIR OUT.json"""
import importlib.util, json, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts" / "stage4_indep"))
from lspml.tap import run  # noqa: E402
from lspml.criteria import is_ellipsoidal, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402
from common import logit_fit, lum_dummies  # noqa: E402
spec = importlib.util.spec_from_file_location("gc4", ROOT / "scripts" / "stage2_massloss" / "04_gc_lsp.py")
gc4 = importlib.util.module_from_spec(spec); sys.argv = [sys.argv[0], "--robust-import"] + sys.argv[1:]; spec.loader.exec_module(gc4)
cache, outp = Path(sys.argv[2]), sys.argv[3]; cache.mkdir(parents=True, exist_ok=True)
gc = gc4.read_vb().merge(gc4.read_harris_feh(), on="key", how="left"); gc = gc[np.isfinite(gc.feh)]
Q = """SELECT '{name}' AS cluster, gs.source_id, gs.ra, gs.dec, gs.parallax, gs.parallax_error, gs.pmra, gs.pmra_error, gs.pmdec, gs.pmdec_error,
 gs.radial_velocity, gs.radial_velocity_error, gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.ruwe,
 lpv.score_lpv, lpv.model_phot_frequency, lpv.model_g_amplitude, lpv.model_rv_amplitude, lpv.model_phot_num_frequencies
FROM gaiadr4.gaia_source AS gs LEFT OUTER JOIN gaiadr4.vari_long_period_variable AS lpv ON lpv.source_id = gs.source_id
WHERE 1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE({ra}, {dec}, {rdeg})) AND gs.phot_rp_mean_mag < {rplim} AND gs.pmra IS NOT NULL"""
def one(r):
    f = cache / f"{r['name']}.parquet"
    if f.exists(): return pd.read_parquet(f)
    dm = 5 * np.log10(r["dist"] * 1000) - 5; lim = dm - 2.0 + 1.83 * (r["ebv"] if np.isfinite(r["ebv"]) else 0) + 0.3
    q = Q.format(name=r["name"], ra=r["ra"], dec=r["dec"], rdeg=r["rmax"] / 60.0, rplim=lim)
    for k in range(4):
        try:
            d = run(q, sync=True).to_pandas(); break
        except Exception as e:  # noqa: BLE001
            print(r["name"], "retry", str(e)[:80], flush=True)
    else:
        return None
    for c in d.columns:
        if d[c].dtype == object and c.startswith("model_"): d[c] = d[c].apply(lambda v: None if v is None or (not hasattr(v, "__len__")) else [float(z) for z in np.ma.filled(np.asarray(v, float), np.nan)])
    d.to_parquet(f); return d
with ThreadPoolExecutor(4) as ex: parts = list(ex.map(one, [r for _, r in gc.iterrows()]))
o = {"clusters queried": int(len(gc)), "failed": int(sum(p is None for p in parts))}
df = pd.concat([p for p in parts if p is not None and len(p)], ignore_index=True); df.columns = [c.lower() for c in df.columns]
d = gc4.members(df, gc); d = d[d.member].copy()
dm = 5 * np.log10(d.dist * 1000) - 5; d["M_RP"] = d.phot_rp_mean_mag - dm - 1.83 * d.ebv.fillna(0)
d = d[np.isfinite(d.M_RP) & (d.M_RP < -2) & (d.M_RP >= -5.0)].copy()
L = d[d.score_lpv.notna()].copy(); L = L[L.model_phot_frequency.notna()]
P, A = g_periods_amplitudes(L); m = is_lsp_period(P, A); dom = np.argmax(np.where(np.isfinite(A), A, -np.inf), axis=1); i = np.arange(len(L))
L["a_dom"] = A[i, dom]; L["lsp_dom"] = m[i, dom]; L["ell"] = is_ellipsoidal(L.a_dom, rv_amplitude(L))
d["listed3"] = False; d["lsp_dom3"] = False; d["ell"] = False
d.loc[L.index, "ell"] = L.ell.astype(bool); ok3 = L.index[(L.score_lpv >= 3) & ~L.ell.astype(bool)]
d.loc[ok3, "listed3"] = True; d.loc[ok3, "lsp_dom3"] = L.loc[ok3, "lsp_dom"].astype(bool)
d["listed_any"] = d.score_lpv.notna()
d = d[~d.ell]
def beta(D, flag):
    X, off = lum_dummies(D.M_RP, lo=-5.0, hi=-2.0, step=0.5); X = np.column_stack([X, D.feh.to_numpy(float)])
    b, C = logit_fit(X, D[flag].astype(float).to_numpy()); return float(b[off]), float(np.sqrt(C[off, off]))
def boot(D, flag, n=2000):
    rng = np.random.default_rng(7); cl = D.cluster.unique(); G = {c: D[D.cluster == c] for c in cl}; out = []
    for _ in range(n):
        bb = pd.concat([G[c] for c in rng.choice(cl, len(cl))], ignore_index=True)
        try: out.append(beta(bb, flag)[0])
        except Exception: pass  # noqa: BLE001
    out = np.array(out); out = out[np.isfinite(out)]; return [float(np.std(out)), float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5)), int(len(out))]
o["member giants (-5<=M_RP<-2)"] = int(len(d)); o["clusters with members"] = int(d.cluster.nunique())
o["listed any score / score>=3 non-ELL / LSP-dominant"] = [int(d.listed_any.sum()), int(d.listed3.sum()), int(d.lsp_dom3.sum())]
res = {}
for lab, D, flag in [("P(listed score>=3 | giant)", d, "listed3"), ("P(LSP-dominant listed | giant)", d, "lsp_dom3"),
                     ("P(LSP-dominant | listed score>=3) [reproduces GC test]", d[d.listed3], "lsp_dom3"),
                     ("P(listed any score | giant)", d, "listed_any")]:
    b, se = beta(D, flag); bt = boot(D, flag); res[lab] = {"n": int(len(D)), "frac": float(D[flag].mean()), "beta": b, "se_model": se, "se_boot": bt[0], "boot 95%": bt[1:3]}
o["fits"] = res
k = res["P(LSP-dominant listed | giant)"]; o["RULE"] = "holds without catalogue denominator" if k["boot 95%"][1] < 0 else "does not hold (interval includes 0)"
for lab, sub in [("[Fe/H]<=-1.5", d.feh <= -1.5), ("[Fe/H]>-1.5", d.feh > -1.5)]:
    o[f"fraction listed3 / lsp_dom3 among giants, {lab}"] = [float(d.listed3[sub].mean()), float(d.lsp_dom3[sub].mean()), int(sub.sum())]
json.dump(o, open(outp, "w"), indent=1, default=float); print(json.dumps(o, indent=1, default=float))
