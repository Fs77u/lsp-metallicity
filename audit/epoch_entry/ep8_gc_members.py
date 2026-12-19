"""U7 (pre-registered 9a5512e): globular clusters with all member giants (not the LPV catalogue) as denominator.
Fetch: every DR4 gaia_source star within VB21 rmax with RP brighter than M_RP=-2 (+0.3 mag margin), left-joined to the DR4
LPV table. Membership, M_RP, Eq. 10 and the logistic model exactly as scripts/stage4_indep/06_gc_recheck.py.
Usage: python ep8_gc_members.py CACHE_DIR OUT.parquet"""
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

cols = [c for c in d.columns if d[c].dtype != object or c == "cluster"]
print("vb columns:", [c for c in gc.columns])
d[cols].to_parquet(outp); print(len(d), d.cluster.nunique())
# half-light radii (Harris 2010 Part III) and radial distance
lines = (ROOT / "data" / "ext" / "harris2010_mwgc.dat").read_text().splitlines()
i3 = next(i for i, l in enumerate(lines) if "Part III" in l); hdr = next(i for i in range(i3, len(lines)) if lines[i].strip().startswith("ID"))
p = lines[hdr].index("r_h"); rh = {}
for l in lines[hdr + 1:]:
    if len(l) > p + 3 and l[:12].strip():
        try:
            rh[l[:12].strip()] = float(l[p - 2:p + 4])
        except ValueError:
            pass
d["r_h"] = d.harris_name.map(rh) if "harris_name" in d else np.nan
ra0, de0 = np.radians(d.ra_c), np.radians(d.dec_c)
ra, de = np.radians(d.ra), np.radians(d.dec)
d["r_arcmin"] = 60 * np.degrees(np.arccos(np.clip(np.sin(de) * np.sin(de0) + np.cos(de) * np.cos(de0) * np.cos(ra - ra0), -1, 1)))
cols = [c for c in d.columns if d[c].dtype != object or c == "cluster"]
d[cols].to_parquet(outp); print("with r_h:", int(d.r_h.notna().sum()), " r>r_h & ruwe<1.4:", int(((d.r_arcmin > d.r_h) & (d.ruwe < 1.4)).sum()))
