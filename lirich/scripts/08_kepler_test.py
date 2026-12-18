"""Pre-registered addendum 2 (docs/preregistration_addendum2_kepler.md): seismic RC Li-rich vs seismic RC controls,
Kepler (APOKASC-3 x LAMOST MRS Li) + K2 (K2 GAP DR3 x GALAH DR4). Output: results/kepler_result.json"""
import io, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
from scipy.stats import poisson
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *
ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data"; EXT = D / "ext"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"

# ---- Kepler sample ----
L = [l for l in open(EXT / "lamost_li_kepler.tsv") if not l.startswith("#") and l.strip()]
lm = pd.read_csv(io.StringIO("".join([L[0]] + L[3:])), sep="\t", dtype={"Gaia": str}); lm.columns = [c.strip() for c in lm.columns]
lm["Gaia"] = lm.Gaia.str.strip()
lm = lm[lm.Gaia.str.fullmatch(r"\d+").fillna(False)]
lm["Gaia"] = lm.Gaia.astype("int64")   # parse as text: float64 loses the last digits of 19-digit ids
for c in lm.columns:
    if c != "Gaia": lm[c] = pd.to_numeric(lm[c], errors="coerce")
lm = lm.sort_values("S/N").drop_duplicates("Gaia", keep="last")
t = Table.read(EXT / "apokasc.fits")
ak = pd.DataFrame({"gid": np.array(t["GAIAEDR3_SOURCE_ID"]).astype("int64"), "EV": np.array(t["APOKASC3_EVSTATE"]).astype(str)})
ak = ak[ak.EV.str.strip().isin(["RC", "RGB"])]; ak["EV"] = ak.EV.str.strip()
K = lm.merge(ak.drop_duplicates("gid"), left_on="Gaia", right_on="gid")
K = K.rename(columns={"Teff": "teff", "[Fe/H]": "fe_h", "A(Li)": "a_li"})
K["flag_a_li"] = np.where(K.Lim == 1, 1, 0); K["a_li_upp_lim"] = np.where(K.Lim == 1, K.a_li, np.nan)
K["gaiadr3_source_id"] = K.Gaia; K["flag_sp"] = 0; K["field"] = "Kepler"

# Gaia DR4 for Kepler stars (resumable cache)
fk = D / "gaia_kepler.parquet"
if not fk.exists():
    Q = """SELECT u.sid AS dr3_id, n.source_id, n.angular_distance, g.phot_g_mean_mag, g.ruwe, g.radial_velocity, g.radial_velocity_error,
     g.rv_renormalised_gof, g.rv_nb_transits FROM tap_upload.ids AS u JOIN gaiadr4.dr3_neighbourhood AS n ON n.dr3_source_id=u.sid
     JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.probable_match='true'"""
    def call(q, ids):
        tb = Table({"sid": np.asarray(ids, dtype=np.int64)}); b = io.BytesIO(); tb.write(b, format="votable")
        for k in range(5):
            try:
                r = requests.post(GAIA, timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=q),
                                  files={"ids": ("ids.xml", b.getvalue())})
                r.raise_for_status()
                return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
            except Exception as e:
                print("retry", str(e)[:100], flush=True); time.sleep(20 * (k + 1))
        raise RuntimeError("gaia failed")
    ids = np.unique(K.Gaia)
    mm = pd.concat([call(Q, c) for c in np.array_split(ids, len(ids) // 1000 + 1)])
    mm.columns = [c.lower() for c in mm.columns]
    mm = mm.sort_values("angular_distance").drop_duplicates("dr3_id")
    d4 = np.unique(mm.source_id.astype(np.int64)); nss = []
    for tab in ["nss_two_body_orbit", "nss_non_linear_spectro", "nss_multiple_orbits", "nss_acceleration_astro"]:
        for c in np.array_split(d4, len(d4) // 1000 + 1):
            x = call(f"SELECT t.source_id FROM tap_upload.ids AS u JOIN gaiadr4.{tab} AS t ON t.source_id=u.sid", c)
            nss += list(x.iloc[:, 0].astype(np.int64))
    mm["in_nss"] = mm.source_id.astype(np.int64).isin(set(nss))
    for c in mm.columns:
        if mm[c].dtype == object: mm[c] = mm[c].astype(str)
    mm.to_parquet(fk)
mm = pd.read_parquet(fk)
K = K.merge(mm, left_on="Gaia", right_on="dr3_id")
K = K[K.teff.between(*TEFF) & K.fe_h.between(*FEH) & (K.rv_nb_transits >= 5)]

# ---- K2 sample (as in addendum 1) ----
g = pd.read_parquet(D / "galah.parquet"); m = pd.read_parquet(D / "gaia.parquet"); n = pd.read_parquet(D / "nss.parquet"); s = pd.read_parquet(D / "seismic.parquet")
for c in m.columns:
    if c != "rv_assumed_sb2": m[c] = pd.to_numeric(m[c], errors="coerce")
g["gaiadr3_source_id"] = g.gaiadr3_source_id.astype("Int64")
G2 = g.merge(m, left_on="gaiadr3_source_id", right_on="dr3_id")
G2["in_nss"] = G2.source_id.astype(np.int64).isin(set(pd.to_numeric(n.source_id[n.table.isin(["two_body", "non_linear", "multiple", "accel"])]).astype(np.int64)))
s = s.dropna(subset=["dr3_id"]); s["sid3"] = s.dr3_id.astype("int64")
G2 = G2.merge(s[["sid3", "EV"]].drop_duplicates("sid3"), left_on="gaiadr3_source_id", right_on="sid3")
G2 = base_sample(G2); G2 = G2[G2.EV.isin(["RC", "RGB"])]; G2["field"] = "K2"

res = {"counts": {}}
def run(frames, st, ind=binflag, rich_extra=None):
    ks, E0s, yrs, ycs = 0, 0.0, [], []
    per = {}
    for F in frames:
        sub = F[F.EV == st]; gg = li_group(sub)
        R_ = sub[gg == "rich"]
        if rich_extra is not None: R_ = R_[rich_extra(R_)]
        C_ = sub[gg == "ctrl"]
        rk, cj, dr = match(R_, C_)
        yr = ind(rk).to_numpy(); yc = ind(C_).to_numpy()[cj]
        per[F.field.iloc[0]] = dict(n_rich=len(rk), dropped=dr, k=int(yr.sum()), E0=float(yc.mean(1).sum()), n_ctrl=len(C_), f_ctrl=float(yc.mean()) if len(yc) else None)
        yrs.append(yr); ycs.append(yc)
    yr = np.concatenate(yrs); yc = np.vstack(ycs)
    k = int(yr.sum()); E0 = float(yc.mean(1).sum())
    LR = float(poisson.pmf(k, 0.43 * E0) / poisson.pmf(k, E0))
    out = dict(k=k, E0=E0, LR=LR, per_field=per, **{kk: v for kk, v in ratio(yr, yc).items() if kk in ("n", "R", "sigma", "lo95", "hi95", "f_rich", "f_ctrl")})
    return out
main = run([K, G2], "RC")
main["verdict"] = "SUPPORTED: ~half companions" if main["LR"] >= 10 else "REJECTED: no deficit once state is matched" if main["LR"] <= 0.1 else "GREY"
res["main_RC"] = main
res["RGB"] = run([K, G2], "RGB")
res["rob_flag3"] = run([K], "RC", rich_extra=lambda d: d.Flag >= 3)
res["rob_ruwe"] = run([K[K.ruwe < 1.4], G2[G2.ruwe < 1.4]], "RC")
res["rob_nss_only"] = run([K, G2], "RC", ind=lambda d: binflag(d, "a"))
print(json.dumps(res, indent=1, default=float))
json.dump(res, open(ROOT / "results" / "kepler_result.json", "w"), indent=1, default=float)
