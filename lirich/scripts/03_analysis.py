"""Pre-registered test (lirich/docs/preregistration.md): binary fraction of Li-rich giants vs matched controls.
Output: lirich/results/main_result.json (+ printed log)"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *

ROOT = Path(__file__).resolve().parents[1]
D, RES = ROOT / "data", ROOT / "results"; RES.mkdir(exist_ok=True)
FAST = "--fast" in sys.argv

g = pd.read_parquet(D / "galah.parquet")
m = pd.read_parquet(D / "gaia.parquet")
n = pd.read_parquet(D / "nss.parquet")
for c in m.columns:
    if c not in ("rv_assumed_sb2",):
        m[c] = pd.to_numeric(m[c], errors="coerce")
g["gaiadr3_source_id"] = g.gaiadr3_source_id.astype("Int64")
df = g.merge(m, left_on="gaiadr3_source_id", right_on="dr3_id", how="inner")
nss_ids = set(pd.to_numeric(n.source_id[n.table.isin(["two_body", "non_linear", "multiple", "accel"])]).astype(np.int64))
lpv_ids = set(pd.to_numeric(n.source_id[n.table == "lpv"]).astype(np.int64))
df["in_nss"] = df.source_id.astype(np.int64).isin(nss_ids)
df["in_lpv"] = df.source_id.astype(np.int64).isin(lpv_ids)
df["sb2_suspect"] = (df.rv_comp_2.notna() | (df.rv_assumed_sb2.astype(str).str.lower() == "true")
                     | (df.fraction_double_lined.fillna(0) > 0))
df = base_sample(df)
df["band"] = band(df)
print("merged base sample", len(df), "| in NSS", int(df.in_nss.sum()))

# per-epoch RV error model from quiet controls (section 6)
grp0 = li_group(df)
qc = df[(grp0 == "ctrl") & (df.rv_renormalised_gof < 2) & df.radial_velocity_error.notna() & df.grvs_mag.notna()]
vb_med = float(qc.vbroad.median())


def Xmat(d):
    vb = d.vbroad.fillna(vb_med).to_numpy(float)
    gr = d.grvs_mag.fillna(d.phot_g_mean_mag - 1.2).to_numpy(float)
    return np.column_stack([np.ones(len(d)), gr, gr ** 2, d.teff.to_numpy(float) / 1000, vb])


y = np.log(qc.radial_velocity_error * np.sqrt(2 * qc.rv_nb_transits / np.pi))
beta = np.linalg.lstsq(Xmat(qc), y.to_numpy(), rcond=None)[0]
df["sig_ep"] = np.maximum(np.exp(Xmat(df) @ beta), 0.3)
print("sigma_ep model on", len(qc), "quiet controls; median", round(float(df.sig_ep.median()), 2), "km/s")
SENS = {}


def sens_of(idx):
    need = [i for i in idx if i not in SENS]
    if need:
        sub = df.loc[need]
        s = sensitivity(sub["mass"].fillna(1.2).clip(0.7, 3).to_numpy(), sub.sig_ep.to_numpy(), sub.rv_nb_transits.to_numpy(),
                        nsim=50 if FAST else 200, seed=7)
        SENS.update(dict(zip(need, s)))
    return np.array([SENS[i] for i in idx])


def test(d, b, rich=LI_RICH, which="ab", extra=(), correct=True):
    grp = li_group(d, rich)
    sub = d[d.band == b]
    R_, C_ = sub[grp[sub.index] == "rich"], sub[grp[sub.index] == "ctrl"]
    rk, cj, dropped = match(R_, C_, extra)
    if len(rk) < 5:
        return dict(n=len(rk), note="too few")
    yr = binflag(rk, which).to_numpy()
    yc = binflag(C_, which).to_numpy()[cj]
    if correct:
        sr = sens_of(list(rk.index))
        cidx = C_.index.to_numpy()[cj]          # only the matched controls need a sensitivity
        uniq, inv = np.unique(cidx, return_inverse=True)
        sc_m = sens_of(list(uniq))[inv].reshape(cj.shape)
        out = ratio(yr, yc, sr, sc_m)
        out["s_rich"], out["s_ctrl"] = float(sr.mean()), float(sc_m.mean())
        raw = ratio(yr, yc, nboot=200)
        out["R_raw"] = raw["R"]
    else:
        out = ratio(yr, yc)
    out["dropped_by_caliper"] = dropped
    out["n_ctrl_pool"] = len(C_)
    return out


res = {"n_base": len(df)}
grp = li_group(df)
res["counts"] = {b: {"rich": int(((df.band == b) & (grp == "rich")).sum()), "ctrl": int(((df.band == b) & (grp == "ctrl")).sum())} for b in BANDS}
print("counts", res["counts"])
main = {b: test(df, b) for b in BANDS}
res["main"] = main
res["verdict"] = verdict(main["A"], main["B"])
for b in BANDS:
    print("MAIN", b, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in main[b].items()}))
print("VERDICT:", res["verdict"], flush=True)

rob = {}
rob["1_vsini"] = {b: test(df, b, extra=("vsini",)) for b in "AB"}
rob["2_no_sb2"] = {b: test(df[~df.sb2_suspect], b) for b in "AB"}
rob["2_sb2_frac"] = {b: {"rich": float(df.sb2_suspect[(df.band == b) & (grp == "rich")].mean()),
                         "ctrl": float(df.sb2_suspect[(df.band == b) & (grp == "ctrl")].mean())} for b in BANDS}
rob["3_no_lpv"] = {b: test(df[~df.in_lpv], b) for b in "AB"}
rob["4_ruwe"] = {b: test(df[df.ruwe < 1.4], b) for b in "AB"}
rob["5a_nss_only"] = {b: test(df, b, which="a") for b in "AB"}
rob["5b_rv_only"] = {b: test(df, b, which="b") for b in "AB"}
rob["6_li2.0"] = {b: test(df, b, rich=2.0) for b in "AB"}
res["robust"] = rob
for k, v in rob.items():
    print("ROB", k, json.dumps({b: {kk: (round(vv, 3) if isinstance(vv, float) else vv) for kk, vv in x.items() if kk in ("n", "R", "sigma", "hi95", "rich", "ctrl", "f_rich", "f_ctrl")} for b, x in v.items()}))

# exploratory
ex = {}
ex["superLi2.7"] = {b: test(df, b, rich=2.7) for b in "AB"}
nn = n[n.table == "two_body"].copy()
nn["source_id"] = pd.to_numeric(nn.source_id).astype(np.int64)
nn["period"] = pd.to_numeric(nn.period, errors="coerce"); nn["eccentricity"] = pd.to_numeric(nn.eccentricity, errors="coerce")
orb = df.merge(nn.drop_duplicates("source_id"), left_on=df.source_id.astype(np.int64), right_on="source_id", how="inner", suffixes=("", "_n"))
og = li_group(orb)
ex["orbits"] = {lab: {"n": int((og == lab).sum()), "logP_median": float(np.log10(orb.period[og == lab]).median()),
                      "e_median": float(orb.eccentricity[og == lab].median()),
                      "types": orb.solution_type[og == lab].value_counts().head(6).to_dict()} for lab in ("rich", "ctrl")}
dv = (df.rv_comp_1 - df.radial_velocity).abs()
df["galah_gaia_bin"] = (dv > np.maximum(3, 5 * df.radial_velocity_error)).astype(float)
ex["galah_vs_gaia_rv"] = {}
for b in "AB":
    sub = df[(df.band == b) & df.rv_comp_1.notna() & df.radial_velocity.notna()]
    gg = li_group(sub)
    ex["galah_vs_gaia_rv"][b] = {"rich": float(sub.galah_gaia_bin[gg == "rich"].mean()), "ctrl": float(sub.galah_gaia_bin[gg == "ctrl"].mean()),
                                 "n_rich": int((gg == "rich").sum())}
res["explore"] = ex
print("EXPLORE", json.dumps(ex, default=str)[:3000])
json.dump(res, open(RES / ("main_result_fast.json" if FAST else "main_result.json"), "w"), indent=1, default=str)
