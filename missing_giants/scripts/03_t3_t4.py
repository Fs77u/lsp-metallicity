"""Missing metal-rich giants vs. variability bias, step 3: T3 (open clusters, UCC) and T4 (APOGEE DR17, descriptive).

Inputs: data/giants_sel.parquet (02_tests.py), UCC members/clusters (git clone github.com/ucc23/UCC, assets/),
APOGEE DR17 allStarLite (data.sdss.org). Paths are arguments: UCC assets dir, allStarLite file.
Outputs: results/t3_clusters.csv, results/t3_summary.json, results/t4_apogee.json
"""
from pathlib import Path
import glob
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "missing_giants" / "data"
OUT = ROOT / "missing_giants" / "results"
RNG = np.random.default_rng(1217)
EDGES = np.r_[np.round(np.arange(-0.5, 0.41, 0.1), 2) + 0.0, 9.0]
LABELS = [f"{a:+.1f}" for a in EDGES[:-1]]


def ucc_members(assets):
    m = pd.concat([pd.read_csv(f, usecols=["name", "Source", "probs"]) for f in glob.glob(f"{assets}/members/*.csv.gz")])
    c = pd.read_csv(f"{assets}/clusters_26061511.csv.gz")
    c["fn"] = c.fnames.str.split(";").str[0]
    m = m.merge(c[["fn", "dist_plx_pc", "av", "bad_oc"]], left_on="name", right_on="fn", how="left")
    return m[(m.probs >= 0.7) & m.dist_plx_pc.notna()]


def t3(g, assets):
    crc = g.groupby(g.mbin.astype(str)).c_rc.first()
    x = pd.read_parquet(D / "ucc_members_xgb.parquet")  # 01b_fetch_clusters.py (all sky)
    x = x[(x.ruwe < 1.1) & (x.non_single_star == 0) & x.mh_xgboost.notna()].copy()
    fl = g.sort_values("phot_g_mean_mag")
    x["r"] = (np.sqrt(x.phot_g_n_obs) / x.phot_g_mean_flux_over_error) / np.interp(
        x.phot_g_mean_mag, fl.phot_g_mean_mag, fl.v0)
    m = ucc_members(assets).merge(x, left_on="Source", right_on="source_id", how="inner")
    m["c0_cl"] = (m.phot_bp_mean_mag - m.phot_rp_mean_mag) - 0.42 * m.av
    m["MG0_cl"] = m.phot_g_mean_mag - 0.80 * m.av - 5 * np.log10(m.dist_plx_pc / 10)
    m = m[(m.c0_cl > 1) & (m.c0_cl < 3) & (m.MG0_cl < 2.8 * m.c0_cl - 0.5)].copy()
    m["c_cl"] = m.MG0_cl - 2.8 * m.c0_cl
    rows = []
    for name, x in m.groupby("name"):
        ref0 = x[(x.c_cl - crc["+0.0"]).abs() <= 2.0]  # provisional reference to place the cluster in a metal bin
        if len(ref0) < 3:
            continue
        b = pd.cut([np.median(ref0.mh_xgboost)], EDGES, labels=LABELS, right=False)[0]
        if pd.isna(b):
            continue
        dc = x.c_cl - crc[str(b)]
        st = np.select([dc < -0.5, dc.abs() <= 0.5, (dc > 0.5) & (dc <= 2.0)], ["U", "RC", "L"], "out")
        ref = x[np.isin(st, ["RC", "L"])]
        if len(ref) < 3:
            continue
        mcl = np.median(ref.mh_xgboost)
        u = x[st == "U"]
        rows.append(dict(name=name, m_cl=mcl, n_ref=len(ref), n_U=len(u), dU=(u.mh_xgboost - mcl).mean() if len(u) else np.nan,
                         dU_stars=list((u.mh_xgboost - mcl).round(4)), logr_U=list(np.log10(u.r).round(3)),
                         ref_scatter=ref.mh_xgboost.std()))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "t3_clusters.csv", index=False)
    s = t[(t.m_cl >= -0.1) & (t.n_U > 0)]
    nU = int(s.n_U.sum())
    if len(s) == 0:
        return dict(n_clusters=0, n_U=0, verdict="判定不能")
    boot = [s.dU.iloc[RNG.integers(0, len(s), len(s))].mean() for _ in range(2000)]
    dU, e = s.dU.mean(), np.std(boot)
    dstar = np.concatenate(s.dU_stars.to_list())
    lr = np.concatenate(s.logr_U.to_list())
    slope = np.polyfit(lr, dstar, 1)[0] if len(lr) > 5 else np.nan
    if nU < 15:
        v = "判定不能"
    elif dU + 2 * e < -0.10:
        v = "クセ説支持"
    elif dU - 2 * e > -0.10 and abs(dU) < 0.05:
        v = "クセ説不支持"
    else:
        v = "灰色"
    # same measurement for all clusters (any metallicity), descriptive
    a = t[t.n_U > 0]
    ball = [a.dU.iloc[RNG.integers(0, len(a), len(a))].mean() for _ in range(2000)]
    return dict(n_clusters=len(s), n_U=nU, dU=dU, dU_err=e, star_mean=float(dstar.mean()),
                slope_vs_logr=slope, verdict=v, all_clusters=dict(n_clusters=len(a), n_U=int(a.n_U.sum()),
                                                                  dU=a.dU.mean(), dU_err=np.std(ball)))


def t4(g, allstar):
    from astropy.io import fits
    with fits.open(allstar, memmap=True) as h:
        d = h[1].data
        a = pd.DataFrame(dict(source_id=d["GAIAEDR3_SOURCE_ID"].astype(np.int64), M_H=d["M_H"].astype(float),
                              snr=d["SNR"].astype(float), aspcapflag=d["ASPCAPFLAG"].astype(np.int64),
                              extratarg=d["EXTRATARG"].astype(np.int64)))
    star_bad = 1 << 23
    a = a[(a.source_id > 0) & np.isfinite(a.M_H) & (a.snr > 70) & ((a.aspcapflag & star_bad) == 0)]
    a = a.sort_values("snr", ascending=False).drop_duplicates("source_id")
    x = g[g.stage != "out"].merge(a, on="source_id")
    x["res"] = x.mh_xgboost - x.M_H
    out = dict(n=len(x))
    for lab, sel in (("all", x.M_H > -9), ("apogee_mh_gt_0.2", x.M_H > 0.2)):
        y = x[sel]
        U, RC = y[y.stage == "U"].res, y[y.stage == "RC"].res
        out[lab] = dict(n_U=len(U), n_RC=len(RC), U_minus_RC=U.mean() - RC.mean(),
                        err=np.sqrt(U.var() / max(len(U), 1) + RC.var() / max(len(RC), 1)))
        u = y[y.stage == "U"]
        if len(u) > 20:
            p, cov = np.polyfit(np.log10(u.r), u.res, 1, cov=True)
            out[lab]["U_slope_vs_logr"] = p[0]
            out[lab]["U_slope_err"] = np.sqrt(cov[0, 0])
    # deficit seen with APOGEE metallicity itself (descriptive; APOGEE targeting shapes the luminosity function)
    x["mbin_apo"] = pd.cut(x.M_H, EDGES, labels=LABELS, right=False).astype(str)
    fu = {b: (x[x.mbin_apo == b].stage == "U").mean() for b in LABELS}
    out["f_U_by_apogee_bin"] = fu
    out["D_apogee"] = fu["+0.4"] / fu["+0.0"] if fu["+0.0"] else np.nan
    return out


def main():
    assets, allstar = sys.argv[1], sys.argv[2]
    g = pd.read_parquet(D / "giants_sel.parquet")
    r3 = t3(g, assets)
    json.dump(r3, open(OUT / "t3_summary.json", "w"), ensure_ascii=False, indent=1, default=float)
    print(json.dumps(r3, ensure_ascii=False, indent=1, default=float))
    if Path(allstar).exists():
        r4 = t4(g, allstar)
        json.dump(r4, open(OUT / "t4_apogee.json", "w"), ensure_ascii=False, indent=1, default=float)
        print(json.dumps(r4, ensure_ascii=False, indent=1, default=float))


if __name__ == "__main__":
    main()
