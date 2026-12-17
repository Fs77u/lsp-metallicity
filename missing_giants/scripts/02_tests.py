"""Missing metal-rich giants vs. variability bias, step 2: R0 (replication), T1 (quiet stars) and T2 (onset magnitudes).

Follows docs/preregistration.md. Input: missing_giants/data/giants_dr3.parquet (01_fetch.py) and the project's
3D extinction map /mnt/project-files/stage3_agb/extmap_hp5.parquet.
Outputs: missing_giants/results/{t1_deficit.csv, t2_onset.csv, lf_ratio.csv, summary.json} and data/giants_sel.parquet.
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "missing_giants" / "data"
OUT = ROOT / "missing_giants" / "results"
EXTMAP = Path("/mnt/project-files/stage3_agb/extmap_hp5.parquet")
EDGES = np.r_[np.round(np.arange(-0.5, 0.41, 0.1), 2) + 0.0, 9.0]
LABELS = [f"{a:+.1f}" for a in EDGES[:-1]]
REF, HIGH = "+0.0", "+0.4"
RNG = np.random.default_rng(20261217)
NBOOT = 1000


def extinction(df):
    m = pd.read_parquet(EXTMAP)
    m = m[m.n >= 3]
    hp = (df.source_id // 562949953421312).astype(int).to_numpy()
    db = np.floor(10 * np.log10(df.dist)).astype(int).to_numpy()
    a0 = np.full(len(df), np.nan)
    # use the nearest available distance bin in the same pixel, at most 2 bins (0.2 dex) away
    for off in (0, -1, 1, -2, 2):
        key = pd.MultiIndex.from_arrays([hp, db + off])
        tab = m.set_index([m.hp5.astype(int), m.dbin.astype(int)]).a0_mean
        tab = tab[~tab.index.duplicated()]
        val = tab.reindex(key).to_numpy()
        fill = np.isnan(a0) & ~np.isnan(val)
        a0[fill] = val[fill]
    return a0


def build():
    g = pd.read_parquet(D / "giants_dr3.parquet")
    g["dist"] = 1000.0 / g.parallax
    g = g[(g.ruwe < 1.1) & (g.non_single_star == 0) & (g.dist < 4000) & g.mh_xgboost.notna()].copy()
    g["a0"] = extinction(g)
    g = g[g.a0.notna()].copy()
    g["c0"] = (g.phot_bp_mean_mag - g.phot_rp_mean_mag) - 0.42 * g.a0
    g["MG0"] = g.phot_g_mean_mag - 0.80 * g.a0 - 5 * np.log10(g.dist / 10)
    g = g[(g.c0 > 1) & (g.c0 < 3) & (g.MG0 < 2.8 * g.c0 - 0.5)].copy()
    g["c"] = g.MG0 - 2.8 * g.c0
    g["mbin"] = pd.cut(g.mh_xgboost, EDGES, labels=LABELS, right=False)
    g = g[g.mbin.notna()].copy()
    g["v"] = np.sqrt(g.phot_g_n_obs) / g.phot_g_mean_flux_over_error
    return g


def kde_peak(x, lo=-4.0, hi=-2.0, bw=0.05):
    x = x[(x > lo - 0.3) & (x < hi + 0.3)]
    grid = np.arange(lo, hi, 0.005)
    dens = np.zeros_like(grid)
    for chunk in np.array_split(x, max(1, len(x) // 20000)):
        dens += np.exp(-0.5 * ((grid[:, None] - chunk[None, :]) / bw) ** 2).sum(1)
    return grid[np.argmax(dens)]


def stages(g):
    crc = {b: kde_peak(g.loc[g.mbin == b, "c"].to_numpy()) for b in LABELS if (g.mbin == b).sum() > 50}
    g["c_rc"] = g.mbin.astype(str).map(crc)
    g["dc"] = g.c - g.c_rc
    g["stage"] = np.select([g.dc < -0.5, g.dc.abs() <= 0.5, (g.dc > 0.5) & (g.dc <= 2.0)], ["U", "RC", "L"], "out")
    return g, crc


def noise_floor(g):
    ref = g[g.stage.isin(["RC", "L"])]
    gb = np.floor(ref.phot_g_mean_mag / 0.25) * 0.25
    fl = ref.groupby(gb).v.quantile(0.2)
    fl = fl[ref.groupby(gb).size() >= 30]
    return np.interp(g.phot_g_mean_mag, fl.index + 0.125, fl.to_numpy())


def fu(stage, mbin, b):
    s = stage[mbin == b]
    n = np.isin(s, ["U", "RC", "L"]).sum()
    return (s == "U").sum() / n if n else np.nan


def deficit(sub, boot=True):
    st, mb = sub.stage.to_numpy(), sub.mbin.astype(str).to_numpy()
    d = fu(st, mb, HIGH) / fu(st, mb, REF)
    if not boot:
        return d, np.nan
    return d, bootstrap(sub, lambda s: fu(s.stage.to_numpy(), s.mbin.astype(str).to_numpy(), HIGH)
                        / fu(s.stage.to_numpy(), s.mbin.astype(str).to_numpy(), REF)).std()


def bootstrap(sub, fn):
    idx = {b: np.flatnonzero(sub.mbin.astype(str).to_numpy() == b) for b in (HIGH, REF)}
    out = []
    for _ in range(NBOOT):
        take = np.concatenate([RNG.choice(i, len(i)) for i in idx.values()])
        out.append(fn(sub.iloc[take]))
    return np.asarray(out)


def t1(g):
    rows = []
    for dmax in (1000, 2000, 4000):
        s = g[(g.dist < dmax) & (g.stage != "out")]
        d_all, e_all = deficit(s)
        for rcut in (1.2, 1.5, 2.0):
            q = s[s.r < rcut]
            d_q, e_q = deficit(q)
            # joint bootstrap of the difference (resample the full sample, apply the cut inside)
            diff = bootstrap(s, lambda x, rc=rcut: deficit(x[x.r < rc], boot=False)[0] - deficit(x, boot=False)[0])
            nUq = int(((q.mbin.astype(str) == HIGH) & (q.stage == "U")).sum())
            rows.append(dict(dmax=dmax, rcut=rcut, D_all=d_all, D_all_err=e_all, D_q=d_q, D_q_err=e_q,
                             diff=d_q - d_all, diff_err=np.nanstd(diff), N_U_high_quiet=nUq,
                             N_U_high_all=int(((s.mbin.astype(str) == HIGH) & (s.stage == "U")).sum()),
                             N_high_all=int((s.mbin.astype(str) == HIGH).sum()), N_high_quiet=int((q.mbin.astype(str) == HIGH).sum())))
    return pd.DataFrame(rows)


def verdict_t1(r):
    if r.N_U_high_quiet < 30:
        return "判定不能"
    if r["diff"] >= 0.2 and r.D_q >= 0.7 and r["diff"] / r.diff_err >= 2:
        return "クセ説支持"
    if r.D_q < 0.7 and r["diff"] < 0.1:
        return "クセ説不支持"
    return "灰色"


def t2(g, dmax=2000):
    s = g[(g.dist < dmax)]
    s = s[(s.dc >= -4.0) & (s.dc <= 2.0)]
    bins = np.arange(-4.0, 2.01, 0.25)
    s = s.assign(db=pd.cut(s.dc, bins, right=False))
    rows = []
    nrc = {b: ((s.mbin.astype(str) == b) & (s.stage == "RC")).sum() for b in (REF, HIGH)}
    for iv, grp in s.groupby("db", observed=False):
        ref = grp[grp.mbin.astype(str) == REF]
        hig = grp[grp.mbin.astype(str) == HIGH]
        varf = ref.variable.mean() if len(ref) else np.nan
        R = (len(hig) / nrc[HIGH]) / (len(ref) / nrc[REF]) if len(ref) else np.nan
        Rerr = R * np.sqrt(1 / max(len(hig), 1) + 1 / max(len(ref), 1)) if len(ref) else np.nan
        rows.append(dict(dc_lo=iv.left, dc_mid=iv.mid, n_ref=len(ref), n_high=len(hig), var_frac_ref=varf,
                         var_frac_high=hig.variable.mean() if len(hig) else np.nan, R=R, R_err=Rerr,
                         r_med_ref=ref.r.median() if len(ref) else np.nan))
    t = pd.DataFrame(rows)
    # onsets, scanning from the RC towards brighter (more negative dc) bins
    br = t[t.dc_mid < 0].sort_values("dc_mid", ascending=False).reset_index(drop=True)
    dc_var = next((r.dc_mid for r in br.itertuples() if r.var_frac_ref > 0.2), np.nan)
    dc_def = np.nan
    for i in range(len(br) - 1):
        if br.R[i] < 0.7 and br.R[i + 1] < 0.7:
            dc_def = br.dc_mid[i]
            break
    return t, dc_var, dc_def


def verdict_t2(dc_var, dc_def):
    if np.isnan(dc_var) or np.isnan(dc_def):
        return "判定不能"
    if abs(dc_var - dc_def) <= 0.5:
        return "クセ説と整合"
    if dc_def - dc_var >= 1.0:
        return "クセ説不支持"
    return "灰色"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    g = build()
    g, crc = stages(g)
    g["v0"] = noise_floor(g)
    g["r"] = g.v / g.v0
    g["variable"] = (g.r > 3) | (g.phot_variable_flag == "VARIABLE")
    g.to_parquet(D / "giants_sel.parquet")
    print("giants", len(g), "c_RC by bin", {k: round(v, 3) for k, v in crc.items()})
    # R0 + fractions per bin
    frac = []
    for dmax in (1000, 2000, 4000):
        s = g[(g.dist < dmax) & (g.stage != "out")]
        for b in LABELS:
            x = s[s.mbin.astype(str) == b]
            n = len(x)
            frac.append(dict(dmax=dmax, mbin=b, n=n, f_U=(x.stage == "U").mean() if n else np.nan,
                             f_RC=(x.stage == "RC").mean() if n else np.nan, f_L=(x.stage == "L").mean() if n else np.nan,
                             f_U_quiet=(x[x.r < 1.5].stage == "U").mean() if n else np.nan))
    pd.DataFrame(frac).to_csv(OUT / "fractions.csv", index=False)
    r1 = t1(g)
    r1["verdict"] = r1.apply(verdict_t1, axis=1)
    r1.to_csv(OUT / "t1_deficit.csv", index=False)
    print(r1.round(3).to_string())
    t, dc_var, dc_def = t2(g)
    t.to_csv(OUT / "t2_onset.csv", index=False)
    print(t.round(3).to_string())
    main_row = r1[(r1.dmax == 2000) & (r1.rcut == 1.5)].iloc[0]
    summ = dict(R0_D_all_2kpc=main_row.D_all, R0_err=main_row.D_all_err,
                R0=("再現" if main_row.D_all < 0.7 else "再現失敗" if main_row.D_all >= 0.85 else "弱い再現"),
                T1_main=main_row.to_dict(), T1_verdict=main_row.verdict,
                T2_dc_var=dc_var, T2_dc_def=dc_def, T2_verdict=verdict_t2(dc_var, dc_def))
    json.dump(summ, open(OUT / "summary.json", "w"), ensure_ascii=False, indent=1, default=float)
    print(json.dumps(summ, ensure_ascii=False, indent=1, default=float))


if __name__ == "__main__":
    main()
