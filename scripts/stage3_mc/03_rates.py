"""Stage 3 / step 3: LSP rates in the LMC and SMC per M_I bin, efficiency-corrected, for O-rich and
C-rich stars, per red giant (denominator from the OGLE-III maps) and per LPV.
SMC/LMC odds ratios per bin and combined (Mantel-Haenszel over bins). Turned into a slope per dex
with Delta[Fe/H] = FEH['smc'] - FEH['lmc'].
Output: OUT/rates_by_bin.csv, OUT/odds_ratios.csv, OUT/missed_bound.csv"""
from common import *

ACUTS = [0.004, 0.008, 0.016, 0.032]
MAIN = (-4.05, -3.1)


def eff_fn(E, g, b):
    e = E[(E.galaxy == g) & (E.bin == b)].sort_values("A_inj")
    if e.empty:
        return lambda a: np.full_like(np.asarray(a, float), np.nan)
    la, ef = np.log10(e.A_inj.to_numpy()), e.eff.to_numpy()
    return lambda a: np.interp(np.log10(a), la, ef)


def red_giants(g, Dg):
    """map stars in the colour window of O-rich LPVs (2.5th pct of LPV V-I per bin, no red limit)"""
    M = pd.read_csv(OUT / f"maps_rg_{g}.csv.gz")
    cat = catalogue(g)
    cat["field"] = cat.field.str.upper()
    M = M.merge(cat[["field", "dbno", "id", "sp"]], on=["field", "dbno"], how="left")
    M["bin"] = pd.cut(M.MI, BINS).astype(str)
    lpvO = M[M.sp == "O"]
    blue = lpvO.groupby("bin").VI.quantile(0.025)
    M["blue_edge"] = M.bin.map(blue)
    M0 = M
    M = M[M.VI >= M.blue_edge].copy()
    # noise floor of the map rms at given I: median sI of blue (0.6<V-I<0.9, mostly non-variable) stars
    ib = np.arange(12, 16.8, 0.2)
    bl = M0[M0.VI < 0.9]
    fl = bl.groupby(pd.cut(bl.I, ib), observed=False).sI.median().to_numpy()
    ok = np.isfinite(fl)
    M["sI_floor"] = np.interp(M.I, (ib[:-1] + 0.1)[ok], fl[ok])
    M["A_est"] = np.sqrt(2 * np.clip(M.sI ** 2 - M.sI_floor ** 2, 0, None))
    return M


def mh(tab):
    """Mantel-Haenszel OR across strata; tab rows: a=SMC yes, b=SMC no, c=LMC yes, d=LMC no (floats ok).
    Variance: Robins-Breslow-Greenland."""
    a, b, c, d = (tab[k].to_numpy(float) for k in "abcd")
    n = a + b + c + d
    R, S = a * d / n, b * c / n
    P, Q = (a + d) / n, (b + c) / n
    OR = R.sum() / S.sum()
    var = (P * R).sum() / (2 * R.sum() ** 2) + ((P * S + Q * R).sum()) / (2 * R.sum() * S.sum()) + (Q * S).sum() / (2 * S.sum() ** 2)
    return OR, np.sqrt(var)


def main():
    E = pd.read_csv(OUT / "efficiency.csv")
    dfeh = FEH["smc"] - FEH["lmc"]
    rows, miss = [], []
    for tag, g in [("lmc", "lmc"), ("smc", "smc"), ("lmc_degr", "lmc")]:
        f = OUT / f"detect_{tag}.csv.gz"
        if not f.exists():
            continue
        D = pd.read_csv(f)
        D = D[~D.ell_flag & (D.MI > BINS[0]) & (D.MI <= BINS[-1])]
        D["bin"] = pd.cut(D.MI, BINS).astype(str)
        M = red_giants(g, D)
        for b in sorted(D.bin.dropna().astype(str).unique()):
            if b in ("nan", "None"):
                continue
            ef = eff_fn(E, "smc" if tag == "smc" else "lmc", b)
            for sp in ("O", "C"):
                Db = D[(D.bin == b) & (D.sp == sp)]
                Mb = M[M.bin == b]
                n_rg = len(Mb) - (Mb.sp == ("C" if sp == "O" else "O")).sum() if sp == "O" else (Mb.sp == "C").sum()
                for ac in ACUTS:
                    hit = Db[Db.det & (Db.A_lsp >= ac)]
                    e_hit = np.clip(ef(hit.A_lsp.to_numpy()), 0.2, 1)
                    e_cut = float(ef(np.array([ac]))[0])
                    rows.append(dict(sample=tag, bin=b, sp=sp, A_cut=ac, n_lpv=len(Db), n_rg=int(n_rg),
                                     n_det=len(hit), n_corr=float((1 / e_hit).sum()) if len(hit) else 0.0,
                                     eff_at_cut=e_cut,
                                     frac_lpv=len(hit) / max(len(Db), 1), cat_lsp_frac=Db.lsp_flag.mean() if len(Db) else np.nan))
                    if sp == "O":
                        nl = Mb[Mb.id.isna()]
                        miss.append(dict(sample=tag, bin=b, A_cut=ac, n_rg=len(Mb), n_lpv_in_map=int(Mb.id.notna().sum()),
                                         n_nonlpv_could_host=int((nl.A_est >= ac).sum()), n_det=len(hit)))
    R = pd.DataFrame(rows)
    R["rate_rg"] = R.n_corr / R.n_rg.clip(lower=1)
    R["rate_lpv"] = R.n_corr / R.n_lpv.clip(lower=1)
    R.to_csv(OUT / "rates_by_bin.csv", index=False)
    Mi = pd.DataFrame(miss)
    Mi["miss_ratio"] = Mi.n_nonlpv_could_host / Mi.n_det.clip(lower=1)
    Mi.to_csv(OUT / "missed_bound.csv", index=False)

    # odds ratios SMC vs LMC (and SMC vs degraded LMC)
    out = []
    for ref in ("lmc", "lmc_degr"):
        for sp in ("O", "C"):
            for ac in ACUTS:
                for denom in ("rg", "lpv"):
                    S = R[(R["sample"] == "smc") & (R.sp == sp) & (R.A_cut == ac)].set_index("bin")
                    L = R[(R["sample"] == ref) & (R.sp == sp) & (R.A_cut == ac)].set_index("bin")
                    nn = f"n_{denom}"
                    for b in list(S.index.intersection(L.index)) + ["MAIN"]:
                        if b == "MAIN":
                            bb = [x for x in S.index.intersection(L.index)
                                  if MAIN[0] <= float(x.strip("(]").split(",")[0]) and float(x.strip("(]").split(",")[1]) <= MAIN[1]]
                        else:
                            bb = [b]
                        T = pd.DataFrame(dict(a=S.loc[bb, "n_corr"], b=S.loc[bb, nn] - S.loc[bb, "n_corr"],
                                              c=L.loc[bb, "n_corr"], d=L.loc[bb, nn] - L.loc[bb, "n_corr"]))
                        T = T[(T > 0).all(axis=1)]
                        if T.empty:
                            continue
                        OR, se = mh(T)
                        out.append(dict(ref=ref, sp=sp, A_cut=ac, denom=denom, bin=b, OR=OR,
                                        lo95=OR * np.exp(-1.96 * se), hi95=OR * np.exp(1.96 * se),
                                        z=np.log(OR) / se, beta_per_dex=np.log(OR) / dfeh,
                                        eff_min=min(S.loc[bb, "eff_at_cut"].min(), L.loc[bb, "eff_at_cut"].min()),
                                        n_smc=S.loc[bb, nn].sum(), n_ref=L.loc[bb, nn].sum(),
                                        rate_smc=T.a.sum() / (T.a + T.b).sum(), rate_ref=T.c.sum() / (T.c + T.d).sum()))
    O = pd.DataFrame(out)
    O.to_csv(OUT / "odds_ratios.csv", index=False)
    pd.set_option("display.width", 250)
    print(O[(O.ref == "lmc") & (O.bin == "MAIN")].round(3).to_string())


if __name__ == "__main__":
    main()
