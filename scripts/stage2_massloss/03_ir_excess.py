"""Stage 2 / mass loss, step 3 (idea 4): mid-infrared excess vs LSP.

Question: do LPVs with an LSP carry more circumstellar dust (a proxy for
mass loss) than LPVs without one, at the same luminosity, colour and
pulsation amplitude? Does the excess grow with the LSP amplitude? And how
does the LSP-related excess depend on metallicity, given that LSPs are MORE
common at low [M/H] (stage 1) while dust forms LESS easily at low [M/H]?

Excess indicator: E(Ks-W3) = (Ks - W3) - photospheric locus(BP-RP).
The locus is the 20th percentile of Ks-W3 in BP-RP bins over the whole
sample (dust-free stars dominate the blue envelope). Ks-W4 is kept as a
second indicator. Ks (2MASS) and W3 (AllWISE) are not simultaneous, so for
large-amplitude Miras the scatter is large; pulsation amplitude is a
regressor and the analysis is repeated without Miras (A_G dom < 0.4 mag).

Quality: W3 S/N grade A/B, cc_flags clean in W3, ext_flg 0, W3 not
saturated (w3sat < 0.05), 2MASS Ks present, |b| > 5 deg for the main fit
(W3 confusion with ISM emission in the plane), elliptical variables removed.

Usage:  python scripts/stage2_massloss/03_ir_excess.py [--mh xgboost|gspspec_strict|gspphot]
Inputs: data/dr4_lpv_3kpc_ir.parquet (01 + 01b), data/xgboost_mh.parquet (optional)
Outputs: results/stage2_massloss/ir_*.csv, fig_ir_*.png
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import abs_mag, is_ellipsoidal, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402
from lspml.stats import wilson  # noqa: E402

OUT = ROOT / "results" / "stage2_massloss"
MRP_BINS = [-5.0, -3.5, -3.0, -2.5, -2.0, -1.0]


def gspspec_good(flags: pd.Series) -> np.ndarray:
    f = flags.fillna("").astype(str)
    return f.str.len().ge(13).to_numpy() & f.str[:13].eq("0" * 13).to_numpy()


def _s(x):
    return x.decode() if isinstance(x, bytes) else ("" if x is None else str(x))


def prepare(df: pd.DataFrame) -> pd.DataFrame:
    P, A = g_periods_amplitudes(df)
    lspmask = is_lsp_period(P, A)
    a_rv = rv_amplitude(df)
    Af = np.where(np.isfinite(A), A, -np.inf)
    dom = np.argmax(Af, axis=1)
    rows = np.arange(len(A))
    d = pd.DataFrame({"source_id": df["source_id"].to_numpy()})
    d["p_dom"] = P[rows, dom]
    d["a_dom"] = A[rows, dom]
    d["lsp_dom"] = lspmask[rows, dom] & np.isfinite(d["a_dom"]).to_numpy()
    d["lsp_any"] = lspmask.any(axis=1)
    # LSP amplitude: largest G semi-amplitude among periods passing Eq. 10
    a_lsp = np.where(lspmask, A, np.nan)
    with np.errstate(all="ignore"):
        d["a_lsp"] = np.nanmax(np.where(np.isfinite(a_lsp), a_lsp, -np.inf), axis=1)
    d.loc[~d["lsp_any"], "a_lsp"] = 0.0
    # pulsation amplitude: largest amplitude among non-LSP periods
    a_pul = np.where(~lspmask & np.isfinite(A), A, -np.inf)
    d["a_pul"] = np.max(a_pul, axis=1)
    d.loc[~np.isfinite(d["a_pul"]), "a_pul"] = 0.0
    d["ell"] = is_ellipsoidal(d["a_dom"], a_rv)
    d["G"] = df["phot_g_mean_mag"].to_numpy()
    d["bp_rp"] = (df["phot_bp_mean_mag"] - df["phot_rp_mean_mag"]).to_numpy()
    d["M_RP"] = abs_mag(df["phot_rp_mean_mag"], df["parallax"])
    d["b"] = df["b"].to_numpy()
    d["chem"] = df["chemical_type"].map(_s).to_numpy()
    d["mh_gspphot"] = df["mh_gspphot"].to_numpy()
    d["mh_gspspec_strict"] = np.where(gspspec_good(df["flags_gspspec"].map(_s)),
                                      df["mh_gspspec"], np.nan)
    d["mass_flame"] = df["mass_flame"].to_numpy()
    for c in ["k_m_2mass", "j_m_2mass", "w1mpro", "w2mpro", "w3mpro", "w3sigmpro",
              "w4mpro", "w4sigmpro", "w3sat", "w4sat", "ext_flg"]:
        d[c] = pd.to_numeric(df[c], errors="coerce").to_numpy()
    q = df["wise_ph_qual"].map(_s)
    cc = df["cc_flags"].map(_s)
    d["w3_ok"] = (q.str[2].isin(["A", "B"]) & cc.str[2].eq("0")).to_numpy() \
        & (d["ext_flg"] == 0).to_numpy() & (d["w3sat"] < 0.05).to_numpy()
    d["w4_ok"] = (q.str[3].isin(["A", "B"]) & cc.str[3].eq("0")).to_numpy() \
        & (d["ext_flg"] == 0).to_numpy() & (d["w4sat"] < 0.05).to_numpy()
    d["k_w3"] = d["k_m_2mass"] - d["w3mpro"]
    d["k_w4"] = d["k_m_2mass"] - d["w4mpro"]
    return d


def add_excess(d: pd.DataFrame, col: str, ok: str) -> pd.Series:
    """Excess over a 'naked photosphere' locus: 20th percentile vs BP-RP."""
    m = d[ok] & np.isfinite(d[col]) & np.isfinite(d["bp_rp"])
    bins = np.quantile(d.loc[m, "bp_rp"], np.linspace(0, 1, 21))
    idx = np.clip(np.digitize(d["bp_rp"], bins) - 1, 0, 19)
    loc = d[m].groupby(idx[m.to_numpy()])[col].quantile(0.2)
    mid = 0.5 * (bins[1:] + bins[:-1])
    base = np.interp(d["bp_rp"], mid[loc.index], loc.to_numpy())
    return pd.Series(np.where(m, d[col] - base, np.nan), index=d.index)


def ols(d: pd.DataFrame, y: str, terms: list[str]) -> pd.DataFrame:
    import statsmodels.api as sm
    X = sm.add_constant(d[terms].astype(float))
    r = sm.OLS(d[y].astype(float), X).fit(cov_type="HC3")
    return pd.DataFrame({"term": r.params.index, "beta": r.params.values,
                         "se": r.bse.values, "z": r.tvalues.values, "n": int(r.nobs)})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mh", default="xgboost", choices=["xgboost", "gspspec_strict", "gspphot"])
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc_ir.parquet")
    d = prepare(df)
    xg = ROOT / "data" / "xgboost_mh.parquet"
    if xg.exists():
        d = d.merge(pd.read_parquet(xg)[["source_id", "mh_xgboost"]], on="source_id", how="left")
    else:
        d["mh_xgboost"] = np.nan
    d["mh"] = d[f"mh_{args.mh}"]
    n0 = len(d)
    d = d[~d["ell"] & np.isfinite(d["M_RP"]) & (d["M_RP"] < MRP_BINS[-1])].copy()
    d["E_KW3"] = add_excess(d, "k_w3", "w3_ok")
    d["E_KW4"] = add_excess(d, "k_w4", "w4_ok")
    hi_b = np.abs(d["b"]) > 5
    print(f"stars {n0} -> non-ELL, M_RP<-1: {len(d)}; W3 ok: {d['w3_ok'].mean():.2f}; "
          f"|b|>5: {hi_b.mean():.2f}; with [M/H] ({args.mh}): {np.isfinite(d['mh']).sum()}")

    tag = args.mh
    # --- (a) medians of the excess, LSP vs not, per luminosity bin --------------
    rows = []
    for sample, m in {"all_b": np.ones(len(d), bool), "b_gt5": hi_b.to_numpy(),
                      "b_gt5_noMira": (hi_b & (d["a_pul"] < 0.4)).to_numpy()}.items():
        dd = d[m]
        for ycol in ["E_KW3", "E_KW4"]:
            for lb, g in dd.groupby(pd.cut(dd["M_RP"], MRP_BINS), observed=True):
                for flag in ["lsp_dom", "lsp_any"]:
                    y1 = g.loc[g[flag], ycol].dropna()
                    y0 = g.loc[~g[flag], ycol].dropna()
                    if len(y1) < 10 or len(y0) < 10:
                        continue
                    boot = [np.median(np.random.choice(y1, len(y1))) -
                            np.median(np.random.choice(y0, len(y0))) for _ in range(300)]
                    rows.append(dict(sample=sample, y=ycol, flag=flag, M_RP_bin=str(lb),
                                     n_lsp=len(y1), n_non=len(y0),
                                     med_lsp=np.median(y1), med_non=np.median(y0),
                                     diff=np.median(y1) - np.median(y0), diff_se=np.std(boot),
                                     frac_excess_lsp=(y1 > 0.5).mean(),
                                     frac_excess_non=(y0 > 0.5).mean()))
    med = pd.DataFrame(rows)
    med.to_csv(OUT / "ir_excess_medians.csv", index=False)
    print(med[(med["sample"] == "b_gt5") & (med["y"] == "E_KW3")].round(3).to_string(index=False))

    # --- (b) regressions -------------------------------------------------------
    base = d[hi_b & np.isfinite(d["E_KW3"])].copy()
    base["M_RP_c"] = base["M_RP"] + 3
    base["bp_rp_c"] = base["bp_rp"] - 3
    base["lsp"] = base["lsp_any"].astype(float)
    base["log_a_pul"] = np.log10(np.clip(base["a_pul"], 0.005, None))
    base["a_lsp_c"] = base["a_lsp"]
    regs = []
    regs.append(ols(base, "E_KW3", ["lsp", "M_RP_c", "bp_rp_c", "log_a_pul"]).assign(model="lsp_flag"))
    regs.append(ols(base, "E_KW3", ["a_lsp_c", "M_RP_c", "bp_rp_c", "log_a_pul"]).assign(model="lsp_amplitude"))
    lsp_only = base[base["lsp_any"]]
    regs.append(ols(lsp_only, "E_KW3", ["a_lsp_c", "M_RP_c", "bp_rp_c", "log_a_pul"]).assign(model="lsp_amplitude_within_lsp"))
    zz = base[np.isfinite(base["mh"])].copy()
    zz["mh_c"] = zz["mh"] + 0.3
    zz["lsp_x_mh"] = zz["lsp"] * zz["mh_c"]
    regs.append(ols(zz, "E_KW3", ["lsp", "mh_c", "lsp_x_mh", "M_RP_c", "bp_rp_c", "log_a_pul"]).assign(model=f"lsp_x_mh[{tag}]"))
    agb = zz[zz["M_RP"] < -2]
    regs.append(ols(agb, "E_KW3", ["lsp", "mh_c", "lsp_x_mh", "M_RP_c", "bp_rp_c", "log_a_pul"]).assign(model=f"lsp_x_mh_AGB[{tag}]"))
    nomira = zz[zz["a_pul"] < 0.4]
    regs.append(ols(nomira, "E_KW3", ["lsp", "mh_c", "lsp_x_mh", "M_RP_c", "bp_rp_c", "log_a_pul"]).assign(model=f"lsp_x_mh_noMira[{tag}]"))
    w4 = d[hi_b & np.isfinite(d["E_KW4"])].copy()
    w4["M_RP_c"] = w4["M_RP"] + 3
    w4["bp_rp_c"] = w4["bp_rp"] - 3
    w4["lsp"] = w4["lsp_any"].astype(float)
    w4["log_a_pul"] = np.log10(np.clip(w4["a_pul"], 0.005, None))
    regs.append(ols(w4, "E_KW4", ["lsp", "M_RP_c", "bp_rp_c", "log_a_pul"]).assign(model="lsp_flag_KW4"))
    reg = pd.concat(regs)
    reg.to_csv(OUT / f"ir_excess_regression_{tag}.csv", index=False)
    print(reg.round(4).to_string(index=False))

    # --- (c) excess vs [M/H] for LSP / non-LSP (binned) -------------------------
    rows = []
    for flag_val, g in zz.groupby("lsp_any"):
        for zb, gg in g.groupby(pd.cut(g["mh"], [-1.5, -0.6, -0.35, -0.15, 0.05, 0.5]), observed=True):
            y = gg["E_KW3"]
            rows.append(dict(lsp=bool(flag_val), mh_bin=str(zb), mh_mid=zb.mid, n=len(y),
                             med=np.median(y), se=1.2533 * np.std(y) / np.sqrt(len(y)),
                             frac_gt05=(y > 0.5).mean()))
    zt = pd.DataFrame(rows)
    zt.to_csv(OUT / f"ir_excess_vs_mh_{tag}.csv", index=False)

    # --- (d) "dust budget": share of IR-excess stars that have an LSP ---------
    rows = []
    for thr in [0.3, 0.5, 1.0]:
        for lb, g in base.groupby(pd.cut(base["M_RP"], MRP_BINS), observed=True):
            ex = g["E_KW3"] > thr
            k, n = int(g.loc[ex, "lsp_any"].sum()), int(ex.sum())
            p, lo, hi = wilson(k, n)
            k0, n0_ = int(g["lsp_any"].sum()), len(g)
            rows.append(dict(threshold=thr, M_RP_bin=str(lb), n_excess=n, lsp_frac_in_excess=p,
                             lo68=lo, hi68=hi, lsp_frac_all=k0 / n0_))
    pd.DataFrame(rows).to_csv(OUT / "ir_excess_lsp_share.csv", index=False)

    plot(base, zz, OUT / f"fig_ir_excess_{tag}.png")


def plot(base, zz, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for flag, lab, c in [(False, "no LSP", "#4C72B0"), (True, "LSP", "#DD8452")]:
        g = base[base["lsp_any"] == flag]
        s = g.groupby(pd.cut(g["M_RP"], np.arange(-5, -0.9, 0.25)), observed=True)["E_KW3"]
        x = [i.mid for i in s.median().index]
        ax[0].plot(x, s.median().values, "o-", color=c, label=lab)
        ax[0].fill_between(x, s.quantile(0.25).values, s.quantile(0.75).values, color=c, alpha=0.15)
    ax[0].set_xlabel("M_RP"); ax[0].set_ylabel("E(Ks-W3) [mag]"); ax[0].invert_xaxis()
    ax[0].legend(); ax[0].set_title("IR excess vs luminosity (|b|>5)")

    g = base[base["lsp_any"]]
    s = g.groupby(pd.qcut(g["a_lsp"], 10), observed=True)["E_KW3"]
    x = [i.mid for i in s.median().index]
    ax[1].errorbar(x, s.median().values,
                   yerr=1.2533 * s.std().values / np.sqrt(s.count().values), fmt="o-", color="#DD8452")
    ax[1].set_xlabel("LSP G semi-amplitude [mag]"); ax[1].set_ylabel("median E(Ks-W3)")
    ax[1].set_title("excess vs LSP amplitude")

    for flag, lab, c in [(False, "no LSP", "#4C72B0"), (True, "LSP", "#DD8452")]:
        g = zz[zz["lsp_any"] == flag]
        s = g.groupby(pd.cut(g["mh"], [-1.5, -0.6, -0.35, -0.15, 0.05, 0.5]), observed=True)["E_KW3"]
        x = [i.mid for i in s.median().index]
        ax[2].errorbar(x, s.median().values,
                       yerr=1.2533 * s.std().values / np.sqrt(s.count().values), fmt="o-", color=c, label=lab)
    ax[2].set_xlabel("[M/H]"); ax[2].set_ylabel("median E(Ks-W3)"); ax[2].legend()
    ax[2].set_title("excess vs metallicity")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
