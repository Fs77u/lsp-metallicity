"""Stage 3 / mixed model, step 1: the observables the mixed model must fit.

Sample = P2/P4 sample (-3.8 < M_RP < -2, scripts/stage3_predictions/10_test_p4_p6.py),
split by dust (E(Ks-W3) from the RV-LPV x AllWISE match, as in
scripts/stage3_predictions/11_posthoc_dust.py) and by [M/H] source.

For each subset:
  beta_det                 logit lsp_any ~ [M/H] + covariates
  beta_q25/q50/q75         same, LSP counted only above the 25/50/75 % point of detected a_lsp (P2)
  beta_g{gc}, gamma_star   threshold scaled by 10^(gc/2 [M/H]) (P4)
  amp_slope_q50            OLS log a_lsp ~ [M/H] + cov, detected a_lsp above its median
  puls_slope               OLS log a_puls ~ [M/H] + cov, a_puls = largest non-LSP amplitude
  ratio_slope              OLS log(a_lsp/a_puls) ~ [M/H] + cov (LSP stars with a pulsation period)
Also the dust bias of XGBoost [M/H]: (xgb - gspspec_strict) vs E, and the
dusty-star numbers again with XGBoost corrected by that relation (post hoc).

Output: results/stage3_mixed/observables.csv, xgb_dust_bias.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

spec = importlib.util.spec_from_file_location("m", ROOT / "scripts" / "stage3_predictions" / "10_test_p4_p6.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
WISE = Path("/mnt/project-files/anomaly-data/lpv_allwise.csv.gz")
OUT = ROOT / "results" / "stage3_mixed"
GCUTS = np.round(np.arange(0, 3.0001, 0.1), 2)


def excess(d):
    ok = np.isfinite(d["k_w3"]) & np.isfinite(d["bp_rp"]) & d["cc_ok"]
    bins = np.quantile(d.loc[ok, "bp_rp"], np.linspace(0, 1, 21))
    idx = np.clip(np.digitize(d["bp_rp"], bins) - 1, 0, 19)
    loc = d[ok].groupby(idx[ok.to_numpy()])["k_w3"].quantile(0.2)
    mid = 0.5 * (bins[1:] + bins[:-1])
    base = np.interp(d["bp_rp"], mid[loc.index], loc.to_numpy())
    return np.where(ok, d["k_w3"] - base, np.nan)


def covX(d, mh):
    return np.column_stack([np.ones(len(d)), mh, d["M_RP"] + 3, d["G"] - 10,
                            np.log10(d["n_obs"]) - 2.8])


def summarize(d, mh=None):
    mh = d["mh"].to_numpy() if mh is None else mh
    lsp = d["lsp_any"].to_numpy()
    a = d["a_lsp"].to_numpy()
    X = covX(d, mh)
    o = dict(n=len(d), n_lsp=int(lsp.sum()), frac=lsp.mean(),
             amp_iqr=float(np.log10(np.percentile(a[lsp], 75) / np.percentile(a[lsp], 25))))
    rng = np.random.default_rng(3)
    al = a[lsp]
    o["amp_iqr_se"] = float(np.std([
                                    np.log10(np.percentile(x, 75) / np.percentile(x, 25))
                                    for x in (rng.choice(al, al.size) for _ in range(200))]))
    b, se = logistic_irls(X, lsp.astype(float))
    o["beta_det"], o["se_det"] = b[1], se[1]
    for q in (25, 50, 75):
        c = np.percentile(a[lsp], q)
        b, se = logistic_irls(X, (lsp & (a > c)).astype(float))
        o[f"beta_q{q}"], o[f"se_q{q}"] = b[1], se[1]
    betas = []
    for gc in GCUTS:
        s = a * 10 ** (gc / 2 * mh)
        c = np.median(s[lsp])
        b, se = logistic_irls(X, (lsp & (s > c)).astype(float))
        o[f"beta_g{gc:.1f}"] = b[1]
        betas.append((b[1], se[1]))
    bb = np.array(betas)
    i = np.where(np.diff(np.sign(bb[:, 0])) != 0)[0]
    if len(i):
        j = i[0]
        o["gamma_star"] = float(np.interp(0, sorted([bb[j, 0], bb[j + 1, 0]]),
                                          [GCUTS[j], GCUTS[j + 1]] if bb[j, 0] < bb[j + 1, 0] else [GCUTS[j + 1], GCUTS[j]]))
        o["gamma_star_se"] = float(bb[j, 1] / abs((bb[j + 1, 0] - bb[j, 0]) / 0.1))
    sel = lsp & (a > np.median(a[lsp]))
    b, se = m.ols(np.log10(a[sel]), X[sel])
    o["amp_slope_q50"], o["amp_slope_q50_se"] = b[1], se[1]
    ap = d["a_puls"].to_numpy()
    sp = np.isfinite(ap) & (ap > 0)
    b, se = m.ols(np.log10(ap[sp]), X[sp])
    o["puls_slope"], o["puls_slope_se"] = b[1], se[1]
    sr = sp & lsp
    b, se = m.ols(np.log10(a[sr] / ap[sr]), X[sr])
    o["ratio_slope"], o["ratio_slope_se"] = b[1], se[1]
    return o


def add_puls(df, d):
    P, A = g_periods_amplitudes(df)
    L = is_lsp_period(P, A)
    Ap = np.where(~L & np.isfinite(A), A, -np.inf).max(1)
    s = pd.Series(np.where(np.isfinite(Ap), Ap, np.nan), index=df["source_id"].to_numpy())
    d["a_puls"] = s.reindex(d["source_id"]).to_numpy()
    return d


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    w = pd.read_csv(WISE)[["source_id", "k_m_2mass", "w3mpro", "cc_flags"]]
    both = {}
    for name, strict, src in [("xgboost", False, "xgboost"), ("gspspec_strict", True, "gspspec")]:
        d = m.sample(df, src, strict).merge(w, on="source_id", how="left")
        d["k_w3"] = d["k_m_2mass"] - d["w3mpro"]
        d["cc_ok"] = d["cc_flags"].astype(str).str[2].eq("0")
        d["E"] = excess(d)
        both[name] = add_puls(df, d)

    # XGBoost dust bias, measured on stars with both [M/H]
    x, s = both["xgboost"], both["gspspec_strict"][["source_id", "mh"]].rename(columns={"mh": "mh_s"})
    j = x.merge(s, on="source_id")
    j = j[np.isfinite(j["E"])]
    ebins = [-1, 0.05, 0.1, 0.2, 0.3, 0.5, 5]
    j["eb"] = pd.cut(j["E"], ebins)
    bias = j.groupby("eb", observed=True).apply(
        lambda g: pd.Series(dict(n=len(g), d_med=np.median(g["mh"] - g["mh_s"]),
                                 E_med=np.median(g["E"]))), include_groups=False).reset_index()
    bias["eb"] = bias["eb"].astype(str)
    bias.to_csv(OUT / "xgb_dust_bias.csv", index=False)
    d0 = bias.loc[bias["E_med"] < 0.1, "d_med"].mean()
    corr_E = bias["E_med"].to_numpy()
    corr_d = bias["d_med"].to_numpy() - d0
    print(bias)

    rows = []
    for name, d in both.items():
        subsets = [("all", np.ones(len(d), bool)), ("has_wise", np.isfinite(d["E"])),
                   ("dust_poor", d["E"] < 0.1), ("dusty", d["E"] >= 0.1)]
        for lab, sel in subsets:
            dd = d[sel.to_numpy() if hasattr(sel, "to_numpy") else sel]
            o = summarize(dd)
            o.update(mh=name, subset=lab)
            dd[["mh"]].to_csv(OUT / f"mh_{name}_{lab}.csv", index=False)   # for the model fit
            rows.append(o)
            if name == "xgboost" and lab in ("has_wise", "dusty"):
                mhc = dd["mh"].to_numpy() - np.interp(dd["E"], corr_E, corr_d)
                o = summarize(dd, mhc)
                o.update(mh="xgboost_dustcorr", subset=lab)
                rows.append(o)
    r = pd.DataFrame(rows)
    front = ["mh", "subset", "n", "n_lsp", "frac", "amp_iqr", "beta_det", "se_det", "beta_q25", "beta_q50", "beta_q75",
             "gamma_star", "gamma_star_se", "amp_slope_q50", "amp_slope_q50_se", "puls_slope", "puls_slope_se",
             "ratio_slope", "ratio_slope_se"]
    r = r[front + [c for c in r.columns if c not in front]]
    r.to_csv(OUT / "observables.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(r[front].round(3))


if __name__ == "__main__":
    main()
