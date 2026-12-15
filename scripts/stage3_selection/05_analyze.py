"""Selection function of the DR4 LSP flag versus metallicity, and the corrected beta.

Inputs : data/selection_sample.parquet, data/selection_hosts.parquet (01),
         injection results (04), main run tau=0.3 P_main (best match to the
         catalogue flags in the 80-star pilot), sensitivity runs tau=0.1, 1.
Outputs (results/stage3_selection/):
  recovery_by_mh.csv     recovery fraction per injected amplitude x [M/H] bin
  recovery_logit.csv     logistic model of recovery: does [M/H] matter at fixed
                         amplitude, with and without the host covariates?
  beta_corrected.csv     beta (d logit / d[M/H] at fixed M_RP) raw vs
                         completeness-corrected (Horvitz-Thompson), per LSP
                         amplitude cut and luminosity band
  validation.csv         emulator vs catalogue LSP flag (mode 'full'),
                         false positives (mode 'base')

Completeness model: logit P(rec) = spline-ish in log A + host covariates
  (G, log phot_g_n_obs, log A_puls, log P_main, M_RP) [+ [M/H]]
A_puls = largest published G semi-amplitude that is not LSP-like (Eq. 10),
P_main its period; 1 mmag / 100 d if none.
Corrected beta: every detected LSP with A_dom >= A_cut gets weight 1/C_i(A_dom)
(C from the model WITH [M/H], so any direct [M/H] dependence is corrected
too; C floored at 0.1 or 0.3 to cap the weights); the weighted rate per (M_RP bin, [M/H] bin) is fitted with logit p =
a_bin + beta [M/H] (fractional binomial likelihood, cell size = N). Raw beta
uses the same cut without weights. Errors: bootstrap over stars (200), the
completeness model refitted on bootstrap hosts each time.

Usage: python scripts/stage3_selection/05_analyze.py INJ_MAIN.csv [INJ_SENS.csv ...]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402

OUT = ROOT / "results" / "stage3_selection"
OUT.mkdir(parents=True, exist_ok=True)
MH_BINS = [-2.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.75]
MRP_BINS = [-5.0, -3.8, -3.5, -3.0, -2.5, -2.0, -1.0]
BANDS = {"all(-5,-1)": (-5, -1), "main(-3.8,-2)": (-3.8, -2)}
A_CUTS = [0.0, 0.01, 0.02, 0.04]
C_FLOORS = [0.1, 0.3]   # weights 1/C capped at 10 or 3.3
NBOOT = int(__import__("os").environ.get("NBOOT", 200))


def wlogit(X, y, w, n_iter=100):
    """Weighted logistic regression, fractional y allowed. Returns beta, se."""
    b = np.zeros(X.shape[1])
    for _ in range(n_iter):
        mu = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        W = w * np.clip(mu * (1 - mu), 1e-10, None)
        H = X.T @ (X * W[:, None]) + 1e-8 * np.eye(X.shape[1])
        step = np.linalg.solve(H, X.T @ (w * (y - mu)))
        b += step
        if np.max(np.abs(step)) < 1e-9:
            break
    mu = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
    H = X.T @ (X * (w * mu * (1 - mu))[:, None])
    return b, np.sqrt(np.diag(np.linalg.pinv(H)))


def host_covariates(df):
    """A_puls, P_main from the published G model (LSP-like periods excluded)."""
    P, A = g_periods_amplitudes(df)
    ok = np.isfinite(P) & np.isfinite(A) & ~is_lsp_period(P, A)
    Am = np.where(ok, A, -1)
    j = np.argmax(Am, axis=1)
    has = ok.any(axis=1)
    a = np.where(has, A[np.arange(len(A)), j], 1e-3)
    p = np.where(has, P[np.arange(len(P)), j], 100.0)
    return np.clip(a, 1e-3, None), p


def design(d, logA, with_mh):
    x = logA + 1.5
    cols = [np.ones(len(d)), x, x**2, x**3,
            d.G.to_numpy() - 10, np.log10(np.clip(d.n_obs.to_numpy(), 10, None)) - 2.5,
            np.log10(d.a_puls.to_numpy()) + 1.5, np.log10(d.p_main.to_numpy()) - 2,
            d.M_RP.to_numpy() + 3,
            x * (np.log10(d.a_puls.to_numpy()) + 1.5)]
    if with_mh:
        cols += [d.mh.to_numpy(), x * d.mh.to_numpy()]
    return np.column_stack(cols)


def fit_completeness(I, with_mh=True):
    X = design(I, np.log10(I.A_inj.to_numpy()), with_mh)
    return wlogit(X, I.rec.to_numpy(float), np.ones(len(I)))


def completeness(b, d, A, with_mh=True):
    X = design(d, np.log10(np.clip(A, 1e-3, None)), with_mh)
    return 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))


def beta_fit(S, w_det, a_cut, lo, hi):
    """Fractional-binomial fit over (M_RP bin, [M/H] bin) cells."""
    s = S[(S.M_RP > lo) & (S.M_RP < hi)]
    det = (s.lsp_dom & (s.a_dom >= a_cut)).to_numpy()
    w = np.where(det, w_det.loc[s.index].to_numpy(), 0.0)
    g = pd.DataFrame({"lb": pd.cut(s.M_RP, MRP_BINS).cat.codes, "mb": pd.cut(s.mh, MH_BINS).cat.codes,
                      "mh": s.mh, "w": w})
    c = g.groupby(["lb", "mb"]).agg(N=("w", "size"), W=("w", "sum"), mh=("mh", "mean")).reset_index()
    c = c[(c.N >= 15) & (c.lb >= 0) & (c.mb >= 0)]
    y = np.clip(c.W / c.N, 1e-4, 0.999).to_numpy()
    lbs = sorted(c.lb.unique())
    X = np.column_stack([(c.lb == k).to_numpy(float) for k in lbs] + [c.mh.to_numpy()])
    b, se = wlogit(X, y, c.N.to_numpy(float))
    return b[-1], se[-1]


def main():
    files = sys.argv[1:]
    S = pd.read_parquet(ROOT / "data" / "selection_sample.parquet")
    H = pd.read_parquet(ROOT / "data" / "selection_hosts.parquet")
    for D in (S, H):
        D["a_puls"], D["p_main"] = host_covariates(D)
    hcols = ["source_id", "mh", "M_RP", "G", "n_obs", "a_puls", "p_main", "lsp_dom", "lsp_any"]
    runs = {Path(f).stem: pd.read_csv(f).merge(H[hcols], on="source_id") for f in files}
    main_key = Path(files[0]).stem
    R = runs[main_key]

    # --- validation
    val = []
    for k, r in runs.items():
        fu, ba = r[r["mode"] == "full"], r[r["mode"] == "base"]
        val.append(dict(run=k, n_hosts=fu.source_id.nunique(),
                        agree=(fu.lsp == fu.lsp_dom).mean(),
                        full_fp_nonlsp=fu[~fu.lsp_dom].lsp.mean(), full_tp_lsp=fu[fu.lsp_dom].lsp.mean(),
                        base_fp_nonlsp=ba[~ba.lsp_dom].lsp.mean(), base_fp_lsphost=ba[ba.lsp_dom].lsp.mean(),
                        agree_by_mh=";".join(f"{v:.2f}" for v in fu.groupby(pd.cut(fu.mh, MH_BINS), observed=True)
                                             .apply(lambda x: (x.lsp == x.lsp_dom).mean()))))
    pd.DataFrame(val).to_csv(OUT / "validation.csv", index=False)
    print(pd.DataFrame(val).round(3).to_string())

    # --- recovery per amplitude x [M/H]
    rows = []
    for k, r in runs.items():
        I = r[r["mode"] == "inj"].copy()
        I["mhbin"] = pd.cut(I.mh, MH_BINS).astype(str)
        for hosts, J in (("all", I), ("nonLSP_hosts", I[~I.lsp_any]), ("LSP_hosts", I[I.lsp_dom])):
            t = J.groupby(["A_inj", "mhbin"]).rec.agg(["mean", "size"]).reset_index()
            t["run"], t["hosts"] = k, hosts
            rows.append(t)
    rec = pd.concat(rows)
    rec.to_csv(OUT / "recovery_by_mh.csv", index=False)
    print(rec[(rec.run == main_key) & (rec.hosts == "all")].pivot(index="A_inj", columns="mhbin", values="mean").round(2))

    # --- does [M/H] matter at fixed amplitude?
    lr = []
    for k, r in runs.items():
        I = r[r["mode"] == "inj"]
        for hosts, J in (("all", I), ("nonLSP_hosts", I[~I.lsp_any])):
            x = np.log10(J.A_inj.to_numpy()) + 1.5
            Xm = np.column_stack([np.ones(len(J)), x, x**2, x**3, J.mh.to_numpy()])
            bm, sm = wlogit(Xm, J.rec.to_numpy(float), np.ones(len(J)))
            b, s = fit_completeness(J)
            lr.append(dict(run=k, hosts=hosts, n=len(J), mh_coef_marginal=bm[-1], se_marginal=sm[-1],
                           mh_coef_conditional=b[-2], se_conditional=s[-2], mh_x_logA=b[-1], se_mh_x_logA=s[-1]))
    lr = pd.DataFrame(lr)
    lr.to_csv(OUT / "recovery_logit.csv", index=False)
    print(lr.round(3).to_string())

    # --- corrected beta
    rng = np.random.default_rng(7)
    out = []
    for k, r in runs.items():
        I = r[r["mode"] == "inj"].reset_index(drop=True)
        hosts = I.source_id.unique()
        bC, _ = fit_completeness(I)
        for band, (lo, hi) in BANDS.items():
            for a_cut, floor in [(a, f) for a in A_CUTS for f in C_FLOORS]:
                one = pd.Series(1.0, index=S.index)
                C = pd.Series(completeness(bC, S, S.a_dom.to_numpy()), index=S.index)
                w = 1 / C.clip(lower=floor)
                raw = beta_fit(S, one, a_cut, lo, hi)
                cor = beta_fit(S, w, a_cut, lo, hi)
                boots = []
                for _ in range(NBOOT if k == main_key else max(NBOOT // 5, 10)):
                    hs = rng.choice(hosts, len(hosts))
                    Ib = I.set_index("source_id").loc[hs].reset_index()
                    bb, _ = fit_completeness(Ib)
                    Sb = S.loc[rng.choice(S.index, len(S))]
                    Sb = Sb.reset_index(drop=True)
                    Cb = pd.Series(completeness(bb, Sb, Sb.a_dom.to_numpy()), index=Sb.index)
                    rb = beta_fit(Sb, pd.Series(1.0, index=Sb.index), a_cut, lo, hi)[0]
                    cb = beta_fit(Sb, 1 / Cb.clip(lower=floor), a_cut, lo, hi)[0]
                    boots.append((rb, cb))
                boots = np.array(boots)
                out.append(dict(run=k, band=band, A_cut=a_cut, C_floor=floor, beta_raw=raw[0], se_raw=boots[:, 0].std(),
                                beta_corr=cor[0], se_corr=boots[:, 1].std(),
                                shift=cor[0] - raw[0], se_shift=(boots[:, 1] - boots[:, 0]).std(),
                                mean_C=float(C[S.lsp_dom & (S.a_dom >= a_cut)].mean())))
                print(out[-1], flush=True)
    pd.DataFrame(out).to_csv(OUT / "beta_corrected.csv", index=False)


if __name__ == "__main__":
    main()
