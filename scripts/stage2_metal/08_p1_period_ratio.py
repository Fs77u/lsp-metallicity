"""Stage 2 (metallicity effect), step 8: test of the theory thread's
pre-registered prediction P1 (theory/README.md in PR #2, 2026-12-14).

P1: at fixed luminosity (-3.8 < M_RP < -2), for LSP stars whose pulsation
period lies on the first-overtone sequence,
    d log10(P_LSP / P_puls) / d[M/H]  ~ -0.4   (accepted range -0.15 .. -0.6);
zero or positive falsifies the two-stage TNE model.
[M/H]: XGBoost (primary), GSP-Spec strict (secondary). Version without dusty
stars (E(Ks-W3) >= 0.1, AllWISE via scripts/stage2_massloss/, PR #5).

Choices fixed BEFORE looking at any [M/H] dependence (written 2026-12-14):
* LSP star  : not ellipsoidal, at least one period passing Eq. 10 and at least
              one that does not. P_LSP = the Eq.10 period with the largest G
              amplitude, P_puls = the non-Eq.10 period with the largest G amplitude.
* 1O sequence (primary): in the band, fit log P_puls = a + b*M_RP robustly,
              then a 2-component Gaussian mixture on the residuals; stars in
              the shorter-period component (posterior > 0.8) are 1O, the
              longer one is the fundamental (sequence C). Uses M_RP, not the
              Wesenheit, so that the colour (which tracks [M/H]) does not enter
              the sequence assignment. The [M/H] and P_LSP are never used.
  (alternative): the same with the Wesenheit W_RP, and a plain period window
              35 d < P_puls < 100 d.
* Fit        : OLS  log10(P_LSP/P_puls) = c0 + c1*[M/H] + c2*(M_RP+3) ; c1 is
              the tested slope, with bootstrap (1000) errors.
* Verdict    : c1 in [-0.6, -0.15] -> consistent; c1 >= 0 -> falsified;
              otherwise "negative but outside range". The 95% bootstrap
              interval is reported alongside.
Writes results/stage2_metal/p1_period_ratio.csv, p1_sequences.png
"""
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import abs_mag, is_ellipsoidal, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402

LO, HI = -3.8, -2.0
RNG = np.random.default_rng(20261214)


def periods(df):
    P, A = g_periods_amplitudes(df)
    L = is_lsp_period(P, A)
    r = np.arange(len(P))
    Ap = np.where(~L & np.isfinite(A), A, -np.inf)
    ip = np.argmax(Ap, 1)
    Al = np.where(L, A, -np.inf)
    il = np.argmax(Al, 1)
    out = pd.DataFrame({"source_id": df["source_id"].to_numpy()})
    out["P_puls"] = np.where(np.isfinite(Ap[r, ip]), P[r, ip], np.nan)
    out["P_lsp"] = np.where(np.isfinite(Al[r, il]), P[r, il], np.nan)
    dom = np.argmax(np.where(np.isfinite(A), A, -np.inf), 1)
    out["ell"] = is_ellipsoidal(A[r, dom], rv_amplitude(df))
    out["M_RP"] = abs_mag(df["phot_rp_mean_mag"], df["parallax"])
    out["W_RP"] = out["M_RP"] - 1.3 * (df["phot_bp_mean_mag"] - df["phot_rp_mean_mag"]).to_numpy()
    return out


def gmm2(x, n_iter=300):
    """Two-component 1-D Gaussian mixture (EM). Returns (means, sds, weights, resp)."""
    mu = np.quantile(x, [0.25, 0.75]); sd = np.array([x.std() / 2] * 2); w = np.array([0.5, 0.5])
    for _ in range(n_iter):
        lp = np.log(w) - 0.5 * ((x[:, None] - mu) / sd) ** 2 - np.log(sd)
        lp -= lp.max(1, keepdims=True)          # log-sum-exp: no 0/0 for narrow components
        resp = np.exp(lp); resp /= resp.sum(1, keepdims=True)
        nk = resp.sum(0)
        w = nk / len(x); mu = (resp * x[:, None]).sum(0) / nk
        sd = np.sqrt((resp * (x[:, None] - mu) ** 2).sum(0) / nk)
    o = np.argsort(mu)
    return mu[o], sd[o], w[o], resp[:, o]


def assign_1o(d, lumcol):
    """Return boolean mask of 1O stars (shorter-period mixture component)."""
    x = d[lumcol].to_numpy(); y = np.log10(d["P_puls"].to_numpy())
    b, a = np.polyfit(x, y, 1)
    for _ in range(5):            # robust: iterate with 2.5-sigma clipping
        res = y - (a + b * x); s = 1.4826 * np.median(np.abs(res - np.median(res)))
        k = np.abs(res - np.median(res)) < 2.5 * s
        b, a = np.polyfit(x[k], y[k], 1)
    res = y - (a + b * x)
    mu, sd, w, resp = gmm2(res)
    return resp[:, 0] > 0.8, dict(lum=lumcol, slope=b, mu=mu, sd=sd, w=w)


def fit(d, mhcol):
    y = np.log10(d["P_lsp"] / d["P_puls"]).to_numpy()
    X = np.column_stack([np.ones(len(d)), d[mhcol], d["M_RP"] + 3])
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    bs = []
    for _ in range(1000):
        i = RNG.integers(0, len(d), len(d))
        bs.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0][1])
    se = np.std(bs)
    lo95, hi95 = np.quantile(bs, [0.025, 0.975])
    if -0.6 <= c[1] <= -0.15:
        verdict = "consistent"
    elif c[1] >= 0:
        verdict = "falsified"
    else:
        verdict = "negative but outside range"
    return dict(slope=c[1], se=se, lo95=lo95, hi95=hi95, n=len(d),
                median_ratio=float(np.median(10 ** y)), verdict=verdict)


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    d = periods(df)
    x = pd.read_parquet(ROOT / "data" / "xgboost_mh.parquet")[["source_id", "mh_xgboost"]]
    d = d.merge(x, on="source_id", how="left")
    f = df["flags_gspspec"].fillna("").astype(str)
    strict = f.str.len().ge(13) & f.str[:13].eq("0" * 13)
    d["mh_gspspec_strict"] = np.where(strict, df["mh_gspspec"], np.nan)
    irf = ROOT / "data" / "dr4_lpv_3kpc_ir.parquet"
    d["E_KW3"] = np.nan
    if irf.exists():
        src = ROOT / "scripts" / "stage2_massloss" / "03_ir_excess.py"   # from PR #5
        if not src.exists():
            src = Path("/tmp/ml/scripts/stage2_massloss/03_ir_excess.py")
        spec = importlib.util.spec_from_file_location("ir", src)
        ir = importlib.util.module_from_spec(spec); spec.loader.exec_module(ir)
        dir_ = ir.prepare(pd.read_parquet(irf))
        dir_ = dir_[dir_["M_RP"] < -1].copy()      # same domain as PR #5's excess
        dir_["E_KW3"] = ir.add_excess(dir_, "k_w3", "w3_ok")
        d = d.drop(columns="E_KW3").merge(dir_[["source_id", "E_KW3"]], on="source_id", how="left")

    band = d[~d["ell"] & (d["M_RP"] > LO) & (d["M_RP"] < HI) & np.isfinite(d["P_puls"])].copy()
    seqs = {}
    for name, lum in [("1O_by_M_RP (primary)", "M_RP"), ("1O_by_W_RP", "W_RP")]:
        m, info = assign_1o(band, lum)
        seqs[name] = m
        print(name, {k: np.round(v, 3) for k, v in info.items() if k != "lum"})
    seqs["35d<P_puls<100d"] = band["P_puls"].between(35, 100).to_numpy()

    rows = []
    lsp = np.isfinite(band["P_lsp"]).to_numpy()
    for sname, smask in seqs.items():
        for mhcol in ["mh_xgboost", "mh_gspspec_strict"]:
            for dname, dmask in [("all", np.ones(len(band), bool)),
                                 ("no dusty E(Ks-W3)>=0.1", ~(band["E_KW3"] >= 0.1).to_numpy()
                                  & np.isfinite(band["E_KW3"]).to_numpy())]:
                s = band[smask & lsp & dmask & np.isfinite(band[mhcol]).to_numpy()]
                if len(s) < 30:
                    continue
                rows.append(dict(sequence=sname, mh=mhcol, dust=dname, **fit(s, mhcol)))
    out = pd.DataFrame(rows)
    p = ROOT / "results" / "stage2_metal"
    out.to_csv(p / "p1_period_ratio.csv", index=False)
    print(out.round(3).to_string(index=False))
    plot(band, seqs["1O_by_M_RP (primary)"], p / "p1_sequences.png")


def plot(band, m1o, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ax[0].scatter(np.log10(band["P_puls"]), band["M_RP"], s=1, c=np.where(m1o, "#d62728", "#999999"))
    ax[0].invert_yaxis(); ax[0].set_xlabel("log P_puls [d]"); ax[0].set_ylabel("M_RP")
    ax[0].set_title("pulsation periods, -3.8<M_RP<-2 (red = 1O)")
    s = band[m1o & np.isfinite(band["P_lsp"])]
    ax[1].scatter(s["mh_xgboost"], np.log10(s["P_lsp"] / s["P_puls"]), s=2, alpha=0.4)
    ax[1].set_xlabel("[M/H] XGBoost"); ax[1].set_ylabel("log10 P_LSP/P_puls")
    ax[1].set_title("1O LSP stars")
    fig.tight_layout(); fig.savefig(path, dpi=150)


if __name__ == "__main__":
    main()
