"""Step 2: rough LSP incidence vs metallicity at fixed luminosity.

Reads data/dr4_lpv_3kpc.parquet (step 1) and writes
  results/tally_lsp_vs_mh.csv      fractions per (luminosity bin, [M/H] bin, cut)
  results/logit_lsp_rough.csv      plain logistic regression, no selection function
  results/fig_lsp_vs_mh.png

LSP flag: Eq. 10 of arXiv:2310.06051 on the dominant G period (DR4 paper
choice) -> `lsp_dom`; on any published period -> `lsp_any`.
Ellipsoidal candidates (Eq. 9, needs an RV model) are removed.

Detection-bias checks (rough; the proper treatment is injection-recovery in
step 3): the tally is repeated for
  'all'      : everything with a usable [M/H]
  'bright'   : G < 11 (photometric noise << typical LSP amplitude)
  'many_obs' : phot_g_n_obs above the sample median
  'big_amp'  : dominant G semi-amplitude above the sample median
If the [M/H] trend survives in 'bright' and 'many_obs', it is unlikely to be
a pure detectability effect.

Metallicity sources (--mh): gspspec (calibrated GSP-Spec, decision 2026-12-14),
xgboost (APOGEE-trained XP [M/H], Andrae+2023; step 1b), gspphot (reference).
For LPVs the unflagged GSP-Spec [M/H] barely correlates with xgboost (r=0.08),
the strict-flag subset does (r=0.50), so use gspspec with --strict.

Usage:  python scripts/02_lsp_metallicity_tally.py [--mh gspspec|xgboost|gspphot] [--strict]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lspml.criteria import abs_mag, is_ellipsoidal, lsp_flags, wesenheit_grp  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402
from lspml.stats import logistic_irls, wilson  # noqa: E402

# Absolute G_RP. The 3 kpc sample has median M_RP = -2.7 (1%-99%: -4.4 .. +2.1),
# so the bins cover the AGB/RGB-tip range; M_RP > -1 (mostly not AGB) is left out.
MRP_BINS = [-5.0, -3.5, -3.0, -2.5, -2.0, -1.0]
MH_BINS = [-1.5, -0.5, -0.25, 0.0, 0.25, 0.75]      # [M/H]


def gspspec_good(flags: pd.Series) -> np.ndarray:
    """Strict GSP-Spec quality: first 13 flag characters all '0' (DR3 recipe)."""
    f = flags.fillna("").astype(str)
    return f.str.len().ge(13).to_numpy() & f.str[:13].eq("0" * 13).to_numpy()


def prepare(df: pd.DataFrame, mh_source: str, strict: bool) -> pd.DataFrame:
    P, A = g_periods_amplitudes(df)
    a_rv = rv_amplitude(df)
    dom_idx = np.nanargmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
    a_dom = A[np.arange(len(A)), dom_idx]
    out = pd.DataFrame({"source_id": df["source_id"].to_numpy()})
    out["lsp_dom"], out["lsp_any"] = lsp_flags(P, A)
    out["ell"] = is_ellipsoidal(a_dom, a_rv)
    out["p_dom"] = P[np.arange(len(P)), dom_idx]
    out["a_dom"] = a_dom
    out["n_per"] = np.isfinite(P).sum(axis=1)
    out["G"] = df["phot_g_mean_mag"].to_numpy()
    out["bp_rp"] = (df["phot_bp_mean_mag"] - df["phot_rp_mean_mag"]).to_numpy()
    out["M_RP"] = abs_mag(df["phot_rp_mean_mag"], df["parallax"])
    out["W_RP"] = wesenheit_grp(out["M_RP"], df["phot_bp_mean_mag"], df["phot_rp_mean_mag"])
    out["n_obs"] = df["phot_g_n_obs"].to_numpy()
    # height above the plane [kpc]: proxy for thin/thick disc (age, mass)
    out["absz"] = np.abs(np.sin(np.radians(df["b"].to_numpy())) / df["parallax"].to_numpy())
    if mh_source == "xgboost":
        x = pd.read_parquet(ROOT / "data" / "xgboost_mh.parquet")[["source_id", "mh_xgboost"]]
        df = df.merge(x, on="source_id", how="left")
    mh = df[f"mh_{mh_source}"].to_numpy(dtype=float)
    if strict and mh_source == "gspspec":
        mh = np.where(gspspec_good(df["flags_gspspec"]), mh, np.nan)
    out["mh"] = mh
    return out


def tally(d: pd.DataFrame, flag: str) -> pd.DataFrame:
    rows = []
    cuts = {
        "all": np.ones(len(d), bool),
        "bright": (d["G"] < 11).to_numpy(),
        "many_obs": (d["n_obs"] > np.nanmedian(d["n_obs"])).to_numpy(),
        "big_amp": (d["a_dom"] > np.nanmedian(d["a_dom"])).to_numpy(),
    }
    for cut, m in cuts.items():
        dd = d[m]
        lb = pd.cut(dd["M_RP"], MRP_BINS)
        mb = pd.cut(dd["mh"], MH_BINS)
        g = dd.groupby([lb, mb], observed=True)[flag].agg(["sum", "count"])
        for (l, z), r in g.iterrows():
            p, lo, hi = wilson(r["sum"], r["count"])
            rows.append(dict(cut=cut, flag=flag, M_RP_bin=str(l), mh_bin=str(z),
                             mh_mid=z.mid, n=int(r["count"]), n_lsp=int(r["sum"]),
                             frac=p, lo68=lo, hi68=hi))
    return pd.DataFrame(rows)


def rough_logit(d: pd.DataFrame, flag: str) -> pd.DataFrame:
    """Two models: with and without colour. At fixed luminosity BP-RP tracks
    Teff, which itself depends on [M/H], so the colour term can soak up part
    of a metallicity effect; both are reported."""
    m = np.isfinite(d[["mh", "M_RP", "bp_rp", "G", "n_obs", "absz"]]).all(axis=1).to_numpy().copy()
    m &= (d["M_RP"] < MRP_BINS[-1]).to_numpy() & (d["n_obs"] > 0).to_numpy()
    dd = d[m]
    base = [np.ones(len(dd)), dd["mh"], dd["M_RP"] + 3.0, dd["G"] - 10.0,
            np.log10(dd["n_obs"]) - 2.8]
    names = ["const", "mh", "M_RP+3", "G-10", "log_nobs-2.8"]
    out = []
    for model, cols, nm in [("no_colour", base, names),
                            ("with_colour", base + [dd["bp_rp"] - 3.0], names + ["bp_rp-3"]),
                            ("with_absz", base + [dd["absz"]], names + ["absz_kpc"])]:
        beta, se = logistic_irls(np.column_stack(cols), dd[flag].astype(float))
        out.append(pd.DataFrame(dict(flag=flag, model=model, term=nm, beta=beta, se=se,
                                     z=beta / se, n=len(dd))))
    return pd.concat(out)


def plot(t: pd.DataFrame, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cuts = ["all", "bright", "many_obs", "big_amp"]
    flags = [("lsp_dom", "LSP dominant"), ("lsp_any", "LSP any period")]
    fig, axes = plt.subplots(2, 4, figsize=(15, 7), sharey="row", sharex=True)
    for r, (flag, lab) in enumerate(flags):
        for c, cut in enumerate(cuts):
            ax = axes[r, c]
            tt = t[(t["cut"] == cut) & (t["flag"] == flag)]
            for lb, g in tt.groupby("M_RP_bin", sort=False):
                g = g[g["n"] >= 30]
                if len(g) < 2:
                    continue
                ax.errorbar(g["mh_mid"], g["frac"],
                            yerr=[g["frac"] - g["lo68"], g["hi68"] - g["frac"]],
                            marker="o", capsize=2, label=f"M_RP {lb}")
            if r == 0:
                ax.set_title(cut)
            if r == 1:
                ax.set_xlabel("[M/H]")
        axes[r, 0].set_ylabel(f"fraction: {lab}")
    axes[0, 0].legend(fontsize=7)
    fig.suptitle(path.stem + "  (bins with n>=30, 68% Wilson errors)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    print(f"wrote {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mh", default="gspspec", choices=["gspspec", "gspphot", "xgboost"])
    ap.add_argument("--strict", action="store_true",
                    help="keep GSP-Spec [M/H] only with clean quality flags")
    ap.add_argument("--infile", default=str(ROOT / "data" / "dr4_lpv_3kpc.parquet"))
    args = ap.parse_args()

    df = pd.read_parquet(args.infile)
    d = prepare(df, args.mh, args.strict)
    n0 = len(d)
    d = d[~d["ell"]]
    print(f"stars: {n0}, after ELL removal: {len(d)}, with [M/H]: {np.isfinite(d['mh']).sum()}")
    d = d[np.isfinite(d["mh"]) & np.isfinite(d["M_RP"])]
    print(f"analysed: {len(d)}, lsp_dom={d['lsp_dom'].mean():.3f}, lsp_any={d['lsp_any'].mean():.3f}")

    tag = args.mh + ("_strict" if args.strict else "")
    res = ROOT / "results"
    t = pd.concat([tally(d, "lsp_dom"), tally(d, "lsp_any")])
    t.to_csv(res / f"tally_lsp_vs_mh_{tag}.csv", index=False)
    # same regression inside each detection-bias cut (cuts defined on the analysed set)
    cuts = {"all": np.ones(len(d), bool),
            "bright": (d["G"] < 11).to_numpy(),
            "many_obs": (d["n_obs"] > np.nanmedian(d["n_obs"])).to_numpy(),
            "big_amp": (d["a_dom"] > np.nanmedian(d["a_dom"])).to_numpy()}
    lg = pd.concat([rough_logit(d[m], f).assign(cut=c)
                    for c, m in cuts.items() for f in ("lsp_dom", "lsp_any")])
    lg.to_csv(res / f"logit_lsp_rough_{tag}.csv", index=False)
    print(lg[lg["term"] == "mh"].to_string(index=False))
    plot(t, res / f"fig_lsp_vs_mh_{tag}.png")


if __name__ == "__main__":
    main()
