"""Stage 3 MW vs MC, step 9: mass test inside each Cloud with a pulsation mass proxy.

Cluster ages and asteroseismic masses were the planned route, but CDS/VizieR is down (2026-12-15)
and the Gaia archive carries neither. Instead: on one pulsation sequence, at fixed luminosity and
radius, the period scales as P ~ Q (R^3/M)^1/2, so at fixed M_I and colour a star with a longer period
than the ridge is lighter:  log M_puls = -2 * delta + const, delta = log P - ridge(M_I, V-I).
Radius enters through V-I: log Teff ~ -0.047 (V-I) for M giants (V-I 1.6..3.0 -> 3900..3350 K),
so at fixed L and M, d log P / d(V-I) = +0.14 (fixed version); the colour slope is also fitted freely.
Sequence: the most populated OSARG ridge below the tip (log P ~1.2-1.4), sigma-clipped +-0.07 dex.
Same Cloud = same metallicity, so this separates mass from metallicity.

Decision rule fixed before looking at LSP vs delta (2026-12-15):
  mass hypothesis ("lighter stars have more LSP and bigger swings") is supported if, in the LMC,
  the LSP detection coefficient on log M_puls is negative at > 3 sigma AND d log A_main / d log M_puls < 0,
  in both colour versions. It is rejected if the LSP coefficient is >= 0 (or |z| < 2) in both.
  The SMC is the replication (same sign required, > 2 sigma).
Inputs: /mnt/project-files/stage3_mc/detect_{lmc,smc}.csv.gz (PR #9 detector).
Writes results/stage3_mwmc/pulsation_mass.csv
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402

DM = {"lmc": 18.477, "smc": 18.977}
EVI = {"lmc": 0.10, "smc": 0.06}          # mean reddening E(V-I), consistent with A_I in PR #9
C_FIXED = 0.14


def ridge(s, c_fixed=None, win=0.07):
    lp, mi, vi = s.lp.to_numpy(), s.MI.to_numpy(), s.VI.to_numpy()
    # start: main peak in 1.1..1.5 at the band centre
    keep = (lp > 1.1) & (lp < 1.5)
    for _ in range(8):
        X = np.column_stack([np.ones(keep.sum()), mi[keep] + 3.6] + ([] if c_fixed is not None else [vi[keep] - 2.0]))
        y = lp[keep] - (c_fixed * (vi[keep] - 2.0) if c_fixed is not None else 0)
        b, *_ = np.linalg.lstsq(X, y, rcond=None)
        Xa = np.column_stack([np.ones(len(lp)), mi + 3.6] + ([] if c_fixed is not None else [vi - 2.0]))
        pred = Xa @ b + (c_fixed * (vi - 2.0) if c_fixed is not None else 0)
        keep = np.abs(lp - pred) < win
    return lp - pred, keep, b


def main():
    rows = []
    for g in ["lmc", "smc"]:
        d = pd.read_csv(f"/mnt/project-files/stage3_mc/detect_{g}.csv.gz")
        d = d[(d.sp == "O") & ~d.ell_flag & d.P_main.notna() & d.V.notna() & (d.MI > -4.05) & (d.MI < -3.1)].copy()
        d["lp"] = np.log10(d.P_main)
        d["VI"] = d.V - d.I - EVI[g]
        for ver, c in [("colour fixed 0.14", C_FIXED), ("colour fitted", None)]:
            delta, keep, b = ridge(d, c)
            s = d[keep].copy()
            s["logM"] = -2 * delta[keep]
            s["logM"] -= s.logM.median()
            X = np.column_stack([np.ones(len(s)), s.logM, s.MI + 3.6, s.VI - 2.0, np.log10(s.n) - 2.5])
            bb, se = logistic_irls(X, s.det.astype(float))
            r = dict(galaxy=g, version=ver, n=len(s), lsp_rate=s.det.mean(), logM_sd=s.logM.std(),
                     ridge=" ".join(f"{x:.3f}" for x in b), beta_logM=bb[1], se_logM=se[1])
            for col in ["A_main", "A_lsp"]:
                q = s[np.isfinite(s[col]) & (s[col] > 0) & (s.det if col == "A_lsp" else True)]
                Xq = np.column_stack([np.ones(len(q)), q.logM, q.MI + 3.6, q.VI - 2.0])
                y = np.log10(q[col].to_numpy())
                be, *_ = np.linalg.lstsq(Xq, y, rcond=None)
                res = y - Xq @ be
                sq = np.sqrt(np.diag(res.var() * np.linalg.inv(Xq.T @ Xq)))
                r[f"dlog{col}_dlogM"], r[f"se_{col}"] = be[1], sq[1]
            # quartiles for a picture
            qs = pd.qcut(s.logM, 4, labels=["lightest", "q2", "q3", "heaviest"])
            for k, gq in s.groupby(qs, observed=True):
                r[f"rate_{k}"] = gq.det.mean()
                r[f"Amain_{k}"] = gq.A_main.median()
            rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "stage3_mwmc" / "pulsation_mass.csv", index=False)
    with pd.option_context("display.width", 250):
        print(out.round(4).T.to_string())


if __name__ == "__main__" and "--label" not in sys.argv:
    main()


def within_label():
    """Control: OGLE separates RGB/AGB OSARGs by small period offsets, and RGB-labelled stars have more LSP
    (07_lmc_rgb_agb.py). Repeat the LMC fit inside each label so the proxy cannot just be the label."""
    idt = pd.read_fwf("/home/user/ogle/lmc/ident.dat", colspecs=[(0, 18), (43, 46)], header=None, names=["id", "evo"])
    d = pd.read_csv("/mnt/project-files/stage3_mc/detect_lmc.csv.gz").merge(idt, on="id")
    d = d[(d.sp == "O") & ~d.ell_flag & d.P_main.notna() & d.V.notna() & (d.MI > -4.05) & (d.MI < -3.1)].copy()
    d["lp"] = np.log10(d.P_main); d["VI"] = d.V - d.I - EVI["lmc"]
    rows = []
    for ver, c in [("colour fixed 0.14", C_FIXED), ("colour fitted", None)]:
        delta, keep, _ = ridge(d, c)
        s = d[keep].copy(); s["logM"] = -2 * delta[keep]
        for lab, t in s.groupby("evo"):
            X = np.column_stack([np.ones(len(t)), t.logM, t.MI + 3.6, t.VI - 2.0, np.log10(t.n) - 2.5])
            bb, se = logistic_irls(X, t.det.astype(float))
            q = t[t.A_main > 0]
            Xq = np.column_stack([np.ones(len(q)), q.logM, q.MI + 3.6, q.VI - 2.0])
            be, *_ = np.linalg.lstsq(Xq, np.log10(q.A_main), rcond=None)
            rows.append(dict(galaxy="lmc", version=ver, label=lab, n=len(t), beta_logM=bb[1], se_logM=se[1],
                             dlogA_main_dlogM=be[1], frac_of_label=len(t)))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "stage3_mwmc" / "pulsation_mass_within_label.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__" and "--label" in sys.argv:
    within_label()
