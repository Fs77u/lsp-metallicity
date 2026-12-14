"""Stage 2 / ratio: reproduce the near-integer excess of P_LSP / P_puls in OGLE-III (LMC, SMC).

Backgrounds:
  * local:  density of |phi| in 0.2-0.5 (phi = r - round(r)), per unit |phi|
  * permutation: P_puls shuffled among LSP stars of similar W (0.25 mag bins), 200 draws
Outputs: results/stage2_ratio/ogle3_{lmc,smc}_ratios.csv, ogle3_excess_by_N.csv,
         ogle3_phi_profile.csv, fig_ogle3_phi.png
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml import ogle3  # noqa: E402

DATA = ROOT / "data" / "ogle3"
OUT = ROOT / "results" / "stage2_ratio"
DELTA = 0.03
PROFILE = [(0, .03), (.03, .06), (.06, .10), (.10, .14), (.14, .20), (.20, .30), (.30, .50)]


def background(phi):
    a = np.abs(phi)
    return ((a >= 0.2) & (a < 0.5)).sum() / 0.3 * DELTA   # expected count in |phi|<DELTA


def perm_null(T, nperm=200, seed=0):
    rng = np.random.default_rng(seed)
    wb = np.floor(T.W / 0.25)
    frac = []
    for _ in range(nperm):
        Pp = T.Pp.to_numpy().copy()
        for b in np.unique(wb):
            k = np.where(wb == b)[0]
            Pp[k] = rng.permutation(Pp[k])
        r = T.PL.to_numpy() / Pp
        ok = (r > 6.5) & (r < 9.5)
        frac.append((np.abs(r[ok] - np.round(r[ok])) < DELTA).mean())
    return np.array(frac)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ogle3.download(DATA)
    OUT.mkdir(parents=True, exist_ok=True)
    rows, prof = [], []
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=False)
    for ax, g in zip(axes, ["lmc", "smc"]):
        df = ogle3.load(DATA, g)
        T = ogle3.ratios(df)
        T.to_csv(OUT / f"ogle3_{g}_ratios.csv", index=False)
        print(f"{g}: LSP-flagged {df.lsp_flag.sum()}, stars with ratio {T.id.nunique()}, ratios {len(T)}, ridge {T.attrs['ridge']}")
        for n in range(2, 16):
            q = T.N == n
            obs = int((np.abs(T.phi[q]) < DELTA).sum())
            exp = background(T.phi[q])
            rows.append(dict(galaxy=g, N=n, n_ratios=int(q.sum()), obs=obs, exp=round(exp, 1),
                             ratio=round(obs / exp, 2) if exp > 0 else np.nan))
        for lab, lo, hi in [("N4-6", 4, 6), ("N7-9", 7, 9), ("N10-13", 10, 13), ("N4-13", 4, 13)]:
            q = T.N.between(lo, hi)
            a = np.abs(T.phi[q])
            obs = int((a < DELTA).sum()); exp = background(T.phi[q])
            rows.append(dict(galaxy=g, N=lab, n_ratios=int(q.sum()), obs=obs, exp=round(exp, 1),
                             ratio=round(obs / exp, 2), z=round((obs - exp) / np.sqrt(exp), 1)))
            dens_far = ((a >= .2) & (a < .5)).sum() / .3
            for p0, p1 in PROFILE:
                prof.append(dict(galaxy=g, Nrange=lab, phi_lo=p0, phi_hi=p1,
                                 rel_density=round(((a >= p0) & (a < p1)).sum() / (p1 - p0) / dens_far, 3),
                                 n=int(((a >= p0) & (a < p1)).sum())))
        pn = perm_null(T)
        q = T.r.between(6.5, 9.5)
        f_obs = (np.abs(T.phi[q]) < DELTA).mean()
        rows.append(dict(galaxy=g, N="perm N7-9", n_ratios=int(q.sum()), obs=round(f_obs, 4),
                         exp=round(pn.mean(), 4), ratio=round(f_obs / pn.mean(), 2),
                         z=round((f_obs - pn.mean()) / pn.std(), 1)))
        q = T.N.between(7, 9)
        ax.hist(T.phi[q], bins=np.arange(-0.5, 0.501, 0.02), histtype="step", color="C3", label="N=7-9")
        q = T.N.between(10, 13)
        ax.hist(T.phi[q], bins=np.arange(-0.5, 0.501, 0.02), histtype="step", color="C0", label="N=10-13")
        ax.set_title(f"OGLE-III {g.upper()}: P_LSP/P_puls - nearest integer")
        ax.set_xlabel("phi = r - round(r)")
        ax.legend()
    pd.DataFrame(rows).to_csv(OUT / "ogle3_excess_by_N.csv", index=False)
    pd.DataFrame(prof).to_csv(OUT / "ogle3_phi_profile.csv", index=False)
    fig.tight_layout()
    fig.savefig(OUT / "fig_ogle3_phi.png", dpi=110)
    print(pd.DataFrame(rows).to_string())
    print(pd.DataFrame(prof).query("Nrange=='N7-9'").to_string())


if __name__ == "__main__":
    main()
