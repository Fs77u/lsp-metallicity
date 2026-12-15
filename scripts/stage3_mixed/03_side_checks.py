"""Stage 3 / mixed model, step 3: two side checks that need no new data.

(a) Dust-free strong LSP stars (PR #7, A_LSP > 0.1, ir_excess < -0.042): is the
    RV / light amplitude ratio the same as for dusty LSP stars of the same
    amplitude?  If the LSP light change were mostly dust obscuration, stars
    without dust would need a larger velocity per magnitude.
    Input: /mnt/project-files/anomaly-data/lsp_all.csv.gz (RV period = LSP period only).
(b) Magellanic Clouds (PR #9): median log(A_lsp / A_puls) of detected LSPs,
    O-rich and C-rich, below and above the RGB tip, LMC vs SMC.
    Input: /mnt/project-files/stage3_mc/detect_{lmc,smc}.csv.gz
Output: results/stage3_mixed/noexcess_kv.csv, mc_ratio.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "stage3_mixed"
SH = Path("/mnt/project-files")


def boot_med(x, n=500, rng=np.random.default_rng(0)):
    x = np.asarray(x)
    return float(np.std([np.median(rng.choice(x, x.size)) for _ in range(n)]))


def noexcess():
    d = pd.read_csv(SH / "anomaly-data" / "lsp_all.csv.gz")
    d = d[(d.ampG_long > 0.1) & np.isfinite(d.ir_excess) & (d.rv_period_match == "long") & (d.rvamp > 0)].copy()
    d["nx"] = d.ir_excess < -0.042
    d["r"] = np.log10(d.rvamp / d.ampG_long)
    d["b"] = pd.cut(d.ampG_long, [0.1, 0.12, 0.15, 0.2, 0.3])
    rows = []
    for b, g in d.groupby("b", observed=True):
        a, c = g[g.nx].r, g[~g.nx].r
        if len(a) >= 5:
            rows.append(dict(amp_bin=str(b), n_nx=len(a), n_ctrl=len(c), med_nx=a.median(), med_ctrl=c.median(),
                             diff=a.median() - c.median(), se=np.hypot(boot_med(a), boot_med(c))))
    r = pd.DataFrame(rows)
    w = 1 / r.se**2
    r.loc[len(r)] = dict(amp_bin="weighted", n_nx=r.n_nx.sum(), n_ctrl=r.n_ctrl.sum(), med_nx=np.nan,
                         med_ctrl=np.nan, diff=(r["diff"] * w).sum() / w.sum(), se=1 / np.sqrt(w.sum()))
    r.to_csv(OUT / "noexcess_kv.csv", index=False)
    print(r.round(3))


def mc():
    rows = []
    D = {g: pd.read_csv(SH / "stage3_mc" / f"detect_{g}.csv.gz") for g in ("lmc", "smc")}
    for band, (lo, hi) in {"tip_to_-1mag(M_I -4.05..-3.1)": (-4.05, -3.1), "AGB(M_I<-4.05)": (-7, -4.05)}.items():
        for sp in ("O", "C"):
            o = dict(band=band, sp=sp)
            for g, d in D.items():
                m = (d.MI > lo) & (d.MI < hi) & (d.sp == sp) & (d.type != "Mira") & ~d.ell_flag
                e = d[m & d.det & (d.A_main > 0)]
                r = np.log10(e.A_lsp / e.A_main)
                o.update({f"n_{g}": len(e), f"med_puls_{g}": d[m].A_main.median(), f"med_lsp_{g}": e.A_lsp.median(),
                          f"ratio_{g}": r.median(), f"ratio_se_{g}": boot_med(r)})
            o["ratio_smc_minus_lmc"] = o["ratio_smc"] - o["ratio_lmc"]
            o["se"] = np.hypot(o["ratio_se_smc"], o["ratio_se_lmc"])
            rows.append(o)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "mc_ratio.csv", index=False)
    print(r.round(4).to_string())


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    noexcess()
    mc()
