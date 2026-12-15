"""Stage 3 MW vs MC, step 7: test the leading candidate "evolutionary-stage mix".
OGLE-III LMC OSARGs carry an RGB/AGB label (ident.dat, from the PL sequences; SRV/Mira are all AGB).
Compare, for O-rich non-ELL stars below the tip, the LSP detection rate (own detector, PR #9) and
amplitudes of RGB- vs AGB-labelled stars at the same M_I.
If RGB-labelled stars have fewer/smaller LSPs, an RGB-heavier SMC sample would explain the deficit.
Input: /mnt/project-files/stage3_mc/detect_lmc.csv.gz (PR #9), OGLE ident.dat (downloaded to ~/ogle/lmc).
Writes results/stage3_mwmc/lmc_rgb_agb.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
IDENT = Path("/home/user/ogle") / "lmc" / "ident.dat"   # https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/ident.dat


def main():
    d = pd.read_csv("/mnt/project-files/stage3_mc/detect_lmc.csv.gz")
    idt = pd.read_fwf(IDENT, colspecs=[(0, 18), (43, 46)], header=None, names=["id", "evo"])
    d = d.merge(idt, on="id")
    o = d[(d.sp == "O") & ~d.ell_flag & (d.type == "OSARG")]
    rows = []
    for lo, hi in [(-4.6, -4.05), (-4.05, -3.7), (-3.7, -3.4), (-3.4, -3.1)]:
        s = o[(o.MI >= lo) & (o.MI < hi)]
        for e, g in s.groupby("evo"):
            k, n = g.det.sum(), len(g)
            rows.append(dict(MI_bin=f"{lo}..{hi}", evo=e, n=n, lsp_rate=k / n, se=np.sqrt(k / n * (1 - k / n) / n),
                             A_lsp_median=g.A_lsp[g.det].median(), A_main_median=g.A_main.median(),
                             A1_catalogue_median=g.A1.median()))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "stage3_mwmc" / "lmc_rgb_agb.csv", index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
