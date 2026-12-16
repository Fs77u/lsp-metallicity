"""P7 (PR #10) step 1: select LMC O-rich stars that sit on BOTH the LSP sequence D
and the first-overtone sequence, from the OGLE-III catalogue.  The slope of the
period ratio against luminosity is NOT computed here (step 2, after commit).

Fixed before looking at the slope (docs/preregistration_p7_selection.md):
  * OGLE-III LMC LPVs, types OSARG+SRV (Miras out), spectral type O, no ECL/ELL remark.
  * Luminosity proxy: Wesenheit W_I = I - 1.55 (V-I); log L proxy = -0.4 W_I.
  * D ridge: sigma-clipped fit of log P vs W_I to catalogue LSP periods (lspml.ogle3).
  * 1O sequence: catalogue periods whose offset below the D ridge is 0.85-1.075 dex
    (the peak at P_D/P ~ 9, the ratio the theory compared to); its own ridge
    log P = a W + b is then fitted with 2.5-sigma clipping.  A star is kept if it has
    one period within 2.5 sigma of the D ridge and another within 2.5 sigma of the
    1O ridge (the largest-amplitude one if several).  Variant: the next peak
    (offset 1.075-1.40, P_D/P ~ 16) as an alternative 1O identification.
-> results/stage4_p7/selected_main.csv, selected_alt.csv, ridges.csv
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts/stage3_mc"))
import common as C  # noqa: E402
from lspml.ogle3 import sequence_d_ridge  # noqa: E402

OUT = ROOT / "results/stage4_p7"


def ridge(W, lp, n_iter=6, clip=2.5):
    x, y = W, lp
    for _ in range(n_iter):
        c = np.polyfit(x, y, 1)
        r = y - np.polyval(c, x)
        s = 1.4826 * np.median(np.abs(r))
        k = np.abs(r) < clip * s
        x, y = x[k], y[k]
    return c, s


def select(df, cD, sD, win, tag):
    O = df[(df.sp == "O") & ~df.ell_flag & (df.type != "Mira") & np.isfinite(df.W)].reset_index(drop=True)
    P = O[["P1", "P2", "P3"]].to_numpy(float)
    A = O[["A1", "A2", "A3"]].to_numpy(float)
    W = O.W.to_numpy(float)
    lp = np.log10(P)
    off = np.polyval(cD, W)[:, None] - lp
    m1 = (off > win[0]) & (off < win[1])
    c1, s1 = ridge(np.repeat(W[:, None], 3, 1)[m1], lp[m1])
    onD = np.abs(lp - np.polyval(cD, W)[:, None]) < 2.5 * sD
    on1 = np.abs(lp - np.polyval(c1, W)[:, None]) < 2.5 * s1
    iD = np.argmax(np.where(onD, A, -1), 1)
    i1 = np.argmax(np.where(on1 & ~onD, A, -1), 1)
    ok = onD.any(1) & (on1 & ~onD).any(1)
    r = np.arange(len(O))
    sel = O.loc[ok, ["id", "type", "I", "V", "W", "MI", "evo"]].copy()
    sel["P_D"] = P[r, iD][ok]; sel["A_D"] = A[r, iD][ok]
    sel["P_1O"] = P[r, i1][ok]; sel["A_1O"] = A[r, i1][ok]
    sel["ident"] = tag
    return sel, dict(ident=tag, a_1O=c1[0], b_1O=c1[1], sig_1O=s1, a_D=cD[0], b_D=cD[1], sig_D=sD, n=int(ok.sum()))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df = C.catalogue("lmc")
    cD, sD = sequence_d_ridge(df[df.lsp_flag])
    rows = []
    for win, tag, fn in [((0.85, 1.075), "main ~9", "selected_main.csv"), ((1.075, 1.40), "alt ~16", "selected_alt.csv")]:
        sel, info = select(df, cD, sD, win, tag)
        sel.to_csv(OUT / fn, index=False)
        rows.append(info)
    pd.DataFrame(rows).to_csv(OUT / "ridges.csv", index=False)
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
