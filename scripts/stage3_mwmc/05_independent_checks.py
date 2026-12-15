"""Stage 3 MW vs MC, step 5: two checks that do not lean on the star's own spectrum.

  e) kinematic populations only: LSP odds of thick-disc+halo vs thin-disc stars (no [M/H] term),
     compared with what the [M/H] slope predicts from the populations' mean XGBoost [M/H].
     If the slope were a spectral artefact of LSP itself, the kinematic difference would be smaller.
  f) FLAME mass (XP flavour) as an extra term at fixed [M/H].
Writes results/stage3_mwmc/independent_checks.csv
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, design, load  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402
warnings.simplefilter("ignore")


def main():
    d0 = load("xgboost")
    rows = []
    for band, (lo, hi) in {"MC-matched -3.8..-2.9": (-3.8, -2.9), "main -3.8..-2": (-3.8, -2.0)}.items():
        s = d0[(d0.M_RP >= lo) & (d0.M_RP < hi) & (d0["pop"] != "nokin")]
        th = s["pop"].isin(["thick", "halo"]).astype(float)
        X = np.column_stack([np.ones(len(s)), th, s.M_RP + 3, s.G - 10, np.log10(s.n_obs) - 2.8])
        b, se = logistic_irls(X, s.lsp_dom.astype(float))
        X2, _ = design(s)
        b2, se2 = logistic_irls(X2, s.lsp_dom.astype(float))
        dmh = s.mh[th == 1].mean() - s.mh[th == 0].mean()
        rows.append(dict(check="e_thick_vs_thin_no_mh", band=band, n=len(s), observed=b[1], se=se[1],
                         predicted=b2[1] * dmh, note=f"beta_mh={b2[1]:.3f}, dmh={dmh:.3f}"))
        f = s[np.isfinite(s.mass_flame) & (s.mass_flame > 0)]
        X, nm = design(f, [np.log10(f.mass_flame)], ["log_mass"])
        b, se = logistic_irls(X, f.lsp_dom.astype(float))
        rows.append(dict(check="f_flame_mass", band=band, n=len(f), observed=b[1], se=se[1], predicted=np.nan,
                         note=f"log_mass coef={b[-1]:.3f}+-{se[-1]:.3f}"))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "stage3_mwmc" / "independent_checks.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
