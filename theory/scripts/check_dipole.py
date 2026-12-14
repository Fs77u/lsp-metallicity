"""Photocentre shift of a dipole (l=1) brightness pattern vs the Gaia DR4 cap.

Surface brightness I = I0 (1 + eps * n.e), dipole axis e at inclination i to the
line of sight.  Disc-integrated flux varies by (2/3) eps cos i (uniform disc);
the photocentre moves by (1/4) eps sin i R*.  We draw random orientations and
dipole strengths, keep stars whose flux semi-amplitude exceeds a detection cut,
and count how many would move the photocentre by more than 0.16 R*
(Li & Wang 2026 cap: <2.5% of LSP giants with R>10).

  python theory/scripts/check_dipole.py -> results/dipole_check.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd


def main(n=400000, seed=0):
    rng = np.random.default_rng(seed)
    cosi = rng.uniform(0, 1, n)                     # isotropic axis
    sini = np.sqrt(1 - cosi**2)
    rows = []
    for eps_med in (0.1, 0.2, 0.3, 0.5):
        eps = eps_med * np.exp(0.6 * rng.standard_normal(n))
        flux_semi = (2 / 3) * eps * cosi            # fractional
        shift_semi = 0.25 * eps * sini              # R*
        for cut_mag in (0.02, 0.05):
            det = flux_semi * 1.086 > cut_mag
            rows.append(dict(eps_median=eps_med, det_cut_mag=cut_mag, frac_detected=det.mean(),
                             median_lsp_semiamp_mag=np.median(flux_semi[det] * 1.086),
                             frac_shift_gt_0p16=np.mean(2 * shift_semi[det] > 0.16),
                             frac_shift_semi_gt_0p16=np.mean(shift_semi[det] > 0.16)))
    df = pd.DataFrame(rows)
    df.to_csv(Path(__file__).resolve().parents[1] / "results" / "dipole_check.csv", index=False)
    print(df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
