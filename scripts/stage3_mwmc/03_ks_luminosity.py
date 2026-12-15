"""Stage 3 MW vs MC, step 3: redo the slope with an extinction-light luminosity,
M_Ks from 2MASS (A_K ~ 0.09 A_V versus A_RP ~ 0.6 A_V), via the IRSA AllWISE match
(data/dr4_lpv_3kpc_ir.parquet, scripts/stage2_massloss/01b_fetch_allwise_irsa.py).
Bands in M_Ks chosen to mirror the M_RP ones: the Galactic RGB tip is M_Ks ~ -6.5 to -6.7
for near-solar giants; M_RP -3.8..-2.9 maps to roughly M_Ks -7.0..-6.0 (median offsets
measured below and printed). Model: lsp_dom ~ [M/H] + M_Ks + G + log n_obs.
Writes results/stage3_mwmc/ks_luminosity.csv
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, load  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402
warnings.simplefilter("ignore")


def main():
    ir = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc_ir.parquet")[["source_id", "k_m_2mass", "wise_sep"]]
    d = load("xgboost").merge(ir, on="source_id", how="left")
    d["M_K"] = d["k_m_2mass"] + 5 * np.log10(d["plx"] / 100.0)
    d = d[np.isfinite(d.M_K)]
    off = (d.M_RP - d.M_K)
    print("median M_RP - M_Ks in -3.8<M_RP<-2:", off[(d.M_RP > -3.8) & (d.M_RP < -2)].median())
    rows = []
    for name, (lo, hi) in {"Ks -7.2..-6.2 (~MC-matched)": (-7.2, -6.2), "Ks -6.2..-5.2": (-6.2, -5.2),
                           "Ks -7.2..-5.2 (~main)": (-7.2, -5.2), "Ks < -7.2 (AGB)": (-12, -7.2)}.items():
        for sub in ["all", "thin", "|b|>=20"]:
            s = d[(d.M_K >= lo) & (d.M_K < hi)]
            s = s[s["pop"] == "thin"] if sub == "thin" else (s[np.abs(s.b) >= 20] if sub != "all" else s)
            if len(s) < 80:
                continue
            X = np.column_stack([np.ones(len(s)), s.mh, s.M_K + 6.5, s.G - 10, np.log10(s.n_obs) - 2.8])
            b, se = logistic_irls(X, s.lsp_dom.astype(float))
            rows.append(dict(band=name, subset=sub, n=len(s), frac=s.lsp_dom.mean(), mh_median=s.mh.median(),
                             beta_mh=b[1], se=se[1]))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "stage3_mwmc" / "ks_luminosity.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
