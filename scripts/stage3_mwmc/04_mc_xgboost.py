"""Stage 3 MW vs MC, step 4: read the Magellanic Cloud LPVs with the same [M/H] ruler
(XGBoost, Andrae+2023) as the Galactic sample.

  a) ruler check: median XGBoost [M/H] of O-rich LPVs per Cloud and M_RP band, compared with
     spectroscopic RGB values (LMC ~ -0.42, SMC ~ -0.97; as used in PR #9). If the ruler
     reads cool LPVs low by Delta, Galactic stars at "-0.5" are really ~ -0.5+Delta.
  b) within-Cloud slope: the same logistic model as the Galactic one inside each Cloud
     (lsp_dom ~ [M/H] + M_RP + log n_obs), O-rich only (chemical_type != C).
  c) the Galactic model's prediction for the SMC/LMC odds ratio using the XGBoost medians.
Membership, distances, extinction and LSP flags from scripts/stage2_metal/07_mc_compare.py.
Writes results/stage3_mwmc/mc_xgboost.csv
"""
import importlib.util, sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402
warnings.simplefilter("ignore")
spec = importlib.util.spec_from_file_location("mc", ROOT / "scripts" / "stage2_metal" / "07_mc_compare.py")
mc = importlib.util.module_from_spec(spec); spec.loader.exec_module(mc)
BANDS = {"AGB -4.5..-3.8": (-4.5, -3.8), "MC-matched -3.8..-2.9": (-3.8, -2.9), "AGB upper -6.5..-4.5": (-6.5, -4.5)}


def main():
    d = mc.load()
    d = d[~d["ell"]]
    print(d.columns.tolist()[:60])
    orich = d["chemical_type"].astype(str).str.upper().str.startswith("O") if "chemical_type" in d else True
    d["orich"] = orich
    rows = []
    for band, (lo, hi) in BANDS.items():
        for chem in ["O-rich", "all"]:
            s = d[(d.M_RP >= lo) & (d.M_RP < hi)]
            if chem == "O-rich":
                s = s[s.orich]
            for cl in ["LMC", "SMC"]:
                c = s[(s.cloud == cl) & np.isfinite(s.mh_xgboost)]
                r = dict(band=band, chem=chem, cloud=cl, n=len(c), n_all=int((s.cloud == cl).sum()),
                         mh_median=c.mh_xgboost.median(), mh_p16=c.mh_xgboost.quantile(.16),
                         mh_p84=c.mh_xgboost.quantile(.84), G_median=c.phot_g_mean_mag.median(),
                         frac_lsp=c.lsp_dom.mean())
                if len(c) > 80 and c.lsp_dom.sum() > 10:
                    X = np.column_stack([np.ones(len(c)), c.mh_xgboost, c.M_RP + 3, np.log10(c.phot_g_n_obs) - 2.8])
                    b, se = logistic_irls(X, c.lsp_dom.astype(float))
                    r.update(beta_within=b[1], se_within=se[1])
                rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "stage3_mwmc" / "mc_xgboost.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
