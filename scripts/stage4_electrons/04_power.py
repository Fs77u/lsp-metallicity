"""P10 power check: if LSP truly followed E_saha (or [O/H]) with the observed slope,
how often would the AIC comparison against [Fe/H] reach the >=2 (or >=4) threshold?"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).parent))
import importlib
an = importlib.import_module("02_analysis")

OUT = ROOT / "results" / "stage4_electrons"


def main(nsim=300):
    p = pd.read_parquet(OUT / "p10_sample.parquet")
    rng = np.random.default_rng(3)
    base = an.fit(p, ["E_saha"])
    rows = []
    for truth, beta in [("E_saha", -0.38), ("E_saha", -1.0), ("O_H", -0.38), ("NACAAL_H", -0.38)]:
        cats = sorted(set(p.lbin))
        X, off = an.design(p, [truth], cats)
        b0, _ = an.logit_fit(X, p.lsp_dom.to_numpy(float))
        b0[-1] = beta
        mu = 1 / (1 + np.exp(-(X @ b0)))
        d_fe, d_o = [], []
        for _ in range(nsim):
            q = p.copy(); q["ysim"] = (rng.random(len(p)) < mu).astype(float)
            aic = {m: an.fit(q, [m], y="ysim")["AIC"] for m in ("FE_H", truth, "O_H")}
            d_fe.append(aic["FE_H"] - aic[truth]); d_o.append(aic["O_H"] - aic[truth])
        d_fe, d_o = np.array(d_fe), np.array(d_o)
        rows.append(dict(truth=truth, beta=beta, med_dAIC_Fe=np.median(d_fe), P_dAIC_Fe_ge2=(d_fe >= 2).mean(),
                         med_dAIC_O=np.median(d_o), P_dAIC_O_ge4=(d_o >= 4).mean()))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "power.csv", index=False)
    print(r.round(3).to_string())


if __name__ == "__main__":
    main()
