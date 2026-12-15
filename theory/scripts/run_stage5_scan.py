"""第5段 P12/P14: 自前MLTのTeffで、金属量・内側境界(鉄の山の有無)を変えて l=1 振動対流モードを解く。
python theory/scripts/run_stage5_scan.py  -> results/stage5_scan.csv"""
import sys, itertools
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from lsptheory import envelope as en, oscill as osc
CACHE = ROOT / "results" / "stage5_cache"

def run(task):
    Z, M, logL, conv, lTin = task
    f = CACHE / f"Z{Z}_M{M}_L{logL}_{conv}_T{lTin}.csv"
    if f.exists():
        return pd.read_csv(f).to_dict("records")
    p = en.EnvParams(M=M, L=10**logL, alpha=1.9, Z=Z)
    rows = []
    try:
        env = en.build(p)
        modes = osc.find_ocm(env, conv=conv, logT_in=lTin)
        base = dict(Z=Z, M=M, logL=logL, conv=conv, logT_in=lTin, Teff=env.Teff, R=env.R, tdyn_d=env.tdyn_days)
        if not modes:
            rows.append(dict(base, rank=0))
        keep = [m for m in modes if m["frac_outer"] > 0.2][:8] + modes[:2]
        for k, m in enumerate(keep):
            rows.append(dict(base, rank=k + 1, omega_r=m["omega_r"], eta=m["eta"], period_days=m["period_days"],
                             frac_outer=m["frac_outer"], conv_err=m["conv_err"]))
    except Exception as e:
        rows.append(dict(Z=Z, M=M, logL=logL, conv=conv, logT_in=lTin, error=repr(e)[:200]))
    CACHE.mkdir(parents=True, exist_ok=True); pd.DataFrame(rows).to_csv(f, index=False)
    return rows

if __name__ == "__main__":
    tasks = list(itertools.product([0.002, 0.006, 0.014], [1.0, 1.5], [3.0, 3.2, 3.4, 3.6], ["saio", "dLc"], [4.5, 5.6]))
    with Pool(4) as pool:
        rows = [r for rs in pool.imap_unordered(run, tasks) for r in rs]
    pd.DataFrame(rows).to_csv(ROOT / "results" / "stage5_scan.csv", index=False)
    print("done", len(rows))
