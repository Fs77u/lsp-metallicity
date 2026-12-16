"""第5段 P22: 簡易時間依存対流(conv="tdc")で l=1 振動対流モードの成長率を金属量ごとに解く。
python theory/scripts/run_stage5_tdc.py -> results/stage5_tdc.csv（全モード、frac_outer>0.2, omega_r<1.5）"""
import sys, itertools, warnings
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from lsptheory import envelope as en, oscill as osc
CACHE = ROOT / "results" / "stage5_tdc_cache"

def run(task):
    Z, M, logL, var = task
    f = CACHE / f"Z{Z}_M{M}_L{logL}_{var}.csv"
    if f.exists():
        return pd.read_csv(f).to_dict("records")
    kw = dict(base=dict(), Xmax4=dict(tdc_Xmax=1e4), t05=dict(tdc_tscale=0.5), t2=dict(tdc_tscale=2.0),
              frozen=dict(tdc_tscale=1e8))[var]
    rows = []
    try:
        env = en.build(en.EnvParams(M=M, L=10**logL, alpha=1.9, Z=Z))
        Pf, omf = osc.radial_periods(env, nmodes=1)
        ms = osc.find_ocm(env, conv="tdc", logT_in=4.5, min_eta=-1.0, **kw)
        base = dict(Z=Z, M=M, logL=logL, var=var, Teff=env.Teff, R=env.R, tdyn_d=env.tdyn_days,
                    P_F=float(Pf[0]), om_F=float(omf[0]))
        for k, m in enumerate([m for m in ms if m["frac_outer"] > 0.2 and m["omega_r"] < 1.5]):
            rows.append(dict(base, rank=k + 1, omega_r=m["omega_r"], eta=m["eta"], period_days=m["period_days"],
                             frac_outer=m["frac_outer"], conv_err=m["conv_err"]))
        if not rows: rows.append(dict(base, rank=0))
    except Exception as e:
        rows.append(dict(Z=Z, M=M, logL=logL, var=var, error=repr(e)[:200]))
    CACHE.mkdir(parents=True, exist_ok=True); pd.DataFrame(rows).to_csv(f, index=False)
    print(task, len(rows), flush=True)
    return rows

if __name__ == "__main__":
    vars_ = sys.argv[1].split(",") if len(sys.argv) > 1 else ["base"]
    tasks = list(itertools.product([0.002, 0.006, 0.014], [1.0, 1.5], [3.0, 3.2, 3.4, 3.6], vars_))
    with Pool(4) as pool:
        rows = [r for rs in pool.imap_unordered(run, tasks) for r in rs]
    out = ROOT / "results" / "stage5_tdc.csv"
    old = pd.read_csv(out) if out.exists() else pd.DataFrame()
    df = pd.concat([old[~old["var"].isin(vars_)] if len(old) else old, pd.DataFrame(rows)])
    df.to_csv(out, index=False); print("done", len(df))
