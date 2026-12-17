"""第6段 P24: 非局所TDC＋乱流圧＋δ∇_ad＋乱流粘性（摂動）で l=1 振動対流モードの成長率を金属量ごとに解く。
python theory/scripts/run_stage6_tdc.py [var1,var2,...] -> results/stage6_tdc.csv（外層モード全部、粘性率つき）
1タスク1ファイルで results/stage6_tdc_cache/ にキャッシュ（落ちても再開可）。"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, itertools, warnings
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from lsptheory import envelope as en, oscill as osc
CACHE = ROOT / "results" / "stage6_tdc_cache"
ZS = [0.002, 0.004, 0.008, 0.014, 0.02]
MS = [1.0, 1.5]
LS = [3.2, 3.4, 3.6]
BASE_OSC = dict(tdc_nonlocal=1.0, tdc_dnad=True)
VARS = {
    "base": (dict(), dict()),
    "a0": (dict(), dict(tdc_nonlocal=0.0)),
    "a05": (dict(), dict(tdc_nonlocal=0.5)),
    "a2": (dict(), dict(tdc_nonlocal=2.0)),
    "pt1": (dict(f_turb=1.0), dict(tdc_pt=True)),
    "al16": (dict(alpha=1.6), dict()),
    "al22": (dict(alpha=2.2), dict()),
    "kap15": (dict(kap_lowT=1.5), dict()),
    "t05": (dict(), dict(tdc_tscale=0.5)),
    "t2": (dict(), dict(tdc_tscale=2.0)),
    "fixT": (dict(), dict()),                                   # Teff fixed at the Z=0.014 value
    "p22": (dict(), dict(tdc_nonlocal=0.0, tdc_dnad=False)),    # reproduction of stage-5 P22
}


def run(task):
    Z, M, logL, var = task
    f = CACHE / f"Z{Z}_M{M}_L{logL}_{var}.csv"
    if f.exists():
        return pd.read_csv(f).to_dict("records")
    ekw, okw = VARS[var]
    kw = dict(BASE_OSC, **okw)
    rows = []
    try:
        p = en.EnvParams(M=M, L=10 ** logL, **dict(dict(alpha=1.9, Z=Z), **ekw))
        if var == "fixT":
            ref = en.build(en.EnvParams(M=M, L=10 ** logL, alpha=1.9, Z=0.014))
            env = en.model_at(p, ref.Teff)
        else:
            env = en.build(p)
        Pf, omf = osc.radial_periods(env, nmodes=1)
        ms = osc.find_ocm(env, conv="tdc", logT_in=4.5, min_eta=-1.0, **kw)
        base = dict(Z=Z, M=M, logL=logL, var=var, Teff=env.Teff, R=env.R, tdyn_d=env.tdyn_days,
                    P_F=float(Pf[0]), om_F=float(omf[0]), phi_max=float(np.max(env.prof["phi"])))
        k = 0
        for m in ms:
            if m["frac_outer"] > 0.2 and m["omega_r"] < 1.5:
                k += 1
                rows.append(dict(base, rank=k, omega_r=m["omega_r"], eta=m["eta"], visc=m["visc"],
                                 om_tauc=m["om_tauc"], period_days=m["period_days"],
                                 frac_outer=m["frac_outer"], conv_err=m["conv_err"]))
        if not rows:
            rows.append(dict(base, rank=0))
    except Exception as e:
        rows.append(dict(Z=Z, M=M, logL=logL, var=var, error=repr(e)[:200]))
    CACHE.mkdir(parents=True, exist_ok=True); pd.DataFrame(rows).to_csv(f, index=False)
    print(task, len(rows), flush=True)
    return rows


if __name__ == "__main__":
    vars_ = sys.argv[1].split(",") if len(sys.argv) > 1 else list(VARS)
    tasks = list(itertools.product(ZS, MS, LS, vars_))
    # long tasks first-ish: interleave variants so partial results are balanced
    tasks.sort(key=lambda t: (vars_.index(t[3]), t[0], t[1], t[2]))
    with Pool(4) as pool:
        rows = [r for rs in pool.imap_unordered(run, tasks) for r in rs]
    out = ROOT / "results" / "stage6_tdc.csv"
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False); print("done", len(df))
