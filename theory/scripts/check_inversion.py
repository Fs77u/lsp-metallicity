"""G40: 水素電離帯付近の密度の逆転（外向きに密度が上がる量）を金属量・質量・光度で比べる。"""
import sys, itertools; sys.path.insert(0, '.')
import numpy as np, pandas as pd
from multiprocessing import Pool
from lsptheory import envelope as en
def one(t):
    Z, M, lL = t
    try:
        e = en.build(en.EnvParams(M=M, L=10**lL, alpha=1.9, Z=Z)); pr = e.prof
        r, rho, T = pr['r'], pr['rho'], np.exp(pr['lnT']); o = np.argsort(r); r, rho, T = r[o], rho[o], T[o]
        m = (T > 2500) & (T < 3e4); rh = rho[m]
        inv = max(rh[j:].max() / rh[j] - 1 for j in range(len(rh)))
        return dict(Z=Z, M=M, logL=lL, Teff=e.Teff, R=e.R, inversion=inv)
    except Exception as ex:
        return dict(Z=Z, M=M, logL=lL, error=repr(ex)[:100])
if __name__ == '__main__':
    tasks = list(itertools.product([0.002, 0.006, 0.014], [1.0, 1.5], [3.0, 3.2, 3.4, 3.6]))
    with Pool(4) as p: rows = p.map(one, tasks)
    d = pd.DataFrame(rows); d.to_csv('results/stage5_inversion.csv', index=False)
    print(d.pivot_table(index=['M', 'logL'], columns='Z', values='inversion').round(3))
