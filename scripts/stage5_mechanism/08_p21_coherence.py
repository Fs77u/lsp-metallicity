"""P21 step 2: LSP coherence R and half-to-half phase shift, LMC vs SMC (pre-registered in docs/stage5_mechanism_prereg.md)."""
import numpy as np, pandas as pd, pathlib
D = pathlib.Path.home() / 'ogle3'
sel = pd.read_csv(D / 'p21_sel.csv')

def design(t, P, t0):
    w = 2 * np.pi / P; return [np.sin(w * t), np.cos(w * t)]

def fitamp(t, y, Pl, Ps, tc):
    X = np.column_stack([np.ones_like(t), (t - tc) / 1000, ((t - tc) / 1000) ** 2] + design(t, Ps, 0) + design(t, Pl, 0))
    b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b
    return np.hypot(b[-2], b[-1]), np.arctan2(b[-1], b[-2]), r.std()

out = []
for r in sel.itertuples():
    try: lc = np.loadtxt(D / 'lc' / f'{r.id}.dat', usecols=(0, 1))
    except Exception: continue
    if lc.ndim < 2 or len(lc) < 100: continue
    t, y = lc[:, 0], lc[:, 1]; m = np.abs(y - np.median(y)) < 1.0; t, y = t[m], y[m]
    tc = np.median(t); grid = r.P1 * np.linspace(0.95, 1.05, 41)
    amps = [fitamp(t, y, P, r.P_s, tc)[0] for P in grid]; Pb = grid[int(np.argmax(amps))]
    A, ph, sd = fitamp(t, y, Pb, r.P_s, tc)
    h1, h2 = t < tc, t >= tc
    if h1.sum() < 40 or h2.sum() < 40: continue
    A1, p1, _ = fitamp(t[h1], y[h1], Pb, r.P_s, tc); A2, p2, _ = fitamp(t[h2], y[h2], Pb, r.P_s, tc)
    dphi = np.abs((p1 - p2 + np.pi) % (2 * np.pi) - np.pi) / (2 * np.pi)
    out.append(dict(id=r.id, gal=r.gal, M_I=r.M_I, P=Pb, A=A, R=A / ((A1 + A2) / 2), dphi=dphi,
                    snr=A / (sd / np.sqrt(len(t))), T=t.max() - t.min()))
o = pd.DataFrame(out); o.to_csv('results/stage5_mechanism/p21_coherence_stars.csv', index=False)
print(o.groupby('gal')[['R', 'dphi', 'snr', 'T', 'P', 'M_I']].median(), o.groupby('gal').size())
# reweight LMC to SMC in (M_I, logP, logSNR)
o['lp'], o['ls'] = np.log10(o.P), np.log10(o.snr)
bins = {k: np.quantile(o[o.gal == 'smc'][k], [0, .25, .5, .75, 1]) for k in ['M_I', 'lp', 'ls']}
for k, e in bins.items(): o['b' + k] = np.clip(np.searchsorted(e, o[k]) - 1, 0, 3)
key = o.bM_I * 16 + o.blp * 4 + o.bls
ns, nl = key[o.gal == 'smc'].value_counts(), key[o.gal == 'lmc'].value_counts()
o['w'] = np.where(o.gal == 'smc', 1.0, (key.map(ns) / key.map(nl)).fillna(0))
L, S = o[(o.gal == 'lmc') & (o.w > 0)], o[o.gal == 'smc']
S = S[key[S.index].isin(L.index.map(key))]
def wmed(x, w):
    i = np.argsort(x); c = np.cumsum(w[i]); return x[i][np.searchsorted(c, c[-1] / 2)]
rng = np.random.default_rng(1); res = []
for stat in ['R', 'dphi']:
    d0 = np.median(S[stat]) - wmed(L[stat].to_numpy(), L.w.to_numpy()); bs = []
    for _ in range(1000):
        s = S.sample(len(S), replace=True, random_state=rng.integers(1e9)); l = L.sample(len(L), replace=True, random_state=rng.integers(1e9))
        bs.append(np.median(s[stat]) - wmed(l[stat].to_numpy(), l.w.to_numpy()))
    res.append(dict(stat=stat, smc_med=np.median(S[stat]), lmc_wmed=wmed(L[stat].to_numpy(), L.w.to_numpy()), diff=d0, se=np.std(bs), z=d0 / np.std(bs), n_smc=len(S), n_lmc=len(L)))
res = pd.DataFrame(res); print(res); res.to_csv('results/stage5_mechanism/p21_coherence.csv', index=False)
