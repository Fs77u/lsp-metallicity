"""P23: harmonic relative phase (Courtney-Barrer+2026b) of LSP light curves, SMC vs LMC (OGLE-III I band, flux)."""
import numpy as np, pandas as pd, pathlib
D = pathlib.Path.home() / 'ogle3'
st = pd.read_csv('results/stage5_mechanism/p21_coherence_stars.csv')   # P* and matching variables from P21
sel = pd.read_csv(D / 'p21_sel.csv')[['id', 'P_s']]
st = st.merge(sel, on='id')
out = []
for r in st.itertuples():
    lc = np.loadtxt(D / 'lc' / f'{r.id}.dat', usecols=(0, 1)); t, y = lc[:, 0], lc[:, 1]
    m = np.abs(y - np.median(y)) < 1.0; t, y = t[m], y[m]
    x = 10 ** (-0.4 * (y - np.median(y))); tc = np.median(t); w = 2 * np.pi / r.P; ws = 2 * np.pi / r.P_s
    X = np.column_stack([np.ones_like(t), (t - tc) / 1e3, ((t - tc) / 1e3) ** 2, np.cos(ws * t), np.sin(ws * t),
                         np.cos(w * t), np.sin(w * t), np.cos(2 * w * t), np.sin(2 * w * t)])
    b, *_ = np.linalg.lstsq(X, x, rcond=None); res = x - X @ b
    C = np.linalg.inv(X.T @ X) * res.var(ddof=X.shape[1])
    A1, ph1 = np.hypot(b[5], b[6]), np.arctan2(-b[6], b[5])
    A2, ph2 = np.hypot(b[7], b[8]), np.arctan2(-b[8], b[7])
    sA2 = np.sqrt((C[7, 7] + C[8, 8]) / 2)
    dphi = (ph2 - 2 * ph1 + np.pi) % (2 * np.pi) - np.pi
    out.append(dict(id=r.id, gal=r.gal, M_I=r.M_I, P=r.P, snr=r.snr, A1=A1, A2=A2, s2=A2 / sA2, dphi=dphi))
o = pd.DataFrame(out)
o['lp'], o['ls'] = np.log10(o.P), np.log10(o.snr)
S0 = o[o.gal == 'smc']
for k in ['M_I', 'lp', 'ls']:
    e = np.quantile(S0[k], [0, .25, .5, .75, 1]); o['b' + k] = np.clip(np.searchsorted(e, o[k]) - 1, 0, 3)
key = o.bM_I * 16 + o.blp * 4 + o.bls
ns, nl = key[o.gal == 'smc'].value_counts(), key[o.gal == 'lmc'].value_counts()
o['w'] = np.where(o.gal == 'smc', 1.0, (key.map(ns) / key.map(nl)).fillna(0))
o['harm'] = o.s2 >= 4; o['fmin'] = np.abs(o.dphi) > 2 * np.pi / 3; o['fmax'] = np.abs(o.dphi) < np.pi / 3
o.to_csv('results/stage5_mechanism/p23_harmonic_stars.csv', index=False)
def stats(df):
    h = df[df.harm]
    return dict(harm_frac=np.average(df.harm, weights=df.w), f_min=np.average(h.fmin, weights=h.w),
                f_max=np.average(h.fmax, weights=h.w), n_harm=len(h))
rng = np.random.default_rng(23); rows = []
for g in ['smc', 'lmc']:
    d = o[(o.gal == g) & (o.w > 0)]; s0 = stats(d)
    bs = pd.DataFrame([stats(d.sample(len(d), replace=True, random_state=rng.integers(1e9))) for _ in range(1000)])
    rows.append(dict(gal=g, n=len(d), **s0, **{k + '_se': bs[k].std() for k in ['harm_frac', 'f_min', 'f_max']}))
r = pd.DataFrame(rows); print(r.round(3).to_string())
for k in ['harm_frac', 'f_min', 'f_max']:
    d = r[k][0] - r[k][1]; se = np.hypot(r[k + '_se'][0], r[k + '_se'][1]); print(k, 'SMC-LMC', round(d, 3), '+/-', round(se, 3), 'z', round(d / se, 2))
r.to_csv('results/stage5_mechanism/p23_harmonic.csv', index=False)
