"""P25 part A: is the SMC>LMC excess of the LSP second-harmonic ratio R=A2/A1 an artefact?
OGLE-III I-band flux light curves of the P21/P23 sample (scripts/stage5_mechanism/07_p21_select_fetch.py, ~/ogle3).
Checks (docs/preregistration_p25_harmonic.md): A1 noise/sampling injection, A2 full pulsation model,
A3 seasonal aliases, A4 amplitude-matched weights, A5 drop R>0.8, A6 within-galaxy R vs log A1.
Writes results/stage6_harmonic/mc_stars.csv, mc_robust.csv
"""
import numpy as np, pandas as pd, pathlib
D = pathlib.Path.home() / 'ogle3'
OUT = pathlib.Path('results/stage6_harmonic'); OUT.mkdir(parents=True, exist_ok=True)
sel = pd.read_csv(D / 'p21_sel.csv')
rng = np.random.default_rng(25)


def load(i):
    lc = np.loadtxt(D / 'lc' / f'{i}.dat', usecols=(0, 1)); t, y = lc[:, 0], lc[:, 1]
    m = np.abs(y - np.median(y)) < 1.0; t, y = t[m], y[m]
    return t, 10 ** (-0.4 * (y - np.median(y)))


def design(t, P, others, nh_other):
    tc = np.median(t); cols = [np.ones_like(t), (t - tc) / 1e3, ((t - tc) / 1e3) ** 2]
    for Po in others:
        for k in range(1, nh_other + 1):
            cols += [np.cos(2 * np.pi * k * t / Po), np.sin(2 * np.pi * k * t / Po)]
    nb = len(cols); w = 2 * np.pi / P
    cols += [np.cos(w * t), np.sin(w * t), np.cos(2 * w * t), np.sin(2 * w * t)]
    return np.column_stack(cols), nb


def fit(t, x, P, others, nh_other=1):
    X, nb = design(t, P, others, nh_other)
    b, *_ = np.linalg.lstsq(X, x, rcond=None); res = x - X @ b
    C = np.linalg.inv(X.T @ X) * res.var(ddof=X.shape[1])
    A1 = np.hypot(b[nb], b[nb + 1]); A2 = np.hypot(b[nb + 2], b[nb + 3])
    s1 = np.sqrt((C[nb, nb] + C[nb + 1, nb + 1]) / 2); s2 = np.sqrt((C[nb + 2, nb + 2] + C[nb + 3, nb + 3]) / 2)
    ph1 = np.arctan2(-b[nb + 1], b[nb])
    return dict(A1=A1, A2=A2, sA1=s1, sA2=s2, ph1=ph1), X, b, nb, res


rows = []
for r in sel.itertuples():
    p = D / 'lc' / f'{r.id}.dat'
    if not p.exists(): continue
    t, x = load(r.id)
    if len(t) < 50: continue
    base, X, b, nb, res = fit(t, x, r.P1, [r.P_s])
    d = dict(id=r.id, gal=r.gal, M_I=r.M_I, P=r.P1, n=len(t), **base)
    # A2: both catalogue secondary periods, 2 harmonics each
    oth = [q for q in [r.P2, r.P3] if np.isfinite(q) and q > 8 and abs(q / r.P1 - 1) > 0.05]
    f2, *_ = fit(t, x, r.P1, oth if oth else [r.P_s], nh_other=2)
    d.update(A1_full=f2['A1'], A2_full=f2['A2'], sA2_full=f2['sA2'])
    # A1: injection with true R=0.30 (harmonic phase pi relative to fundamental) on real times + rolled residuals
    xm = X[:, :nb] @ b[:nb]; w = 2 * np.pi / r.P1
    inj = []
    for k in range(3):
        sh = np.roll(res, rng.integers(len(res) // 4, 3 * len(res) // 4))
        xi = xm + base['A1'] * (np.cos(w * t + base['ph1']) + 0.30 * np.cos(2 * w * t + 2 * base['ph1'] + np.pi)) + sh
        fi, *_ = fit(t, xi, r.P1, [r.P_s]); inj.append((fi['A2'], fi['A1'], fi['sA2']))
    inj = np.array(inj)
    d.update(R_inj=np.median(inj[:, 0] / inj[:, 1]),
             Rd_inj=np.median(np.sqrt(np.clip(inj[:, 0] ** 2 - inj[:, 2] ** 2, 0, None)) / inj[:, 1]))
    rows.append(d)
o = pd.DataFrame(rows)
o['R'] = o.A2 / o.A1
o['Rd'] = np.sqrt(np.clip(o.A2 ** 2 - o.sA2 ** 2, 0, None)) / o.A1
o['Rd_full'] = np.sqrt(np.clip(o.A2_full ** 2 - o.sA2_full ** 2, 0, None)) / o.A1_full
o['snr'] = o.A1 / o.sA1
o.to_csv(OUT / 'mc_stars.csv', index=False)


def weights(df, keys):
    S = df[df.gal == 'smc']; key = np.zeros(len(df), int)
    for k in keys:
        e = np.quantile(S[k], [0, .25, .5, .75, 1]); key = key * 4 + np.clip(np.searchsorted(e, df[k]) - 1, 0, 3)
    key = pd.Series(key, index=df.index)
    ns, nl = key[df.gal == 'smc'].value_counts(), key[df.gal == 'lmc'].value_counts()
    return np.where(df.gal == 'smc', 1.0, (key.map(ns) / key.map(nl)).fillna(0))


def wmed(v, w):
    i = np.argsort(v); c = np.cumsum(w[i]); return v[i][np.searchsorted(c, c[-1] / 2)]


def delta(df, col, keys, nb=300):
    df = df.copy(); df['lsnr'], df['lp'], df['lA1'] = np.log10(df.snr), np.log10(df.P), np.log10(df.A1)
    df['w'] = weights(df, keys); df = df[df.w > 0]
    def one(d):
        s, l = d[d.gal == 'smc'], d[d.gal == 'lmc']
        return wmed(s[col].to_numpy(), s.w.to_numpy()) - wmed(l[col].to_numpy(), l.w.to_numpy())
    d0 = one(df)
    parts = [df[df.gal == g] for g in ['smc', 'lmc']]
    bs = [one(pd.concat([q.sample(len(q), replace=True, random_state=int(rng.integers(1e9))) for q in parts]))
          for _ in range(nb)]
    s, l = df[df.gal == 'smc'], df[df.gal == 'lmc']
    return dict(n_smc=len(s), n_lmc=len(l), med_smc=wmed(s[col].to_numpy(), s.w.to_numpy()),
                med_lmc=wmed(l[col].to_numpy(), l.w.to_numpy()), delta=d0, se=np.std(bs))


base_keys = ['M_I', 'lp', 'lsnr']
res = []
for col in ['R', 'Rd']:
    res.append(dict(check='A0 reproduce', metric=col, **delta(o, col, base_keys)))
res.append(dict(check='A1 injection (true R=0.30)', metric='R_inj', **delta(o, 'R_inj', base_keys)))
res.append(dict(check='A1 injection (true R=0.30)', metric='Rd_inj', **delta(o, 'Rd_inj', base_keys)))
res.append(dict(check='A2 full pulsation model', metric='Rd_full', **delta(o, 'Rd_full', base_keys)))
seas = ~(o.P.between(330, 400) | o.P.between(660, 800))
res.append(dict(check='A3 drop seasonal P', metric='Rd', **delta(o[seas], 'Rd', base_keys)))
res.append(dict(check='A4 match A1 & S/N', metric='Rd', **delta(o, 'Rd', ['M_I', 'lA1', 'lsnr'])))
res.append(dict(check='A5 drop R>0.8', metric='Rd', **delta(o[o.R <= 0.8], 'Rd', base_keys)))
R = pd.DataFrame(res); R['z'] = R.delta / R.se
for g in ['smc', 'lmc']:   # A6 diagnostic
    d = o[o.gal == g]; c = np.polyfit(np.log10(d.A1), d.Rd, 1)
    print(g, 'A6 dRd/dlogA1 =', round(c[0], 3), ' median A1', round(d.A1.median(), 4), ' median snr', round(d.snr.median(), 1))
print(R.round(4).to_string())
R.to_csv(OUT / 'mc_robust.csv', index=False)
