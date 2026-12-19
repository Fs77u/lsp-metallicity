"""Referee 4 (b): injection-recovery of the SMC vs LMC LSP harmonic ratio A2/A1 including stars without a harmonic.
Pre-registration: audit/referee4/PREREGISTRATION.md. OGLE-III I light curves in ~/ogle3/lc (stage-6 sample).
Writes audit/referee4/results/b_stars.csv, b_summary.csv"""
import numpy as np, pandas as pd, pathlib, sys
from concurrent.futures import ProcessPoolExecutor
D = pathlib.Path.home() / 'ogle3'; OUT = pathlib.Path('audit/referee4/results'); OUT.mkdir(parents=True, exist_ok=True)
K = 20; NB = 300


def catalog():
    cols = ['id', 'I', 'V', 'P1', 'A1', 'P2', 'A2', 'P3', 'A3']
    c = pd.concat([pd.read_csv(D / f'{g}_{f}.dat', sep=r'\s+', header=None, names=cols, na_values=['-99.99', '-99.999'])
                   for g in ['lmc', 'smc'] for f in ['OSARGs', 'SRVs']])
    Ps = np.where(c[['P2', 'P3']].to_numpy() > 8, c[['P2', 'P3']].to_numpy(), np.nan)
    c['P_s'] = np.nanmin(Ps, axis=1)
    return c[['id', 'P_s']]


def load(i):
    lc = np.loadtxt(D / 'lc' / f'{i}.dat', usecols=(0, 1)); t, y = lc[:, 0], lc[:, 1]
    m = np.abs(y - np.median(y)) < 1.0; t, y = t[m], y[m]
    return t, 10 ** (-0.4 * (y - np.median(y)))


def design(t, P, Ps):
    tc = np.median(t); w = 2 * np.pi / P; ws = 2 * np.pi / Ps
    return np.column_stack([np.ones_like(t), (t - tc) / 1e3, ((t - tc) / 1e3) ** 2, np.cos(ws * t), np.sin(ws * t),
                            np.cos(w * t), np.sin(w * t), np.cos(2 * w * t), np.sin(2 * w * t)])


def fit(X, x):
    b, *_ = np.linalg.lstsq(X, x, rcond=None); res = x - X @ b
    C = np.linalg.pinv(X.T @ X) * res.var(ddof=X.shape[1])
    A1, A2 = np.hypot(b[5], b[6]), np.hypot(b[7], b[8])
    s1 = np.sqrt((C[5, 5] + C[6, 6]) / 2); s2 = np.sqrt((C[7, 7] + C[8, 8]) / 2)
    ph1, ph2 = np.arctan2(-b[6], b[5]), np.arctan2(-b[8], b[7])
    return b, res, A1, A2, s1, s2, ph1, ph2


def ptp(A1, A2, dphi):
    th = np.linspace(0, 2 * np.pi, 361); f = 1 + A1 * np.cos(th) + A2 * np.cos(2 * th + dphi)
    f = np.clip(f, 1e-3, None); return 2.5 * np.log10(f.max() / f.min())


def star(args):
    r, Rtrue_draws, dphi_pool, seed = args
    rng = np.random.default_rng(seed)
    t, x = load(r['id']); X = design(t, r['P'], r['P_s'])
    b, res, A1, A2, s1, s2, ph1, ph2 = fit(X, x)
    dphi = (ph2 - 2 * ph1 + np.pi) % (2 * np.pi) - np.pi
    obs = dict(id=r['id'], A1=A1, A2=A2, sA1=s1, sA2=s2, dphi=dphi, ptp=ptp(A1, A2, dphi))
    xm = X[:, :5] @ b[:5]; w = 2 * np.pi / r['P']
    A1t = np.sqrt(max(A1 ** 2 - s1 ** 2, (0.5 * s1) ** 2))
    out = {}
    for sc, Rs in Rtrue_draws.items():
        for k in range(K):
            Rt = Rs[k]; dp = dphi_pool[rng.integers(len(dphi_pool))]
            sh = np.roll(res, rng.integers(len(res) // 4, 3 * len(res) // 4))
            xi = xm + A1t * (np.cos(w * t + ph1) + Rt * np.cos(2 * w * t + 2 * ph1 + dp)) + sh
            _, _, a1, a2, q1, q2, p1, p2 = fit(X, xi)
            dd = (p2 - 2 * p1 + np.pi) % (2 * np.pi) - np.pi
            out[(sc, k)] = (a1, a2, q1, q2, ptp(a1, a2, dd), Rt)
    return obs, out


def wmed(v, w):
    i = np.argsort(v); c = np.cumsum(w[i]); return v[i][np.searchsorted(c, c[-1] / 2)]


def pipeline(df, cut='cat'):
    """df: id, gal, M_I, P, A1, A2, sA1, sA2, Acat, wsamp. Returns D (median R diff), H (harm-frac diff), medians."""
    d = df[(df.Acat >= 0.04)] if cut == 'cat' else df[df.A1 >= 0.012]
    d = d.copy(); d['snr'] = d.A1 / d.sA1
    d['lM'], d['lp'], d['ls'] = d.M_I, np.log10(d.P), np.log10(d.snr)
    S = d[d.gal == 'smc']; key = np.zeros(len(d), int)
    for k in ['lM', 'lp', 'ls']:
        e = np.quantile(S[k], [0, .25, .5, .75, 1]); key = key * 4 + np.clip(np.searchsorted(e, d[k]) - 1, 0, 3)
    key = pd.Series(key, index=d.index)
    ns = d[d.gal == 'smc'].groupby(key[d.gal == 'smc']).wsamp.sum(); nl = d[d.gal == 'lmc'].groupby(key[d.gal == 'lmc']).wsamp.sum()
    d['w'] = np.where(d.gal == 'smc', 1.0, (key.map(ns) / key.map(nl)).fillna(0)) * d.wsamp
    d = d[d.w > 0]; R = (d.A2 / d.A1).to_numpy(); h = (d.A2 / d.sA2 >= 4).to_numpy()
    s, l = (d.gal == 'smc').to_numpy(), (d.gal == 'lmc').to_numpy()
    ms, ml = wmed(R[s], d.w.to_numpy()[s]), wmed(R[l], d.w.to_numpy()[l])
    hs, hl = np.average(h[s], weights=d.w[s]), np.average(h[l], weights=d.w[l])
    return dict(med_smc=ms, med_lmc=ml, D=ms - ml, h_smc=hs, h_lmc=hl, H=hs - hl, n_smc=int(s.sum()), n_lmc=int(l.sum()))


def main():
    o = pd.read_csv('results/stage6_harmonic/mc_stars_all.csv')[['id', 'gal', 'M_I', 'P', 'Acat']]
    o = o.merge(catalog(), on='id', how='left')
    hi = o.Acat >= 0.04
    o['wsamp'] = 1.0
    o.loc[(o.gal == 'lmc') & hi, 'wsamp'] = 3570 / ((o.gal == 'lmc') & hi).sum()
    o.loc[(o.gal == 'lmc') & ~hi, 'wsamp'] = 2686 / ((o.gal == 'lmc') & ~hi).sum()
    rng = np.random.default_rng(4)
    # pass 1: observed fits (needed to build the null R distributions and the dphi pool)
    with ProcessPoolExecutor(4) as ex:
        obs = list(ex.map(star, [(r, {}, np.array([np.pi]), i) for i, r in enumerate(o.to_dict('records'))], chunksize=50))
    ob = pd.DataFrame([a for a, _ in obs]); o = o.merge(ob, on='id')
    o['snr'] = o.A1 / o.sA1; o['Rd'] = np.sqrt(np.clip(o.A2 ** 2 - o.sA2 ** 2, 0, None)) / o.A1
    L = o[o.gal == 'lmc']
    dphi_pool = L[L.A2 / L.sA2 >= 4].dphi.to_numpy()
    pool_N2 = L[L.snr >= 20].Rd.to_numpy()
    L10 = L[L.snr >= 10]; cN3 = np.polyfit(np.log10(L10.A1), L10.Rd, 1); sN3 = np.std(L10.Rd - np.polyval(cN3, np.log10(L10.A1)))
    print('N2 pool', len(pool_N2), 'median', np.median(pool_N2), '| N3 fit', cN3, 'scatter', sN3, '| dphi pool', len(dphi_pool), flush=True)
    jobs = []
    for i, r in enumerate(o.to_dict('records')):
        A1t = np.sqrt(max(r['A1'] ** 2 - r['sA1'] ** 2, (0.5 * r['sA1']) ** 2))
        dr = {'N1': np.full(K, 0.30),
              'N2': np.where(rng.random(K) < 0.2, 0.0, rng.choice(pool_N2, K)),
              'N3': np.clip(np.polyval(cN3, np.log10(A1t)) + sN3 * rng.standard_normal(K), 0, None)}
        jobs.append((r, dr, dphi_pool, 1000 + i))
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(star, jobs, chunksize=20))
    o.to_csv(OUT / 'b_stars.csv', index=False)
    rows = []
    # observed + bootstrap
    for cut in ['cat', 'complete']:
        p0 = pipeline(o, cut)
        bs = []
        for _ in range(NB):
            idx = np.concatenate([rng.choice(np.where(o.gal == g)[0], (o.gal == g).sum()) for g in ['smc', 'lmc']])
            bs.append(pipeline(o.iloc[idx].reset_index(drop=True), cut))
        bs = pd.DataFrame(bs)
        rows.append(dict(scenario='observed', cut=cut, **p0, D_se=bs.D.std(), H_se=bs.H.std(), D_spread=np.nan, H_spread=np.nan))
    inj = {}
    for (a, out), r in zip(res, o.itertuples()):
        for (sc, k), v in out.items():
            inj.setdefault((sc, k), []).append((r.id, r.gal, r.M_I, r.P, r.wsamp, r.Acat, r.ptp) + v)
    for sc in ['N1', 'N2', 'N3']:
        for cut in ['cat', 'complete']:
            ps = []
            for k in range(K):
                df = pd.DataFrame(inj[(sc, k)], columns=['id', 'gal', 'M_I', 'P', 'wsamp', 'Acat_obs', 'ptp_obs',
                                                         'A1', 'A2', 'sA1', 'sA2', 'ptp_inj', 'Rtrue'])
                df['Acat'] = df.Acat_obs * df.ptp_inj / df.ptp_obs
                ps.append(pipeline(df, cut))
            ps = pd.DataFrame(ps); m = ps.mean()
            rows.append(dict(scenario=sc, cut=cut, **m.to_dict(), D_se=ps.D.std() / np.sqrt(K), H_se=ps.H.std() / np.sqrt(K),
                             D_spread=ps.D.std(), H_spread=ps.H.std()))
    S = pd.DataFrame(rows); S.to_csv(OUT / 'b_summary.csv', index=False)
    with pd.option_context('display.width', 250): print(S.round(4).to_string(index=False))


if __name__ == '__main__':
    main()
