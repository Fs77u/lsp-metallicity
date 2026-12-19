"""Referee 4 (a): can SMC line-of-sight depth (+ distance/detection) turn the LMC into the observed just-below-tip OR 0.71?
Pre-registration: audit/referee4/PREREGISTRATION.md. Data: data/mc_lpv.parquet (audit/mc/m00_fetch_mc_parallel.py).
Writes audit/referee4/results/a_summary.csv, a_realisations.csv"""
import importlib.util, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location('mc', ROOT / 'scripts/stage2_metal/07_mc_compare.py')
mc = importlib.util.module_from_spec(spec); spec.loader.exec_module(mc)
from lspml.criteria import lsp_flags
from lspml.dr4_columns import g_periods_amplitudes
from lspml.stats import logistic_irls
OUT = ROOT / 'audit/referee4/results'; OUT.mkdir(parents=True, exist_ok=True)
LO, HI = -3.8, -2.5; NREAL = 200; SIGMAS = [0.0, 0.2, 0.3, 0.4, 0.5]; DDM = 0.50


def fit(d, flag_grp):
    X = np.column_stack([np.ones(len(d)), flag_grp, d['M_RP'] + 3, np.log10(d['n_obs']) - 2.8, d['is_c']])
    b, se = logistic_irls(X, d['lsp_dom'].astype(float)); return b[1], se[1]


def degrade(d, P, A, delta, floor_fn, glim):
    """D2: each published amplitude scaled by 10^(-0.2 delta) is compared with the floor at the original G."""
    fl = floor_fn(d['G'].to_numpy())[:, None]
    keep = np.isfinite(A) & (A * 10 ** (-0.2 * delta[:, None]) >= fl)
    P2, A2 = np.where(keep, P, np.nan), np.where(keep, A, np.nan)
    alive = keep.any(axis=1) & (d['G'].to_numpy() + delta <= glim)
    dom, _ = lsp_flags(P2, A2)
    return alive, dom


def main():
    df = mc.load(); df = df[df['n_obs'] > 0].reset_index(drop=True)
    P, A = g_periods_amplitudes(df)
    print(df['cloud'].value_counts().to_dict(), flush=True)
    L = df['cloud'].to_numpy() == 'LMC'; S = ~L
    # reproduce the published OR
    band = (df['M_RP'] >= LO) & (df['M_RP'] < HI)
    b0, s0 = fit(df[band], df.loc[band, 'smc'].to_numpy())
    print('published-band OR', np.exp(b0), 'ln', b0, '+-', s0, 'n_smc', int((band & S).sum()), 'n_lmc', int((band & L).sum()), flush=True)
    # detection floor from LMC published amplitudes
    gL = df.loc[L, 'G'].to_numpy(); aL = A[L]
    edges = np.arange(np.floor(gL.min() * 4) / 4, gL.max() + 0.25, 0.25); cen, flo = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (gL >= a) & (gL < b); v = aL[m][np.isfinite(aL[m])]
        if len(v) >= 30: cen.append((a + b) / 2); flo.append(np.percentile(v, 5))
    cen, flo = np.array(cen), np.array(flo)
    floor_fn = lambda g: np.interp(g, cen, flo)
    glim = np.percentile(df.loc[S, 'G'], 99.5)
    pd.DataFrame(dict(G=cen, floor=flo)).to_csv(OUT / 'a_floor.csv', index=False)
    print('SMC G 99.5%', glim, '| floor at G=17,18:', floor_fn(np.array([17., 18.])), flush=True)
    rng = np.random.default_rng(44); dl = df[L].reset_index(drop=True); PL, AL = P[L], A[L]
    rows = []
    for var in ['D1', 'D2']:
        for sg in SIGMAS:
            for it in range(NREAL):
                half = rng.random(len(dl)) < 0.5
                a = dl[half].copy(); bb = dl[~half].copy()
                sm = rng.normal(0, sg, len(a)) if sg > 0 else np.zeros(len(a))
                a['M_RP'] = a['M_RP'].to_numpy() + sm
                if var == 'D2':
                    alive, dom = degrade(a, PL[half], AL[half], DDM + sm, floor_fn, glim)
                    a['lsp_dom'] = dom; a = a[alive]
                a = a[(a['M_RP'] >= LO) & (a['M_RP'] < HI)]; bb = bb[(bb['M_RP'] >= LO) & (bb['M_RP'] < HI)]
                d = pd.concat([a, bb]); g = np.r_[np.ones(len(a)), np.zeros(len(bb))]
                lb, ls = fit(d, g)
                rows.append(dict(variant=var, sigma=sg, it=it, ln_or=lb, se=ls, n_pseudo=len(a), frac_pseudo=a['lsp_dom'].mean(),
                                 frac_ref=bb['lsp_dom'].mean()))
            r = pd.DataFrame([x for x in rows if x['variant'] == var and x['sigma'] == sg])
            print(var, sg, 'OR_sim', round(np.exp(r.ln_or.mean()), 3), 'spread', round(r.ln_or.std(), 3), 'n', int(r.n_pseudo.mean()), flush=True)
    R = pd.DataFrame(rows); R.to_csv(OUT / 'a_realisations.csv', index=False)
    S_ = R.groupby(['variant', 'sigma']).agg(ln_or=('ln_or', 'mean'), spread=('ln_or', 'std'), se_fit=('se', 'mean'),
                                             n_pseudo=('n_pseudo', 'mean'), frac_pseudo=('frac_pseudo', 'mean'),
                                             frac_ref=('frac_ref', 'mean')).reset_index()
    S_['OR'] = np.exp(S_.ln_or)
    # descriptive: corrected OR (real SMC vs whole LMC degraded with D2, sigma = 0.3), averaged over realisations
    cor = []
    for it in range(NREAL):
        a = dl.copy(); sm = rng.normal(0, 0.3, len(a)); a['M_RP'] = a['M_RP'].to_numpy() + sm
        alive, dom = degrade(a, PL, AL, DDM + sm, floor_fn, glim); a['lsp_dom'] = dom; a = a[alive]
        a = a[(a['M_RP'] >= LO) & (a['M_RP'] < HI)]; s = df[S & band.to_numpy()]
        d = pd.concat([s, a]); lb, ls = fit(d, np.r_[np.ones(len(s)), np.zeros(len(a))]); cor.append((lb, ls))
    cor = np.array(cor)
    S_ = pd.concat([S_, pd.DataFrame([dict(variant='corrected: SMC vs D2-degraded LMC', sigma=0.3, ln_or=cor[:, 0].mean(),
                                           spread=cor[:, 0].std(), se_fit=cor[:, 1].mean(), OR=np.exp(cor[:, 0].mean()))]),
                    pd.DataFrame([dict(variant='observed SMC vs LMC', sigma=np.nan, ln_or=b0, se_fit=s0, OR=np.exp(b0))])])
    S_.to_csv(OUT / 'a_summary.csv', index=False)
    with pd.option_context('display.width', 250): print(S_.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
