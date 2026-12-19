"""Bulge OGLE I vs DR4 G amplitude–[M/H]: S0 (Gaia original), S1, S2, S3, S4 on the cross-matched sample.
Needs data/bb_match.parquet, data/bb_dr4.parquet, /mnt/project-files/anomaly-data/dens_hp7.parquet, stage3_stars.parquet"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls
from lspml.criteria import is_lsp_period
OUT = ROOT / 'audit/bulge_band/results'; OUT.mkdir(parents=True, exist_ok=True)
rows = []
def ols(y, X, names, tag, n_extra=None):
    X = np.column_stack([np.ones(len(y))] + X); ok = np.isfinite(y) & np.isfinite(X).all(1); y, X = y[ok], X[ok]
    b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b
    # HC1 robust SE
    XtXi = np.linalg.inv(X.T @ X); S = (X * r[:, None]).T @ (X * r[:, None]) * len(y) / (len(y) - X.shape[1])
    se = np.sqrt(np.diag(XtXi @ S @ XtXi))
    out = dict(test=tag, n=int(ok.sum()))
    for k, nm in enumerate(names): out[nm] = b[k + 1]; out['se_' + nm] = se[k + 1]
    rows.append(out); return b[1], se[1]

# ---------------- S0: Gaia original (referee4) on all DR4 bulge stars
w = pd.read_parquet(sys.argv[1]) if len(sys.argv) > 1 else pd.read_parquet('/mnt/project-files/stage3_agb/stage3_stars.parquet')
w = w[w.bulge.astype(bool) & (~w.ell.astype(bool)) & np.isfinite(w.mh_xgboost) & np.isfinite(w.k_m_2mass)].copy()
w['MK'] = w.k_m_2mass - 0.11 * w.A0_map.fillna(0) - 14.57; w = w[w.MK.between(-8, -5)]
for grp, d, a in [('S0 Gaia original LSP: d[M/H]/dlogA_G', w[w.lsp_dom == 1], 'amp_lsp'), ('S0 Gaia original non-LSP: d[M/H]/dlogA_G', w[w.lsp_dom == 0], 'a_dom')]:
    d = d[d[a] > 0]; ols(d.mh_xgboost.to_numpy(float), [np.log10(d[a].to_numpy(float)), d.MK.to_numpy(float)], ['slope', 'MK'], grp)

# ---------------- matched sample
m = pd.read_parquet(ROOT / 'data/bb_match.parquet'); g = pd.read_parquet(ROOT / 'data/bb_dr4.parquet')
d = m.merge(g, left_on='g_source_id', right_on='source_id', how='inner', suffixes=('', '_dr4'))
d = d[~d.ell_flag & ~d.g_ell.astype(bool) & np.isfinite(d.g_mh_xgboost) & np.isfinite(d.g_k_m_2mass)].copy()
d['mh'] = d.g_mh_xgboost.astype(float)
def mat(col, w=6):
    M = np.full((len(d), w), np.nan)
    for i, v in enumerate(d[col].to_numpy()):
        if v is not None and hasattr(v, '__len__'): a = np.asarray(v, float)[:w]; M[i, :len(a)] = a
    return M
F = mat('model_phot_frequency')[:, 0::2]; PG = np.where(F > 0, 1 / F, np.nan)
AG, ABP, ARP = mat('model_g_amplitude')[:, 0::2], mat('model_bp_amplitude')[:, 0::2], mat('model_rp_amplitude')[:, 0::2]
PO = d[['P1', 'P2', 'P3']].to_numpy(float); AO = d[['A1', 'A2', 'A3']].to_numpy(float)
Ps = np.nanmin(np.where(PO > 8, PO, np.nan), 1)
lspl = (PO > 150) & (PO < 3000) & (PO >= 5 * Ps[:, None])
d['ogle_lsp_dom'] = lspl[:, 0]; d['ogle_lsp_any'] = lspl.any(1)
ko = np.nanargmax(np.where(lspl, AO, -1), 1); idx = np.arange(len(d))
d['P_I'] = np.where(lspl.any(1), PO[idx, ko], np.nan); d['A_I'] = np.where(lspl.any(1), AO[idx, ko], np.nan)
# DR4 period closest to OGLE LSP period
rel = np.abs(PG / d.P_I.to_numpy()[:, None] - 1); rel = np.where(np.isfinite(rel), rel, 9)
kg = rel.argmin(1); d['relP'] = rel[idx, kg]
for nm, A in [('A_G', AG), ('A_BP', ABP), ('A_RP', ARP)]: d[nm] = A[idx, kg]
d['same'] = d.ogle_lsp_any & (d.relP < 0.1)
d['dr4_lsp_dom'] = d.g_lsp_dom.astype(bool)
# pulsation (non-LSP) same-period pair: OGLE shortest period vs closest DR4 period
kp = np.nanargmin(np.where(PO > 8, PO, np.inf), 1); d['P_Ip'] = PO[idx, kp]; d['A_Ip'] = AO[idx, kp]
relp = np.abs(PG / d.P_Ip.to_numpy()[:, None] - 1); relp = np.where(np.isfinite(relp), relp, 9); kgp = relp.argmin(1)
d['relPp'] = relp[idx, kgp]; d['A_Gp'] = AG[idx, kgp]; d['A_RPp'] = ARP[idx, kgp]
# luminosity, extinction, colour, crowding
d['A_Kmap'] = 0.11 * d.g_A0_map.fillna(0); d['MK'] = d.g_k_m_2mass - d.A_Kmap - 14.57
d['jk'] = d.g_j_m_2mass - d.g_k_m_2mass
hp6 = HEALPix(nside=2 ** 6, order='nested', frame='icrs'); d['pix6'] = hp6.skycoord_to_healpix(SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg))
d['A_Kjk'] = 0.528 * (d.groupby('pix6').jk.transform('median') - 1.20)
d['dK'] = (d.g_k_m_2mass - d.A_Kjk - 14.50) - (-6.92 - 0.62 * d.mh)
d['bprp'] = d.phot_bp_mean_mag - d.phot_rp_mean_mag; d['VI'] = d.V - d.I
hp7 = HEALPix(nside=2 ** 7, order='nested', frame='icrs')
dens = pd.read_parquet('/mnt/project-files/anomaly-data/dens_hp7.parquet').set_index('hp7')
d['ldens'] = np.log10(dens.loc[hp7.skycoord_to_healpix(SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)), 'lt21'].to_numpy() + 1)
d['absb'] = np.abs(d.g_b)
d.to_parquet(ROOT / 'data/bb_analysis.parquet')
print(len(d), 'matched non-ELL with [M/H],K; OGLE LSP any', int(d.ogle_lsp_any.sum()), '; same LSP', int(d.same.sum()),
      '; non-Mira same', int((d.same & (d.type != 'Mira')).sum()))

S = d[d.same & (d.type != 'Mira') & d.MK.between(-8, -5) & (d.A_I > 0) & (d.A_G > 0)].copy()
S['lAI'], S['lAG'] = np.log10(S.A_I), np.log10(S.A_G)
S['lABP'], S['lARP'] = np.log10(S.A_BP.where(S.A_BP > 0)), np.log10(S.A_RP.where(S.A_RP > 0))
print('S1 sample', len(S), 'median A_G/A_I', np.nanmedian(S.A_G / S.A_I), 'A_RP/A_I', np.nanmedian(S.A_RP / S.A_I))
v = lambda c: S[c].to_numpy(float)
# ---------------- S1
for band in ['lAI', 'lAG', 'lABP', 'lARP']:
    ols(v(band), [v('mh'), v('MK'), v('A_Kmap')], ['mh', 'MK', 'AK'], f'S1 same-LSP {band} ~ mh + MK + AK')
    s2 = S[(S.dK >= 0) & (S.dK < 1.8)]
    ols(np.log10(s2[band[1:] if False else band].to_numpy(float)) if False else s2[band].to_numpy(float),
        [s2.mh.to_numpy(float), s2.dK.to_numpy(float), s2.A_Kjk.to_numpy(float)], ['mh', 'dK', 'AK'], f'S1 same-LSP {band} ~ mh + dK + AK (0<=dK<1.8, OGLE style)')
# ---------------- S2 ratio
S['lGI'] = S.lAG - S.lAI; S['lRI'] = S.lARP - S.lAI
for r in ['lGI', 'lRI']:
    ols(v(r), [v('mh')], ['mh'], f'S2 {r} ~ mh')
    ols(v(r), [v('mh'), v('MK'), v('A_Kmap')], ['mh', 'MK', 'AK'], f'S2 {r} ~ mh + MK + AK')
    ols(v(r), [v('mh'), v('bprp')], ['mh', 'bprp'], f'S2 {r} ~ mh + BP-RP')
    ols(v(r), [v('mh'), v('VI')], ['mh', 'VI'], f'S2 {r} ~ mh + V-I')
    ols(v(r), [v('mh'), v('ldens'), v('ipd_frac_multi_peak'), v('I')], ['mh', 'ldens', 'ipd', 'I'], f'S2 {r} ~ mh + crowding')
    ols(v(r), [v('mh'), v('bprp'), v('ldens'), v('ipd_frac_multi_peak'), v('I'), v('A_Kmap'), v('MK')],
        ['mh', 'bprp', 'ldens', 'ipd', 'I', 'AK', 'MK'], f'S2 {r} ~ mh + colour + crowding + AK + MK')
# ---------------- S3 ingredient swap (on matched, non-Mira)
B = d[(d.type != 'Mira')].copy()
def amp_slope(D, acol, lum, direction, tag):
    D = D[(D[acol] > 0) & np.isfinite(D[acol])]
    la = np.log10(D[acol].to_numpy(float))
    if lum == 'dK': D2 = D[(D.dK >= 0) & (D.dK < 1)]; la = np.log10(D2[acol].to_numpy(float)); cov = [D2.dK.to_numpy(float), D2.A_Kjk.to_numpy(float)]; mh = D2.mh.to_numpy(float)
    else: D2 = D[D.MK.between(-8, -5)]; la = np.log10(D2[acol].to_numpy(float)); cov = [D2.MK.to_numpy(float)]; mh = D2.mh.to_numpy(float)
    if direction == 'logA~mh': return ols(la, [mh] + cov, ['slope'] + [f'c{i}' for i in range(len(cov))], tag)
    return ols(mh, [la] + cov, ['slope'] + [f'c{i}' for i in range(len(cov))], tag)
amp_slope(B[B.ogle_lsp_any], 'A_I', 'dK', 'logA~mh', 'S3a OGLE setup on matched: OGLE LSP, A_I, dK band [0,1), logA~mh')
amp_slope(B[B.ogle_lsp_any], 'A_I', 'MK', 'logA~mh', 'S3b + luminosity control M_K linear')
amp_slope(B[B.ogle_lsp_any], 'A_I', 'MK', 'mh~logA', 'S3c + regression direction mh~logA')
B['A_Gdom'] = B.g_amp_lsp
amp_slope(B[B.dr4_lsp_dom & B.ogle_lsp_any], 'A_I', 'MK', 'mh~logA', 'S3d + LSP definition DR4 dominant (still A_I)')
amp_slope(B[B.dr4_lsp_dom], 'A_Gdom', 'MK', 'mh~logA', 'S3e + band G (DR4 amp_lsp) = Gaia setup on matched')
amp_slope(B[B.dr4_lsp_dom], 'A_Gdom', 'MK', 'logA~mh', 'S3e2 Gaia setup on matched, logA~mh direction')
amp_slope(B[B.same], 'A_I', 'MK', 'mh~logA', 'S3f same-LSP stars, A_I, MK, mh~logA')
amp_slope(B[B.same], 'A_G', 'MK', 'mh~logA', 'S3g same-LSP stars, A_G, MK, mh~logA')
amp_slope(B[B.same], 'A_I', 'dK', 'logA~mh', 'S3h same-LSP stars, A_I, dK, logA~mh')
amp_slope(B[B.same], 'A_G', 'dK', 'logA~mh', 'S3i same-LSP stars, A_G, dK, logA~mh')
amp_slope(B[B.same], 'A_I', 'MK', 'logA~mh', 'S3j same-LSP stars, A_I, MK, logA~mh')
amp_slope(B[B.same], 'A_G', 'MK', 'logA~mh', 'S3k same-LSP stars, A_G, MK, logA~mh')
# post hoc: field style (dK band + M_K linear), as scripts/stage3_agb/07_beta_profile.py
for lo, hi in [(0, 1), (0, 1.8)]:
    D = B[B.ogle_lsp_any & (B.A_I > 0) & (B.dK >= lo) & (B.dK < hi)]
    ols(np.log10(D.A_I.to_numpy(float)), [D.mh.to_numpy(float), D.MK.to_numpy(float), D.A_Kjk.to_numpy(float)], ['slope', 'MK', 'AK'], f'POSTHOC OGLE LSP A_I, {lo}<=dK<{hi} + M_K linear (field style)')
    D = B[B.dr4_lsp_dom & (B.A_Gdom > 0) & (B.dK >= lo) & (B.dK < hi)]
    ols(np.log10(D.A_Gdom.to_numpy(float)), [D.mh.to_numpy(float), D.MK.to_numpy(float), D.A_Kjk.to_numpy(float)], ['slope', 'MK', 'AK'], f'POSTHOC DR4 LSP A_G, {lo}<=dK<{hi} + M_K linear (field style)')
    D = B[B.dr4_lsp_dom & (B.A_Gdom > 0) & (B.dK >= lo) & (B.dK < hi)]
    ols(np.log10(D.A_Gdom.to_numpy(float)), [D.mh.to_numpy(float), D.dK.to_numpy(float), D.A_Kjk.to_numpy(float)], ['slope', 'dK', 'AK'], f'POSTHOC DR4 LSP A_G, {lo}<=dK<{hi}, dK control (OGLE style)')
# ---------------- S4 incidence beta on matched non-Mira, M_K band
C = B[B.MK.between(-8, -5)]
X = np.column_stack([np.ones(len(C)), C.mh, C.MK, C.A_Kmap])
for f in ['ogle_lsp_dom', 'ogle_lsp_any', 'dr4_lsp_dom']:
    b, se = logistic_irls(X, C[f].astype(float).to_numpy()); rows.append(dict(test=f'S4 incidence {f} ~ mh + MK + AK', n=len(C), slope=b[1], se_slope=se[1]))
R = pd.DataFrame(rows)
R['val'] = R.slope.fillna(R.get('mh')); R['se'] = R.se_slope.fillna(R.get('se_mh')); R['z'] = R.val / R.se
R.to_csv(OUT / 'bulge_band.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 90)
print(R[['test', 'n', 'val', 'se', 'z']].round(3).to_string())
