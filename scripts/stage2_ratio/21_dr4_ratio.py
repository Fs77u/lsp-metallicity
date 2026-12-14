"""Stage 2 / ratio: the integer-ratio test on Gaia DR4 LPVs with >= 2 periods.

LSP = longest published fundamental period with 150 < P < 1500 d that passes the LSP amplitude
criterion of Trabucchi+2023 Eq. 10 (A_G < 0.35 and A_G < 1e-7 P^2.5); pulsation = any other
fundamental period with r = P_LSP / P > 2.5. sigma_r from model_phot_frequency_error.
Compares the observed |phi| < 0.03 count with (a) the local background and (b) the count
expected if the OGLE-III catalogue lock fraction (5.2 % of N=7-9 ratios) were real, smeared by
the Gaia errors (x1 and x2 inflated). Also cross-matches OGLE-III LMC/SMC ratios with Gaia.
Input: data/dr4_lpv_multiperiod.parquet (20_fetch_dr4_multiperiod.py)
Output: results/stage2_ratio/dr4_excess.csv, gaia_ogle_xmatch.csv
"""
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "stage2_ratio"
LOCK = 0.052


def ratios(d):
    F = np.full((len(d), 3), np.nan); E = F.copy(); A = F.copy()
    for i, (f, e, a) in enumerate(zip(d.model_phot_frequency, d.model_phot_frequency_error, d.model_g_amplitude)):
        f = np.asarray(f)[0::2]; F[i, :len(f)] = f
        E[i, :len(f)] = np.asarray(e)[0::2]; A[i, :len(f)] = np.asarray(a)[0::2]
    P = 1 / F
    lspc = (P > 150) & (P < 1500) & (A < 0.35) & (A < 1e-7 * P ** 2.5)
    iL = np.argmax(np.where(lspc, P, -1), 1); has = lspc.any(1); idx = np.arange(len(d))
    PL, AL, EL = P[idx, iL], A[idx, iL], E[idx, iL]
    out = []
    for j in range(3):
        r = PL / P[:, j]
        ok = has & (j != iL) & np.isfinite(r) & (r > 2.5)
        sr = r * np.sqrt((EL * PL) ** 2 + (E[:, j] * P[:, j]) ** 2)
        out.append(pd.DataFrame(dict(source_id=d.source_id.values[ok], r=r[ok], sr=sr[ok], PL=PL[ok],
                                     Pp=P[ok, j], AL=AL[ok], Ap=A[ok, j], ra=d.ra.values[ok], dec=d.dec.values[ok],
                                     plx=d.parallax.values[ok], poe=d.parallax_over_error.values[ok])))
    T = pd.concat(out, ignore_index=True)
    T["N"] = np.round(T.r).astype(int); T["phi"] = T.r - T.N
    return T


def xmatch(d):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    rx = re.compile(r"^(\S+).*?(\d\d:\d\d:\d\d\.\d+)\s+([-+]\d\d:\d\d:\d\d\.\d)")
    res = []
    for g in ("lmc", "smc"):
        idt = pd.DataFrame([rx.match(l).groups() for l in open(ROOT / f"data/ogle3/{g}/ident.dat") if rx.match(l)],
                           columns=["id", "ra", "dec"])
        O = pd.read_csv(OUT / f"ogle3_{g}_ratios.csv").merge(idt, on="id")
        c1 = SkyCoord(O.ra.values, O.dec.values, unit=(u.hourangle, u.deg))
        D = d[d.ra.between(0, 100) & (d.dec < -60)].reset_index(drop=True)
        i, sep, _ = c1.match_to_catalog_sky(SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg))
        ok = sep.arcsec < 1
        O = O[ok].reset_index(drop=True); D2 = D.iloc[i[ok]].reset_index(drop=True)
        for k in range(len(O)):
            f = np.asarray(D2.model_phot_frequency[k])[0::2]; e = np.asarray(D2.model_phot_frequency_error[k])[0::2]
            fL, fp = 1 / O.PL[k], 1 / O.Pp[k]
            iL = np.argmin(abs(np.log(f / fL))); ip = np.argmin(abs(np.log(f / fp)))
            if iL == ip or abs(np.log(f[iL] / fL)) > 0.1 or abs(np.log(f[ip] / fp)) > 0.05:
                continue
            rg = f[ip] / f[iL]
            res.append(dict(galaxy=g, id=O.id[k], N=O.N[k], r_ogle=O.r[k], r_gaia=rg,
                            sr_gaia=rg * np.hypot(e[iL] / f[iL], e[ip] / f[ip])))
    return pd.DataFrame(res)


def main():
    d = pd.read_parquet(ROOT / "data" / "dr4_lpv_multiperiod.parquet")
    d.columns = [c.lower() for c in d.columns]
    d = d.drop_duplicates("source_id")
    T = ratios(d)
    print(f"DR4 stars {len(d)}, LSP+pulsation ratios {len(T)}, median sigma_r {T.sr.median():.3f}")
    rows = []
    for cut in (0.05, 0.1, 0.2, 1.0):
        for lab, lo, hi in [("N4-6", 4, 6), ("N7-9", 7, 9), ("N10-13", 10, 13)]:
            G = T[(T.sr < cut) & T.N.between(lo, hi)]
            a = G.phi.abs(); obs = int((a < .03).sum()); bg = ((a >= .2) & (a < .5)).sum() / .3 * .03
            row = dict(sr_cut=cut, Nrange=lab, n=len(G), obs=obs, exp=round(bg, 1),
                       ratio=round(obs / bg, 2) if bg else np.nan)
            if lab == "N7-9":
                for infl in (1, 2):
                    pred = LOCK * erf(0.03 / (np.sqrt(2) * G.sr * infl)).sum()
                    row[f"pred_extra_x{infl}"] = round(pred, 1)
                    row[f"z_short_x{infl}"] = round((bg + pred - obs) / np.sqrt(bg), 1)
            rows.append(row)
    S = pd.DataFrame(rows)
    S.to_csv(OUT / "dr4_excess.csv", index=False)
    print(S.to_string())
    X = xmatch(d)
    X.to_csv(OUT / "gaia_ogle_xmatch.csv", index=False)
    print(f"OGLE x Gaia matches {len(X)}, median |r_gaia - r_ogle| {np.median(abs(X.r_gaia - X.r_ogle)):.3f}, "
          f"median sigma_r(Gaia) {X.sr_gaia.median():.3f}")


if __name__ == "__main__":
    main()
