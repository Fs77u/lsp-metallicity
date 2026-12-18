"""APOGEE x DR4-LPV sample definition, re-written from the paper text (Sect. 2-4.2).

Paper: score_lpv>=3, ellipsoidals removed (Eq. 9), Magellanic Clouds removed, SNR>=70,
ASPCAP STAR_BAD (bit 23) unset, 3200<=Teff<=4500, logg<2, [Fe/H] finite and unflagged,
C-rich ([C/Fe]-[O/Fe]>0.2) removed, parallax/error>5, M_Ks<-4.5 with
M_Ks = K - A_K(targ, clipped at 0) + 5 log10(parallax[mas]/100).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

STAR_BAD = 1 << 23


def mks(K, AK, plx_mas, plx_zp=0.0, ak_missing="drop"):
    """Absolute K. ak_missing='drop' reproduces the project (NaN A_K -> NaN M_Ks -> star silently
    removed; 61 of 2,784 stars); 'zero' keeps those stars with A_K=0."""
    p = np.asarray(plx_mas, float) - plx_zp
    ak = np.asarray(AK, float)
    if ak_missing == "zero":
        ak = np.nan_to_num(ak, nan=0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.asarray(K, float) - np.clip(ak, 0, None) + 5 * np.log10(p / 100.0)


def base_cuts(s: pd.DataFrame, teff=(3200, 4500), logg_max=2.0, snr_min=70, poe_min=5.0, mks_max=-4.5,
              plx_zp=0.0, drop_carbon=True, ak_missing="drop"):
    s = s.copy()
    s["MKs"] = mks(s.K, s.AK_TARG, s.parallax, plx_zp, ak_missing)
    flag = s.ASPCAPFLAG.fillna(0).astype(np.int64)
    q = (~s.mc.astype(bool)) & (~s.ell.astype(bool)) & (s.SNR >= snr_min) & ((flag & STAR_BAD) == 0) \
        & s.TEFF.between(*teff) & (s.LOGG < logg_max) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)
    if drop_carbon:
        q &= ~((s.C_FE - s.O_FE) > 0.2).fillna(False)
    with np.errstate(invalid="ignore"):
        q &= ((s.parallax - plx_zp) / (s.parallax / s.parallax_over_error) > poe_min) & (s.MKs < mks_max)
    out = s[q].copy()
    out["y"] = out.lsp_dom.astype(float)
    out["FE_H"] = out.FE_H.astype(float)
    return out
