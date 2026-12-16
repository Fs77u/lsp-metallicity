"""Stage 4D, step 2: wide-binary candidates around nearby LPVs (real and shifted-control searches).

Criteria are those of docs/stage4_indep_prereg.md (W, 1-2): parallax agreement within 3 sigma (LPV error x1.5
+ 0.02 mas) and proper-motion difference below the 5 Msun circular-orbit limit 0.44 plx^1.5 theta^-0.5 mas/yr
plus 2 sigma (LPV PM errors x1.5 + 0.05 mas/yr). The LPV's own astrometry comes from the real search (it is
its own neighbour at zero separation); the control search reuses it at the shifted centre.

Usage:  python 02_match_pairs.py
Output: data/wb/cand_{real,shift}.parquet
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parents[2]
WB = ROOT / "data" / "wb"
N_PER_CHUNK = 40


def load_chunks(mode):
    d = WB / f"neigh_{mode}"
    parts = []
    for f in sorted(d.glob("chunk_*.csv")):
        i = int(f.stem.split("_")[1])
        x = pd.read_csv(f)
        x["chunk"] = i
        parts.append(x)
    return pd.concat(parts, ignore_index=True)


def match(mode, lpv, own):
    nb = load_chunks(mode)
    cen = pd.read_csv(WB / f"neigh_{mode}" / "centres.csv")
    lpv = lpv.merge(cen, on="source_id")
    lpv["chunk"] = np.arange(len(lpv)) // N_PER_CHUNK
    out = []
    for i, g in nb.groupby("chunk"):
        L = lpv[lpv.chunk == i].merge(own, on="source_id", how="inner")
        if not len(L):
            continue
        cl = SkyCoord(L.ra_c.values * u.deg, L.dec_c.values * u.deg)
        cn = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
        il, inb, sep, _ = cn.search_around_sky(cl, 200 * u.arcsec)
        a = L.iloc[il].reset_index(drop=True)
        b = g.iloc[inb].reset_index(drop=True).add_prefix("c_")
        m = pd.concat([a, b], axis=1)
        m["sep_as"] = sep.arcsec
        m = m[(m.sep_as < m.theta_as) & (m.c_source_id != m.source_id)]
        out.append(m)
    m = pd.concat(out, ignore_index=True)
    plx = m.plx_own
    m["s_au"] = 1000.0 * m.sep_as / plx
    sp1 = 1.5 * m.plx_err_own + 0.02
    m["plx_ok"] = np.abs(m.c_parallax - plx) < 3 * np.sqrt(sp1 ** 2 + m.c_parallax_error ** 2)
    dmu = np.hypot(m.c_pmra - m.pmra_own, m.c_pmdec - m.pmdec_own)
    sx = np.hypot(1.5 * m.pmra_err_own + 0.05, m.c_pmra_error)
    sy = np.hypot(1.5 * m.pmdec_err_own + 0.05, m.c_pmdec_error)
    sig = np.sqrt(((m.c_pmra - m.pmra_own) * sx) ** 2 + ((m.c_pmdec - m.pmdec_own) * sy) ** 2) / np.maximum(dmu, 1e-9)
    m["dmu"] = dmu
    m["dmu_orb"] = 0.44 * plx ** 1.5 * m.sep_as ** -0.5
    m["dv_kms"] = 4.74 * dmu / plx
    m["pm_ok"] = dmu < m.dmu_orb + 2 * sig
    m["mode"] = mode
    return m[m.plx_ok & m.pm_ok & np.isfinite(m.c_parallax)].copy()


def main():
    lpv = pd.read_parquet(WB / "lpv_near.parquet")
    real = load_chunks("real")
    own = real[real.source_id.isin(lpv.source_id)].drop_duplicates("source_id")
    own = own.rename(columns=dict(parallax="plx_own", parallax_error="plx_err_own", pmra="pmra_own", pmdec="pmdec_own",
                                  pmra_error="pmra_err_own", pmdec_error="pmdec_err_own"))[
        ["source_id", "plx_own", "plx_err_own", "pmra_own", "pmdec_own", "pmra_err_own", "pmdec_err_own"]]
    own.to_parquet(WB / "lpv_own_astrometry.parquet")
    keep = ["source_id", "theta_as", "ra", "dec"]
    for mode in ("real", "shift"):
        if not (WB / f"neigh_{mode}").exists():
            continue
        m = match(mode, lpv[keep].copy(), own)
        m.to_parquet(WB / f"cand_{mode}.parquet")
        nl = m.source_id.nunique()
        print(f"{mode}: {len(m)} candidate pairs around {nl} LPVs; chunks {m.chunk.nunique() if 'chunk' in m else ''}")


if __name__ == "__main__":
    main()
