"""Per-star A_Ks from independent extinction maps (pre-registered in PREREGISTRATION.md).
Usage: python d01_extinction.py IN.parquet OUT.parquet EDENHOFER_MAIN EDENHOFER_2KPC PLANCK_EBV.npy MARSHALL.tsv
IN needs source_id and parallax [mas] and either (l, b) or (ra, dec). Writes source_id, d_pc, l, b and
AK_ED, AK_MA, AK_PL, AK_TOT, AK_IND (+ which map IND used)."""
import sys
import healpy as hp
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord

K_PER_AV = 0.078            # paper's A_Ks/A_V (A_K = 0.078 A0)
AV_PER_E_ZGR = 2.8          # Zhang, Green & Rix (2023) E -> A_V
RV = 3.1
H_DUST = 125.0              # pc, dust-layer scale height


def galactic(d):
    if {"l", "b"} <= set(d.columns):
        return d.l.to_numpy(float), d.b.to_numpy(float)
    c = SkyCoord(ra=d.ra.to_numpy() * u.deg, dec=d.dec.to_numpy() * u.deg).galactic
    return c.l.deg, c.b.deg


def edenhofer(l, b, dist, fn, flavor):
    from dustmaps.edenhofer2023 import Edenhofer2023Query
    out = np.full(len(l), np.nan)
    if not np.any(np.isfinite(dist)):
        return out
    q = Edenhofer2023Query(map_fname=fn, integrated=True, flavor=flavor)
    c = SkyCoord(l=l * u.deg, b=b * u.deg, distance=dist * u.pc, frame="galactic")
    return np.asarray(q.query(c), float)


def marshall_table(fn):
    t = pd.read_csv(fn, sep="\t", comment="#", skiprows=[0], low_memory=False)
    t = t.iloc[2:].reset_index(drop=True)          # drop units and dashes rows
    t = t.apply(pd.to_numeric, errors="coerce")
    return t


def marshall(l, b, dist, t):
    """Nearest Marshall sightline (0.25 deg grid), linear in distance, 0 at d=0, flat beyond last bin."""
    out = np.full(len(l), np.nan)
    lw = ((l + 180) % 360) - 180
    inside = (np.abs(lw) <= 100) & (np.abs(b) <= 10) & np.isfinite(dist)
    tl = ((t.GLON.to_numpy() + 180) % 360) - 180
    key = {(round(a * 4), round(c * 4)): i for i, (a, c) in enumerate(zip(tl, t.GLAT.to_numpy()))}
    R = t[[f"r{i}" for i in range(1, 34)]].to_numpy(float) * 1000.0
    E = t[[f"ext{i}" for i in range(1, 34)]].to_numpy(float)
    for j in np.where(inside)[0]:
        i = key.get((round(lw[j] * 4), round(b[j] * 4)))
        if i is None:
            continue
        ok = np.isfinite(R[i]) & np.isfinite(E[i])
        if ok.sum() == 0:
            continue
        r = np.concatenate([[0.0], R[i][ok]]); e = np.concatenate([[0.0], E[i][ok]])
        o = np.argsort(r)
        out[j] = np.interp(dist[j], r[o], e[o])   # np.interp is flat beyond the last bin
    return out


def main():
    inp, outp, ed_main, ed_2k, pl_npy, ma_tsv = sys.argv[1:7]
    d = pd.read_parquet(inp)
    l, b = galactic(d)
    dist = 1000.0 / d.parallax.to_numpy(float)
    dist = np.where(dist > 0, dist, np.nan)
    o = pd.DataFrame({"source_id": d.source_id.to_numpy(), "d_pc": dist, "l": l, "b": b})
    # Edenhofer: main map <= 1250 pc, 2-kpc map for 1250-2000 pc
    ed = np.full(len(o), np.nan)
    m1 = dist <= 1250; m2 = (dist > 1250) & (dist <= 2000)
    if m1.any():
        ed[m1] = edenhofer(l[m1], b[m1], dist[m1], ed_main, "main")
    if m2.any():
        ed[m2] = edenhofer(l[m2], b[m2], dist[m2], ed_2k, "less_data_but_2kpc")
    o["AK_ED"] = K_PER_AV * AV_PER_E_ZGR * ed
    o["AK_MA"] = marshall(l, b, dist, marshall_table(ma_tsv))
    ebv = np.load(pl_npy)
    pix = hp.ang2pix(2048, l, b, lonlat=True, nest=True)
    tot = K_PER_AV * RV * ebv[pix].astype(float)
    o["AK_TOT"] = tot
    o["AK_PL"] = tot * (1 - np.exp(-dist * np.abs(np.sin(np.radians(b))) / H_DUST))
    src = np.where(np.isfinite(o.AK_ED), "ED", np.where(np.isfinite(o.AK_MA), "MA", "PL"))
    o["AK_IND"] = np.select([src == "ED", src == "MA"], [o.AK_ED, o.AK_MA], o.AK_PL)
    o["IND_src"] = src
    o.to_parquet(outp)
    print(len(o), pd.Series(src).value_counts().to_dict(), flush=True)


if __name__ == "__main__":
    main()
