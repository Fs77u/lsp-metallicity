"""Shared loader for the Milky Way vs Magellanic Cloud discrepancy thread (stage 3).

Builds one table of the 3 kpc DR4 LPV sample with
  * LSP flags exactly as in stage 1 (scripts/02_lsp_metallicity_tally.py: Eq. 10 on the
    dominant period -> lsp_dom; ellipsoidal candidates removed),
  * XGBoost [M/H] (main) and strict GSP-Spec [M/H] (check),
  * Galactocentric cylindrical velocities (v_R, v_phi, v_z) and Bensby et al. (2014,
    A&A 562, A71, Table A.1) thin-disc / thick-disc / halo membership ratios,
  * FLAME age (XP flavour) when present.

Solar parameters: astropy Galactocentric defaults (v4.0: R0 = 8.122 kpc,
v_sun = (12.9, 245.6, 7.78) km/s, z_sun = 20.8 pc). The local circular speed used to
turn v_phi into a lag is 233.4 km/s (v_sun_y minus the Schoenrich+2010 V_pec 12.24).
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location("t", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
tally = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tally)

V_CIRC = 245.6 - 12.24

# Bensby+2014 Table A.1: X (local fraction), sigma_U, sigma_V, sigma_W, V_asym [km/s]
BENSBY = {
    "D": (0.85, 35.0, 20.0, 16.0, -15.0),
    "TD": (0.09, 67.0, 38.0, 35.0, -46.0),
    "H": (0.0015, 160.0, 90.0, 90.0, -220.0),
}


def _gauss3(U, V, W, sU, sV, sW, Va):
    k = 1.0 / ((2 * np.pi) ** 1.5 * sU * sV * sW)
    return k * np.exp(-U**2 / (2 * sU**2) - (V - Va) ** 2 / (2 * sV**2) - W**2 / (2 * sW**2))


def kinematics(df: pd.DataFrame) -> pd.DataFrame:
    import astropy.units as u
    from astropy.coordinates import Galactocentric, SkyCoord

    ok = np.isfinite(df[["ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity"]]).all(axis=1).to_numpy()
    out = pd.DataFrame(index=df.index, columns=["v_R", "v_phi", "v_z", "R_gc", "z_gc"], dtype=float)
    d = df[ok]
    c = SkyCoord(ra=d["ra"].to_numpy() * u.deg, dec=d["dec"].to_numpy() * u.deg,
                 distance=(1000.0 / d["parallax"].to_numpy()) * u.pc,
                 pm_ra_cosdec=d["pmra"].to_numpy() * u.mas / u.yr,
                 pm_dec=d["pmdec"].to_numpy() * u.mas / u.yr,
                 radial_velocity=d["radial_velocity"].to_numpy() * u.km / u.s)
    g = c.transform_to(Galactocentric())
    x, y, z = g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)
    vx, vy, vz = (g.v_x.to_value(u.km / u.s), g.v_y.to_value(u.km / u.s), g.v_z.to_value(u.km / u.s))
    R = np.hypot(x, y)
    vR = (x * vx + y * vy) / R
    vphi = -(x * vy - y * vx) / R          # positive in the direction of Galactic rotation
    out.loc[ok, "v_R"] = vR
    out.loc[ok, "v_phi"] = vphi
    out.loc[ok, "v_z"] = vz
    out.loc[ok, "R_gc"] = R
    out.loc[ok, "z_gc"] = z
    U, V, W = vR, vphi - V_CIRC, vz
    f = {k: X * _gauss3(U, V, W, *p) for k, (X, *p) in BENSBY.items()}
    out.loc[ok, "TD_D"] = f["TD"] / f["D"]
    out.loc[ok, "TD_H"] = f["TD"] / f["H"]
    out.loc[ok, "v_pec"] = np.sqrt(U**2 + V**2 + W**2)
    return out


def load(mh_source: str = "xgboost", strict: bool = False) -> pd.DataFrame:
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    d = tally.prepare(df, mh_source, strict)
    kin = kinematics(df)
    for c in kin.columns:
        d[c] = kin[c].to_numpy()
    d["b"] = df["b"].to_numpy()
    d["plx"] = df["parallax"].to_numpy()
    d["chem"] = df["chemical_type"].to_numpy() if "chemical_type" in df else np.nan
    fl = ROOT / "data" / "flame.parquet"
    if fl.exists():
        f = pd.read_parquet(fl)[["source_id", "age_flame", "mass_flame"]]
        d = d.merge(f, on="source_id", how="left")
    d = d[~d["ell"]]
    d = d[np.isfinite(d[["mh", "M_RP", "G", "n_obs"]]).all(axis=1) & (d["n_obs"] > 0)].copy()
    # population labels (Bensby+2014 thresholds)
    d["pop"] = np.select([d["TD_D"] < 0.1, d["TD_D"] > 2.0], ["thin", "thick"], "mid")
    d.loc[~np.isfinite(d["TD_D"]), "pop"] = "nokin"
    d.loc[np.isfinite(d["TD_H"]) & (d["TD_H"] < 1.0), "pop"] = "halo"
    return d.reset_index(drop=True)


def design(dd: pd.DataFrame, extra=(), names=()):
    cols = [np.ones(len(dd)), dd["mh"].to_numpy(), dd["M_RP"].to_numpy() + 3, dd["G"].to_numpy() - 10,
            np.log10(dd["n_obs"].to_numpy()) - 2.8] + [np.asarray(e, float) for e in extra]
    return np.column_stack(cols), ["const", "mh", "M_RP+3", "G-10", "log_nobs-2.8"] + list(names)
