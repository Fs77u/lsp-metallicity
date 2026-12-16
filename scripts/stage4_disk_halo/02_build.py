"""Stage 4 C2, step 2: Galactocentric velocities, orbits and population labels.

Inputs: stage-3 star table (/mnt/project-files/stage3_agb/stage3_stars.parquet),
APOGEE-matched table (/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet),
data/stage4_kin.parquet (01). Output: data/stage4_dh_gaia.parquet, data/stage4_dh_apogee.parquet

Kinematic populations: Bensby+2014 (A&A 562, A71) Gaussian velocity ellipsoids, but with the
velocities measured relative to circular rotation AT THE STAR's position (v_R, v_phi - Vc, v_z),
because most stars are 5-10 kpc away (heliocentric UVW would mix in Galactic rotation).
Orbits (z_max, eccentricity) from galpy MWPotential2014 scaled to Vc=229 km/s, for stars with RV.
"""
from pathlib import Path
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential
ROOT = Path(__file__).resolve().parents[2]
VC = 229.0  # km/s, Eilers+2019 (flat; slope -1.7 km/s/kpc applied below)
GC = Galactocentric(galcen_distance=8.122 * u.kpc, z_sun=20.8 * u.pc,
                    galcen_v_sun=CartesianDifferential([12.9, 245.6, 7.78] * u.km / u.s))
# Bensby+2014 Table A.1: sigma_U, sigma_V, sigma_W, V_asym, local fraction X
POP = {"thin": (35, 20, 16, -15, 0.85), "thick": (50, 32, 30, -46, 0.09), "halo": (160, 90, 90, -220, 0.0015)}


def vc(R):
    return VC - 1.7 * (R - 8.122)


def kin(df, rv_col="radial_velocity"):
    d = df.copy()
    dist = 1.0 / d["parallax"].to_numpy()  # kpc; parallax/error>5 everywhere in use
    rv = d[rv_col].to_numpy(float)
    has_rv = np.isfinite(rv)
    c = SkyCoord(ra=d.ra.to_numpy() * u.deg, dec=d.dec.to_numpy() * u.deg, distance=dist * u.kpc,
                 pm_ra_cosdec=d.pmra.to_numpy() * u.mas / u.yr, pm_dec=d.pmdec.to_numpy() * u.mas / u.yr,
                 radial_velocity=np.where(has_rv, rv, 0.0) * u.km / u.s)
    g = c.transform_to(GC)
    x, y, z = g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)
    vx, vy, vz = (g.v_x.to_value(u.km / u.s), g.v_y.to_value(u.km / u.s), g.v_z.to_value(u.km / u.s))
    R = np.hypot(x, y); phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    vphi = -(x * vy - y * vx) / R  # >0 = prograde (Galaxy rotates clockwise seen from NGP)
    d["R_gal"], d["z_gal"], d["vR"], d["vphi"], d["vz"], d["has_rv"] = R, z, vR, vphi, vz, has_rv
    d.loc[~has_rv, ["vR", "vphi", "vz"]] = np.nan
    dV = vphi - vc(R)
    lik = {}
    for k, (sU, sV, sW, Va, X) in POP.items():
        k_ = 1 / ((2 * np.pi) ** 1.5 * sU * sV * sW)
        lik[k] = X * k_ * np.exp(-vR**2 / (2 * sU**2) - (dV - Va) ** 2 / (2 * sV**2) - vz**2 / (2 * sW**2))
    d["TD_D"] = lik["thick"] / lik["thin"]
    d["TD_H"] = lik["thick"] / lik["halo"]
    pop = np.where(d.TD_D < 0.5, "thin", np.where(d.TD_D > 2, "thick", "mixed")).astype(object)
    pop[(d.TD_H < 1).to_numpy()] = "halo"   # halo more likely than thick disk (=> also than thin)
    pop[~has_rv] = "norv"
    d["pop_kin"] = pop
    d["v_pec"] = np.sqrt(vR**2 + (vphi - vc(R)) ** 2 + vz**2)
    return d


def orbits(d):
    from galpy.orbit import Orbit
    from galpy.potential import MWPotential2014
    m = d.has_rv.to_numpy()
    o = Orbit(SkyCoord(ra=d.ra[m].to_numpy() * u.deg, dec=d.dec[m].to_numpy() * u.deg,
                       distance=(1 / d.parallax[m].to_numpy()) * u.kpc,
                       pm_ra_cosdec=d.pmra[m].to_numpy() * u.mas / u.yr, pm_dec=d.pmdec[m].to_numpy() * u.mas / u.yr,
                       radial_velocity=d.radial_velocity[m].to_numpy() * u.km / u.s, frame="icrs"),
              ro=8.122, vo=VC, zo=0.0208, solarmotion=[-12.9, 245.6 - VC, 7.78])
    ts = np.linspace(0, 3.0, 1501) * u.Gyr
    zmax = np.full(len(d), np.nan); ecc = np.full(len(d), np.nan)
    idx = np.where(m)[0]
    for i0 in range(0, len(idx), 5000):
        sl = slice(i0, i0 + 5000)
        oo = o[sl]
        oo.integrate(ts, MWPotential2014, method="dop853_c")
        zmax[idx[sl]] = oo.zmax(); ecc[idx[sl]] = oo.e()
        print("orbits", i0 + len(oo), "/", len(idx), flush=True)
    d["zmax"], d["ecc"] = zmax, ecc
    return d


def main():
    k = pd.read_parquet(ROOT / "data" / "stage4_kin.parquet")
    k.columns = [c.lower() for c in k.columns]
    k = k.drop(columns=["parallax", "parallax_error"])
    s = pd.read_parquet("/mnt/project-files/stage3_agb/stage3_stars.parquet")
    s = s[(s.parallax_over_error > 5) & s.mh_xgboost.notna() & ~s.mc.astype(bool)].merge(k, on="source_id")
    s = orbits(kin(s))
    s.to_parquet(ROOT / "data" / "stage4_dh_gaia.parquet")
    print(s.pop_kin.value_counts())
    a = pd.read_parquet("/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet")
    a = a[~a.mc.astype(bool) & (a.parallax_over_error > 5)].merge(k, on="source_id")
    a = orbits(kin(a))
    a.to_parquet(ROOT / "data" / "stage4_dh_apogee.parquet")
    print(a.pop_kin.value_counts())


if __name__ == "__main__":
    main()
