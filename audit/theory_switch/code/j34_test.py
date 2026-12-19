"""PREREG34.md tests (cycle 30): kinematic dust gradient in Gaia-only stars. Usage: python j34_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric
argv = list(sys.argv); here = Path(__file__); inp = Path(argv[2])
gg = {"__file__": str(here.with_name("g31_test.py"))}
exec(compile(here.with_name("g31_test.py").read_text().split("z = lambda r:")[0], "g31", "exec"), gg)
st = gg["st"]; G = gg["samples"]["GaiaOnly"].copy(); Z = 3.50
K = pd.read_parquet(inp / "gaiaonly_kin.parquet").dropna(subset=["radial_velocity", "pmra", "pmdec", "parallax"]); K = K[K.parallax > 0]
c = SkyCoord(ra=K.ra.values * u.deg, dec=K.dec.values * u.deg, distance=(1 / K.parallax.values) * u.kpc,
             pm_ra_cosdec=K.pmra.values * u.mas / u.yr, pm_dec=K.pmdec.values * u.mas / u.yr, radial_velocity=K.radial_velocity.values * u.km / u.s)
gc = c.transform_to(Galactocentric())
x, y = gc.x.to(u.kpc).value, gc.y.to(u.kpc).value
vx, vy, vz = gc.v_x.to(u.km / u.s).value, gc.v_y.to(u.km / u.s).value, gc.v_z.to(u.km / u.s).value
R = np.hypot(x, y); vR = (x * vx + y * vy) / R; vphi = -(x * vy - y * vx) / R
K["V"] = np.sqrt(vR ** 2 + (vphi - 235) ** 2 + vz ** 2) / 100.0
K["sinb"] = np.abs(np.sin(np.radians(c.galactic.b.deg))); K["logd"] = np.log10(1 / K.parallax)
G = G.merge(K[["source_id", "V", "sinb", "logd"]], on="source_id", how="left")
G = G[G.V < 5].dropna(subset=["E4", "TA", "sinb", "logd"])
z = lambda r: r["coef"] / r["se"]  # noqa
K1 = st.ols(G, "E4", ["V", "TA", "logd", "sinb"], "V")
H = G[G.SN > G.SN.median()]
K2 = st.ols(H, "E4", ["V", "TA", "logd", "sinb", "ANN"], "V"); K2no = st.ols(H, "E4", ["V", "TA", "logd", "sinb"], "V"); K2ann = st.ols(H, "E4", ["V", "TA", "logd", "sinb", "ANN"], "ANN")
v1 = "REPLICATED IN UNTOUCHED STARS" if z(K1) >= Z else ("NOT REPLICATED" if abs(z(K1)) < 1 else "inconclusive")
v2 = ("NOT METALLICITY" if z(K2) >= 3.0 else ("METALLICITY COULD EXPLAIN" if abs(z(K2)) < 1 else "partly")) if v1.startswith("REPLICATED") else "n/a (K1 not replicated)"
res = {"n": int(len(G)), "K1": K1, "K2": K2, "K2_without_ANN": K2no, "K2_ANN_coef": K2ann, "verdicts": {"K1": v1, "K2": v2}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_j34.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("K1", f(K1), "| hiSN: V no ANN", f(K2no), "V with ANN", f(K2), "ANN coef", f(K2ann)); print(res["verdicts"])
