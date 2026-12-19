"""Seismic evolutionary states (K2 GAP DR3, Zinn+2022, J/ApJ/926/191/table6 via the CfA VizieR mirror) matched to
the GALAH DR4 giants. Match: GALAH_ID (sobject_id) from the Zenodo record 20428851 (cat_K2_GAL_BHM.csv) where available,
else position (GALAH ra/dec vs SIMBAD position in VizieR, < 1.5 arcsec). Output: lirich/data/seismic.parquet"""
import io, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.coordinates import SkyCoord
import astropy.units as u
D = Path(__file__).resolve().parents[1] / "data"
EXT = D / "ext"; EXT.mkdir(parents=True, exist_ok=True)
if not (EXT / "k2gap_ev.tsv").exists():
    r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", timeout=600, params={
        "-source": "J/ApJ/926/191/table6", "-out": "EPIC,EV,EV-A2Z,EV-CAN,EV-COR,EV-SYD,EV-BAM,EV-BHM",
        "-out.add": "_RA,_DE", "-out.max": "unlimited"})
    (EXT / "k2gap_ev.tsv").write_text(r.text)
if not (EXT / "cat_K2_GAL_BHM.csv").exists():
    r = requests.get("https://zenodo.org/api/records/20428851/files/cat_K2_GAL_BHM.csv/content", timeout=600)
    (EXT / "cat_K2_GAL_BHM.csv").write_bytes(r.content)
L = [l for l in open(EXT / "k2gap_ev.tsv") if not l.startswith("#") and l.strip()]
ev = pd.read_csv(io.StringIO("".join([L[0]] + L[3:])), sep="\t")
ev.columns = [c.strip() for c in ev.columns]
for c in ev.columns:
    if not pd.api.types.is_numeric_dtype(ev[c]):
        ev[c] = ev[c].str.strip()
ev = ev[ev.EV.isin(["RGB", "RC", "RGB/AGB"])].drop_duplicates("EPIC")
# NB: the GAIADR3_ID column of that file holds one id for every row (broken), so use GALAH_ID (= sobject_id)
k = pd.read_csv(EXT / "cat_K2_GAL_BHM.csv", low_memory=False, dtype={"GALAH_ID": str})[["K2_ID", "GALAH_ID"]].dropna().drop_duplicates("K2_ID")
k["sobject_id"] = k.GALAH_ID.str.replace(r"\.0$", "", regex=True).astype("int64")
gal = pd.read_parquet(D / "galah.parquet")[["sobject_id", "gaiadr3_source_id"]].dropna()
k = k.merge(gal, on="sobject_id").rename(columns={"gaiadr3_source_id": "GAIADR3_ID"})
k["GAIADR3_ID"] = k.GAIADR3_ID.astype("int64")
ev = ev.merge(k[["K2_ID", "GAIADR3_ID"]], left_on="EPIC", right_on="K2_ID", how="left")
# GALAH positions
q = "SELECT gaiadr3_source_id, ra, dec FROM galah_dr4.mainstartable WHERE flag_sp=0 AND logg<3.5 AND logg>=1.0"
parts = []
for lo in range(0, 360, 15):
    hi = lo + 15
    r = requests.post("https://datacentral.org.au/vo/tap/sync", timeout=600, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
                      MAXREC=300000, QUERY=q + f" AND ra>={lo} AND ra<{hi}"))
    if not r.text.startswith("gaiadr3_source_id"):
        raise RuntimeError(r.text[:500])
    parts.append(pd.read_csv(io.StringIO(r.text)))
gp = pd.concat(parts).dropna()
c1 = SkyCoord(ev._RA.to_numpy() * u.deg, ev._DE.to_numpy() * u.deg)
c2 = SkyCoord(gp.ra.to_numpy() * u.deg, gp.dec.to_numpy() * u.deg)
j, sep, _ = c1.match_to_catalog_sky(c2)
gid = gp.gaiadr3_source_id.astype("int64").to_numpy()[j]
pos_id = pd.array(np.where(sep.arcsec < 1.5, gid, 0), dtype="Int64"); pos_id[sep.arcsec >= 1.5] = pd.NA
pos = pd.Series(pos_id, index=ev.index)
ev["dr3_id"] = ev.GAIADR3_ID.astype("Int64").fillna(pos)
ev["match"] = np.where(ev.GAIADR3_ID.notna(), "galah_id", np.where(pos.notna().to_numpy(), "position", "none"))
print(ev.match.value_counts(), ev.EV.value_counts())
ev[["EPIC", "EV", "dr3_id", "match"]].to_parquet(D / "seismic.parquet")
