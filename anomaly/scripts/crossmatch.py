"""上位候補を SIMBAD / VSX と照合して「既知度」を付ける

使い方: python anomaly/scripts/crossmatch.py lpv|near
出力: anomaly/data/{name}_top200_xm.csv

既知度ランク:
  new      … SIMBAD にも VSX にも無い
  obscure  … どこかに載っているが SIMBAD の文献数 < 5（ほぼ未研究）
  known    … SIMBAD 文献数 >= 5（研究済みとみなし一次リストから除外）
"""
import sys
import io
import numpy as np
import pandas as pd
import requests
from astropy.table import Table

name = sys.argv[1]
D = "anomaly/data"
top = pd.read_csv(f"{D}/{name}_top200.csv")

# Gaia DR4 の基準元期(2017.5想定)→J2000 に固有運動で戻す（近傍星は数秒角動くため）
EPOCH = float(sys.argv[2]) if len(sys.argv) > 2 else 2017.5
sc = pd.read_parquet(f"{D}/{'lpv_rv' if name.startswith('lpv') else 'near100pc'}.parquet",
                     ).rename(columns=str.lower)[["source_id", "pmra", "pmdec"]]
top = top.merge(sc, on="source_id", how="left")
dt = EPOCH - 2000.0
cosd = np.cos(np.radians(top.dec))
top["ra2000"] = top.ra - (top.pmra.fillna(0) * dt / 3.6e6) / cosd
top["dec2000"] = top.dec - top.pmdec.fillna(0) * dt / 3.6e6

up = Table.from_pandas(top[["source_id", "ra2000", "dec2000"]].astype({"source_id": "int64"}))


def tap_upload(url, query):
    """TAP_UPLOAD で候補表を送り、サーバ側で位置照合"""
    buf = io.BytesIO()
    up.write(buf, format="votable")
    r = requests.post(f"{url}/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query,
                                               UPLOAD="cand,param:cand"),
                      files={"cand": ("cand.xml", buf.getvalue())}, timeout=300)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


# Gaia DR4 自身の非単独星(NSS)解に載っているか（＝連星としてGaiaがすでに解いた天体）
ids_txt = ",".join(str(int(i)) for i in top.source_id)
nss = set()
for tbl in ["nss_two_body_orbit", "nss_acceleration_astro", "nss_non_linear_spectro"]:
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
                                QUERY=f"select source_id from gaiadr4.{tbl} where source_id in ({ids_txt})"), timeout=120)
    r.raise_for_status()
    got = set(pd.read_csv(io.StringIO(r.text)).iloc[:, 0].astype("int64"))
    print(tbl, len(got))
    nss |= got
top["in_gaia_nss"] = top.source_id.astype("int64").isin(nss)

R = 3.0 / 3600
CDS_OK = True
try:
  sim = tap_upload("https://simbad.cds.unistra.fr/simbad/sim-tap", f"""
  select c.source_id, b.main_id, b.otype as main_type, b.nbref as simbad_nbref,
         distance(point('ICRS', c.ra2000, c.dec2000), point('ICRS', b.ra, b.dec))*3600 as simbad_sep
  from TAP_UPLOAD.cand as c join basic as b
  on 1 = contains(point('ICRS', b.ra, b.dec), circle('ICRS', c.ra2000, c.dec2000, {R}))""")
  sim = sim.sort_values("simbad_sep").drop_duplicates("source_id")
  vsx = tap_upload("https://tapvizier.cds.unistra.fr/TAPVizieR/tap", f"""
  select c.source_id, v.Name as vsx_Name, v.Type as vsx_Type, v.Period as vsx_Period,
         distance(point('ICRS', c.ra2000, c.dec2000), point('ICRS', v.RAJ2000, v.DEJ2000))*3600 as vsx_sep
  from TAP_UPLOAD.cand as c join "B/vsx/vsx" as v
  on 1 = contains(point('ICRS', v.RAJ2000, v.DEJ2000), circle('ICRS', c.ra2000, c.dec2000, {R}))""")
  vsx = vsx.sort_values("vsx_sep").drop_duplicates("source_id")
except Exception as e:  # CDS 停止時は照合なしで続行し、known_rank=unchecked にする
  print("CDS照合に失敗:", str(e)[:200])
  CDS_OK = False
  sim = pd.DataFrame(columns=["source_id", "main_id", "main_type", "simbad_nbref", "simbad_sep"])
  vsx = pd.DataFrame(columns=["source_id", "vsx_Name", "vsx_Type", "vsx_Period", "vsx_sep"])

out = top.merge(sim, on="source_id", how="left").merge(vsx, on="source_id", how="left")


def rank(r):
    if not CDS_OK:
        return "unchecked"
    if pd.isna(r.main_id) and pd.isna(r.get("vsx_Name")):
        return "new"
    if pd.isna(r.simbad_nbref) or r.simbad_nbref < 5:
        return "obscure"
    return "known"


out["known_rank"] = out.apply(rank, axis=1)
out.to_csv(f"{D}/{name}_top200_xm.csv", index=False)
print(out.known_rank.value_counts())
print(out.main_type.value_counts().head(15))
