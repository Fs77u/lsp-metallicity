"""副産物チェック: LSP 星は非LSP星より中間赤外超過(Ks−W3)が大きいか（Wood & Nicholls 2009 の再確認）
同じ「短い方の周期(脈動)」と色の星どうしで比べる。RV付きLPV全体×AllWISE。
出力: anomaly/data/ir_lsp_vs_non.csv（周期ビンごとの中央値差）
"""
import io
import os
import sys
import numpy as np
import pandas as pd
import requests
from astropy.table import Table

sys.path.insert(0, os.path.dirname(__file__))
from lpvlib import lpv_periods  # noqa: E402

D = "anomaly/data"
df = pd.read_parquet(f"{D}/lpv_rv.parquet").rename(columns=str.lower)
df = pd.concat([df, lpv_periods(df)], axis=1)
df = df[(df.phot_g_mean_mag >= 6)].copy()
df["is_lsp"] = ((df.n_indep >= 2) & (df.ampG_long < 0.35) & (df.ampG_long < 1e-7 * df.P_long ** 2.5)
                & (df.ratio_long_short >= 3) & (df.P_long < df.time_duration_g_fov / 1.5))

cache = f"{D}/lpv_allwise.csv.gz"
if os.path.exists(cache):
    W = pd.read_csv(cache)
else:
    dt = 7.0
    up = df[["source_id", "ra", "dec", "pmra", "pmdec"]].copy()
    up["ra_w"] = up.ra - up.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(up.dec))
    up["dec_w"] = up.dec - up.pmdec.fillna(0) * dt / 3.6e6
    q = """select c.source_id, c.ra_w, c.dec_w, w.ra as ra_wise, w.dec as dec_wise, w.w1mpro, w.w3mpro, w.w3sigmpro,
           w.k_m_2mass, w.j_m_2mass, w.cc_flags
    from TAP_UPLOAD.cand as c, allwise_p3as_psd as w
    where contains(point('ICRS', w.ra, w.dec), circle('ICRS', c.ra_w, c.dec_w, 0.000833)) = 1"""
    parts = []
    for k in range(0, len(up), 5000):
        buf = io.BytesIO()
        Table.from_pandas(up.iloc[k:k + 5000][["source_id", "ra_w", "dec_w"]].astype({"source_id": "int64"})).write(
            buf, format="votable")
        r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync",
                          data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, UPLOAD="cand,param:cand"),
                          files={"cand": ("cand.xml", buf.getvalue())}, timeout=900)
        r.raise_for_status()
        parts.append(pd.read_csv(io.StringIO(r.text)))
        print("AllWISE", k, flush=True)
    W = pd.concat(parts)
    W["sep"] = np.hypot((W.ra_wise - W.ra_w) * np.cos(np.radians(W.dec_w)), W.dec_wise - W.dec_w) * 3600
    W = W.sort_values("sep").drop_duplicates("source_id")
    W.to_csv(cache, index=False)

df = df.merge(W, on="source_id", how="inner")
good = (df.cc_flags.astype(str).str[2] == "0") & df.w3sigmpro.notna() & (df.w1mpro > 4.5)
df = df[good]
df["Ks_W3"] = df.k_m_2mass - df.w3mpro
df["logPs"] = np.log10(np.where(df.n_indep >= 2, df.P_short, df.P_main))
df["pbin"] = pd.cut(df.logPs, np.arange(1.0, 2.8, 0.2))
df["cbin"] = pd.cut(df.bp_rp, [0, 2.5, 3.5, 4.5, 9])
g = df.groupby(["pbin", "cbin"], observed=True)
rows = []
for (pb, cb), d in g:
    a, b = d[d.is_lsp].Ks_W3, d[~d.is_lsp].Ks_W3
    if len(a) >= 30 and len(b) >= 30:
        rows.append(dict(logP_short=str(pb), bp_rp=str(cb), n_lsp=len(a), n_non=len(b),
                         med_lsp=a.median(), med_non=b.median(), diff=a.median() - b.median()))
out = pd.DataFrame(rows)
out.to_csv(f"{D}/ir_lsp_vs_non.csv", index=False)
print(out.round(3).to_string())
w = out.n_lsp * out.n_non / (out.n_lsp + out.n_non)
print("加重平均の差 (LSP − 非LSP) Ks−W3 =", round(np.average(out["diff"], weights=w), 3), "mag",
      "  正のビン", (out["diff"] > 0).sum(), "/", len(out))
