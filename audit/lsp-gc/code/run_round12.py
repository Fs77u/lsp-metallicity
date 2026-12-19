"""Round 12 (PREREG12.md): v4 LSP-dominance beta with survey vs GSP-Spec metallicities. Usage: python run_round12.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
sys.path.insert(0, str(c.REPO / "audit" / "referee5")); sys.path.insert(0, str(c.REPO / "audit"))
from t_common import beta, ivw  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
rng = np.random.default_rng(12)
gs = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec"]]
G = pd.read_parquet(c.TH / "h03_sample.parquet")
N = pd.read_parquet(c.TH / "dr19_new_noflag_with_aspcap.parquet"); N["source_id"] = N.sid; N = N[~N.source_id.isin(G.source_id)]
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")[["source_id", "score_lpv"]].rename(columns={"score_lpv": "score_dr4"})
s = s.merge(L, on="source_id", how="left"); s = s[s.score_dr4 >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"}); A = A[~A.source_id.isin(G.source_id)]
out = {}
for k, D in [("GALAH", G), ("DR19", N), ("APOGEE", A)]:
    D = D.merge(gs, on="source_id", how="left"); D = D[np.isfinite(D.FE) & np.isfinite(D.mh_gspspec) & np.isfinite(D.MKs)].copy()
    b0 = beta(D); D2 = D.assign(FE=D.mh_gspspec); b1 = beta(D2)
    diffs = []
    for _ in range(300):
        i = rng.integers(0, len(D), len(D)); Di = D.iloc[i]
        diffs.append(beta(Di.assign(FE=Di.mh_gspspec))["beta"] - beta(Di)["beta"])
    diffs = np.array(diffs); diffs = diffs[np.isfinite(diffs)]
    out[k] = {"n": int(len(D)), "beta_survey": b0, "beta_gspspec": b1, "diff": float(b1["beta"] - b0["beta"]), "se_diff": float(diffs.std(ddof=1)),
              "r(FE, gspspec)": float(np.corrcoef(D.FE, D.mh_gspspec)[0, 1])}
out["combined"] = {"survey": ivw([out[k]["beta_survey"] for k in ("GALAH", "DR19", "APOGEE")]), "gspspec": ivw([out[k]["beta_gspspec"] for k in ("GALAH", "DR19", "APOGEE")])}
dc = out["combined"]["gspspec"]["beta"] - out["combined"]["survey"]["beta"]
w = [1 / out[k]["se_diff"] ** 2 for k in ("DR19", "APOGEE")]; dd = [out[k]["diff"] for k in ("DR19", "APOGEE")]
dH = float(np.dot(w, dd) / sum(w)); sH = float(sum(w) ** -0.5)
out["DR19+APOGEE diff"] = [dH, sH, dH / sH]; out["combined diff"] = float(dc)
real = all(abs(out[k]["diff"]) < out[k]["se_diff"] for k in ("GALAH", "DR19", "APOGEE"))
out["verdict"] = "SUPPORTED" if (dc >= 0.15 and dH / sH >= 2) else ("real effect favoured" if real else "grey")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
for k in ("GALAH", "DR19", "APOGEE"):
    r = out[k]; print(k, r["n"], "survey %.2f±%.2f  gsp %.2f±%.2f  diff %.2f±%.2f r=%.2f" % (r["beta_survey"]["beta"], r["beta_survey"]["se"], r["beta_gspspec"]["beta"], r["beta_gspspec"]["se"], r["diff"], r["se_diff"], r["r(FE, gspspec)"]))
print("combined", {k: (round(v["beta"], 3), round(v["se"], 3)) for k, v in out["combined"].items()}, "DR19+APOGEE diff", out["DR19+APOGEE diff"], out["verdict"])
