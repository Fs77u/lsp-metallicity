"""Round 21 (PREREG21.md)."""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
import run_round2_apogee as ra
sys.path.insert(0, str(c.REPO / "audit"))
from auditlib.sample import base_cuts  # noqa: E402
rng = np.random.default_rng(2121)
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]


def ols(X, Y, nb=1000):
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]
    bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(nb))]
    return [float(b), float(np.std(bs, ddof=1)), int(len(Y))]


out = {}
# H44
G = pd.read_parquet(c.TH / "h03_sample.parquet")
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")[["source_id", "score_lpv"]].rename(columns={"score_lpv": "score_dr4"})
s = s.merge(L, on="source_id", how="left"); s = s[s.score_dr4 >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"}); A = A[~A.source_id.isin(G.source_id)].merge(ann, on="source_id", how="left").dropna(subset=["mh_gspspec_ann", "MKs"])
lab = np.unique(np.digitize(A.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
X = np.column_stack([pd.get_dummies(lab).to_numpy(float), A.y.astype(float)])
out["H44"] = {"dZ_ANN": ols(X, A.mh_gspspec_ann.to_numpy(float)), "dZ_ASPCAP same stars": ols(X, A.FE.to_numpy(float)), "n_lsp": int(A.y.sum())}
z = out["H44"]["dZ_ANN"]; out["H44"]["verdict"] = "REPLICATES" if z[0] / z[1] <= -2 else "not replicated"


def amp(D, gal):
    D = D.merge(ann, on="source_id", how="left").dropna(subset=["mh_gspspec_ann", "MKs", "col0", "lP", "lA", "FE_H"])
    lab = np.unique(np.digitize(D.MKs, np.arange(-12.0, -3.0, 0.25)), return_inverse=True)[1]
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float), D.col0, D.lP] + ([D.smc] if gal else []) + [D.lA])
    r = {"ANN": ols(X, D.mh_gspspec_ann.to_numpy(float)), "APOGEE-ANN": ols(X, (D.FE_H - D.mh_gspspec_ann).to_numpy(float)), "APOGEE": ols(X, D.FE_H.to_numpy(float))}
    a, d = r["ANN"], r["APOGEE-ANN"]
    r["verdict"] = ("BIAS (relative to ANN)" if (d[0] / d[1] <= -3 and abs(a[0]) < 2 * a[1]) else "REAL (both scales)" if (a[0] / a[1] <= -3 and abs(d[0]) < 2 * d[1]) else "mixed")
    return r


sys.argv = ["x", "/tmp/_r11e.json"]; q = runpy.run_path("run_round11.py")["q"]
out["H45 MC"] = amp(q.drop(columns=[k for k in ("mh_gspspec_ann",) if k in q]), True)
Af = ra.apogee(); Af["lA"] = np.log10(Af.Ap); Af["lP"] = np.log10(Af.P_puls); Af["FE_H"] = Af.FE
out["H46 APOGEE field"] = amp(Af, False)
json.dump(out, open("/mnt/project-files/lsp-gc/results/round21_results.json", "w"), indent=1, default=float)
for k, v in out.items(): print(k, v)
