"""Round 14 (PREREG14.md): LSP-minus-nonLSP metallicity difference on survey vs GSP-Spec scales (metallicity as y)."""
import json, sys
import numpy as np, pandas as pd
import common as c
sys.path.insert(0, str(c.REPO / "audit"))
from auditlib.sample import base_cuts  # noqa: E402
rng = np.random.default_rng(1414)
gs = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec"]]
G = pd.read_parquet(c.TH / "h03_sample.parquet")
N = pd.read_parquet(c.TH / "dr19_new_noflag_with_aspcap.parquet"); N["source_id"] = N.sid; N = N[~N.source_id.isin(G.source_id)]
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
B = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)],
                 columns=["Ap", "a1", "a2", "a3", "a4"]); B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy()
s = s.merge(B[["source_id", "Ap", "score_dr4"]], on="source_id", how="left"); s = s[s.score_dr4 >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"}); A = A[~A.source_id.isin(G.source_id)]
Bf = c.bands()[["source_id", "Ap"]]
G = G.merge(Bf, on="source_id", how="left"); N = N.merge(Bf, on="source_id", how="left")


def dz(d, with_a):
    d = d.dropna(subset=["FE", "mh_gspspec", "MKs", "y"]).copy()
    if with_a:
        d = d[d.Ap > 0]
    d["dd"] = d.FE - d.mh_gspspec
    lab = np.unique(np.digitize(d.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float)] + ([np.log10(d.Ap)] if with_a else []) + [d.y.astype(float)])
    Y = np.column_stack([d.FE, d.mh_gspspec, d.dd]).astype(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]
    bs = np.array([np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(d), len(d)) for _ in range(1000))])
    se = bs.std(axis=0, ddof=1)
    return {"n": int(len(d)), "n_lsp": int(d.y.sum()), "dZ_survey": [float(b[0]), float(se[0])], "dZ_gsp": [float(b[1]), float(se[1])], "dZ_diff": [float(b[2]), float(se[2])]}


def verdict(r):
    g, dd = r["dZ_gsp"], r["dZ_diff"]
    if dd[0] <= -0.03 and dd[0] / dd[1] <= -2 and abs(g[0]) < 2 * g[1]: return "bias explains the signal"
    if g[0] / g[1] <= -2 and abs(dd[0]) < 2 * dd[1]: return "signal is not a relative survey bias"
    return "grey"


out = {}
for nm, D in [("APOGEE", A), ("DR19", N), ("GALAH", G)]:
    D = D.merge(gs, on="source_id", how="left")
    out[nm] = {"V34a": dz(D, False), "V34b +logA_puls": dz(D, True)}; out[nm]["verdict"] = verdict(out[nm]["V34a"])
comb = {}
for k in ("dZ_survey", "dZ_gsp", "dZ_diff"):
    v = [out[n]["V34a"][k] for n in ("APOGEE", "DR19", "GALAH")]; w = np.array([1 / x[1] ** 2 for x in v]); m = float(sum(wi * x[0] for wi, x in zip(w, v)) / w.sum())
    comb[k] = [m, float(w.sum() ** -0.5)]
out["combined"] = comb; out["combined verdict"] = verdict(comb)
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
for n in ("APOGEE", "DR19", "GALAH"):
    for k in ("V34a", "V34b +logA_puls"):
        r = out[n][k]; print(n, k, r["n"], {q: f"{r[q][0]:+.3f}±{r[q][1]:.3f}" for q in ("dZ_survey", "dZ_gsp", "dZ_diff")})
    print("  ->", out[n]["verdict"])
print("combined", {k: f"{v[0]:+.3f}±{v[1]:.3f}" for k, v in comb.items()}, out["combined verdict"])
