"""Round 25 (PREREG25.md): LSP-amplitude dependence of metallicity among LSP stars, ASPCAP vs ANN."""
import json, sys
import numpy as np, pandas as pd
import common as c
import run_round2_apogee as ra
from gcfe import gc_fe
rng = np.random.default_rng(2525)
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]


def alsp(L):
    out = []
    for r in zip(L.model_phot_frequency, L.model_g_amplitude):
        f, g = c.arr(r[0]), c.arr(r[1]); m = min(len(f), len(g)); f, g = f[:m], g[:m]
        harm = np.zeros(m, bool)
        for i in range(m):
            for j in range(i):
                if not harm[j] and f[j] > 0 and abs(f[i] / f[j] - 2) < 2e-3: harm[i] = True; break
        k = np.where(~harm & (f > 0) & np.isfinite(g))[0]
        if len(k) == 0: out.append(np.nan); continue
        P, A = 1 / f[k], g[k]; ls = (A < 0.35) & (A < 1e-7 * P ** 2.5); out.append(float(A[ls].max()) if ls.any() else np.nan)
    return np.array(out)


L1 = pd.concat([pd.read_parquet(c.D / "lpv_bands.parquet"), pd.read_parquet(c.D / "apogee_lpv_bands.parquet")]).drop_duplicates("source_id")
AL = pd.DataFrame({"source_id": L1.source_id.to_numpy(), "Al": alsp(L1)})


def fit(D, ycol):
    D = D.dropna(subset=[ycol, "MKs", "col0", "lAl"])
    lab = np.unique(np.digitize(D.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float), D.col0, D.lAl]); Y = D[ycol].to_numpy(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]; bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
    return [float(b), float(np.std(bs, ddof=1)), int(len(Y))]


out = {}
A = ra.apogee()  # A_puls>0 only; LSP stars need not have A_puls>0, so rebuild from round-2 cuts without that restriction
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
import sys as _s; _s.path.insert(0, str(c.REPO / "audit")); from auditlib.sample import base_cuts  # noqa: E402
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
sc = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")[["source_id", "score_lpv"]].rename(columns={"score_lpv": "score_dr4"})
s = s.merge(sc, on="source_id", how="left"); s = s[s.score_dr4 >= 3]
A = base_cuts(s); A = A[~A.source_id.isin(pd.read_parquet(c.TH / "h03_sample.parquet").source_id)]
A["col0"] = A.phot_bp_mean_mag - A.phot_rp_mean_mag - 1.34 * A.AK_TARG.fillna(0) / 0.36
F = c.field(); F = F[np.isfinite(F.col0)]
for nm, D, fe in [("APOGEE", A, "FE_H"), ("DR19", F[F.sv == "DR19"], "FE"), ("GALAH", F[F.sv == "GALAH"], "FE")]:
    D = D[D.y == 1].merge(AL, on="source_id", how="left").merge(ann, on="source_id", how="left")
    D = D[D.Al > 0].copy(); D["lAl"] = np.log10(D.Al); D["dd"] = D[fe] - D.mh_gspspec_ann
    Dc = D.dropna(subset=["mh_gspspec_ann"])
    out[nm] = {"survey (all LSP stars)": fit(D, fe), "survey (same stars as ANN)": fit(Dc, fe), "ANN": fit(Dc, "mh_gspspec_ann"), "survey - ANN": fit(Dc, "dd")}
G = c.gc(score_min=1, mrp_max=99); G = G[np.isfinite(G.MKs) & np.isfinite(G.col0)].merge(AL.rename(columns={"Al": "Al2"}), on="source_id", how="left").merge(ann, on="source_id", how="left")
G = G[(G.lsp_dom.fillna(False).astype(bool)) & (G.Al2 > 0)].copy(); G["lAl"] = np.log10(G.Al2); G["lsp"] = 1.0
out["within GC ANN (LSP stars)"] = gc_fe(G, "mh_gspspec_ann", coef="lAl", names=["b_logALSP"], seed=25)
a = out["APOGEE"]; d, n_, f_ = a["survey - ANN"], a["ANN"], a["survey (same stars as ANN)"]; g = out["within GC ANN (LSP stars)"]["b_logALSP"]
out["verdict"] = ("ASPCAP EFFECT" if (d[0] / d[1] <= -3 and abs(n_[0]) < 2 * n_[1]) else
                  "REAL" if (n_[0] / n_[1] <= -3 and abs(n_[0] - f_[0]) < 2 * np.hypot(n_[1], f_[1]) and abs(g[0]) < 2 * g[1]) else "mixed")
json.dump(out, open("/mnt/project-files/lsp-gc/results/round25_results.json", "w"), indent=1, default=float)
for k, v in out.items(): print(k, v)
