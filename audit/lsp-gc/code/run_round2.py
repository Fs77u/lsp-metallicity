"""Round 2 (PREREG2.md): V11-V14 and the APOGEE replication. Usage: python run_round2.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from stats import slope, field_slope, verdict, labels
sys.path.insert(0, str(c.REPO / "audit"))
from auditlib.sample import base_cuts  # noqa: E402

G0 = c.gc(); G = G0[(G0.Ap > 0) & np.isfinite(G0.MKs)].copy()
F0 = c.field(); F = F0[F0.Ap > 0].copy()
for D in (G, F): D["lP"] = np.log10(D.P_puls)
GK = dict(y="Ap", lum="MKs", kind="gc_free"); FK = dict(y="Ap", lum="MKs", kind="f_ks")


def comp(name, g, f, gvar, fvar):
    gb, fb = slope(g, **GK), field_slope(f, **FK); gv, fv = slope(g, **gvar), field_slope(f, **fvar)
    Db = gb["slope"] - fb["comb"]["slope"]; Dv = gv["slope"] - fv["comb"]["slope"]
    sv = float(np.hypot(gv["se"], fv["comb"]["se"])); R = 1 - Dv / Db
    return {"base": {"gc": gb, "field": fb, "Delta": [Db, float(np.hypot(gb["se"], fb["comb"]["se"]))]},
            "variant": {"gc": gv, "field": fv, "Delta": [Dv, sv]}, "R": float(R), "verdict": verdict(R, Dv, sv)}


V = {}
gc_, fc_ = G[np.isfinite(G.col0)], F[np.isfinite(F.col0)]
V["V11 K bins + colour"] = comp("V11", gc_, fc_, dict(GK, covs=("col0",)), dict(FK, covs=("col0",)))
gp, fp = G[np.isfinite(G.lP)], F[np.isfinite(F.lP)]
V["V12 K bins + log P"] = comp("V12", gp, fp, dict(GK, covs=("lP",)), dict(FK, covs=("lP",)))
V["V12 descriptive: dlogP/d[Fe/H]"] = {"gc": slope(gp, **dict(GK, y="P_puls")), "field": field_slope(fp, **dict(FK, y="P_puls"))}
V["V14 GC [Fe/H]<=-0.8"] = {"gc": slope(G[G.FE <= -0.8], **GK)}
g14 = V["V14 GC [Fe/H]<=-0.8"]["gc"]
V["V14 GC [Fe/H]<=-0.8"]["verdict"] = "SUPPORTED (leverage)" if g14["slope"] <= 0 else ("REFUTED" if g14["slope"] / g14["se"] >= 2 else "grey")

# APOGEE
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
out = [c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)]
B = pd.DataFrame(out, columns=["Ap", "Ap_rp", "Ap_bp", "Ap_rv", "P_puls"]); B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy()
s = s.merge(B, on="source_id", how="left"); s = s[s.score_dr4 >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
gal = pd.read_parquet(c.TH / "h03_sample.parquet").source_id
n_all = len(A); A = A[~A.source_id.isin(gal)]
A = A[np.isfinite(A.Ap) & (A.Ap > 0)].copy(); A["grp"] = A.source_id
A["age"] = A.nn_age_lowess_correct; A["lage"] = np.log10(A.age.where(A.age > 0))
res_a = {"n_base_cuts": int(n_all), "n_after_GALAH_dedup_Ap>0": int(len(A))}
res_a["V13a APOGEE slope (replication of field sign)"] = slope(A, **FK)
a13 = res_a["V13a APOGEE slope (replication of field sign)"]
res_a["V13a verdict"] = "REPLICATED" if a13["slope"] / a13["se"] <= -3 else "NOT REPLICATED"
Aa = A[np.isfinite(A.lage)]
b0, b1 = slope(Aa, **FK), slope(Aa, **dict(FK, covs=("lage",)))
res_a["V13b + log age"] = {"base_same_stars": b0, "with_log_age": b1, "rise": b1["slope"] - b0["slope"]}
ca = b1["coef_lage"]
res_a["V13b verdict"] = ("SUPPORTS H13" if (b1["slope"] - b0["slope"] >= 0.1 and ca[0] / ca[1] >= 2) else
                         "REFUTED" if (ca[0] <= 0 or b1["slope"] - b0["slope"] < 0.05) else "grey")
old = Aa[Aa.age > 8]
res_a["V13c old stars (age>8 Gyr)"] = slope(old, **FK)
o = res_a["V13c old stars (age>8 Gyr)"]
res_a["V13c verdict"] = "SUPPORTS H13" if o["slope"] >= 0 else ("REFUTED" if o["slope"] / o["se"] <= -2 else "grey")
res_a["descriptive: age range"] = [float(np.nanpercentile(A.age, q)) for q in (5, 50, 95)]
res_a["descriptive: r(lage, FE)"] = float(np.corrcoef(Aa.lage, Aa.FE)[0, 1])
V["APOGEE"] = res_a
json.dump(V, open(sys.argv[1], "w"), indent=1, default=float)
for k, v in V.items():
    if "R" in v:
        print(f"{k:28s} R={v['R']:+.2f} gc {v['base']['gc']['slope']:+.3f}->{v['variant']['gc']['slope']:+.3f}±{v['variant']['gc']['se']:.3f}  field {v['base']['field']['comb']['slope']:+.3f}->{v['variant']['field']['comb']['slope']:+.3f}  D={v['variant']['Delta'][0]:+.2f}±{v['variant']['Delta'][1]:.2f} {v['verdict']}")
    else:
        print(k, json.dumps(v, default=float)[:900])
