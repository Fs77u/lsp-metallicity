"""Round 13 (PREREG13.md). Usage: python run_round13.py OUT.json"""
import json, sys, runpy
OUT = sys.argv[1] if len(sys.argv) > 1 else "/mnt/project-files/lsp-gc/results/round13_results.json"
import numpy as np, pandas as pd
import common as c
import run_round2_apogee as ra
rng = np.random.default_rng(1313)
gs = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec"]]


def fit(dd, y, extra=(), galdummy=False, nb=1000):
    dd = dd.dropna(subset=[y, "MKs", "col0", "lP", "lA", *extra])
    lab = np.unique(np.digitize(dd.MKs, np.arange(-12.0, -3.0, 0.25)), return_inverse=True)[1]
    cols = [pd.get_dummies(lab).to_numpy(float), dd.col0, dd.lP] + [dd[k] for k in extra] + ([dd.smc] if galdummy else []) + [dd.lA]
    X = np.column_stack(cols); Y = dd[y].to_numpy(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]
    bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(nb))]
    se = float(np.std(bs, ddof=1)); return {"n": int(len(Y)), "b": float(b), "se": se, "z": float(b / se)}


# samples
A = ra.apogee(); A["lA"] = np.log10(A.Ap); A["lP"] = np.log10(A.P_puls); A["FE_H"] = A.FE
sys.argv = ["x", "/tmp/_r11b.json"]; g11 = runpy.run_path("run_round11.py"); M = g11["q"].copy()
F = c.field(); F = F[(F.Ap > 0) & np.isfinite(F.col0)].copy(); F["lA"] = np.log10(F.Ap); F["lP"] = np.log10(F.P_puls)
out = {"samples": {"APOGEE field": int(len(A)), "MC": int(len(M)), "field GALAH+DR19": int(len(F))}}
# H30 elements
EL = {"Fe": ("FE_H", None), "Mg": ("MG_FE", "MG_FE_FLAG"), "Si": ("SI_FE", "SI_FE_FLAG"), "Ca": ("CA_FE", "CA_FE_FLAG"), "O": ("O_FE", "O_FE_FLAG"), "C": ("C_FE", "C_FE_FLAG")}
h30 = {}
for nm, (D, gd) in {"field": (A, False), "MC": (M, True)}.items():
    r = {}
    for el, (col, fl) in EL.items():
        d = D.copy()
        if el == "Fe":
            d["y"] = d.FE_H
        else:
            d["y"] = np.where(d[fl] == 0, d[col] + d.FE_H, np.nan)
        r[el] = fit(d, "y", galdummy=gd)
    r["M_H"] = fit(D, "M_H", galdummy=gd); r["ALPHA_M"] = fit(D, "ALPHA_M", galdummy=gd)
    r["ratios_to_Fe"] = {el: r[el]["b"] / r["Fe"]["b"] for el in ("Mg", "Si", "Ca", "O", "C")}
    h30[nm] = r
glob = all(all(0.5 <= h30[s]["ratios_to_Fe"][e] <= 1.5 for e in ("Mg", "Si", "Ca", "O")) for s in ("field", "MC"))
fes = all(sum(abs(h30[s]["ratios_to_Fe"][e]) < 0.5 for e in ("Mg", "Si", "Ca", "O")) >= 3 for s in ("field", "MC"))
h30["verdict"] = "GLOBAL" if glob else ("FE-SPECIFIC" if fes else "mixed"); out["H30"] = h30
# H30b
h = {}
for nm, (D, gd) in {"field": (A, False), "MC": (M, True)}.items():
    h[nm] = {"TEFF": fit(D, "TEFF", galdummy=gd), "LOGG": fit(D, "LOGG", galdummy=gd), "b_Fe": fit(D, "FE_H", galdummy=gd),
             "b_Fe_with_TEFF_LOGG": fit(D, "FE_H", extra=("TEFF", "LOGG"), galdummy=gd)}
    h[nm]["shrink"] = 1 - h[nm]["b_Fe_with_TEFF_LOGG"]["b"] / h[nm]["b_Fe"]["b"]
h["TEFF prediction met"] = bool(all(h[s]["TEFF"]["z"] <= -3 for s in ("field", "MC")))
h["mediation"] = "Teff/logg-mediated" if all(h[s]["shrink"] >= 0.5 for s in ("field", "MC")) else "not mediated"
h["microturbulence"] = "not computed (no column in available APOGEE table)"; h["astroNN"] = "not computed (abundances not available locally)"
out["H30b"] = h
# H31
v = pd.read_csv(c.REPO / "results/stage5_visits/visits_with_brightness.csv.gz")
# DEVIATION (forced, recorded): the visit table has no amplitude for control stars, and for LSP stars 'amp' is the LSP
# amplitude. A_puls (DR4 Fourier, as everywhere else in this study) is attached via APOGEE_ID -> source_id; V31a is run
# with A_puls for both groups, and additionally with the table's LSP amplitude for LSP stars.
s4 = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")[["APOGEE_ID", "source_id"]].drop_duplicates("APOGEE_ID")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
Bv = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)],
                  columns=["Ap", "a1", "a2", "a3", "a4"]); Bv["source_id"] = L.source_id.to_numpy()
v = v.merge(s4, on="APOGEE_ID", how="left").merge(Bv[["source_id", "Ap"]], on="source_id", how="left")
v["amp_lsp"] = v.amp; v["amp"] = v.Ap
st = v.groupby(["APOGEE_ID", "grp"]).agg(n=("mh_v", "size"), s=("mh_v", "std"), amp=("amp", "first")).reset_index()
st = st[(st.n >= 4) & (st.s > 0) & (st.amp > 0)]
h31 = {}
for gname in ("lsp", "ctl"):
    d = st[st.grp == gname]; X = np.column_stack([np.ones(len(d)), np.log10(d.amp), np.log10(d.n)]); Y = np.log10(d.s.to_numpy())
    b = np.linalg.lstsq(X, Y, rcond=None)[0][1]
    bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
    h31[gname] = {"n_stars": int(len(d)), "b": float(b), "se": float(np.std(bs, ddof=1))}
st2 = v.groupby(["APOGEE_ID", "grp"]).agg(n=("mh_v", "size"), s=("mh_v", "std"), amp=("amp_lsp", "first")).reset_index()
d = st2[(st2.grp == "lsp") & (st2.n >= 4) & (st2.s > 0) & (st2.amp > 0)]
X = np.column_stack([np.ones(len(d)), np.log10(d.amp), np.log10(d.n)]); Y = np.log10(d.s.to_numpy())
b = np.linalg.lstsq(X, Y, rcond=None)[0][1]
bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
h31["lsp, LSP amplitude (secondary)"] = {"n_stars": int(len(d)), "b": float(b), "se": float(np.std(bs, ddof=1))}
vt = json.load(open(c.REPO / "results/stage5_visits/visit_test.json"))
bfe = abs(h["field"]["b_Fe"]["b"])
h31["V31b"] = {"D_dominant": vt["lsp"]["D"]["D"], "D_lsp": vt["lsp"]["D_lsp"]["D"], "|b_Fe| field": bfe,
               "verdict": "phase NOT the cause" if max(abs(vt["lsp"]["D"]["D"]), abs(vt["lsp"]["D_lsp"]["D"])) < 0.2 * bfe else "phase could matter"}
h31["V31a verdict"] = "SUPPORTED" if all(h31[g]["b"] / h31[g]["se"] >= 3 for g in ("lsp", "ctl")) else "not as predicted"
out["H31"] = h31
# H32
h32 = {}
for nm, D, gd, fecol in [("APOGEE DR17 field", A, False, "FE_H"), ("DR19", F[F.sv == "DR19"], False, "FE"), ("MC DR17", M, True, "FE_H"), ("GALAH (control)", F[F.sv == "GALAH"], False, "FE")]:
    d = D.drop(columns=[k for k in ("mh_gspspec",) if k in D]).merge(gs, on="source_id", how="left"); d["dd"] = d[fecol] - d.mh_gspspec
    h32[nm] = fit(d, "dd", galdummy=gd)
p, r_, ctl = h32["APOGEE DR17 field"], h32["DR19"], h32["GALAH (control)"]
h32["predictions met"] = bool(p["b"] <= -0.2 and r_["b"] <= -0.15 and p["z"] <= -3 and r_["z"] <= -3 and abs(ctl["b"]) < 0.1)
h32["DISCOVERY"] = bool(p["z"] <= -3.13 and r_["z"] <= -2 and abs(ctl["b"]) < 0.1)
out["H32"] = h32
json.dump(out, open(OUT, "w"), indent=1, default=float)
def sh(r): return f"{r['b']:+.3f}±{r['se']:.3f} (n={r['n']})"
for s in ("field", "MC"):
    print("H30", s, {k: sh(v) for k, v in h30[s].items() if isinstance(v, dict) and "b" in v}, {k: round(x, 2) for k, x in h30[s]["ratios_to_Fe"].items()})
print("H30 verdict", h30["verdict"])
for s in ("field", "MC"): print("H30b", s, {k: sh(v) for k, v in h[s].items() if isinstance(v, dict)}, "shrink", round(h[s]["shrink"], 2))
print("H30b", h["TEFF prediction met"], h["mediation"]); print("H31", json.dumps(h31, default=float))
for k, v in h32.items(): print("H32", k, sh(v) if isinstance(v, dict) else v)
