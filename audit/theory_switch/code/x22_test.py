"""PREREG22.md tests (cycle 18): untouched Gaia-only O-rich LPVs with strict RVS [M/H]. Usage: python x22_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gh = {"__file__": str(here.with_name("h4_test.py"))}; exec(compile(here.with_name("h4_test.py").read_text().split("def run(met):")[0], "h4", "exec"), gh)
st, comps, SV = gh["st"], gh["comps"], gh["SV"]; inp = Path(argv[2]); Z = 3.43
used = set()
for k, D in SV.items():
    for c in ("source_id", "sid"):
        if c in D:
            used |= set(D[c].dropna().astype(np.int64))
G = pd.read_parquet(inp / "gaiaonly_rvs.parquet")
G = G[~G.source_id.astype(np.int64).isin(used)].copy()
G["w4ok"] = G.w_ph_qual.astype(str).str[3:4].isin(["A", "B"]) & (G.cc_flags.astype(str).str[3:4] == "0")
G["MKs"] = G.ks_m + 5 * np.log10(G.parallax / 100.0)
G = G[G.ks_m.notna() & (G.MKs < -4.5)]
C = pd.DataFrame([comps(f, a, r) for f, a, r in zip(G.model_phot_frequency, G.model_g_amplitude, G.model_rv_amplitude)], index=G.index)
G = pd.concat([G, C], axis=1)
G["M"] = G.mh_gspspec_calib; G["TEFF"] = G.teff_gspspec_calib
G["E4"] = (G.ks_m - G.w4mpro).where(G.w4ok); G["lAl"] = np.log10(G.A_LSP); G["lAp"] = np.log10(G.A_puls.where(G.A_puls > 0))
def tests(D):
    return {"X1": st.ols(D.dropna(subset=["E4", "TEFF"]), "E4", ["M", "TEFF"], "M"),
            "X2": st.ols(D[np.isfinite(D.A_LSP)], "lAl", ["M"], "M"),
            "X3": st.ols(D.dropna(subset=["lAp"]), "lAp", ["M"], "M")}
R = {"n_after_exclusion": int(len(G)), "all": tests(G), "half_l_0_180": tests(G[G.l < 180]), "half_l_180_360": tests(G[G.l >= 180])}
vd = lambda r: "REPLICATED IN AN UNTOUCHED SAMPLE" if r["coef"] / r["se"] <= -Z else ("NOT REPLICATED" if abs(r["coef"] / r["se"]) < 1 else "inconclusive")  # noqa
R["verdicts"] = {k: vd(R["all"][k]) for k in ("X1", "X2", "X3")}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_x22.json").write_text(json.dumps(R, indent=1, default=float))
print("n", R["n_after_exclusion"], "excluded as used", len(used))
for part in ("all", "half_l_0_180", "half_l_180_360"):
    print(part, {k: "%+.3f±%.3f z%+.1f n%d" % (v["coef"], v["se"], v["coef"] / v["se"], v["n"]) for k, v in R[part].items()})
print(R["verdicts"])
