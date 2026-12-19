"""PREREG21.md tests (cycle 17). Usage: python w21_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gu = {"__file__": str(here.with_name("u19_test.py"))}
exec(compile(here.with_name("u19_test.py").read_text().split("OUT = {")[0], "u19", "exec"), gu)
st, P = gu["st"], gu["P"]; Z = 3.42; RNG = np.random.default_rng(21)
from t_common import EDGES
def design(d, ctl):
    lab = np.unique(np.digitize(d.MKs, EDGES), return_inverse=True)[1]
    return np.column_stack([np.eye(lab.max() + 1)[lab]] + [d[c].to_numpy(float) for c in ctl])
def tsls(d, ycol, ctl, inst):
    W = design(d, ctl); z = d[inst].to_numpy(float); x = d.M.to_numpy(float); y = d[ycol].to_numpy(float)
    X1 = np.column_stack([W, z]); b1, *_ = np.linalg.lstsq(X1, x, rcond=None); xh = X1 @ b1
    rf = x - xh; bW, *_ = np.linalg.lstsq(W, x, rcond=None); rr = x - W @ bW
    F = (rr @ rr - rf @ rf) / (rf @ rf / (len(x) - X1.shape[1]))
    b2, *_ = np.linalg.lstsq(np.column_stack([W, xh]), y, rcond=None); return float(b2[-1]), float(F)
G = P["GALAH"].assign(FEG=lambda x: x.FE); res = {}
for nm, ycol, ctl, sel in (("W1_KW4", "E4", ["TEFF", "EXT"], lambda D: D[D.orich].dropna(subset=["E4"])), ("W2_lALSP", "lAl", [], lambda D: D[np.isfinite(D.A_LSP)])):
    d = sel(G).dropna(subset=["FEG", "M", *ctl]).reset_index(drop=True)
    b, F = tsls(d, ycol, ctl, "FEG"); bs = [tsls(d.iloc[RNG.integers(0, len(d), len(d))].reset_index(drop=True), ycol, ctl, "FEG")[0] for _ in range(300)]
    se = float(np.std(bs)); z = b / se
    res[nm] = {"n": int(len(d)), "F_first": F, "iv": b, "se": se, "z": z, "ols_xp": st.ols(d, ycol, ["M", *ctl], "M"),
               "verdict": ("SURVIVES" if z <= -Z else "not shown") if F > 10 else "weak instrument"}
per = {}
for k, D in P.items():
    d = D.dropna(subset=["RVSall", "M", "lA", "TEFF"]).assign(dX=lambda x: x.M - x.RVSall)
    per[k] = st.ols(d, "dX", ["TEFF", "RVSall", "lA"], "lA")
c = st.comb(list(per.values())); c["per_survey_z"] = {k: v["coef"] / v["se"] for k, v in per.items()}
res["W3"] = {"combined": c, "per_survey": per,
             "verdict": "XP READS LARGE-AMPLITUDE STARS LOWER THAN RVS" if c["sig"] <= -Z else ("no relative amplitude bias" if abs(c["sig"]) < 1 else "inconclusive")}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_w21.json").write_text(json.dumps(res, indent=1, default=float))
for nm in ("W1_KW4", "W2_lALSP"):
    r = res[nm]; print(nm, "n", r["n"], "F %.0f" % r["F_first"], "IV %+.3f ± %.3f z %+.1f" % (r["iv"], r["se"], r["z"]), "OLS-XP %+.3f" % r["ols_xp"]["coef"], r["verdict"])
print("W3 lA coef %+.4f ± %.4f z %+.1f" % (c["coef"], c["se"], c["sig"]), {k: round(v, 1) for k, v in c["per_survey_z"].items()}, res["W3"]["verdict"])
