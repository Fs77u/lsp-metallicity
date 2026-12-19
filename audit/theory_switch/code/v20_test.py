"""PREREG20.md tests (cycle 16): 2SLS, XP instrumented by calibrated GSP-Spec [M/H]. Usage: python v20_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gu = {"__file__": str(here.with_name("u19_test.py"))}
exec(compile(here.with_name("u19_test.py").read_text().split("OUT = {")[0], "u19", "exec"), gu)
st, P = gu["st"], gu["P"]; Z = 3.41; RNG = np.random.default_rng(20)
from t_common import EDGES
def design(d, ctl):
    lab = np.unique(np.digitize(d.MKs, EDGES), return_inverse=True)[1]
    return np.column_stack([np.eye(lab.max() + 1)[lab]] + [d[c].to_numpy(float) for c in ctl])
def tsls(d, ycol, ctl):
    W = design(d, ctl); z = d.RVSall.to_numpy(float); x = d.M.to_numpy(float); y = d[ycol].to_numpy(float)
    X1 = np.column_stack([W, z]); b1, *_ = np.linalg.lstsq(X1, x, rcond=None); xh = X1 @ b1
    # first-stage F for the instrument
    r_full = x - xh; bW, *_ = np.linalg.lstsq(W, x, rcond=None); r_red = x - W @ bW
    F = ((r_red @ r_red - r_full @ r_full) / 1) / (r_full @ r_full / (len(x) - X1.shape[1]))
    X2 = np.column_stack([W, xh]); b2, *_ = np.linalg.lstsq(X2, y, rcond=None)
    return float(b2[-1]), float(F)
OUT = {"V1_KW4": ("E4", ["TEFF", "EXT"], lambda D: D[D.orich].dropna(subset=["E4"])),
       "V2_lALSP": ("lAl", [], lambda D: D[np.isfinite(D.A_LSP)]),
       "V3_lApuls": ("lAp", [], lambda D: D.assign(lAp=np.log10(D.Ap.where(D.Ap > 0))).dropna(subset=["lAp"]))}
res = {}
for yn, (ycol, ctl, sel) in OUT.items():
    per = {}
    for k, D in P.items():
        d = sel(D).dropna(subset=["RVSall", "M", *ctl]).reset_index(drop=True)
        b, F = tsls(d, ycol, ctl)
        bs = [tsls(d.iloc[RNG.integers(0, len(d), len(d))].reset_index(drop=True), ycol, ctl)[0] for _ in range(300)]
        ols = st.ols(d, ycol, ["M", *ctl], "M")
        per[k] = {"n": int(len(d)), "F_first": F, "iv": {"coef": b, "se": float(np.std(bs))}, "ols_xp": ols, "used": bool(F > 10)}
    use = [k for k in per if per[k]["used"]]
    c = st.comb([per[k]["iv"] for k in use]); c["per_survey_z"] = {k: per[k]["iv"]["coef"] / per[k]["iv"]["se"] for k in per}
    co = st.comb([per[k]["ols_xp"] for k in use])
    v = "SURVIVES (bias-cancelled)" if c["sig"] <= -Z else ("GONE" if abs(c["sig"]) < 1 else "inconclusive")
    res[yn] = {"per_survey": per, "combined_iv": c, "combined_ols_xp": co, "ratio": c["coef"] / co["coef"], "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_v20.json").write_text(json.dumps(res, indent=1, default=float))
for yn, r in res.items():
    c = r["combined_iv"]
    print("%-9s IV %+.3f±%.3f z%+.1f per %s | OLS-XP %+.3f | ratio %.2f | F %s | %s" % (yn, c["coef"], c["se"], c["sig"], {k: round(v, 1) for k, v in c["per_survey_z"].items()},
          r["combined_ols_xp"]["coef"], r["ratio"], {k: round(v["F_first"]) for k, v in r["per_survey"].items()}, r["verdict"]))
