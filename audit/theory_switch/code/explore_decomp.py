"""EXPLORATORY (not pre-registered): does (gamma - delta) per regime reproduce the sign of the v4 dominance slopes?
gamma = d log A_LSP / d[Fe/H] (has_LSP stars), delta = d log A_puls / d[Fe/H] (same regime). Bootstrap over stars.
Usage: python explore_decomp.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np
argv = list(sys.argv); sys.argv = [argv[0], argv[1], "x", "x"]
import importlib.util
spec = importlib.util.spec_from_file_location("st", str(Path(__file__).with_name("switch_test.py")))
st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st); sys.argv = argv
from t_common import beta  # noqa: E402
S_all, _ = st.load_main(argv[2]); rng = np.random.default_rng(7); out = {}
for k in ("GALAH", "DR19_noflag"):
    R = st.regimes(S_all[k]); out[k] = {}
    for r in ("W", "S"):
        d = R[r].dropna(subset=["FE", "MKs"]).assign(lAp=lambda x: np.log10(x.Ap)); d = d.assign(lAl=np.log10(d.Al.where(d.hasL)))
        def one(dd):
            g = st.ols(dd[dd.hasL], "lAl", ["FE"], "FE")["coef"]; de = st.ols(dd, "lAp", ["FE"], "FE")["coef"]; return g, de
        g0, d0 = one(d); bs = []
        for _ in range(300):
            bs.append(one(d.iloc[rng.integers(0, len(d), len(d))]))
        bs = np.array(bs); diffs = bs[:, 0] - bs[:, 1]
        out[k][r] = {"gamma": g0, "delta": d0, "gamma_minus_delta": g0 - d0, "se": float(np.nanstd(diffs)),
                     "dominance_beta_same_stars": beta(d)}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "explore_decomp.json").write_text(json.dumps(out, indent=1, default=float))
for k, v in out.items():
    for r, x in v.items():
        print(k, r, "gamma %.3f delta %.3f g-d %.3f +- %.3f | dominance beta %.2f +- %.2f" % (x["gamma"], x["delta"], x["gamma_minus_delta"], x["se"], x["dominance_beta_same_stars"]["beta"], x["dominance_beta_same_stars"]["se"]))
