"""EXPLORATORY (not pre-registered): is the threshold-free interaction kappa, and the positive LSP-incidence slope in strong
pulsators (P3), also what detection masking alone produces?
(a) kappa under the no-switch W latent model (same simulation recipe as S1, applied to all A_puls>0 stars), 300 reps.
(b) P3 in S with log10 A_puls added as a covariate (the detection threshold depends on A_puls).
Usage: python explore_masking.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np
argv = list(sys.argv); sys.argv = [argv[0], argv[1], "x", "x"]
import importlib.util
spec = importlib.util.spec_from_file_location("st", str(Path(__file__).with_name("switch_test.py")))
st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st); sys.argv = argv
from t_common import beta, EDGES  # noqa: E402
S_all, _ = st.load_main(argv[2]); prim = ["GALAH", "DR19_noflag"]
tfun, _ = st.threshold_fn([S_all[k] for k in prim]); rng = np.random.default_rng(11); out = {}
for k in prim:
    R = st.regimes(S_all[k]); W = R["W"].assign(lAl=lambda x: np.log10(x.Al.where(x.hasL)))
    m = st.trunc_fit(W[W.hasL], tfun)
    A = R["Apos"].dropna(subset=["MKs", "FE"]).copy(); A["lAp"] = np.log10(A.Ap)
    bidx = np.digitize(A.MKs, EDGES); am = np.mean(list(m["a"].values()))
    mu = np.array([m["a"].get(int(b), am) for b in bidx]) + m["g"] * A.FE.to_numpy(); t = tfun(A.Ap.to_numpy())
    ks = []
    for _ in range(300):
        la = mu + rng.normal(0, m["s"], len(A)); kk = la > t
        sub = A[kk].assign(lAl=la[kk]); sub = sub.assign(FExlAp=sub.FE * sub.lAp)
        ks.append(st.ols(sub, "lAl", ["FE", "lAp", "FExlAp"], "FExlAp")["coef"])
    S = R["S"].assign(yL=lambda x: x.hasL.astype(float), lAp=lambda x: np.log10(x.Ap))
    out[k] = {"kappa_sim_mean": float(np.mean(ks)), "kappa_sim_sd": float(np.std(ks)),
              "P3_S_plain": beta(S, y="yL"), "P3_S_with_logApuls": beta(S, covs=("FE", "lAp"), y="yL")}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "explore_masking.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out, indent=1, default=float))
