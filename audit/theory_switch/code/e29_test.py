"""PREREG29.md tests (cycle 25): ASPCAP-cut selection in DR19. Usage: python e29_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gy = {"__file__": str(here.with_name("y23_test.py"))}
exec(compile(here.with_name("y23_test.py").read_text().split("OUT = {")[0], "y23", "exec"), gy)
st, P, A = gy["st"], gy["P"], gy["A"]; Z = 3.48
tmap = dict(zip(A.source_id.astype(np.int64), A.teff_gspspec_ann))
D = P["DR19"].dropna(subset=["ANN"]).copy(); D["TA"] = D.sid.astype(np.int64).map(tmap) / 1000.0; D = D.dropna(subset=["TA"])
D["lAp"] = np.log10(D.Ap.where(D.Ap > 0))
K = D.teff.between(3200, 4500) & (D.logg < 2) & (D.snr >= 70) & (D.flag_bad.fillna(1).astype(int) == 0) & np.isfinite(D.fe_h) & (D.fe_h_flags.fillna(1) == 0)
D["kept"] = K.astype(float); D["ANNxkept"] = D.ANN * D.kept
Q = D.dropna(subset=["lAp"]); L = D[np.isfinite(D.A_LSP)]
F1 = st.ols(Q[Q.kept == 1], "lAp", ["ANN", "TA"], "ANN"); F2 = st.ols(Q, "lAp", ["ANN", "TA", "kept", "ANNxkept"], "ANNxkept")
desc = {"n_kept": int(K.sum()), "n_not": int((~K).sum()),
        "puls_notkept": st.ols(Q[Q.kept == 0], "lAp", ["ANN", "TA"], "ANN"),
        "LSP_kept": st.ols(L[L.kept == 1], "lAl", ["ANN", "TA"], "ANN"), "LSP_notkept": st.ols(L[L.kept == 0], "lAl", ["ANN", "TA"], "ANN"),
        "LSP_inter": st.ols(L, "lAl", ["ANN", "TA", "kept", "ANNxkept"], "ANNxkept")}
z = lambda r: r["coef"] / r["se"]  # noqa
v = {"F1": "SELECTION FLIPS IT" if z(F1) >= 1.96 else ("NO FLIP" if z(F1) <= -1.96 else "unclear"),
     "F2": "SELECTION SHIFTS THE SLOPE UP" if z(F2) >= Z else ("shift up at p<0.05 (explanatory)" if z(F2) >= 1.96 else "not shown")}
res = {"F1": F1, "F2": F2, "desc": desc, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_e29.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("kept", desc["n_kept"], "not", desc["n_not"]); print("F1", f(F1), "F2", f(F2)); print("puls not-kept", f(desc["puls_notkept"]))
print("LSP kept", f(desc["LSP_kept"]), "not", f(desc["LSP_notkept"]), "inter", f(desc["LSP_inter"])); print(v)
