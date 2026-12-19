"""Round 6 (PREREG6.md): joint fit of bias b and true slope delta across GALAH, DR19, APOGEE. Usage: python run_round6.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2d
import common as c
from stats import labels
import run_round2_apogee as ra
rng = np.random.default_rng(66)
F = c.field(); F = F[(F.Ap > 0) & np.isfinite(F.col0)].copy(); F["lA"] = np.log10(F.Ap)
A = ra.apogee(); A["lA"] = np.log10(A.Ap)
S = {"GALAH": F[F.sv == "GALAH"], "DR19": F[F.sv == "DR19"], "APOGEE": A}
mom = {}
for k, dd in S.items():
    dd = dd.dropna(subset=["FE", "MKs", "col0", "lA"])
    lab = labels(dd, "MKs", "f_ks"); X = np.column_stack([pd.get_dummies(lab).to_numpy(float), dd.col0.to_numpy(float)])
    rr = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]  # noqa: E731
    fe, la = rr(dd.FE.to_numpy(float)), rr(dd.lA.to_numpy(float))
    def m(i): return np.array([np.mean(fe[i] * la[i]) - fe[i].mean() * la[i].mean(), np.var(fe[i]), np.var(la[i])])
    full = m(np.arange(len(fe))); boots = np.array([m(rng.integers(0, len(fe), len(fe))) for _ in range(1000)])
    mom[k] = {"n": len(fe), "full": full, "boots": boots}
keys = list(S)


def fit(Cs, Vm, VA, sC, b_fixed=None):
    def res(p):
        d, b = (p[0], p[1]) if b_fixed is None else (p[0], b_fixed)
        Vt = (Vm - b ** 2 * VA) / (1 + 2 * b * d)
        return (d * Vt + b * VA - Cs) / sC
    p0 = [0.0, -0.2] if b_fixed is None else [0.0]
    r = least_squares(res, p0)
    return r.x, float((r.fun ** 2).sum())


full = np.array([mom[k]["full"] for k in keys]); sC = np.array([mom[k]["boots"][:, 0].std(ddof=1) for k in keys])
(p, ch) = fit(full[:, 0], full[:, 1], full[:, 2], sC)
ps = np.array([fit(np.array([mom[k]["boots"][j, 0] for k in keys]), np.array([mom[k]["boots"][j, 1] for k in keys]),
                   np.array([mom[k]["boots"][j, 2] for k in keys]), sC)[0] for j in range(1000)])
d, b = p; sd, sb = ps.std(axis=0, ddof=1)
(p0, ch0) = fit(full[:, 0], full[:, 1], full[:, 2], sC, b_fixed=0.0)
bGC, sbGC, dGC, sdGC = -0.2113756814792121, 0.0700970451685597, 0.0672, 0.0703  # round 5 meta; round 3 V17? see below
r3 = json.load(open("/mnt/project-files/lsp-gc/results/round2_results.json"))
dGC, sdGC = r3["V11 K bins + colour"]["variant"]["gc"]["slope"], r3["V11 K bins + colour"]["variant"]["gc"]["se"]
out = {"moments": {k: {"n": mom[k]["n"], "cov": float(mom[k]["full"][0]), "var_FE": float(mom[k]["full"][1]), "var_logA": float(mom[k]["full"][2]),
                        "se_cov": float(sC[i]), "slope": float(mom[k]["full"][0] / mom[k]["full"][1])} for i, k in enumerate(keys)},
       "fit": {"delta": float(d), "se_delta": float(sd), "b": float(b), "se_b": float(sb), "chi2": ch, "dof": 1, "p": float(chi2d.sf(ch, 1)),
               "z_b": float(b / sb)},
       "no_bias_model": {"delta": float(p0[0]), "chi2": ch0, "dof": 2, "p": float(chi2d.sf(ch0, 2))},
       "b_GC": [bGC, sbGC], "delta_GC_Kcolour": [dGC, sdGC],
       "b_field_minus_b_GC_sigma": float((b - bGC) / np.hypot(sb, sbGC)), "delta_field_minus_delta_GC_sigma": float((d - dGC) / np.hypot(sd, sdGC))}
i_ = b < 0 and b / sb <= -2 and abs(out["b_field_minus_b_GC_sigma"]) < 2
ii = abs(out["delta_field_minus_delta_GC_sigma"]) < 2
iii = out["fit"]["p"] > 0.05
out["checks"] = {"(i)": bool(i_), "(ii)": bool(ii), "(iii)": bool(iii)}
out["verdict"] = ("REFUTED" if (b >= 0 or abs(out["b_field_minus_b_GC_sigma"]) >= 3 or out["fit"]["p"] < 0.01) else
                  "SUPPORTED" if (i_ and ii and iii) else "partly supported")
out["discovery"] = bool(out["verdict"] == "SUPPORTED" and b / sb <= -3.28)
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
