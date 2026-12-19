"""E0-E4 of PREREGISTRATION.md. Usage: python ep3_tests.py SAMPLE.parquet GALAH_LPV.parquet CLASS.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9, eq10  # noqa: E402
rng = np.random.default_rng(1219)
s = pd.read_parquet(sys.argv[1]); L = pd.read_parquet(sys.argv[2]); C = pd.read_parquet(sys.argv[3])
out = {"counts": {"sample": int(len(s))}}
# catalogue labels (as audit/followup3)
cls = []
for f, amp, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
    P, A, _ = split_fourier(f, amp); dom, anyp, i = classify(P, A)
    rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
    cls.append((dom, anyp, A[i] if i >= 0 else np.nan, P[i] if i >= 0 else np.nan, rv1))
L[["c_dom", "c_any", "c_A", "c_P", "c_rv1"]] = pd.DataFrame(cls, index=L.index)
L["c_ell"] = eq9(L.c_A, L.c_rv1)
d = s.merge(L[["source_id", "score_lpv", "c_dom", "c_any", "c_A", "c_P", "c_ell"]], left_on="gaiadr3_source_id", right_on="source_id", how="left")
d = d.drop(columns="source_id").merge(C, left_on="gaiadr3_source_id", right_on="source_id", how="left")
out["counts"]["light curve returned"] = int(d.n_ep.notna().sum())
out["counts"]["returned but < 20 usable epochs or failed"] = int((d.n_ep.notna() & (d.ok != True)).sum())  # noqa: E712
d = d[d.ok == True].copy()  # noqa: E712
d["member3"] = d.score_lpv >= 3; d["member_any"] = d.score_lpv.notna()
out["counts"]["analysed"] = int(len(d)); out["counts"]["members score>=3"] = int(d.member3.sum()); out["counts"]["non-members"] = int((~d.member_any).sum())
# scale factor s (periods and amplitudes only)
k = d.member3 & np.isfinite(d.P1) & np.isfinite(d.c_P) & (np.abs(d.P1 / d.c_P - 1) < 0.10)
scale = float(np.median(d.c_A[k] / d.A1[k])); out["scale s"] = {"value": scale, "n": int(k.sum())}
Pm = d[["P1", "P2", "P3"]].to_numpy(float); Am = d[["A1", "A2", "A3"]].to_numpy(float) * scale
y = np.zeros(len(d), bool); yany = np.zeros(len(d), bool)
for j in range(len(d)):
    ok = np.isfinite(Am[j])
    if ok.any():
        i = int(np.nanargmax(np.where(ok, Am[j], -np.inf))); f = eq10(Pm[j], Am[j]); y[j] = bool(f[i]); yany[j] = bool(f.any())
d["y"] = y.astype(float); d["y_any"] = yany.astype(float)
d["y_cat"] = (d.member3 & d.c_dom.fillna(False).astype(bool) & ~d.c_ell.fillna(False).astype(bool)).astype(float)
d["FE"] = d.fe_h.astype(float); d["logn"] = np.log10(d.n_used)
d.drop(columns=[c for c in d.columns if d[c].dtype == object]).to_parquet(sys.argv[4].replace(".json", "_table.parquet"))
d["mag"] = d.gmag.astype(float)  # G from the median epoch flux (DR3 zero point 25.6874)
def beta(dd, yname, covs=("FE", "mag", "logn")):
    lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, list(covs), bins=lab)
    try:
        r = fit_logit(X, dd[yname].to_numpy(float), n); b, se = r.coef("FE")
    except np.linalg.LinAlgError:
        return {"n": int(len(dd)), "error": "singular"}
    return {"n": int(len(dd)), "n_pos": int(dd[yname].sum()), "beta": b, "se": se, "z": b / se, "converged": bool(r.converged)}
# E0
m = d[d.member3 & ~d.c_ell.fillna(False).astype(bool)]
cat = m.c_dom.astype(bool); own = m.y.astype(bool)
sens = float((own & cat).sum() / cat.sum()); fpr = float((own & ~cat).sum() / (~cat).sum())
out["E0"] = {"members (no ELL)": int(len(m)), "catalogue LSP-dom": int(cat.sum()), "sensitivity": sens, "false_positive_rate": fpr,
             "agreement": float((own == cat).mean()), "own dominant period within 10% of catalogue": float(k.sum() / d.member3.sum())}
terc = pd.qcut(m.FE, 3, labels=False)
rates = {int(t): (float((own & cat)[terc == t].sum() / cat[terc == t].sum()), float((own & ~cat)[terc == t].sum() / (~cat)[terc == t].sum())) for t in range(3)}
out["E0"]["sens/fpr by [Fe/H] tercile (low->high)"] = rates
# non-member false-positive proxy: own y among non-members (no truth available)
out["E0"]["own LSP-dom fraction: members / non-members"] = [float(d.y[d.member3].mean()), float(d.y[~d.member_any].mean())]
# dilution simulation on all giants
lab = np.unique(np.digitize(d.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
X, n, _ = design(d, ["FE", "mag", "logn"], bins=lab)
try:
    r0 = fit_logit(X, d.y.to_numpy(float), n)
except np.linalg.LinAlgError:
    X, n, _ = design(d, ["FE", "mag", "logn"]); r0 = fit_logit(X, d.y.to_numpy(float), n)
bt = r0.beta.copy(); iF = n.index("FE"); bt[iF] = -0.4
pt = 1 / (1 + np.exp(-(X @ bt)))
edges = np.quantile(m.FE, [1 / 3, 2 / 3]); tt = np.digitize(d.FE, edges)
sv = np.array([rates[i][0] for i in tt]); fv = np.array([rates[i][1] for i in tt])
sims = []
for _ in range(200):
    yt = rng.random(len(d)) < pt
    yo = np.where(yt, rng.random(len(d)) < sv, rng.random(len(d)) < fv).astype(float)
    try:
        rr = fit_logit(X, yo, n); sims.append(rr.coef("FE")[0])
    except np.linalg.LinAlgError:
        pass
out["E0"]["dilution: mean observed beta for true -0.4 (200 sims)"] = [float(np.mean(sims)), float(np.std(sims))]
att = float(np.mean(sims) / -0.4); out["E0"]["attenuation factor"] = att
e0pass = sens >= 0.7 and fpr <= 0.15; out["E0"]["passes (sens>=0.7, fpr<=0.15)"] = bool(e0pass)
# E1-E4
e1 = beta(d, "y"); out["E1 P(own LSP-dom | giant)"] = e1
out["E1 dilution-corrected beta"] = [e1["beta"] / att, e1["se"] / abs(att)] if att != 0 else None
out["E2 non-members (any score)"] = beta(d[~d.member_any], "y")
out["E2 members score>=3"] = beta(d[d.member3], "y")
out["E2 members score>=3, catalogue labels"] = beta(d[d.member3 & ~d.c_ell.fillna(False).astype(bool)].assign(yc=lambda x: x.c_dom.astype(float)), "yc")
out["E3 P(own any LSP | giant)"] = beta(d, "y_any")
out["E4 P(member & catalogue LSP-dom | giant)"] = beta(d, "y_cat")
if not e0pass:
    v = "under-powered classification (E0 failed); no verdict"
elif e1["beta"] < 0 and e1["z"] <= -2:
    v = "association survives without conditioning on catalogue entry"
elif e1["beta"] - 1.96 * e1["se"] > -0.30:
    v = "catalogue entry produces the association"
else:
    v = "grey"
out["E1 verdict"] = v
json.dump(out, open(sys.argv[4], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
