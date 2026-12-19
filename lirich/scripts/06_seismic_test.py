"""Pre-registered addendum (docs/preregistration_addendum_seismic.md): S1 (seismic RC only) and S2 (classifier
trained on seismic labels, applied to band B). Output: results/seismic_result.json"""
import io, json, sys
from pathlib import Path
import numpy as np, pandas as pd, requests
from scipy.stats import poisson
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import cross_val_predict, StratifiedKFold
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *
ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data"
# extra GALAH columns (Li-independent) for the classifier
fx = D / "galah_extra.parquet"
if not fx.exists():
    parts = []
    edges = np.round(np.arange(1.0, 3.55, 0.05), 2)
    for lo, hi in zip(edges[:-1], edges[1:]):
        q = (f"SELECT sobject_id, mg_fe, flag_mg_fe, c_fe, flag_c_fe, n_fe, flag_n_fe, vmic, lbol FROM galah_dr4.mainstartable "
             f"WHERE flag_sp=0 AND logg>={lo} AND logg<{hi} AND teff>=3800 AND teff<=5600 AND fe_h>=-1.0 AND fe_h<=0.5")
        r = requests.post("https://datacentral.org.au/vo/tap/sync", timeout=600,
                          data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=q))
        assert r.text.startswith("sobject_id"), r.text[:300]
        parts.append(pd.read_csv(io.StringIO(r.text)))
    pd.concat(parts).to_parquet(fx)
g = pd.read_parquet(D / "galah.parquet").merge(pd.read_parquet(fx), on="sobject_id", how="left")
m = pd.read_parquet(D / "gaia.parquet"); n = pd.read_parquet(D / "nss.parquet"); s = pd.read_parquet(D / "seismic.parquet")
for c in m.columns:
    if c != "rv_assumed_sb2": m[c] = pd.to_numeric(m[c], errors="coerce")
g["gaiadr3_source_id"] = g.gaiadr3_source_id.astype("Int64")
df = g.merge(m, left_on="gaiadr3_source_id", right_on="dr3_id")
nss_ids = set(pd.to_numeric(n.source_id[n.table.isin(["two_body", "non_linear", "multiple", "accel"])]).astype(np.int64))
df["in_nss"] = df.source_id.astype(np.int64).isin(nss_ids)
s = s.dropna(subset=["dr3_id"]); s["dr3_id"] = s.dr3_id.astype("int64")
df = df.merge(s[["dr3_id", "EV"]].drop_duplicates("dr3_id").rename(columns={"dr3_id": "sid3"}), left_on="gaiadr3_source_id", right_on="sid3", how="left")
df = base_sample(df); df["band"] = band(df); grp = li_group(df)
res = {}

# ---- S1 ----
def matched(rich, ctrl):
    rk, cj, dr = match(rich, ctrl)
    return rk, cj, dr
seis = df[df.EV.isin(["RC", "RGB"])]
for st in ("RC", "RGB"):
    sub = seis[seis.EV == st]; gg = grp[sub.index]
    rk, cj, dr = matched(sub[gg == "rich"], sub[gg == "ctrl"])
    yc = binflag(sub[gg == "ctrl"]).to_numpy()[cj]
    k = int(binflag(rk).sum()); E0 = float(yc.mean(1).sum()); E1 = 0.29 * E0
    LR = float(poisson.pmf(k, E1) / poisson.pmf(k, E0))
    res[f"S1_{st}"] = dict(n_rich=len(rk), dropped=dr, k_obs=k, E0=E0, E1=E1, LR=LR, f_ctrl=float(yc.mean()),
                           verdict=("deficit supported" if LR >= 5 else "deficit rejected" if LR <= 0.2 else "grey") if st == "RC" else "report")
print("S1", json.dumps({k: v for k, v in res.items()}, indent=0))

# ---- S2 ----
def feats(d, cn=False):
    cols = ["teff", "logg", "fe_h", "mg_fe", "mass", "vmic", "lbol"] + (["c_fe", "n_fe"] if cn else [])
    X = d[cols].astype(float).copy()
    if "lbol" in X: X["lbol"] = np.log10(X.lbol.clip(lower=1e-3))
    return X.to_numpy()
lab = df[df.EV.isin(["RC", "RGB"])]
y = (lab.EV == "RC").astype(int).to_numpy()
for ver, cn in (("main", False), ("withCN", True)):
    clf = HistGradientBoostingClassifier(random_state=0)
    p_cv = cross_val_predict(clf, feats(lab, cn), y, cv=StratifiedKFold(5, shuffle=True, random_state=0), method="predict_proba")[:, 1]
    sel = p_cv > 0.9; selg = p_cv < 0.1
    purity = float(y[sel].mean()) if sel.any() else np.nan
    purity_rgb = float(1 - y[selg].mean()) if selg.any() else np.nan
    clf.fit(feats(lab, cn), y)
    B = df[df.band == "B"].copy()
    B["p_rc"] = clf.predict_proba(feats(B, cn))[:, 1]
    out = dict(n_train=len(lab), n_train_rc=int(y.sum()), cv_purity_rc=purity, cv_n_rc_sel=int(sel.sum()), cv_purity_rgb=purity_rgb)
    gb = grp[B.index]
    for name, msk in (("RC", B.p_rc > 0.9), ("RGB", B.p_rc < 0.1)):
        sub = B[msk]; gs = gb[msk]
        out[f"n_rich_{name}"] = int((gs == "rich").sum()); out[f"n_ctrl_{name}"] = int((gs == "ctrl").sum())
        rk, cj, dr = match(sub[gs == "rich"], sub[gs == "ctrl"])
        if len(rk) >= 5:
            out[f"R_{name}"] = ratio(binflag(rk).to_numpy(), binflag(sub[gs == "ctrl"]).to_numpy()[cj])
    r = out.get("R_RC")
    if purity < 0.9 or r is None:
        out["verdict"] = "void (purity<0.9)"
    elif r["R"] <= 0.6 and (1 - r["R"]) / r["sigma"] >= 3:
        out["verdict"] = "deficit confirmed"
    elif r["lo95"] > 0.6:
        out["verdict"] = "explained by state mixing"
    else:
        out["verdict"] = "grey"
    res[f"S2_{ver}"] = out
    print("S2", ver, json.dumps(out, default=float, indent=0))
s1 = res["S1_RC"]["verdict"]; s2 = res["S2_main"]["verdict"]
res["overall"] = ("CONFIRMED: Li-rich RC giants lack companions" if s2 == "deficit confirmed" and s1 != "deficit rejected"
                  else "ARTIFACT: state mixing" if s2 == "explained by state mixing" else "GREY")
print("OVERALL", res["overall"])
json.dump(res, open(ROOT / "results" / "seismic_result.json", "w"), indent=1, default=float)
