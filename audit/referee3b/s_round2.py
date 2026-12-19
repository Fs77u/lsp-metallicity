"""S1-S7 of audit/referee3b/PREREGISTRATION.md (commit 862617d).
Usage: python s_round2.py DR17_FRESH GALAH_H03 DR19_NEW CHEMTYPE GC_MEMBERS GC_XGB VISITS OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

b17, gs, d19, cht, gcm, gcx, vis, outp = sys.argv[1:9]
rng = np.random.default_rng(20261219)


def labs(x, w=0.25):
    e = np.arange(np.nanmin(x) - 1e-6, np.nanmax(x) + w, w)
    return np.unique(np.digitize(x, e), return_inverse=True)[1]


def fit(dd, L="MKs", fe="FE", y="y", ret=False):
    dd = dd[np.isfinite(dd[L].to_numpy(float)) & np.isfinite(dd[fe].to_numpy(float))]
    try:
        X, n, _ = design(dd, [fe], bins=labs(dd[L].to_numpy(float)))
        r = fit_logit(X, dd[y].to_numpy(float), n)
        b, se = r.coef(fe)
    except Exception:
        return {"n": int(len(dd)), "beta": np.nan, "se": np.nan}
    out = {"n": int(len(dd)), "n_lsp": int(dd[y].sum()), "beta": b, "se": se}
    return (out, X, r, dd) if ret else out


def ivw(rs):
    rs = [r for r in rs if r is not None and np.isfinite(r["beta"]) and r["se"] > 0]
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["beta"] for r in rs])
    return {"beta": float((w * b).sum() / w.sum()), "se": float(w.sum() ** -0.5)}


ct = pd.read_parquet(cht).drop_duplicates("source_id").set_index("source_id")
s = pd.read_parquet(b17)
A = base_cuts(s[s.score_lpv >= 3]).rename(columns={"FE_H": "FE"})
A["FEXP"] = A.mh_xgboost.astype(float)
A["JK"] = A.J - A.K
G = pd.read_parquet(gs); G["chemical_type"] = G.source_id.map(ct.chemical_type)
N = pd.read_parquet(d19); N["chemical_type"] = N.sid.map(ct.chemical_type); N["score_lpv"] = N.sid.map(ct.score_lpv)
out = {}

# ---------- S1 paired bootstrap
P = A.dropna(subset=["FEXP"]).copy()
fa, fx = fit(P), fit(P, fe="FEXP")
diffs = []
for _ in range(2000):
    bb = P.iloc[rng.integers(0, len(P), len(P))]
    a, x = fit(bb), fit(bb, fe="FEXP")
    if np.isfinite(a["beta"]) and np.isfinite(x["beta"]):
        diffs.append(x["beta"] - a["beta"])
diffs = np.array(diffs); d0 = fx["beta"] - fa["beta"]; se = diffs.std()
from scipy.stats import norm
S1 = {"n": len(P), "APOGEE": fa, "XP": fx, "diff XP-APOGEE": d0, "boot SE": float(se), "z": d0 / se,
      "p two-sided": float(2 * norm.sf(abs(d0 / se))), "n_boot": len(diffs),
      "corr(FE,FEXP)": float(np.corrcoef(P.FE, P.FEXP)[0, 1])}
P["t"] = pd.qcut(P.a_dom, 3, labels=False)
S1["by dominant-amplitude tercile"] = {int(t): {"APOGEE": fit(P[P.t == t]), "XP": fit(P[P.t == t], fe="FEXP")} for t in range(3)}
z = abs(S1["z"]); S1["verdict"] = "differ" if z >= 3 else ("consistent" if z < 2 else "grey")
out["S1"] = S1

# ---------- S2 missing XP + influence
M = A[A.FEXP.isna()]
def desc(D):
    return {"n": len(D), "Teff_med": float(D.TEFF.median()), "JK_med": float(D.JK.median()), "MKs_med": float(D.MKs.median()),
            "AK_med": float(D.AK_TARG.median()), "score4_frac": float((D.score_lpv == 4).mean()), "LSP_frac": float(D.y.mean()),
            "a_dom_med": float(D.a_dom.median()), "FE_med": float(D.FE.median()), "G_med": float(D.phot_g_mean_mag.median())}
S2 = {"with XP": desc(P), "without XP": desc(M), "beta without XP": fit(M), "beta with XP (APOGEE FE)": fa, "beta all": fit(A)}
r0, X, res, dd = fit(A, ret=True)
yv = dd.y.to_numpy(float); p = 1 / (1 + np.exp(-X @ res.beta)); W = p * (1 - p)
C = res.cov; h = W * np.einsum("ij,jk,ik->i", X, C, X)
k = res.names.index("FE")
dfb = (X @ C[:, k]) * (yv - p) / (1 - h)
cut = np.quantile(np.abs(dfb), 0.99)
keep = np.abs(dfb) < cut
S2["drop top 1% |DFBETA|"] = fit(dd[keep]); S2["n dropped"] = int((~keep).sum())
S2["dropped stars"] = desc(dd[~keep])
r = S2["drop top 1% |DFBETA|"]
S2["verdict"] = "not driven by a few influential stars" if r["beta"] / r["se"] <= -2 else "influential-point sensitive"
out["S2"] = S2

# ---------- S4 carbon
lco = np.log10(0.8 / 0.55)
def ivw3(fA, fG, fN):
    return {"APOGEE": fA, "GALAH": fG, "DR19": fN, "combined": ivw([fA, fG, fN])}
base = ivw3(fit(A), fit(G), fit(N))
cA = A[(A.chemical_type != "C") & ~((A.C_FE - A.O_FE) > lco).fillna(False)]
cG = G[(G.chemical_type != "C") & ~((G.c_fe - G.o_fe) > lco).fillna(False)]
cN = N[N.chemical_type != "C"]
S4 = {"baseline (paper cut C/O>0.87 already applied)": base,
      "n removed": {"APOGEE": len(A) - len(cA), "GALAH": len(G) - len(cG), "DR19": len(N) - len(cN)},
      "chemical_type counts": {"APOGEE": A.chemical_type.fillna("").value_counts().to_dict(),
                               "GALAH": G.chemical_type.fillna("").value_counts().to_dict(),
                               "DR19": N.chemical_type.fillna("").value_counts().to_dict()},
      "without carbon": ivw3(fit(cA), fit(cG), fit(cN))}
b0, b1 = base["combined"], S4["without carbon"]["combined"]
S4["verdict"] = "carbon stars do not drive the effect" if (b1["beta"] / b1["se"] <= -3 and abs(b1["beta"] - b0["beta"]) < b0["se"]) else "carbon-sensitive"

# ---------- S5 score classes (field)
S5 = {}
for sc in (3, 4):
    S5[f"score={sc}"] = ivw3(fit(A[A.score_lpv == sc]), fit(G[G.score_lpv == sc]), fit(N[N.score_lpv == sc]))
A2 = base_cuts(s[s.score_lpv == 2]).rename(columns={"FE_H": "FE"})
S5["APOGEE score=2 (with period)"] = fit(A2[np.isfinite(A2.p_dom)])
A1 = base_cuts(s[s.score_lpv == 1]).rename(columns={"FE_H": "FE"})
S5["APOGEE score=1"] = {"n with period": int(np.isfinite(A1.p_dom).sum()), "n without period": int((~np.isfinite(A1.p_dom)).sum()),
                       "LSP frac with period": float(A1.y[np.isfinite(A1.p_dom)].mean()),
                       "beta with period": fit(A1[np.isfinite(A1.p_dom)])}
S5["APOGEE class medians"] = {int(sc): {"bp_rp": float((D.phot_bp_mean_mag - D.phot_rp_mean_mag).median()), "G": float(D.phot_g_mean_mag.median()),
                                         "FE": float(D.FE.median()), "n": len(D)} for sc, D in [(4, A[A.score_lpv == 4]), (3, A[A.score_lpv == 3]), (2, A2), (1, A1)]}

# ---------- GC parts (S3, S4, S5)
g = pd.read_csv(gcm)
g = g[g.member & ~g.ell & np.isfinite(g.feh) & np.isfinite(g.M_RP) & (g.M_RP < -2)].copy()
def gcfit(d, n=1000):
    d = d.copy(); d["y"] = d.lsp_dom.astype(float); d["FE"] = d.feh
    bins = np.digitize(d.M_RP, np.arange(-5.0, -1.99, 0.5))
    def one(dd, bb):
        X, nm, _ = design(dd, ["FE"], bins=np.unique(bb, return_inverse=True)[1])
        rr = fit_logit(X, dd.y.to_numpy(float), nm); return rr.coef("FE")[0]
    try:
        b = one(d, bins)
    except Exception:
        return {"n": len(d), "beta": np.nan}
    cl = d.cluster.unique(); grp = {c: np.where(d.cluster.to_numpy() == c)[0] for c in cl}; bs = []
    for _ in range(n):
        idx = np.concatenate([grp[c] for c in rng.choice(cl, len(cl))])
        try:
            bs.append(one(d.iloc[idx], bins[idx]))
        except Exception:
            pass
    return {"n": len(d), "n_cl": int(d.cluster.nunique()), "beta": b, "se_clboot": float(np.std(bs)), "n_boot": len(bs)}
S4["GC score>=3"] = gcfit(g[g.score_lpv >= 3])
S4["GC score>=3 without chemical_type=C"] = gcfit(g[(g.score_lpv >= 3) & (g.chemical_type != "C")])
S4["GC n carbon (score>=3)"] = int(((g.score_lpv >= 3) & (g.chemical_type == "C")).sum())
for sc in (4, 3, 2):
    S5[f"GC score={sc}"] = gcfit(g[g.score_lpv == sc])
S5["GC class medians"] = {int(sc): {"bp_rp": float((D.phot_bp_mean_mag - D.phot_rp_mean_mag).median()), "feh": float(D.feh.median()), "n": len(D)}
                          for sc, D in g.groupby("score_lpv")}
out["S4"] = S4; out["S5"] = S5

x = pd.read_parquet(gcx).drop_duplicates("source_id")
h = g[g.score_lpv >= 3].merge(x, on="source_id")
h = h[np.isfinite(h.mh_xgboost)].copy()
def fe_reg(d, cov):
    bins = np.digitize(d.M_RP, np.arange(-5.0, -1.99, 0.5)); cls = sorted(d.cluster.unique())
    cols = [np.ones(len(d))] + [(bins == j).astype(float) for j in np.unique(bins)[1:]] + \
           [(d.cluster == c).to_numpy(float) for c in cls[1:]] + [d[cov].to_numpy(float)]
    Xr = np.column_stack(cols); bb, *_ = np.linalg.lstsq(Xr, d.mh_xgboost.to_numpy(float), rcond=None); return bb[-1]
def clboot(d, cov, n=1000):
    cl = d.cluster.unique(); grp = {c: d[d.cluster == c] for c in cl}; bs = []
    for _ in range(n):
        bb = pd.concat([grp[c].assign(cluster=f"{c}#{k}") for k, c in enumerate(rng.choice(cl, len(cl)))], ignore_index=True)
        if bb[cov].nunique() > 1:
            bs.append(fe_reg(bb, cov))
    return float(np.std(bs))
h["lsp"] = h.lsp_dom.astype(float); h["lA"] = np.log10(h.a_dom)
S3 = {}
for lab, D in [("feh<=-1.5", h[h.feh <= -1.5]), ("feh>-1.5", h[h.feh > -1.5]), ("all", h)]:
    inf = D.groupby("cluster").lsp.agg(lambda v: v.nunique() == 2); Dd = D[D.cluster.isin(inf[inf].index)]
    e = {"delta LSP-nonLSP": float(fe_reg(Dd, "lsp")), "delta se": clboot(Dd, "lsp"), "n": len(Dd), "n_cl": int(Dd.cluster.nunique())}
    for grp_, Dg in [("LSP", D[D.lsp == 1]), ("nonLSP", D[D.lsp == 0])]:
        Dg = Dg[np.isfinite(Dg.lA)]
        e[f"dMH/dlogA {grp_}"] = float(fe_reg(Dg, "lA")); e[f"dMH/dlogA {grp_} se"] = clboot(Dg, "lA"); e[f"n {grp_}"] = len(Dg)
    cm = D.groupby("cluster").agg(feh=("feh", "first"), xp=("mh_xgboost", "mean"))
    e["XP vs Harris slope (cluster means)"] = float(np.polyfit(cm.feh, cm.xp, 1)[0]) if len(cm) > 2 else None
    e["XP - Harris median (cluster means)"] = float((cm.xp - cm.feh).median())
    S3[lab] = e
out["S3"] = S3

# ---------- S6 visits
v = pd.read_csv(vis)
st = v.groupby("APOGEE_ID").agg(nv=("jd", "size"), span=("jd", lambda t: t.max() - t.min()), dGl=("dG_lsp", "mean"), grp=("grp", "first"))
Av = A.merge(st, left_on="APOGEE_ID", right_index=True, how="inner")
Av["dphi"] = Av.span / Av.p_dom
m3 = Av[Av.nv >= 3]
S6 = {"n stars in visit table matched to sample": len(Av), "n with >=3 visits": len(m3),
      "frac dphi>0.5 (LSP stars)": float((m3[m3.y == 1].dphi > 0.5).mean()),
      "median dphi (LSP stars)": float(m3[m3.y == 1].dphi.median()),
      "beta, >=3 visits": fit(m3), "beta, >=3 visits & dphi>0.5": fit(m3[m3.dphi > 0.5]),
      "beta, >=3 visits & dphi<=0.5": fit(m3[m3.dphi <= 0.5])}
vl = v[v.grp == "lsp"]
per = vl.groupby("APOGEE_ID").dG_lsp.mean()
S6["mean visit dG_lsp (LSP stars, per-star mean then mean)"] = float(per.mean())
S6["sem"] = float(per.std() / np.sqrt(per.notna().sum()))
S6["expected [M/H] bias = 0.10 x mean dG_lsp"] = 0.10 * float(per.mean())
r = S6["beta, >=3 visits & dphi>0.5"]
S6["verdict (a)"] = "multi-visit result not due to single-phase sampling" if r["beta"] / r["se"] <= -2 else "grey"
eb = abs(S6["expected [M/H] bias = 0.10 x mean dG_lsp"])
S6["verdict (b)"] = "phase selection negligible" if eb < 0.005 else ("phase selection matters" if eb > 0.02 else "grey")
out["S6"] = S6

# ---------- S7 centring
p_ = A.copy(); p_["lA"] = np.where(p_.y == 1, np.log10(p_.amp_lsp), np.log10(p_.a_dom)); p_ = p_[np.isfinite(p_.lA)].copy()
L = p_.y.to_numpy() == 1
def slope(d):
    Xs = np.column_stack([np.ones(len(d)), d.lA, d.MKs]); bb, *_ = np.linalg.lstsq(Xs, d.FE, rcond=None); return bb[1]
sL, sN = slope(p_[L]), slope(p_[~L])
S7 = {"slopes": {"LSP": sL, "nonLSP": sN}, "n": len(p_),
      "lA median/mean LSP": [float(p_.lA[L].median()), float(p_.lA[L].mean())],
      "lA median/mean nonLSP": [float(p_.lA[~L].median()), float(p_.lA[~L].mean())]}
for lab, cL, cN in [("none", None, None), ("centred at group median", p_.lA[L].median(), p_.lA[~L].median()),
                    ("centred at group mean", p_.lA[L].mean(), p_.lA[~L].mean()),
                    ("common reference (median all)", p_.lA.median(), p_.lA.median())]:
    fe = p_.FE.copy()
    if cL is not None:
        fe[L] = p_.FE[L] - sL * (p_.lA[L] - cL); fe[~L] = p_.FE[~L] - sN * (p_.lA[~L] - cN)
    S7[lab] = fit(p_.assign(fe2=fe), fe="fe2")
    S7[lab]["mean FE shift LSP-nonLSP vs none"] = float(fe[L].mean() - fe[~L].mean() - (p_.FE[L].mean() - p_.FE[~L].mean()))
out["S7"] = S7
json.dump(out, open(outp, "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float)[:200])
