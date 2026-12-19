"""Run all pre-registered variants V1-V10 (PREREG.md). Usage: python run_prereg.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
NB = 1000; rng = np.random.default_rng(2026)


def labels(dd, lum, kind):
    v = dd[lum].to_numpy(float)
    if kind == "gc_rp":
        return c.lum_bins(v, 0.5, -5.0, -2.0, min_count=15)
    if kind == "gc_free":
        return c.lum_bins(v, 0.5, np.floor(np.nanmin(v)), np.ceil(np.nanmax(v)), min_count=15)
    if kind == "f_ks":
        return np.unique(np.digitize(v, c.EDGES), return_inverse=True)[1]
    if kind == "f_free05":
        return c.lum_bins(v, 0.5, np.floor(np.nanmin(v)), np.ceil(np.nanmax(v)), min_count=15)
    if kind == "f_free025":
        return c.lum_bins(v, 0.25, np.floor(np.nanmin(v)), np.ceil(np.nanmax(v)), min_count=15)
    raise ValueError(kind)


def ols(dd, y, lum, kind, covs=()):
    lab = labels(dd, lum, kind)
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float), dd.FE.to_numpy(float)] + [dd[k].to_numpy(float) for k in covs])
    Y = np.log10(dd[y].to_numpy(float))
    return X, Y


def slope(dd, y="Ap", lum="M_RP", kind="gc_rp", covs=(), extra=None):
    dd = dd.dropna(subset=[y, lum, "FE", *covs]); dd = dd[dd[y] > 0]
    if len(dd) < 30:
        return {"n": int(len(dd)), "slope": np.nan, "se": np.nan, "note": "fewer than 30 stars"}
    X, Y = ols(dd, y, lum, kind, covs); nd = X.shape[1] - 1 - len(covs)
    b = np.linalg.lstsq(X, Y, rcond=None)[0]
    g = dd.grp.to_numpy(); ug = np.unique(g); idx = {u: np.where(g == u)[0] for u in ug}
    bs, bc = [], []
    for _ in range(NB):
        s = np.concatenate([idx[u] for u in rng.choice(ug, len(ug))])
        bb = np.linalg.lstsq(X[s], Y[s], rcond=None)[0]; bs.append(bb[nd]); bc.append(bb[nd + 1:])
    r = {"n": int(len(dd)), "n_grp": int(len(ug)), "slope": float(b[nd]), "se": float(np.std(bs, ddof=1))}
    for i, k in enumerate(covs):
        r[f"coef_{k}"] = [float(b[nd + 1 + i]), float(np.std([x[i] for x in bc], ddof=1))]
    return r


def field_slope(F, **kw):
    out = {sv: slope(F[F.sv == sv], **kw) for sv in ("GALAH", "DR19")}
    ok = [r for r in out.values() if np.isfinite(r["slope"])]
    w = np.array([1 / r["se"] ** 2 for r in ok]); s = np.array([r["slope"] for r in ok])
    out["comb"] = {"slope": float((w * s).sum() / w.sum()), "se": float(w.sum() ** -0.5), "n": int(sum(r["n"] for r in ok))}
    return out


def delta(g, f):
    d = g["slope"] - f["comb"]["slope"]; return d, float(np.hypot(g["se"], f["comb"]["se"]))


def verdict(R, D, sD):
    if not np.isfinite(R): return "not computed"
    if R >= 0.5 and abs(D) < 2 * sD: return "MAIN CAUSE"
    if R >= 0.2: return "PARTIAL"
    return "NOT A CAUSE"


def compare(name, G, F, gkw_base, fkw_base, gkw_var, fkw_var):
    gb, fb = slope(G, **gkw_base), field_slope(F, **fkw_base)
    gv, fv = slope(G, **gkw_var), field_slope(F, **fkw_var)
    Db, sb = delta(gb, fb); Dv, sv = delta(gv, fv)
    R = 1 - Dv / Db if np.isfinite(Dv) else np.nan
    return {"name": name, "base": {"gc": gb, "field": fb, "Delta": [Db, sb]}, "variant": {"gc": gv, "field": fv, "Delta": [Dv, sv]},
            "R": float(R), "verdict": verdict(R, Dv, sv)}


G0 = c.gc(); F0 = c.field()
G = G0[G0.Ap > 0].copy(); F = F0[F0.Ap > 0].copy()
GB = dict(y="Ap", lum="M_RP", kind="gc_rp"); FB = dict(y="Ap", lum="MKs", kind="f_ks")
res = {"baseline": {"gc": slope(G, **GB), "field": field_slope(F, **FB)}}
res["baseline"]["Delta"] = delta(res["baseline"]["gc"], res["baseline"]["field"])
V = {}
# H1
g1 = G[np.isfinite(G.MKs)]
V["V1a GC in M_Ks bins"] = compare("V1a", g1, F, GB, FB, dict(y="Ap", lum="MKs", kind="gc_free"), FB)
f1 = F[np.isfinite(F.MRP)]
V["V1b field in M_RP bins"] = compare("V1b", G, f1, GB, FB, GB, dict(y="Ap", lum="MRP", kind="f_free05"))
# H2
V["V2a RP amplitude"] = compare("V2a", G, F, GB, FB, dict(GB, y="Ap_rp"), dict(FB, y="Ap_rp"))
V["V2b BP amplitude (descriptive)"] = compare("V2b", G, F, GB, FB, dict(GB, y="Ap_bp"), dict(FB, y="Ap_bp"))
gc2 = G[np.isfinite(G.col0)]; fc2 = F[np.isfinite(F.col0)]
V["V2c + intrinsic colour"] = compare("V2c", gc2, fc2, GB, FB, dict(GB, covs=("col0",)), dict(FB, covs=("col0",)))
V["V2d RV amplitude"] = {"verdict": "not computed", "reason": f"only {int(np.isfinite(G.Ap_rv).sum())} GC stars have an RV amplitude (< 30)"}
# H3
g3 = G[np.isfinite(G.m_tip_1g)].copy()
cl = g3.drop_duplicates("cluster")
a = slope(g3, **GB); b = slope(g3, **dict(GB, covs=("m_tip_1g",)))
V["V3a GC + tip mass"] = {"base_same_clusters": a, "with_mtip": b, "r_cluster(m_tip,FeH)": float(np.corrcoef(cl.m_tip_1g, cl.feh)[0, 1]),
    "n_clusters": int(len(cl)), "slope_drop_frac": float(1 - b["slope"] / a["slope"]),
    "change_in_sigma": float((a["slope"] - b["slope"]) / np.hypot(a["se"], b["se"]))}
v3 = V["V3a GC + tip mass"]; mt = b["coef_m_tip_1g"]
v3["verdict"] = ("not separable" if abs(v3["r_cluster(m_tip,FeH)"]) > 0.8 else
                 "MAIN CAUSE" if (v3["slope_drop_frac"] >= 0.5 and mt[0] < 0 and mt[0] / mt[1] <= -2) else
                 "REFUTED" if (mt[0] >= 0 or abs(v3["change_in_sigma"]) < 1) else "PARTIAL")
f3 = F[np.isfinite(F.OFE)]
a = field_slope(f3, **FB); b = field_slope(f3, **dict(FB, covs=("OFE",)))
V["V3b field + [O/Fe]"] = {"base": a, "with_OFE": b, "shift": b["comb"]["slope"] - a["comb"]["slope"],
                           "verdict": "SUPPORTS H3" if b["comb"]["slope"] - a["comb"]["slope"] >= 0.1 else "REFUTED"}
# H4
g4 = G[np.isfinite(G.MVt)]
V["V4a GC + cluster M_V"] = compare("V4a", g4, F, GB, FB, dict(GB, covs=("MVt",)), FB)
drop = ["NGC 5139", "NGC 6715", "NGC 2808", "NGC 6388", "NGC 6441", "Terzan 5"]
V["V4b GC drop He-spread clusters"] = compare("V4b", G, F, GB, FB, GB, FB) | {}
gv = slope(G[~G.harris_name.isin(drop)], **GB); V["V4b GC drop He-spread clusters"]["variant"]["gc"] = gv
Dv, sv = gv["slope"] - V["V4b GC drop He-spread clusters"]["base"]["field"]["comb"]["slope"], np.hypot(gv["se"], V["V4b GC drop He-spread clusters"]["base"]["field"]["comb"]["se"])
Db = V["V4b GC drop He-spread clusters"]["base"]["Delta"][0]
V["V4b GC drop He-spread clusters"].update({"R": float(1 - Dv / Db), "verdict": verdict(1 - Dv / Db, Dv, sv)}); V["V4b GC drop He-spread clusters"]["variant"]["Delta"] = [Dv, sv]
V["V4b GC drop He-spread clusters"]["dropped_present"] = sorted(set(G.harris_name) & set(drop))
# H5
for D_ in (G, F): D_["dKtip"] = D_.MKs - (-6.97 - 0.59 * D_.FE)
g5 = G[np.isfinite(G.dKtip)]
V["V5 distance below K tip"] = compare("V5", g5, F, GB, FB, dict(y="Ap", lum="dKtip", kind="gc_free"), dict(y="Ap", lum="dKtip", kind="f_free025"))
# H6
for thr in (0.02, 0.05):
    V[f"V6 A_puls>={thr}"] = compare("V6", G, F, GB, FB, GB, FB)
    gt, ft = G[G.Ap >= thr], F[F.Ap >= thr]
    V[f"V6 A_puls>={thr}"] = compare("V6", gt, ft, GB, FB, GB, FB)
    V[f"V6 A_puls>={thr}"]["note"] = "base and variant identical here; read the GC slope against the H6 rule (delta_GC(0.05) <= +0.1 supports H6)"
G2 = c.gc(score_min=2); G2 = G2[G2.Ap > 0]
V["V6c GC score>=2"] = {"gc": slope(G2, **GB)}
g05 = V["V6 A_puls>=0.05"]["base"]["gc"]
V["H6 verdict"] = "SUPPORTED" if g05["slope"] <= 0.1 else ("REFUTED" if g05["slope"] / g05["se"] >= 2 else "grey")
# H7b: bias b* needed
def bstar(dd, dt):
    dd = dd[dd.Ap > 0].dropna(subset=["FE", "MKs"])
    lab = labels(dd, "MKs", "f_ks"); Dm = pd.get_dummies(lab).to_numpy(float)
    def resid(v):
        return v - Dm @ np.linalg.lstsq(Dm, v, rcond=None)[0]
    fe = resid(dd.FE.to_numpy(float)); la = resid(np.log10(dd.Ap.to_numpy(float)))
    Vm, VA, C = fe.var(), la.var(), np.mean(fe * la)
    sols = []
    for bb in np.linspace(-3, 3, 60001):
        # C = dt*V + bb*VA ; Vm = V + 2*bb*dt*V + bb^2*VA
        Vt = (C - bb * VA) / dt if dt != 0 else np.nan
        if Vt <= 0: continue
        if abs(Vt + 2 * bb * dt * Vt + bb ** 2 * VA - Vm) < 2e-5: sols.append(bb)
    return {"var_FE": float(Vm), "var_logA": float(VA), "cov": float(C), "observed_slope": float(C / Vm),
            "b_star_solutions": sorted(set(np.round(sols, 2).tolist()))}
dt = res["baseline"]["gc"]["slope"]
V["V7 bias needed"] = {sv: bstar(F[F.sv == sv], dt) for sv in ("GALAH", "DR19")}
bs = [min(map(abs, v["b_star_solutions"])) if v["b_star_solutions"] else np.inf for v in V["V7 bias needed"].values() if isinstance(v, dict)]
V["V7 bias needed"]["verdict"] = "possible" if max(bs) <= 0.3 else ("implausible" if min(bs) > 0.5 else "grey")
# H8
g8 = G[np.isfinite(G.r_h)]
V["V8a GC outside 1 r_h"] = compare("V8a", g8, F, GB, FB, GB, FB)
gv = slope(g8[g8.r_arcmin > g8.r_h], **GB); fcomb = V["V8a GC outside 1 r_h"]["base"]["field"]["comb"]
def upd(key, gv):
    Db = V[key]["base"]["Delta"][0]; Dv = gv["slope"] - fcomb["slope"]; sv_ = float(np.hypot(gv["se"], fcomb["se"]))
    V[key]["variant"] = {"gc": gv, "Delta": [Dv, sv_]}; V[key]["R"] = float(1 - Dv / Db); V[key]["verdict"] = verdict(1 - Dv / Db, Dv, sv_)
upd("V8a GC outside 1 r_h", gv)
V["V8b GC E(B-V)<=0.4"] = compare("V8b", G, F, GB, FB, GB, FB); upd("V8b GC E(B-V)<=0.4", slope(G[G.ebv <= 0.4], **GB))
g8c = G.dropna(subset=["ldist", "ebv", "lnobs"])
V["V8c GC + dist, E(B-V), n_obs"] = compare("V8c", g8c, F, GB, FB, dict(GB, covs=("ldist", "ebv", "lnobs")), FB)
# H9
g9, f9 = G[(G.FE >= -1.3) & (G.FE <= -0.4)], F[(F.FE >= -1.3) & (F.FE <= -0.4)]
V["V9 overlap -1.3..-0.4"] = compare("V9", G, F, GB, FB, GB, FB)
gv, fv = slope(g9, **GB), field_slope(f9, **FB); Dv, sv_ = delta(gv, fv); Db = V["V9 overlap -1.3..-0.4"]["base"]["Delta"][0]
V["V9 overlap -1.3..-0.4"]["variant"] = {"gc": gv, "field": fv, "Delta": [Dv, sv_]}; V["V9 overlap -1.3..-0.4"]["R"] = float(1 - Dv / Db)
V["V9 overlap -1.3..-0.4"]["verdict"] = verdict(1 - Dv / Db, Dv, sv_)
# H10
f10 = F[(F.MRP > -5) & (F.MRP < -2)]
fv = field_slope(f10, y="Ap", lum="MRP", kind="f_free05")
V["V10 field -5<M_RP<-2"] = {"field": fv, "verdict": ("SUPPORTED" if fv["comb"]["slope"] >= 0 else
                              "REFUTED" if fv["comb"]["slope"] / fv["comb"]["se"] <= -2 else "grey")}
res["variants"] = V
json.dump(res, open(sys.argv[1], "w"), indent=1, default=float)
for k, v in V.items():
    if isinstance(v, dict) and "R" in v:
        print(f"{k:38s} R={v['R']:+.2f} gc={v['variant']['gc']['slope']:+.3f}±{v['variant']['gc']['se']:.3f} D={v['variant']['Delta'][0]:+.2f}±{v['variant']['Delta'][1]:.2f} {v['verdict']}")
    else:
        print(k, json.dumps(v, default=float)[:400])
print("baseline", json.dumps(res["baseline"], default=float)[:600])
