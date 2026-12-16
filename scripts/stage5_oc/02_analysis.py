"""Stage 5 OC, step 2: tests B (variability bias of XP metallicities) and I (LSP incidence vs cluster [M/H]).

See docs/stage5_oc_prereg.md. Inputs from 01_fetch.py (data/oc5/), APOGEE stars of PR #19
(argv[1], stage4_apogee_stars.parquet, optional) and OCCAM DR17 (data/oc5/occam_cluster-DR17.fits).
Outputs: results/stage5_oc/{members.csv, cluster_mh.csv, tests.json, variants.csv}
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import logit_fit, lum_dummies  # noqa: E402
from lspml.criteria import is_ellipsoidal, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402

D = ROOT / "data" / "oc5"
OUT = ROOT / "results" / "stage5_oc"
NB = 2000


def cluster_mh(mem, xgb, lpv_ids, pmin=0.5):
    x = mem[mem.probs >= pmin].merge(xgb, left_on="Source", right_on="source_id")
    x = x[x.mh_xgboost.notna() & ~x.Source.isin(lpv_ids) & (x.phot_variable_flag != "VARIABLE")]
    g = x.groupby("name").mh_xgboost
    out = pd.DataFrame({"mh_cl": g.median(), "n_ref": g.size(),
                        "mad": g.apply(lambda v: np.median(np.abs(v - np.median(v))))})
    out["mh_cl_err"] = 1.4826 * out["mad"] * 1.25 / np.sqrt(out.n_ref)
    out = out[out.n_ref >= 5]
    # reference-star cluster plx (for the LPV parallax check)
    p = mem[mem.probs >= pmin].groupby("name").agg(plx_cl=("Plx", "median"), plx_sd=("Plx", lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))))
    return out.join(p, how="left").reset_index()


def build(pmin=0.5, good_only=True):
    mem = pd.read_parquet(D / "ucc_members.parquet")
    cl = pd.read_parquet(D / "ucc_clusters.parquet")
    lpv = pd.read_parquet(D / "lpv.parquet")
    xgb = pd.read_parquet(D / "xgb.parquet")
    cmh = cluster_mh(mem, xgb, set(lpv.source_id), pmin)
    m = mem[(mem.probs >= pmin)].merge(lpv, left_on="Source", right_on="source_id")
    m = m.sort_values("probs", ascending=False).drop_duplicates("source_id")
    m = m.merge(cl[["fnames", "dist_plx_pc", "av", "age", "met", "bad_oc", "N_membs", "GLON", "GLAT"]],
                left_on="name", right_on="fnames").merge(cmh, on="name")
    if good_only:
        m = m[m.bad_oc == "n"]
    P, A = g_periods_amplitudes(m)
    f = is_lsp_period(P, A)
    dom = np.argmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
    i = np.arange(len(m))
    m["a_dom"], m["p_dom"], m["lsp_dom"], m["lsp_any"] = A[i, dom], P[i, dom], f[i, dom], f.any(axis=1)
    m["ell"] = is_ellipsoidal(m.a_dom, rv_amplitude(m))
    dm = 5 * np.log10(m.dist_plx_pc / 10)
    m["M_RP_noext"] = m.phot_rp_mean_mag - dm
    m["M_RP"] = m.M_RP_noext - 0.59 * m.av
    m["plx_ok"] = np.abs(m.parallax - m.plx_cl) < 3 * np.sqrt((1.5 * m.parallax_error) ** 2 + 0.03 ** 2)
    own = xgb[["source_id", "mh_xgboost"]].rename(columns={"mh_xgboost": "mh_own"})
    m = m.merge(own, on="source_id", how="left")
    m["delta"] = m.mh_own - m.mh_cl
    m["log_age"] = np.log10(m.age.clip(lower=1))
    return m


def sel(m, score=3, ext=True):
    lum = "M_RP" if ext else "M_RP_noext"
    s = m[(m.score_lpv >= score) & ~m.ell & m.plx_ok & np.isfinite(m[lum])].copy()
    s["lum"] = s[lum]
    return s[s.lum < -2]


def ols(d, ycol, xcols):
    X, off = lum_dummies(d.lum, lo=-5.0, hi=-2.0, step=0.5)
    X = np.column_stack([X] + [d[c].to_numpy(float) for c in xcols])
    y = d[ycol].to_numpy(float)
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return b[off]


def logit(d, xcols, flag="lsp_dom"):
    X, off = lum_dummies(d.lum, lo=-5.0, hi=-2.0, step=0.5)
    X = np.column_stack([X] + [d[c].to_numpy(float) for c in xcols])
    b, C = logit_fit(X, d[flag].to_numpy(float))
    return b[off], np.sqrt(C[off, off])


def boot(d, fn, n=NB, seed=11):
    rng = np.random.default_rng(seed)
    cls = d.name.unique()
    g = {c: d[d.name == c] for c in cls}
    out = []
    for _ in range(n):
        bb = pd.concat([g[c] for c in rng.choice(cls, len(cls))], ignore_index=True)
        try:
            v = fn(bb)
            if np.isfinite(v) and abs(v) < 50:
                out.append(v)
        except (np.linalg.LinAlgError, ValueError):
            pass
    return np.array(out)


def test_b(s, extra=()):
    d = s[np.isfinite(s.delta)].copy()
    d["lspf"] = d.lsp_dom.astype(float)
    fn = lambda x: ols(x, "delta", ["lspf", *extra])  # noqa: E731
    est = fn(d)
    bs = boot(d, fn)
    return dict(delta=float(est), sigma=float(bs.std()), n=len(d), n_lsp=int(d.lsp_dom.sum()), n_cl=int(d.name.nunique()),
                mean_delta_nonlsp=float(d.loc[~d.lsp_dom, "delta"].mean()),
                mean_delta_lsp=float(d.loc[d.lsp_dom, "delta"].mean()))


def test_i(s, xcol="mh_cl", extra=(), flag="lsp_dom"):
    d = s[np.isfinite(s[xcol])].copy()
    for c in extra:
        d = d[np.isfinite(d[c])]
    fn = lambda x: logit(x, [xcol, *extra], flag)[0]  # noqa: E731
    est = fn(d)
    bs = boot(d, fn)
    return dict(beta=float(est), sigma=float(bs.std()), n=len(d), n_lsp=int(d[flag].sum()), n_cl=int(d.name.nunique()),
                frac_lsp=float(d[flag].mean()), mh_sd=float(d[xcol].std()))


def verdict_b(r):
    dl, sg = r["delta"], r["sigma"]
    if dl - 1.64 * sg > -0.04:
        return "pass"
    if dl + 1.64 * sg < 0 and abs(dl + 0.04) < 2 * sg:
        return "fail"
    return "grey"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    m = build()
    s = sel(m)
    keep = ["name", "source_id", "score_lpv", "probs", "mh_cl", "mh_cl_err", "n_ref", "mh_own", "delta", "met", "age",
            "dist_plx_pc", "av", "M_RP", "p_dom", "a_dom", "lsp_dom", "lsp_any", "phot_g_mean_mag", "parallax", "plx_cl"]
    s[keep].to_csv(OUT / "members.csv", index=False)
    print(f"members (score>=3, M_RP<-2, plx ok): {len(s)} in {s.name.nunique()} clusters, LSP {int(s.lsp_dom.sum())}")

    # OCCAM check of the XP cluster scale
    import importlib.util
    sp = importlib.util.spec_from_file_location("f1", Path(__file__).resolve().parent / "01_fetch.py")
    f1 = importlib.util.module_from_spec(sp); sp.loader.exec_module(f1)
    oc = f1.occam_names(D / "occam_cluster-DR17.fits", pd.read_parquet(D / "ucc_clusters.parquet"))
    allcmh = cluster_mh(pd.read_parquet(D / "ucc_members.parquet"), pd.read_parquet(D / "xgb.parquet"),
                        set(pd.read_parquet(D / "lpv.parquet").source_id))
    allcmh.to_csv(OUT / "cluster_mh.csv", index=False)
    j = allcmh.merge(oc[["name", "FE_H", "QUAL"]], on="name").drop_duplicates("name")
    j = j[(j.QUAL >= 1) & np.isfinite(j.FE_H) & (j.n_ref >= 10)]
    j.to_csv(OUT / "occam_check.csv", index=False)
    occam = dict(n=len(j), r=float(np.corrcoef(j.mh_cl, j.FE_H)[0, 1]) if len(j) > 2 else None,
                 median_diff=float(np.median(j.mh_cl - j.FE_H)) if len(j) else None,
                 slope=float(np.polyfit(j.FE_H, j.mh_cl, 1)[0]) if len(j) > 2 else None)
    print("OCCAM check", occam)

    # prereg rule: |median diff| > 0.1 -> put the cluster values on the OCCAM (APOGEE) scale for test I
    c1, c0 = np.polyfit(j.FE_H, j.mh_cl, 1)
    occam["calibration"] = dict(c0=float(c0), c1=float(c1), applied=bool(abs(occam["median_diff"]) > 0.1))
    s["mh_cal"] = (s.mh_cl - c0) / c1
    res = dict(n_members=len(s), occam=occam)
    rb = test_b(s)
    rb["verdict"] = verdict_b(rb)
    res["B"] = rb
    ri = test_i(s, xcol="mh_cal" if occam["calibration"]["applied"] else "mh_cl")
    ri["raw_xp_scale"] = test_i(s)["beta"]
    ri["pass"] = bool(ri["beta"] / ri["sigma"] < -1.64)
    ri["consistent_with_apogee"] = bool(abs(ri["beta"] + 0.36) < 2 * ri["sigma"])
    res["I"] = ri
    print("B", rb)
    print("I", ri)

    rows = []
    def addb(name, dd, **kw):
        r = test_b(dd, **kw); rows.append(dict(test="B", variant=name, est=r["delta"], sigma=r["sigma"], n=r["n"], n_lsp=r["n_lsp"], n_cl=r["n_cl"]))
    def addi(name, dd, **kw):
        r = test_i(dd, **kw); rows.append(dict(test="I", variant=name, est=r["beta"], sigma=r["sigma"], n=r["n"], n_lsp=r["n_lsp"], n_cl=r["n_cl"]))
    s["bprp"] = s.phot_bp_mean_mag - s.phot_rp_mean_mag
    addb("main", s); addi("main (XP scale)", s); addi("main (OCCAM scale)", s, xcol="mh_cal")
    addb("+ BP-RP", s, extra=("bprp",))
    addb("+ log age", s, extra=("log_age",)); addi("+ log age", s, extra=("log_age",))
    addi("UCC isochrone met", s, xcol="met")
    addb("lsp_any flag", s.assign(lsp_dom=s.lsp_any)); addi("lsp_any", s, flag="lsp_any")
    s7 = sel(build(pmin=0.7)); addb("probs>=0.7", s7); addi("probs>=0.7", s7)
    sall = sel(build(good_only=False)); addb("incl. bad_oc", sall); addi("incl. bad_oc", sall)
    sne = sel(m, ext=False); addb("no extinction", sne); addi("no extinction", sne)
    s2 = sel(m, score=2); addb("score>=2", s2); addi("score>=2", s2)
    ref20 = s[s.n_ref >= 20]; addb("n_ref>=20", ref20); addi("n_ref>=20", ref20)

    # APOGEE own [Fe/H] for members (scale: XP cluster value; LSP vs non-LSP difference only)
    if len(sys.argv) > 1:
        ap = pd.read_parquet(sys.argv[1])[["source_id", "FE_H", "M_H"]]
        a = s.merge(ap, on="source_id")
        a = a[np.isfinite(a.FE_H)]
        a["delta"] = a.FE_H - a.mh_cl
        res["B_apogee"] = dict(n=len(a), n_lsp=int(a.lsp_dom.sum()),
                               mean_delta_lsp=float(a.loc[a.lsp_dom, "delta"].mean()) if a.lsp_dom.any() else None,
                               mean_delta_nonlsp=float(a.loc[~a.lsp_dom, "delta"].mean()) if (~a.lsp_dom).any() else None)
        if len(a) >= 15 and 3 <= a.lsp_dom.sum() <= len(a) - 3:
            addb("APOGEE own [Fe/H]", a)
        print("APOGEE members", res["B_apogee"])
    g = pd.read_csv(D / "gc_lpv_members.csv")
    g = g[g.member & (g.score_lpv >= 3) & ~g.ell & (g.M_RP < -2) & np.isfinite(g.feh) & np.isfinite(g.M_RP)]
    jt = pd.concat([s.assign(mh=s.mh_cal, gc=0.0)[["name", "lum", "mh", "gc", "lsp_dom"]],
                    g.assign(name=g.cluster, lum=g.M_RP, mh=g.feh, gc=1.0)[["name", "lum", "mh", "gc", "lsp_dom"]]], ignore_index=True)
    addi("joint OC+GC (+GC indicator)", jt, xcol="mh", extra=("gc",))
    addi("joint OC+GC (no indicator)", jt, xcol="mh")
    v = pd.DataFrame(rows)
    v.to_csv(OUT / "variants.csv", index=False)
    print(v.round(3).to_string())
    json.dump(res, open(OUT / "tests.json", "w"), indent=1)


if __name__ == "__main__":
    main()
