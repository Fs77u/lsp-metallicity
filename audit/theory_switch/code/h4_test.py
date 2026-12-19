"""PREREG4.md tests (frozen in commit 9cf2062). Usage: python h4_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); sys.argv = [argv[0], argv[1], "x", "x"]
import importlib.util
spec = importlib.util.spec_from_file_location("st", str(Path(__file__).with_name("switch_test.py")))
st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st); sys.argv = argv
from t_common import beta  # noqa: E402
from auditlib.lspclass import as_array, eq10  # noqa: E402
inp, outd = Path(argv[2]), Path(argv[3]); Z = 2.58
RNG = np.random.default_rng(4)


def comps(f, ag, arv):
    """Per star: P_LSP, A_LSP, has_harm, A2/A1, A_RV at LSP comp, P_puls, A_puls."""
    f, ag, arv = as_array(f), as_array(ag), as_array(arv)
    m = min(len(f), len(ag)); f, ag = f[:m], ag[:m]
    arv = arv[:m] if len(arv) >= m else np.r_[arv, np.full(m - len(arv), np.nan)]
    harm = np.zeros(m, bool); parent = -np.ones(m, int)
    for i in range(m):
        for j in range(i):
            if not harm[j] and f[j] > 0 and abs(f[i] / f[j] - 2.0) < 2e-3:
                harm[i] = True; parent[i] = j; break
    fund = np.where(~harm & (f > 0) & np.isfinite(ag))[0]
    res = dict(P_LSP=np.nan, A_LSP=np.nan, has_harm=np.nan, R21=np.nan, ARV=np.nan, P_puls=np.nan, A_puls=np.nan)
    if len(fund) == 0:
        return res
    P = 1 / f[fund]; A = ag[fund]; lsp = eq10(P, A)
    if lsp.any():
        k = fund[lsp][np.argmax(A[lsp])]
        res.update(P_LSP=1 / f[k], A_LSP=ag[k], ARV=arv[k] if np.isfinite(arv[k]) and arv[k] > 0 else np.nan)
        h = np.where(parent == k)[0]
        hv = h[np.isfinite(ag[h]) & (ag[h] > 0)] if len(h) else h
        res["has_harm"] = float(len(hv) > 0); res["R21"] = float(ag[hv[0]] / ag[k]) if len(hv) else np.nan
    if (~lsp).any():
        k2 = fund[~lsp][np.argmax(A[~lsp])]; res.update(P_puls=1 / f[k2], A_puls=ag[k2])
    return res


def attach(D, sids, L):
    m = {int(s): (a, b, c) for s, a, b, c in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude)}
    rows = [comps(*m[int(s)]) if int(s) in m else comps(None, None, None) for s in sids]
    return pd.concat([D.reset_index(drop=True), pd.DataFrame(rows)], axis=1)


S_all, _ = st.load_main(inp)
X = pd.read_parquet(inp / "xp_galah_dr19.parquet"); xp = dict(zip(X.sid.astype(np.int64), X.mh_xgboost))
G = attach(S_all["GALAH"], S_all["GALAH"].source_id, pd.read_parquet(inp / "galah_lpv.parquet")); G["XP"] = G.sid.map(xp)
N = attach(S_all["DR19_noflag"], S_all["DR19_noflag"].sid, pd.read_parquet(inp / "lpv_cache_v10.parquet")); N["XP"] = N.sid.map(xp)
Araw = st.load_apogee(inp / "apogee_build.parquet")["APOGEE"]
A = attach(Araw, Araw.source_id, Araw[["source_id", "model_phot_frequency", "model_g_amplitude", "model_rv_amplitude"]]); A["XP"] = A.mh_xgboost
W = pd.read_csv(inp / "lpv_allwise.csv.gz"); W = W[W.w3sigmpro.notna() & (W.cc_flags.astype(str).str.len() >= 3)]
W = W[W.cc_flags.astype(str).str[2] == "0"].drop_duplicates("source_id")
wmap = dict(zip(W.source_id.astype(np.int64), W.k_m_2mass - W.w3mpro))
for D, idc in ((G, "source_id"), (N, "sid"), (A, "source_id")):
    D["E"] = D[idc].astype(np.int64).map(wmap)
    D["lPr"] = np.log10(D.P_LSP / D.P_puls); D["lP"] = np.log10(D.P_LSP); D["lAl"] = np.log10(D.A_LSP); D["lRV"] = np.log10(D.ARV)
SV = {"GALAH": G, "DR19": N, "APOGEE": A}


def run(met):
    out = {}
    for k, D in SV.items():
        D = D.dropna(subset=[met, "MKs"]).assign(M=lambda x: x[met]); L = D[np.isfinite(D.A_LSP)]
        r = {"n_hasLSP": int(len(L))}
        r["H1"] = st.ols(L.dropna(subset=["lPr"]), "lPr", ["M"], "M")
        r["H5"] = st.ols(L, "lP", ["M"], "M")
        h2 = L.dropna(subset=["has_harm"]); bb = beta(h2.assign(yH=h2.has_harm), covs=("M", "lAl"), y="yH", name="M")
        r["H2"] = {"n": bb["n"], "coef": bb["beta"], "se": bb["se"], "frac_harm": float(h2.has_harm.mean())}
        r["H2_R21_desc"] = st.ols(L.dropna(subset=["R21"]).assign(lR=lambda x: np.log10(x.R21)), "lR", ["M"], "M")
        h3 = L.dropna(subset=["E", "TEFF"]); r["H3"] = st.ols(h3, "E", ["M", "TEFF"], "M")
        r["H3_secondary"] = {"lAl_on_M": st.ols(h3, "lAl", ["M"], "M"), "lAl_on_M_given_E": st.ols(h3, "lAl", ["M", "E"], "M")}
        h6 = L.dropna(subset=["lRV"]); bR = st.ols(h6, "lRV", ["M"], "M"); bG = st.ols(h6, "lAl", ["M"], "M")
        bs = []
        for _ in range(300):
            s = h6.iloc[RNG.integers(0, len(h6), len(h6))]
            bs.append(st.ols(s, "lRV", ["M"], "M")["coef"] - st.ols(s, "lAl", ["M"], "M")["coef"])
        r["H6"] = {"b_RV": bR, "b_G": bG, "diff": {"coef": bR["coef"] - bG["coef"], "se": float(np.nanstd(bs))}}
        out[k] = r
    C = {}
    def cb(f):
        rs = [f(out[k]) for k in out]; c = st.comb(rs)
        b = np.array([x["coef"] for x in rs if np.isfinite(x["coef"])]); s = np.array([x["se"] for x in rs if np.isfinite(x["coef"])])
        c["chi2_het"] = float(((b - c["coef"]) ** 2 / s ** 2).sum()); c["per_survey_z"] = [float(x["coef"] / x["se"]) for x in rs]
        return c
    for h, f in (("H1", lambda r: r["H1"]), ("H5", lambda r: r["H5"]), ("H2", lambda r: r["H2"]), ("H3", lambda r: r["H3"]),
                 ("H6_bRV", lambda r: r["H6"]["b_RV"]), ("H6_bG", lambda r: r["H6"]["b_G"]), ("H6_diff", lambda r: r["H6"]["diff"]),
                 ("H2_R21", lambda r: r["H2_R21_desc"])):
        C[h] = cb(f)
    v = {}
    z1 = C["H1"]["sig"]; ci = (C["H1"]["coef"] - 2.58 * C["H1"]["se"], C["H1"]["coef"] + 2.58 * C["H1"]["se"])
    v["H1"] = "ratio depends on metallicity" if abs(z1) >= Z else ("no dependence" if -0.05 < ci[0] and ci[1] < 0.05 else "undetermined")
    z = C["H5"]["sig"]; v["H5"] = "supported" if z >= Z else ("opposite" if z <= -Z else "not detected")
    z = C["H2"]["sig"]; v["H2"] = "supported" if z <= -Z else ("opposite" if z >= Z else "not detected")
    z = C["H3"]["sig"]; v["H3"] = "dust rises with metallicity" if z >= Z else ("dust rises toward low metallicity" if z <= -Z else "no dependence detected")
    v["H6"] = ("brightness-only dependence" if C["H6_bG"]["sig"] <= -Z and C["H6_diff"]["sig"] >= Z
               else ("RV follows brightness" if C["H6_bRV"]["sig"] <= -Z else "undetermined"))
    return {"per_survey": out, "combined": C, "verdicts": v}


res = {"primary_XP": run("XP"), "secondary_surveyFE": run("FE")}
outd.mkdir(parents=True, exist_ok=True); (outd / "results_h4.json").write_text(json.dumps(res, indent=1, default=float))
for lab in ("primary_XP", "secondary_surveyFE"):
    print("=====", lab); R = res[lab]
    for h, c in R["combined"].items():
        print("%-8s %+.4f ± %.4f  z=%+.2f  het chi2=%.1f  per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], c["chi2_het"], [round(x, 1) for x in c["per_survey_z"]]))
    print(R["verdicts"])
    print({k: {h: R["per_survey"][k][h]["n"] for h in ("H1", "H5", "H2", "H3")} | {"H6": R["per_survey"][k]["H6"]["b_RV"]["n"]} for k in R["per_survey"]})
