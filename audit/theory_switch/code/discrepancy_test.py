"""PREREG3.md test (frozen in commit d22b9e4). Usage: python discrepancy_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR
Needs INPUT_DIR/xp_galah_dr19.parquet (fetched here from the Gaia archive if missing) and INPUT_DIR/apogee_build.parquet."""
import io, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from scipy import stats
argv = list(sys.argv); sys.argv = [argv[0], argv[1], "x", "x"]
import importlib.util
spec = importlib.util.spec_from_file_location("st", str(Path(__file__).with_name("switch_test.py")))
st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st); sys.argv = argv
from t_common import EDGES  # noqa: E402
inp, outd = Path(argv[2]), Path(argv[3])
S_all, _ = st.load_main(inp); G, N = S_all["GALAH"].copy(), S_all["DR19_noflag"].copy()
A = st.load_apogee(inp / "apogee_build.parquet")["APOGEE"].copy()

xpf = inp / "xp_galah_dr19.parquet"
if not xpf.exists():
    from astropy.table import Table
    from astropy.io.votable import parse_single_table
    ids = np.unique(np.concatenate([G.sid, N.sid])); parts = []
    for ch in np.array_split(ids, len(ids) // 3000 + 1):
        t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
        for k in range(5):
            try:
                r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                                  data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids",
                                            QUERY="SELECT u.sid, x.mh_xgboost FROM tap_upload.ids AS u JOIN external.xgboost_table1 AS x ON x.source_id=u.sid"),
                                  files={"ids": ("ids.xml", b.getvalue())})
                r.raise_for_status(); parts.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()); break
            except Exception as e:  # noqa: BLE001
                print("retry", str(e)[:100], flush=True); time.sleep(5 * (k + 1))
    pd.concat(parts).rename(columns=str.lower).to_parquet(xpf)
X = pd.read_parquet(xpf); xp = dict(zip(X.sid.astype(np.int64), X.mh_xgboost))
G["XP"] = G.sid.map(xp); N["XP"] = N.sid.map(xp); A["XP"] = A.mh_xgboost


def prep(D):
    D = D.dropna(subset=["MKs", "FE"]).copy(); D["lAl"] = np.log10(D.Al.where(D.hasL)); return D


def Sset(D):
    return D[(D.Ap >= st.SPLIT) & D.hasL]


def Wset(D):
    return D[(D.Ap > 0) & (D.Ap < st.SPLIT) & D.hasL]


def g(D, col="FE", w=None):
    d = D.assign(X_=D[col]).dropna(subset=["X_", "lAl"])
    return st.ols(d, "lAl", ["X_"], "X_") if w is None else wols(d, w.loc[d.index], "lAl", "X_")


def wols(d, w, ycol, xcol):
    lab = st.binlab(d.MKs.to_numpy()); X = np.column_stack([np.eye(lab.max() + 1)[lab], d[xcol].to_numpy(float)])
    X = X[:, X.any(0)]; y = d[ycol].to_numpy(float); w = np.asarray(w, float)
    XtWX = np.linalg.pinv((X.T * w) @ X); b = XtWX @ (X.T * w) @ y; e = y - X @ b
    n, k = X.shape; V = XtWX @ ((X.T * (w * e) ** 2) @ X) @ XtWX * n / max(n - k, 1)
    return {"n": int(n), "coef": float(b[-1]), "se": float(np.sqrt(V[-1, -1])), "n_eff": float(w.sum() ** 2 / (w ** 2).sum())}


def D_(a, b):
    d = a["coef"] - b["coef"]; se = float(np.hypot(a["se"], b["se"])); return {"coef": float(d), "se": se, "sig": d / se}


def verdict(dm, d0):
    if abs(dm["sig"]) < 2 and abs(dm["coef"]) <= 0.5 * abs(d0["coef"]):
        return "EXPLAINS"
    if abs(dm["coef"]) <= 0.75 * abs(d0["coef"]):
        return "PARTLY"
    return "DOES NOT EXPLAIN"


G, N, A = prep(G), prep(N), prep(A)
out = {}
base = {"gS": {k: g(Sset(D)) for k, D in (("GALAH", G), ("DR19", N), ("APOGEE", A))},
        "gW": {k: g(Wset(D)) for k, D in (("GALAH", G), ("DR19", N), ("APOGEE", A))}}
d0 = D_(base["gS"]["GALAH"], base["gS"]["DR19"]); out["baseline"] = base; out["Delta0"] = d0
out["Delta0_W"] = D_(base["gW"]["GALAH"], base["gW"]["DR19"])

# C1 XP on the same stars
Gx, Nx, Ax = G.dropna(subset=["XP"]), N.dropna(subset=["XP"]), A.dropna(subset=["XP"])
c1 = {"survey_FE_on_XP_stars": {k: g(Sset(D)) for k, D in (("GALAH", Gx), ("DR19", Nx), ("APOGEE", Ax))},
      "XP": {k: g(Sset(D), "XP") for k, D in (("GALAH", Gx), ("DR19", Nx), ("APOGEE", Ax))},
      "XP_W": {k: g(Wset(D), "XP") for k, D in (("GALAH", Gx), ("DR19", Nx), ("APOGEE", Ax))},
      "FE_W_on_XP_stars": {k: g(Wset(D)) for k, D in (("GALAH", Gx), ("DR19", Nx), ("APOGEE", Ax))}}
cal = {}
for k, D in (("GALAH", Gx), ("DR19", Nx), ("APOGEE", Ax)):
    s = Sset(D); sl, ic, r, p, se = stats.linregress(s.XP, s.FE); cal[k] = {"slope_FE_on_XP": sl, "se": se, "r": r, "n": int(len(s))}
c1["calibration_S_LSP_stars"] = cal
c1["Delta0_XPstars"] = D_(c1["survey_FE_on_XP_stars"]["GALAH"], c1["survey_FE_on_XP_stars"]["DR19"])
c1["Delta_XP"] = D_(c1["XP"]["GALAH"], c1["XP"]["DR19"])
c1["Delta_XP_W"] = D_(c1["XP_W"]["GALAH"], c1["XP_W"]["DR19"])
c1["verdict"] = verdict(c1["Delta_XP"], c1["Delta0_XPstars"]); out["C1"] = c1

# C2 reweight DR19 S to GALAH S
GS, NS = Sset(G).copy(), Sset(N).copy()
pool = np.log10(pd.concat([GS.Ap, NS.Ap])); q = np.quantile(pool, [1 / 3, 2 / 3])
for D in (GS, NS):
    D["cell"] = list(zip(np.digitize(D.MKs, EDGES[::2]), np.digitize(np.log10(D.Ap), q), np.digitize(D.TEFF, [3500, 3800])))
gsh = GS.cell.value_counts(normalize=True); nsh = NS.cell.value_counts(normalize=True)
lost = float(GS.cell.map(lambda c: c not in nsh.index).mean())
w = NS.cell.map(lambda c: gsh.get(c, 0.0) / nsh[c]); NSw = NS[w > 0]; w = w[w > 0]
c2 = {"DR19_reweighted": g(NSw, w=w), "GALAH": base["gS"]["GALAH"], "fraction_GALAH_S_in_cells_without_DR19": lost}
c2["Delta"] = D_(base["gS"]["GALAH"], c2["DR19_reweighted"]); c2["verdict"] = verdict(c2["Delta"], d0)
c2["medians"] = {k: {"MKs": float(D.MKs.median()), "TEFF": float(D.TEFF.median()), "logApuls": float(np.log10(D.Ap).median()),
                     "FE": float(D.FE.median()), "FE_sd": float(D.FE.std())} for k, D in (("GALAH", GS), ("DR19", NS), ("APOGEE", Sset(A)))}
out["C2"] = c2

# C3 common [Fe/H] range
rng = lambda D: D[D.FE.between(-1.0, 0.3)]  # noqa: E731
c3 = {"GALAH": g(Sset(rng(G))), "DR19": g(Sset(rng(N))), "APOGEE": g(Sset(rng(A)))}
c3["Delta"] = D_(c3["GALAH"], c3["DR19"]); c3["verdict"] = verdict(c3["Delta"], d0)
c3["Delta_W"] = D_(g(Wset(rng(G))), g(Wset(rng(N)))); out["C3"] = c3

# C4 chance
v = [base["gS"][k] for k in ("GALAH", "DR19", "APOGEE")]; m = st.comb(v)
chi2 = float(sum(((r["coef"] - m["coef"]) / r["se"]) ** 2 for r in v)); p = float(stats.chi2.sf(chi2, 2))
out["C4"] = {"mean": m, "chi2": chi2, "p": p, "verdict": "chance plausible" if p > 0.01 else ("not chance" if p < 0.001 else "unclear")}
outd.mkdir(parents=True, exist_ok=True); (outd / "results_discrepancy.json").write_text(json.dumps(out, indent=1, default=float))
pr = lambda d: "%+.3f ± %.3f (%.1fσ)" % (d["coef"], d["se"], d["sig"])  # noqa: E731
print("Delta0", pr(d0), "| W", pr(out["Delta0_W"]))
print("C1 base on XP stars", pr(c1["Delta0_XPstars"]), "XP", pr(c1["Delta_XP"]), c1["verdict"], "| XP W", pr(c1["Delta_XP_W"]))
print("   XP gS:", {k: round(v["coef"], 3) for k, v in c1["XP"].items()}, "cal:", {k: round(v["slope_FE_on_XP"], 2) for k, v in cal.items()})
print("C2", pr(c2["Delta"]), c2["verdict"], "lost", round(lost, 3), "neff", round(c2["DR19_reweighted"]["n_eff"]), c2["medians"])
print("C3", pr(c3["Delta"]), c3["verdict"], {k: round(c3[k]["coef"], 3) for k in ("GALAH", "DR19", "APOGEE")})
print("C4", out["C4"])
