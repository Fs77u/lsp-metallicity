"""R3: globular-cluster checks requested by the referee (pre-registered, audit/referee3/PREREGISTRATION.md, 153dd93).
Usage: python r3_gc.py GC_MEMBERS.csv GC_2MASS.csv HARRIS_RH.tsv OUT.json
GC_2MASS.csv: Gaia DR3 tmass_psc_xsc_best_neighbour x tmass_original_valid (source_id, j_m, ks_m).
HARRIS_RH.tsv: VizieR VII/202 (ID, Rh in arcmin)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, lum_bins, bootstrap  # noqa: E402

gm, tm, hr, outp = sys.argv[1:5]
d = pd.read_csv(gm)
d = d[d.member & ~d.ell.fillna(False).astype(bool) & np.isfinite(d.feh) & np.isfinite(d.M_RP) & (d.M_RP < -2)].copy()
t = pd.read_csv(tm).drop_duplicates("source_id")
d = d.merge(t[["source_id", "ks_m"]], on="source_id", how="left")
d["MKs"] = d.ks_m - 0.31 * d.ebv - 5 * np.log10(d.dist * 100)
d["DK"] = d.MKs - (-6.92 - 0.62 * d.feh)
h = pd.read_csv(hr, sep="\t", comment="#", skiprows=[0], dtype=str)
h = h[~h.ID.str.startswith("-")]
h = h[pd.to_numeric(h.Rh, errors="coerce").notna()]
rh = {s.replace(" ", "").upper(): float(r) for s, r in zip(h.ID.str.strip(), h.Rh)}
d["rh"] = d.harris_name.astype(str).str.replace(" ", "").str.upper().map(rh)
d["lsp"] = d.lsp_dom.fillna(False).astype(float)
d["cls"] = np.select([(d.score_lpv == 1) & d.p_dom.isna(), d.score_lpv == 1, d.score_lpv == 2, d.score_lpv == 3, d.score_lpv == 4],
                     ["s1 no period", "s1 period", "s2", "s3", "s4"], "other")


def fit(dd, L="M_RP", lo=-5.0, hi=-2.0, w=0.5):
    lab = lum_bins(dd[L].to_numpy(), w, lo, hi, min_count=15)
    X, n, _ = design(dd, ["feh"], bins=lab)
    return fit_logit(X, dd.lsp.to_numpy(float), n, maxiter=300)


def est(dd, nboot=500, **kw):
    r = fit(dd, **kw); b, se = r.coef("feh")
    def f(idx):
        rr = fit(dd.iloc[idx], **kw)
        return rr.coef("feh")[0] if rr.converged else np.nan
    v, fails = bootstrap(f, dd.cluster.to_numpy(), n_boot=nboot, seed=11)
    v = v[np.isfinite(v)]
    return {"n": int(len(dd)), "n_cl": int(dd.cluster.nunique()), "beta": b, "se_hess": se,
            "se_clboot": float(np.std(v, ddof=1)), "boot_fail": int(fails)}


out = {}
# (a) composition
bins = [-2.6, -1.5, -1.0, -0.6, 0.4]
d["fbin"] = pd.cut(d.feh, bins)
comp = d.groupby(["fbin", "cls"], observed=False).agg(n=("lsp", "size"), lsp_rate=("lsp", "mean")).reset_index()
tot = d.groupby("fbin", observed=False).size()
comp["share"] = comp.apply(lambda r: r.n / tot[r.fbin] if tot[r.fbin] else np.nan, axis=1)
out["(a) composition"] = [{"feh_bin": str(r.fbin), "class": r.cls, "n": int(r.n), "share": float(r.share),
                           "lsp_rate": (float(r.lsp_rate) if r.n else None)} for r in comp.itertuples()]
# which class reverses the sign: add classes cumulatively
s3 = d[d.score_lpv >= 3]
out["(a) beta, score>=3"] = est(s3)
out["(a) beta, score>=2"] = est(d[d.score_lpv >= 2])
out["(a) beta, score>=2 + s1 with period"] = est(d[(d.score_lpv >= 2) | (d.cls == "s1 period")])
out["(a) beta, all (score>=1)"] = est(d)
out["(a) beta, score>=3 + s1 no period"] = est(d[(d.score_lpv >= 3) | (d.cls == "s1 no period")])
# share of score>=3 among members vs feh: logit P(score>=3) ~ feh with M_RP bins
dd = d.copy(); dd["lsp"] = (dd.score_lpv >= 3).astype(float)
out["(a) P(score>=3 | member) vs [Fe/H]"] = est(dd, nboot=300)
dd["lsp"] = (dd.cls == "s1 no period").astype(float)
out["(a) P(score=1, no period | member) vs [Fe/H]"] = est(dd, nboot=300)
# (b) luminosity in Delta K
k3 = s3[np.isfinite(s3.DK)]
out["(b) score>=3, M_RP bins, stars with 2MASS"] = est(k3)
out["(b) score>=3, DeltaK bins"] = est(k3, L="DK", lo=float(np.floor(k3.DK.min())), hi=float(np.ceil(k3.DK.max())))
# (c) leave-one-out and exclusions
loo = []
for c in s3.cluster.unique():
    r = fit(s3[s3.cluster != c]); loo.append((str(s3[s3.cluster == c].name.iloc[0]), r.coef("feh")[0]))
loo.sort(key=lambda x: x[1])
out["(c) leave-one-cluster-out min/max"] = [loo[0], loo[-1]]
excl = ["NGC_5139", "NGC_6715", "NGC_6388", "NGC_6441", "Terzan_5"]
m = ~s3.name.astype(str).str.contains("|".join(excl))
out["(c) without wCen, M54, NGC6388, NGC6441, Terzan5"] = est(s3[m])
# (d) crowding
out["(d) clusters with r_h"] = int(s3.rh.notna().sum())
out["(d) r > 2 r_h"] = est(s3[s3.r_arcmin > 2 * s3.rh])
out["(d) r > 1 r_h"] = est(s3[s3.r_arcmin > s3.rh])
z = lambda r: r["beta"] / r["se_clboot"]
ok = z(out["(a) beta, score>=3"]) <= -2 and z(out["(c) without wCen, M54, NGC6388, NGC6441, Terzan5"]) <= -2 and z(out["(d) r > 2 r_h"]) <= -2
out["verdict"] = "survives" if ok else "fragile"
Path(outp).write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: v for k, v in out.items() if k != "(a) composition"}, indent=1, default=float))
