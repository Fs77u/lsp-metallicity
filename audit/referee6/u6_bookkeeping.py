"""U6 (pre-registered 9a5512e) + U2. (a) 2,541 (Fig. 2, build_fresh) vs 2,557 (apogee_from_project) XP stars, star by star.
(b) GALAH LSP-nonLSP T_eff difference before matching. (U2) overlap no-XP x top-1% DFBETA (from referee5 T3), hypergeometric p.
Usage: python u6_bookkeeping.py BUILD_FRESH.parquet APOGEE_FROM_PROJECT.parquet H03.parquet XGB.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import hypergeom
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "referee5")); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import EDGES  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
bf, ap, gs, xg, outp = sys.argv[1:6]
F = base_cuts(pd.read_parquet(bf).query("score_lpv>=3")); P = base_cuts(pd.read_parquet(ap).query("score_lpv>=3"))
X = pd.read_parquet(xg); xm = dict(zip(X.sid.astype(np.int64), X.mh_xgboost))
o = {"n fresh / project": [len(F), len(P)], "XP in fresh (column) / project (column)": [int(F.mh_xgboost.notna().sum()), int(P.mh_xgboost.notna().sum())]}
F["xp_now"] = F.edr3_id.astype(np.int64).map(xm); P["xp_now"] = P.edr3_id.astype(np.int64).map(xm)
o["XP re-fetched by DR3 id: fresh / project"] = [int(F.xp_now.notna().sum()), int(P.xp_now.notna().sum())]
fk = set(F.loc[F.mh_xgboost.notna(), "APOGEE_ID"]); pk = set(P.loc[P.mh_xgboost.notna(), "APOGEE_ID"])
only_p = P[P.APOGEE_ID.isin(pk - fk)]; only_f = F[F.APOGEE_ID.isin(fk - pk)]
o["XP stars only in project table"] = int(len(only_p)); o["XP stars only in fresh table"] = int(len(only_f))
rows = []
for _, r in only_p.iterrows():
    f = F[F.APOGEE_ID == r.APOGEE_ID]
    why = "not in fresh sample" if len(f) == 0 else ("in fresh, mh_xgboost NaN; source_id fresh %s vs project %s" % (int(f.source_id.iloc[0]), int(r.source_id)))
    if len(f) and np.isfinite(f.xp_now.iloc[0]): why += "; XP exists for its DR3 id (column not filled in fresh build)"
    rows.append({"APOGEE_ID": r.APOGEE_ID, "source_id": int(r.source_id), "edr3_id": int(r.edr3_id), "reason": why})
o["per star (project-only)"] = rows
if len(F) != len(P):
    o["stars in project not fresh"] = sorted(set(P.APOGEE_ID) - set(F.APOGEE_ID)); o["stars in fresh not project"] = sorted(set(F.APOGEE_ID) - set(P.APOGEE_ID))
# (b) GALAH
G = pd.read_parquet(gs); lab = np.digitize(G.MKs, EDGES); Bm = pd.get_dummies(lab, drop_first=True).astype(float).to_numpy()
for nm, cols in [("raw mean difference", []), ("at fixed M_Ks bin", [Bm]), ("at fixed M_Ks bin and [Fe/H]", [Bm, G.FE.to_numpy()[:, None]])]:
    M = np.column_stack([np.ones(len(G)), G.y.to_numpy(float)] + cols); c, *_ = np.linalg.lstsq(M, G.teff.to_numpy(float), rcond=None)
    res = G.teff - M @ c; s2 = (res**2).sum() / (len(G) - M.shape[1]); cov = s2 * np.linalg.pinv(M.T @ M)
    o[f"GALAH LSP-nonLSP Teff, {nm}"] = [float(c[1]), float(np.sqrt(cov[1, 1]))]
# U2
t3 = json.load(open(Path(__file__).resolve().parents[1] / "referee5/results/t_apogee.json"))["T3"]
ntop, nov = t3["top 1% |DFBETA|: n, overlap with no-XP stars"]; nmiss = t3["n with / without XP"][1]; N = sum(t3["n with / without XP"])
o["U2 overlap"] = {"top1%": ntop, "noXP": nmiss, "N": N, "observed": nov, "expected": ntop * nmiss / N, "P(>=obs)": float(hypergeom.sf(nov - 1, N, nmiss, ntop)),
                   "beta without top1%": t3["beta without top 1%"], "beta without both": t3["beta without top 1% and without no-XP stars"]}
json.dump(o, open(outp, "w"), indent=1, default=str); print(json.dumps({k: v for k, v in o.items() if k != "per star (project-only)"}, indent=1, default=str)[:3000]); print(rows[:20])
