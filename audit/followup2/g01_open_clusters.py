"""Open-cluster APOGEE bias test (pre-registered in PREREGISTRATION.md).
Usage: python g01_open_clusters.py UCC_ASSETS_DIR APOGEE_SLIM.parquet OUT.json [FRESH_BUILD.parquet]
"""
import glob, io, json, sys
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402
from auditlib.sample import STAR_BAD  # noqa: E402

rng = np.random.default_rng(1218)
ucc, apo_path, outp = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
c = pd.read_csv(ucc / "clusters_26061511.csv.gz")
m = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ucc / "members" / "*.csv.gz")))], ignore_index=True)
m = m.merge(c[["fnames", "bad_oc", "dist_plx_pc", "met", "age"]], left_on="name", right_on="fnames", how="left")
out = {"ucc_members": int(len(m)), "ucc_clusters": int(m.name.nunique())}

a = pd.read_parquet(apo_path)
a = a[a.GAIAEDR3_SOURCE_ID > 0]
a = a[(a.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("GAIAEDR3_SOURCE_ID")
flag = a.ASPCAPFLAG.fillna(0).astype(np.int64)
a = a[(a.SNR >= 70) & ((flag & STAR_BAD) == 0) & np.isfinite(a.FE_H) & (a.FE_H_FLAG == 0)]
a = a[~((a.C_FE - a.O_FE) > 0.2).fillna(False)]
ma = m.merge(a, left_on="Source", right_on="GAIAEDR3_SOURCE_ID", how="inner")
# a star can belong to several UCC clusters: keep the highest membership probability
ma = ma.sort_values("probs", ascending=False).drop_duplicates("Source")
out["ucc_members_with_good_APOGEE"] = int(len(ma))
gi = ma[ma.LOGG < 3.5]
out["... of which giants (logg<3.5)"] = int(len(gi))

# DR4 LPV rows for these giants. Primary lookup: the audit's fresh APOGEE x DR4 build (a02/a03, EDR3 -> DR4 through
# dr3_neighbourhood; covers APOGEE stars with M_K<-3.5 or cluster MEMBERFLAG). Giants not covered are looked up
# directly in the DR4 LPV table by id (DR4 id = DR3 id for >99% of these sources; see FOLLOWUP_REPORT sect. 0).
ids = gi.Source.to_numpy(np.int64)
fb = pd.read_parquet(sys.argv[4]) if len(sys.argv) > 4 else None
print(len(ids), "giant ids to look up", flush=True)
rows = []
if fb is not None:
    f2 = fb[fb.edr3_id.isin(ids)]
    out["giants covered by the fresh build"] = int(len(f2))
    rows.append(f2[f2.score_lpv.notna()][["edr3_id", "score_lpv", "model_phot_frequency", "model_g_amplitude",
                                          "model_rv_amplitude"]].assign(angular_distance=f2.angular_distance))
    rest = np.setdiff1d(ids, f2.edr3_id.to_numpy(np.int64))
else:
    rest = ids
import time  # noqa: E402
for ch in np.array_split(rest, max(1, len(rest) // 300 + 1)):
    if len(ch) == 0:
        continue
    q = ("SELECT source_id AS edr3_id, score_lpv, model_phot_frequency, model_g_amplitude, model_rv_amplitude "
         "FROM gaiadr4.vari_long_period_variable WHERE source_id IN (" + ",".join(map(str, ch)) + ")")
    for k in range(5):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=q))
            r.raise_for_status()
            rows.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas().rename(columns=str.lower)
                        .assign(angular_distance=0.0)); break
        except Exception as e:  # noqa: BLE001
            print("retry", len(ch), str(e)[:80], flush=True); time.sleep(10 * (k + 1))
    else:
        raise RuntimeError("chunk failed")
out["giants looked up directly by id"] = int(len(rest))
L = pd.concat(rows, ignore_index=True)
L = L.sort_values("angular_distance").drop_duplicates("edr3_id")
cls = []
for f, amp, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
    P, A, _ = split_fourier(f, amp)
    dom, anyp, i = classify(P, A)
    rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
    cls.append((dom, anyp, A[i] if i >= 0 else np.nan, P[i] if i >= 0 else np.nan, rv1))
L[["lsp_dom", "lsp_any", "a_dom", "p_dom", "a_rv1"]] = pd.DataFrame(cls, index=L.index)
L["ell"] = eq9(L.a_dom, L.a_rv1)
out["DR4 LPV rows among these giants (any score)"] = int(len(L))
gi = gi.merge(L[["edr3_id", "score_lpv", "lsp_dom", "lsp_any", "a_dom", "p_dom", "ell"]], left_on="Source", right_on="edr3_id", how="left")
gi["in_lpv"] = gi.score_lpv.notna()
gi["lpv3"] = (gi.score_lpv >= 3) & ~gi.ell.fillna(False).astype(bool) & gi.TEFF.between(3200, 4500)


def analyse(g, pmin=0.5, allow_bad=False, ref_logg=3.5, met_min=-0.5):
    g = g[g.probs >= pmin]
    if not allow_bad:
        g = g[g.bad_oc == "n"]
    ref = g[~g.in_lpv & (g.LOGG < ref_logg)].groupby("name").FE_H.agg(["median", "count", "std"])
    ref = ref[ref["count"] >= 3]
    disk = ref[ref["median"] > met_min]
    lp = g[g.lpv3 & g.name.isin(disk.index)].copy()
    lp["d"] = lp.FE_H - lp.name.map(disk["median"])
    lp["lsp"] = lp.lsp_dom.astype(bool)
    res = {"n_ref_clusters_disk": int(len(disk)), "n_LPV": int(len(lp)), "n_LSP": int(lp.lsp.sum()),
           "n_nonLSP_LPV": int((~lp.lsp).sum()),
           "median_within_cluster_sd_FeH(ref giants)": float(disk["std"].median()) if len(disk) else None,
           "stars": lp[["name", "Source", "FE_H", "d", "lsp", "TEFF", "LOGG", "a_dom", "p_dom", "probs"]].to_dict("records")}
    s = res["median_within_cluster_sd_FeH(ref giants)"]
    if s:
        res["N_LSP needed for sigma=0.015"] = int(np.ceil(2 * (s / 0.015) ** 2))
    if res["n_LSP"] >= 1:
        res["mean d (LSP)"] = float(lp.d[lp.lsp].mean())
    if res["n_nonLSP_LPV"] >= 1:
        res["mean d (non-LSP LPV)"] = float(lp.d[~lp.lsp].mean())
    if res["n_LSP"] >= 5:
        main = "delta_OC" if res["n_nonLSP_LPV"] >= 2 else "mean d (LSP)"
        cl = lp.name.unique(); vals = []
        for _ in range(2000):
            bb = pd.concat([lp[lp.name == x] for x in rng.choice(cl, len(cl))])
            if main == "delta_OC":
                if bb.lsp.sum() == 0 or (~bb.lsp).sum() == 0:
                    continue
                vals.append(bb.d[bb.lsp].mean() - bb.d[~bb.lsp].mean())
            else:
                if bb.lsp.sum() == 0:
                    continue
                vals.append(bb.d[bb.lsp].mean())
        est = (lp.d[lp.lsp].mean() - lp.d[~lp.lsp].mean()) if main == "delta_OC" else lp.d[lp.lsp].mean()
        se = float(np.std(vals, ddof=1))
        up = (est + 0.041) / se > 2
        down = est < 0 and est / se <= -2 and abs(est + 0.041) < 2 * se
        res.update({"main_quantity": main, "estimate": float(est), "se": se,
                    "verdict": "not explained by bias" if up else ("explained by bias" if down else "gray")})
    else:
        res["verdict"] = "not feasible (fewer than 5 LSP stars)"
    return res


out["OA main (probs>=0.5, bad_oc=n, [Fe/H]_ref>-0.5)"] = analyse(gi)
out["variant probs>=0.3"] = analyse(gi, pmin=0.3)
out["variant bad_oc included"] = analyse(gi, allow_bad=True)
out["variant probs>=0.3 + bad_oc, any metallicity"] = analyse(gi, pmin=0.3, allow_bad=True, met_min=-9)
out["variant ref giants logg<2.5"] = analyse(gi, ref_logg=2.5)
# context: how many LPVs of any score / any Teff are UCC members with APOGEE
out["context: UCC members with APOGEE that are in DR4 LPV table (any score)"] = int(gi.in_lpv.sum())
out["context: ... with score>=3"] = int((gi.score_lpv >= 3).sum())
json.dump(out, open(outp, "w"), indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
print(json.dumps({k: ({kk: vv for kk, vv in v.items() if kk != "stars"} if isinstance(v, dict) else v)
                  for k, v in out.items()}, indent=1, default=str))
