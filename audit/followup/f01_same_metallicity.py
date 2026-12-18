"""Follow-up test 1 (pre-registered): measure the LSP-specific [Fe/H] offset directly in groups of stars that
share one metallicity (APOGEE DR17 cluster members; wide binaries).

1a (main): LPVs (score_lpv>=3) that are APOGEE cluster members (MEMBER column), base_cuts applied.
   [Fe/H] = cluster fixed effect + delta*LSP + g*M_Ks ; cluster bootstrap (2000).
1b: controls = all non-LSP giants of the same cluster (non-LPV giants included) + Teff term.
Sensitivity (not pre-registered, labelled as such): distance cuts of base_cuts (parallax/error>5, M_Ks<-4.5)
   dropped, M_Ks replaced by K (same distance within a cluster) -- most globular-cluster members fail the
   parallax cut, so the pre-registered sample may be tiny.
1c: wide binaries: APOGEE stars within 30" of an LPV, parallax and proper motion consistent within 2 sigma
   (and |d plx|<0.2 mas) in Gaia DR3, both with ASPCAP [Fe/H].
Usage: python f01_same_metallicity.py FRESH_TABLE APOGEE_SLIM OUT.json
"""
import io, json, sys
from pathlib import Path
import numpy as np, pandas as pd, requests
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.sample import base_cuts, STAR_BAD  # noqa: E402

rng = np.random.default_rng(181218)
TARGET, D_FIELD = 0.015, -0.041


def fe_fit(df, covs):
    """OLS with cluster fixed effects; returns delta (LSP coefficient)."""
    cl = pd.factorize(df.MEMBER)[0]
    X = [np.eye(cl.max() + 1)[cl], df[["lsp"]].to_numpy(float)]
    for c in covs:
        v = df[c].to_numpy(float); X.append((v - v.mean())[:, None])
    X = np.hstack(X)
    b, *_ = np.linalg.lstsq(X, df.FE_H.to_numpy(float), rcond=None)
    return b[cl.max() + 1]


def informative(df):
    g = df.groupby("MEMBER").lsp.agg(["sum", "count"])
    keep = g[(g["sum"] > 0) & (g["sum"] < g["count"])].index
    return df[df.MEMBER.isin(keep)].copy()


def run(df, covs, nb=2000):
    df = informative(df)
    if df.lsp.sum() < 2 or df.MEMBER.nunique() < 2:
        return {"n": int(len(df)), "n_lsp": int(df.lsp.sum()), "n_clusters": int(df.MEMBER.nunique()),
                "delta": None, "note": "too few informative clusters"}
    d0 = fe_fit(df, covs)
    cls = df.MEMBER.unique(); vals = []
    groups = {c: df[df.MEMBER == c] for c in cls}
    for _ in range(nb):
        pick = rng.choice(cls, len(cls))
        bb = pd.concat([groups[c].assign(MEMBER=f"{c}#{j}") for j, c in enumerate(pick)])
        bb = informative(bb)
        if bb.lsp.sum() < 1 or bb.MEMBER.nunique() < 1:
            continue
        vals.append(fe_fit(bb, covs))
    se = float(np.std(vals, ddof=1))
    up = (d0 - D_FIELD) / se > 2
    down = (d0 < 0) and (d0 / se <= -2) and abs(d0 - D_FIELD) < 2 * se
    v = "not explained by bias" if up else ("explained by bias" if down else "gray")
    per = df.groupby("MEMBER").apply(lambda g: pd.Series({
        "n_lsp": int(g.lsp.sum()), "n_ctrl": int((g.lsp == 0).sum()),
        "dFe": float(g.FE_H[g.lsp == 1].mean() - g.FE_H[g.lsp == 0].mean())}), include_groups=False)
    return {"n": int(len(df)), "n_lsp": int(df.lsp.sum()), "n_clusters": int(df.MEMBER.nunique()),
            "delta": float(d0), "se": se, "n_boot_ok": len(vals), "verdict": v,
            "se_over_target": se / TARGET, "per_cluster": per.reset_index().to_dict("records")}


s = pd.read_parquet(sys.argv[1])
s["MEMBER"] = s.MEMBER.astype(str).str.strip()
mem = s[(s.MEMBER != "") & (s.MEMBER != "None") & (s.MEMBER != "nan")].copy()
out = {"n_member_rows_in_fresh_table": int(len(mem)), "n_member_LPV_score3": int((mem.score_lpv >= 3).sum())}
# ---- 1a main (pre-registered): LPVs only, base_cuts
lp = mem[mem.score_lpv >= 3]
d = base_cuts(lp); d["lsp"] = d.lsp_dom.astype(float)
out["1a (main): LPV members, base_cuts, +M_Ks"] = run(d, ["MKs"])


def relaxed(df):
    """base_cuts without the distance cuts (sensitivity)."""
    flag = df.ASPCAPFLAG.fillna(0).astype(np.int64)
    q = (~df.mc.astype(bool)) & (~df.ell.astype(bool)) & (df.SNR >= 70) & ((flag & STAR_BAD) == 0) \
        & df.TEFF.between(3200, 4500) & (df.LOGG < 2.0) & np.isfinite(df.FE_H) & (df.FE_H_FLAG == 0) \
        & ~((df.C_FE - df.O_FE) > 0.2).fillna(False)
    o = df[q].copy(); o["FE_H"] = o.FE_H.astype(float); o["Kc"] = o.K.astype(float)
    return o


r = relaxed(lp); r["lsp"] = r.lsp_dom.astype(float)
out["1a sensitivity: no distance cuts, +K"] = run(r, ["Kc"])
out["1a sensitivity: no distance cuts, no luminosity term"] = run(r, [])
# ---- 1b: all non-LSP giants of the same cluster as controls (+Teff)
allm = mem.copy()
allm["ell"] = allm.ell.fillna(False); allm["mc"] = allm.mc.fillna(False)
allm["lsp_dom"] = allm.lsp_dom.fillna(False) & (allm.score_lpv >= 3)
b = base_cuts(allm); b["lsp"] = b.lsp_dom.astype(float)
out["1b: all member giants, base_cuts, +M_Ks +Teff"] = run(b, ["MKs", "TEFF"])
rb = relaxed(allm); rb["lsp"] = rb.lsp_dom.astype(float)
out["1b sensitivity: no distance cuts, +K +Teff"] = run(rb, ["Kc", "TEFF"])

# ---- sensitivity (not pre-registered): drop systems with an intrinsic [Fe/H] spread
SPREAD = {"Omegacen", "M54", "M22", "FORNAX", "SCULPTOR", "URMINOR", "SEXTANS", "CARINA", "DRACO", "BOOTES1", "SGR"}
for name, df, cv in [("1a main", d, ["MKs"]), ("1a no distance cuts", r, ["Kc"]),
                     ("1b main", b, ["MKs", "TEFF"]), ("1b no distance cuts", rb, ["Kc", "TEFF"])]:
    out[f"{name}, mono-metallic clusters only (drop omega Cen, M54, M22, dSphs)"] = run(df[~df.MEMBER.isin(SPREAD)], cv)

# ---- 1c: wide binaries (APOGEE-APOGEE pairs within 30")
a = pd.read_parquet(sys.argv[2])
flag = a.ASPCAPFLAG.fillna(0).astype(np.int64)
a = a[(a.GAIAEDR3_SOURCE_ID > 0) & np.isfinite(a.FE_H) & (a.FE_H_FLAG == 0) & ((flag & STAR_BAD) == 0) & (a.SNR >= 70)]
a = a.sort_values("SNR", ascending=False).drop_duplicates("GAIAEDR3_SOURCE_ID")
L = d  # pre-registered LPV side: base_cuts LPV sample of the fresh build (all LPVs, not only members)
L = base_cuts(s[s.score_lpv >= 3])
from scipy.spatial import cKDTree  # noqa: E402


def xyz(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


t = cKDTree(xyz(a.RA.to_numpy(float), a.DEC.to_numpy(float)))
pairs = t.query_ball_point(xyz(L.RA.to_numpy(float), L.DEC.to_numpy(float)), r=np.radians(30 / 3600))
cand = [(L.edr3_id.iloc[i], a.GAIAEDR3_SOURCE_ID.iloc[j]) for i, js in enumerate(pairs) for j in js
        if a.GAIAEDR3_SOURCE_ID.iloc[j] != L.edr3_id.iloc[i]]
out["1c candidate APOGEE pairs within 30 arcsec of an LPV"] = len(cand)
if cand:
    ids = np.unique(np.ravel(cand)).astype(np.int64)
    from astropy.table import Table
    from astropy.io.votable import parse_single_table
    bio = io.BytesIO(); Table({"sid": ids}).write(bio, format="votable")
    q = ("SELECT g.source_id, g.parallax, g.parallax_error, g.pmra, g.pmra_error, g.pmdec, g.pmdec_error "
         "FROM tap_upload.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id = u.sid")
    rq = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                       data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=q),
                       files={"ids": ("ids.xml", bio.getvalue())})
    g = parse_single_table(io.BytesIO(rq.content)).to_table().to_pandas().rename(columns=str.lower).set_index("source_id")
    good = []
    fe = a.set_index("GAIAEDR3_SOURCE_ID").FE_H
    lsp = L.set_index("edr3_id").lsp_dom
    for i1, i2 in cand:
        if i1 not in g.index or i2 not in g.index:
            continue
        x, y = g.loc[i1], g.loc[i2]
        ok = abs(x.parallax - y.parallax) < min(0.2, 2 * np.hypot(x.parallax_error, y.parallax_error))
        ok &= abs(x.pmra - y.pmra) < 2 * np.hypot(x.pmra_error, y.pmra_error)
        ok &= abs(x.pmdec - y.pmdec) < 2 * np.hypot(x.pmdec_error, y.pmdec_error)
        if ok:
            good.append({"lpv": int(i1), "mate": int(i2), "lsp": bool(lsp.loc[i1]), "dFe": float(fe.loc[i1] - fe.loc[i2])})
    out["1c bound pairs (plx & pm consistent)"] = good
json.dump(out, open(sys.argv[3], "w"), indent=1, default=float)
print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != "per_cluster"})
                  for k, v in out.items()}, indent=1, default=float))
