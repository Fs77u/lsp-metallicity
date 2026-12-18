"""S6 vetoes (Gaia tables) and S7 NEOWISE test for stars that passed S4 and did not fail S5."""
import io, os, sys, time, numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
sys.path.insert(0, "scripts")
from irlc import neowise, ztf

def upload(q, ids, extra=None):
    cols = {"sid": np.asarray(ids, dtype=np.int64)}
    if extra: cols.update(extra)
    b = io.BytesIO(); Table(cols).write(b, format="votable")
    for _ in range(4):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=q),
                              files={"ids": ("ids.xml", b.getvalue())})
            r.raise_for_status()
            df = parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
            df.columns = [c.lower() for c in df.columns]
            return df
        except Exception as e:
            print("retry", str(e)[:100]); time.sleep(10)
    raise RuntimeError("upload failed")

def vetoes(ids):
    base = upload("""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.ruwe, g.ipd_frac_multi_peak,
      g.phot_variable_best_class FROM TAP_UPLOAD.ids AS i JOIN gaiadr4.gaia_source AS g ON g.source_id=i.sid""", ids)
    cls = upload("""SELECT c.source_id, c.classifier_best_class_name, c.classifier_best_class_prob, c.prob_microlensing, c.prob_yso
      FROM TAP_UPLOAD.ids AS i JOIN gaiadr4.vari_classifier_result AS c ON c.source_id=i.sid""", ids)
    ml = upload("""SELECT m.source_id FROM TAP_UPLOAD.ids AS i JOIN gaiadr4.vari_microlensing AS m ON m.source_id=i.sid""", ids)
    from concurrent.futures import ThreadPoolExecutor
    def cone(row):
        q = (f"SELECT source_id AS nid, phot_g_mean_mag AS gn FROM gaiadr4.gaia_source WHERE "
             f"1=CONTAINS(POINT(ra, dec), CIRCLE({row.ra}, {row.dec}, {2.0/3600}))")
        for _ in range(4):
            try:
                rr = requests.get("https://gea.esac.esa.int/tap-server/tap/sync", timeout=120,
                                  params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
                rr.raise_for_status(); df = pd.read_csv(io.StringIO(rr.text)); df["source_id"] = row.source_id
                return df[df.nid != row.source_id]
            except Exception: time.sleep(5)
        return pd.DataFrame(dict(nid=[], gn=[], source_id=[]))
    with ThreadPoolExecutor(8) as ex:
        nb = pd.concat(list(ex.map(cone, [r for _, r in base.iterrows()])))
    cls = cls.drop_duplicates("source_id", keep="first")
    d = base.merge(cls, on="source_id", how="left")
    d["in_microlensing"] = d.source_id.isin(ml.source_id)
    if len(nb):
        nb = nb.merge(base[["source_id", "phot_g_mean_mag"]], on="source_id")
        bright = nb[nb.gn < nb.phot_g_mean_mag].groupby("source_id").size()
        d["n_brighter_2as"] = d.source_id.map(bright).fillna(0).astype(int)
    else:
        d["n_brighter_2as"] = 0
    bad = {"CV", "SN", "AGN", "BLAZAR", "QSO", "GALAXY"}
    d["veto_class"] = d.classifier_best_class_name.astype(str).str.upper().isin(bad) & (d.classifier_best_class_prob > 0.5)
    d["s6_pass"] = ~(d.in_microlensing | d.veto_class | (d.n_brighter_2as > 0) | (d.ipd_frac_multi_peak > 10))
    return d

GAIA_T0_MJD = 55197.5 - 0.5 + 2400000.5 - 2400000.5  # Gaia time = BJD - 2455197.5 ; MJD = JD - 2400000.5
def gaia_to_mjd(t): return t + 2455197.5 - 2400000.5

def s7(row):
    """NEOWISE: visit-averaged W1/W2 vs template x(t). Excess expected brighter, >= G excess."""
    import os
    f = f"data/ir/{int(row.source_id)}.csv"
    if os.path.exists(f):
        n = pd.read_csv(f)
    else:
        try:
            n = neowise(row.ra, row.dec); n.to_csv(f, index=False)
        except Exception as e:
            return dict(ir_status="error")
    if len(n) == 0 or "w1mpro" not in n: return dict(ir_status="untested", n_ir=0)
    for c in ("w1mpro", "w2mpro", "qual_frame"): n[c] = pd.to_numeric(n[c], errors="coerce")
    n = n[(n.qual_frame > 0) & np.isfinite(n.w1mpro)]
    if len(n) < 10: return dict(ir_status="untested", n_ir=len(n))
    n["visit"] = np.round(n.mjd / 30).astype(int)
    v = n.groupby("visit").agg(mjd=("mjd", "mean"), w1=("w1mpro", "median"), w2=("w2mpro", "median"),
                               e1=("w1mpro", lambda x: 1.25*x.std()/np.sqrt(len(x)) if len(x) > 2 else 0.05),
                               e2=("w2mpro", lambda x: 1.25*x.std()/np.sqrt(len(x)) if len(x) > 2 else 0.05), k=("w1mpro", "size"))
    v = v[v.k >= 3]
    if len(v) < 4: return dict(ir_status="untested", n_ir=len(v))
    tm = v.mjd.values - (2455197.5 - 2400000.5)  # to Gaia time
    x = np.where(tm >= row.t0, np.exp(-(tm - row.t0)/(row.t_half/np.log(2))), 0.0)
    out = dict(ir_status="tested", n_ir=len(v))
    for b, e in (("w1", "e1"), ("w2", "e2")):
        yb = 10**(-0.4*(v[b].values - np.median(v[b].values))) - 1
        eb = np.maximum(v[e].values, 0.01) / 1.0857
        X = np.c_[np.ones(len(x)), x] / eb[:, None]
        p, *_ = np.linalg.lstsq(X, yb/eb, rcond=None); cov = np.linalg.inv(X.T @ X)
        out[f"a{b}"] = p[1]/row.A; out[f"e{b}"] = np.sqrt(cov[1, 1])/row.A
        out[f"snr_{b}"] = p[1]/np.sqrt(cov[1, 1])
    # pass: brighter, ratio >= 1 within errors, combined >= 3 sigma
    snr = np.nanmax([out["snr_w1"], out["snr_w2"]])
    has_x = x.max() > 0.05
    if not has_x: out["ir_status"] = "untested"; return out
    ok = snr >= 3 and max(out["aw1"] + 2*out["ew1"], out["aw2"] + 2*out["ew2"]) >= 1
    out["s7"] = "pass" if ok else ("fail" if (out["aw1"] + 3*out["ew1"] < 0.3) else "weak")
    return out

if __name__ == "__main__":
    if os.environ.get("VETTED", "1") == "1":  # post-hoc vetted values (docs/vetting.md)
        r = pd.read_parquet("data/vetted.parquet")
        r = r[r.v_pass & (r.v_s5 != "bluer")].copy()
        r["t0"], r["t_half"], r["A"], r["s5"] = r.v_t0, r.v_thalf, r.v_A, r.v_s5
        c = r
    else:
        r = pd.read_parquet("data/lc_results.parquet")
        c = r[(r.status == "ok") & (r.s4 == True) & (r.s5 != "bluer")].copy()
    print("S4 & not bluer:", len(c))
    v = vetoes(c.source_id.values)
    c = c.merge(v, on="source_id", how="left")
    print("S6 pass:", int(c.s6_pass.sum()))
    from concurrent.futures import ThreadPoolExecutor
    only_red = os.environ.get("ONLY_RED", "1") == "1"
    cc = c[c.s6_pass & ((c.s5 == "redder") | (not only_red))]
    sub = [r for _, r in cc.iterrows()]
    print("IR targets", len(sub), flush=True)
    with ThreadPoolExecutor(4) as ex:
        rows = [dict(source_id=r.source_id) | o for r, o in zip(sub, ex.map(s7, sub))]
    ir = pd.DataFrame(rows)
    c = c.merge(ir, on="source_id", how="left") if len(ir) else c
    c.to_parquet("data/s6s7.parquet")
    print(c.get("ir_status", pd.Series(dtype=str)).value_counts().to_string())
    if "s7" in c: print(c.s7.value_counts().to_string())
