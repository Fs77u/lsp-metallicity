"""PREREG2 light-curve pipeline (fixed in PREREG2.md). analyse(t, m, e, band) -> dict.
Run: python lcpipe.py asassn ASASSN_DIR OUT.parquet   |   python lcpipe.py gaia EPOCH_DIR OUT.parquet"""
import glob, json, os, sys
import numpy as np, pandas as pd
from astropy.timeseries import LombScargle
from multiprocessing import Pool
YR = 365.25

def clip(t, m, e):
    k = np.ones(len(m), bool)
    for _ in range(2):
        med = np.median(m[k]); s = 1.4826 * np.median(np.abs(m[k] - med))
        if s > 0: k = np.abs(m - med) < 5 * s
    return t[k], m[k], e[k]

def bad_alias(f, prev):
    for k in (1, 2):
        if abs(f - k / YR) < 0.0005: return True
    for fp in prev:
        for k in (1, 2):
            if abs(abs(f - fp) - k / YR) < 0.0005: return True
    return False

def analyse(t, m, e, band):
    nmin = 60 if band == "V" else 40
    out = {"n": len(t), "usable": False, "periods": [], "amps": [], "faps": []}
    if len(t) < nmin: return out
    t, m, e = clip(t, m, e)
    if len(t) < nmin or (t.max() - t.min()) < 1000: return out
    out.update(usable=True, n=len(t), span=float(t.max() - t.min()))
    # FIX 1 (sanity stage, before any slope; see RESULTS): remove a linear trend first and cap the period at 1500 d,
    # because the first sanity run put most dominant periods at the 2000-d grid edge (long-term drifts, not LSPs).
    fr = np.linspace(1 / 1500, 1 / 10, int((1 / 10 - 1 / 1500) * (t.max() - t.min()) * 10) + 10)
    tc = t - t.mean(); cl = np.polyfit(tc, m, 1, w=1 / e); res = m - np.polyval(cl, tc); prev = []
    out["sig_raw"] = float(1.4826 * np.median(np.abs(res - np.median(res)))); out["pow1"] = np.nan  # for PREREG4 R6 (output only)
    for it in range(3):
        ls = LombScargle(t, res, e, nterms=1); pw = ls.power(fr)
        order = np.argsort(pw)[::-1]; j = None
        for jj in order[:50]:
            if not bad_alias(fr[jj], prev): j = jj; break
        if j is None: break
        fap = float(ls.false_alarm_probability(pw[j], minimum_frequency=fr[0], maximum_frequency=fr[-1], method="baluev"))
        if it == 0: out["pow1"] = float(pw[j])
        if fap >= 1e-3: break
        f = fr[j]; X = np.c_[np.ones_like(t), np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)]
        c, *_ = np.linalg.lstsq(X / e[:, None], res / e, rcond=None)
        A = float(np.hypot(c[1], c[2])); res = res - X @ c; prev.append(f)
        out["periods"].append(float(1 / f)); out["amps"].append(A); out["faps"].append(fap)
    out["sig_res"] = float(1.4826 * np.median(np.abs(res - np.median(res))))
    out["alim"] = float(3 * out["sig_res"] * np.sqrt(2 / len(t)))
    return out

def classify(o, band, f=1.0):
    if not o["periods"]: return False, np.nan, np.nan
    i = int(np.argmax(o["amps"])); P, A = o["periods"][i], o["amps"][i]
    sc = 1.5 if band == "V" else 1.0
    return bool(A < 0.35 * sc and A < f * sc * 1e-7 * P ** 2.5), P, A

def ratio_lsp(o):
    P = np.array(o["periods"])
    return bool(any(4 <= P[i] / P[j] <= 15 for i in range(len(P)) for j in range(len(P)) if i != j))

def do_asassn(fn):
    sid = int(os.path.basename(fn).split(".")[0])
    try:
        meta = json.loads(open(fn).readline()[2:])
        d = pd.read_csv(fn, comment="#")
        for c in ("mag", "mag_err", "hjd"): d[c] = pd.to_numeric(d[c], errors="coerce")
        d = d[np.isfinite(d.mag) & np.isfinite(d.mag_err) & (d.mag_err <= 0.10) & (d.mag_err > 0)]
        if "camera" in d and len(d):
            d["mag"] = d.mag - d.groupby("camera").mag.transform("median") + d.mag.median()
        o = analyse(d.hjd.to_numpy() - 2450000, d.mag.to_numpy(), d.mag_err.to_numpy(), "V")
        o.update(source_id=sid, vmag=meta.get("mean_vmag"), blend=meta.get("blend")); return o
    except Exception as ex:  # noqa: BLE001
        return {"source_id": sid, "usable": False, "err": str(ex)[:80]}

def do_gaia_group(args):
    sid, d = args
    d = d[np.isfinite(d.g_mag) & (d.g_flux_over_error > 20)]
    e = 1.0857 / d.g_flux_over_error.to_numpy()
    o = analyse(d.g_obs_time.to_numpy(), d.g_mag.to_numpy(), e, "G"); o["source_id"] = int(sid); return o

def finish(rows, band, out):
    R = pd.DataFrame(rows)
    for f in (0.5, 1.0, 2.0):
        c = [classify(o, band, f) if o.get("usable") else (False, np.nan, np.nan) for o in rows]
        R[f"lsp_f{f}"] = [x[0] for x in c]
        if f == 1.0: R["p_dom"] = [x[1] for x in c]; R["a_dom"] = [x[2] for x in c]
    R["lsp_ratio"] = [ratio_lsp(o) if o.get("usable") else False for o in rows]
    R["variable"] = [bool(o.get("periods")) for o in rows]
    for c in ("periods", "amps", "faps"): R[c] = R[c].apply(lambda v: json.dumps(v) if isinstance(v, list) else "[]")
    R.to_parquet(out); print(band, len(R), "stars,", int(R.usable.sum()), "usable,", int(R.variable.sum()), "variable")

if __name__ == "__main__":
    kind, src, out = sys.argv[1:4]
    if kind == "asassn":
        fs = open(src).read().split() if src.endswith(".txt") else sorted(glob.glob(f"{src}/*.csv"))
        with Pool(8) as p: rows = p.map(do_asassn, fs, chunksize=20)
        finish(rows, "V", out)
    else:
        D = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f"{src}/b*.parquet"))])
        with Pool(8) as p: rows = p.map(do_gaia_group, list(D.groupby("source_id")), chunksize=20)
        finish(rows, "G", out)
