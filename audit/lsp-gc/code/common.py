"""Shared data assembly for lsp-gc (PREREG.md). Builds GC and field tables with A_puls in G/RP/BP/RV."""
import re, sys
from pathlib import Path
import numpy as np, pandas as pd
REPO = Path("/home/claude/fs77u/lsp-metallicity")
sys.path.insert(0, str(REPO / "audit"))
from auditlib.logit import lum_bins  # noqa: E402
D = Path("/mnt/project-files/lsp-gc/data"); TH = Path("/mnt/project-files/lsp-theory/inputs")
EDGES = np.arange(-9.0, -4.5 + 1e-9, 0.25)


def arr(v):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return np.array([])
    s = str(v).strip("()[] ").replace(",", " ").split()
    return np.array([float(x) if x.lower() not in ("nan", "--", "null") else np.nan for x in s])


def comp(f, g, rp, bp, rvf, rva):
    """A_puls component k* (largest G amp among non-LSP fundamentals; Eq. 10 LSP region) -> amplitudes in G,RP,BP,RV."""
    f, g = arr(f), arr(g)
    m = min(len(f), len(g))
    if m == 0:
        return (np.nan,) * 5
    f, g = f[:m], g[:m]
    rp, bp = arr(rp), arr(bp)
    harm = np.zeros(m, bool)
    for i in range(m):
        for j in range(i):
            if not harm[j] and f[j] > 0 and abs(f[i] / f[j] - 2.0) < 2e-3:
                harm[i] = True; break
    fund = np.where(~harm & (f > 0) & np.isfinite(g))[0]
    if len(fund) == 0:
        return (np.nan,) * 5
    P = 1 / f[fund]; A = g[fund]
    lsp = (A < 0.35) & (A < 1e-7 * P ** 2.5)
    if (~lsp).sum() == 0:
        return 0.0, np.nan, np.nan, np.nan, np.nan
    k = fund[~lsp][np.argmax(A[~lsp])]
    a_rp = rp[k] if len(rp) > k else np.nan
    a_bp = bp[k] if len(bp) > k else np.nan
    a_rv = np.nan
    rf, ra = arr(rvf), arr(rva)
    if len(rf) and len(ra):
        j = np.argmin(np.abs(rf[:len(ra)] - f[k]))
        if abs(rf[j] / f[k] - 1) < 0.01: a_rv = ra[j]
    return float(g[k]), float(a_rp), float(a_bp), float(a_rv), float(1 / f[k])


def bands():
    L = pd.read_parquet(D / "lpv_bands.parquet").drop_duplicates("source_id")
    out = [comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude,
                                  L.model_rv_frequency, L.model_rv_amplitude)]
    B = pd.DataFrame(out, columns=["Ap", "Ap_rp", "Ap_bp", "Ap_rv", "P_puls"]); B["source_id"] = L.source_id.to_numpy()
    B["score_dr4"] = L.score_lpv.to_numpy()
    ph = pd.read_parquet(D / "dr3_phot.parquet").drop_duplicates("source_id")
    tm = pd.read_parquet(D / "tmass.parquet").drop_duplicates("source_id")
    return B.merge(ph, on="source_id", how="left").merge(tm, on="source_id", how="left")


def harris():
    lines = (REPO / "data/ext/harris2010_mwgc.dat").read_text().splitlines()
    p2, p3 = {}, {}
    hdr2 = [i for i, l in enumerate(lines) if l.strip().startswith("ID") and "M_V,t" in l][0]
    hdr3 = [i for i, l in enumerate(lines) if l.strip().startswith("ID") and "r_h" in l][0]
    for l in lines[hdr2 + 1:]:
        if not l.strip(): 
            if p2: break
            continue
        t = l[12:].split()
        if len(t) >= 7: p2[l[:12].strip()] = float(t[6])
    for l in lines[hdr3 + 1:]:
        if not l.strip():
            if p3: break
            continue
        t = [x for x in l[55:].split() if not re.search("[a-z:]", x)]
        try: p3[l[:12].strip()] = float(t[1])
        except Exception: pass  # noqa: E722
    return p2, p3


def gc(score_min=3, mrp_max=-2.0):
    d = pd.read_csv(REPO / "results/stage2_massloss/gc_lpv_members.csv")
    d = d[d.member & ~d.ell.fillna(False).astype(bool) & np.isfinite(d.feh) & np.isfinite(d.M_RP) & (d.M_RP < mrp_max) & (d.score_lpv >= score_min)].copy()
    d = d.merge(bands().drop(columns=["phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "parallax", "phot_g_n_obs"]), on="source_id", how="left")
    d = d[np.isfinite(d.Ap)].copy()
    dm = 5 * np.log10(d.dist * 1000) - 5
    d["MKs"] = d.ks_m - dm - 0.36 * d.ebv
    d["col0"] = d.bp_rp0; d["FE"] = d.feh; d["grp"] = d.cluster
    mv, rh = harris(); d["MVt"] = d.harris_name.map(mv); d["r_h"] = d.harris_name.map(rh)
    d["ldist"] = np.log10(d.dist); d["lnobs"] = np.log10(d.phot_g_n_obs)
    return d


def field():
    B = bands()
    G = pd.read_parquet(TH / "h03_sample.parquet"); G["sv"] = "GALAH"; G["plx"] = G.parallax
    G["OFE"] = np.where(G.flag_o_fe == 0, G.o_fe, np.nan)
    N = pd.read_parquet(TH / "dr19_new_noflag_with_aspcap.parquet"); N["source_id"] = N.sid; N["sv"] = "DR19"
    N = N[~N.source_id.isin(G.source_id)].copy(); N["OFE"] = N.o_h - N.fe_h
    keep = ["source_id", "sv", "MKs", "FE", "plx", "ebv", "OFE", "y"]
    F = pd.concat([G[keep], N[keep]]).merge(B, on="source_id", how="left")
    F = F[np.isfinite(F.Ap)].copy()
    F["MRP"] = F.phot_rp_mean_mag - 5 * np.log10(100 / F.plx) - 1.83 * F.ebv
    F["col0"] = F.phot_bp_mean_mag - F.phot_rp_mean_mag - 1.34 * F.ebv
    F["grp"] = F.source_id
    return F
