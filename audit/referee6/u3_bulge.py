"""U3 (pre-registered 9a5512e): bulge DR4 (-0.32) vs OGLE (-0.94) on the same stars; sign at fixed Delta K.
Inputs rebuilt with audit/bulge_band b01/b02 (data/bb_match.parquet, data/bb_dr4.parquet). Preprocessing copied from b03.
Usage: python u3_bulge.py STAGE3_STARS.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls
m = pd.read_parquet(ROOT / "data/bb_match.parquet"); g = pd.read_parquet(ROOT / "data/bb_dr4.parquet")
d = m.merge(g, left_on="g_source_id", right_on="source_id", how="inner", suffixes=("", "_dr4"))
d = d[~d.ell_flag & ~d.g_ell.astype(bool) & np.isfinite(d.g_mh_xgboost) & np.isfinite(d.g_k_m_2mass)].copy()
d["mh"] = d.g_mh_xgboost.astype(float)
def mat(col, w=6):
    M = np.full((len(d), w), np.nan)
    for i, v in enumerate(d[col].to_numpy()):
        if v is not None and hasattr(v, "__len__"): a = np.asarray(v, float)[:w]; M[i, :len(a)] = a
    return M
F = mat("model_phot_frequency")[:, 0::2]; PG = np.where(F > 0, 1 / F, np.nan); AG = mat("model_g_amplitude")[:, 0::2]
PO = d[["P1", "P2", "P3"]].to_numpy(float); AO = d[["A1", "A2", "A3"]].to_numpy(float)
Ps = np.nanmin(np.where(PO > 8, PO, np.nan), 1)
lspl = (PO > 150) & (PO < 3000) & (PO >= 5 * Ps[:, None])
d["ogle_lsp_dom"] = lspl[:, 0]; d["ogle_lsp_any"] = lspl.any(1); d["dr4_lsp_dom"] = d.g_lsp_dom.astype(bool)
idx = np.arange(len(d))
# DR4 dominant (largest G amplitude) and OGLE-style rule on DR4 periods
kd = np.nanargmax(np.where(np.isfinite(AG), AG, -1), 1); Pd = PG[idx, kd]; Ad = AG[idx, kd]
Psg = np.nanmin(np.where(PG > 8, PG, np.nan), 1)
d["dr4_periods_ogle_rule"] = (Pd > 150) & (Pd < 3000) & (Pd >= 5 * Psg)
d["dr4_eq10_recomp"] = (Ad < 0.35) & (Ad < 1e-7 * Pd ** 2.5)
# Eq. 10 on OGLE dominant period with I amplitude converted to G (median A_G/A_I = 0.69 from bulge_band, same-LSP stars)
d["ogle_periods_eq10"] = (0.69 * AO[:, 0] < 0.35) & (0.69 * AO[:, 0] < 1e-7 * PO[:, 0] ** 2.5)
d["A_Kmap"] = 0.11 * d.g_A0_map.fillna(0); d["MK"] = d.g_k_m_2mass - d.A_Kmap - 14.57
d["dK"] = d.MK - (-6.92 - 0.62 * d.mh); d["G"] = d.phot_g_mean_mag
d["P_ogle_dom"] = PO[:, 0]
C = d[(d.type != "Mira") & d.MK.between(-8, -5)].copy()
def b(D, f, lum="MK"):
    X = np.column_stack([np.ones(len(D)), D.mh, D[lum], D.A_Kmap]); y = D[f].astype(float).to_numpy()
    if len(D) < 50 or y.min() == y.max(): return {"n": int(len(D))}
    bb, se = logistic_irls(X, y); return {"n": int(len(D)), "frac": float(y.mean()), "beta": float(bb[1]), "se": float(se[1])}
def bbins(D, f, lum):
    e = np.arange(D[lum].min() - 0.01, D[lum].max() + 0.26, 0.25); k = np.digitize(D[lum], e); cats = sorted(set(k))
    X = np.column_stack([np.ones(len(D))] + [(k == c).astype(float) for c in cats[1:]] + [D.mh]); y = D[f].astype(float).to_numpy()
    bb, se = logistic_irls(X, y); return {"n": int(len(D)), "beta": float(bb[-1]), "se": float(se[-1])}
o = {"n matched non-ELL with mh,K": int(len(d)), "n S4 (non-Mira, -8<M_K<-5)": int(len(C))}
o["reproduce S4"] = {f: b(C, f) for f in ["ogle_lsp_dom", "ogle_lsp_any", "dr4_lsp_dom"]}
ct = pd.crosstab(C.ogle_lsp_dom, C.dr4_lsp_dom); o["(a) confusion OGLE-dom (rows) x DR4-dom (cols)"] = {f"{i}/{j}": int(ct.loc[i, j]) for i in ct.index for j in ct.columns}
agree = C[C.ogle_lsp_dom == C.dr4_lsp_dom]; o["(a) agreed stars, common label"] = b(agree, "dr4_lsp_dom")
o["(a) definition swap: Eq10 on OGLE periods/amps"] = b(C, "ogle_periods_eq10")
o["(a) definition swap: OGLE rule on DR4 periods"] = b(C, "dr4_periods_ogle_rule")
o["(a) DR4 Eq10 recomputed from Fourier (check)"] = b(C, "dr4_eq10_recomp")
# mixed groups
for lab, sub in [("OGLE yes, DR4 no", (C.ogle_lsp_dom) & (~C.dr4_lsp_dom)), ("OGLE no, DR4 yes", (~C.ogle_lsp_dom) & (C.dr4_lsp_dom))]:
    o[f"(a) {lab}: n, median mh, median P_ogle_dom, median G"] = [int(sub.sum()), float(C.mh[sub].median()), float(C.P_ogle_dom[sub].median()), float(C.G[sub].median())]
o["(a) median mh: both LSP / neither"] = [float(C.mh[C.ogle_lsp_dom & C.dr4_lsp_dom].median()), float(C.mh[~C.ogle_lsp_dom & ~C.dr4_lsp_dom].median())]
# (b) period and magnitude halves (period from OGLE dominant)
for lab, sub in [("P_ogle_dom<1000", C.P_ogle_dom < 1000), ("P_ogle_dom>=1000", C.P_ogle_dom >= 1000),
                 ("G bright half", C.G <= C.G.median()), ("G faint half", C.G > C.G.median())]:
    o[f"(b) {lab}"] = {f: b(C[sub], f) for f in ["ogle_lsp_dom", "dr4_lsp_dom"]}
# (c) fixed Delta K vs fixed M_K, bins, bulge and field
o["(c) bulge, M_K bins"] = {f: bbins(C, f, "MK") for f in ["ogle_lsp_dom", "dr4_lsp_dom"]}
Cd = d[(d.type != "Mira") & d.dK.between(-1.5, 2.0)].copy()
o["(c) bulge, dK bins (-1.5<dK<2)"] = {f: bbins(Cd, f, "dK") for f in ["ogle_lsp_dom", "dr4_lsp_dom"]}
o["(c) bulge, M_K bins on the same dK-selected stars"] = {f: bbins(Cd, f, "MK") for f in ["ogle_lsp_dom", "dr4_lsp_dom"]}
w = pd.read_parquet(sys.argv[1]); w = w[~w.bulge.astype(bool) & ~w.mc.astype(bool) & ~w.ell.astype(bool) & (w.b.abs() > 10) & (w.parallax_over_error > 5) & w.mh_xgboost.notna()].copy()
w["MK"] = w.k_m_2mass - 0.078 * w.A0_map.fillna(0) + 5 * np.log10(w.parallax / 100); w["mh"] = w.mh_xgboost; w["dK"] = w.MK - (-6.92 - 0.62 * w.mh)
w = w[np.isfinite(w.MK)]
wk = w[w.MK.between(-8, -5)]; wd = w[w.dK.between(-1.5, 2.0)]
o["(c) field |b|>10, M_K bins (-8<M_K<-5)"] = bbins(wk, "lsp_dom", "MK"); o["(c) field |b|>10, dK bins"] = bbins(wd, "lsp_dom", "dK")
o["(c) field |b|>10, M_K bins on dK-selected"] = bbins(wd, "lsp_dom", "MK")
json.dump(o, open(sys.argv[2], "w"), indent=1, default=float); print(json.dumps(o, indent=1, default=float))
