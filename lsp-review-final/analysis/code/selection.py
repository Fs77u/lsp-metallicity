"""Referee selection-bias analysis: (a) Manski-type bounds on the parent-population slope from the GALAH universe;
(b) toy forward model of catalogue entry. Writes JSON to argv[1]."""
import sys, json
import numpy as np, pandas as pd
AUD = "/home/claude/fs77u/lsp-metallicity/audit"; sys.path.insert(0, AUD); sys.path.insert(0, AUD + "/referee5")
from t_common import beta as _beta, EDGES
def beta(*a, **k):
    try:
        return _beta(*a, **k)
    except Exception as e:
        return {"n": 0, "beta": float("nan"), "se": float("nan"), "err": str(e)[:60]}
from auditlib.lspclass import split_fourier
from auditlib.logit import fit_logit, design
U = pd.read_parquet("/mnt/project-files/lsp-entry/data/universe.parquet")
L = pd.read_parquet("/mnt/project-files/lsp-entry/data/galah_lpv_all.parquet")
L3 = L[L.score_lpv >= 3]
m = {int(s): (f, a) for s, f, a in zip(L3.source_id, L3.model_phot_frequency, L3.model_g_amplitude)}
def dom(s):
    if int(s) not in m: return np.nan
    P, A = split_fourier(*m[int(s)])[:2]; ok = np.isfinite(P) & np.isfinite(A) & (P > 0); P, A = P[ok], A[ok]
    if len(P) == 0: return 0.0
    i = np.argmax(A); return float((A[i] < 0.35) & (A[i] < 1e-7 * P[i] ** 2.5))
U = U.dropna(subset=["MKs", "FE"]).copy(); U = U[(U.MKs > -9) & (U.MKs < -4.5)]
U["entry"] = U.source_id.astype("Int64").isin(set(L3.source_id.astype(np.int64))).astype(float)
U["lsp"] = [dom(s) if e else np.nan for s, e in zip(U.source_id.fillna(-1), U.entry)]
out = {"n_universe": int(len(U)), "entry_fraction": float(U.entry.mean()),
       "beta_entry": beta(U, y="entry"),
       "beta_LSPdominant_among_entrants": beta(U[U.entry == 1], y="lsp"),
       "LSP_dominant_fraction_among_entrants": float(U.lsp.mean())}
# entry fraction by [Fe/H]
bins = [-3, -1.0, -0.6, -0.3, 0.0, 1]
U["fb"] = pd.cut(U.FE, bins)
out["by_FeH_bin"] = {str(k): {"n": int(len(g)), "entry": float(g.entry.mean()), "LSP|entry": float(g.lsp.mean()) if g.entry.sum() else None}
                     for k, g in U.groupby("fb", observed=True)}
# bounds: non-entrants all non-LSP / all LSP / constant p0 / FE-dependent
b = {}
for lab, fill in [("non-entrants LSP=0 (lower)", 0.0), ("non-entrants LSP=1 (upper)", 1.0)]:
    b[lab] = beta(U.assign(yall=U.lsp.fillna(fill)), y="yall")
rng = np.random.default_rng(7)
for p0 in [0.1, 0.2, 0.3, 0.4, 0.5]:
    bs = [beta(U.assign(yall=np.where(U.entry == 1, U.lsp, (rng.random(len(U)) < p0).astype(float))), y="yall")["beta"] for _ in range(20)]
    b["non-entrants constant p0=%.1f" % p0] = float(np.nanmean(bs))
# slope s (logit, per dex) of the non-entrant LSP rate that would make the parent slope zero, for base p0=0.3
lo = {}
for s in [-1.0, -0.5, 0.0, 0.5, 1.0, 1.5]:
    p = 1 / (1 + np.exp(-(np.log(0.3 / 0.7) + s * (U.FE - U.FE.median()))))
    bs = [beta(U.assign(yall=np.where(U.entry == 1, U.lsp, (rng.random(len(U)) < p).astype(float))), y="yall")["beta"] for _ in range(20)]
    lo["s=%+.1f" % s] = float(np.nanmean(bs))
b["non-entrant rate 0.3 at median [Fe/H] with logit slope s -> parent beta"] = lo
out["bounds"] = b

# (b) toy forward model: LSP occurrence independent of [Fe/H]
def toy(n=200000, q=0.45, gp=-0.18, gl=-0.2, entry_frac=None, c=-1.6, s=0.12, seed=1, ent_on="total", sel_noise=0.25):
    r = np.random.default_rng(seed)
    FE = r.normal(-0.45, 0.4, n); MK = r.uniform(-8, -4.5, n)
    lsp = r.random(n) < q
    lap = -1.75 + gp * (FE + 0.45) + r.normal(0, 0.35, n)     # log10 A_puls, median ~0.018 mag
    lal = -1.55 + gl * (FE + 0.45) + r.normal(0, 0.3, n)      # log10 A_LSP
    Ap = 10 ** lap; Al = np.where(lsp, 10 ** lal, 0.0)
    sig = np.sqrt(Ap ** 2 + Al ** 2) if ent_on == "total" else Ap
    pe = 1 / (1 + np.exp(-(np.log10(sig) + r.normal(0, sel_noise, n) - c) / s))
    ent = r.random(n) < pe
    dom = (lsp & (Al > Ap)).astype(float)
    D = pd.DataFrame({"MKs": MK, "FE": FE, "entry": ent.astype(float), "dom": dom, "lsp": lsp.astype(float)})
    E = D[D.entry == 1]
    return {"entry fraction": float(ent.mean()), "beta_entry": beta(D.sample(40000, random_state=1), y="entry")["beta"],
            "beta dominant, parent (no selection)": beta(D.sample(40000, random_state=2), y="dom")["beta"],
            "beta occurrence, among entrants": beta(E.sample(min(40000, len(E)), random_state=3), y="lsp")["beta"],
            "beta dominant, among entrants (paper estimand)": beta(E.sample(min(40000, len(E)), random_state=4), y="dom")["beta"]}
T = {}
T["A: amplitudes depend on [Fe/H] as measured (gp=-0.18, gl=-0.2), entry on total variability"] = toy()
T["B: no LSP-amplitude dependence (gl=0)"] = toy(gl=0.0)
T["C: no amplitude dependence at all (gp=gl=0): pure collider via LSP only"] = toy(gp=0.0, gl=0.0)
T["D: gp=-0.18, gl=-0.3, stricter entry (c=-1.45)"] = toy(gl=-0.3, c=-1.45)
T["E: entry on pulsation only (no collider path), gl=-0.2"] = toy(ent_on="puls")
T["F: gp=-0.36 (DR19-like), gl=-0.2"] = toy(gp=-0.36)
out["toy_forward_model"] = T
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
