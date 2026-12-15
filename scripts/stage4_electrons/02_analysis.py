"""P10 step 2: model comparison of docs/preregistration_p10_electrons.md.

Fe vs O vs electron-donor index (Saha weights, fixed by physics) vs flat Mg+Si+Fe.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "theory"))
from lsptheory.electrons import ELEMENTS, DONORS, donor_weights  # noqa: E402

OUT = ROOT / "results" / "stage4_electrons"
OUT.mkdir(parents=True, exist_ok=True)
LOG_PG = 2.5
T_FAC = 0.84
FILL = ["NA", "AL", "K", "CA", "SI", "MN", "CR", "NI"]   # imputed when missing/flagged
SYM = {"NA": "Na", "AL": "Al", "K": "K", "CA": "Ca", "SI": "Si", "MN": "Mn", "CR": "Cr", "NI": "Ni", "MG": "Mg"}


# ---------- fitting (same estimator as PR #19 03_analysis.py) ----------
def logit_fit(X, y, ridge=1e-4):
    X = np.asarray(X, float); y = np.asarray(y, float)
    b = np.zeros(X.shape[1])
    R = ridge * np.eye(X.shape[1]); R[0, 0] = 0
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b)))
        w = np.clip(mu * (1 - mu), 1e-12, None)
        H = X.T @ (X * w[:, None]) + R
        st = np.linalg.solve(H, X.T @ (y - mu) - R @ b)
        b += st
        if np.abs(st).max() < 1e-10:
            break
    mu = 1 / (1 + np.exp(-(X @ b)))
    H = X.T @ (X * (mu * (1 - mu))[:, None]) + R
    return b, np.linalg.inv(H)


def lum_bins(m):
    edges = np.arange(-9.0, -4.5 + 1e-9, 0.25)
    return np.clip(np.digitize(m, edges), 0, len(edges))


def design(d, covs, cats):
    k = d["lbin"].to_numpy()
    cols = [np.ones(len(d))] + [(k == c).astype(float) for c in cats[1:]]
    return np.column_stack(cols + [d[c].to_numpy(float) for c in covs]), len(cols)


def loglik(X, y, b):
    eta = X @ b
    return float(np.sum(y * eta - np.logaddexp(0, eta)))


def fit(d, covs, y="lsp_dom"):
    d = d.dropna(subset=covs)
    cats = sorted(set(d.lbin))
    X, off = design(d, covs, cats)
    yy = d[y].to_numpy(float)
    b, C = logit_fit(X, yy)
    ll = loglik(X, yy, b)
    r = {"n": len(d), "n_lsp": int(yy.sum()), "k": X.shape[1], "loglik": ll, "AIC": 2 * X.shape[1] - 2 * ll}
    for i, c in enumerate(covs):
        r[c] = b[off + i]; r[c + "_se"] = np.sqrt(C[off + i, off + i])
    return r


def cv_logloss(d, covs, y="lsp_dom", nfold=10, seed=10):
    d = d.dropna(subset=covs)
    rng = np.random.default_rng(seed)
    fold = np.empty(len(d), int)
    for c in sorted(set(d.lbin)):                      # stratified by luminosity bin
        idx = np.where(d.lbin.to_numpy() == c)[0]
        rng.shuffle(idx)
        fold[idx] = np.arange(len(idx)) % nfold
    cats = sorted(set(d.lbin))
    X, _ = design(d, covs, cats)
    yy = d[y].to_numpy(float)
    loss = 0.0
    for f in range(nfold):
        tr, te = fold != f, fold == f
        b, _ = logit_fit(X[tr], yy[tr], ridge=1e-2)
        eta = X[te] @ b
        loss += float(np.sum(np.logaddexp(0, eta) - yy[te] * eta))
    return loss / len(d)


# ---------- sample (PR #19 base(), main sample of its test 2) ----------
def base(s):
    q = (~s.mc) & (~s.ell.astype(bool)) & (s.SNR >= 70) & ((s.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
        & s.TEFF.between(3200, 4500) & (s.LOGG < 2.0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)
    carbon = (s.C_FE - s.O_FE) > 0.2
    return s[q & ~carbon.fillna(False)].copy()


def sample(s):
    b = base(s)
    p = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)]
    p = p[(p.O_FE_FLAG == 0) & (p.MG_FE_FLAG == 0) & np.isfinite(p.O_FE) & np.isfinite(p.MG_FE)].copy()
    p["lbin"] = lum_bins(p.MKs_plx.to_numpy())
    return p


def impute(p):
    fb = np.floor(p.FE_H / 0.25)
    p["n_imputed"] = 0
    for e in FILL:
        v, fl = p[f"{e}_FE"], p[f"{e}_FE_FLAG"]
        ok = np.isfinite(v) & (fl == 0)
        p[f"{e}_ok"] = ok
        med = v.where(ok).groupby(fb).transform("median")
        glob = v.where(ok).median()
        p[f"{e}_X"] = v.where(ok, med.fillna(glob))
        p["n_imputed"] += (~ok).astype(int)
    p["MG_X"] = p.MG_FE
    return p


def weight_table():
    T = np.arange(2600, 4000, 10.0)
    W = pd.DataFrame([donor_weights(t, LOG_PG) for t in T], index=T)
    return W


def electron_index(p, W, T_layer):
    Wt = np.column_stack([np.interp(T_layer, W.index.to_numpy(), W[c].to_numpy()) for c in W.columns])
    xh = {}
    for el in DONORS:
        up = el.upper()
        if el in ("Fe", "Ti", "Co", "V"):
            xh[el] = p.FE_H.to_numpy()
        else:
            xh[el] = (p[f"{up}_X"] + p.FE_H).to_numpy()
    tot = np.zeros(len(p))
    for j, el in enumerate(W.columns):
        tot += Wt[:, j] * 10 ** xh[el]
    return np.log10(tot)


def main():
    s = pd.read_parquet(ROOT / "data" / "stage4_electrons_stars.parquet")
    p = impute(sample(s))
    W = weight_table()
    W.to_csv(OUT / "saha_weights_logpg2.5.csv")
    T_layer = np.clip(np.round(T_FAC * p.TEFF.to_numpy() / 10) * 10, 2600, 3990)
    p["E_saha"] = electron_index(p, W, T_layer)
    p["E_3200"] = electron_index(p, W, np.full(len(p), 3200.0))
    eps = {e: 10 ** (ELEMENTS[e][0] - 12) for e in ("Mg", "Si", "Fe")}
    tot = sum(eps.values())
    p["E_flat"] = np.log10((eps["Mg"] * 10 ** (p.MG_FE + p.FE_H) + eps["Si"] * 10 ** (p.SI_X + p.FE_H)
                            + eps["Fe"] * 10 ** p.FE_H) / tot)
    p["O_H"] = p.FE_H + p.O_FE
    p["C_O"] = p.C_FE - p.O_FE
    p["MG_H"] = p.FE_H + p.MG_FE
    p["NACAAL_H"] = np.log10((10 ** (p.NA_X) * 10**(6.24 - 12) + 10 ** (p.CA_X) * 10**(6.34 - 12)
                              + 10 ** (p.AL_X) * 10**(6.45 - 12)) / (10**(6.24 - 12) + 10**(6.34 - 12) + 10**(6.45 - 12))) + p.FE_H
    p.to_parquet(OUT / "p10_sample.parquet")

    print(f"sample n={len(p)}, LSP={int(p.lsp_dom.sum())}")
    print("imputed per element (%):", {e: round(100 * (~p[f'{e}_ok']).mean(), 1) for e in FILL})
    for c in ["E_saha", "E_3200", "E_flat", "O_H"]:
        dd = p[c] - p.FE_H
        print(f"  corr({c},[Fe/H])={np.corrcoef(p[c], p.FE_H)[0,1]:.3f}  sd({c}-[Fe/H])={dd.std():.3f}")
    wmean = pd.Series(np.column_stack([np.interp(T_layer, W.index.to_numpy(), W[c].to_numpy()) for c in W.columns]).mean(0), index=W.columns)
    print("mean Saha weights in sample:", wmean.round(3).to_dict())

    models = {"M_Fe": ["FE_H"], "M_O": ["O_H"], "M_e": ["E_saha"], "M_flat": ["E_flat"], "M_e3200": ["E_3200"],
              "M_e+CO": ["E_saha", "C_O"], "M_e+Fe": ["E_saha", "FE_H"], "M_Mg": ["MG_H"], "M_NaCaAl": ["NACAAL_H"]}
    rows = []

    def run(tag, d, y="lsp_dom"):
        for name, covs in models.items():
            r = fit(d, covs, y=y)
            r.update(model=name, sample=tag, y=y, cv=cv_logloss(d, covs, y=y))
            rows.append(r)

    p = p.copy()
    run("main", p)
    run("main", p, y="lsp_any")
    comp = p[p.NA_ok & p.AL_ok & p.CA_ok & p.SI_ok]
    run("complete NaAlCaSi", comp)
    for lo, hi, tag in [(0, 3600, "T<=3600"), (3600, 3850, "3600-3850"), (3850, 9999, "T>3850")]:
        run(tag, p[(p.TEFF > lo) & (p.TEFF <= hi)])
    r = pd.DataFrame(rows)
    r["dAIC_vs_e"] = r.AIC - r.groupby(["sample", "y"]).apply(
        lambda g: g.loc[g.model == "M_e", "AIC"].iloc[0], include_groups=False).reindex(
        pd.MultiIndex.from_frame(r[["sample", "y"]])).to_numpy()
    r.to_csv(OUT / "model_comparison.csv", index=False)
    pd.set_option("display.width", 250)
    show = ["sample", "y", "model", "n", "n_lsp", "AIC", "dAIC_vs_e", "cv"]
    coef = [c for c in ["FE_H", "O_H", "E_saha", "E_flat", "E_3200", "C_O", "MG_H", "NACAAL_H"] if c in r]
    for c in coef:
        r[c + "±"] = r[c].round(2).astype(str) + "±" + r[c + "_se"].round(2).astype(str)
    print(r[show + [c + "±" for c in coef]].replace("nan±nan", "").round(4).to_string())
    explore(p)


def explore(p):
    """Post hoc (not preregistered): each [X/Fe] at fixed [Fe/H], versus the Saha prediction
    b_X = beta_e * w_X * 10^[X/Fe] / sum(...) ~ beta_e * w_X  (small offsets)."""
    W = pd.read_csv(OUT / "saha_weights_logpg2.5.csv", index_col=0)
    T_layer = np.clip(T_FAC * p.TEFF.to_numpy(), 2600, 3990)
    w = {c: np.interp(T_layer, W.index.to_numpy(), W[c].to_numpy()).mean() for c in W.columns}
    be = fit(p, ["E_saha"])["E_saha"]
    rows = []
    for el, col in [("Mg", "MG_FE"), ("Na", "NA_X"), ("Ca", "CA_X"), ("Al", "AL_X"), ("Si", "SI_X"), ("O", "O_FE")]:
        d = p if el in ("Mg", "O", "Si", "Ca") else p[p[f"{el.upper()}_ok"]]
        r = fit(d, ["FE_H", col])
        rows.append(dict(element=el, n=r["n"], b=r[col], se=r[col + "_se"], pred_saha=be * w.get(el, 0.0),
                         weight=w.get(el, 0.0)))
    joint = fit(p[p.NA_ok & p.AL_ok], ["FE_H", "MG_FE", "NA_X", "CA_X", "AL_X", "O_FE"])
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "element_coeffs_posthoc.csv", index=False)
    print("\nPost hoc: [X/Fe] coefficient at fixed [Fe/H] (one at a time) vs Saha share x beta_e=%.2f" % be)
    print(r.round(3).to_string())
    print("joint (Na & Al measured), n=%d:" % joint["n"],
          {k: f"{joint[k]:+.2f}±{joint[k + '_se']:.2f}" for k in ["FE_H", "MG_FE", "NA_X", "CA_X", "AL_X", "O_FE"]})


if __name__ == "__main__":
    main()
