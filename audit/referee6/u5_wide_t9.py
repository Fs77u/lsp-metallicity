"""U5 (pre-registered 9a5512e): T9 on the wide sample itself. Inverts the XP distortions measured against APOGEE/clusters:
Z_corr = mean + (XP - mean - gamma*(logA_dom - median) - offset*y)/s. Wide sample as stage4_disk_halo gaia_table(poe=5) except
that the radial-velocity requirement (has_rv) cannot be applied (kinematics table not available): deviation, reported.
Usage: python u5_wide_t9.py STAGE3_STARS.parquet OUT.json"""
import json, sys
import numpy as np, pandas as pd
AKS_A0 = 0.078
s = pd.read_parquet(sys.argv[1])
d = s[~s.ell.astype(bool) & ~s.bulge.astype(bool) & ~s.mc.astype(bool) & (s.parallax_over_error > 5) & s.mh_xgboost.notna()].copy()
d["M_Ks"] = d.k_m_2mass - AKS_A0 * d.A0_map.fillna(0) + 5 * np.log10(d.parallax / 100)
d["G"] = d.phot_g_mean_mag - 10; d["lnobs"] = np.log10(d.phot_g_n_obs) - 2.8; d["la"] = np.log10(d.a_dom)
d = d[np.isfinite(d[["mh_xgboost", "M_Ks", "G", "lnobs", "la"]]).all(axis=1) & (d.M_Ks < -3.0)]
y = d.lsp_dom.astype(float).to_numpy()
edges = np.arange(-9.0, -3.0 + 1e-9, 0.25); k = np.digitize(d.M_Ks, edges); cats = sorted(set(k))
B = np.column_stack([np.ones(len(d))] + [(k == c).astype(float) for c in cats[1:]] + [d.G, d.lnobs])
def fit(z):
    X = np.column_stack([B, z]); b = np.zeros(X.shape[1]); R = 1e-6 * np.eye(X.shape[1])
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b))); w = np.clip(mu * (1 - mu), 1e-12, None)
        st = np.linalg.solve(X.T @ (X * w[:, None]) + R, X.T @ (y - mu) - R @ b); b += st
        if np.abs(st).max() < 1e-9: break
    mu = 1 / (1 + np.exp(-(X @ b))); C = np.linalg.inv(X.T @ (X * (mu * (1 - mu))[:, None]) + R)
    return float(b[-1]), float(np.sqrt(C[-1, -1]))
XP = d.mh_xgboost.to_numpy(float); m = XP.mean(); lac = d.la.to_numpy() - np.median(d.la)
o = {"n": int(len(d)), "n_lsp": int(y.sum()), "baseline (no correction)": fit(XP), "median logA LSP/non": [float(np.median(d.la[y == 1])), float(np.median(d.la[y == 0]))]}
grid = {}
for sc in (1.0, 0.77, 0.57):
    for g in (0.0, -0.23, -0.29):
        for off in (0.0, -0.020):
            z = m + (XP - m - g * lac - off * y) / sc
            grid[f"s={sc},gamma={g},offset={off}"] = fit(z)
o["grid"] = grid; o["primary (s=0.77,gamma=-0.23,offset=-0.02)"] = grid["s=0.77,gamma=-0.23,offset=-0.02"]
bs = [v[0] for v in grid.values()]; o["range of beta over grid"] = [min(bs), max(bs)]; o["all negative"] = bool(max(bs) < 0)
json.dump(o, open(sys.argv[2], "w"), indent=1); print(json.dumps(o, indent=1))
