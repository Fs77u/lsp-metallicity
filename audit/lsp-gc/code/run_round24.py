"""Round 24 (PREREG24.md): GC amplitude dependence with cluster [Fe/H] as y vs field ANN."""
import json
import numpy as np, pandas as pd
import common as c
rng = np.random.default_rng(2424)
G = c.gc(); G = G[(G.Ap > 0) & np.isfinite(G.MKs) & np.isfinite(G.col0) & np.isfinite(G.P_puls)].copy()
G["lA"] = np.log10(G.Ap); G["lP"] = np.log10(G.P_puls)
lab = c.lum_bins(G.MKs.to_numpy(), 0.5, float(np.floor(G.MKs.min())), float(np.ceil(G.MKs.max())), min_count=15)
X = np.column_stack([pd.get_dummies(lab).to_numpy(float), G.col0, G.lP, G.lA]); Y = G.feh.to_numpy(float)
b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]
cl = G.cluster.to_numpy(); u = np.unique(cl); idx = {k: np.where(cl == k)[0] for k in u}; bs = []
for _ in range(1000):
    s = np.concatenate([idx[k] for k in rng.choice(u, len(u))]); bs.append(np.linalg.lstsq(X[s], Y[s], rcond=None)[0][-1])
gc = [float(b), float(np.std(bs, ddof=1)), int(len(G)), int(len(u))]
r20 = json.load(open("/mnt/project-files/lsp-gc/results/round20_results.json")); r21 = json.load(open("/mnt/project-files/lsp-gc/results/round21_results.json"))
f = {"DR19": r20["V43b field DR19"]["b_logA"], "GALAH": r20["V43b field GALAH"]["b_logA"], "APOGEE": r21["H46 APOGEE field"]["ANN"][:2]}
w = np.array([1 / v[1] ** 2 for v in f.values()]); fm = float(sum(wi * v[0] for wi, v in zip(w, f.values())) / w.sum()); fs = float(w.sum() ** -0.5)
d = gc[0] - fm; sd = float(np.hypot(gc[1], fs))
out = {"GC b (cluster [Fe/H] on log A)": gc, "field ANN": f, "field mean": [fm, fs], "GC - field": [d, sd, d / sd],
       "verdict": "AGREE" if abs(d) < 2 * sd else ("DISAGREE" if abs(d) > 3 * sd else "grey")}
json.dump(out, open("/mnt/project-files/lsp-gc/results/round24_results.json", "w"), indent=1); print(json.dumps(out, indent=1))
