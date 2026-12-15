"""R1b injection check (post-hoc, does not change the registered verdict): add to each
star's real AL data the minimal binary orbit (edge-on, |A| = alpha_min, random node; and
an i=60 deg version with a = alpha_min/sin i, B = a cos i) phased with the RV model,
and recover Q with the same estimator. Recovery Q_inj - Q_true should be ~1 (edge-on)."""
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("r", ROOT / "scripts/stage3_rv/06_r1b_epoch_astrometry.py")
R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
rng = np.random.default_rng(11)
W = R.W
s = pd.read_parquet(W / "sample.parquet").merge(pd.read_parquet(W / "reftime.parquet"), on="source_id")
rows = []
for sid in pd.read_csv(W / "astro_targets.csv").source_id:
    f = W / "raw" / "ast1" / f"{sid}.csv"
    if not f.exists():
        continue
    x = R.transits(f)
    if len(x) < 20:
        continue
    r = s[s.source_id == sid].iloc[0]
    alpha = r.k_lsp * r.p_lsp * 86400 / (2 * np.pi) / R.KM_AU * r.parallax
    th = 2 * np.pi * r.frv_lsp * (x.t.to_numpy() - r.model_reference_time) + r.phrv_lsp
    base = R.fit(x, th)
    out = dict(source_id=sid, alpha=alpha, A2=base["A2"], tr=base["trA"])
    for name, inc in (("edgeon", 90.0), ("i60", 60.0)):
        a = alpha / np.sin(np.radians(inc))
        om = rng.uniform(0, 2 * np.pi)
        n = np.array([np.sin(om), np.cos(om)]); m = np.array([np.cos(om), -np.sin(om)])
        A = a * n; B = a * np.cos(np.radians(inc)) * m * rng.choice([-1, 1])
        sp, cp = np.sin(x.psi.to_numpy()), np.cos(x.psi.to_numpy())
        xi = x.copy()
        xi["al"] = x.al + np.cos(th) * (A[0] * sp + A[1] * cp) + np.sin(th) * (B[0] * sp + B[1] * cp)
        q = R.fit(xi, th)
        out[f"A2_{name}"], out[f"tr_{name}"] = q["A2"], q["trA"]
    rows.append(out)
d = pd.DataFrame(rows)
d.to_csv(R.OUT / "r1b_injection_stars.csv", index=False)
den = (d.alpha ** 2).sum()
res = dict(n=len(d), Q_true=(d.A2 - d.tr).sum() / den)
for name in ("edgeon", "i60"):
    res[f"Q_{name}"] = (d[f"A2_{name}"] - d[f"tr_{name}"]).sum() / den
pd.DataFrame([res]).to_csv(R.OUT / "r1b_injection.csv", index=False)
print(res)
