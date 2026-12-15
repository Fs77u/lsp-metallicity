"""Check the Fourier convention of the DR4 LPV G model against epoch photometry
(50 stars), and measure the light-min vs RV-max phase directly from epoch data
(own sinusoid fits at the catalogue LSP / pulsation frequency) for stars that have
both epoch RV and epoch photometry."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from lib_epochs import read_zips, arr, model  # noqa: E402

W = Path("/home/user/work/rv")
ph = read_zips("ph")
ph = ph[ph.g_mag.notna()]
ph["rej"] = ph.get("variability_flag_g_reject", False)
rv = read_zips("rv")
rv = rv[rv.rv_validity_flag.astype(str) == "True"]
d = pd.read_parquet("/mnt/project-files/anomaly-data/lpv_rv.parquet",
                    columns=["SOURCE_ID", "model_phot_frequency", "model_g_amplitude", "model_g_phase"])
d = d.rename(columns={"SOURCE_ID": "source_id"}).merge(pd.read_parquet(W / "reftime.parquet"), on="source_id")
s = pd.read_parquet(W / "sample.parquet")
res = {k: [] for k in [("cos", 1), ("cos", -1), ("sin", 1), ("sin", -1)]}
own = []
for sid, g in ph.groupby("source_id"):
    r = d[d.source_id == sid]
    if not len(r):
        continue
    r = r.iloc[0]
    for k in res:
        m = model(g.g_obs_time, r.model_reference_time, arr(r.model_phot_frequency), arr(r.model_g_amplitude),
                  arr(r.model_g_phase), *k) + r.model_g_mean_mag
        res[k].append(np.corrcoef(m, g.g_mag)[0, 1])
    # own fit at LSP (or dominant) frequency, light and RV, common t0
    ss = s[s.source_id == sid].iloc[0]
    per = ss.p_lsp if ss.has_lsp and np.isfinite(ss.k_lsp) else ss.p_dom
    gv = rv[rv.source_id == sid]
    if len(gv) < 10 or not np.isfinite(per):
        continue
    f = 1 / per
    out = {}
    for name, t, y in (("g", g.g_obs_time.to_numpy(), g.g_mag.to_numpy()),
                       ("rv", gv.obs_time_rv.to_numpy(), gv.radial_velocity.to_numpy())):
        X = np.column_stack([np.ones(len(t)), np.cos(2 * np.pi * f * (t - 2500)), np.sin(2 * np.pi * f * (t - 2500)),
                             t - 2500])
        b, *_ = np.linalg.lstsq(X, y, rcond=None)
        out[name] = np.arctan2(b[2], b[1])  # max at theta = atan2
    delta = ((out["g"] - out["rv"]) / (2 * np.pi)) % 1  # light min (mag max) after RV max
    own.append(dict(source_id=sid, lsp=bool(ss.has_lsp and np.isfinite(ss.k_lsp)), delta_own=delta,
                    delta_cat=((ss.phrv_lsp - ss.ph_g_lsp) / (2 * np.pi)) % 1 if ss.has_lsp else
                    ((ss.phrv_dom - ss.ph_g_dom) / (2 * np.pi)) % 1))
for k, v in res.items():
    print("G convention", k, "n", len(v), "median r", round(float(np.nanmedian(v)), 3))
o = pd.DataFrame(own)
o["diff"] = ((o.delta_own - o.delta_cat + 0.5) % 1) - 0.5
print(o.round(3).to_string())
o.to_csv(Path(__file__).resolve().parents[2] / "results" / "stage3_rv" / "r3_own_vs_catalogue.csv", index=False)
