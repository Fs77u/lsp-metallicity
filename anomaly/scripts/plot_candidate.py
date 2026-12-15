"""当たり候補 1星の詳しい図: 光度曲線（時系列・RV周期で折りたたみ）と RV モデル

使い方: python anomaly/scripts/plot_candidate.py SOURCE_ID 光度曲線フォルダ
DR4 LPV のモデル規約: x(t) = mean + Σ A cos(2πf(t − model_reference_time) + φ)（RV・G 共通）
"""
import sys
import numpy as np, pandas as pd, requests, io
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib_fontja  # noqa: F401
sys.path.insert(0, "anomaly/scripts")
from lpvlib import parse_arr

sid = int(sys.argv[1]); lc = pd.read_csv(f"{sys.argv[2]}/{sid}.csv")
r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(
    REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
    QUERY=f"select model_reference_time from gaiadr4.vari_long_period_variable where source_id={sid}"), timeout=120)
t0 = float(pd.read_csv(io.StringIO(r.text)).iloc[0, 0])
d = pd.read_parquet("anomaly/data/lpv_rv.parquet").rename(columns=str.lower)
row = d[d.source_id == sid].iloc[0]
fv, av, pv = (parse_arr(row[c]) for c in ["model_rv_frequency", "model_rv_amplitude", "model_rv_phase"])
k = int(np.argmax(av)); P = 1 / fv[k]
rvm = lambda t: sum(a * np.cos(2 * np.pi * f * (t - t0) + p) for f, a, p in zip(fv, av, pv))  # noqa: E731

fig, axs = plt.subplots(1, 3, figsize=(16, 4.2))
cols = {"g": "k", "bp": "#3a6ea5", "rp": "#c0392b"}
for b, c in cols.items():
    t = pd.to_numeric(lc[f"{b}_obs_time"], errors="coerce"); m = pd.to_numeric(lc[f"{b}_mag"], errors="coerce")
    ok = t.notna() & m.notna(); t, m = t[ok], m[ok]
    m0 = m.median()
    axs[0].scatter(t, m - m0, s=6, c=c, label=b.upper())
    ph = ((t - t0) / P) % 1
    axs[1].scatter(ph, m - m0, s=6, c=c); axs[1].scatter(ph + 1, m - m0, s=6, c=c)
for a in axs[:2]:
    a.invert_yaxis(); a.set_ylabel("等級（中央値からの差）")
axs[0].set_xlabel("時刻 [BJD−2455197.5]"); axs[0].legend(frameon=False)
axs[1].set_xlabel(f"位相（RV周期 {P:.0f} 日で折りたたみ）")
tt = np.linspace(t0, t0 + 2 * P, 400)
axs[2].plot(((tt - t0) / P), row.radial_velocity + rvm(tt), c="#555")
axs[2].set_xlabel("位相"); axs[2].set_ylabel("視線速度モデル [km/s]")
axs[2].set_title(f"K={av[k]:.1f} km/s, P={P:.0f} 日", fontsize=9)
fig.suptitle(f"Gaia DR4 {sid}  G={row.phot_g_mean_mag:.1f}  BP−RP={row.bp_rp:.2f}  (l,b)=({row.l:.1f},{row.b:.1f})", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"anomaly/figs/candidate_{sid}.png", dpi=130); print("ok", P)
