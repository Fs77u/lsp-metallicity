"""Summary figure for B2: (a) light-min phase after RV max, LSP vs Mira; (b) R1b Q."""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; R = ROOT / "results" / "stage3_rv"
s = pd.read_parquet("/home/user/work/rv/sample.parquet")
l = pd.read_csv(R / "r3_lsp_delta.csv.gz").delta
m = s[~s.has_lsp & s.k_dom.notna() & (s.a_dom > 0.4)]
md = ((m.phrv_dom - m.ph_g_dom) / (2 * np.pi)) % 1
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
b = np.linspace(0, 1, 21)
ax[0].hist(l, b, density=True, alpha=.7, label=f"LSP (n={len(l)})", color="#3b6ea5")
ax[0].hist(md, b, density=True, histtype="step", lw=2, label=f"Mira pulsation (n={len(md)})", color="#c0504d")
ax[0].axvspan(0, 0.5, color="0.9", zorder=0, label="naive binary+cloud window")
ax[0].set_xlabel("light minimum, cycles after RV maximum"); ax[0].set_ylabel("density"); ax[0].legend(fontsize=8)
ax[0].set_title("R3: light vs velocity phase")
d = pd.read_csv(R / "r1b_stars.csv"); inj = pd.read_csv(R / "r1b_injection.csv").iloc[0]
rng = np.random.default_rng(0)
def q(t, v="true"):
    num = (t[f"A2_{v}"] - t[f"trA_{v}"]).to_numpy(); den = (t.alpha ** 2).to_numpy()
    bs = [num[i].sum() / den[i].sum() for i in (rng.integers(0, len(t), len(t)) for _ in range(2000))]
    return num.sum() / den.sum(), np.std(bs)
items = [("all 500", q(d)), ("G<9.5", q(d[d.G < 9.5])), ("G>=9.5", q(d[d.G >= 9.5])),
         ("placebo f x1.37", q(d, "freq137")), ("injected binary\n(edge-on)", (inj.Q_edgeon, q(d)[1]))]
x = np.arange(len(items))
ax[1].errorbar(x, [v[0] for _, v in items], [v[1] for _, v in items], fmt="o", capsize=4, color="k")
ax[1].axhspan(1, 1.6, color="#f4cccc", label="binary minimum (Q>=1)")
ax[1].axhline(0, color="0.5", lw=.8)
ax[1].set_xticks(x, [n for n, _ in items], fontsize=8); ax[1].set_ylabel("Q = observed / binary-minimum wobble$^2$")
ax[1].set_title("R1b: Gaia epoch astrometry, RV-phased wobble"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(R / "b2_summary.png", dpi=130)
