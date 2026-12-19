"""Figure for the SkyMapper test. Usage: python s03_figure.py SAMPLE.parquet STAGE4_APOGEE.parquet SMSS_TSV[,..] OUT.png"""
import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = pd.read_parquet(sys.argv[1]); a = pd.read_parquet(sys.argv[2])
def rd(f):
    t = pd.read_csv(f, sep="\t", comment="#", skiprows=[1, 2], dtype=str)
    t = t[t.Gaia.fillna("").str.strip().str.isdigit()].copy(); t["sid"] = t.Gaia.astype("int64")
    t["FE_SM"] = pd.to_numeric(t["[Fe/H]"], errors="coerce"); return t[["sid", "FE_SM"]]
sm = pd.concat([rd(f) for f in sys.argv[3].split(",")]).drop_duplicates("sid")
m = a.merge(sm, left_on="source_id", right_on="sid"); m = m[(m.FE_H_FLAG == 0) & np.isfinite(m.FE_H) & ~m.ell.astype(bool)]
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
q = pd.qcut(d.FE, 5); g = d.groupby(q, observed=True)
x = g.FE.median(); p = g.y.mean(); n = g.y.size(); e = np.sqrt(p * (1 - p) / n)
ax[0].errorbar(x, p, e, fmt="o", color="#1f5fa8", label="SkyMapper [Fe/H] (this test)")
xx = np.linspace(-2.2, 0.0, 50); p0 = d.y.mean(); l0 = np.log(p0 / (1 - p0)); xm = d.FE.mean()
ax[0].plot(xx, 1 / (1 + np.exp(-(l0 - 0.36 * 0.38 * (xx - xm)))), "--", color="#c0392b", label="expected if paper's effect,\ndiluted by noise (x0.38)")
ax[0].plot(xx, 1 / (1 + np.exp(-(l0 - 0.36 * (xx - xm)))), ":", color="gray", label="paper's effect, no dilution")
ax[0].set_xlabel("photometric [Fe/H] (SkyMapper, Huang+2022)"); ax[0].set_ylabel("LSP fraction"); ax[0].set_ylim(0.4, 0.85)
ax[0].set_title(f"{len(d)} warm luminous LPVs: beta = +0.05 +- 0.14"); ax[0].legend(fontsize=8)
c = np.where(m.lsp_dom.astype(bool), "#c0392b", "#1f5fa8")
ax[1].scatter(m.FE_H, m.FE_SM, c=c, s=18); ax[1].plot([-2.5, 0.5], [-2.5, 0.5], "k:")
ax[1].set_xlabel("APOGEE [Fe/H] (spectroscopy)"); ax[1].set_ylabel("SkyMapper [Fe/H] (photometry)")
ax[1].set_title(f"same LPVs in both: scatter {np.std(m.FE_SM - m.FE_H):.2f} dex (red=LSP)")
fig.tight_layout(); fig.savefig(sys.argv[4], dpi=130)
