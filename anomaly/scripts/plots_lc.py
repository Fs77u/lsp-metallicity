"""残り候補の光度曲線カード（一次スクリーニング用）

使い方: python anomaly/scripts/plots_lc.py anomaly/known/remaining.csv 光度曲線フォルダ
出力: anomaly/figs/lc_{list}_{n}.png（1枚16星）, anomaly/known/remaining_lcstats.csv
黒=G、赤=RP、青=BP（それぞれ中央値をそろえて重ねる。明るいほど上）。
LPV は破線で主周期・LSP周期の長さを示す。
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib_fontja  # noqa: F401

cand = pd.read_csv(sys.argv[1]); lcdir = sys.argv[2]
os.makedirs("anomaly/figs", exist_ok=True)
stats = []
for lst, grp in cand.groupby("list"):
    grp = grp.sort_values("rank").reset_index(drop=True)
    for page in range(0, len(grp), 16):
        sub = grp.iloc[page:page + 16]
        fig, axs = plt.subplots(4, 4, figsize=(18, 13))
        for ax, (_, r) in zip(axs.flat, sub.iterrows()):
            f = f"{lcdir}/{int(r.source_id)}.csv"
            if not os.path.exists(f):
                ax.set_title(f"#{r['rank']} 取得失敗"); continue
            d = pd.read_csv(f)
            t = d.g_obs_time; g = d.g_mag
            ok = g.notna()
            st = dict(source_id=int(r.source_id), list=lst, n_g=int(ok.sum()))
            ax.plot(t[ok], g[ok], "k.", ms=3, label="G")
            for b, c in [("rp", "r"), ("bp", "b")]:
                m = d[f"{b}_mag"].notna()
                if m.sum() > 5:
                    y = d[f"{b}_mag"][m] - d[f"{b}_mag"][m].median() + g[ok].median()
                    ax.plot(d[f"{b}_obs_time"][m], y, c + ".", ms=2, alpha=.5)
            both = ok & d.rp_mag.notna()
            st["corr_g_rp"] = np.corrcoef(g[both], d.rp_mag[both])[0, 1] if both.sum() > 5 else np.nan
            st["g_range"] = np.nanpercentile(g[ok], 95) - np.nanpercentile(g[ok], 5) if ok.sum() > 5 else np.nan
            st["rp_range"] = np.nanpercentile(d.rp_mag.dropna(), 95) - np.nanpercentile(d.rp_mag.dropna(), 5) if d.rp_mag.notna().sum() > 5 else np.nan
            stats.append(st)
            ax.invert_yaxis()
            ttl = f"#{r['rank']} {int(r.source_id)}  G={r.phot_g_mean_mag:.1f} b={r.b:.0f}°"
            if "f_logP" in r and pd.notna(r.get("f_logP")):
                ttl += f"\nP={10**r.f_logP:.0f}d"
                if pd.notna(r.get("f_logP_long")):
                    ttl += f" LSP?={10**r.f_logP_long:.0f}d"
                t0 = t[ok].min()
                ax.axvline(t0 + 10**r.f_logP, ls="--", c="gray", lw=.8)
            ttl += f"  r(G,RP)={st['corr_g_rp']:+.2f}"
            ax.set_title(ttl, fontsize=8.5)
            ax.text(0.01, 0.02, str(r.top_features)[:70], transform=ax.transAxes, fontsize=7, color="purple")
            ax.tick_params(labelsize=7)
        for ax in axs.flat[len(sub):]:
            ax.axis("off")
        fig.suptitle(f"{lst} 残り候補の光度曲線（Gaia DR4, 横軸=日, 黒G 赤RP 青BP）", fontsize=13)
        fig.tight_layout()
        fig.savefig(f"anomaly/figs/lc_{lst}_{page // 16 + 1}.png", dpi=80)
        plt.close(fig)
pd.DataFrame(stats).to_csv("anomaly/known/remaining_lcstats.csv", index=False)
print("ok", len(stats))
