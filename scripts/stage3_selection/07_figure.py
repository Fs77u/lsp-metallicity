"""Summary figure: results/stage3_selection/fig_selection_summary.png"""
import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
plt.rcParams["font.family"] = ["IPAGothic", "DejaVu Sans"]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("an", ROOT / "scripts" / "stage3_selection" / "05_analyze.py")
an = importlib.util.module_from_spec(spec)
spec.loader.exec_module(an)
OUT = an.OUT
SEQ = ["#3b5ba5", "#5b8fd1", "#8fb8e6", "#e6a57a", "#c8553d", "#8c2d1b"]   # metal-poor (blue) -> metal-rich (red)


def main(inj):
    H = pd.read_parquet(ROOT / "data" / "selection_hosts.parquet")
    H["a_puls"], H["p_main"] = an.host_covariates(H)
    I = pd.read_csv(inj).merge(H[["source_id", "mh", "lsp_any", "a_puls", "M_RP"]], on="source_id")
    I = I[(I["mode"] == "inj") & ~I.lsp_any]
    fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
    labels = []
    for k, (lo, hi) in enumerate(zip(an.MH_BINS[:-1], an.MH_BINS[1:])):
        J = I[(I.mh > lo) & (I.mh <= hi)]
        if J.source_id.nunique() < 30:
            continue
        t = J.groupby("A_inj").rec.mean()
        ax[0].plot(t.index, t.values, "o-", color=SEQ[k], label=f"[M/H] {lo}〜{hi} ({J.source_id.nunique()}星)")
    ax[0].set_xscale("log")
    ax[0].set_xlabel("埋め込んだLSPの振幅 A_G [等]")
    ax[0].set_ylabel("Gaia手順でLSP星と判定された割合")
    ax[0].set_title("(a) 同じ振幅でも低金属ほど見つけにくい")
    ax[0].legend(fontsize=7)
    Hh = H.copy()
    Hh["mb"] = pd.cut(Hh.mh, an.MH_BINS)
    g = Hh.groupby("mb", observed=True)
    x = g.mh.median()
    ax[1].plot(x, g.a_puls.median(), "o-", color="#444")
    ax[1].set_yscale("log")
    ax[1].set_xlabel("[M/H] (XGBoost)")
    ax[1].set_ylabel("脈動の振幅（中央値）[等]")
    ax[1].set_title("(b) 理由: 低金属の星は脈動が大きく明るい")
    ax2 = ax[1].twinx()
    ax2.plot(x, g.M_RP.median(), "s--", color="#c8553d")
    ax2.set_ylabel("M_RP（中央値）", color="#c8553d")
    ax2.invert_yaxis()
    B = pd.read_csv(OUT / "beta_corrected.csv")
    N = pd.read_csv(OUT / "beta_null_detection.csv")
    run = Path(inj).stem
    ticks, tlabels = [], []
    for j, band in enumerate(["all(-5,-1)", "main(-3.8,-2)"]):
        b = B[(B.run == run) & (B.band == band) & (B.A_cut == 0.0)]
        n = N[(N.run == run) & (N.band == band) & (N.hosts == "all") & N.completeness_with_mh & (N.what == "null_detection_only")]
        vals = [(n.beta.iloc[0], 0, "検出\nだけ"),
                (b.beta_raw.iloc[0], b.se_raw.iloc[0], "観測"),
                (b[b.C_floor == 0.3].beta_corr.iloc[0], b[b.C_floor == 0.3].se_corr.iloc[0], "補正\n≤3.3"),
                (b[b.C_floor == 0.1].beta_corr.iloc[0], b[b.C_floor == 0.1].se_corr.iloc[0], "補正\n≤10")]
        xs = np.arange(4) + j * 5
        ax[2].bar(xs, [v[0] for v in vals], yerr=[v[1] for v in vals], color=["#bbbbbb", "#5b8fd1", "#3b5ba5", "#1f3a73"])
        ticks += list(xs)
        tlabels += [v[2] for v in vals]
        ax[2].text(xs.mean(), 1.0, {"all(-5,-1)": "全光度", "main(-3.8,-2)": "主帯 -3.8<M_RP<-2"}[band], ha="center", fontsize=8)
    ax[2].axhline(0, color="k", lw=0.8)
    ax[2].set_xticks(ticks, tlabels, fontsize=7.5)
    ax[2].set_ylim(-2.4, 1.2)
    ax[2].set_ylabel("β = d logit(LSP率)/d[M/H]（同光度）")
    ax[2].set_title("(c) 補正すると金属効果はむしろ強まる")
    Q = pd.read_csv(OUT / "ogle_mc_quiet.csv")
    for tag, c, mk in (("k=1", "#bbbbbb", "s"), ("k_puls", "#3b5ba5", "o")):
        q = Q[Q.k == tag]
        xm = [float(s.strip("(]").split(",")[0]) / 2 + float(s.strip("(]").split(",")[1]) / 2 for s in q.bin]
        ax[3].errorbar(xm, q.obs_over_exp, yerr=[q.obs_over_exp - q.lo68, q.hi68 - q.obs_over_exp], fmt=mk + "-", color=c,
                       label={"k=1": "振幅そのまま", "k_puls": "LMCをSMC並みに静かにした場合"}[tag])
    qq = Q[Q.k == "k_puls"]
    xm = [float(s.strip("(]").split(",")[0]) / 2 + float(s.strip("(]").split(",")[1]) / 2 for s in qq.bin]
    lo = Q[Q.k == "k_puls+15%"].obs_over_exp.to_numpy()
    hi = Q[Q.k == "k_puls-15%"].obs_over_exp.to_numpy()
    ax[3].fill_between(xm, lo, hi, color="#3b5ba5", alpha=0.15, label="縮小率±15%")
    ax[3].axhline(1, color="k", lw=0.8)
    ax[3].axvline(-4.05, color="#999", ls=":")
    ax[3].set_xlabel("M_I")
    ax[3].set_ylabel("SMCの検出率 / 予想")
    ax[3].set_title("(d) OGLE: SMCのLSP不足は静かさで説明できる")
    ax[3].legend(fontsize=7)
    ax[3].invert_xaxis()
    fig.tight_layout()
    fig.savefig(OUT / "fig_selection_summary.png", dpi=150)
    print("wrote", OUT / "fig_selection_summary.png")


if __name__ == "__main__":
    main(sys.argv[1])
