"""「LSPっぽいのに妙な星」の別リスト

1. RV付きLPV(10.5万)から LSP 候補を選ぶ。本線と同じ Trabucchi+2023 Eq.10 を「最長周期」に適用
   （A_G < 0.35 かつ A_G < 1e-7 P^2.5）し、さらに短い周期（脈動）があって周期比 >= 3 の星。
2. AllWISE（IRSA）と位置照合し、中間赤外超過 (Ks−W3) を「同じ色・周期の LSP 星の中での残差」で測る。
3. LSP 星の中で Isolation Forest。特徴量は LSP に特有の量だけ：
   赤外超過、周期比、LSP 振幅/脈動振幅、RV 周期がLSPと一致するか、RV振幅、速度と光度の位相差、
   BP/RP 振幅比、GSP-Phot 金属量（信頼性は低いので参考）
出力: anomaly/data/lsp_odd_top100.csv, anomaly/data/lsp_all.csv.gz, anomaly/figs/lsp_odd_overview.png
"""
import io
import os
import sys
import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from sklearn.ensemble import IsolationForest
from sklearn.linear_model import HuberRegressor

sys.path.insert(0, os.path.dirname(__file__))
from lpvlib import lpv_periods  # noqa: E402

D = "anomaly/data"
df = pd.read_parquet(f"{D}/lpv_rv.parquet").rename(columns=str.lower)
pp = lpv_periods(df)
df = pd.concat([df, pp], axis=1)

# ---- 1. LSP 候補 ----
lsp = ((df.n_indep >= 2) & (df.ampG_long < 0.35) & (df.ampG_long < 1e-7 * df.P_long ** 2.5)
       & (df.ratio_long_short >= 3) & (df.phot_g_mean_mag >= 6)
       & (df.P_long < df.time_duration_g_fov / 1.5))  # 観測期間の2/3より長い「周期」はトレンドの疑いで除外
L = df[lsp].copy().reset_index(drop=True)
print("LSP候補", len(L), "/", len(df), f"({lsp.mean():.1%})")

# RV周期がどの測光周期に合うか（母集団の統計。連星説なら LSP 周期で速度が振れるはず）
def which_rv(r):
    if not np.isfinite(r.P_rv):
        return "none"
    d_long, d_short = abs(np.log10(r.P_rv / r.P_long)), abs(np.log10(r.P_rv / r.P_short))
    if min(d_long, d_short) > 0.05:
        return "other"
    return "long" if d_long < d_short else "short"
L["rv_period_match"] = L.apply(which_rv, axis=1)
print(L.rv_period_match.value_counts(normalize=True).round(3))
# 対照: 2周期以上あるが LSP 条件を満たさない星（長い周期の振幅が大きい＝脈動どうし等）
ctl = df[(df.n_indep >= 2) & ~lsp & (df.ratio_long_short >= 3) & (df.P_long < df.time_duration_g_fov / 1.5)]
print("対照", len(ctl)); print(ctl.apply(which_rv, axis=1).value_counts(normalize=True).round(3))

# ---- 2. AllWISE 照合（IRSA TAP, 3秒角） ----
dt = 2017.5 - 2010.5  # AllWISE の平均元期 ~2010.5
up = L[["source_id", "ra", "dec", "pmra", "pmdec"]].copy()
up["ra_w"] = up.ra - up.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(up.dec))
up["dec_w"] = up.dec - up.pmdec.fillna(0) * dt / 3.6e6
q = """select c.source_id, c.ra_w, c.dec_w, w.ra as ra_wise, w.dec as dec_wise, w.w1mpro, w.w2mpro, w.w3mpro, w.w4mpro,
       w.w3sigmpro, w.k_m_2mass, w.j_m_2mass, w.cc_flags, w.ext_flg
from TAP_UPLOAD.cand as c, allwise_p3as_psd as w
where contains(point('ICRS', w.ra, w.dec), circle('ICRS', c.ra_w, c.dec_w, 0.000833)) = 1"""
cache = f"{D}/lsp_allwise.csv.gz"
if os.path.exists(cache):
    W = pd.read_csv(cache)
else:
    parts = []
    for k in range(0, len(up), 5000):
        buf = io.BytesIO()
        Table.from_pandas(up.iloc[k:k + 5000][["source_id", "ra_w", "dec_w"]].astype({"source_id": "int64"})).write(
            buf, format="votable")
        r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync",
                          data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, UPLOAD="cand,param:cand"),
                          files={"cand": ("cand.xml", buf.getvalue())}, timeout=900)
        r.raise_for_status()
        parts.append(pd.read_csv(io.StringIO(r.text)))
        print("AllWISE", k, len(parts[-1]), flush=True)
    W = pd.concat(parts)
    W["sep"] = np.hypot((W.ra_wise - W.ra_w) * np.cos(np.radians(W.dec_w)), W.dec_wise - W.dec_w) * 3600
    W = W.sort_values("sep").drop_duplicates("source_id").drop(columns=["ra_w", "dec_w"])
    W.to_csv(cache, index=False)
L = L.merge(W, on="source_id", how="left")
good = (L.cc_flags.astype(str).str[2] == "0") & L.w3sigmpro.notna() & (L.w1mpro > 4.5)  # W3汚染なし・W1非飽和
L["Ks_W3"] = (L.k_m_2mass - L.w3mpro).where(good)
L["J_Ks"] = L.j_m_2mass - L.k_m_2mass
L["logPl"] = np.log10(L.P_long)
L["logPs"] = np.log10(L.P_short)
m = L[["Ks_W3", "J_Ks", "logPs", "bp_rp"]].dropna()
h = HuberRegressor().fit(m[["J_Ks", "logPs", "bp_rp"]], m.Ks_W3)
L["ir_excess"] = L.Ks_W3 - pd.Series(h.predict(L[["J_Ks", "logPs", "bp_rp"]].fillna(m.median())), index=L.index)
L.loc[L.Ks_W3.isna(), "ir_excess"] = np.nan
print("WISE照合", L.w3mpro.notna().sum(), "W3良好", good.sum())

# ---- 3. LSP 星の中で異常検知 ----
lg = lambda x: np.log10(np.clip(x, 1e-6, None))  # noqa: E731
X = pd.DataFrame({
    "ir_excess": L.ir_excess,
    "log_ratio": lg(L.ratio_long_short),
    "log_amp_lsp_over_puls": lg(L.ampG_long / L.ampG_short),
    "rv_at_lsp": (L.rv_period_match == "long").astype(float),
    "log_rvamp": lg(L.rvamp),
    "phase_rv_g": L.mm_phase_rv_g.abs(),
    "amp_bp_rp": lg(L.amp_bp_rp),
    "mh_gspphot": L.mh,
    "log_ruwe": lg(L.ruwe),
})
Z = (X - X.median()) / (X.quantile(.75) - X.quantile(.25)).replace(0, 1)
Zf = np.clip(Z.fillna(0), -20, 20)
s = np.zeros(len(Zf))
for seed in range(5):
    s += -IsolationForest(n_estimators=500, max_samples=min(4096, len(Zf)), random_state=seed,
                          n_jobs=-1).fit(Zf).score_samples(Zf) / 5
L["lsp_odd_score"] = s
L["top_features"] = Zf.abs().apply(lambda r: ", ".join(f"{k}({Zf.loc[r.name, k]:+.1f})" for k in r.nlargest(3).index), axis=1)
L = pd.concat([L, Z.add_prefix("z_")], axis=1).sort_values("lsp_odd_score", ascending=False)
L["rank"] = np.arange(1, len(L) + 1)
keep = ["rank", "source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "P_short", "P_long", "ratio_long_short",
        "ampG_short", "ampG_long", "P_rv", "rvamp", "rv_period_match", "Ks_W3", "ir_excess", "mh", "ruwe",
        "lsp_odd_score", "top_features"] + [c for c in L.columns if c.startswith("z_")]
L[keep].to_csv(f"{D}/lsp_all.csv.gz", index=False)
L[keep].head(100).to_csv(f"{D}/lsp_odd_top100.csv", index=False)
print(L[["source_id", "phot_g_mean_mag", "P_short", "P_long", "lsp_odd_score", "top_features"]].head(15).to_string())

# 小さな集計（findings 用）: IR超過と金属量の関係（本線の予測(a) の素朴チェック、GSP-Phot なので参考）
c = L[["ir_excess", "mh"]].dropna()
print("IR超過 vs GSP-Phot[M/H] の順位相関:", round(c.corr(method="spearman").iloc[0, 1], 3), "N=", len(c))
