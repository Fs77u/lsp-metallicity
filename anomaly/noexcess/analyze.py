"""「LSPが強いのに中間赤外超過が無い星」(NX) の正体調べ
定義（PR #3 と同じ量）: A_LSP(G) > 0.1 mag かつ ir_excess < -0.042
  ir_excess = Ks−W3 の「LSP星全体の回帰（J−Ks, log P_short, BP−RP）からの残差」。-0.042 は PR #3 の 316 星を再現する値（315星）。
対照: EX = 同じ A_LSP > 0.1 で ir_excess > 0.1（ふつうにちりがある LSP 星）。
チェック:
  1. 2MASS の1回観測（Ks）の時期ずれ → WISE だけの色（W1−W3、両バンド同時・多数回平均）で同じ結果になるか
  2. W3 の汚染・飽和・S/N、2MASS 飽和
  3. 混雑（Gaia 6秒角内の近傍星。fetch_neighbors.py の結果があれば）
  4. 周期の誤検出（LSP周期の観測期間比・周波数誤差・周期比・1年付近）
  5. 近接連星（RUWE、RV振幅、RV周期がLSP周期の2倍＝楕円体変光、光度曲線の高調波）
  6. 非LSP星と比べた位置（同じ脈動周期・色の非LSP LPV の中で W1−W3 が何%点か）
  7. 金属量（XGBoost、GSP-Spec 厳格）と光度
出力: anomaly/noexcess/results/*.csv, anomaly/noexcess/figs/noexcess_overview.png, anomaly/data/lsp_strong_no_irexcess_all.csv
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.linear_model import HuberRegressor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
from lpvlib import lpv_periods, parse_arr  # noqa: E402

A = "/mnt/project-files/anomaly-data/"
OUT = os.path.join(HERE, "results"); FIG = os.path.join(HERE, "figs")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
NX_CUT, EX_CUT, A_CUT = -0.042, 0.1, 0.1

# ---------- 全 LPV（RV付き 10.5万）と AllWISE ----------
G = pd.read_parquet(A + "lpv_rv.parquet").rename(columns={"SOURCE_ID": "source_id"})
G = pd.concat([G, lpv_periods(G)], axis=1)
W = pd.read_csv(A + "lpv_allwise.csv.gz")[["source_id", "w1mpro", "w3mpro", "w3sigmpro", "k_m_2mass", "j_m_2mass", "cc_flags"]]
G = G.merge(W, on="source_id", how="left")
G["wise_ok"] = (G.cc_flags.astype(str).str[2] == "0") & G.w3sigmpro.notna() & (G.w1mpro > 4.5)
G["is_lsp"] = ((G.n_indep >= 2) & (G.ampG_long < 0.35) & (G.ampG_long < 1e-7 * G.P_long ** 2.5)
               & (G.ratio_long_short >= 3) & (G.phot_g_mean_mag >= 6) & (G.P_long < G.time_duration_g_fov / 1.5))
G["logPs"] = np.log10(np.where(G.n_indep >= 2, G.P_short, G.P_main))
G["W1W3"] = G.w1mpro - G.w3mpro

# LSP 成分の色・形
def lsp_component(r):
    f, e, g, b, rp = (parse_arr(x) for x in (r.model_phot_frequency, r.model_phot_frequency_error,
                                              r.model_g_amplitude, r.model_bp_amplitude, r.model_rp_amplitude))
    if len(f) < 4:
        return pd.Series(dtype=float)
    i = 2 * int(np.argmin(f[0::2]))
    return pd.Series(dict(lsp_harm_ratio=g[i + 1] / g[i] if len(g) > i + 1 and g[i] > 0 else np.nan,
                          lsp_bp_over_rp=b[i] / rp[i] if len(b) > i and len(rp) > i and rp[i] > 0 else np.nan,
                          lsp_ferr_rel=e[i] / f[i] if len(e) > i and f[i] > 0 else np.nan))

# ---------- LSP 候補（PR #3 の lsp_all と同じ ir_excess） ----------
L = pd.read_csv(A + "lsp_all.csv.gz")[["source_id", "ir_excess", "Ks_W3"]]
LW = pd.read_csv(A + "lsp_allwise.csv.gz")[["source_id", "w2mpro", "ext_flg"]]
S = G.merge(L, on="source_id").merge(LW, on="source_id", how="left")
S = S[(S.ampG_long > A_CUT) & S.ir_excess.notna()].copy()
S = pd.concat([S, S.apply(lsp_component, axis=1)], axis=1)
S["grp"] = np.select([S.ir_excess < NX_CUT, S.ir_excess > EX_CUT], ["NX", "EX"], "mid")
print(S.grp.value_counts().to_dict())

# 1. WISE だけの赤外超過（2MASS を使わない）: W1−W3 を BP−RP と log P_short で回帰した残差（LSP星全体で当てはめ）
Lall = G[G.is_lsp & G.wise_ok]
h = HuberRegressor().fit(Lall[["bp_rp", "logPs"]], Lall.W1W3)
S["w13_excess"] = S.W1W3 - h.predict(S[["bp_rp", "logPs"]])
q20 = (Lall.W1W3 - h.predict(Lall[["bp_rp", "logPs"]])).quantile(0.2)

# 6. 非LSP星の中での W1−W3 の順位（同じ脈動周期±0.1dex・BP−RP±0.25）
N = G[~G.is_lsp & G.wise_ok & (G.phot_g_mean_mag >= 6)][["logPs", "bp_rp", "W1W3"]].to_numpy()
def pct_non(r):
    m = (np.abs(N[:, 0] - r.logPs) < 0.1) & (np.abs(N[:, 1] - r.bp_rp) < 0.25)
    if m.sum() < 30:
        return pd.Series(dict(pct_non=np.nan, d_non=np.nan))
    return pd.Series(dict(pct_non=(N[m, 2] < r.W1W3).mean(), d_non=r.W1W3 - np.median(N[m, 2])))
S = pd.concat([S, S.apply(pct_non, axis=1)], axis=1)

# 追加取得（Gaia アーカイブ）
X = pd.read_csv(A + "noexcess_xgboost.csv")
S = S.merge(X[["source_id", "mh_xgboost", "mh_gspspec_strict"]], on="source_id", how="left")
nbf = A + "noexcess_neighbors.csv"
S = S.merge(pd.read_csv(nbf), on="source_id", how="left") if os.path.exists(nbf) else S.assign(n_nb6=np.nan, dg_nb6=np.nan)

# 光度: M_Ks（視差/誤差>5 のみ、減光補正なし）
po = S.parallax / S.parallax_error
S["M_Ks"] = np.where(po > 5, S.k_m_2mass + 5 * np.log10(S.parallax.clip(1e-3) / 100), np.nan)
S["P_rv_over_P_lsp"] = S.P_rv / S.P_long

# ---------- 作り物チェック表 ----------
nx, ex = S[S.grp == "NX"], S[S.grp == "EX"]
# EX を A_LSP・脈動周期・色・G でそろえた対照（最近傍1対1、重複可）
from sklearn.neighbors import NearestNeighbors
feat = ["ampG_long", "logPs", "bp_rp", "phot_g_mean_mag"]
sc = S[feat].std()
nn = NearestNeighbors(n_neighbors=3).fit((ex[feat] / sc).to_numpy())
idx = nn.kneighbors((nx[feat] / sc).to_numpy(), return_distance=False).ravel()
exm = ex.iloc[idx]

def frac(c):
    return lambda d: c(d).mean()
checks = [
    # (名前, 説明, 関数, 種類)
    ("w13_med", "WISEだけの超過(W1−W3残差)の中央値[mag]", lambda d: d.w13_excess.median()),
    ("w13_low20", "WISEだけの超過がLSP星全体の下位20%に入る割合", frac(lambda d: d.w13_excess < q20)),
    ("pct_non_med", "同じ脈動周期・色の非LSP星の中でのW1−W3順位(中央値)", lambda d: d.pct_non.median()),
    ("w3sig_med", "W3誤差の中央値[mag]", lambda d: d.w3sigmpro.median()),
    ("w1_lt6", "W1<6（部分飽和域）の割合", frac(lambda d: d.w1mpro < 6)),
    ("k_lt5", "Ks<5（2MASS飽和近く）の割合", frac(lambda d: d.k_m_2mass < 5)),
    ("ext_flg", "WISEで広がった像(ext_flg>0)の割合", frac(lambda d: d.ext_flg.fillna(0) > 0)),
    ("absb_lt5", "銀河面|b|<5°の割合", frac(lambda d: d.b.abs() < 5)),
    ("nb6_ge1", "6秒角内にGaia近傍星がある割合（取得した星のみ）", lambda d: (d.n_nb6.dropna() >= 1).mean()),
    ("nb6_mean", "6秒角内のGaia近傍星の平均数（取得した星のみ）", lambda d: d.n_nb6.dropna().mean()),
    ("nb6_bright", "6秒角内に3等級差以内の明るい近傍がある割合（取得した星のみ）", lambda d: (d.dg_nb6[d.n_nb6.notna()] < 3).mean()),
    ("ruwe_gt14", "RUWE>1.4（位置の揺れ＝連星/混雑）の割合", frac(lambda d: d.ruwe > 1.4)),
    ("ipd_multi", "Gaia像に複数ピーク(ipd_frac_multi_peak>5)の割合", frac(lambda d: d.ipd_frac_multi_peak > 5)),
    ("rv_at_lsp", "RV周期がLSP周期と一致(±12%)の割合", frac(lambda d: np.abs(np.log10(d.P_rv_over_P_lsp)) < 0.05)),
    ("rv_at_2lsp", "RV周期がLSP周期の2倍（楕円体変光の目印）の割合", frac(lambda d: np.abs(np.log10(d.P_rv_over_P_lsp / 2)) < 0.05)),
    ("rvamp_med", "RV振幅の中央値[km/s]", lambda d: d.rvamp.median()),
    ("rvamp_gt8", "RV振幅>8km/s（LSPとしては大きすぎ）の割合", frac(lambda d: d.rvamp > 8)),
    ("harm_med", "LSP成分の高調波/基本 振幅比(中央値)", lambda d: d.lsp_harm_ratio.median()),
    ("bp_over_rp_med", "LSP成分のBP/RP振幅比(中央値)", lambda d: d.lsp_bp_over_rp.median()),
    ("ferr_med", "LSP周波数の相対誤差(中央値)", lambda d: d.lsp_ferr_rel.median()),
    ("P_gt_halfT", "LSP周期>観測期間の1/2の割合", frac(lambda d: d.P_long > d.time_duration_g_fov / 2)),
    ("P_1yr", "LSP周期が330〜400日（1年エイリアス疑い）の割合", frac(lambda d: d.P_long.between(330, 400))),
    ("ratio_lt5", "周期比<5の割合", frac(lambda d: d.ratio_long_short < 5)),
    ("ratio_med", "周期比 P_LSP/P_脈動 の中央値", lambda d: d.ratio_long_short.median()),
    ("Aamp_med", "LSP振幅A_G中央値[mag]", lambda d: d.ampG_long.median()),
    ("Apuls_med", "脈動振幅中央値[mag]", lambda d: d.ampG_short.median()),
    ("Ps_med", "脈動周期中央値[日]", lambda d: d.P_short.median()),
    ("bprp_med", "BP−RP中央値", lambda d: d.bp_rp.median()),
    ("MK_med", "M_Ks中央値（視差/誤差>5の星、減光未補正）", lambda d: d.M_Ks.median()),
    ("Cstar", "炭素星の割合", frac(lambda d: d.chemical_type.astype(str) == "C")),
    ("mh_xgb_med", "XGBoost[M/H]中央値", lambda d: d.mh_xgboost.median()),
    ("mh_spec_med", "GSP-Spec厳格[M/H]中央値", lambda d: d.mh_gspspec_strict.median()),
]
rng = np.random.default_rng(0)
def boot_z(f, a, b, n=500):
    """NX と対照の差 / ブートストラップ標準誤差"""
    diff = f(a) - f(b)
    bs = [f(a.sample(len(a), replace=True, random_state=rng.integers(1 << 31))) -
          f(b.sample(len(b), replace=True, random_state=rng.integers(1 << 31))) for _ in range(n)]
    sd = np.nanstd(bs)
    return diff / sd if sd > 0 else np.nan
rows = []
for k, desc, f in checks:
    rows.append(dict(check=k, desc=desc, NX=f(nx), EX_matched=f(exm), EX_all=f(ex), mid=f(S[S.grp == "mid"]),
                     z_NX_vs_EXall=boot_z(f, nx, ex)))
T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/artifact_checks.csv", index=False, float_format="%.4g")
print(T.to_string())

# ---------- 金属量: 本線の予測(a)「低金属のLSP星ほど赤外超過が小さい」 ----------
# (i) 赤外超過を [M/H] に回帰（A_LSP・脈動周期・色・脈動振幅で補正）。予測(a)なら係数は正。
res = []
for mh in ["mh_xgboost", "mh_gspspec_strict"]:
    for lab, d in [("all_A>0.1", S), ("ir_excess<0.3", S[S.ir_excess < 0.3])]:
        d = d.dropna(subset=[mh, "ir_excess"])
        Xm = sm.add_constant(pd.DataFrame({"mh": d[mh], "logA": np.log10(d.ampG_long), "logPs": d.logPs,
                                           "bp_rp": d.bp_rp, "logApuls": np.log10(d.ampG_short)}))
        r = sm.RLM(d.ir_excess, Xm, M=sm.robust.norms.HuberT()).fit()
        res.append(dict(mh=mh, sample=lab, n=len(d), model="ir_excess ~ [M/H] + 補正", coef=r.params["mh"], se=r.bse["mh"]))
        # (ii) NX になるか（ロジスティック）、対照は EX
        dd = d[d.grp.isin(["NX", "EX"])]
        y = (dd.grp == "NX").astype(int)
        Xl = sm.add_constant(pd.DataFrame({"mh": dd[mh], "logA": np.log10(dd.ampG_long), "logPs": dd.logPs,
                                           "bp_rp": dd.bp_rp, "logApuls": np.log10(dd.ampG_short)}))
        try:
            rl = sm.Logit(y, Xl).fit(disp=0)
            res.append(dict(mh=mh, sample=lab, n=len(dd), model="P(NX vs EX) ロジット", coef=rl.params["mh"], se=rl.bse["mh"]))
        except Exception as e:  # noqa: BLE001
            print("logit fail", mh, lab, e)
R = pd.DataFrame(res); R["z"] = R.coef / R.se
R.to_csv(f"{OUT}/metallicity_test.csv", index=False, float_format="%.4g")
print(R.to_string())

# (iii) ちりに影響されない年齢の目安: 接線速度。視差/誤差>5、NX と「同じ場所(銀河座標で近い5星)」の EX を比べる
K = S[(S.parallax / S.parallax_error > 5)].copy()
K["vt"] = 4.74 * np.hypot(K.pmra, K.pmdec) / K.parallax
dk = 1 / K.parallax
K["x"], K["y"], K["zz"] = (dk * np.cos(np.radians(K.b)) * np.cos(np.radians(K.l)),
                           dk * np.cos(np.radians(K.b)) * np.sin(np.radians(K.l)), dk * np.sin(np.radians(K.b)))
kn, ke = K[K.grp == "NX"], K[K.grp == "EX"]
nn2 = NearestNeighbors(n_neighbors=5).fit(ke[["x", "y", "zz"]])
km = ke.iloc[nn2.kneighbors(kn[["x", "y", "zz"]], return_distance=False).ravel()]
kin = []
for v, lab in [("vt", "接線速度[km/s]"), ("mh_xgboost", "XGBoost[M/H]")]:
    f = lambda d, v=v: d[v].median()  # noqa: E731
    kin.append(dict(quantity=lab, NX=f(kn), EX_same_place=f(km), EX_all=f(ke), n_NX=kn[v].notna().sum(),
                    z_NX_vs_same_place=boot_z(f, kn.dropna(subset=[v]), km.dropna(subset=[v]))))
KIN = pd.DataFrame(kin); KIN.to_csv(f"{OUT}/kinematics_test.csv", index=False, float_format="%.4g"); print(KIN)

# NX 率の [M/H] ビン集計（XGBoost）
S["mh_bin"] = pd.cut(S.mh_xgboost, [-3, -0.8, -0.5, -0.3, -0.1, 0.1, 1])
B = S.groupby("mh_bin", observed=True).agg(n=("grp", "size"), nx_frac=("grp", lambda g: (g == "NX").mean()),
                                            ex_frac=("grp", lambda g: (g == "EX").mean()),
                                            ir_excess_med=("ir_excess", "median"))
B.to_csv(f"{OUT}/nx_fraction_by_mh_xgboost.csv", float_format="%.4g"); print(B)

# 全 NX のリスト
cols = ["source_id", "ra", "dec", "l", "b", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "P_short", "P_long",
        "ratio_long_short", "ampG_short", "ampG_long", "P_rv", "rvamp", "ruwe", "k_m_2mass", "w1mpro", "w3mpro",
        "Ks_W3", "ir_excess", "w13_excess", "pct_non", "mh_xgboost", "mh_gspspec_strict", "M_Ks", "chemical_type"] + \
       [c for c in ["n_nb6", "dg_nb6"] if c in S]
S[S.grp == "NX"].sort_values("ampG_long", ascending=False)[cols].to_csv(
    os.path.join(HERE, "..", "data", "lsp_strong_no_irexcess_all.csv"), index=False, float_format="%.6g")
S.to_pickle("/tmp/noexcess_S.pkl")
