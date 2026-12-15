"""特徴量づくり + Isolation Forest（LPV と 近傍星を別々に）

使い方: python anomaly/scripts/features_iforest.py lpv|near [crowd]
出力: anomaly/data/{name}_scored.csv（全件スコア）, anomaly/data/{name}_top200.csv
  crowd を付けると混雑度（crowding.py）を「比べる相手を決める条件」に加え、
  混雑度の近い星どうしで規格化する（混雑域で誰でも起こる混入のズレを異常扱いしない）。
  出力は {name}_crowd_scored.csv.gz / {name}_crowd_top200.csv
"""
import sys
import numpy as np
import pandas as pd
from sklearn.ensemble import IsolationForest
from sklearn.preprocessing import RobustScaler
from sklearn.linear_model import HuberRegressor
import os
sys.path.insert(0, os.path.dirname(__file__))
from lpvlib import lpv_periods  # noqa: E402

D = "anomaly/data"
which = sys.argv[1]
CROWD = "crowd" in sys.argv[2:]
CLEAN = "clean" in sys.argv[2:]  # 第3回: ミラ型のRV当てはめ系を外し、変光が雑音並みの星を除く


def wrap(x):
    """位相差を [-0.5, 0.5) 周期に折り返す（位相は 0-1 周期単位と仮定せずラジアンも吸収）"""
    period = 2 * np.pi if np.nanmax(np.abs(x)) > 1.5 else 1.0
    return (x + period / 2) % period - period / 2


def resid(df, y, xs):
    """y を xs で頑健回帰し、その残差（＝「普通ならこの値」からのズレ）を返す"""
    m = df[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    out = pd.Series(np.nan, index=df.index)
    if len(m) < 100:
        return out
    h = HuberRegressor(max_iter=500).fit(m[xs], m[y])
    out.loc[m.index] = m[y] - h.predict(m[xs])
    return out


def lg(x):
    return np.log10(np.clip(x, 1e-6, None))


def common(df):
    f = pd.DataFrame(index=df.index)
    plx = df.parallax.where(df.parallax > 0)
    f["M_G"] = df.phot_g_mean_mag + 5 * np.log10(plx / 100.0)
    f["bp_rp"] = df.bp_rp
    f["log_ruwe"] = lg(df.ruwe)
    f["log_aen"] = lg(df.astrometric_excess_noise + 1e-3)
    f["ipd_multi"] = df.ipd_frac_multi_peak
    f["ipd_harm"] = df.ipd_gof_harmonic_amplitude
    f["frac_emission"] = df.fraction_emission_lines
    f["rv_gof"] = df.rv_renormalised_gof
    f["teff"] = df.teff
    f["mh"] = df.mh
    # 観測モード間の食い違い: 幾何距離(視差) vs 分光測光距離(GSP-Phot)
    f["dist_mismatch"] = np.log10(df.distance_gspphot * plx / 1000.0)
    return f


def lpv_features(df):
    f = common(df)
    pp = lpv_periods(df)
    f["logP"] = lg(pp.P_main)
    f["logP_long"] = lg(pp.P_long)
    f["n_indep"] = pp.n_indep
    f["log_ampG"] = lg(pp.ampG_main)
    f["log_ratio_long_short"] = lg(pp.ratio_long_short)
    f["log_amp_ratio_long_short"] = lg(pp.amp_ratio_long_short)
    f["amp_bp_rp"] = lg(pp.amp_bp_rp)
    f["skew_G"] = df.skewness_mag_g_fov
    f["kurt_G"] = df.kurtosis_mag_g_fov
    f["abbe_G"] = df.abbe_mag_g_fov
    f["pearson_g_rp"] = df.pearson_mag_g_rp
    f["is_C"] = (df.chemical_type.astype(str).str.upper().str.startswith("C")).astype(float)
    f["delta_wl_rp"] = df.median_delta_wl_rp
    # ---- 観測モード間の食い違い指標 ----
    f["mm_period_rv_phot"] = pp.mm_period_rv_phot          # (1) 速度周期 vs 測光周期
    f["log_rvamp"] = lg(pp.rvamp)
    f["mm_rvamp_resid"] = resid(f.assign(y=f.log_rvamp), "y", ["log_ampG", "logP", "bp_rp"])  # (2) 速度振幅の期待値からのズレ
    f["mm_phase_rv_g"] = pp.mm_phase_rv_g                  # (3) 速度と光度の位相差
    f["mm_grvs_rp"] = lg(df.std_dev_mag_grvs / df.std_dev_mag_rp)  # (4) RVS帯 vs RP帯の変光幅
    f["mm_aen_resid"] = resid(f.assign(G=df.phot_g_mean_mag), "log_aen", ["G", "bp_rp", "log_ampG"])  # (5) 位置ノイズ
    f["mm_rvscatter"] = lg(df.std_dev_rv / (pp.rvamp + 0.1))  # (6) 周期成分で説明できない速度ばらつき
    # LSP判定用に保存（後段の LSP 別リストで使う）
    f["rv_matches_long"] = pp.rv_matches_long
    return f


def near_features(df):
    f = common(df)
    # CMD上の主系列からのズレ（色→絶対等級の頑健回帰の残差）
    f["cmd_resid"] = resid(f, "M_G", ["bp_rp"])
    f["log_rvstd_rel"] = lg(df.std_dev_rv / (df.radial_velocity_error + 0.1))
    f["frac_dbl"] = df.fraction_double_lined
    f["log_vbroad"] = lg(df.vbroad + 1)
    # 色温度 vs GSP-Phot温度の食い違い
    f["mm_teff_color"] = resid(f.assign(lt=lg(df.teff)), "lt", ["bp_rp"])
    # 位置天文ノイズの期待値からのズレ（明るさ依存を除去）
    f["mm_aen_resid"] = resid(f.assign(G=df.phot_g_mean_mag), "log_aen", ["G", "bp_rp"])
    f["pm_tot"] = lg(np.hypot(df.pmra, df.pmdec))
    return f


df = pd.read_parquet(f"{D}/{'lpv_rv' if which == 'lpv' else 'near100pc'}.parquet").rename(columns=str.lower)
STR_COLS = {"chemical_type", "phot_variable_flag", "phot_variable_best_class", "unreliable_astrometry",
            "unreliable_g_photometry", "blended"}
for c in df.columns:  # 区画ごとに型が揺れた列（数値なのに文字列化）を数値に戻す
    if c not in STR_COLS and df[c].dtype == object or str(df[c].dtype).startswith("str"):
        if c not in STR_COLS and not df[c].astype(str).str.startswith("[").any():
            df[c] = pd.to_numeric(df[c].replace({"None": None, "nan": None, "--": None}), errors="coerce")
F = lpv_features(df) if which == "lpv" else near_features(df)
F = F.replace([np.inf, -np.inf], np.nan)
if CLEAN and which == "lpv":
    # (1) ミラ型（主周期の片振幅 > 0.5 等＝全振幅 > 約1等）は速度変化が正弦波でないため、
    #     RV の当てはめの良さ・振幅比・残差ばらつきが「型どおりに」外れる → これらの特徴量を欠損扱い（=典型値）に
    mira = (10 ** F["log_ampG"]) > 0.5
    for c in ["rv_gof", "mm_rvamp_resid", "mm_rvscatter", "mm_phase_rv_g", "log_rvamp"]:
        if c in F:
            F.loc[mira, c] = np.nan
    # (2) 変光が雑音並みの星（G のばらつき/測光誤差 < 5）は形・位相の特徴量が雑音に振り回される → リストから除外
    quiet = pd.to_numeric(df.std_dev_over_rms_err_mag_g_fov, errors="coerce") < 5
    print(f"clean: ミラ型 {int(mira.sum())} 星の RV 系特徴量を無効化、雑音並み {int(quiet.sum())} 星を除外")
    df, F = df[~quiet].reset_index(drop=True), F[~quiet].reset_index(drop=True)
if CROWD:
    from crowding import crowd_features  # noqa: E402
    cf = crowd_features(df.source_id, df.phot_g_mean_mag)
    # 混雑度の五分位（0〜4）を格子の3つ目の軸にする。特徴量そのものには入れない
    F["crowd_q"] = pd.qcut(cf.crowd_contam.values, 5, labels=False).astype(float)
    CF = cf

def contextual(F, keys, widths, min_n=30):
    """「似た星の中での異常」にするため、keys（例: 色と絶対等級）の格子ごとに
    各特徴量を中央値/IQRで規格化する。珍しいが正常な種族（明るいA型星・白色矮星など）が
    上位を占めるのを防ぐ。格子内の星が少ない場合は全体の中央値/IQRで代用。"""
    cell = pd.Series("", index=F.index)
    for k, w in zip(keys, widths):
        cell = cell + "_" + np.floor(F[k] / w).astype("Int64").astype(str)
    out = pd.DataFrame(index=F.index)
    gmed, giqr = F.median(), (F.quantile(.75) - F.quantile(.25)).replace(0, np.nan)
    for c in F.columns:
        if c in keys:
            continue
        g = F[c].groupby(cell)
        med = g.transform("median")
        iqr = g.transform(lambda v: v.quantile(.75) - v.quantile(.25))
        n = g.transform("count")
        bad = (n < min_n) | (iqr <= 0) | iqr.isna()
        med = med.where(~bad, gmed[c])
        iqr = iqr.where(~bad, giqr[c])
        out[c] = (F[c] - med) / iqr
    return out


# 明るすぎる星(G<6)は飽和で特徴量が信用できず、既知でもあるので除外
keep = df.phot_g_mean_mag >= 6
df, F = df[keep].reset_index(drop=True), F[keep].reset_index(drop=True)
if CROWD:
    CF = CF[keep.values].reset_index(drop=True)

# 欠損: 中央値で埋め、欠損フラグは入れない（欠損そのものを異常扱いしないため）
miss_rate = F.isna().mean()
F = F.loc[:, miss_rate < 0.6]
ck, cw = (["crowd_q"], [1]) if CROWD else ([], [])
if which == "lpv":
    C = contextual(F, ["logP", "M_G"] + ck, [0.1, 0.5] + cw)
else:
    C = contextual(F, ["bp_rp", "M_G"] + ck, [0.2, 0.75] + cw)
C = C.drop(columns=[c for c in ["teff", "bp_rp", "M_G"] if c in C])
C = C.loc[:, C.isna().mean() < 0.6]
X = np.clip(C.fillna(0).values, -20, 20)  # 規格化後の0＝「似た星の典型値」で欠損を埋める

scores = np.zeros(len(X))
for seed in range(5):  # 乱数シードを変えて平均（順位を安定化）
    iso = IsolationForest(n_estimators=500, max_samples=4096, random_state=seed, n_jobs=-1).fit(X)
    scores += -iso.score_samples(X) / 5

# 各星で「どの特徴量が一番効いてるか」を頑健zスコアで記録（目視の手がかり）
Z = pd.DataFrame(X, columns=C.columns, index=C.index)
top_feats = Z.abs().apply(lambda r: ", ".join(f"{k}({Z.loc[r.name, k]:+.1f})" for k in r.nlargest(3).index), axis=1)

out = pd.concat([df[["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax"]], F.add_prefix("f_"),
                 C.add_prefix("z_")] + ([CF] if CROWD else []), axis=1)
out["anomaly_score"] = scores
out["top_features"] = top_feats
out = out.sort_values("anomaly_score", ascending=False)
out["rank"] = np.arange(1, len(out) + 1)
name = ("lpv" if which == "lpv" else "near") + ("_crowd" if CROWD else "") + ("_clean" if CLEAN else "")
out.to_csv(f"{D}/{name}_scored.csv.gz", index=False)
out.head(200).to_csv(f"{D}/{name}_top200.csv", index=False)
print(name, len(out), "features:", list(C.columns))
print(out.head(10)[["source_id", "phot_g_mean_mag", "anomaly_score", "top_features"]].to_string())
