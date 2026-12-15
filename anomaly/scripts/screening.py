"""一次スクリーニング（ルールベースの仕分け）

上位候補に「なぜ浮いたか」の解釈ラベルを付ける。人が目視する前のふるい。
  artifact_crowding … 銀河面/バルジの混雑域で、像形状(IPD)の乱れや G と RP の逆相関＝隣の星の混入が疑わしい
  artifact_bright   … G<8 で飽和寄り
  binary_astrometric… RUWE が大きい（未分解の連星）。Gaia自身の連星解(NSS)に載っていれば既知扱い
  bad_parallax      … 絶対等級があり得ない（視差の誤り）
  promising         … 上のどれにも当たらない＝目視候補
出力: anomaly/data/{name}_screened.csv
"""
import sys
import numpy as np
import pandas as pd

name = sys.argv[1]
D = "anomaly/data"
src = {"lpv": "lpv_rv", "near": "near100pc", "lsp": "lpv_rv"}[name.split("_")[0]]
base = pd.read_parquet(f"{D}/{src}.parquet").rename(columns=str.lower)
base = base[["source_id", "l", "b", "ruwe", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak"]
            + (["pearson_mag_g_rp"] if "pearson_mag_g_rp" in base else [])]

if name == "lsp":
    top = pd.read_csv(f"{D}/lsp_odd_top100.csv")
else:
    top = pd.read_csv(f"{D}/{name}_top200_xm.csv")
top = top.merge(base, on="source_id", how="left", suffixes=("", "_b"))
ipd_hi = base.ipd_gof_harmonic_amplitude.quantile(0.99)


def triage(r):
    labels = []
    lw = (r.l + 180) % 360 - 180
    crowd = abs(r.b) < 5 or (abs(r.b) < 12 and abs(lw) < 15)  # 銀河面 or バルジ
    if crowd and ((r.ipd_gof_harmonic_amplitude > ipd_hi) or (r.get("pearson_mag_g_rp", 1) < 0)
                             or (r.ipd_frac_multi_peak > 5)):
        labels.append("artifact_crowding")
    if r.phot_g_mean_mag < 8:
        labels.append("artifact_bright")
    mg = r.get("f_M_G", np.nan)
    if np.isfinite(mg) and (mg < -9 or (not name.startswith("near") and mg > 3)):
        labels.append("bad_parallax")
    if r.ruwe > 2:
        labels.append("binary_astrometric" + ("(NSS既知)" if r.get("in_gaia_nss", False) else ""))
    return ";".join(labels) or "promising"


top["triage"] = top.apply(triage, axis=1)
top.to_csv(f"{D}/{name}_screened.csv", index=False)
print(name, top.triage.str.split(";").explode().value_counts().to_string())
cols = [c for c in ["rank", "source_id", "phot_g_mean_mag", "b", "P_short", "P_long", "top_features"] if c in top]
print(top[top.triage == "promising"][cols].head(12).to_string())
