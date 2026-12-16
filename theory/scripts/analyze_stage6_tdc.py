"""P24 判定: 各 (M, logL, 設定, c_nu) で η_tot = η + c_nu*visc が最大の外層モードを選び、Z 依存の傾きを測る。
出力: results/stage6_tdc_top.csv, results/stage6_tdc_slopes.csv, 標準出力に判定表。"""
import glob, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
d = pd.concat([pd.read_csv(f) for f in glob.glob(str(ROOT / "results/stage6_tdc_cache/*.csv"))])
if "error" in d:
    err = d[d.error.notna()]
    if len(err):
        print("errors:", len(err)); print(err[["Z", "M", "logL", "var", "error"]].to_string())
d = d.dropna(subset=["eta"]).copy()
d["P_over_PF"] = d.period_days / d.P_F
d = d[(d.P_over_PF > 3) & (d.P_over_PF < 20)]
tops, rows = [], []
for cnu in (0.0, 1.0, 3.0):
    e = d.assign(cnu=cnu, eta_tot=d.eta + cnu * d.visc)
    top = e.sort_values("eta_tot", ascending=False).groupby(["Z", "M", "logL", "var"]).head(1)
    tops.append(top)
    for (M, L, v), g in top.groupby(["M", "logL", "var"]):
        if g.Z.nunique() < 4:
            continue
        g = g.sort_values("Z")
        lz = np.log(g.Z)
        pos = (g.eta_tot > 0).all()
        s_log = np.polyfit(lz, np.log(g.eta_tot), 1)[0] if pos else np.nan
        s_lin = np.polyfit(lz, g.eta_tot, 1)[0]                   # d eta_tot / dlnZ (sign used when eta_tot<=0)
        rows.append(dict(cnu=cnu, M=M, logL=L, var=v, nZ=len(g), all_growing=pos, s=s_log, s_lin=s_lin,
                         sign=np.sign(s_log if pos else s_lin),
                         eta_lo=g.eta_tot.iloc[0], eta_hi=g.eta_tot.iloc[-1],
                         ometa_lo=g.omega_r.iloc[0] / g.eta_tot.iloc[0], ometa_hi=g.omega_r.iloc[-1] / g.eta_tot.iloc[-1],
                         PPF_lo=g.P_over_PF.iloc[0], PPF_hi=g.P_over_PF.iloc[-1],
                         visc_lo=g.visc.iloc[0], visc_hi=g.visc.iloc[-1], omtc=g.om_tauc.median()))
top = pd.concat(tops); r = pd.DataFrame(rows)
pd.set_option("display.width", 250)
for cnu, g in r.groupby("cnu"):
    print(f"\n=== c_nu = {cnu} ===")
    print(g.drop(columns="cnu").round(3).to_string(index=False))
    print(g.groupby("var").agg(med_s=("s", "median"), med_slin=("s_lin", "median"), neg=("sign", lambda x: (x < 0).mean()),
                               n=("sign", "size"), growing=("all_growing", "mean")).round(3))
    main = g[g["var"] != "fixT"]
    print(f"ALL (excl. fixT): median s={main.s.median():.3f}  median s_lin={main.s_lin.median():.4f}  "
          f"frac negative={np.mean(main.sign < 0):.2f}  frac positive={np.mean(main.sign > 0):.2f}  n={len(main)}")
# mass dependence (base, c_nu=0): dln eta / dln M at fixed Z, L
b = top[(top["var"] == "base") & (top.cnu == 0.0)]
mm = []
for (Z, L), g in b.groupby(["Z", "logL"]):
    if g.M.nunique() == 2 and (g.eta_tot > 0).all():
        g = g.sort_values("M"); mm.append(np.diff(np.log(g.eta_tot))[0] / np.log(1.5))
print("\nbase c_nu=0 dln eta/dln M: median", np.round(np.median(mm), 3), "range", np.round([min(mm), max(mm)], 3) if mm else None)
top.to_csv(ROOT / "results/stage6_tdc_top.csv", index=False); r.to_csv(ROOT / "results/stage6_tdc_slopes.csv", index=False)

# ---- exploratory (not preregistered): critical eddy-viscosity coefficient c_crit = eta / |visc|
# for the mode that grows fastest without viscosity. Under a universal c_nu, a mode is excited where c_crit > c_nu,
# so dln c_crit / dlnZ < 0 would mean "low Z is easier to excite".
t0 = top[top.cnu == 0.0].copy()
t0["c_crit"] = t0.eta / (-t0.visc)
cc = []
for (M, L, v), g in t0.groupby(["M", "logL", "var"]):
    g = g[g.eta > 0].sort_values("Z")
    if g.Z.nunique() < 4:
        continue
    cc.append(dict(M=M, logL=L, var=v, dlnc_dlnZ=np.polyfit(np.log(g.Z), np.log(g.c_crit), 1)[0],
                   c_lo=g.c_crit.iloc[0], c_hi=g.c_crit.iloc[-1],
                   dlnvisc_dlnZ=np.polyfit(np.log(g.Z), np.log(-g.visc), 1)[0]))
cc = pd.DataFrame(cc)
print("\n=== exploratory: c_crit = eta/|visc| (fastest mode at c_nu=0) ===")
print(cc.round(3).to_string(index=False))
print(cc.groupby("var").agg(med=("dlnc_dlnZ", "median"), neg=("dlnc_dlnZ", lambda x: (x < 0).mean()),
                            c_med=("c_lo", "median"), n=("dlnc_dlnZ", "size")).round(3))
m = cc[cc["var"] != "fixT"]
print(f"ALL excl fixT: median dlnc/dlnZ={m.dlnc_dlnZ.median():.3f} frac neg={np.mean(m.dlnc_dlnZ < 0):.2f} n={len(m)}")
cc.to_csv(ROOT / "results/stage6_tdc_ccrit.csv", index=False)

# ---- check: same mode tracked (fastest at c_nu=0), viscous damping added (avoids mode switching at c_nu>0)
tr = []
for cnu in (1.0, 3.0):
    for (M, L, v), g in t0.groupby(["M", "logL", "var"]):
        g = g.sort_values("Z")
        if g.Z.nunique() < 4:
            continue
        et = g.eta + cnu * g.visc
        tr.append(dict(cnu=cnu, M=M, logL=L, var=v, s_lin=np.polyfit(np.log(g.Z), et, 1)[0], any_growing=(et > 0).any()))
tr = pd.DataFrame(tr)
print("\n=== tracked mode, eta + c_nu*visc ===")
for cnu, g in tr.groupby("cnu"):
    m = g[g["var"] != "fixT"]
    print(f"c_nu={cnu}: median d eta_tot/dlnZ={m.s_lin.median():.4f} frac neg={np.mean(m.s_lin < 0):.2f} any growing={m.any_growing.mean():.2f} n={len(m)}")
