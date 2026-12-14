"""DR4 LPV 多周波モデルの分解（features_iforest.py と lsp_odd.py で共用）"""
import numpy as np
import pandas as pd


def parse_arr(v):
    """DR4 の配列列（"[a b c]" 文字列）を numpy 配列に"""
    if isinstance(v, str) and v.startswith("["):
        return np.array(v.strip("[]").split(), float)
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return np.array([])
    return np.atleast_1d(np.asarray(v, float))


def lpv_periods(df):
    """DR4 LPV の多周波モデルを分解。model_phot_frequency は [f1, 2f1, f2, 2f2, ...]（各独立周波数＋第一高調波）。
    返り値: 主周期(G振幅最大)、最長周期、LSP的な周期比、RV周期と最も近い測光周期の比など"""
    rows = []
    for fr, ag, ab, ar, ph, frv, arv, prv in zip(
            df.model_phot_frequency, df.model_g_amplitude, df.model_bp_amplitude, df.model_rp_amplitude,
            df.model_g_phase, df.model_rv_frequency, df.model_rv_amplitude, df.model_rv_phase):
        f, g, b, r, p = (parse_arr(x) for x in (fr, ag, ab, ar, ph))
        f, g = f[0::2], g[0::2]
        b, r, p = b[0::2] if len(b) else b, r[0::2] if len(r) else r, p[0::2] if len(p) else p
        d = dict(n_indep=len(f))
        if len(f) == 0:
            rows.append(d); continue
        i = int(np.argmax(g)); P = 1 / f
        d.update(P_main=P[i], ampG_main=g[i], ampG_tot=np.sum(g),
                 amp_bp_rp=(b[i] / r[i]) if len(b) > i and len(r) > i and r[i] > 0 else np.nan)
        j = int(np.argmax(P)); d.update(P_long=P[j], ampG_long=g[j],
                                        P_short=np.min(P), ampG_short=g[int(np.argmin(P))])
        if len(f) >= 2:
            short = np.min(P); d["ratio_long_short"] = P[j] / short
            d["amp_ratio_long_short"] = g[j] / g[int(np.argmin(P))]
        fv, av, pv = parse_arr(frv), parse_arr(arv), parse_arr(prv)
        if len(fv):
            k = int(np.argmax(av)); Prv = 1 / fv[k]
            d["rvamp"] = av[k]; d["P_rv"] = Prv
            m = int(np.argmin(np.abs(np.log(P / Prv))))
            d["mm_period_rv_phot"] = np.log10(Prv / P[m])   # RV周期と最寄りの測光周期のズレ
            d["rv_matches_long"] = float(m == j and len(f) >= 2)
            if len(p) > m and len(pv) > k:
                d["mm_phase_rv_g"] = ((pv[k] - p[m]) / (2 * np.pi) + 0.5) % 1 - 0.5
        rows.append(d)
    return pd.DataFrame(rows, index=df.index)
