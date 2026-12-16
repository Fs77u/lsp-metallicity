"""Stage 4D, tests W1/W2 (docs/stage4_indep_prereg.md): LSP incidence vs the wide-binary companion's [M/H].

Output: results/stage4_indep/wb_tests.csv, wb_contamination.csv, data/wb/wb_pairs.parquet
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "stage4_indep"))
from common import logit_fit, lum_dummies  # noqa: E402

WB = ROOT / "data" / "wb"
OUT = ROOT / "results" / "stage4_indep"
AKS_A0 = 0.078
SIG_ERR = 0.10


def gsp_strict(f):
    f = f.fillna("9" * 13).astype(str)
    return f.str[:13] == "0" * 13


def companions(mode, mh, lpv_ids):
    c = pd.read_parquet(WB / f"cand_{mode}.parquet")
    c = c[(c.c_phot_g_mean_mag < 17.65) & ~c.c_source_id.isin(lpv_ids)]
    c = c.merge(mh.add_prefix("c_").rename(columns={"c_source_id": "c_source_id"}), on="c_source_id", how="left")
    c = c[c.c_c_score_lpv.isna()]
    c["c_mh_gsp"] = np.where(gsp_strict(c.c_flags_gspspec), c.c_mh_gspspec, np.nan)
    return c


def contamination(real, shift, bins=(0, 1000, 2000, 3000, 5000, 7500, 10000, 15000, 20000)):
    a = np.histogram(real.s_au, bins)[0]
    b = np.histogram(shift.s_au, bins)[0]
    t = pd.DataFrame(dict(s_lo=bins[:-1], s_hi=bins[1:], real=a, shift=b))
    t["cum_fc"] = t["shift"].cumsum() / np.maximum(t.real.cumsum(), 1)
    ok = t[t.cum_fc <= 0.20]
    return t, (ok.s_hi.max() if len(ok) else bins[1])


def pick(c, col):
    c = c[np.isfinite(c[col])].sort_values(["source_id", "c_phot_g_mean_mag"])
    return c.drop_duplicates("source_id")


def prep_lpv():
    d = pd.read_parquet(WB / "lpv_near.parquet")
    d["M_Ks"] = d.k_m_2mass - AKS_A0 * d.A0_map.fillna(0) + 5 * np.log10(d.parallax / 100)
    return d[~d.ell.astype(bool) & np.isfinite(d.M_Ks) & (d.M_Ks < -4.5)]


def fit(d, col, flag="lsp_dom", extra=()):
    X, off = lum_dummies(d.M_Ks)
    X = np.column_stack([X, d[col].to_numpy(float)] + [d[c].to_numpy(float) for c in extra])
    b, C = logit_fit(X, d[flag].to_numpy(float))
    return b[off], np.sqrt(C[off, off])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mh = pd.read_parquet(WB / "companion_mh.parquet")
    lpvall = pd.read_parquet("/mnt/project-files/stage3_agb/stage3_stars.parquet", columns=["source_id"])
    lpv_ids = set(lpvall.source_id)
    real = companions("real", mh, lpv_ids)
    shift = companions("shift", mh, lpv_ids)
    tab, smax = contamination(real, shift)
    tab.to_csv(OUT / "wb_contamination.csv", index=False)
    print(tab.to_string(), "\ns_max =", smax)
    d = prep_lpv()
    main_dd = None
    pairs = d.merge(pick(real[real.s_au < smax], 's_au').drop(columns=[c for c in ['ra','dec'] if c in real]), on='source_id')
    pairs.to_csv(OUT / 'wb_pairs_targets.csv', index=False)
    print('pairs with M_Ks<-4.5 LPV (any companion metallicity):', len(pairs), 'LSP', int(pairs.lsp_dom.sum()),
          '| companion XGBoost', int(pairs.c_mh_xgboost.notna().sum()), 'GSP-Spec strict', int(pairs.c_mh_gsp.notna().sum()),
          'GSP-Spec any', int(pairs.c_mh_gspspec.notna().sum()), 'companion has BP-RP', int(pairs.c_bp_rp.notna().sum()))
    rows = []
    for col, lab in (("c_mh_xgboost", "XGBoost"), ("c_mh_gsp", "GSP-Spec strict")):
        for sm, tag in ((smax, ""), (smax / 2, " s_max/2")):
            pr = pick(real[real.s_au < sm], col)
            ps = pick(shift[shift.s_au < sm], col)
            dd = d.merge(pr[["source_id", col, "c_bp_rp", "c_phot_g_mean_mag", "s_au", "dv_kms"]], on="source_id")
            n_shift = d.source_id.isin(ps.source_id).sum()
            fc = n_shift / max(len(dd), 1)
            if len(dd) < 15:
                rows.append(dict(model=f"W1 {lab}{tag}", n=len(dd)))
                continue
            var = dd[col].var()
            lam = max(0.0, 1 - SIG_ERR ** 2 / var) * (1 - fc)
            b, se = fit(dd, col)
            rows.append(dict(model=f"W1 {lab}{tag}", n=len(dd), n_lsp=int(dd.lsp_dom.sum()), beta=b, se=se, z=b / se,
                             fc=fc, var_mh=var, lam=lam, pred=-0.36 * lam, s_max=sm))
            if col == "c_mh_xgboost" and not tag:
                dd.to_parquet(WB / "wb_pairs.parquet")
                main_dd = dd
                for name, kw in (("W1 lsp_any", dict(flag="lsp_any")), ("W1 +comp BP-RP,G", dict(extra=("c_bp_rp", "c_phot_g_mean_mag")))):
                    b, se = fit(dd, col, **kw)
                    rows.append(dict(model=name, n=len(dd), beta=b, se=se, z=b / se))
                x = dd.dropna(subset=["mh_xgboost"])
                for c2, nm in (("mh_xgboost", "W1-ref same pairs, LPV own XGBoost"), (col, "W1-ref same pairs, companion")):
                    b, se = fit(x, c2)
                    rows.append(dict(model=nm, n=len(x), beta=b, se=se, z=b / se))
    r = pd.DataFrame(rows)
    if main_dd is None:
        r.to_csv(OUT / 'wb_tests.csv', index=False)
        print(r.to_string())
        return
    # W2: LPV own XGBoost minus companion XGBoost, by LSP
    x = main_dd.dropna(subset=["mh_xgboost"]).copy()
    x["delta"] = x.mh_xgboost - x.c_mh_xgboost
    X, off = lum_dummies(x.M_Ks)
    X = np.column_stack([X, x.lsp_dom.astype(float), x.c_bp_rp.fillna(x.c_bp_rp.median())])
    bb, res, *_ = np.linalg.lstsq(X, x.delta, rcond=None)
    rr = x.delta - X @ bb
    s2 = (rr ** 2).sum() / (len(x) - X.shape[1])
    cov = s2 * np.linalg.pinv(X.T @ X)
    rng = np.random.default_rng(5)
    bs = []
    for _ in range(2000):
        j = rng.integers(0, len(x), len(x))
        bs.append(np.linalg.lstsq(X[j], x.delta.values[j], rcond=None)[0][off])
    w2 = dict(model="W2 delta(LPV-comp) LSP minus non-LSP", n=len(x), n_lsp=int(x.lsp_dom.sum()), beta=bb[off],
              se=np.std(bs), z=bb[off] / np.std(bs))
    r = pd.concat([r, pd.DataFrame([w2])], ignore_index=True)
    print("delta: median %.3f, robust sd %.3f, r(LPV,comp)=%.2f" % (x.delta.median(), 1.4826 * (x.delta - x.delta.median()).abs().median(),
          np.corrcoef(x.mh_xgboost, x.c_mh_xgboost)[0, 1]))
    r.to_csv(OUT / "wb_tests.csv", index=False)
    pd.set_option("display.width", 250)
    print(r.round(3).to_string())


if __name__ == "__main__":
    main()
