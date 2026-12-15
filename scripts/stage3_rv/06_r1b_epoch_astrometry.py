"""R1b (registered addendum in docs/preregistration_b2_rv.md): search the Gaia DR4
epoch astrometry of the 500 LSP-RV stars with the largest binary-predicted wobble for
a photocentre motion that follows the RV curve.

Per transit: mean AL centroid of CCDs used by AGIS, mean scan angle psi, mean colour factor,
parallax factor, time (TCB ns -> days since J2010.0 = Gaia time).
Model: AL = da* sin psi + dd cos psi + (pmra sin psi + pmdec cos psi) tau + plx * pf + k*cf
          + c(t) (A_a sin psi + A_d cos psi) + s(t) (B_a sin psi + B_d cos psi)
c, s = cos, sin of 2 pi f_rv (t - t_ref) + phi_rv (DR4 RV model at the LSP frequency;
convention cos(+phi) verified on 431 stars' epoch RVs).
Binary (circular): |A| = a (true angular semi-major axis of the giant) >= alpha_min = K P / (2 pi d).
Q = sum(|A|^2 - tr Cov A) / sum alpha_min^2. Placebos: random phase, frequency x1.37.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
W = Path("/home/user/work/rv")
OUT = ROOT / "results" / "stage3_rv"
KM_AU = 1.495978707e8
rng = np.random.default_rng(7)


def P(x):
    return np.array([float(v) if v.strip() not in ("NaN", "nan", "") else np.nan for v in str(x).strip("()").split(",")])


def transits(f):
    d = pd.read_csv(f)
    rows = []
    for _, r in d.iterrows():
        al = P(r.centroid_pos_al)
        used = np.array([v.strip() == "true" for v in str(r.used_by_agis_al).strip("()").split(",")])
        if len(used) != len(al):
            continue
        m = used & np.isfinite(al)
        if m.sum() < 3:
            continue
        rows.append(dict(t=np.nanmean(P(r.obs_time_tcb)[m]) / 86400e9, al=al[m].mean(),
                         psi=np.radians(np.nanmean(P(r.scan_pos_angle)[m])), cf=np.nanmean(P(r.colour_factor_al)[m]),
                         pf=r.parallax_factor_al))
    return pd.DataFrame(rows)


def fit(x, th):
    s, c = np.sin(x.psi.to_numpy()), np.cos(x.psi.to_numpy())
    tau = (x.t.to_numpy() - 2500) / 365.25
    cc, ss = np.cos(th), np.sin(th)
    X = np.column_stack([s, c, s * tau, c * tau, x.pf, x.cf, cc * s, cc * c, ss * s, ss * c])
    y = x.al.to_numpy()
    keep = np.ones(len(y), bool)
    for _ in range(2):
        b, *_ = np.linalg.lstsq(X[keep], y[keep], rcond=None)
        res = y - X @ b
        sig = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep])))
        keep = np.abs(res) < 5 * sig
    Xk = X[keep]
    b, *_ = np.linalg.lstsq(Xk, y[keep], rcond=None)
    res = y[keep] - Xk @ b
    s2 = res @ res / (keep.sum() - X.shape[1])
    cov = np.linalg.inv(Xk.T @ Xk) * s2
    A = b[6:8]
    return dict(A2=A @ A, trA=cov[6, 6] + cov[7, 7], B2=b[8:10] @ b[8:10], trB=cov[8, 8] + cov[9, 9],
                plx_fit=b[4], rms=np.sqrt(s2), n_tr=int(keep.sum()), Aa=A[0], Ad=A[1])


def main():
    s = pd.read_parquet(W / "sample.parquet").merge(pd.read_parquet(W / "reftime.parquet"), on="source_id")
    tg = pd.read_csv(W / "astro_targets.csv")
    rows = []
    for sid in tg.source_id:
        f = W / "raw" / "ast1" / f"{sid}.csv"
        if not f.exists():
            continue
        x = transits(f)
        if len(x) < 20:
            continue
        r = s[s.source_id == sid].iloc[0]
        alpha = r.k_lsp * r.p_lsp * 86400 / (2 * np.pi) / KM_AU * r.parallax
        th0 = 2 * np.pi * r.frv_lsp * (x.t.to_numpy() - r.model_reference_time) + r.phrv_lsp
        out = dict(source_id=sid, alpha=alpha, parallax=r.parallax, G=r.phot_g_mean_mag, K=r.k_lsp, P=r.p_lsp)
        for name, th in (("true", th0), ("randphase", th0 + rng.uniform(0, 2 * np.pi)),
                         ("freq137", 2 * np.pi * 1.37 * r.frv_lsp * (x.t.to_numpy() - r.model_reference_time))):
            q = fit(x, th)
            out.update({f"{k}_{name}": v for k, v in q.items()})
        rows.append(out)
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "r1b_stars.csv", index=False)
    summ = []
    for name in ("true", "randphase", "freq137"):
        num = (d[f"A2_{name}"] - d[f"trA_{name}"]).to_numpy()
        den = (d.alpha ** 2).to_numpy()
        Q = num.sum() / den.sum()
        bs = []
        for _ in range(4000):
            i = rng.integers(0, len(d), len(d))
            bs.append(num[i].sum() / den[i].sum())
        bs = np.array(bs)
        summ.append(dict(version=name, n=len(d), Q=Q, se=bs.std(), q_lo95=np.percentile(bs, 2.5),
                         q_hi95=np.percentile(bs, 97.5),
                         QB=((d[f"B2_{name}"] - d[f"trB_{name}"]).sum() / den.sum()),
                         med_rms=d[f"rms_{name}"].median(), med_alpha=d.alpha.median(),
                         plx_ratio_med=(d[f"plx_fit_{name}"] / d.parallax).median()))
    r = pd.DataFrame(summ)
    r.to_csv(OUT / "r1b_summary.csv", index=False)
    print(r.round(4).to_string())


if __name__ == "__main__":
    main()
