"""Stage 2 / ratio: light-curve checks on OGLE-III LMC integer-ratio stars vs controls.

Groups (N = 7-9): integer |phi| < 0.03 (all) and control |phi| > 0.1 (300 random).
Per star (I-band, OGLE-III):
  * refined ratio: LSP frequency refit (1-harmonic), pulsation frequency re-found in the
    LSP-subtracted residual near the catalogue value  -> is the integer-ness robust?
  * LSP harmonic amplitudes k = 1..12 (with trend)     -> is the 'pulsation' just an LSP harmonic?
  * seasonal phase coherence R of the pulsation (LSP k<=4 removed, one sinusoid per season,
    best linear phase drift allowed)                     -> lock predicts more coherent integer stars
Also measures the LSP harmonic floor in stars whose pulsation lies far away (r = 11.5-14).
Outputs: results/stage2_ratio/lc_tests.csv, lc_harmonic_floor.csv, lc_tests_summary.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml import ogle3  # noqa: E402

DATA = ROOT / "data" / "ogle3"
OUT = ROOT / "results" / "stage2_ratio"
Z = lambda tt, f: np.array([np.cos(2 * np.pi * f * tt), np.sin(2 * np.pi * f * tt), np.ones_like(tt)]).T


def season_coherence(t, y, fp, fL):
    br = np.where(np.diff(t) > 60)[0]
    phs, tm = [], []
    for sg in np.split(np.arange(len(t)), br + 1):
        if len(sg) < 15 or (t[sg].max() - t[sg].min()) < 2 / fp:
            continue
        cs, *_ = np.linalg.lstsq(Z(t[sg], fp), y[sg], rcond=None)
        phs.append(np.arctan2(cs[1], cs[0])); tm.append(t[sg].mean())
    if len(phs) < 5:
        return np.nan, len(phs)
    phs, tm = np.array(phs), np.array(tm)
    R = max(abs(np.exp(1j * (phs - 2 * np.pi * df * tm)).mean()) for df in np.linspace(-0.3, 0.3, 121) * fL)
    return R, len(phs)


def local_peak(t, y, f0, span=0.02, n=201):
    best = (0, f0)
    for f in np.linspace(f0 * (1 - span), f0 * (1 + span), n):
        c, *_ = np.linalg.lstsq(Z(t, f), y, rcond=None)
        a = np.hypot(c[0], c[1])
        if a > best[0]:
            best = (a, f)
    return best


def analyse(row, lcdir, K=12):
    d = np.loadtxt(lcdir / f"{row.id}.dat", ndmin=2)
    t, m = d[:, 0], d[:, 1]
    t0 = t.mean()
    fL = ogle3.refine_lsp(t, m, row.PL)
    X = ogle3.design(t, fL, K, t0)
    c, *_ = np.linalg.lstsq(X, m, rcond=None)
    amp = np.hypot(c[3::2], c[4::2])
    noise = (m - X @ c).std() * np.sqrt(2 / len(t))
    X1 = ogle3.design(t, fL, 1, t0)
    y1 = m - X1 @ np.linalg.lstsq(X1, m, rcond=None)[0]
    ap, fp = local_peak(t, y1, 1 / row.Pp)
    X4 = ogle3.design(t, fL, 4, t0)
    y4 = m - X4 @ np.linalg.lstsq(X4, m, rcond=None)[0]
    R, nseg = season_coherence(t, y4, 1 / row.Pp, fL)
    out = dict(id=row.id, N=row.N, r_cat=row.r, r_ref=fp / fL, AL_fit=amp[0], Ap_fit=ap,
               noise=noise, n=len(t), R=R, nseg=nseg)
    for k in range(1, K + 1):
        out[f"h{k}"] = amp[k - 1] / amp[0]
    return out


def main():
    T = pd.read_csv(OUT / "ogle3_lmc_ratios.csv")
    q = T.N.between(7, 9)
    I = T[q & (T.phi.abs() < 0.03)].drop_duplicates("id").assign(grp="integer")
    C = T[q & (T.phi.abs() > 0.1)].drop_duplicates("id")
    C = C[~C.id.isin(I.id)].sample(300, random_state=1).assign(grp="control")
    F = T[T.r.between(11.5, 14)].drop_duplicates("id")
    F = F[~F.id.isin(set(I.id) | set(C.id))].sample(300, random_state=2).assign(grp="far")
    S = pd.concat([I, C, F], ignore_index=True)
    lcdir = ogle3.fetch_lightcurves(DATA, "lmc", S.id.tolist())
    res = []
    for _, row in S.iterrows():
        if not (lcdir / f"{row.id}.dat").exists():
            continue
        o = analyse(row, lcdir)
        o["grp"] = row.grp
        res.append(o)
    R = pd.DataFrame(res)
    R["phi_ref"] = R.r_ref - np.round(R.r_ref)
    R.to_csv(OUT / "lc_tests.csv", index=False)

    from scipy.stats import mannwhitneyu
    lines = []
    for g, G in R[R.grp != "far"].groupby("grp"):
        hN = np.array([G[f"h{n}"].iloc[i] for i, n in enumerate(G.N)])
        hnb = np.array([0.5 * (G[f"h{n-1}"].iloc[i] + G[f"h{n+1}"].iloc[i]) for i, n in enumerate(G.N)])
        lines.append(f"{g:8s} n={len(G)}  refit |phi|<0.03: {(G.phi_ref.abs()<0.03).mean():.3f}  "
                     f"refit |phi|<0.10: {(G.phi_ref.abs()<0.10).mean():.3f}  median|r_ref-r_cat| {np.median(abs(G.r_ref-G.r_cat)):.3f}  "
                     f"h2-6/A1 {np.sqrt((G[[f'h{k}' for k in range(2,7)]]**2).mean(axis=1)).median():.3f}  "
                     f"hN {np.median(hN):.3f}  h(N+-1) {np.median(hnb):.3f}  Ap/AL {np.median(G.Ap_fit/G.AL_fit):.3f}  "
                     f"R(coherence) {G.R.median():.3f}")
    a, b = R.R[R.grp == "integer"].dropna(), R.R[R.grp == "control"].dropna()
    lines.append(f"Mann-Whitney R integer vs control: p = {mannwhitneyu(a, b).pvalue:.3f}")
    Fh = R[R.grp == "far"]
    lines.append("harmonic floor (far group, r=11.5-14), median h_k/h_1: " +
                 " ".join(f"k{k}={Fh[f'h{k}'].median():.3f}" for k in range(2, 10)) +
                 f"  white-noise/A1={np.median(Fh.noise/Fh.AL_fit):.3f}")
    txt = "\n".join(lines)
    (OUT / "lc_tests_summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
