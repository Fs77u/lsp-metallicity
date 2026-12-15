"""R1 post-hoc (NOT registered; the registered R1 had only 10 stars -> undetermined).
Population version: excess astrometric variance of LSP-RV stars over matched controls
(non-LSP LPVs with RV, nearest neighbour in G, BP-RP, log parallax; P/A matching is impossible
because LSP-like (P, A) pairs do not occur among non-LSP stars),
in bins of the binary-predicted wobble alpha_min = K P / (2 pi d).
Binary predicts  <eps^2>_LSP - <eps^2>_ctrl  >=  <(0.36 alpha_min)^2>  (lower bound) and
typically ~ <(0.53 alpha_true)^2> with alpha_true = alpha_min / sin i.
Bootstrap errors.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

ROOT = Path(__file__).resolve().parents[2]
W = Path("/home/user/work/rv")
OUT = ROOT / "results" / "stage3_rv"
KM_AU = 1.495978707e8
rng = np.random.default_rng(2)


def main():
    s = pd.read_parquet(W / "sample.parquet")
    good = (s.parallax / s.parallax_error > 5) & ~s.ell & s.astrometric_excess_noise.notna() & s.bp_rp.notna()
    lsp = s[good & s.has_lsp & s.k_lsp.notna()].copy()
    ctl = s[good & ~s.has_lsp].copy()
    lsp["alpha"] = lsp.k_lsp * lsp.p_lsp * 86400 / (2 * np.pi) / KM_AU * lsp.parallax

    def feats(d):
        return np.column_stack([d.phot_g_mean_mag, d.bp_rp, 2 * np.log10(d.parallax)])
    Xl, Xc = feats(lsp), feats(ctl)
    mu, sd = Xc.mean(0), Xc.std(0)
    nn = NearestNeighbors(n_neighbors=5).fit((Xc - mu) / sd)
    dist, idx = nn.kneighbors((Xl - mu) / sd)
    e2c = (ctl.astrometric_excess_noise.to_numpy() ** 2)[idx].mean(1)
    lsp["d_e2"] = lsp.astrometric_excess_noise ** 2 - e2c
    lsp["pred_lo"] = (0.36 * lsp.alpha) ** 2
    # isotropic sin i, mean of 1/sin^2 i is divergent; use median-orientation factor 0.53/ <sin i>=pi/4
    lsp["pred_typ"] = (0.53 * lsp.alpha / (np.pi / 4)) ** 2
    rows = []
    bins = [0, 0.01, 0.02, 0.04, 0.06, 0.1, 1]
    for lo, hi in zip(bins[:-1], bins[1:]):
        t = lsp[(lsp.alpha >= lo) & (lsp.alpha < hi)]
        if len(t) < 5:
            continue
        bs = [t.d_e2.to_numpy()[rng.integers(0, len(t), len(t))].mean() for _ in range(2000)]
        rows.append(dict(alpha_lo=lo, alpha_hi=hi, n=len(t), obs_d_eps2=t.d_e2.mean(), se=np.std(bs),
                         pred_lower=t.pred_lo.mean(), pred_typical=t.pred_typ.mean(),
                         obs_rms_mas=np.sign(t.d_e2.mean()) * np.sqrt(abs(t.d_e2.mean())),
                         pred_lower_rms_mas=np.sqrt(t.pred_lo.mean())))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "r1_excess_variance.csv", index=False)
    print(r.to_string(float_format=lambda x: f"{x:.5f}"))
    # pooled over alpha>=0.04
    t = lsp[lsp.alpha >= 0.04]
    z = (t.d_e2.mean() - t.pred_lo.mean()) / (t.d_e2.std() / np.sqrt(len(t)))
    base = lsp[lsp.alpha < 0.01].d_e2.mean()
    for lo in (0.04, 0.06, 0.1):
        t = lsp[lsp.alpha >= lo]
        bs = [t.d_e2.to_numpy()[rng.integers(0, len(t), len(t))].mean() for _ in range(2000)]
        print(f"contrast alpha>={lo}: n={len(t)} obs={t.d_e2.mean()-base:.5f}+-{np.std(bs):.5f}  pred_lower={t.pred_lo.mean():.5f} pred_typ={t.pred_typ.mean():.5f}")
    print("pooled alpha>=0.04: n", len(t), "obs", t.d_e2.mean(), "pred_lo", t.pred_lo.mean(), "z(obs-pred_lo)", z)


if __name__ == "__main__":
    main()
