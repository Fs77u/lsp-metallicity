"""Tests for the audit's independent code (run: python -m pytest -q audit/tests)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from auditlib.logit import fit_logit, design, robust_cov, bootstrap, lum_bins, separated_bins  # noqa: E402
from auditlib.lspclass import eq9, eq10, split_fourier, classify  # noqa: E402
from auditlib.sample import mks, base_cuts  # noqa: E402


def synth(n=20000, beta=-0.4, seed=3, shift=0.0):
    rng = np.random.default_rng(seed)
    mk = rng.uniform(-8, -4.5, n)
    feh = rng.normal(-0.3, 0.35, n) + 0.05 * (mk + 6)
    eta = -0.2 + 0.3 * (mk + 6) + beta * feh
    y = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    feh_obs = feh - shift * y          # a bias that makes LSP stars read low
    return pd.DataFrame({"MKs": mk, "FE_H": feh_obs, "y": y})


def fit_beta(df, col="FE_H"):
    lab = lum_bins(df.MKs.to_numpy(), 0.25, -8, -4.5, min_count=20)
    X, names, _ = design(df, [col], bins=lab)
    return fit_logit(X, df.y.to_numpy(), names)


def test_recovers_known_slope():
    r = fit_beta(synth())
    b, se = r.coef("FE_H")
    assert r.converged
    assert abs(b + 0.4) < 3 * se


def test_agrees_with_statsmodels():
    sm = pytest.importorskip("statsmodels.api")
    df = synth(5000)
    lab = lum_bins(df.MKs.to_numpy(), 0.25, -8, -4.5, min_count=20)
    X, names, _ = design(df, ["FE_H"], bins=lab)
    r = fit_logit(X, df.y.to_numpy(), names)
    g = sm.GLM(df.y.to_numpy(), X, family=sm.families.Binomial()).fit()
    np.testing.assert_allclose(r.beta, g.params, atol=1e-6)
    np.testing.assert_allclose(np.sqrt(np.diag(r.cov)), g.bse, rtol=1e-5)


def test_cluster_cov_matches_statsmodels():
    sm = pytest.importorskip("statsmodels.api")
    df = synth(4000)
    grp = np.random.default_rng(0).integers(0, 60, len(df))
    X, names, _ = design(df, ["FE_H"], bins=None)
    r = fit_logit(X, df.y.to_numpy(), names)
    C = robust_cov(X, df.y.to_numpy(), r.beta, grp)
    g = sm.GLM(df.y.to_numpy(), X, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": grp})
    np.testing.assert_allclose(np.sqrt(np.diag(C)), g.bse, rtol=2e-2)


def test_project_ridge_is_negligible_for_beta():
    df = synth(5000)
    lab = lum_bins(df.MKs.to_numpy(), 0.25, -8, -4.5, min_count=20)
    X, names, _ = design(df, ["FE_H"], bins=lab)
    b0 = fit_logit(X, df.y.to_numpy(), names).coef("FE_H")[0]
    b1 = fit_logit(X, df.y.to_numpy(), names, ridge=1e-4).coef("FE_H")[0]
    assert abs(b0 - b1) < 1e-3


def test_pure_bias_mimics_signal():
    """H2: with NO physical effect, a 0.04 dex low reading of LSP stars produces beta ~ -0.3."""
    df = synth(30000, beta=0.0, shift=0.04)
    b, se = fit_beta(df).coef("FE_H")
    assert b < -3 * se
    # and undoing the bias removes it
    b2, se2 = fit_beta(df.assign(FE_H=df.FE_H + 0.04 * df.y)).coef("FE_H")
    assert abs(b2) < 3 * se2


def test_separated_bins_detected_and_merged():
    v = np.array([-9.9, -9.8, -6, -6, -6, -5, -5, -5])
    y = np.array([1, 1, 0, 1, 0, 1, 0, 1], float)
    lab0 = np.digitize(v, np.arange(-10, -4, 0.5))
    assert separated_bins(lab0, y)  # the bright bin is all-LSP
    lab = lum_bins(v, 0.5, -10, -4.5, min_count=3)
    assert not separated_bins(lab, y)


def test_bootstrap_counts_failures():
    calls = {"n": 0}

    def f(idx):
        calls["n"] += 1
        if calls["n"] % 4 == 0:
            raise np.linalg.LinAlgError
        return float(len(idx))
    v, fails = bootstrap(f, np.arange(30), n_boot=40, seed=1)
    assert fails == 10 and len(v) == 30


def test_eq10_and_eq9_match_fpr_paper():
    # Eq. 10 (arXiv:2310.06051): A<0.35 and A<1e-7 P^2.5
    assert eq10(500, 0.2) and not eq10(500, 0.4)
    assert not eq10(100, 0.05) and eq10(100, 0.005)
    assert not eq10(np.nan, 0.1)
    # boundary: 1e-7*300^2.5 = 0.1559
    assert eq10(300, 0.155) and not eq10(300, 0.157)
    # Eq. 9: A<0.3 and A<2.5e-3 A_RV^2
    assert eq9(0.05, 20) and not eq9(0.05, 2) and not eq9(0.5, 50) and not eq9(0.05, np.nan)


def test_split_fourier_order():
    P, A, ok = split_fourier([1 / 600, 2 / 600, 1 / 60, 2 / 60], [0.1, 0.01, 0.05, 0.005])
    assert ok and np.allclose(P, [600, 60]) and np.allclose(A, [0.1, 0.05])
    # a model whose second entry is NOT the harmonic of the first is flagged
    P, A, ok = split_fourier([1 / 600, 1 / 60, 2 / 600, 2 / 60], [0.1, 0.05, 0.01, 0.005])
    assert not ok and np.allclose(sorted(P), [60, 600])
    assert classify([600, 60], [0.1, 0.05])[:2] == (True, True)
    assert classify([60, 600], [0.1, 0.05])[:2] == (False, True)


def test_mks_and_missing_extinction():
    assert np.isclose(mks(5.0, 0.0, 1.0), -5.0)          # 1 kpc
    assert np.isnan(mks(5.0, np.nan, 1.0))                 # project behaviour: star dropped
    assert np.isclose(mks(5.0, np.nan, 1.0, ak_missing="zero"), -5.0)
    assert np.isclose(mks(5.0, -0.1, 1.0), -5.0)           # negative A_K clipped
