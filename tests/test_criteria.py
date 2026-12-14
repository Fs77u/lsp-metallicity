import numpy as np

from lspml.criteria import (abs_mag, dominant_index, is_ellipsoidal,
                            is_lsp_period, lsp_flags, wesenheit_grp)


def test_eq10_boundary():
    # P = 500 d -> 1e-7 * 500^2.5 = 0.559; capped by 0.35
    assert is_lsp_period(500, 0.2)
    assert not is_lsp_period(500, 0.4)
    # P = 100 d -> 1e-7 * 1e5 = 0.01: a 0.05 mag pulsator is not LSP
    assert not is_lsp_period(100, 0.05)
    assert is_lsp_period(100, 0.005)
    assert not is_lsp_period(np.nan, 0.1)


def test_eq9():
    assert is_ellipsoidal(0.05, 20.0)      # 2.5e-3*400 = 1.0 > 0.05
    assert not is_ellipsoidal(0.05, 2.0)   # 0.01 < 0.05
    assert not is_ellipsoidal(0.5, 50.0)   # A_G cap
    assert not is_ellipsoidal(0.05, np.nan)


def test_dominant_and_flags():
    P = np.array([[60.0, 600.0, np.nan],   # pulsation dominant, LSP secondary
                  [600.0, 60.0, np.nan],   # LSP dominant
                  [np.nan, np.nan, np.nan]])
    A = np.array([[0.10, 0.08, np.nan],
                  [0.15, 0.02, np.nan],
                  [np.nan, np.nan, np.nan]])
    assert list(dominant_index(A)) == [0, 0, -1]
    dom, any_ = lsp_flags(P, A)
    assert list(dom) == [False, True, False]
    assert list(any_) == [True, True, False]


def test_photometry():
    assert np.isclose(abs_mag(10.0, 1.0), 0.0)     # 1 kpc -> DM = 10
    assert np.isclose(wesenheit_grp(-5.0, 3.0, 1.0), -7.6)
