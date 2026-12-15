import numpy as np

from lspml import gaia_emul as ge


def _lc(a_lsp, seed=1):
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(0, 2000, 40))
    t = np.sort(np.concatenate([t, t + 0.25, t[:20] + 0.07]))
    out = {}
    for b, s in zip(ge.BANDS, (1, 0.7, 1.4)):
        y = s * (0.05 * np.cos(2 * np.pi * t / 60) + a_lsp * np.cos(2 * np.pi * t / 520 + 1))
        out[b] = (t, y + rng.normal(0, 0.005, len(t)), np.full(len(t), 0.005))
    return out


def test_pulsator_without_lsp_is_not_flagged():
    r = ge.run_pipeline(_lc(0.0))
    assert r["published"]
    assert abs(r["periods"][0] - 60) < 1
    assert not ge.lsp_dominant(r)[0]


def test_dominant_lsp_is_flagged():
    r = ge.run_pipeline(_lc(0.08))
    f, P, A = ge.lsp_dominant(r)
    assert f and abs(P - 520) < 20 and abs(A - 0.08) < 0.01


def test_period_match_eq_b1():
    assert ge.periods_match(500, 505, 2000, 2000)
    assert not ge.periods_match(500, 600, 2000, 2000)
