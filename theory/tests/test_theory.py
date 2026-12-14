import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lsptheory import candidates, star  # noqa: E402
from lsptheory.shell import ShellParams, classify, simulate  # noqa: E402


def test_metal_poor_giants_are_hotter_and_smaller():
    T0, T1 = star.teff(4000, 1.2, 0.0), star.teff(4000, 1.2, -1.0)
    assert T1 > T0
    assert star.radius(4000, T1) < star.radius(4000, T0)
    assert star.r_cond(T1) > star.r_cond(T0)


def test_pulsation_period_in_tdyn_is_constant():
    # P and t_dyn both scale as rho^-1/2
    for M, R in [(1.0, 100.0), (2.0, 300.0)]:
        ratio = star.period_days(M, R) / star.tdyn_days(M, R)
        assert np.isclose(ratio, star.p_puls_in_tdyn())


def test_mrp_mapping_puts_trgb_near_minus4():
    assert abs(float(star.m_rp(2500.0)) + 4.0) < 0.2
    assert np.isclose(float(star.m_rp(star.l_from_mrp(-2.0))), -2.0)


def test_kepler_ratio_roundtrip():
    r = candidates.kepler_radius_for_ratio(8.0)
    assert np.isclose(candidates.kepler_ratio(r), 8.0)
    assert 1.5 < r < 2.5


def test_binary_scenario_predicts_negative_slope():
    assert candidates.binary_beta() < -0.5


def _run(gam_d, u_s, n_each=1, t_total=500):
    gam_d = np.repeat(gam_d, n_each)
    n = gam_d.size
    P = star.p_puls_in_tdyn()
    p = ShellParams(P=np.full(n, P), u_s=np.full(n, u_s), gam_d=gam_d, r_c=np.full(n, 1.9),
                    tau_d=np.full(n, 1.0), gam_th=np.zeros(n))
    res = simulate(p, t_total=t_total, seed=2)
    return classify(res, P)


def test_super_eddington_dust_gives_wind():
    lab, _ = _run(np.array([1.3]), 0.7)
    assert lab[0] == "wind"


def test_weak_shocks_give_no_dusty_cycle():
    lab, _ = _run(np.array([0.5]), 0.3)
    assert lab[0] == "quiet"


def test_bound_dusty_shell_gives_long_cycle():
    lab, ratio = _run(np.array([0.6]), 0.75)
    assert lab[0] == "lsp"
    assert ratio[0] > 3


def test_more_dust_support_lengthens_cycle():
    lab, ratio = _run(np.array([0.0, 0.7]), 0.75, t_total=800)
    assert (lab == "lsp").all()
    assert ratio[1] > ratio[0]
