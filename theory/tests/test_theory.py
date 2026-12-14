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


def test_tne_s_curve_and_window():
    from lsptheory.tne import TNEParams, classify as tclassify, simulate as tsim, turning_points
    p = TNEParams()
    nmin_lo, nmax_lo = turning_points(0.1, 1.0, p)
    nmin_hi, nmax_hi = turning_points(1.0, 1.0, p)
    assert nmin_lo > nmin_hi            # cool branch needs more gas at low Z
    assert np.isnan(turning_points(1e-5, 1.0, p)[0])   # no bistability without molecules
    Z = np.array([0.003, 0.3, 10.0])
    P = star.p_puls_in_tdyn()
    r = tsim(Z, 0.4, 1.0, P, 0.02, t_total=500, t_burn=100, seed=1)
    lab, ratio, cv = tclassify(r, P)
    assert lab[0] == "hot" and lab[2] == "cool"
    assert lab[1] == "lsp" and cv[1] < 0.1 and 3 < ratio[1] < 30


def test_tne_large_kicks_destroy_coherence():
    from lsptheory.tne import classify as tclassify, simulate as tsim
    P = star.p_puls_in_tdyn()
    r = tsim(np.array([0.3, 0.3]), 0.4, 1.0, P, np.array([0.02, 0.4]), t_total=600, t_burn=100, seed=3)
    _, _, cv = tclassify(r, P)
    assert cv[1] > 3 * cv[0]


def test_two_stage_cycles_at_very_low_z_and_brake_at_high_z():
    from lsptheory.tne import classify as tclassify, simulate as tsim, two_stage
    P = star.p_puls_in_tdyn()
    Z = np.array([1e-3, 1e-3, 3.0])
    r = tsim(Z, np.array([100.0, 100.0, 100.0]), 1.0, P, 0.0, p=two_stage(), t_total=500, t_burn=50)
    lab, ratio, _ = tclassify(r, P)
    assert lab[0] == "lsp" and 5 < ratio[0] < 30
    amp = np.log(r.N_max / r.N_min)
    assert amp[2] < 0.6 * amp[0]   # metal lines shrink the cycle


def test_mode_saturation_vs_growth_amplitude_slope():
    from lsptheory.mode import population
    rng = np.random.default_rng(0)
    mh = rng.normal(-0.3, 0.35, 20000)
    _, A_s = population(mh, 1.0, 0.6, 0.97, rng=np.random.default_rng(1), where="saturation")
    det = A_s > 0.5
    slope_s = np.polyfit(mh[det], np.log10(A_s[det]), 1)[0]
    assert -0.5 < slope_s < -0.2          # metals set saturation -> smaller amplitude at high Z
    _, A_g = population(mh, 1.0, 0.6, 3.6, rng=np.random.default_rng(1), where="growth")
    det = A_g > 1.9
    slope_g = np.polyfit(mh[det], np.log10(A_g[det]), 1)[0]
    assert abs(slope_g) < 0.1             # metals in the growth rate -> amplitude slope ~ 0


def test_mlt_radiative_and_convective_limits():
    from lsptheory.envelope import mlt
    nab, nme = mlt(0.2, 0.4, 1.0)          # radiative
    assert np.isclose(nab, 0.2) and nme == 0
    nab, nme = mlt(10.0, 0.4, 1e-6)        # efficient convection -> nearly adiabatic
    assert 0.4 < nab < 0.41
    nab, nme = mlt(10.0, 0.4, 1e3)         # inefficient -> nearly radiative
    assert nab > 9.0


def test_chebyshev_derivative():
    from lsptheory.oscill import cheb
    D, x = cheb(24)
    assert np.allclose(D @ np.sin(x), np.cos(x), atol=1e-8)


def test_saio_example_reproduced():
    """Saio+2015 Fig. 2 example: Pi=414 d (needs MESA tables; skipped otherwise)."""
    import pytest
    from lsptheory import microphys
    if not (microphys.CACHE / "kap.npz").exists():
        pytest.skip("MESA tables not fetched")
    from lsptheory import envelope as en, oscill as osc
    p = en.EnvParams(M=1.98, L=10 ** 3.509, alpha=1.2, Z=0.008)
    env = en.model_at(p, 10 ** 3.483)
    m = osc.find_ocm(env, conv="saio")[0]
    assert abs(m["period_days"] - 414) < 25 and 0.5 < m["eta"] < 0.9
