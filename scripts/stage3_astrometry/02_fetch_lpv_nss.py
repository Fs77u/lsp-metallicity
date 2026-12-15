import sys; sys.path.insert(0,'/home/user/lsp-massloss')
from lspml.tap import run
q="""SELECT n.source_id, n.solution_type, n.period, n.period_error, n.eccentricity, n.inclination, n.semi_major_axis, n.semi_major_axis_error,
 n.a_thiele_innes, n.b_thiele_innes, n.f_thiele_innes, n.g_thiele_innes, n.semi_amplitude_primary, n.semi_amplitude_primary_error,
 n.significance, n.goodness_dummy, n.parallax AS nss_parallax, n.parallax_error AS nss_parallax_error, n.flags AS nss_flags, n.astrometric_jitter, n.efficiency, n.bootstrap_probability,
 n.flux_factor_cms_vim, n.mass_function, n.gof,
 l.model_phot_frequency, l.model_g_amplitude, l.model_rv_frequency, l.model_rv_amplitude, l.chemical_type, l.score_lpv,
 g.parallax, g.parallax_error, g.ruwe, g.astrometric_excess_noise, g.phot_g_mean_mag, g.bp_rp, g.ra, g.dec
FROM gaiadr4.nss_two_body_orbit n JOIN gaiadr4.vari_long_period_variable l USING(source_id) JOIN gaiadr4.gaia_source g USING(source_id)
WHERE l.score_lpv>=3""".replace("n.goodness_dummy, ","")
run(q, out="/home/user/wob/lpv_nss.parquet")
q2="""SELECT n.*, l.model_phot_frequency, l.model_g_amplitude, l.model_rv_frequency, l.model_rv_amplitude, l.chemical_type,
 g.parallax AS gs_parallax, g.ruwe, g.phot_g_mean_mag, g.bp_rp
FROM gaiadr4.nss_vim_fl n JOIN gaiadr4.vari_long_period_variable l USING(source_id) JOIN gaiadr4.gaia_source g USING(source_id) WHERE l.score_lpv>=3"""
run(q2, out="/home/user/wob/lpv_vim.parquet")
