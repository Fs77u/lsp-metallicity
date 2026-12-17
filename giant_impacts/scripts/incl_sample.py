import sys, time
sys.path.insert(0, "scripts")
from tap import tap_async
lo, hi, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
q = f"""SELECT g.source_id, g.phot_g_mean_mag, g.phot_g_mean_flux, g.phot_g_mean_flux_error, g.phot_g_n_obs,
g.phot_bp_mean_flux_over_error, g.phot_bp_n_obs, g.phot_rp_mean_flux_over_error, g.phot_rp_n_obs,
g.bp_rp, g.parallax, g.ruwe, g.phot_variable_flag, g.phot_variable_score, g.ra, g.dec,
v.std_dev_over_rms_err_mag_g_fov, v.abbe_mag_g_fov, v.num_selected_g_fov, v.skewness_mag_g_fov, v.range_mag_g_fov
FROM gaiadr4.gaia_source AS g LEFT OUTER JOIN gaiadr4.vari_summary AS v ON v.source_id=g.source_id
WHERE g.source_id BETWEEN {lo} AND {hi}
AND g.phot_g_mean_mag < 19 AND g.bp_rp > 1.2 AND g.parallax_over_error > 5
AND g.parallax > 100*power(10, (2.5*g.bp_rp + 1.5 - g.phot_g_mean_mag)/5)"""
t=time.time(); r=tap_async(q, poll=3); print(len(r), time.time()-t)
r.to_pandas().to_parquet(out)
