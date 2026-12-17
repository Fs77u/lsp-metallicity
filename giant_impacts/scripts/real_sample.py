import sys, time
sys.path.insert(0, "scripts")
from tap import tap_async
lo, hi, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
q = f"""SELECT g.source_id, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.ruwe, g.ipd_frac_multi_peak,
v.abbe_mag_g_fov, v.std_dev_over_rms_err_mag_g_fov, v.skewness_mag_g_fov, v.kurtosis_mag_g_fov, v.range_mag_g_fov,
v.trimmed_range_mag_g_fov, v.num_selected_g_fov, v.abbe_mag_bp, v.abbe_mag_rp, v.pearson_mag_g_rp, v.spearman_g_bp
FROM gaiadr4.vari_summary AS v JOIN gaiadr4.gaia_source AS g ON g.source_id=v.source_id
WHERE v.source_id BETWEEN {lo} AND {hi} AND g.source_id BETWEEN {lo} AND {hi} AND v.mean_mag_bp - v.mean_mag_rp > 1.1 AND v.median_mag_g_fov < 19
AND v.num_selected_g_fov >= 20 AND v.abbe_mag_g_fov < 1.0 AND v.std_dev_over_rms_err_mag_g_fov > 1.1 AND v.skewness_mag_g_fov < -0.2
AND g.phot_g_mean_mag < 19 AND g.bp_rp > 1.2 AND g.parallax_over_error > 5
AND g.parallax > 100*power(10, (2.5*g.bp_rp + 1.5 - g.phot_g_mean_mag)/5)"""
t=time.time(); r=tap_async(q, poll=3); print(len(r), time.time()-t); r.to_pandas().to_parquet(out)
