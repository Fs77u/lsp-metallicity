import sys, time
sys.path.insert(0, "scripts")
from tap import tap_async
lo, hi = int(sys.argv[1]), int(sys.argv[2])
q = f"""SELECT floor(v.skewness_mag_g_fov*2)/2 AS k, count(*) AS n FROM gaiadr4.vari_summary AS v
WHERE v.source_id BETWEEN {lo} AND {hi} AND v.mean_mag_bp - v.mean_mag_rp > 1.1 AND v.median_mag_g_fov < 19
AND v.num_selected_g_fov >= 20 AND v.abbe_mag_g_fov < 0.9 AND v.std_dev_over_rms_err_mag_g_fov > 1.2 AND v.skewness_mag_g_fov < 0
GROUP BY k ORDER BY k"""
t=time.time(); r=tap_async(q, poll=3); print(time.time()-t); r.pprint(max_lines=40)
