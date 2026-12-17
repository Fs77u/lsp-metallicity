import sys, time
sys.path.insert(0, "scripts")
from tap import tap_async
lo, hi = int(sys.argv[1]), int(sys.argv[2])
q = f"""SELECT floor(v.abbe_mag_g_fov*10) AS ab, floor(v.std_dev_over_rms_err_mag_g_fov*2) AS s, count(*) AS n FROM gaiadr4.vari_summary AS v
WHERE v.source_id BETWEEN {lo} AND {hi} AND v.mean_mag_bp - v.mean_mag_rp > 1.1 AND v.median_mag_g_fov < 19
AND v.num_selected_g_fov >= 20 AND v.abbe_mag_g_fov < 0.9 AND v.std_dev_over_rms_err_mag_g_fov > 1.0
GROUP BY ab, s"""
t=time.time(); r=tap_async(q, poll=3); print(time.time()-t, file=sys.stderr); r.to_pandas().to_csv(sys.argv[3], index=False)
