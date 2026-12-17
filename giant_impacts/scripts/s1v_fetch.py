"""S1 (vari_summary only, tight pre-cut keeping ~97% of final-passing injections), full sky, resumable, parallel workers."""
import sys, os, time
sys.path.insert(0, "scripts")
import pandas as pd
from tap import tap_async
S = 6917528927067127808; NS = 128; step = S // NS + 1
os.makedirs("data/s1v", exist_ok=True)
def q(lo, hi): return f"""SELECT v.source_id, v.abbe_mag_g_fov, v.std_dev_over_rms_err_mag_g_fov, v.skewness_mag_g_fov, v.kurtosis_mag_g_fov,
v.range_mag_g_fov, v.trimmed_range_mag_g_fov, v.num_selected_g_fov, v.abbe_mag_bp, v.abbe_mag_rp, v.pearson_mag_g_rp, v.spearman_g_bp,
v.median_mag_g_fov, v.mean_mag_bp, v.mean_mag_rp
FROM gaiadr4.vari_summary AS v WHERE v.source_id BETWEEN {lo} AND {hi}
AND v.mean_mag_bp - v.mean_mag_rp > 1.1 AND v.median_mag_g_fov < 19 AND v.num_selected_g_fov >= 20
AND v.abbe_mag_g_fov < 0.8 AND v.std_dev_over_rms_err_mag_g_fov > 1.25 AND v.skewness_mag_g_fov < -0.6"""
def get(lo, hi, depth=0):
    for a in range(2):
        try:
            r = tap_async(q(lo, hi), poll=3).to_pandas()
            if len(r) < 49990: return r
            break
        except Exception as e:
            msg = str(e)
            if "duration" in msg or "ABORTED" in msg: break
            time.sleep(15)
    if depth > 11: raise RuntimeError(f"cannot split {lo}")
    mid = (lo + hi)//2
    return pd.concat([get(lo, mid, depth+1), get(mid+1, hi, depth+1)])
W, NW = int(sys.argv[1]), int(sys.argv[2])
for k in range(W, NS, NW):
    f = f"data/s1v/s1v_{k:04d}.parquet"
    if os.path.exists(f): continue
    try:
        r = get(k*step, (k+1)*step - 1); r.to_parquet(f); print(k, len(r), time.strftime("%H:%M:%S"), flush=True)
    except Exception as e:
        print("FAIL", k, str(e)[-200:], flush=True)
