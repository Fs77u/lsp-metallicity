"""S1+S2: base cut on vari_summary joined to the K/M dwarf population, full sky, adaptive slices (resumable)."""
import sys, os, time
sys.path.insert(0, "scripts")
import pandas as pd
from tap import tap_async
S = 6917528927067127808; NS = 256; step = S // NS + 1
os.makedirs("data/s12", exist_ok=True)
def q(lo, hi): return f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.ruwe, g.ipd_frac_multi_peak,
g.phot_bp_mean_flux_over_error, g.phot_bp_n_obs, g.phot_rp_mean_flux_over_error, g.phot_rp_n_obs, g.phot_variable_score,
v.abbe_mag_g_fov, v.std_dev_over_rms_err_mag_g_fov, v.skewness_mag_g_fov, v.kurtosis_mag_g_fov, v.range_mag_g_fov,
v.trimmed_range_mag_g_fov, v.num_selected_g_fov, v.abbe_mag_bp, v.abbe_mag_rp, v.pearson_mag_g_rp, v.spearman_g_bp
FROM gaiadr4.vari_summary AS v JOIN gaiadr4.gaia_source AS g ON g.source_id=v.source_id
WHERE v.source_id BETWEEN {lo} AND {hi} AND g.source_id BETWEEN {lo} AND {hi} AND v.mean_mag_bp - v.mean_mag_rp > 1.1 AND v.median_mag_g_fov < 19
AND v.num_selected_g_fov >= 20 AND v.abbe_mag_g_fov < 1.0 AND v.std_dev_over_rms_err_mag_g_fov > 1.1 AND v.skewness_mag_g_fov < -0.2
AND g.phot_g_mean_mag < 19 AND g.bp_rp > 1.2 AND g.parallax_over_error > 5
AND g.parallax > 100*power(10, (2.5*g.bp_rp + 1.5 - g.phot_g_mean_mag)/5)"""
def get(lo, hi, depth=0):
    for a in range(2):
        try:
            r = tap_async(q(lo, hi), poll=3).to_pandas()
            if len(r) < 49990: return r
            break
        except Exception as e:
            msg = str(e)
            if "duration" not in msg and "ABORTED" not in msg: time.sleep(15)
            else: break
    if depth > 6: raise RuntimeError(f"cannot split {lo}")
    mid = (lo + hi)//2
    return pd.concat([get(lo, mid, depth+1), get(mid+1, hi, depth+1)])
for k in range(NS):
    f = f"data/s12/s12_{k:04d}.parquet"
    if os.path.exists(f): continue
    try:
        r = get(k*step, (k+1)*step - 1); r.to_parquet(f)
        print(k, len(r), time.strftime("%H:%M:%S"), flush=True)
    except Exception as e:
        print("FAIL", k, str(e)[-200:], flush=True)
