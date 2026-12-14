"""Gaia DR4 パイロット取得: (A) RVモデル付きLPV全件(~10.5万) (B) 100pc以内の近傍星ランダム10万件"""
import sys
import os
sys.path.insert(0, os.path.dirname(__file__))
from tap import tap_async
OUT = sys.argv[2] if len(sys.argv) > 2 else "anomaly/data"

G = """g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.pmra, g.pmdec,
 g.ruwe, g.astrometric_excess_noise, g.astrometric_gof_al, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
 g.ipd_frac_odd_win, g.blended, g.unreliable_astrometry, g.unreliable_g_photometry,
 g.phot_g_mean_mag, g.bp_rp, g.phot_bp_mean_flux_over_error, g.phot_rp_mean_flux_over_error,
 g.radial_velocity, g.radial_velocity_error, g.rv_renormalised_gof, g.rv_nb_transits, g.rv_assumed_sb2,
 g.fraction_double_lined, g.fraction_emission_lines, g.vbroad, g.grvs_mag,
 g.teff, g.logg, g.mh, g.ag, g.distance_gspphot, g.phot_variable_flag, g.phot_variable_best_class,
 g.classprob_dsc_combmod_star"""

S = """s.num_selected_g_fov, s.time_duration_g_fov, s.range_mag_g_fov, s.std_dev_mag_g_fov, s.skewness_mag_g_fov,
 s.kurtosis_mag_g_fov, s.abbe_mag_g_fov, s.stetson_mag_g_fov, s.std_dev_over_rms_err_mag_g_fov, s.outlier_median_g_fov,
 s.std_dev_mag_bp, s.std_dev_mag_rp, s.abbe_mag_bp, s.abbe_mag_rp, s.std_dev_mag_grvs, s.abbe_mag_grvs,
 s.std_dev_over_rms_err_mag_grvs, s.num_selected_grvs, s.std_dev_mag_gccd, s.kurtosis_mag_gccd,
 s.pearson_mag_g_bp, s.pearson_mag_g_rp, s.pearson_mag_bp_rp, s.spearman_g_rp, s.stetson_mag_g_rp"""

R = """r.num_selected_rv, r.std_dev_rv, r.range_rv, r.abbe_rv, r.skewness_rv, r.std_dev_over_rms_err_rv"""

L = """l.score_lpv, l.chemical_type, l.median_delta_wl_rp, l.median_rp_flux_ratio_max_min,
 l.model_phot_num_frequencies, l.model_phot_frequency, l.model_phot_frequency_error,
 l.model_g_amplitude, l.model_bp_amplitude, l.model_rp_amplitude, l.model_g_phase, l.model_bp_phase, l.model_rp_phase,
 l.model_g_qr5_residuals, l.model_bp_qr5_residuals, l.model_rp_qr5_residuals,
 l.model_rv_num_frequencies, l.model_rv_frequency, l.model_rv_amplitude, l.model_rv_phase, l.model_rv_qr5_residuals"""

from concurrent.futures import ThreadPoolExecutor
from astropy.table import vstack
import time
import pandas as pd

NCHUNK = int(os.environ.get("NCHUNK", 192))
STEP = (12 * 4**12 * 2**35) // NCHUNK  # source_id = healpix12 * 2^35 + ...


def chunk(q, lo, hi, col, name, depth=0):
    """[lo, hi) の source_id 範囲を取得。60秒制限に当たったら半分に割って再帰。途中結果はキャッシュ"""
    cache = f"{OUT}/cache_{name}/{lo}_{hi}.parquet"
    if os.path.exists(cache):
        return pd.read_parquet(cache)
    qq = q.replace("WHERE_CHUNK", f"{col} >= {lo} and {col} < {hi}")
    for a in range(3):
        try:
            df = tap_async(qq, poll=3).to_pandas()
            break
        except Exception as e:
            msg = str(e)
            if "60 s" in msg or "canceling statement" in msg:
                if depth >= 6:
                    raise
                mid = (lo + hi) // 2
                return pd.concat([chunk(q, lo, mid, col, name, depth + 1), chunk(q, mid, hi, col, name, depth + 1)])
            print("retry", lo, a, msg[-150:].replace("\n", " "), flush=True)
            time.sleep(10)
    else:
        raise RuntimeError(f"chunk {lo} failed")
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].apply(lambda v: v.decode() if isinstance(v, bytes) else v).astype(str)
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    df.to_parquet(cache)
    return df


def run(q, name, col):
    idx = [int(os.environ["ONLY"])] if "ONLY" in os.environ else range(NCHUNK)
    with ThreadPoolExecutor(6) as ex:
        parts = list(ex.map(lambda i: chunk(q, i * STEP, (i + 1) * STEP, col, name), idx))
    df = pd.concat([p for p in parts if len(p)], ignore_index=True)
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str)
    df.to_parquet(f"{OUT}/{name}.parquet")
    print(name, len(df), flush=True)


which = sys.argv[1]
if which == "lpv":
    run(f"""select {L}, {G}, {S}, {R}
      from gaiadr4.vari_long_period_variable as l
      join gaiadr4.gaia_source as g on g.source_id = l.source_id
      left join gaiadr4.vari_summary as s on s.source_id = l.source_id
      left join gaiadr4.vari_rad_vel_statistics as r on r.source_id = l.source_id
      where l.model_rv_num_frequencies > 0 and WHERE_CHUNK""", "lpv_rv", "l.source_id")
elif which == "near":
    # 100pc以内(視差>10mas, S/N>10)。DR4はこの条件だけだと G~21 の偽視差天体が大半になるため、
    # G<19・BP/RPあり・RUWEあり・unreliable_astrometry でない星に絞る（全体で約27万件と推定）。
    # random_index で約 37% を間引いて約10万件。
    run(f"""select {G}, {R}
      from gaiadr4.gaia_source as g
      left join gaiadr4.vari_rad_vel_statistics as r on r.source_id = g.source_id
      where g.parallax > 10 and g.parallax_over_error > 10 and g.phot_g_mean_mag < 19
        and g.bp_rp is not null and g.ruwe is not null and g.unreliable_astrometry = 'false'
        and mod(g.random_index, 1000) < 372 and WHERE_CHUNK""", "near100pc", "g.source_id")
