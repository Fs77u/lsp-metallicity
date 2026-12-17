"""Fetch Gaia DR4 short-period spectroscopic orbits with stellar parameters.

Driving table gaiadr4.nss_two_body_orbit, solution types SB1 / AstroSpectroSB1 /
EclipsingSpectroSB1, 0.5 < P < 60 d.  Joined per source_id chunk (anonymous TAP jobs
are cut at 60 s) with ap_rvs (GSP-Spec), ap_xp (GSP-Phot), gaia_source and the
Andrae+2023 XGBoost XP metallicities (external.xgboost_table1).  Exclusion flags for
stars that also have multiple-orbit, trend (non-linear spectro) or resolved-pair
solutions come from LEFT JOINs in the same query.

Writes circularization/data/orbits.parquet (not committed; ~few 10 MB).
"""
import io, sys, time
from pathlib import Path
import pandas as pd
import requests

URL = "https://gea.esac.esa.int/tap-server/tap/sync"
OUT = Path(__file__).resolve().parents[1] / "data"
NCH = 48
SMAX = 6_917_528_997_577_384_320

MAIN = """
SELECT o.source_id, o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error,
 o.semi_amplitude_primary, o.semi_amplitude_primary_error, o.rv_n_good_obs_primary, o.rv_n_obs_primary,
 o.significance, o.flags, o.bit_index, o.mass_function, o.gof, o.f_statistics, o.bootstrap_probability,
 o.conf_spectro_period, o.center_of_mass_velocity,
 g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error, g.ruwe, g.radial_velocity_error, g.rv_nb_transits,
 g.vbroad, g.l, g.b, g.pmra, g.pmdec, g.rv_renormalised_gof, g.rvs_spec_sig_to_noise,
 a.teff_gspspec, a.logg_gspspec, a.mh_gspspec, a.mh_gspspec_calib, a.alphafe_gspspec, a.alphafe_gspspec_calib,
 a.flags_gspspec, a.mass_flame_spec, a.age_flame_spec,
 x.teff_gspphot, x.logg_gspphot, x.mh_gspphot,
 k.mh_xgboost, k.teff_xgboost, k.logg_xgboost,
 mo.source_id AS id_multi, tr.source_id AS id_trend, rp1.source_id AS id_pair1, rp2.source_id_secondary AS id_pair2
FROM gaiadr4.nss_two_body_orbit AS o
JOIN gaiadr4.gaia_source AS g ON g.source_id = o.source_id
LEFT JOIN gaiadr4.ap_rvs AS a ON a.source_id = o.source_id
LEFT JOIN gaiadr4.ap_xp AS x ON x.source_id = o.source_id
LEFT JOIN external.xgboost_table1 AS k ON k.source_id = o.source_id
LEFT JOIN gaiadr4.nss_multiple_orbits AS mo ON mo.source_id = o.source_id
LEFT JOIN gaiadr4.nss_non_linear_spectro AS tr ON tr.source_id = o.source_id
LEFT JOIN gaiadr4.nss_resolved_pair AS rp1 ON rp1.source_id = o.source_id
LEFT JOIN gaiadr4.nss_resolved_pair AS rp2 ON rp2.source_id_secondary = o.source_id
WHERE o.source_id >= {lo} AND o.source_id < {hi}
 AND o.solution_type IN ('SB1','AstroSpectroSB1','EclipsingSpectroSB1')
 AND o.period > 0.5 AND o.period < 60
"""


def tap(q, tries=6):
    for k in range(tries):
        try:
            r = requests.post(URL, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=90)
            if r.ok and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
            msg = r.text[:300]
        except Exception as e:  # noqa: BLE001
            msg = str(e)
        print("  retry", k, msg.replace("\n", " ")[:200], flush=True)
        time.sleep(5 * (k + 1))
    raise RuntimeError("TAP failed")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    edges = [int(SMAX * i / NCH) for i in range(NCH + 1)]
    edges[-1] = SMAX + 1
    parts = []
    for i in range(NCH):
        lo, hi = edges[i], edges[i + 1]
        f = OUT / f"chunk_{i:03d}.parquet"
        if f.exists():
            d = pd.read_parquet(f)
        else:
            d = tap(MAIN.format(lo=lo, hi=hi))
            for k in ("multi", "trend", "pair1", "pair2"):
                d["in_" + k] = d.groupby("source_id")["id_" + k].transform(lambda s: s.notna().any())
            d = d.drop(columns=[c for c in d if c.startswith("id_")]).drop_duplicates("source_id")
            for c in d.columns:  # 64-bit flag words do not fit int64
                if d[c].dtype == object or c in ("flags", "bit_index"):
                    d[c] = d[c].astype(str)
            d.to_parquet(f)
        parts.append(d)
        print(f"chunk {i+1}/{NCH}: {len(d)} rows", flush=True)
    df = pd.concat(parts).drop_duplicates("source_id")
    df.to_parquet(OUT / "orbits.parquet")
    print("total", len(df))


if __name__ == "__main__":
    main()
