"""Fetch GALAH DR4 cool giants (logg<2, teff 3000-4600) from Data Central TAP. Usage: python h01_fetch_galah.py OUT.parquet"""
import io, sys
import pandas as pd, requests
U = "https://datacentral.org.au/vo/tap/sync"
cols = ("sobject_id, gaiadr3_source_id, ra, dec, teff, e_teff, logg, fe_h, e_fe_h, flag_fe_h, flag_sp, snr_px_ccd3, chi2_sp, "
        "c_fe, flag_c_fe, o_fe, flag_o_fe, ks_m, j_m, h_m, a_ks, ebv, parallax, parallax_error, ruwe, vmic, rv_comp_1, survey_name")
parts = []
for lo in [x / 10 for x in range(-10, 20, 2)]:
    q = f"SELECT {cols} FROM galah_dr4.mainstartable WHERE logg >= {lo} AND logg < {lo + 0.2} AND teff < 4600"
    r = requests.post(U, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, MAXREC=2000000), timeout=600)
    r.raise_for_status()
    d = pd.read_csv(io.StringIO(r.text)); print(lo, len(d), flush=True); parts.append(d)
pd.concat(parts, ignore_index=True).to_parquet(sys.argv[1])
