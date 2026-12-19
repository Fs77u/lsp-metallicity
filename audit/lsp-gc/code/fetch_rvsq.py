"""RVS quality for GC member ids: DR4 rvs_spec_sig_to_noise, rv_expected_sig_to_noise, grvs_mag; ap_rvs calibrated values + uncertainties.
Usage: python fetch_rvsq.py OUTDIR"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
import common as c
out = Path(sys.argv[1]); ids = np.unique(pd.read_csv(c.REPO / "results/stage2_massloss/gc_lpv_members.csv").source_id.astype(np.int64))
Q = {"gc_rvsq": "SELECT source_id, rvs_spec_sig_to_noise, rv_expected_sig_to_noise, grvs_mag FROM gaiadr4.gaia_source WHERE source_id IN ({})",
     "gc_aprvs_calib": "SELECT source_id, mh_gspspec_calib, mh_gspspec_lower_calib, mh_gspspec_upper_calib, teff_gspspec_calib, logg_gspspec_calib, mh_gspspec_lower, mh_gspspec_upper FROM gaiadr4.ap_rvs WHERE source_id IN ({})"}
for name, q in Q.items():
    parts = []
    for i in range(0, len(ids), 400):
        for k in range(4):
            try:
                r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=240, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q.format(",".join(map(str, ids[i:i + 400])))))
                r.raise_for_status(); parts.append(pd.read_csv(io.StringIO(r.text))); break
            except Exception as e:  # noqa: BLE001
                print("retry", str(e)[:120], flush=True); time.sleep(3 * (k + 1))
    D = pd.concat(parts); D.to_parquet(out / f"{name}.parquet"); print(name, len(D))
