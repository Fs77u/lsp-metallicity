"""NEOWISE single-exposure (IRSA TAP) and ZTF (IRSA light-curve API) for one position."""
import requests, io, pandas as pd, numpy as np
def neowise(ra, dec, r_arcsec=3.0):
    q = (f"SELECT mjd, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, cc_flags, w1sat "
         f"FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{dec},{r_arcsec/3600}))=1")
    r = requests.get("https://irsa.ipac.caltech.edu/TAP/sync", params=dict(QUERY=q, FORMAT="csv"), timeout=300)
    r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
def ztf(ra, dec, r_arcsec=1.5):
    r = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                     params=dict(POS=f"CIRCLE {ra} {dec} {r_arcsec/3600}", FORMAT="csv"), timeout=300)
    r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
if __name__ == "__main__":
    import sys, time
    ra, dec = float(sys.argv[1]), float(sys.argv[2])
    t = time.time(); n = neowise(ra, dec); print("neowise", len(n), round(time.time()-t, 1)); print(n.head(3))
    t = time.time(); z = ztf(ra, dec); print("ztf", len(z), round(time.time()-t, 1)); print(z.head(3)[["mjd","mag","magerr","filtercode"]] if len(z) else z)
