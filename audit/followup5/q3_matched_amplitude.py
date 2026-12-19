"""Exploratory (not pre-registered), written after Q1: restrict BOTH LSP and non-LSP stars to the same small dominant
amplitude, so that neither group is variable enough to carry an amplitude-driven bias, in all three surveys.
Q1 restricted only the LSP stars by amplitude; because LSP amplitude itself correlates with metallicity in the field,
that design cannot separate a bias from a physical amplitude-metallicity link.
Usage: python q3_matched_amplitude.py <same arguments as q1_q2.py>"""
import json, sys, runpy, io, contextlib
from pathlib import Path
import numpy as np
buf = io.StringIO()
argv = sys.argv[:]
with contextlib.redirect_stdout(buf):
    ns = runpy.run_path(str(Path(__file__).with_name("q1_q2.py")), run_name="__main__")
A, G, N, beta, ivw = ns["A"], ns["G"], ns["N"], ns["beta"], ns["ivw"]
out = {}
for thr in [0.02, 0.03, 0.05]:
    rs = {}
    for name, D in [("APOGEE_DR17", A), ("GALAH_DR4", G), ("SDSSV_DR19_new", N)]:
        D = D.dropna(subset=["MKs", "y", "FE", "a_dom"])
        rs[name] = beta(D[D.a_dom < thr])
    rs["combined"] = ivw([rs[k] for k in ["APOGEE_DR17", "GALAH_DR4", "SDSSV_DR19_new"]])
    out[f"all stars with dominant amplitude < {thr} mag"] = rs
# amplitude-metallicity link among LSP stars (why Q1 is confounded)
for name, D in [("APOGEE_DR17", A), ("GALAH_DR4", G), ("SDSSV_DR19_new", N)]:
    D = D.dropna(subset=["MKs", "y", "FE", "a_dom"]); l = D[D.y == 1]
    X = np.column_stack([np.ones(len(l)), np.log10(l.a_dom), l.MKs]); b = np.linalg.lstsq(X, l.FE, rcond=None)[0]
    out[f"{name}: d[Fe/H]/dlogA among LSP stars (at fixed M_Ks)"] = float(b[1])
    out[f"{name}: median [Fe/H] quiet / loud LSP terciles"] = [float(l.FE[l.a_dom <= l.a_dom.quantile(1/3)].median()),
                                                             float(l.FE[l.a_dom >= l.a_dom.quantile(2/3)].median())]
json.dump(out, open(argv[7].replace(".json", "_q3.json"), "w"), indent=1); print(json.dumps(out, indent=1))
