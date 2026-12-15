"""R3: phase of light minimum relative to RV maximum, from the DR4 Fourier models.
Convention (checked on 431 stars' epoch RVs, median r=0.83; the other three
conventions give r~0): x(t) = mean + sum A cos(2 pi f (t - t_ref) + phi).
For G magnitudes the same convention is assumed (same pipeline) and checked by
08_check_phot_convention.py.
Light minimum = G magnitude maximum -> theta = -phi_g ; RV maximum -> theta = -phi_rv.
Delta = (phi_rv - phi_g) / 2pi mod 1  = cycles from RV maximum to light minimum.
Binary + cloud in front: Delta in (0, 0.5)  (giant on the far side).
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
W = Path("/home/user/work/rv")
OUT = ROOT / "results" / "stage3_rv"


def circ(d):
    z = np.exp(2j * np.pi * d)
    m = z.mean()
    return (np.angle(m) / (2 * np.pi)) % 1, np.abs(m)


def main():
    s = pd.read_parquet(W / "sample.parquet")
    rows = []
    sets = {
        "LSP_all": s[s.has_lsp & s.k_lsp.notna() & ~s.ell],
        "LSP_K>2": s[s.has_lsp & s.k_lsp.notna() & ~s.ell & (s.k_lsp > 2)],
        "LSP_dominant": s[s.has_lsp & s.k_lsp.notna() & ~s.ell & s.lsp_is_dom],
    }
    for name, d in sets.items():
        D = ((d.phrv_lsp - d.ph_g_lsp) / (2 * np.pi)) % 1
        mu, R = circ(D)
        rows.append(dict(sample=name, n=len(d), mean_delta=mu, R=R, frac_0_05=((D > 0) & (D < 0.5)).mean(),
                         q25=D.quantile(.25), q50=D.median(), q75=D.quantile(.75)))
        d = d.assign(delta=D)
        if name == "LSP_all":
            d[["source_id", "p_lsp", "a_lsp", "k_lsp", "delta", "phot_g_mean_mag", "bp_rp", "mh"]].to_csv(
                OUT / "r3_lsp_delta.csv.gz", index=False)
    # Mira calibration: dominant pulsation
    m = s[~s.has_lsp & s.k_dom.notna() & (s.a_dom > 0.4)]
    D = ((m.phrv_dom - m.ph_g_dom) / (2 * np.pi)) % 1
    mu, R = circ(D)
    rows.append(dict(sample="Mira_pulsation(cal)", n=len(m), mean_delta=mu, R=R, frac_0_05=((D > 0) & (D < 0.5)).mean(),
                     q25=D.quantile(.25), q50=D.median(), q75=D.quantile(.75)))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "r3_phase.csv", index=False)
    print(r.round(3).to_string())
    h, e = np.histogram(((sets["LSP_all"].phrv_lsp - sets["LSP_all"].ph_g_lsp) / (2 * np.pi)) % 1, bins=10, range=(0, 1))
    print("hist LSP delta (0.1 bins):", h)
    h, e = np.histogram(D, bins=10, range=(0, 1))
    print("hist Mira delta:", h)


if __name__ == "__main__":
    main()
