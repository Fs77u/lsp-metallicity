"""Stage 4: test of pre-registered prediction P8 (docs/stage3_mixed_report.md).

P8 (registered in PR #12 before looking): in the wide PR #11 sample, dK 1.0-3.0
(1-3 mag fainter than the RGB tip in Ks), Miras removed (dominant amplitude
< 0.4 mag), dust-poor (W1-W3 in the lower half among stars of the same colour),
the XGBoost beta should be >= +0.2 and positive at 2 sigma -> pass;
beta <= -0.3 -> the thermostat model is discarded; otherwise grey.

"Same colour" was not fixed further in the registration; main = BP-RP bins of
0.25 mag (dust-free colour proxy of Teff); variants: J-Ks bins, a global median
cut, and no dust cut. -> results/stage4_thermostat/p8_test.csv
"""
from pathlib import Path
import importlib.util
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location("m", ROOT / "scripts/stage3_agb/05_agb_beta.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
OUT = ROOT / "results/stage4_thermostat"


def dust_poor(d, col, width):
    c = d[col]
    bins = np.floor(c / width)
    med = d.groupby(bins)["wk"].transform("median")
    return d["wk"] < med


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    s = pd.read_parquet(ROOT / "data/stage3_stars.parquet")
    rows = []
    for mh in ["mh_xgboost", "mh_gspspec_strict"]:
        d = m.table(s, mh)
        d["wk"] = d.w1mpro - d.w3mpro
        d["bprp"] = d.phot_bp_mean_mag - d.phot_rp_mean_mag
        d["jk"] = d.j_m_2mass - d.k_m_2mass
        d = d[np.isfinite(d.wk) & np.isfinite(d.bprp)]
        d = d[d.a_dom < 0.4]                                     # Miras removed
        # dust-poor flag computed on the whole (Mira-free) sample, then the dK band
        sels = {"main: BP-RP bins 0.25": dust_poor(d, "bprp", 0.25),
                "J-Ks bins 0.1": dust_poor(d, "jk", 0.1),
                "global median": d["wk"] < d["wk"].median(),
                "no dust cut": pd.Series(True, index=d.index)}
        for lo, hi, tag in [(1.0, 3.0, "P8 band dK 1-3"), (1.0, 1.5, "dK 1-1.5"), (1.5, 3.0, "dK 1.5-3")]:
            band = (d.dK >= lo) & (d.dK < hi)
            for sname, sm in sels.items():
                dd = d[band & sm]
                if len(dd) < 40:
                    continue
                b, se = m.fit(dd)
                rows.append(dict(mh=mh, band=tag, dust=sname, n=len(dd), n_lsp=int(dd.lsp_dom.sum()),
                                 frac=dd.lsp_dom.mean(), beta=b, se=se, z=b / se))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "p8_test.csv", index=False)
    pd.set_option("display.width", 200)
    print(r.round(3).to_string(index=False))
    main_row = r[(r.mh == "mh_xgboost") & (r.band == "P8 band dK 1-3") & r.dust.str.startswith("main")].iloc[0]
    b, se = main_row.beta, main_row.se
    verdict = "PASS" if (b >= 0.2 and b / se >= 2) else ("FAIL (discard)" if b <= -0.3 else "GREY")
    print(f"\nP8 verdict (registered criterion): beta={b:+.2f}+-{se:.2f} -> {verdict}")


if __name__ == "__main__":
    main()
