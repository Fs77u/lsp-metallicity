"""Stage 3, step 6 (post hoc, not pre-registered): is the AGB-band beta stable
across distance, extinction, latitude and crowding? -> results/stage3_agb/robustness.csv"""
from pathlib import Path
import importlib.util
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("m", ROOT / "scripts/stage3_agb/05_agb_beta.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)


def main():
    s = pd.read_parquet(ROOT / "data/stage3_stars.parquet")
    rows = []
    for mh in ["mh_xgboost", "mh_gspspec_strict"]:
        d = m.table(s, mh)
        cuts = {"all": np.ones(len(d), bool),
                "d<3kpc": d.dist_pc < 3000, "d3-6kpc": (d.dist_pc >= 3000) & (d.dist_pc < 6000),
                "d>6kpc": d.dist_pc >= 6000,
                "A0<1": d.A0_map < 1, "A0>=1": d.A0_map >= 1,
                "|b|>5": d.b.abs() > 5, "|b|<=5": d.b.abs() <= 5,
                "G<12": d.G < 12, "ruwe<1.4": d.ruwe < 1.4,
                "mh>-1": d.mh > -1, "W1-W3 dustfree(<0.3 resid proxy)": (d.w1mpro - d.w3mpro) < 0.5}
        for bname, bm in m.bands(d).items():
            if bname.startswith("old"):
                continue
            for cname, cm in cuts.items():
                dd = d[bm & cm]
                if len(dd) < 80 or dd.lsp_dom.sum() < 10:
                    continue
                b, se = m.fit(dd, "lsp_dom")
                rows.append(dict(mh=mh, band=bname, cut=cname, n=len(dd), frac=dd.lsp_dom.mean(),
                                 beta=b, se=se))
    r = pd.DataFrame(rows); r.to_csv(ROOT / "results/stage3_agb/robustness.csv", index=False)
    pd.set_option("display.width", 200); print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
