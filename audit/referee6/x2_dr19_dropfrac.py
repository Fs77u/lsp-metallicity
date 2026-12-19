"""Exploratory (post hoc, not pre-registered): why 39.5% of DR17 main-sample stars drop from the DR19 sample
but only 5.8% of DR19-new stars are removed by the flags.
Usage: python x2_dr19_dropfrac.py ASPCAP_SLIM DR17_FRESH DR19_NEW_NOFLAG S6_JSON OUT.json"""
import json, sys
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.sample import base_cuts  # noqa: E402
a = pd.read_parquet(sys.argv[1]); f = pd.read_parquet(sys.argv[2]); f = base_cuts(f[f.score_lpv >= 3]); new = pd.read_parquet(sys.argv[3]); s6 = json.load(open(sys.argv[4]))
out = {}
R = s6["reasons"]; n17 = sum(v["n"] for v in R.values()); drop = n17 - R["kept*"]["n"]
out["DR17 main: n, dropped, frac"] = [n17, drop, drop / n17]
out["DR17 drop reasons"] = {k: v["n"] for k, v in R.items() if k != "kept*"}
same_cuts = R["kept*"]["n"] + R["flag_bad"]["n"] + R["fe_h_flags"]["n"]
out["DR17 stars passing every non-flag DR19 cut: n, removed by flags, frac"] = [same_cuts, R["flag_bad"]["n"] + R["fe_h_flags"]["n"],
                                                                              (R["flag_bad"]["n"] + R["fe_h_flags"]["n"]) / same_cuts]
# general cool-giant population in DR19 with the non-flag cuts
q = (a.gaia_dr3_source_id > 0) & np.isfinite(a.fe_h) & (a.snr >= 70) & (a.logg < 2) & a.teff.between(3200, 4500)
g = a[q & ~((a.c_h - a.o_h) > 0.2).fillna(False)].sort_values("snr", ascending=False).drop_duplicates("gaia_dr3_source_id").copy()
g["bad"] = g.flag_bad.astype(bool) | (g.fe_h_flags != 0)
g["in_dr17_main"] = g.gaia_dr3_source_id.isin(f.edr3_id)
g["in_new"] = g.gaia_dr3_source_id.isin(new.gaia_dr3_source_id if "gaia_dr3_source_id" in new else new.source_id)
out["all DR19 cool giants: flag rate by best-spectrum release"] = g.groupby("release").bad.agg(["size", "mean"]).to_dict("index")
out["flag rate: DR17-main stars vs rest"] = g.groupby("in_dr17_main").bad.agg(["size", "mean"]).to_dict("index")
g["tbin"] = pd.cut(g.teff, [3200, 3500, 3700, 3900, 4100, 4500]); g["sbin"] = pd.cut(g.snr, [70, 100, 200, 400, 1e5])
out["flag rate by Teff bin (all)"] = {str(k): v for k, v in g.groupby("tbin", observed=True).bad.mean().items()}
out["flag rate by S/N bin (all)"] = {str(k): v for k, v in g.groupby("sbin", observed=True).bad.mean().items()}
out["flag rate by Teff bin, DR17-main vs rest"] = {str(k): v for k, v in g.groupby(["tbin", "in_dr17_main"], observed=True).bad.mean().items()}
# LPV status: DR17 main stars are all DR4 LPVs (score>=3) with M_Ks<-4.5; new sample likewise
m = g[g.in_dr17_main | g.in_new]
out["among the two LPV samples: flag rate by group"] = m.groupby("in_dr17_main").bad.agg(["size", "mean"]).to_dict("index")
out["among the two LPV samples: median teff, snr, fe_h by group"] = m.groupby("in_dr17_main")[["teff", "snr", "fe_h", "n_good_visits"]].median().to_dict("index")
# logistic: flag ~ dr17main + teff + log snr + fe_h + release
import statsmodels.api as sm
m = m.assign(sdss5=(m.release == "sdss5").astype(float), lsnr=np.log10(m.snr), t100=(m.teff - 3800) / 100, dr17=m.in_dr17_main.astype(float))
for cols in (["dr17"], ["dr17", "t100", "lsnr", "fe_h"], ["dr17", "t100", "lsnr", "fe_h", "sdss5"]):
    X = sm.add_constant(m[cols].astype(float)); r = sm.Logit(m.bad.astype(float), X).fit(disp=0)
    out["logit flag ~ " + "+".join(cols)] = {c: [float(r.params[c]), float(r.bse[c])] for c in cols}
json.dump(out, open(sys.argv[5], "w"), indent=1, default=str); print(json.dumps(out, indent=1, default=str))
