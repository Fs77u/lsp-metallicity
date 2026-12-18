"""Apply V1-V3 vetting to every S4-passing light curve."""
import sys, os, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "scripts")
from vet import vet_lc
exec(open("scripts/analyze_lc.py").read().split("def one")[0])
def one(sid):
    d = pd.read_csv(f"data/lc/{sid}.csv").sort_values("g_obs_time")
    gm = -2.5*np.log10(np.nanmedian(d.g_flux)) + 25.6874
    bands = {b: (d[f"{b}_obs_time"].values, d[f"{b}_flux"].values, d[f"{b}_flux_error"].values) for b in ("bp", "rp")}
    try: r = vet_lc(d.g_obs_time.values, d.g_flux.values, d.g_flux_error.values, d.g_flux_over_error.values, sig_fov(gm), bands)
    except Exception as e: r = dict(v_ok=False, v_err=str(e)[:100])
    return dict(source_id=sid) | r
if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    lr = pd.read_parquet("data/lc_results.parquet"); c = lr[(lr.s4 == True)]
    old = pd.read_parquet("data/vet.parquet") if os.path.exists("data/vet.parquet") else pd.DataFrame(columns=["source_id"])
    todo = [s for s in c.source_id if s not in set(old.source_id)]
    with ProcessPoolExecutor(4) as ex: rows = list(ex.map(one, todo, chunksize=4))
    v = pd.concat([old, pd.DataFrame(rows)]); v.to_parquet("data/vet.parquet")
    m = c.merge(v, on="source_id")
    m["v_s4"] = m.v_ok & (m.v_dbic > 10) & (m.v_peaksig >= 3) & m.v_thalf.between(15, 3000)
    m["v_pass"] = m.v_s4 & ~m.v_rise_fail.astype(bool)
    def col(r):
        if not np.isfinite(r.v_abp) or not np.isfinite(r.v_arp): return "inconclusive"
        if r.v_abp + 2*r.v_ebp < 1 and r.v_arp - 2*r.v_erp > 1: return "redder"
        if r.v_abp - 2*r.v_ebp > 1: return "bluer"
        return "inconclusive"
    m["v_s5"] = m.apply(col, axis=1); m.to_parquet("data/vetted.parquet")
    print("S4", len(m), "cleanS4", int(m.v_s4.sum()), "rise-ok", int(m.v_pass.sum()))
    print(m[m.v_pass].v_s5.value_counts().to_string())
