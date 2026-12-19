"""Fallback for ep1_fetch.py when the datalink server is down: read the same DR4 epoch photometry
from the bulk parquet files (cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/), using
HTTP range reads of only the row groups/columns that contain the requested source_ids.
Writes the same batch files (b%05d.parquet, BATCH ids each) that ep1_fetch.py writes; existing batches are skipped.
Usage: python ep1b_bulk.py SAMPLE.parquet OUTDIR SIZES_FILE [BATCH] [NWORKERS]"""
import sys, collections, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow as pa, fsspec
s = pd.read_parquet(sys.argv[1]); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
B = int(sys.argv[4]) if len(sys.argv) > 4 else 5; NW = int(sys.argv[5]) if len(sys.argv) > 5 else 16
ids = s.gaiadr3_source_id.astype("int64").tolist(); batches = [ids[i:i + B] for i in range(0, len(ids), B)]
todo = [k for k in range(len(batches)) if not (out / f"b{k:05d}.parquet").exists()]
need = sorted({i for k in todo for i in batches[k]})
print("batches to do", len(todo), "stars", len(need), flush=True)
regs = collections.defaultdict(list)
for l in open(sys.argv[3]):
    if l.strip():
        f, sz = l.split("\t"); regs[f.split("region=")[1].split("/")[0]].append(f[2:])
def region(sid):
    hp = int(sid) >> 35; d = np.base_repr(hp % 4**12, 4).zfill(12); b = "%X" % (hp // 4**12)
    for k in range(13):
        if b + d[:k] in regs: return b + d[:k]
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "bp_obs_time", "bp_flux", "bp_flux_error",
        "rp_obs_time", "rp_flux", "rp_flux_error", "transit_proc_flags"]
fs = fsspec.filesystem("http")
def footer(f):
    for t in range(5):
        try:
            m = pq.ParquetFile(fs.open(BASE + f, block_size=2**18)).metadata
            j = m.schema.to_arrow_schema().get_field_index("source_id")
            return f, [(g, m.row_group(g).column(j).statistics.min, m.row_group(g).column(j).statistics.max) for g in range(m.num_row_groups)]
        except Exception as e:  # noqa: BLE001
            time.sleep(5 * (t + 1)); err = e
    return f, "FAIL " + repr(err)[:100]
byreg = collections.defaultdict(list)
for i in need: byreg[region(i)].append(i)
files = [f for r in byreg if r for f in regs[r]]
t0 = time.time(); stats = {}
with ThreadPoolExecutor(32) as ex:
    for f, st in ex.map(footer, files): stats[f] = st
print("footers", len(files), f"{time.time()-t0:.0f}s", flush=True)
jobs = collections.defaultdict(set)  # (file, rowgroup) -> ids
for r, lst in byreg.items():
    for i in lst:
        for f in regs.get(r, []):
            if isinstance(stats[f], str): continue
            for g, lo, hi in stats[f]:
                if lo <= i <= hi: jobs[(f, g)].add(i)
print("row groups to read", len(jobs), flush=True)
res = []
def read(job):
    (f, g), want = job
    for t in range(5):
        try:
            tb = pq.ParquetFile(fs.open(BASE + f, block_size=2**24)).read_row_group(g, columns=COLS)
            tb = tb.filter(pc.is_in(tb["source_id"], value_set=pa.array(sorted(want), pa.int64())))
            return tb.to_pandas()
        except Exception as e:  # noqa: BLE001
            time.sleep(10 * (t + 1)); err = e
    print("FAIL", f, g, repr(err)[:100], flush=True); return None
with ThreadPoolExecutor(NW) as ex:
    for n, d in enumerate(ex.map(read, jobs.items())):
        if d is not None: res.append(d)
        if n % 10 == 0: print("rg", n, len(jobs), f"{time.time()-t0:.0f}s", flush=True)
d = pd.concat(res) if res else pd.DataFrame(columns=COLS)
for c in ["g_flux", "g_flux_error", "bp_flux", "bp_flux_error", "rp_flux", "rp_flux_error"]: d[c] = d[c].astype("float64")
d["transit_proc_flags"] = d["transit_proc_flags"].astype("int64")
got = set(d.source_id.unique())
for k in todo:
    d[d.source_id.isin(batches[k])][COLS].to_parquet(out / f"b{k:05d}.parquet")
print("done; stars found", len(got), "of", len(need), f"{time.time()-t0:.0f}s", flush=True)
