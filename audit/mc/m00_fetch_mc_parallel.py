import sys, importlib.util
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import astropy.units as u, pandas as pd
from astropy_healpix import HEALPix
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
spec=importlib.util.spec_from_file_location('m',ROOT/'scripts/stage2_metal/02_fetch_mc_lpv.py'); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
hp=HEALPix(nside=2**m.LEVEL,order='nested'); cache=ROOT/'data'/'mc_chunks'; cache.mkdir(parents=True,exist_ok=True)
pix=[]
for c in m.CLOUDS.values():
    pix+= [int(p) for p in hp.cone_search_lonlat(c['ra']*u.deg,c['dec']*u.deg,(c['r']+1)*u.deg)]
pix=sorted(set(pix)); print(len(pix),'pixels',flush=True)
def job(p):
    f=cache/f'{p}.parquet'
    if f.exists(): return
    for t in range(4):
        try:
            pd.concat([d.to_pandas() if hasattr(d,'to_pandas') else d for d in m.fetch(p*m.SHIFT,(p+1)*m.SHIFT)]).to_parquet(f); print('ok',p,flush=True); return
        except Exception as e: print('err',p,repr(e)[:200],flush=True)
with ThreadPoolExecutor(4) as ex: list(ex.map(job,pix))
df=pd.concat([pd.read_parquet(cache/f'{p}.parquet') for p in pix if (cache/f'{p}.parquet').exists()],ignore_index=True)
df.columns=[c.lower() for c in df.columns]; df=df.drop_duplicates('source_id'); df.to_parquet(ROOT/'data'/'mc_lpv.parquet'); print(len(df),'done')
