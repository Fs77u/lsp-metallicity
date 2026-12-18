import sys, os, numpy as np, pandas as pd
sys.path.insert(0, 'scripts'); sys.argv=['x']
from irlc import neowise
exec(open('scripts/s6s7.py').read().split("if __name__")[0])
c = pd.read_parquet('data/s6s7.parquet'); c = c[c.s6_pass & (c.s5 == 'redder')]
c = c[c.ir_status != 'tested'] if len(sys.argv) < 2 else c
os.makedirs('data/ir6', exist_ok=True)
rows = []
for _, r in c.iterrows():
    f = f'data/ir6/{r.source_id}.csv'
    if not os.path.exists(f):
        try: neowise(r.ra, r.dec, 6.0).to_csv(f, index=False)
        except Exception as e: print('err', r.source_id); continue
    os.system(f'cp {f} data/ir/{r.source_id}.csv')
    o = s7(r); o['source_id'] = r.source_id; rows.append(o); print(o, flush=True)
pd.DataFrame(rows).to_parquet('data/ir6_results.parquet')
