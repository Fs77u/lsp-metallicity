import sys, time
sys.path.insert(0, "scripts")
from tap import tap_async
lo, hi = int(sys.argv[1]), int(sys.argv[2])
q = f"""SELECT count(*) AS n, sum(CASE WHEN 1=1 THEN 1 ELSE 0 END) AS x FROM gaiadr4.vari_summary AS v
WHERE v.source_id BETWEEN {lo} AND {hi} AND v.abbe_mag_g_fov < {sys.argv[3]}"""
q = f"""SELECT count(*) AS n FROM gaiadr4.vari_summary AS v
WHERE v.source_id BETWEEN {lo} AND {hi} AND v.abbe_mag_g_fov < {sys.argv[3]}"""
t=time.time(); print(tap_async(q, poll=3), time.time()-t)
