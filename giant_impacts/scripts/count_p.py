import sys, time
sys.path.insert(0, "scripts")
from tap import tap_async
lo, hi = int(sys.argv[1]), int(sys.argv[2])
q2 = f"""SELECT count(*) AS n FROM gaiadr4.gaia_source AS g WHERE g.source_id BETWEEN {lo} AND {hi}
AND g.phot_g_mean_mag < 19 AND g.bp_rp > 1.2 AND g.parallax_over_error > 5
AND g.parallax > 100*power(10, (2.5*g.bp_rp + 1.5 - g.phot_g_mean_mag)/5)"""
t=time.time(); print(tap_async(q2, poll=3), time.time()-t)
