"""Score slices 74-75 from vari_summary features first, join only high scorers to gaia_source, merge into the ranking."""
import pandas as pd, numpy as np, joblib, sys
sys.argv = ["x"]; src = open("scripts/score_all.py").read()
exec(src[src.index("ren = {"):src.index("clf = joblib")].replace("d = d.rename(columns=ren)", ""))
exec(src[src.index("def feat"):src.index("clf = joblib")])
exec(open("scripts/s2_join.py").read().split("def job")[0].split("os.makedirs")[0])
exec("def call" + open("scripts/s2_join.py").read().split("def call")[1].split("def job")[0])
clf = joblib.load("data/score_model2.joblib")
v = pd.concat([pd.read_parquet(f"data/s1v/s1v_{k:04d}.parquet") for k in (74, 75)]).rename(columns={"SOURCE_ID": "source_id"})
v.columns = [c.lower() for c in v.columns]; v = v.rename(columns=ren)
v["score"] = clf.predict_proba(feat(v))[:, 1]
hi = v[v.score > 0.95]; print(len(v), "rows;", len(hi), "with score > 0.95", flush=True)
gs = []
for i in range(0, len(hi), 20000):
    for a in range(4):
        try: gs.append(call(hi.source_id.values[i:i+20000])); break
        except Exception as e: print("retry", str(e)[:80], flush=True)
g = pd.concat(gs); g.columns = [c.lower() for c in g.columns]
d = hi.merge(g, on="source_id"); d = d[d.parallax > 100*10**((2.5*d.bp_rp + 1.5 - d.phot_g_mean_mag)/5)]
print(len(d), "in population", flush=True); d.to_parquet("data/scored_gc.parquet")
old = pd.read_parquet("data/scored_prov.parquet")
allc = pd.concat([old[["source_id", "score"]], d[["source_id", "score"]]]).sort_values("score", ascending=False).reset_index(drop=True)
thr = allc.score.iloc[4999]; top = allc.iloc[:5000]
print("new top-5000 threshold", round(thr, 4), "; GC stars in top 5000:", int(top.source_id.isin(d.source_id).sum()))
top.to_csv("data/top5000_final.csv", index=False)
