"""Final detection efficiency of the executed pipeline and the 90% upper limit on the impact rate."""
import pandas as pd, numpy as np, joblib, sys
sys.argv = ['x']; exec(open('scripts/score_model2.py').read().split("neg = pd.concat")[0].split("print(\"s4 sims\"")[0])
clf = joblib.load('data/score_model2.joblib'); s = s.reset_index(drop=True)
sc = clf.predict_proba(feat(s))[:, 1]
qb = [0, 0.8, 1.0, 1.2, 1.5, 2.0, 1e9]; pin = [0.05, 0.10, 0.17, 0.46, 0.88, 0.93]  # inclusion model (thresholds.md)
pinc = np.array(pin)[np.clip(np.digitize(s.Q, qb) - 1, 0, 5)]
tight = (s.abbe < 0.8) & (s.sr > 1.25) & (s['skew'] < -0.6)
P_V2, P_S6 = 1 - 0.017, 643/735
W = (s.tlast - s.tfirst) + 5*s.th   # days during which an impact can leave a signal
NPOP = 6.0e7; T26 = 0.01*11/1e8      # T26: 1% of stars host the system, 11 impacts per 1e8 yr
FRAC_SKY = 1.0                       # all 128 sky slices searched
stages = {"detectable (peak>=3sig)": s.peak_true >= 3*s.sg, "S4": s.s4}
stages["S1+score+S4"] = s.s4 & tight & (sc > 0.9676)
f = stages["S1+score+S4"]
stages["+not bluer"] = f & (s.s5 != 'bluer')
stages["+redder (S5)"] = f & (s.s5 == 'redder')
stages["gold (+IR 3sig)"] = f & (s.s5 == 'redder') & (s.ir_snr > 3)
rows = []
for k, m in stages.items():
    w = pinc if k.startswith(("S1", "+", "gold")) else 1.0
    extra = P_V2*P_S6 if k.startswith(("S1", "+", "gold")) else 1.0
    expo = NPOP*FRAC_SKY*np.mean(m*w*extra*W)/365.25       # star-years of effective exposure
    rows.append(dict(stage=k, eff=np.mean(m*w*extra), exposure_staryr=expo, N_exp_T26=expo*T26, R90_per_star_yr=2.3/expo))
r = pd.DataFrame(rows); pd.set_option("display.width", 200); print(r.to_string(index=False))
g = r.iloc[-1]; print(f"\nR90 / T26 rate = {g.R90_per_star_yr/T26:.0f}  (T26 rate {T26:.1e} per star-yr)")
r.to_csv("data/final_eff.csv", index=False)
