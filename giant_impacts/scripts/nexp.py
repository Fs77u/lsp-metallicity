import pandas as pd, numpy as np, glob, joblib, sys
sys.argv=['x']; exec(open('scripts/score_model2.py').read().split("neg = pd.concat")[0].split("print(\"s4 sims\"")[0])
clf = joblib.load('data/score_model2.joblib')
s = s.reset_index(drop=True)
sc = clf.predict_proba(feat(s))[:, 1]
s['final'] = s.s4 & base(s) & (sc > float(sys.argv[1]) if len(sys.argv)>1 else sc > 0.9475)
s['W'] = (s.tlast - s.tfirst) + 5*s.th
NP = 6.0e7; fy = 0.01; rate = 11/1e8/365.25
for name, m in [('s4', s.s4), ('final', s.final), ('final+redder', s.final & (s.s5=='redder')),
                ('final+IR3', s.final & (s.ir_snr>3)), ('gold', s.final & (s.s5=='redder') & (s.ir_snr>3)),
                ('silver-ish', s.final & (s.s5!='bluer'))]:
    print(f"{name:14s} eff={m.mean():.4f}  N_exp={NP*fy*rate*np.mean(m*s.W):.2f}")
m = s.peak_true >= 3*s.sg
print("T26-style (peak>=3sigma, any timing) eff", round(m.mean(),3), "N_exp", round(NP*fy*rate*np.mean(m*s.W),3))
m2 = (s.peak_true >= 3*s.sg) & (s.t0 > s.tfirst) & (s.t0 < s.tlast)
print("T26-style impact inside window, peak>=3sig: frac", round(m2.mean(),3))
print("mean W days", s.W.mean().round(0), " median th", s.th.median())
# Simple T26 arithmetic for all Gaia stars: 1.8e9 * 1% * 11 impacts/1e8 yr * 5.5 yr
print("all-Gaia impacts inside 5.5 yr window:", 1.8e9*0.01*11/1e8*5.5)
