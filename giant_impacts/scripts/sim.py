"""Injection simulation for the giant-impact search (pre-registration Sect. 5).

Simulated Gaia DR4 light curves: real epoch times (79 sky positions), white noise from the
measured per-transit scatter of population stars, T26 Table-2 impacts converted to G/BP/RP/W1
fractions with blackbody spectra. Outputs per-injection statistics used by S1 (server cuts),
S4 (template BIC test), S5 (colour test), S7 (NEOWISE test) and the inclusion model.
"""
import numpy as np, pandas as pd, glob, sys
from numpy.linalg import lstsq

rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
NINJ = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
TB = float(sys.argv[3]) if len(sys.argv) > 3 else 2650.0
OUT = sys.argv[4] if len(sys.argv) > 4 else f"data/sim_{TB:.0f}.parquet"

# ---------- inputs
cad = []
for f in sorted(glob.glob("/mnt/project-files/anomaly-data/[0-9]*.csv")):
    t = np.sort(pd.read_csv(f).g_obs_time.dropna().values)
    if len(t) >= 40: cad.append(t)
pop = pd.concat([pd.read_parquet(f) for f in glob.glob("data/incl_*.parquet")])
pop["gb"] = np.floor(pop.phot_g_mean_mag * 2) / 2
pop["sig1"] = pop.phot_g_mean_flux_error * np.sqrt(pop.phot_g_n_obs) / pop.phot_g_mean_flux
floor = pop.groupby("gb").sig1.quantile(.25)
gbin = floor.index.values; gfl = floor.values
def sig_fov(g):  # per field-of-view transit relative flux error (9 CCDs)
    return np.interp(g, gbin + .25, gfl) / 3.0
def sig_xp_fov(row, band):  # per-transit relative error in BP or RP
    return np.sqrt(row[f"phot_{band}_n_obs"]) / row[f"phot_{band}_mean_flux_over_error"]

# T26 Table 2 (L0 in 1e-3 Lsun, t_half in days) for P = 1, 10, 100 d
T2 = np.array([
 [0.38,1433,0.33,1723,1.13,257],[0.05,685,0.18,200,4.07,6],[0.17,1164,0.44,514,2.35,72],
 [0.23,1292,0.21,1500,0.86,202],[0.99,100,0.49,1384,1.03,254],[17.69,12,2.11,437,18.03,70],
 [41.92,11,13.08,12,27.90,80],[48.97,16,3.50,92,1.93,576],[0.16,351,0.62,102,2.78,19],
 [0.08,1337,0.05,1956,0.45,99],[0.29,893,0.50,468,1.51,99],[0.05,299,0.19,91,2.21,6],
 [0.09,1087,0.30,313,2.12,35],[7.71,57,160.50,13,3457.85,51],[23.62,16,3.07,570,8.15,162],
 [7.70,8,5.21,8,7.07,31],[1.32,28,0.30,957,0.36,317],[7.64,9,5.25,10,7.69,43],
 [3.07,15,1.29,240,5.96,80],[0.41,1684,1.49,514,15.08,68],[0.37,1684,2.05,437,23.59,28],
 [0.05,597,0.06,447,3.18,12],[0.24,453,0.20,339,4.93,16],[35.92,7,47.98,3,270.83,0.5],
 [214.79,3,252.15,4,2220.06,0.5]])
IMP = np.concatenate([T2[:, [0, 1]], T2[:, [2, 3]], T2[:, [4, 5]]])  # 75 (L0, t_half)
IMP[:, 0] *= 1e-3
IMP[:, 0] = np.minimum(IMP[:, 0], 0.1)  # T26 cap for observable luminosity

# blackbody band integrals
h, c, k = 6.626e-34, 2.998e8, 1.381e-23
BANDS = {"BP": (330, 680), "G": (330, 1050), "RP": (630, 1050), "W1": (3000, 3900)}
def bandfrac(T, b):  # fraction of bolometric flux in band
    l = np.linspace(*BANDS[b], 3000) * 1e-9
    Bl = 2*h*c**2 / l**5 / (np.exp(h*c/(l*k*T)) - 1)
    return np.trapezoid(Bl, l) * np.pi / (5.670e-8 * T**4)
# dwarf Teff from BP-RP (Mamajek table, approximate)
BPRP = [1.10, 1.21, 1.43, 1.75, 1.84, 1.97, 2.09, 2.30, 2.74, 3.19, 3.63, 4.18, 4.8]
TEFF = [4990, 4800, 4440, 4050, 3850, 3660, 3560, 3430, 3210, 3060, 2810, 2680, 2500]
def teff(bprp): return np.interp(bprp, BPRP, TEFF)

def bic_fits(t, y, e):
    """Return dict of BIC for M0..M5 and best M5/M4 params. y = relative flux - 1."""
    w = 1 / e; N = len(t); out = {}
    def lin(X):
        A = X * w[:, None]; b = y * w
        p, *_ = lstsq(A, b, rcond=None); r = b - A @ p
        return (r @ r), p
    tt = (t - t.mean()) / 1000
    out["M0"] = lin(np.ones((N, 1)))[0] + 1*np.log(N)
    out["M1"] = lin(np.c_[np.ones(N), tt])[0] + 2*np.log(N)
    out["M2"] = lin(np.c_[np.ones(N), tt, tt**2])[0] + 3*np.log(N)
    best = np.inf
    for P in np.geomspace(100, 4000, 60):
        ph = 2*np.pi*t/P
        best = min(best, lin(np.c_[np.ones(N), np.sin(ph), np.cos(ph)])[0])
    out["M3"] = best + 4*np.log(N)
    # impact / dip templates
    bp, bn = (np.inf, None), (np.inf, None)
    span = t[-1] - t[0]
    for tau in np.geomspace(15/np.log(2), 3000/np.log(2), 24):
        for t0 in np.r_[np.linspace(t[0] - 3*tau, t[0] - 1, 6), t[:-3] + 0.01]:
            x = np.where(t >= t0, np.exp(-(t - t0)/tau), 0.0)
            if x.max() < 1e-3 or (x > 1e-3).sum() < 3: continue
            chi, p = lin(np.c_[np.ones(N), x])
            if p[1] > 0 and chi < bp[0]: bp = (chi, (t0, tau, p[0], p[1]))
            if p[1] < 0 and chi < bn[0]: bn = (chi, (t0, tau, p[0], p[1]))
    out["M5"] = bp[0] + 4*np.log(N); out["M4"] = bn[0] + 4*np.log(N)
    return out, bp[1]

def stats(m, em):
    N = len(m); d = m - m.mean()
    abbe = N/(2*(N-1)) * np.sum(np.diff(m)**2) / np.sum(d**2)
    sr = m.std(ddof=1) / np.sqrt(np.mean(em**2))
    skew = np.mean(d**3) / m.std()**3
    kurt = np.mean(d**4) / m.std()**4 - 3
    q = np.quantile(m, [0.05, 0.95])
    return abbe, sr, skew, m.max() - m.min(), kurt, q[1] - q[0]

rows = []
hosts = pop.sample(NINJ, replace=True, random_state=int(rng.integers(1e9)))
for i, (_, hs) in enumerate(hosts.iterrows()):
    t = cad[rng.integers(len(cad))]
    L0, th = IMP[rng.integers(len(IMP))]
    th = max(th, 0.5); tau = th / np.log(2)
    t0 = rng.uniform(t[0] - 5*th, t[-1])
    Th = teff(hs.bp_rp)
    MG = hs.phot_g_mean_mag + 5*np.log10(hs.parallax/100)
    LG_host = 10**(-0.4*(MG - 4.67)) * bandfrac(5772, "G")
    fG = L0 * bandfrac(TB, "G") / LG_host
    ratio = {b: (bandfrac(TB, b)/bandfrac(Th, b)) / (bandfrac(TB, "G")/bandfrac(Th, "G")) for b in ("BP", "RP", "W1")}
    x = np.where(t >= t0, np.exp(-(t - t0)/tau), 0.0)
    sg = sig_fov(hs.phot_g_mean_mag)
    yG = fG*x + rng.normal(0, sg, len(t))
    m = -2.5*np.log10(1 + yG); em = np.full(len(t), 1.0857*sg)
    abbe, sr, skew, rngm, kurt, trng = stats(m, em)
    Q = np.sqrt(1 + np.var(fG*x) / (9*sg**2))
    from scipy.stats import pearsonr, spearmanr
    eB, eR = sig_xp_fov(hs, "bp"), sig_xp_fov(hs, "rp")
    mB = -2.5*np.log10(1 + fG*ratio["BP"]*x) + rng.normal(0, 1.0857*eB, len(t))
    mR = -2.5*np.log10(1 + fG*ratio["RP"]*x) + rng.normal(0, 1.0857*eR, len(t))
    pear_grp = pearsonr(m, mR)[0]; spear_gbp = spearmanr(m, mB)[0]
    abbe_bp = stats(mB, np.full(len(t), eB))[0]; abbe_rp = stats(mR, np.full(len(t), eR))[0]
    b, p5 = bic_fits(t, yG, np.full(len(t), sg))
    alt = min(b[k] for k in ("M0", "M1", "M2", "M3", "M4"))
    dbic = alt - b["M5"]
    s4 = False; aBP = aRP = np.nan; s5 = "none"
    if p5 is not None:
        t0f, tauf, c0, A = p5
        xf = np.where(t >= t0f, np.exp(-(t - t0f)/tauf), 0.0)
        peak_in = A * xf.max()
        s4 = (dbic > 10) and (15 <= tauf*np.log(2) <= 3000) and (peak_in >= 3*sg)
        if s4:
            res = {}
            for bnd in ("BP", "RP"):
                se = sig_xp_fov(hs, bnd.lower())
                yb = fG*ratio[bnd]*x + rng.normal(0, se, len(t))
                X = np.c_[np.ones(len(t)), xf] / se
                p, *_ = lstsq(X, yb/se, rcond=None)
                cov = np.linalg.inv(X.T @ X)
                res[bnd] = (p[1]/A, np.sqrt(cov[1, 1])/A)
            (aBP, eBP), (aRP, eRP) = res["BP"], res["RP"]
            if aBP + 2*eBP < 1 and aRP - 2*eRP > 1: s5 = "redder"
            elif aBP - 2*eBP > 1: s5 = "bluer"
            else: s5 = "inconclusive"
    # NEOWISE: visits every ~182 d from 2014-01 (Gaia day ~1460) to 2024-07 (~5300)
    W1 = hs.phot_g_mean_mag - 1.25*hs.bp_rp
    sw = np.sqrt(0.01**2 + (0.025*10**(0.4*(W1 - 13)))**2)
    tv = np.arange(1460, 5300, 182.6)
    xv = np.where(tv >= t0, np.exp(-(tv - t0)/tau), 0.0)
    dW = fG*ratio["W1"]*xv
    ir_snr = np.sqrt(np.sum((dW/(sw/1.0857))**2)) if W1 > 8 else np.nan
    rows.append(dict(G=hs.phot_g_mean_mag, bp_rp=hs.bp_rp, Teff=Th, MG=MG, L0=L0, th=th, t0=t0,
                     tfirst=t[0], tlast=t[-1], N=len(t), fG=fG, peak_true=fG*x.max(), sg=sg,
                     abbe=abbe, sr=sr, skew=skew, range=rngm, kurt=kurt, trange=trng, pear_grp=pear_grp, spear_gbp=spear_gbp, abbe_bp=abbe_bp, abbe_rp=abbe_rp, Q=Q, dbic=dbic, s4=s4, s5=s5,
                     aBP=aBP, aRP=aRP, ir_snr=ir_snr, W1=W1))
    if i % 200 == 0: print(i, flush=True)
pd.DataFrame(rows).to_parquet(OUT)
print("saved", OUT)
