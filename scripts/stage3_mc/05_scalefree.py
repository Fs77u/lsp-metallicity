"""Stage 3 / step 5 (added after seeing 03: NOT pre-registered). In the SMC the O-rich giants' pulsation
amplitudes are about half the LMC ones at the same M_I (C stars and Miras are not), so a fixed
amplitude threshold compares amplitude scales, not LSP incidence. Two scale-free comparisons:
 (a) Gaia-like 'LSP is the dominant signal': among stars whose strongest signal (LSP or pulsation)
     is >= T (T in the efficiency plateau), the fraction where the LSP is the strongest;
 (b) at fixed M_I AND fixed pulsation amplitude (strata of log A_main), the fraction with a detected
     LSP of A_lsp >= T. Mantel-Haenszel OR across strata.
Also the LSP-to-pulsation amplitude ratio. Output: OUT/scalefree_or.csv, OUT/scalefree_bins.csv"""
import importlib
from common import *

mh = importlib.import_module("03_rates").mh
TS = [0.008, 0.012, 0.016, 0.024]
ABINS = np.log10([0.0005, 0.002, 0.003, 0.004, 0.006, 0.009, 0.014, 0.022, 0.035, 0.06, 0.1, 3])
BANDS = {"AGB(-6,-4.05)": (-6.0, -4.05), "MAIN(-4.05,-3.1)": (-4.05, -3.1), "tip(-4.05,-3.7)": (-4.05, -3.7),
         "below(-3.7,-3.1)": (-3.7, -3.1), "faint(-3.1,-2.5)": (-3.1, -2.5)}


def load(tag):
    D = pd.read_csv(OUT / f"detect_{tag}.csv.gz")
    D = D[~D.ell_flag & (D.MI > BINS[0]) & (D.MI <= -2.5)].copy()
    D["Am"] = D.A_main.fillna(0.0)
    D["Al"] = np.where(D.det, D.A_lsp, 0.0)
    D["bin"] = pd.cut(D.MI, BINS + [-2.5] if BINS[-1] < -2.5 else BINS).astype(str)
    D["abin"] = pd.cut(np.log10(D.A_main.fillna(1e-4).clip(lower=6e-4)), ABINS).astype(str)
    return D


def table(S, L, strat, yes, cond):
    rows = []
    for k in sorted(set(S[strat].unique()) & set(L[strat].unique())):
        s, l = S[(S[strat] == k) & cond(S)], L[(L[strat] == k) & cond(L)]
        a, c = yes(s).sum(), yes(l).sum()
        rows.append(dict(a=a, b=len(s) - a, c=c, d=len(l) - c))
    T = pd.DataFrame(rows)
    return T[(T > 0).all(axis=1)]


def main():
    out, bins = [], []
    for ref in ("lmc", "lmc_degr"):
        if not (OUT / f"detect_{ref}.csv.gz").exists():
            continue
        L0, S0 = load(ref), load("smc")
        for sp in ("O", "C"):
            for band, (lo, hi) in BANDS.items():
                S = S0[(S0.sp == sp) & (S0.MI > lo) & (S0.MI <= hi)]
                L = L0[(L0.sp == sp) & (L0.MI > lo) & (L0.MI <= hi)]
                for T in TS:
                    for metric in ("dominant", "fixed_pulsation"):
                        if metric == "dominant":
                            Tb = table(S, L, "bin", lambda x: (x.Al > x.Am) & (x.Al >= T),
                                       lambda x: np.maximum(x.Al, x.Am) >= T)
                        else:
                            S["st"] = S.bin + S.abin
                            L["st"] = L.bin + L.abin
                            Tb = table(S, L, "st", lambda x: x.Al >= T, lambda x: x.Am > 0)
                        if Tb.empty or Tb.a.sum() < 5 or Tb.c.sum() < 5:
                            continue
                        OR, se = mh(Tb)
                        out.append(dict(ref=ref, sp=sp, band=band, metric=metric, T=T, OR=OR,
                                        lo95=OR * np.exp(-1.96 * se), hi95=OR * np.exp(1.96 * se), z=np.log(OR) / se,
                                        beta_per_dex=np.log(OR) / (FEH["smc"] - FEH["lmc"]),
                                        n_smc=int(Tb.a.sum() + Tb.b.sum()), n_ref=int(Tb.c.sum() + Tb.d.sum()),
                                        rate_smc=Tb.a.sum() / (Tb.a + Tb.b).sum(), rate_ref=Tb.c.sum() / (Tb.c + Tb.d).sum()))
            if ref == "lmc":
                for tag, D in (("lmc", L0), ("smc", S0)):
                    for b, G in D[D.sp == sp].groupby("bin"):
                        both = G[(G.Al > 0) & (G.Am > 0)]
                        bins.append(dict(galaxy=tag, sp=sp, bin=b, n=len(G), A_main_med=G.A_main.median(),
                                         A_lsp_med_det=G[G.det].A_lsp.median(),
                                         log_ratio_med=np.log10(both.Al / both.Am).median(), n_both=len(both),
                                         dom_T012=((G.Al > G.Am) & (G.Al >= .012)).sum() / max((np.maximum(G.Al, G.Am) >= .012).sum(), 1)))
    O = pd.DataFrame(out)
    O.to_csv(OUT / "scalefree_or.csv", index=False)
    pd.DataFrame(bins).to_csv(OUT / "scalefree_bins.csv", index=False)
    pd.set_option("display.width", 250)
    print(O[O.ref == "lmc"].round(3).to_string())
    print(O[O.ref == "lmc_degr"].round(3).to_string())


if __name__ == "__main__":
    main()
