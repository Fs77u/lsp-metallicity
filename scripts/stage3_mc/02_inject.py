"""Stage 3 / step 2: injection-recovery. Synthetic LSPs (sinusoid, period drawn from the galaxy's
sequence-D ridge with its scatter, random phase) are added to REAL light curves of stars in which the
detector found no D-band signal, and the same detector is run again. Recovered = detected with
|log10(P_rec/P_inj)| < 0.05. Efficiency is tabulated per galaxy x M_I bin x amplitude.
Output: OUT/inject_runs.csv.gz, OUT/efficiency.csv"""
from multiprocessing import Pool
from common import *
from lspml.lspdetect import detect, inject_lsp

AMPS = [0.002, 0.004, 0.006, 0.008, 0.012, 0.016, 0.024, 0.032, 0.05]
NPER = 100


def job(a):
    g, sid, MI, lo, hi, P, A, seed = a
    t, m, e = lightcurve(g, sid)
    rng = np.random.default_rng(seed)
    r = detect(t, inject_lsp(t, m, P, A, rng), e, (lo, hi))
    rec = bool(r["det"] and abs(np.log10(r["P_lsp"] / P)) < 0.05)
    return dict(galaxy=g, id=sid, MI=MI, P_inj=P, A_inj=A, rec=rec, A_rec=r["A_lsp"] if rec else np.nan,
                snr=r["snr_lsp"])


def main():
    jobs = []
    rng = np.random.default_rng(42)
    for g in ("lmc", "smc"):
        df = catalogue(g)
        c, s = d_ridge(df)
        D = pd.read_csv(OUT / f"detect_{g}.csv.gz")
        H = D[(~D.det) & (~D.lsp_flag) & (~D.ell_flag) & (D.sp == "O")]
        for lo_b, hi_b in zip(BINS[:-1], BINS[1:]):
            Hb = H[(H.MI > lo_b) & (H.MI <= hi_b)]
            if len(Hb) < 20:
                continue
            for A in AMPS:
                pick = Hb.sample(min(NPER, len(Hb)), replace=False, random_state=int(rng.integers(1e9)))
                for _, h in pick.iterrows():
                    lo, hi = dband(c, s, h.MI)
                    P = 10 ** np.clip(np.polyval(c, h.MI) + rng.normal(0, s), np.log10(lo) + 0.03, np.log10(hi) - 0.03)
                    jobs.append((g, h.id, h.MI, lo, hi, P, A, int(rng.integers(1e9))))
    print(len(jobs), "injections", flush=True)
    with Pool(4) as p:
        R = pd.DataFrame(p.map(job, jobs, chunksize=20))
    R.to_csv(OUT / "inject_runs.csv.gz", index=False)
    R["bin"] = pd.cut(R.MI, BINS).astype(str)
    E = R.groupby(["galaxy", "bin", "A_inj"]).agg(n=("rec", "size"), eff=("rec", "mean"),
                                                  A_ratio=("A_rec", lambda x: np.nanmedian(x) if x.notna().any() else np.nan)).reset_index()
    E["A_ratio"] = E.A_ratio / E.A_inj
    E.to_csv(OUT / "efficiency.csv", index=False)
    print(E.pivot_table(index=["bin", "A_inj"], columns="galaxy", values="eff").round(2).to_string())


if __name__ == "__main__":
    main()
