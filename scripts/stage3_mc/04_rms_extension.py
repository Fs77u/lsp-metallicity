"""Stage 3 / step 4 (supplementary, not used for the verdict): below M_I = -3.1 the SMC LPV
catalogue stops (apparent I ~ 16), so the light-curve method cannot be used. As a rough extension,
use the OGLE-III map rms (sI, ~600 I-band epochs) of ALL red giants: excess amplitude
A_est = sqrt(2 (sI^2 - floor^2)), floor = median sI of blue (0.6 < V-I < 0.9) stars at the same I.
Compare the fraction of red giants with A_est above a threshold, SMC vs LMC, per M_I bin, and check
in the overlap range (M_I < -3.1) how well that fraction tracks the light-curve LSP fraction.
Output: OUT/rms_extension.csv"""
from common import *

BINS_X = [-4.6, -4.05, -3.7, -3.4, -3.1, -2.8, -2.6, -2.4]
THR = [0.01, 0.02, 0.04]


def prep(g):
    M = pd.read_csv(OUT / f"maps_rg_{g}.csv.gz")
    cat = catalogue(g)
    cat["field"] = cat.field.str.upper()
    M = M.merge(cat[["field", "dbno", "id", "sp"]], on=["field", "dbno"], how="left")
    M = M[(M.NgI > 200) & (M.sI < 9)]
    ib = np.arange(12, 16.8, 0.2)
    bl = M[(M.VI < 0.9)]
    fl = bl.groupby(pd.cut(bl.I, ib), observed=False).sI.median().to_numpy()
    ok = np.isfinite(fl)
    M["floor"] = np.interp(M.I, (ib[:-1] + 0.1)[ok], fl[ok])
    M["A_est"] = np.sqrt(2 * np.clip(M.sI ** 2 - M.floor ** 2, 0, None))
    # red-giant colour window: blue edge = 2.5th pct of O-rich LPV colours, linear in M_I (fit where n>200)
    L = M[M.sp == "O"]
    b = pd.cut(L.MI, BINS_X)
    q = L.groupby(b, observed=False).VI.agg(["size", lambda x: x.quantile(0.025)])
    q.columns = ["n", "edge"]
    mid = np.array([(i.left + i.right) / 2 for i in q.index])
    k = q.n.to_numpy() > 200
    c = np.polyfit(mid[k], q.edge.to_numpy()[k], 1)
    M = M[M.VI >= np.polyval(c, M.MI)]
    M = M[(M.sp != "C")]
    M["bin"] = pd.cut(M.MI, BINS_X).astype(str)
    return M


def main():
    rows = []
    for g in ("lmc", "smc"):
        M = prep(g)
        for bn, G in M.groupby("bin"):
            if bn == "nan":
                continue
            for t in THR:
                rows.append(dict(galaxy=g, bin=bn, thr=t, n_rg=len(G), n_var=int((G.A_est >= t).sum()),
                                 frac=(G.A_est >= t).mean(), med_floor=G.floor.median()))
    R = pd.DataFrame(rows)
    W = R.pivot_table(index=["bin", "thr"], columns="galaxy", values=["n_rg", "n_var", "frac"])
    a, bb = W[("n_var", "smc")], W[("n_rg", "smc")] - W[("n_var", "smc")]
    c, d = W[("n_var", "lmc")], W[("n_rg", "lmc")] - W[("n_var", "lmc")]
    W[("OR", "smc/lmc")] = (a * d) / (bb * c)
    W[("z", "")] = np.log(W[("OR", "smc/lmc")]) / np.sqrt(1 / a + 1 / bb + 1 / c + 1 / d)
    W.columns = ["_".join(x).strip("_") for x in W.columns]
    W = W.reset_index()
    W.to_csv(OUT / "rms_extension.csv", index=False)
    print(W.round(3).to_string())


if __name__ == "__main__":
    main()
