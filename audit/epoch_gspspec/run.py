"""Census of DR4 epoch GSP-Spec (ap_rvs_epoch) and descriptive LSP-phase look.

See PREREGISTRATION.md. Writes census.json, lpv15.csv, lpv15_summary.csv,
epochs_lpv15.csv, fig_lsp_phase.png in this folder.
"""
import io, json, sys
from pathlib import Path
import numpy as np, pandas as pd, requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from lspml.criteria import lsp_flags  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"

def q(adql):
    r = requests.post(TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=170)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))

src = pd.read_csv(HERE / "epoch_sources.csv")
rr = set(pd.read_csv(HERE / "epoch_in_rrlyrae.csv").source_id)
ce = set(pd.read_csv(HERE / "epoch_in_cepheid.csv").source_id)
rest = sorted(set(src.source_id) - rr - ce)
ids = ",".join(map(str, rest))
lpv = q(f"SELECT l.*, g.phot_g_mean_mag, g.bp_rp, g.parallax FROM gaiadr4.vari_long_period_variable l "
        f"JOIN gaiadr4.gaia_source g ON g.source_id=l.source_id WHERE l.source_id IN ({ids})")
lpv.to_csv(HERE / "lpv15.csv", index=False)
def _arr(v):
    return np.array(v.strip("()").split(","), float) if isinstance(v, str) else None
_l = lpv.copy()
for c in ["model_phot_frequency", "model_g_amplitude"]:
    _l[c] = [_arr(v) for v in lpv[c]]
P, A = g_periods_amplitudes(_l)
lpv["lsp_dom"], lpv["lsp_any"] = lsp_flags(P, A)
dom = np.nanargmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
lpv["p_dom"] = P[np.arange(len(P)), dom]
lpv.loc[~np.isfinite(A).any(axis=1), "p_dom"] = np.nan

lids = ",".join(map(str, lpv.source_id))
ep = q(f"SELECT source_id, transit_id, observation_time, teff_gspspec, logg_gspspec, mh_gspspec, "
       f"mh_gspspec_lower, mh_gspspec_upper, flags_gspspec FROM gaiadr4.ap_rvs_epoch WHERE source_id IN ({lids})")
ep.to_csv(HERE / "epochs_lpv15.csv", index=False)
f = ep.flags_gspspec.fillna("").astype(str)
ep["good"] = f.str.len().ge(13) & f.str[:13].eq("0" * 13)

def rs(x):
    x = x.dropna()
    return 1.4826 * np.median(np.abs(x - x.median())) if len(x) else np.nan

rows = []
for _, s in lpv.iterrows():
    e = ep[ep.source_id == s.source_id]
    g = e[e.good]
    rows.append(dict(source_id=s.source_id, score_lpv=s.score_lpv, chemical_type=s.chemical_type,
                     p_dom=s.p_dom, lsp_dom=bool(s.lsp_dom), lsp_any=bool(s.lsp_any),
                     n_epoch=len(e), n_mh=int(e.mh_gspspec.notna().sum()), n_good=len(g),
                     mh_med=e.mh_gspspec.median(), mh_rscat=rs(e.mh_gspspec),
                     teff_med=e.teff_gspspec.median(), teff_rscat=rs(e.teff_gspspec)))
summ = pd.DataFrame(rows)
summ.to_csv(HERE / "lpv15_summary.csv", index=False)
gate = int(((summ.lsp_dom) & (summ.n_good >= 10)).sum())
census = dict(n_rows=int(src.nep.sum()),
              n_sources=int(len(src)), in_rrlyrae=len(rr), in_cepheid=len(ce), in_both=len(rr & ce),
              other=len(rest), other_in_lpv_table=int(len(lpv)),
              lsp_dom_among_lpv=int(summ.lsp_dom.sum()), lsp_any_among_lpv=int(summ.lsp_any.sum()),
              gate_stars=gate, gate_needed=30, verdict="INFEASIBLE" if gate < 30 else "RUN")
json.dump(census, open(HERE / "census.json", "w"), indent=1)
print(json.dumps(census, indent=1))
print(summ.to_string())

# descriptive phase plot for lsp_dom (or lsp_any) stars with >=5 epochs having mh
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
show = summ[(summ.lsp_dom | summ.lsp_any) & (summ.n_mh >= 5)]
if len(show):
    fig, ax = plt.subplots(2, len(show), figsize=(4 * len(show), 6), squeeze=False)
    for k, (_, s) in enumerate(show.iterrows()):
        L = lpv[lpv.source_id == s.source_id].iloc[0]
        Pk, Ak = P[lpv.source_id == s.source_id][0], A[lpv.source_id == s.source_id][0]
        j = int(np.nanargmax(np.where(np.isfinite(Pk), Pk, -1)))  # longest-period (LSP) component
        F = np.array(L.model_phot_frequency.strip("()").split(","), float)[0::2]
        ph0 = np.array(str(L.model_g_phase).strip("()").split(","), float)[0::2]
        e = ep[(ep.source_id == s.source_id) & ep.mh_gspspec.notna()]
        t = e.observation_time.to_numpy()
        phi = ((t - L.model_reference_time) * F[j] + ph0[j] / (2 * np.pi)) % 1
        for r, (col, lab) in enumerate([("mh_gspspec", "[M/H] epoch"), ("teff_gspspec", "Teff epoch [K]")]):
            a = ax[r, k]
            a.scatter(phi[~e.good.to_numpy()], e[col][~e.good.to_numpy()], c="0.6", s=12, label="flagged")
            a.scatter(phi[e.good.to_numpy()], e[col][e.good.to_numpy()], c="C0", s=16, label="strict-good")
            a.set_xlabel(f"phase of longest period (P={Pk[j]:.0f} d)")
            a.set_ylabel(lab)
            if r == 0: a.set_title(f"{s.source_id}\nscore_lpv={s.score_lpv}, n={len(e)}")
        ax[0, k].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(HERE / "fig_lsp_phase.png", dpi=130)
