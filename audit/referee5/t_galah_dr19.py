"""T1, T2, T4 (GALAH-DR19 overlap), T5, T6(b) for GALAH DR4 and SDSS-V DR19 new stars. Pre-registered (358951d).
Usage: python t_galah_dr19.py H03_SAMPLE GALAH_LPV DR19_NOFLAG_WITH_ASPCAP DR19_LPV_CACHE XP_CACHE OUT.json"""
import io, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
sys.path.insert(0, str(Path(__file__).resolve().parent))
from t_common import beta, ivw, arrays, apuls, APBINS, in_bin  # noqa: E402

gs, glpv, d19, c19, xpc, outp = sys.argv[1:7]
G = pd.read_parquet(gs).rename(columns={"teff": "TEFF"}); G["sid"] = G.gaiadr3_source_id.astype(np.int64)
G["PA"] = arrays(G.source_id, pd.read_parquet(glpv))
N = pd.read_parquet(d19); N["sid"] = N.sid.astype(np.int64); N["PA"] = arrays(N.sid, pd.read_parquet(c19))
N["flagged"] = N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0)
Np = N[~N.flagged]  # pre-registered DR19 selection (flags applied)
out = {"n": {"GALAH": len(G), "DR19_noflag": len(N), "DR19_prereg_from_noflag": len(Np)}}

# XP metallicities (Gaia archive, DR3 ids)
if Path(xpc).exists():
    X = pd.read_parquet(xpc)
else:
    ids = np.unique(np.concatenate([G.sid, N.sid]))
    parts = []
    for ch in np.array_split(ids, len(ids) // 3000 + 1):
        t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
        for k in range(5):
            try:
                r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                                  data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids",
                                            QUERY="SELECT u.sid, x.mh_xgboost FROM tap_upload.ids AS u JOIN external.xgboost_table1 AS x ON x.source_id=u.sid"),
                                  files={"ids": ("ids.xml", b.getvalue())})
                r.raise_for_status(); parts.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()); break
            except Exception as e:  # noqa: BLE001
                print("retry", str(e)[:100], flush=True); time.sleep(5 * (k + 1))
    X = pd.concat(parts).rename(columns=str.lower); X.to_parquet(xpc)
xp = dict(zip(X.sid.astype(np.int64), X.mh_xgboost))
for D in (G, N):
    D["XP"] = D.sid.map(xp)
    v = [apuls(pa) for pa in D.PA]; D["Ap"] = [a for a, _ in v]; D["Al"] = [b for _, b in v]
Np = N[~N.flagged]
S = {"GALAH": G, "DR19_noflag": N, "DR19_prereg": Np}

# T1 cool-star cut
t1 = {}
for k, D in S.items():
    t1[k] = {"all": beta(D), "Teff>3500": beta(D[D.TEFF > 3500]), "Teff>3700": beta(D[D.TEFF > 3700]),
             "Teff<=3500": beta(D[D.TEFF <= 3500])}
out["T1"] = t1

# T2 pulsation-amplitude bins
t2 = {}
for k, D in S.items():
    r = {}
    for lab, lo, hi in APBINS:
        sub = D[in_bin(D.Ap, lo, hi)]
        r[lab] = {"n": int(len(sub)), "LSP fraction": float(sub.y.mean()) if len(sub) else None, "beta": beta(sub)}
        if lo >= 0:
            r[lab]["beta +logA_puls"] = beta(sub.assign(lap=np.log10(sub.Ap.clip(1e-4))), covs=("FE", "lap"))
    t2[k] = r
out["T2"] = t2

# T4 overlap GALAH-DR19
ov = set(G.sid) & set(N.sid)
out["T4"] = {"GALAH-DR19noflag overlap": len(ov), "GALAH-DR19prereg overlap": len(set(G.sid) & set(Np.sid)),
             "ids": sorted(map(int, ov))}

# T5 cross-calibration with XP
t5 = {}
for k, D in S.items():
    d = D.dropna(subset=["XP", "FE"]).copy(); d["dx"] = d.XP - d.FE
    lab = np.unique(np.digitize(d.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    Xd = np.column_stack([pd.get_dummies(lab).to_numpy(float), d.y.to_numpy(float)])
    cf, *_ = np.linalg.lstsq(Xd, d.dx.to_numpy(), rcond=None)
    res = d.dx.to_numpy() - Xd @ cf
    rng = np.random.default_rng(5); bs = []
    for _ in range(300):
        i = rng.integers(0, len(d), len(d)); c2, *_ = np.linalg.lstsq(Xd[i], d.dx.to_numpy()[i], rcond=None); bs.append(c2[-1])
    L = d[(d.y == 1) & np.isfinite(d.Al) & (d.Al > 0)]
    labL = np.unique(np.digitize(L.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    XL = np.column_stack([pd.get_dummies(labL).to_numpy(float), np.log10(L.Al)])
    def slope(col):
        c, *_ = np.linalg.lstsq(XL, L[col].to_numpy(), rcond=None)
        bsl = []
        for _ in range(300):
            i = rng.integers(0, len(L), len(L)); cc, *_ = np.linalg.lstsq(XL[i], L[col].to_numpy()[i], rcond=None); bsl.append(cc[-1])
        return [float(c[-1]), float(np.std(bsl))]
    t5[k] = {"n with XP": int(len(d)), "n missing XP": int(D.XP.isna().sum()), "r(XP,survey)": float(np.corrcoef(d.XP, d.FE)[0, 1]),
             "median XP-survey LSP / non-LSP": [float(d.dx[d.y == 1].median()), float(d.dx[d.y == 0].median())],
             "LSP offset at fixed M_Ks (XP-survey, LSP minus non-LSP)": [float(cf[-1]), float(np.std(bs))],
             "d[Fe/H]_survey/dlogA_LSP (LSP stars, fixed M_Ks)": slope("FE"), "d[M/H]_XP/dlogA_LSP": slope("XP"),
             "beta survey [Fe/H], XP subset": beta(d), "beta XP, same stars": beta(d.assign(FE=d.XP)),
             "beta, stars without XP": beta(D[D.XP.isna()])}
out["T5"] = t5

# T6(b) DR19: stars added when flags are dropped
f = N[N.flagged]
out["T6b"] = {"n flagged (added when flags dropped)": int(len(f)), "of which LSP": int(f.y.sum()),
              "flag_bad / fe_h_flags": [int(N.flag_bad.astype(bool).sum()), int((N.fe_h_flags.fillna(0) != 0).sum())],
              "median [Fe/H] flagged LSP / non-LSP": [float(f.FE[f.y == 1].median()), float(f.FE[f.y == 0].median())],
              "median [Fe/H] unflagged LSP / non-LSP": [float(Np.FE[Np.y == 1].median()), float(Np.FE[Np.y == 0].median())],
              "median Teff flagged / unflagged": [float(f.TEFF.median()), float(Np.TEFF.median())],
              "LSP fraction flagged / unflagged": [float(f.y.mean()), float(Np.y.mean())],
              "beta flagged only": beta(f), "beta unflagged (pre-reg)": beta(Np), "beta all (no flags)": beta(N),
              "P(flagged) ~ FE + LSP + FE*LSP": None}
from auditlib.logit import fit_logit, design  # noqa: E402
dd = N.assign(fl=N.flagged.astype(float), L=N.y.astype(float), FL=N.FE * N.y)
lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
Xm, nm, _ = design(dd, ["FE", "L", "FL"], bins=lab); rr = fit_logit(Xm, dd.fl.to_numpy(), nm)
out["T6b"]["P(flagged) ~ FE + LSP + FE*LSP"] = {c: list(rr.coef(c)) for c in ["FE", "L", "FL"]}
Path(outp).write_text(json.dumps(out, indent=1, default=float)); print(json.dumps({k: v for k, v in out.items() if k != "T4"}, indent=1, default=float)[:12000])
