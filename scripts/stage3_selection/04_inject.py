"""Injection-recovery of synthetic LSPs through the emulated Gaia DR4 LPV pipeline.

For each host star (real DR4 LPV of the 3 kpc sample):
  * epochs: its real FoV transit times (03_fetch_epoch_times.py), randomly
    thinned per band to num_selected_{g_fov,rp,bp} of vari_summary;
  * signal: the published DR4 Fourier model in G, RP and BP, with every
    LSP-like period (Eq. 10) removed, so the host is "a star without LSP";
  * noise: white, per band, = std_dev_mag / std_dev_over_rms_err_mag
    (typical epoch error), plus red noise (Ornstein-Uhlenbeck, timescale
    tau = TAU_FAC x the host's main period, common to the 3 bands) whose
    variance makes the residual trimmed range match model_{b}_qr5_residuals
    (QR5 = 3.29 sigma for a Gaussian);
  * injected LSP: P = P_main x r, log10 r ~ N(log10 9, 0.12) (observed ratio,
    docs/stage2_metal_report.md P1), clipped to 150-1800 d; G semi-amplitude
    A on a log grid; RP and BP amplitudes from the median ratios of the
    catalogue LSP components; first harmonic 0.1 A; random phase.
Hosts whose own transit times could not be downloaded in time (the DataLink
server served ~15 stars/min on 2026-12-15) borrow the times of the nearest
star on the sky that has them (Gaia scans neighbouring fields together; the
angular distance is recorded, and own-vs-borrowed recovery is compared in 05).
Recovered = the emulated pipeline publishes a model whose dominant period
satisfies Eq. 10 and matches the injected period (Eq. B.1).

Also, without injection:
  * 'base': host without LSP -> false-positive rate;
  * 'full': the published model as is (LSP kept) -> does the emulator give
    back the catalogue's own LSP flag? (validation)

Usage: python scripts/stage3_selection/04_inject.py HOSTS.parquet TIMESDIR OUT.csv [TAU_FAC] [NREP]
"""
from __future__ import annotations

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml import gaia_emul as ge  # noqa: E402
from lspml.criteria import is_lsp_period  # noqa: E402

A_GRID = [0.003, 0.005, 0.008, 0.012, 0.018, 0.027, 0.04, 0.06, 0.09, 0.14]
RATIO_RP, RATIO_BP = 0.62, 1.45      # overwritten from the catalogue in main()
BANDCOL = {"g": "g_fov", "rp": "rp", "bp": "bp"}


def arr(v, n=6):
    out = np.full(n, np.nan)
    if v is None:
        return out
    a = np.asarray(v, dtype=float).ravel()[:n]
    out[: len(a)] = a
    return out


def host_model(row):
    """Per band (freqs, amps, phases) arrays of 6; LSP-like periods flagged."""
    F = arr(row["model_phot_frequency"])
    m = {}
    for b in ge.BANDS:
        m[b] = (F, arr(row[f"model_{b}_amplitude"]), arr(row[f"model_{b}_phase"]))
    Ag = m["g"][1]
    P = 1 / F[0::2]
    lsp_like = is_lsp_period(P, Ag[0::2])
    return m, P, Ag[0::2], lsp_like


def noise_levels(row, b):
    sd = row[f"std_dev_mag_{BANDCOL[b]}"]
    snr = row[f"std_dev_over_rms_err_mag_{BANDCOL[b]}"]
    white = sd / snr if (np.isfinite(sd) and np.isfinite(snr) and snr > 0) else 0.005
    res = row[f"model_{b}_qr5_residuals"] / 3.29
    if not np.isfinite(res):
        res = white
    red = np.sqrt(max(res**2 - white**2, 0.0))
    return float(white), float(red)


def make_lc(row, t_all, rng, keep_lsp=False, inj=None, tau_fac=1.0):
    m, P, Ag, lsp_like = host_model(row)
    ok = np.isfinite(P) & np.isfinite(Ag)
    nonlsp = ok & ~lsp_like
    pmain = P[nonlsp][np.argmax(Ag[nonlsp])] if nonlsp.any() else (P[ok][0] if ok.any() else 100.0)
    tref = row["model_reference_time"]
    lc = {}
    # one red-noise realisation per star, shared by the bands (scaled per band)
    unit = ge.ou_process(t_all, tau_fac * pmain, 1.0, rng)
    for b in ge.BANDS:
        n = int(row.get(f"num_selected_{BANDCOL[b]}", len(t_all)) or 0)
        if n < 20:
            continue
        idx = np.sort(rng.choice(len(t_all), size=min(n, len(t_all)), replace=False))
        t = t_all[idx]
        F, A, ph = m[b]
        mask = np.ones(6, bool)
        if not keep_lsp:
            for k in range(3):
                if lsp_like[k]:
                    mask[2 * k:2 * k + 2] = False
        y = ge.fourier_model(t, F[mask], A[mask], ph[mask], tref)
        white, red = noise_levels(row, b)
        y = y + red * unit[idx] + rng.normal(0, white, len(t))
        if inj is not None:
            Pi, Ai, phi = inj
            s = {"g": 1.0, "rp": RATIO_RP, "bp": RATIO_BP}[b]
            w = 2 * np.pi * t / Pi
            y = y + s * Ai * (np.cos(w + phi) + 0.1 * np.cos(2 * w + 2 * phi))
        lc[b] = (t, y, np.full(len(t), max(white, 1e-4)))
    return lc, pmain


def one_host(args):
    row, t_all, nrep, tau_fac, seed = args
    rng = np.random.default_rng(seed)
    out = []
    base = dict(source_id=row["source_id"], times_dist_deg=row.get("times_dist_deg", 0.0))
    for mode in ("full", "base"):
        lc, pmain = make_lc(row, t_all, rng, keep_lsp=(mode == "full"), tau_fac=tau_fac)
        if "g" not in lc:
            return out
        r = ge.run_pipeline(lc)
        f, Pd, Ad = ge.lsp_dominant(r)
        out.append(dict(base, mode=mode, A_inj=0.0, P_inj=np.nan, P_main=pmain, published=r["published"],
                        lsp=f, P_dom=Pd, A_dom=Ad, rec=False, n_g=len(lc["g"][0])))
    T = t_all.max() - t_all.min()
    for _ in range(nrep):
        for A in A_GRID:
            Pi = float(np.clip(pmain * 10 ** rng.normal(np.log10(9.0), 0.12), 150, 1800))
            lc, _ = make_lc(row, t_all, rng, inj=(Pi, A, rng.uniform(0, 2 * np.pi)), tau_fac=tau_fac)
            r = ge.run_pipeline(lc)
            f, Pd, Ad = ge.lsp_dominant(r)
            rec = bool(f and ge.periods_match(Pd, Pi, T, T))
            # was the injected period found at all (dominant or not)?
            found = bool(r["published"] and any(ge.periods_match(p, Pi, T, T) for p in r["periods"]))
            out.append(dict(base, mode="inj", A_inj=A, P_inj=Pi, P_main=pmain, published=r["published"],
                            lsp=f, P_dom=Pd, A_dom=Ad, rec=rec, found=found, n_g=len(lc["g"][0])))
    return out


def main():
    global RATIO_RP, RATIO_BP
    hosts = pd.read_parquet(sys.argv[1])
    tdir = Path(sys.argv[2])
    outf = Path(sys.argv[3])
    tau_fac = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    nrep = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    # band amplitude ratios of the catalogue LSP components (dominant, Eq. 10)
    rr, rb = [], []
    for _, row in hosts.iterrows():
        m, P, Ag, lsp_like = host_model(row)
        for k in range(3):
            if lsp_like[k] and Ag[k] > 0.01:
                rr.append(m["rp"][1][2 * k] / Ag[k])
                rb.append(m["bp"][1][2 * k] / Ag[k])
    if len(rr) > 20:
        RATIO_RP, RATIO_BP = float(np.nanmedian(rr)), float(np.nanmedian(rb))
    print(f"band ratios RP/G={RATIO_RP:.2f} BP/G={RATIO_BP:.2f} (n={len(rr)})", flush=True)
    # sky positions of every star with downloaded times (pool for borrowing)
    pos = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet", columns=["source_id", "ra", "dec"])
    have = {int(f.stem) for f in tdir.glob("*.npy")}
    pool = pos[pos.source_id.isin(have)].reset_index(drop=True)
    pool = pool[[len(np.load(tdir / f"{s}.npy")) >= 20 for s in pool.source_id]].reset_index(drop=True)

    def unit(ra, dec):
        ra, dec = np.radians(ra), np.radians(dec)
        return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])

    U = unit(pool.ra.to_numpy(), pool.dec.to_numpy())
    hosts = hosts.merge(pos, on="source_id", how="left")
    jobs = []
    for i, (_, row) in enumerate(hosts.iterrows()):
        sid = int(row["source_id"])
        force = bool(int(__import__("os").environ.get("FORCE_BORROW", 0)))   # validation run
        if sid in have and not force and len(np.load(tdir / f"{sid}.npy")) >= 20:
            src, dist = sid, 0.0
        else:
            c = U @ unit(np.array([row["ra"]]), np.array([row["dec"]]))[0]
            c[pool.source_id.to_numpy() == sid] = -2.0
            j = int(np.argmax(c))
            src, dist = int(pool.source_id[j]), float(np.degrees(np.arccos(min(c[j], 1.0))))
        d = row.to_dict()
        d["times_from"], d["times_dist_deg"] = src, dist
        jobs.append((d, np.load(tdir / f"{src}.npy"), nrep, tau_fac, 1000 + i))
    print(f"{len(jobs)} hosts", flush=True)
    rows = []
    with Pool(int(__import__("os").environ.get("NPROC", 4))) as pool:
        for k, r in enumerate(pool.imap_unordered(one_host, jobs, chunksize=4)):
            rows += r
            if k % 100 == 0:
                print(k, flush=True)
    pd.DataFrame(rows).to_csv(outf, index=False)
    print("wrote", outf, len(rows))


if __name__ == "__main__":
    main()
