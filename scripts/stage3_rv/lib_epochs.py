"""Helpers: read DataLink zips, evaluate DR4 LPV Fourier models."""
import io
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

RAW = Path("/home/user/work/rv/raw")


def read_zips(prefix):
    out = []
    for f in sorted(RAW.glob(f"{prefix}_*.zip")):
        with zipfile.ZipFile(f) as z:
            for n in z.namelist():
                out.append(pd.read_csv(io.BytesIO(z.read(n))))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def arr(v):
    return np.array(str(v).strip("[]()").replace(",", " ").split(), float)


def model(t, t0, freqs, amps, phases, conv="cos", sign=+1):
    """sum_k A_k cos(2 pi f_k (t - t0) + sign*phi_k)  (or sin)."""
    t = np.asarray(t, float)[:, None]
    arg = 2 * np.pi * np.asarray(freqs)[None, :] * (t - t0) + sign * np.asarray(phases)[None, :]
    f = np.cos if conv == "cos" else np.sin
    return (np.asarray(amps)[None, :] * f(arg)).sum(1)
