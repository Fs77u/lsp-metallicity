"""Download MESA r12778 from SourceForge and cache the opacity/EOS tables we need.

    python theory/scripts/fetch_mesa_tables.py [--zip PATH]

Writes kap.npz and eos.npz to $LSP_MESA_CACHE (default ~/.cache/lsp_mesa).
The MESA data are LGPL; they are not committed to this repository.
"""
from __future__ import annotations

import argparse
import io
import lzma
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lsptheory import microphys as mp  # noqa: E402

URL = "https://sourceforge.net/projects/mesa/files/releases/mesa-r12778.zip/download"


def zstr(z):
    return {0.0: "0.0"}.get(z, f"{z:g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", default=str(mp.CACHE / "mesa-r12778.zip"))
    a = ap.parse_args()
    mp.CACHE.mkdir(parents=True, exist_ok=True)
    zp = Path(a.zip)
    if not zp.exists():
        subprocess.run(["curl", "-sL", "-o", str(zp), URL], check=True)
    zf = zipfile.ZipFile(zp)

    def members(name):
        raw = zf.read(f"mesa-r12778/{name}")
        return tarfile.open(fileobj=io.BytesIO(lzma.decompress(raw)))

    tmp = mp.CACHE / "tmp"
    tmp.mkdir(exist_ok=True)
    kap = {}
    with members("kap/kap_data.tar.xz") as t:
        for i, z in enumerate(mp.KAP_Z):
            for kind, pre in (("hi", "gs98"), ("lo", "lowT_fa05_gs98")):
                fn = f"kap_data/{pre}_z{zstr(z)}_x0.7.data"
                t.extract(fn, tmp)
                lT, lR, lk = mp.parse_kap_table(tmp / fn)
                kap[f"{kind}_T"], kap[f"{kind}_R"], kap[f"{kind}_k_{i}"] = lT, lR, lk
    np.savez_compressed(mp.CACHE / "kap.npz", **kap)
    eos = {}
    with members("eos/eosDT_data.tar.xz") as t:
        for tag, fn in (("z0x6", "00z60x"), ("z0x8", "00z80x"), ("z2x6", "02z60x"), ("z2x8", "02z80x")):
            path = f"eosDT_data/mesa-no-rad-eosDT_{fn}.data"
            t.extract(path, tmp)
            lT, lQ, cols = mp.parse_eos_table(tmp / path)
            eos["logT"], eos["logQ"] = lT, lQ
            for c in mp.EOS.COLS:
                eos[f"{tag}_{c}"] = cols[c]
    np.savez_compressed(mp.CACHE / "eos.npz", **eos)
    print("wrote", mp.CACHE / "kap.npz", mp.CACHE / "eos.npz")


if __name__ == "__main__":
    main()
