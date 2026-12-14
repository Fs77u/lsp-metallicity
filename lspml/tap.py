"""Thin wrapper around the Gaia ESA archive TAP service."""
from __future__ import annotations

import io
import time
from pathlib import Path

import pyvo
import requests
from astropy.io.votable import parse_single_table

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap"


def service(url: str = GAIA_TAP) -> pyvo.dal.TAPService:
    return pyvo.dal.TAPService(url)


def run(adql: str, out: Path | None = None, sync: bool = False, url: str = GAIA_TAP):
    """Run an ADQL query (async by default) and return an astropy Table.

    If `out` is given, the result is also written there (format from suffix,
    .parquet via pandas, otherwise astropy's writer).
    """
    svc = service(url)
    t0 = time.time()
    if sync:
        tab = svc.run_sync(adql).to_table()
    else:
        tab = _run_async(adql, url)
    print(f"[tap] {len(tab)} rows in {time.time() - t0:.1f}s")
    if out is not None:
        out = Path(out)
        out.parent.mkdir(parents=True, exist_ok=True)
        if out.suffix == ".parquet":
            # array-valued columns are kept as lists
            tab.to_pandas().to_parquet(out)
        else:
            tab.write(out, overwrite=True)
        print(f"[tap] wrote {out}")
    return tab


def _get(url, retries=8, **kw):
    """GET with retries: the egress proxy occasionally drops idle connections."""
    for i in range(retries):
        try:
            r = requests.get(url, timeout=kw.pop("timeout", 120), **kw)
            r.raise_for_status()
            return r
        except requests.RequestException:
            if i == retries - 1:
                raise
            time.sleep(min(60, 5 * 2**i))


def _run_async(adql: str, url: str, timeout: float = 3600):
    """UWS async job with polling that survives dropped connections."""
    r = requests.post(f"{url}/async", data=dict(REQUEST="doQuery", LANG="ADQL",
                      FORMAT="votable", PHASE="RUN", QUERY=adql),
                      allow_redirects=False, timeout=120)
    job = r.headers["Location"]
    t0 = time.time()
    while True:
        phase = _get(job + "/phase").text.strip()
        if phase in ("COMPLETED", "ERROR", "ABORTED"):
            break
        if time.time() - t0 > timeout:
            raise TimeoutError(job)
        time.sleep(10)
    if phase != "COMPLETED":
        raise RuntimeError(f"{phase}: " + _get(job + "/error").text[:2000])
    body = _get(job + "/results/result", timeout=1800).content
    return parse_single_table(io.BytesIO(body)).to_table()
