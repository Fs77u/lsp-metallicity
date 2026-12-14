"""Thin wrapper around the Gaia ESA archive TAP service."""
from __future__ import annotations

import time
from pathlib import Path

import pyvo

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
        job = svc.submit_job(adql, maxrec=None)
        job.run()
        job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=3600)
        job.raise_if_error()
        tab = job.fetch_result().to_table()
        try:
            job.delete()
        except Exception:
            pass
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
