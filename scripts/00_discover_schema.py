"""Step 0: record the Gaia DR4 table schemas this analysis depends on.

DR4 was released on 2026-12-02 and its column names are not pinned down in
this repository yet, so the first run writes them to results/schema/ and the
later steps read the column names from there.

Usage:  python scripts/00_discover_schema.py
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lspml.tap import run  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results" / "schema"
TABLES = [
    "gaiadr4.vari_long_period_variable",
    "gaiadr4.ap_rvs",          # GSP-Spec (DR4 splits DR3's astrophysical_parameters)
    "gaiadr4.ap_xp",           # GSP-Phot
    "gaiadr4.gaia_source",
    "gaiadr4.vari_summary",
]


def main():
    # list DR4 tables (names may differ from DR3)
    run("SELECT table_name, description FROM tap_schema.tables "
        "WHERE schema_name = 'gaiadr4'", OUT / "gaiadr4_tables.csv", sync=True)
    for t in TABLES:
        short = t.split(".")[1]
        run("SELECT column_name, datatype, arraysize, unit, description "
            f"FROM tap_schema.columns WHERE table_name = '{t}'",
            OUT / f"{short}_columns.csv", sync=True)
    run("SELECT TOP 5 * FROM gaiadr4.vari_long_period_variable "
        "WHERE score_lpv >= 3", OUT / "vari_long_period_variable_sample.ecsv",
        sync=True)


if __name__ == "__main__":
    main()
