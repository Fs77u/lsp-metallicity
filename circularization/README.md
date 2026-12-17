# Tidal circularization vs metallicity (Gaia DR4)

Does the period below which main-sequence binaries are circular (Pcut) depend on
metallicity at fixed Teff?  Pre-registered in `docs/preregistration.md` before the data
were downloaded.

* `scripts/00_model_prediction.py` – envelope models -> predicted slope (needs the MESA
  tables: `python theory/scripts/fetch_mesa_tables.py`)
* `scripts/01_fetch_gaia.py` – Gaia DR4 orbits + GSP-Spec/XGBoost/GSP-Phot parameters
* `scripts/circ.py` – frozen selection and cut-off model
* `scripts/sim_rv.py`, `scripts/03_injection.py` – measurement-bias simulation
* `data/` – downloaded tables (not committed)
