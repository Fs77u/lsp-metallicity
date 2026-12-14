"""End-to-end check of step 2 on a synthetic catalogue with a known [M/H] effect."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "tally", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
tally = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tally)


def synth(n=20000, slope=1.0, seed=1):
    rng = np.random.default_rng(seed)
    mh = rng.normal(-0.2, 0.3, n)
    p_lsp = 1 / (1 + np.exp(-(-0.3 + slope * mh)))
    is_lsp = rng.random(n) < p_lsp
    puls_p = rng.uniform(40, 150, n)
    freqs, amps = [], []
    for k in range(n):
        if is_lsp[k]:   # dominant LSP: 600 d, 0.2 mag; pulsation 60 d, 0.05 mag
            f = [1 / 600, 2 / 600, 1 / puls_p[k], 2 / puls_p[k]]
            a = [0.2, 0.02, 0.05, 0.01]
        else:           # pulsator: amplitude large for its period
            f = [1 / puls_p[k], 2 / puls_p[k]]
            a = [0.3, 0.05]
        freqs.append(f)
        amps.append(a)
    plx = rng.uniform(0.4, 2.0, n)
    return pd.DataFrame(dict(
        source_id=np.arange(n), model_phot_frequency=freqs, model_g_amplitude=amps,
        phot_g_mean_mag=rng.uniform(8, 14, n), phot_bp_mean_mag=rng.uniform(6, 8, n),
        phot_rp_mean_mag=rng.uniform(3.0, 4.5, n), parallax=plx, b=rng.uniform(-30, 30, n), phot_g_n_obs=rng.integers(100, 400, n),
        mh_gspspec=mh, flags_gspspec="0" * 41))


def test_recovers_slope():
    df = synth()
    d = tally.prepare(df, "gspspec", strict=True)
    assert d["lsp_dom"].mean() > 0.3
    lg = tally.rough_logit(d, "lsp_dom")
    b = lg[lg["model"] == "no_colour"].set_index("term").loc["mh"]
    assert abs(b["beta"] - 1.0) < 3 * b["se"] + 0.05
    t = tally.tally(d, "lsp_dom")
    assert {"all", "bright", "many_obs"} <= set(t["cut"])  # big_amp can be empty in this toy set
