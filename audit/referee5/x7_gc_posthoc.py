"""EXPLORATORY (after T7): the pre-registered T7(a) model is quasi-separated (all A_puls=0 stars are LSP stars).
Well-posed variants: stars with A_puls>0 only, with and without log A_puls. Usage: python x7_gc_posthoc.py GC_MEMBERS.csv LPV_CACHE OUT.json"""
import json, sys, runpy
from pathlib import Path
import numpy as np
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2], "/tmp/_t7_scratch.json"] + sys.argv[3:]
g = runpy.run_path(str(Path(__file__).resolve().parent / "t7_gc.py"))
d, est = g["d"], g["est"]
pos = d[d.Ap > 0]
out = {"A_puls>0, no covariate": est(pos), "A_puls>0, + log A_puls": est(pos, ("lap",)),
       "all, + log A_puls (A_puls=0 set to 0.003, no indicator)": est(d, ("lap",)),
       "LSP fraction among A_puls=0 stars": float(d[d.Ap == 0].lsp.mean()),
       "A_puls=0 share by [Fe/H] (<-1.5, -1.5..-1, >-1)": [float((d[d.feh < -1.5].Ap == 0).mean()), float((d[(d.feh >= -1.5) & (d.feh < -1)].Ap == 0).mean()), float((d[d.feh >= -1].Ap == 0).mean())]}
Path(sys.argv[4]).write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
