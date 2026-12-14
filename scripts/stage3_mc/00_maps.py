"""Stage 3 / step 0: all red giants (denominator) from the OGLE-III VI photometric maps
(Udalski+2008), and the cross-match LPV catalogue -> map (field + DB number).
Keeps stars with I < 16.6 and V-I > 0.6. Output: OUT/maps_rg_{g}.csv.gz"""
import bz2
from common import *

COLS = ["dbno", "ra", "dec", "x", "y", "V", "VI", "I", "NgV", "NbV", "sV", "NgI", "NbI", "sI"]


def read_map(f):
    with bz2.open(f, "rt") as fh:
        rows = []
        for line in fh:
            p = line.split()
            if len(p) != 14:
                continue
            I = float(p[7]); vi = float(p[6])
            if I < 16.6 and 0.6 < vi < 9.9:
                rows.append(p)
    d = pd.DataFrame(rows, columns=COLS)
    for c in COLS:
        if c not in ("ra", "dec"):
            d[c] = pd.to_numeric(d[c])
    return d


for g in ("smc", "lmc"):
    out = []
    for f in sorted((DATA / "maps" / g).glob("*.map.bz2")):
        d = read_map(f)
        d["field"] = f.name.split(".map")[0].upper()
        out.append(d)
    M = pd.concat(out, ignore_index=True)
    M["galaxy"] = g
    M["MI"] = M.I - DM[g] - AI[g]
    M.to_csv(OUT / f"maps_rg_{g}.csv.gz", index=False)
    print(g, len(M))
