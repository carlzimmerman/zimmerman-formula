#!/usr/bin/env python3
"""EFT2: what the Tully 2015 table-3 columns are, measured from the files (the VizieR notes G2, G4, G7, (2) are not in the
file headers, and the ReadMe page could not be read in this session). No residual is formed.
Usage (repo root): python3 -B <this> <t15_table3.tsv> <t15_table5.tsv>   -> prints; saved as t15_column_check.out"""
import sys, math
from collections import defaultdict
import numpy as np
def read_tsv(path):
    rows = []; hdr = None; skip = 0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip(): continue
        tok = [t.strip() for t in line.rstrip("\n").split("\t")]
        if hdr is None: hdr = tok; skip = 2; continue
        if skip: skip -= 1; continue
        rows.append(dict(zip(hdr, tok)))
    return rows
f = lambda s: float(s) if s.strip() not in ("",) else float("nan")
t3 = read_tsv(sys.argv[1]); t5 = read_tsv(sys.argv[2])
V = np.array([f(r["<Vcmba>"]) for r in t3]); DM = np.array([f(r["DM"]) for r in t3]); D = 10 ** (DM / 5 - 5)
LK = np.array([f(r["logLK"]) for r in t3]); M = np.array([f(r["Mlum"]) for r in t3]); CF = np.array([f(r["CF"]) for r in t3])
m = V > 1000
print(f"nests {len(t3)}; DM-distance <= 150 Mpc (as tabulated): {int(np.sum(D <= 150))}")
print(f"G4, DM: <Vcmba> / D(DM) median {np.median(V[m] / D[m]):.3f} km/s/Mpc, scatter {np.std(np.log10(V[m] / D[m])):.5f} dex -> DM is <Vcmba> / 100 (velocity-based, H0 = 100)")
for lo, hi in ((0, 3000), (3000, 6000), (6000, 10000), (10000, 24000)):
    s = (V >= lo) & (V < hi); print(f"G7, CF by velocity {lo}-{hi} km/s: n {s.sum()}, median CF {np.median(CF[s]):.2f}")
ok = np.isfinite(M) & (M > 0); p = np.polyfit(LK[ok], np.log10(M[ok]), 1); r = np.log10(M[ok]) - np.polyval(p, LK[ok])
print(f"(2), Mlum: log Mlum = {p[1]:.3f} + {p[0]:.3f} logLK, residual sd {r.std():.4f} dex -> a power law of the group luminosity")
S = defaultdict(float)
for row in t5:
    li = f(row["logLKi"])
    if li == li: S[row["Nest"].strip()] += 10 ** li
d = []; c = []
for row in t3:
    n = row["Nest"].strip()
    if n in S: d.append(f(row["logLK"]) - math.log10(S[n])); c.append(math.log10(f(row["CF"])))
d = np.array(d); c = np.array(c)
print(f"G2, logLK: logLK - log(sum of members' logLKi) median {np.median(d):+.3f}; log CF median {np.median(c):+.3f}; "
      f"median |difference| {np.median(np.abs(d - c)):.4f} dex -> logLK includes the completeness factor CF")
