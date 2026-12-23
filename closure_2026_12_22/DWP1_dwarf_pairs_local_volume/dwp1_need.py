#!/usr/bin/env python3
"""DWP1: how many such links give an even chance at 3 errors (stronger direction / both directions), by straight lines in log N between the runs' values."""
import json, math, os; H = os.path.dirname(os.path.abspath(__file__))
for f in ("canonical", "alt"):
    J = {1: json.load(open(f"{H}/runs/{f}_main_1.json"))["P"], **{int(k): v for k, v in json.load(open(f"{H}/runs/{f}_more_1.json"))["P"].items()}}
    for x, y in (("L0", "H"), ("L1", "H"), ("L1", "B")):
        o = []
        for g in (max, min):
            q = [(33 * c, g(J[c][f"{x} over {y}"]["P3"], J[c][f"{y} over {x}"]["P3"])) for c in sorted(J)]
            o.append(next(round(math.exp(math.log(a) + (0.5 - p) / (r - p) * (math.log(b) - math.log(a)))) for (a, p), (b, r) in zip(q, q[1:]) if p < 0.5 <= r))
        print(f"[{f}] {x} and {y}: {o[0]} links in the stronger direction, {o[1]} in both")
