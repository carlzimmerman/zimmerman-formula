#!/usr/bin/env python3
"""HEQ4 extra, no vote: does a limit that follows the expansion rate keep the push off for the first unevenness? Spectrum of HEQ3's heq3_early.py; radiation counted here.
And the pull at which the push lets go at the redshifts where discs are seen. python3 -B heq4_early.py -> heq4_early.out.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import contextlib
import io
import os
import re
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "..", "HEQ3_push_that_ends_itself", "heq3_early.py")).read()
ns = {"__file__": os.path.join(HERE, "x.py"), "__name__": "heq3"}
exec(compile(src.split('\npE = lambda')[0], "heq3_early", "exec"), ns)  # definitions only: spectrum, growth, pull
OM, A0 = ns["OM"], ns["A0"]
OR = 4.18e-5 / ns["H"] ** 2
E = lambda z: np.sqrt(OM * (1 + z) ** 3 + OR * (1 + z) ** 4 + 1 - OM - OR)
OUT = []


def P(s=""):
    OUT.append(str(s))
    print(s)


def pull(z):
    """matter-age growth of heq3_early, joined to Meszaros growth 1 + 1.5 a/a_eq when radiation counts"""
    ae = OR / OM
    if z < 100:
        return ns["pull"](z)
    a, b = 1 / (1 + z), 1 / 101.
    d = (1 + 1.5 * a / ae) / (1 + 1.5 * b / ae)
    return ns["pull"](100) * d * ((1 + z) / 101) ** 2


P("typical pull of the cold part's own unevenness over the limit D0 a0 at that time (quiet: below 1/3, OPR11's line)")
for y0 in (.13, .08):
    for f, a0 in A0.items():
        D0 = y0 / (1 + y0)
        zz = (0, .5, 1, 2, 3, 5, 10, 30, 100, 300, 1100, 3000)
        h = [pull(z) / a0 / (D0 * E(z)) for z in zz]
        r = [pull(z) / a0 / (D0 * (1 + z) ** .8) for z in zz]
        P(f"y0 {y0} {f}: z " + " ".join(f"{z:g}" for z in zz))
        P("    HUBBLE " + " ".join(f"{x:.2f}" for x in h) + f"   largest {max(h):.2f}: {'QUIET' if max(h) < 1 / 3 else 'NOT QUIET by this line'}")
        P("    RISING " + " ".join(f"{x:.2f}" for x in r) + f"   largest {max(r):.2f}")
P("\npull, in a0, below which the push lets go (law's pull at the let-go radius), HUBBLE and RISING")
for y0 in (.13, .08):
    D0 = y0 / (1 + y0)
    for z in (0, .5, 1, 1.5, 2, 2.5):
        q = [D0 * E(z), D0 * (1 + z) ** .8]
        P(f"y0 {y0} z {z:g}: " + ", ".join(f"{x / (1 - x):.2f}" if x < 1 else "never on the law" for x in q))
open(os.path.join(HERE, "heq4_early.out"), "w").write("\n".join(OUT) + "\n")
