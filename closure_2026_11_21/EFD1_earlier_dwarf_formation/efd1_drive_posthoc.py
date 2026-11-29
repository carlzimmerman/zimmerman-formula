#!/usr/bin/env python3
"""EFD1 AMENDMENTS.md A2 (POST HOC, reported only): run amplitude A2 of part A with the frozen run list, inside the frozen
9,000 s part-A budget, using efd1_drive.py's own job / amplitude functions (its definitions executed unchanged; its
top-level schedule is not run).   caffeinate -i python3 -s -E -B efd1_drive_posthoc.py
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, time
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "efd1_drive.py")).read()
g = {"__file__": os.path.join(HERE, "efd1_drive.py"), "__name__": "efd1_drive_defs"}
exec(compile(src[:src.index("T0 = time.time(); ok = True")], "efd1_drive.py", "exec"), g)
T0 = time.time(); ok = g["amplitude"]("A2")
g["status"](f"POSTHOC A2 DONE (ok={ok}) wall {time.time() - T0:.0f} s")
with open(g["LOG"], "a") as L: L.write(f"[driver posthoc] A2 DONE ok={ok} wall {time.time() - T0:.0f} s, part-A jobs total {g['tot']():.0f} s\n")
