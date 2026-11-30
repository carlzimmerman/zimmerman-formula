#!/usr/bin/env python3
"""NEON09 POST HOC (AMENDMENTS A2): where KA7a's error sits. Imports the graded script's functions without running its
loop; N = 96 and 128, canonical; max relative error of the FFT baryon field against analytic g_N, overall and with the
points within 0.5 r_M of the centre or within 2 b_MN of the plane excluded. Adopts nothing."""
import json, math, sys, types
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
src = (HERE / 'neon09_disc.py').read_text()
src = src.split('RUN = {}')[0]
mod = types.ModuleType('d'); mod.__file__ = str(HERE / 'neon09_disc.py'); exec(compile(src, 'neon09_disc.py', 'exec'), mod.__dict__)
res = {}
for N in (96, 128):
    rMk = math.sqrt(mod.G * 10**10.45 * mod.MSUN / mod.A0['canonical']) / mod.KPC
    a, b = 3.0 / rMk, 1.5 / rMk
    rb, c, h = mod.grid_density(mod.f_rhob, N, 16.0, a, b, 7.5)
    X3, Y3, Z3 = np.meshgrid(c, c, c, indexing='ij'); r3 = np.sqrt(X3**2 + Y3**2 + Z3**2)
    ev = (r3 >= 2 * h) & (r3 <= 4.0)
    gNa = np.stack(mod.f_gN(X3, Y3, Z3, a, b)); gb = mod.field(mod.potential(rb, h, 0.0), h)
    rel = np.sqrt(((gb - gNa)**2).sum(0)) / np.sqrt((gNa**2).sum(0))
    i = np.argmax(np.where(ev, rel, -1)); loc = [float(X3.flat[i]), float(Y3.flat[i]), float(Z3.flat[i])]
    ev2 = ev & (r3 >= 0.5); ev3 = ev & (np.abs(Z3) >= 2 * b)
    res[N] = dict(max_all=float(rel[ev].max()), at=loc, max_r_ge_0p5=float(rel[ev2].max()), max_off_plane=float(rel[ev3].max()),
                  p99=float(np.percentile(rel[ev], 99)), median=float(np.median(rel[ev])))
    print(N, json.dumps(res[N]), flush=True)
(HERE / 'neon09_disc_posthoc.json').write_text(json.dumps(res, indent=1))
