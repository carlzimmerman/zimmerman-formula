#!/usr/bin/env python3
"""OCR1C diagnostic 2 (post hoc): where are the dropped faint stars, and does OCR1's [Fe/H]-gradient step put them near the Sun?
  python3 -B ocr1c_m31.py CEP.csv BIAS.csv      no velocity used. Adopts nothing.
"""
import sys, numpy as np
import ocr1c as X
O = X.O; C, z = X.load(*sys.argv[1:3]); i, d = X.gate_arrays(C); j, d0 = X.gate_arrays(C, "zero"); assert (i == j).all()
ra, dec = np.radians(C["ra"][i]), np.radians(C["dec"][i])
def sep(r0, d0_): r0, d0_ = np.radians(r0), np.radians(d0_); return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0_) + np.cos(dec) * np.cos(d0_) * np.cos(ra - r0), -1, 1)))
m31, m33 = sep(10.68, 41.27) < 3.5, sep(23.46, 30.66) < 1.0
bug = (d < 30) & (d0 > 100)
q = lambda a: "/".join(f"{x:.4g}" for x in np.nanpercentile(a, [5, 50, 95]))
O.say(f"M31 field (3.5 deg) {int(m31.sum())}, M33 field (1 deg) {int(m33.sum())} of {len(i)}")
O.say(f"stars beyond 100 kpc with no metallicity term but inside 30 kpc with the gradient term: {int(bug.sum())}; in the M31 or M33 field {int((bug & (m31 | m33)).sum())}")
O.say(f"  their distance (5/50/95 %): no term {q(d0[bug])} kpc; gradient term {q(d[bug])} kpc")
pos, _, _, N, _ = O.cep_sample(C, quiet=True); O.say(f"OCR1's frozen sample {N}")
Cx = {k: v.copy() for k, v in C.items()}; keep = np.ones(len(z), bool); keep[i[bug]] = False
_, _, _, N2, _ = O.cep_sample({k: v[keep] for k, v in Cx.items()}, quiet=True); O.say(f"  of which such stars: {N - N2}")
