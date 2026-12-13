#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): the label force masquerading as the multi-stream force.

At a coincident pair (two labels, one radius) the continuation's position-only force gives
the same acceleration to both shells, while the frozen label force uses each shell's own
Lagrangian enclosed charge MX_i and differs. The rank force must be invariant to
<= 1e-12 and the label force must differ by >= 1e-6; the label twin is rejected.
Exit 1 when caught on both footings.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "fable52_push", "COL1_clock_collapse"))
import col1_lib as L  # noqa: E402

KD1 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "KD1_unpinned_kq_dust", "kd1.json")))
caught = 0
for ft in ("canonical", "alt"):
    s = KD1["footings"][ft]["setting"]; cos = L.Cosmo(s["h"], s["omega_d"], s["omega_b"])
    a0 = L.a0_of(ft); Mb = 1e9; nb0 = cos.nbar0
    XM = (Mb / ((4 * math.pi / 3) * nb0)) ** (1 / 3)
    X = np.logspace(math.log10(0.03 * XM), math.log10(15 * XM), 2400)
    MX = (4 * math.pi / 3) * nb0 * X ** 3
    d = np.minimum(11.3 * Mb / MX, 0.3)
    r = X / 11.0 * (1 - d / 3)
    k = 1800                               # an outer pair where the charge sector dominates
                                           # the point-baryon term (the label force's difference
                                           # is then visible at the >= 1e-6 level)
    r[k + 1] = r[k]                        # coincident pair, different labels
    o = np.argsort(r); cum = np.cumsum(np.diff(np.concatenate([[0.0], MX]))[o])
    # rank enclosed charge at each shell's position (the device's own convention)
    Qr = np.empty_like(r)
    j = np.searchsorted(r[o], r, side="right") - 1
    Qr = cum[np.clip(j, 0, len(r) - 1)]
    nbar = nb0 * 11.0 ** 3                 # the z_i = 10 background density (a = 1/11)
    G = L.G; EPS = 1.0

    def acc(MXs):
        mp = MXs - (4 * math.pi / 3) * nbar * r ** 3
        y = np.clip(G * mp / r ** 2, -0.999999 * a0, 0.999999 * a0)
        U = a0 * y / (a0 - np.abs(y))
        return -G * Mb * r / (r * r + EPS * EPS) ** 1.5 - G * MXs / r ** 2 + U

    al = acc(MX); ar = acc(Qr)
    dl = abs(al[k + 1] - al[k]) / max(abs(al[k]), abs(al[k + 1]), 1e-30)
    dr = abs(ar[k + 1] - ar[k]) / max(abs(ar[k]), abs(ar[k + 1]), 1e-30)
    ok = (dl >= 1e-6) and (dr <= 1e-12)
    caught += 1 if ok else 0
    print(f"T3 {ft:9s}: coincident pair at r = {r[k]:.3f} kpc; label-force pair difference = "
          f"{dl:.3e} (>= 1e-6 required); rank-force pair difference = {dr:.3e} (<= 1e-12 "
          f"required) -> {'CAUGHT' if ok else 'NOT CAUGHT'}")
print(f"T3 label-force twin: {'FAILED AS REQUIRED' if caught == 2 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if caught == 2 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
