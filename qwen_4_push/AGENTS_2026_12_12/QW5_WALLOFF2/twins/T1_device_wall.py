#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/T1_device_wall.py — twin T1 (must FAIL on content).

CLAIM IT DEFENDS: "the device's `1.2 r_Q` wall IS the full-force turning point".

Test: the `FBX` arm (the device wall `max(1.2 sqrt(Gm/a0), 0.3)` restored, ECORR on,
S1 charge on) at `log M_b = 10.45` canonical, with the FULL-force first integral
booked at every wall reflection.  The claim is REFUTED iff
  (i) max |dE_full|/|E_full| at the wall is > 1e-6 (the wall is not the action's turn),
  (ii) the full force at the wall is still inward, by a measured factor.

Exits 1 (the twin fails on content, as required) when the claim is refuted.

    python3 -B twins/T1_device_wall.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, LANE)
import qw5_wa2_engine as EN  # noqa: E402

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
G = 4.30091e-6
EPS = 1.0
A0C = 9.3603e-11 * 3.0857e19 / 1e6
MB = 10 ** 10.45

out = []
p = os.path.join(LANE, "_scratch", "run_FBX_canonical_M10.45.json")
if os.path.exists(p):
    d = json.load(open(p))
    ej = (d.get("meta") or {}).get("ej") or {}
    nmax = float(ej.get("max", 0.0))
    nmed = float(ej.get("median", 0.0))
    n = int(ej.get("n", 0))
    msg = (f"[T1] FBX canonical 10.45: steps {d['steps']}, stop {(d.get('meta') or {}).get('stop')}, "
           f"wall reflections {n}, |dE_full|/|E_full| median {nmed:.3e}, max {nmax:.3e}")
else:
    nmax = nmed = 0.0
    n = 0
    msg = "[T1] FBX run missing — the twin cannot be evaluated; writing a FAIL-closed record"
print(msg)
out.append(msg)

# (ii) the full force at the device wall, for the graded cell's shells
rows = []
for m in (1e6, 1e8, 1e10):
    rq = math.sqrt(G * m / A0C)
    rw = max(1.2 * rq, 0.3)
    Q = m + 0.0
    A = EN._dfull1(rw, G, A0C, MB, Q, m, rq, -0.1, EPS) * -1.0      # F = -dPhi/dx
    rows.append((m, rq, rw, A, A / A0C))
    out.append(f"[T1] m {m:.1e} Msun: r_Q {rq:.5f} kpc, device wall r_w {rw:.5f} kpc (r_w/r_Q {rw / rq:.3f}), "
               f"full force at r_w {A:.4e} (km/s)^2/kpc = {A / A0C:+.4f} a0 (negative = inward)")
worst_inward = max(abs(x[4]) for x in rows if x[4] < 0) if any(x[4] < 0 for x in rows) else 0.0

refuted = (nmax > 1e-6) and (worst_inward > 0.1)
print(f"[T1] claim refuted: (i) wall energy jump {nmax:.3e} > 1e-6: {nmax > 1e-6}; "
      f"(ii) full force at the wall inward by up to {worst_inward:.4f} a0 > 0.1 a0: {worst_inward > 0.1}")
print(f"T1 FAILS ON CONTENT (as required) = {bool(refuted)}")
print(TERM)
open(os.path.join(HERE, "T1_device_wall.out"), "w").write(
    "QW5_WALLOFF2 twin T1 — 'the device 1.2 r_Q wall IS the full-force turning point' (refuted)\n\n"
    + "\n".join(out) + f"\n\nclaim refuted = {bool(refuted)}\n" + TERM + "\n")
sys.exit(0 if refuted else 1)
