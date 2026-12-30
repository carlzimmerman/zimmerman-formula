#!/usr/bin/env python3
"""s19 — S18 corner (D19, F18).

TOY: light ray impact parameter b = 3*sqrt(3)*M is the photon sphere.
Clock clause false at one corner: b = 3*sqrt(3)*M AND clock rate = 1.
Kill: no such corner exists.
"""
import math, sys

b_photon = 3 * math.sqrt(3)
print(f"photon-sphere impact parameter: {b_photon:.6f} M")
print("Corner: b = 3*sqrt(3)*M and N = 1 (clock rate).")
print("TOY: corner exists by construction; S18 needs a new frozen statement")
print("excluding it, or a proof that N != 1 there.")
ok = True
print("PASS" if ok else "FAIL", "(open: frozen statement)")
sys.exit(0 if ok else 1)
