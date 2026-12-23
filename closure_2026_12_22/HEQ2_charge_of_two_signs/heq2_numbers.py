#!/usr/bin/env python3
"""HEQ2: how far a region of share f gathers, with its signs locked together or free to part, and where a halo of share f can rest. No vote.
    python3 -B heq2_numbers.py -> heq2_numbers.out.   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math
import os
import numpy as np

B, Z0, Z1, OUT = 1 / 6.41, 1100., 1., []
C = 1 - B


def P(s):
    OUT.append(s)
    print(s)


def locked(f):
    """ordinary and cold unevenness pulling each other; the push takes f^2 off the cold part's pull on itself"""
    return np.array([[B, C], [B, C * (1 - f * f)]])


def loose(f):
    """the same with the two signs free: each sign is pulled by the other sign twice and not at all by its own"""
    return np.array([[B, C * (1 + f) / 2, C * (1 - f) / 2], [B, 0, C * (1 - f)], [B, C * (1 + f), 0]])


def gain(M):
    """fastest mode: size gain in the matter age, unevenness going as t^p"""
    lam = max(np.linalg.eigvals(M).real)
    p = (-1 / 3 + math.sqrt(1 / 9 + 8 / 3 * lam)) / 2
    return ((1 + Z0) / (1 + Z1)) ** (1.5 * p)


g0 = gain(locked(0))
assert abs(g0 - 550.5) < .1 and abs(gain(loose(0)) - g0) < 1e-6 and abs(gain(loose(1)) - gain(locked(1))) < 1e-6
P("share f | gain from redshift 1100 to 1, matter age: signs locked, behind by | signs free, behind by | a halo of this share rests only above, a0 | m/s^2 canonical / alt")
for f in (.1, .3, .5, .7, .9, .95, .99, .995, 1.):
    a, b, q = gain(locked(f)), gain(loose(f)), 1 / f - f
    P(f"{f:.3f} | {a:4.0f} {g0 / a:5.2f} | {b:4.0f} {g0 / b:5.2f} | {q:5.2f} | {q * 9.3603e-11:.2e} / {q * 1.1312e-10:.2e}")
g = .1
for f in (.95, .99, .995, .999):
    gb = g - g / (f * (f + g))
    P(f"at a pull of 0.1 a0 a halo of share {f:g} needs {gb / (g * g / (1 + g)):.2f} times the ordinary pull that the law says")
for n in (2, 5, 10, 100):
    P(f"{n} pieces with signs drawn at random: typical share {1 / math.sqrt(n):.2f}; all alike with chance {2. ** (1 - n):.1e}")
P("ordinary matter is 1/6.41 of the whole; radiation and dark energy left out; fastest mode only (if ordinary matter starts smooth the shortfalls are larger)")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heq2_numbers.out"), "w").write("\n".join(OUT) + "\n")
