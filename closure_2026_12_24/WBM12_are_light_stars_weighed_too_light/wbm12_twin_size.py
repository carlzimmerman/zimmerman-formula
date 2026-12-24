#!/usr/bin/env python3
"""WBM12, afterwards: a hidden second star of mass ratio q in one star of a pair of like stars: too red by how much, too heavy by how much, wobble of the common light (share of the orbit's size).   python3 -B wbm12_twin_size.py"""
from wbm12_lib import *
tr = track(); g = np.linspace(1, 11.1, 2001); MG_of = lambda m: np.interp(-np.log(m), -np.log(mass(g)), g)
for M0 in (5., 6.5, 8.):
    for q in (1., .9, .75, .6, .45):
        m = mass(M0); M2 = MG_of(q * m); tot = -2.5 * np.log10(10 ** (-.4 * M0) + 10 ** (-.4 * M2)); c = blend(M0, tr(M0), M2, tr(M2)); f = 10 ** (-.4 * (M2 - M0)); r = (1 + q) * m / mass(tot); print("MG %.1f q %.2f: too red by %.3f, mass %.2f times ours, ln speed of the pair +%.2f if one star is double, +%.2f if both; wobble %.2f" % (M0, q, c - tr(tot), r, .5 * np.log((1 + r) / 2), .5 * np.log(r), q / (1 + q) - f / (1 + f)))
