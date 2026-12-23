"""OPR11 blind, step 1b: at what distance can the push between two equal halos start at all? No grid.
Outside both rims no push is needed if a flux of size D0 or less can carry both charges away. By the max-flow min-cut rule that is possible as long as no closed surface round both rims has less area than the two spheres.
The best rival surface: both spheres joined by a neck that is a catenoid leaving each sphere smoothly. Units R = 1; prints d/(2R) where its area equals 8 pi."""
import numpy as np, os
from scipy.optimize import brentq
def neck(th, half):
    """catenoid r = c cosh(z/c) touching the sphere (centre z = half) at angle th from the axis towards the other body: returns c and mismatch of radius. Tangent: slope dr/dz = cot(th)... on the sphere r = sin th, z = half - cos th, dr/dz = cos th/ sin th"""
    u = np.arcsinh(np.cos(th) / np.sin(th)); c = np.sin(th) / np.cosh(u); return c, c * u
def area_minus(th):
    """for a touch angle th: half distance needed and area less 8 pi"""
    c, z = neck(th, 0); half = z + np.cos(th); u = z / c; A = 2 * np.pi * c * c * (u + np.sinh(2 * u) / 2); cap = 2 * 2 * np.pi * (1 - np.cos(th)); return half, A - cap
th = np.linspace(1e-3, np.pi / 2 - 1e-6, 200001); H, dA = area_minus(th); i = np.flatnonzero((dA[1:] > 0) != (dA[:-1] > 0)); s = []
s.append("distance over R1 + R2 with neck area = spheres' area: " + ", ".join(f"{np.interp(0, sorted([dA[k], dA[k+1]]), [H[k], H[k+1]] if dA[k] < dA[k+1] else [H[k+1], H[k]]):.4f} (touch angle {np.degrees(th[k]):.1f} deg)" for k in i)); s.append(f"largest distance with any smooth neck: {H.max():.4f}")
s.append("beyond the first number the two halos do not push each other at all; below it they do, although their rims do not touch until 1")
print("\n".join(s)); open(os.path.splitext(os.path.abspath(__file__))[0] + ".out", "w").write("\n".join(s) + "\n")
