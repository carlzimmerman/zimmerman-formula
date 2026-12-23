"""ALS1: is the law's scale the same in all directions? Same discs, map distances and clean-up as RFS1. Model: log10 a0 = m + d . n + q y, n = direction of the disc (J2000 axes), y = crowding. a0 goes up by a factor 10^(d . n)."""
import os, sys; ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(ME, "..", "RFS1_speed_through_the_cosmos")); from rfs1_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT.clear(); GX = S.GX
def gal(l, b): l, b = np.radians(l), np.radians(b); return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]) @ GX   # J2000 vector of a galactic direction
def togal(v): g = GX @ v; return np.degrees(np.arctan2(g[1], g[0])) % 360, np.degrees(np.arcsin(g[2] / np.linalg.norm(g)))
CLAIM = {"Zhou 2017, halves of the sky 0.37 +- 0.04": (gal(175.5, -6.5), .37), "Chang 2018, dipole 0.25 +- 0.04": (gal(171.3, -15.4), .25)}
def patches(u, rng, size=20.):
    """sky cut into patches of about `size` degrees, by nearest of evenly spread points turned at random"""
    n = int(41253 / size ** 2); i = np.arange(n) + .5; ph = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** .5) * i; P = np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1); Z = np.linalg.qr(rng.normal(size=(3, 3)))[0]; return np.unique(cKDTree(P @ Z).query(u)[1], return_inverse=True)[1].ravel()
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
