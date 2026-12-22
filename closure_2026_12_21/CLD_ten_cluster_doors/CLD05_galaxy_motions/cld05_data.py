"""CLD05: velocities of galaxies around the targets of cld05_pred.npz. Imported by cld05_main.py (data) and cld05_e2e.py (which uses only depth and coverage, never velocities).
cells: canonical|0.672, canonical|0.686, alt|..., lcdm|...; aperture 0.1 to 1 R200c of that cell's own prediction; the record's distances for form B, its own (flat, 0.3) for standard cosmology."""
import math, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cld05_lib as E
C = E.CKMS; MPCKM = 3.0857e19; _z = np.linspace(0, 0.6, 2401); _c = np.r_[0, np.cumsum(0.5 * (1 / np.sqrt(.3 * (1 + _z[1:]) ** 3 + .7) + 1 / np.sqrt(.3 * (1 + _z[:-1]) ** 3 + .7)) * np.diff(_z))] * C / 70.0
def DA7(z): return np.interp(z, _z, _c) / (1 + np.asarray(z))          # Mpc, flat 0.3, H0 70
NAT_OM = None
def xyz(ra, de): a, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
class Data:
    def __init__(s, sc, natom, shift=0.0):
        s.p = dict(np.load(os.path.join(HERE, "cld05_pred.npz"))); s.g = dict(np.load(os.path.join(sc, "gal.npz"))); s.om = natom; s.t = cKDTree(xyz(s.g["ra"], s.g["dec"])); s.n = len(s.p["z"]); dec = s.p["dec"]; s.ra = (s.p["ra"] + shift / np.cos(np.radians(dec))) % 360; s.X = xyz(s.ra, dec); s.p["ez"] = np.where((s.p["ez"] <= 0) | ~np.isfinite(s.p["ez"]), 0.001, s.p["ez"])
        T = np.load(os.path.join(sc, "targets.npz")); s.T = cKDTree(xyz(T["ra"], T["dec"])); s.ok = (T["fl"] == 0) | (T["fl"] == -1); s.photo = s.p["zt"] == "photo_z"
    def hz(s, cell): f, h = cell.split("|"); om = 0.3 if f == "lcdm" else s.om; return float(h) * np.sqrt(om * (1 + s.p["z"]) ** 3 + 1 - om)
    def sig(s, cell, col=1): return E.sig_E08(s.p[cell][:, col], s.hz(cell))
    def cover(s):
        """depth and completeness from the sky 0.4 to 1.5 deg away: galaxies with redshift within 0.02 of the cluster, and the share of DESI targets that have one"""
        n = np.zeros(s.n); f = np.zeros(s.n); k3 = np.zeros(s.n); a, b = 2 * np.sin(np.radians([0.4, 1.5]) / 2); gz, src = s.g["z"], s.g["src"]
        for i in range(s.n):
            j = np.array(s.t.query_ball_point(s.X[i], b), int)
            if len(j): r = np.linalg.norm(s.t.data[j] - s.X[i], axis=1); w = (r > a) & (np.abs(gz[j] - s.p["z"][i]) < 0.02); n[i] = w.sum(); k3[i] = (src[j] == 3).sum()
            m = s.T.query_ball_point(s.X[i], a * 1.5)
            if len(m) >= 20: f[i] = s.ok[m].mean()
        return dict(n=n, f=f, kids=k3 >= 100)
    def items(s, cell, sel, cov, rap=1.0, rin=0.1, kw=E.KW, keep=None, sp=None, R=None, extra=False):
        """list aligned with sel: (velocities in the window, predicted sigma, centre error, expected background). keep: mask over the redshift list"""
        o = []; ex = []; q = s.p[cell][:, 5]; Rv = s.p[cell][:, 2] if R is None else R; sp = s.sig(cell) if sp is None else sp; gz, src = s.g["z"], s.g["src"]
        for i in sel:
            z = s.p["z"][i]; th = rap * Rv[i] / (DA7(z) * q[i]); j = np.array(s.t.query_ball_point(s.X[i], 2 * math.sin(min(3 * th, 0.5) / 2)), int); hi = z + (1 + z) * (kw * sp[i] + (3 * s.p["ez"][i] * C if s.photo[i] else 0)) / C; top = 0.1995 if not cov["kids"][i] else 0.599
            if len(j) and keep is not None: j = j[keep[j]]
            if len(j) and hi > top: j = j[src[j] != 2]; top = 0.499          # the SDSS list stops at z 0.2 (0.6 in the KiDS boxes): not used where the window would be cut
            if len(j) == 0: o.append(None); ex.append(None); continue
            r = 2 * np.arcsin(np.linalg.norm(s.t.data[j] - s.X[i], axis=1) / 2) / th; v = C * (gz[j] - z) / (1 + z); ez = s.p["ez"][i] * C / (1 + z); t = E.window(v, r, sp[i], ez, rin / rap, kw, bool(s.photo[i]), vlo=-C * (z - 0.008) / (1 + z), vhi=C * (top - z) / (1 + z)); o.append(t)
            if extra: ex.append((j, r, v))
        return (o, ex) if extra else o
    def neighbours(s, cell, sel):
        """True where a heavier target of the same set lies within its own R200c and 3000 km/s"""
        R = s.p[cell][:, 2] / (DA7(s.p["z"]) * s.p[cell][:, 5]); M = s.p[cell][:, 1]; bad = np.zeros(s.n, bool); sel = np.asarray(sel); t = cKDTree(s.X[sel])
        for i in sel:
            for k in sel[t.query_ball_point(s.X[i], 0.12)]:
                if k != i and M[k] > M[i] and s.p["set"][k] == s.p["set"][i] and np.linalg.norm(s.X[k] - s.X[i]) < R[k] and abs(s.p["z"][k] - s.p["z"][i]) / (1 + s.p["z"][i]) * C < 3000: bad[i] = True
        return bad
