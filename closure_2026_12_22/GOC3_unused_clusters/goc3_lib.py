"""GOC3 (FROZEN_CRITERIA.md 50b6576a79): the complete ACT pressure map with GOC2's scan filter, the three sets of unused clusters, and their stacks. Fits, shells and word come from GOC2's program unchanged. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; no a0 anywhere."""
import os, sys, math, time, json
_H = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; _A = sys.argv[:]; sys.argv = [sys.argv[0], "none"]
sys.path.insert(0, os.path.join(os.path.dirname(_H), "GOC2_deeper_pressure_map"))
import goc2, goc2_lib as L2
from goc2 import *
from scipy import fft
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
sys.argv = _A; HERE = _H; W3 = os.path.join(os.path.dirname(WORK), "work3"); os.makedirs(W3, exist_ok=True)
NR = 10320; PIECES = ((0, 3239, "south"), (3239, 8041, "strip"), (8041, 10320, "north")); FAR = 90.0; KA = 4; NWA = 6
DEC = (np.arange(NR) - 7559.5) / 120                                                                    # declination of every row, from the south
xyz = lambda ra, de: np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], -1)
# ---------------------------------------------------------------- the map
class Rows:
    """rows of the map in its own order (columns run against right ascension), straight from disk"""
    def __init__(s): s.p = [(a, b, np.memmap(os.path.join(ACT, f"{n}_ComptonY.f32be"), ">f4", "r", shape=(b - a, NX))) for a, b, n in PIECES]
    def row(s, r):
        for a, b, m in s.p:
            if a <= r < b: return m[r - a]
class Ymap:
    """y in 1e-6, one long array: rings from the north southwards (as GOC2's Field wants them), azimuth growing"""
    def __init__(s): s.m = Rows()
    def __getitem__(s, q): r, j, n = NR - 1 - q.start // NX, q.start % NX, q.stop - q.start; return np.nan_to_num(np.asarray(s.m.row(r)[NX - j - n:NX - j], "f8")[::-1]) * 1e6
class Bmap:
    """1 where a pixel lies within FAR arcmin of a blank area (cells of 16 x 16 pixels)"""
    def __init__(s, m): s.m = m
    def __getitem__(s, q): r, j, n = NR - 1 - q.start // NX, q.start % NX, q.stop - q.start; return s.m[min(r // 16, len(s.m) - 1)][(NX - 1 - np.arange(j, j + n)) // 16]
class ActSky(Field):
    def __init__(s, am, m): s.n = np.full(NR, NX); s.dec = DEC[::-1]; s.phi0 = np.full(NR, math.radians(-21599 / 120)); s.dphi = np.full(NR, math.radians(1 / 120)); s.off = np.arange(NR) * NX; s.len = np.full(NR, NX); s.sd, s.cd = np.sin(np.radians(s.dec)), np.cos(np.radians(s.dec)); s.am = am; s.y = Ymap(); s.bad = Bmap(m)
def rowsft(a):
    y = Ymap(); d = np.array([y[k * NX:(k + 1) * NX] for k in range(*a)], "f4"); return fft.rfft(d, axis=1)[:, :MM + 1] / NX * np.exp(-1j * np.arange(MM + 1) * math.radians(-21599 / 120))
def scan(a):
    """scatter of the first 8 x 8 pixels of every 16 x 16 cell"""
    M = Rows(); return np.array([np.array([M.row(r + k) for k in range(8)], "f8").reshape(8, NX // 16, 16)[:, :, :8].std(axis=(0, 2)) for r in range(*a, 16) if r + 8 <= NR])
def setup():
    """Fourier coefficients of every row; cells near blank areas; border cells"""
    f = os.path.join(W3, "act_sky.npz")
    if not os.path.exists(f):
        with Pool(NWA) as p: S = np.concatenate(p.map(scan, [(a, min(a + 640, NR)) for a in range(0, NR, 640)])); am = np.concatenate(p.map(rowsft, [(a, min(a + 200, NR)) for a in range(0, NR, 200)]))
        de = (np.arange(len(S)) * 16 + 3.5 - 7559.5) / 120; ra = ((21600 - np.arange(0, NX, 16) - 3.5) / 120) % 360; bl = S < 1e-7; g = np.stack(np.meshgrid(ra, de)); ii, jj = np.where(bl); BP = xyz(ra[jj], de[ii]); near = cKDTree(xyz(g[0], g[1])[~bl].reshape(-1, 3)); BP = BP[near.query(BP)[0] < math.radians(.4)]
        d = 2 * np.degrees(np.arcsin(np.clip(cKDTree(BP).query(xyz(g[0], g[1]).reshape(-1, 3))[0] / 2, 0, 1))) * 60; np.savez(f, am=am.astype("c16"), m=((d.reshape(bl.shape) < FAR) | bl).astype("u1"), BP=BP, S=S.astype("f4"), de=de, ra=ra)
    return np.load(f)
def begin(profs=None): global F, PR, KT; z = np.load(os.path.join(W3, "act_sky.npz")); F = ActSky(z["am"], z["m"]); PR = profs; KT = cKDTree(z["BP"])
_f24 = np.arange(24) * 2 * np.pi / 24; _x3 = np.concatenate([np.linspace(a, b, 4)[:3] + (b - a) / 6 for a, b in zip(XE[:-1], XE[1:])]); _k3 = np.repeat(np.arange(NB), 3)
def clear(ra, de, th):
    """at least 90 % of every ring lies more than FAR arcmin from blank areas, inside the map, and not across RA 180"""
    r = (ra + 180) % 360 - 180
    if (180 - abs(r)) * math.cos(math.radians(de)) * 60 <= 8 * th + 1: return False
    d = de + (_x3[:, None] * th / 60) * np.sin(_f24); a = ra + (_x3[:, None] * th / 60) * np.cos(_f24) / np.cos(np.radians(de)); s, _ = KT.query(xyz(a, d)); g = (2 * np.degrees(np.arcsin(np.clip(s / 2, 0, 1))) * 60 > FAR) & (d < 22.9) & (d > -62.9); return min(g[_k3 == k].mean() for k in range(NB)) >= .9
_m291 = np.arange(MM + 1)
def quick(ra, de, th):
    """ring means at a place through both filters, map alone. What a filter takes off is smooth along a ring: worked out every 0.05 degrees and joined by a cubic spline (GOC2: equal to look() within 1e-5 of the map unit)"""
    s, n, t, hs, hn = np.zeros((2, NB)), np.zeros(NB), np.zeros(NB), np.zeros(2 * NB), np.zeros(2 * NB); s2 = s1 = s0 = 0.0
    for i, j0, f, d, dy, p0 in F.rows(ra, de, 8 * th):
        k = np.minimum(np.searchsorted(XE, d / th, side="right") - 1, NB - 1); q = slice(F.off[i] + j0, F.off[i] + j0 + len(f)); y = F.y[q]; g = (y != 0) & (F.bad[q] == 0); short = len(f) < 13; fg = f if short else np.linspace(f[0], f[-1], max(12, int((f[-1] - f[0]) / math.radians(.05)) + 2)); E = np.empty((len(fg), MM + 1), complex); E[:, 0] = 1; E[:, 1:] = np.exp(1j * fg)[:, None]; E = np.multiply.accumulate(E, axis=1); c = (E @ (GL * (F.am[i] * np.exp(1j * _m291 * p0))[:, None])).real; yf = y[:, None] - (c if short else CubicSpline(fg, c)(f))
        t += np.bincount(k, minlength=NB); n += np.bincount(k[g], minlength=NB); o = g & (k >= 11); s0 += o.sum(); s1 += yf[o, 0].sum(); s2 += (yf[o, 0] ** 2).sum()
        for h in (0, 1): s[h] += np.bincount(k[g], yf[g, h], NB)
        kk = (np.abs(dy) < d * .70710678).astype(int) * NB + k; hn += np.bincount(kk[g], minlength=2 * NB); hs += np.bincount(kk[g], yf[g, 0], 2 * NB)                # north-south, east-west halves
    return s / np.maximum(n, 1), n / np.maximum(t, 1), math.sqrt(max(s2 / s0 - (s1 / s0) ** 2, 0)) if s0 > 50 else np.nan, (hs / np.maximum(hn, 1)).reshape(2, NB)
# ---------------------------------------------------------------- the clusters
def unused():
    """eRASS1 clusters that neither GOC1's nor GOC2's selection holds: index, set (0 South Pole, 1 ACT south of +3, 2 ACT north)"""
    r = (C["ra"] + 180) % 360 - 180; u = (C["Mg"] > 0) & (C["M5"] > GR[0]) & (C["pc"] < .1) & (C["z"] > .04) & (C["th"] > 1.5); u[select(C)] = False; u[sample(C)] = False; s = np.where((r > -50) & (r < 52.5) & (C["de"] > -70) & (C["de"] < -42), 0, np.where((C["de"] > -62.5) & (C["de"] < 3), 1, np.where((C["de"] >= 3) & (C["de"] < 22.5), 2, -1))); return np.where(u & (s >= 0))[0], s[u & (s >= 0)]
IU, SU = unused(); NAMES = ("S", "D", "N"); gm = lambda i: C["M5"][i] <= GR[1]
def nbrs(i): return Neighbours(C["R5"][i] * (1 + C["z"][i]), C["DA"][i], C["z"][i])
