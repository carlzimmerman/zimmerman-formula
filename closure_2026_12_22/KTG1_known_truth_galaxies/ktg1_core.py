"""KTG1 core: positions and speeds of the mock stars, the two estimators of FROZEN_CRITERIA.md, and m12i's published pull. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import glob, os
import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline, RectBivariateSpline
R0, ZS, K4 = 8.122, .0208, 4.740470463; CT, ST = np.sqrt(1 - (ZS / R0) ** 2), ZS / R0; G2PI = 2 * np.pi * 4.30091727e-6   # kpc (km/s)^2 / Msun
RAD = np.pi / 180; NP = (192.85948 * RAD, 27.12825 * RAD); LNP = 122.93192 * RAD
VSUN = dict(agama=np.array([12.9, 245.6, 7.8]), h277=np.array([12.9, 245.6, 7.8]), m12i=np.array([-17.2, 235.2, -11.5]))   # the authors' values (section 2 of the paper; agama: Astropy's default), DEPARTURES D2
TILT = np.array([[CT, 0, ST], [0, 1, 0], [-ST, 0, CT]])
# ---------------------------------------------------------------- stars
def kin(q):
    l, b, d = q[0] * RAD, q[1] * RAD, q[2]; n = np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]); el = np.stack([-np.sin(l), np.cos(l), 0 * l]); eb = np.stack([-np.sin(b) * np.cos(l), -np.sin(b) * np.sin(l), np.cos(b)])
    sd = np.sin(NP[1]) * np.sin(b) + np.cos(NP[1]) * np.cos(b) * np.cos(LNP - l); cd = np.sqrt(np.maximum(1 - sd ** 2, 1e-12))          # angle between the equatorial and galactic directions at the star
    c1 = (np.sin(NP[1]) - sd * np.sin(b)) / (cd * np.cos(b)); s1 = np.sin(LNP - l) * np.cos(NP[1]) / cd; ml, mb = c1 * q[3] + s1 * q[4], -s1 * q[3] + c1 * q[4]
    x = TILT @ (n * d) + np.array([-R0 * CT, 0, ZS])[:, None]; v = TILT @ (n * q[5] + K4 * d * (ml * el + mb * eb)); return x, v
def load(folder, gal):
    q = np.concatenate([np.load(f)["q"] for f in sorted(glob.glob(os.path.join(folder, gal + "_*.npz")))], 1); q = q[:, np.isfinite(q).all(0)]; x, v = kin(q); f = q[7].astype(int); c = ((x ** 2).sum(0) < 1) & ((f & 4) > 0); vs = -v[:, c].mean(1); v = v + VSUN[gal][:, None]
    return cyl(x, v, dict(vsun=vs, nfiles=len(glob.glob(os.path.join(folder, gal + "_*.npz"))), red=(f & 1) > 0, young=(f & 2) > 0, old=(f & 8) > 0, cen=c))
def cyl(x, v, o):
    R = np.hypot(x[0], x[1]); vR = (x[0] * v[0] + x[1] * v[1]) / R; vp = (x[0] * v[1] - x[1] * v[0]) / R; s = np.sign(np.median(vp[(R > 6) & (R < 12) & (np.abs(x[2]) < .5)])); o.update(R=R, z=x[2], vR=vR, vp=s * vp, vz=v[2], th=np.degrees(np.arctan2(s * x[1], s * x[0] * s)) % 360, sign=s); return o
def take(S, m): return {k: S[k][m] for k in ("R", "z", "vR", "vp", "vz", "th")}
def pick(S, kind):
    a = np.abs(S["z"])
    return take(S, S["young"] & (a < np.maximum(.5, .06 * S["R"])) & (S["R"] > 6) & (S["R"] < 19)) if kind == "young" else take(S, S["red"] & ((a < 1) | (a / S["R"] < np.tan(6 * RAD))) & (np.abs(S["vz"]) < 100) & (S["vp"] > 0) & (S["R"] > 6) & (S["R"] < 19))
def near(S, th0, hw): return np.abs((S["th"] - th0 + 180) % 360 - 180) < hw
# ---------------------------------------------------------------- test 1
E = np.arange(7, 18.01, .5); EC = .5 * (E[1:] + E[:-1]); AR = E[1:] ** 2 - E[:-1] ** 2; RIN, ROUT = (8, 9, 10), (12, 13, 14, 15, 16)
def mlpar(x, w, a, b, pw=0):
    """maximum likelihood of p(x) ~ x^pw exp(b1 x + b2 x^2) on [a, b]: the two slopes. No bins, so no bias from thin bins."""
    t = np.linspace(a, b, 801); u = (t - a) / (b - a); y = (x - a) / (b - a); W = w.sum(); m = np.array([np.sum(w * y), np.sum(w * y * y)]) / W; p = np.zeros(2); T = np.stack([u, u * u]); base = pw * np.log(np.maximum(t, 1e-9))
    for _ in range(60):
        q = np.exp(np.clip(base + p @ T - np.max(base + p @ T), -700, 0)); q /= q.sum(); e = T @ q; c = (T * q) @ T.T - np.outer(e, e); d = np.linalg.solve(c + 1e-12 * np.eye(2), m - e); p = p + np.clip(d, -4, 4)
        if np.max(np.abs(d)) < 1e-9: break
    L = b - a; return p[0] / L - 2 * a * p[1] / L ** 2, p[1] / L ** 2
def speeds(s, w=None):
    """ring speeds V (rings 7..17) with their mean radii; slopes from the same stars over 7 to 18 kpc."""
    R = s["R"]; w = np.ones(len(R)) if w is None else w; h = lambda a, e: np.histogram(R, e, weights=a * w)[0]; o = np.ones(len(R)); k = (R >= 7) & (R < 18); c1, c2 = mlpar(R[k], w[k], 7., 18., 1); N = h(o, E); r2 = h(s["vR"] ** 2, E) / np.maximum(N, 1e-9); g = N > 1; X = np.stack([np.ones(g.sum()), EC[g] - 12]); b = np.array([np.log(np.average(r2[g], weights=N[g])), 0.])
    for _ in range(25): mu = np.exp(b @ X); b = np.linalg.solve((X * N[g]) @ X.T, (X * N[g]) @ (b @ X + (r2[g] - mu) / mu))          # variance = exp(line), its own likelihood
    F = np.arange(7, 18.01, 1.); n = h(o, F); n = np.where(n > 4, n, np.nan); Rm = h(R, F) / n; return Rm, np.sqrt(np.maximum(h(s["vp"] ** 2, F) / n - h(s["vR"] ** 2, F) / n * (1 + Rm * (c1 + 2 * c2 * Rm) + Rm * b[1]), 0))
def step(s, truth, w=None): Rm, V = speeds(s, w); e = V - truth(Rm); return np.mean(e[[i - 7 for i in ROUT]]) - np.mean(e[[i - 7 for i in RIN]])
def restless(S, th0=None, hw=60, nb=0):
    """rms of the mean in-and-out motion in cells of 1 kpc x 20 degrees, 12 to 18 kpc, noise off."""
    k = (S["R"] >= 12) & (S["R"] < 18); k = k & near(S, th0, hw) if th0 is not None else k; i = (np.floor(S["R"][k]).astype(int) - 12) * 18 + np.floor(S["th"][k] / 20).astype(int); n = np.bincount(i, minlength=108); m = np.bincount(i, S["vR"][k], 108); q = np.bincount(i, S["vR"][k] ** 2, 108); g = n > 9
    u = m[g] / n[g]; v = (q[g] / n[g] - u ** 2) / (n[g] - 1); return np.sqrt(max(np.mean(u ** 2 - v), 0))
# ---------------------------------------------------------------- test 2
HK = 1.1
def tiltslope(S, r=8.2):                         # d ln(R nu s_Rz)/dR over the whole ring, stars at 0.6 < |z| < 1.6
    k = (np.abs(S["z"]) > .6) & (np.abs(S["z"]) < 1.6); e = np.arange(6.2, 10.21, .5); c = .5 * (e[1:] + e[:-1]); y = np.histogram(S["R"][k], e, weights=(S["vR"] * S["vz"] * np.sign(S["z"]))[k])[0]; return np.polyfit(c, np.log(np.abs(y)), 1)[0] if np.all(y * y[4] > 0) else -1 / 3.
def kz(s, ts, w=None, z0=None, parts=False):
    """K_z/(2 pi G) in Msun/pc^2 at 1.1 kpc from one window, mean of the two sides; stars 0.5 to 2 kpc from the window's own middle plane."""
    w = np.ones(len(s["R"])) if w is None else w; a = np.abs(s["z"]) < 1; z0 = np.median(s["z"][a]) if z0 is None else z0; z = s["z"] - z0; o = []
    for sg in (1, -1):
        y = sg * z; k = (y > .5) & (y < 2.); y, q, vz, vR = y[k], w[k], s["vz"][k], s["vR"][k]; c1, c2 = mlpar(y, q, .5, 2.); W = q.sum(); av = lambda x: np.sum(q * x) / W; m = av(vz); u2 = (vz - m) ** 2; g = (av(u2 * y) - av(u2) * av(y)) / (av(y * y) - av(y) ** 2); s2 = av(u2) + g * (HK - av(y))
        t = av(sg * (vR - av(vR)) * (vz - m) * y) / av(y * y) * HK; o.append(-(g + s2 * (c1 + 2 * c2 * HK)) - t * ts)
    o = np.array(o) / G2PI / 1e6; return (o, z0) if parts else o.mean()
def boot(f, n, B=30, seed=1): g = np.random.default_rng(seed); return np.nanstd([f(g.poisson(1., n).astype(float)) for _ in range(B)], ddof=1)
def spread(x, e): return np.sqrt(max(np.mean(np.asarray(x) ** 2) - np.mean(np.asarray(e) ** 2), 0))
# ---------------------------------------------------------------- m12i's published pull (round average)
def rows(path, name):
    """the m = 0 block (or the only block) of one table of an Agama coefficient file, and its header line."""
    on, m, out, head = False, 0, [], ""
    for L in open(path):
        if L.startswith("#") and "\t" not in L: on = L[1:].strip() == name
        elif on and "#m" in L: m = int(L.split()[0])
        elif on and L.startswith("#"): head = L
        elif on and m == 0 and L.strip(): out.append([float(x) for x in L.split()])
    return np.array(out), head
class Pull:
    """Round average of the FIRE-2 release's own fit. Gas and stars: Phi on a grid (m = 0 block only), splined in asinh(R/s), asinh(z/s) as Agama does; dark part: Phi_l0(r) and its tabulated slope."""
    def __init__(s, folder, bar="600.bar.axi_4.coef_cylsp_DR", dark="600.dark.axi_4.coef_mul_DR", thin=1, sc=.3):
        p, h = rows(os.path.join(folder, bar), "Phi"); z = np.array([float(x) for x in h.split("\t")[1:]]); nR = len(p); assert np.all(np.diff(p[:, 0]) > 0)
        j = np.arange(0, nR, thin); v = p[:, 1:]
        if z[0] < 0: n0 = int(np.argmin(np.abs(z))); v = .5 * (v[:, n0:] + v[:, n0::-1]); z = z[n0:]        # a two-sided grid is folded: the mean of the two sides
        k = np.arange(0, len(z), thin); s.sc, s.R, s.z, a = sc, p[j, 0], z[k], np.log(-v[j][:, k]); y = np.arcsinh(s.z / sc); s.f = RectBivariateSpline(np.arcsinh(s.R / sc), np.concatenate([-y[:0:-1], y]), np.concatenate([a[:, :0:-1], a], 1), s=0)
        d, h = rows(os.path.join(folder, dark), "Phi"); e, _ = rows(os.path.join(folder, dark), "dPhi/dr"); h = [x.strip() for x in h.split("\t")]; s.r = d[:, 0]; s.D = {L: (d[:, h.index(f"l={L},m=0")], e[:, h.index(f"l={L},m=0")]) for L in (0, 2, 4)}
    def bar(s, R, z):
        R = np.atleast_1d(R).astype(float); z = z + 0 * R; x, y = np.arcsinh(R / s.sc), np.arcsinh(z / s.sc); P = -np.exp(s.f.ev(x, y)); return P * s.f.ev(x, y, dx=1) / np.hypot(R, s.sc), P * s.f.ev(x, y, dy=1) / np.hypot(z, s.sc)
    def dark(s, R, z, norm=True):
        def f(R, z): r = np.hypot(R, z); return sum((np.sqrt(2 * L + 1) if norm else 1) * CubicHermiteSpline(np.log(s.r), a, b * s.r)(np.log(r)) * np.polynomial.legendre.legval(z / r, [0] * L + [1]) for L, (a, b) in s.D.items())
        R = np.atleast_1d(R).astype(float); e = 1e-3; z = z + 0 * R; return (f(R + e, z) - f(R - e, z)) / 2 / e, (f(R, z + e) - f(R, z - e)) / 2 / e
    def vc(s, R): R = np.atleast_1d(R).astype(float); return np.sqrt(R * (s.bar(R, 0.)[0] + s.dark(R, 0.)[0]))
    def kz(s, R, z=HK): return (s.bar(R, z)[1] + s.dark(R, z)[1]) / G2PI / 1e6
