#!/usr/bin/env python3
"""BRK1 step 1: how many companions are left round a galaxy, by mass and distance, if what surrounds it brakes them f times as hard as an ordinary halo does? A model of falling-in companions (no sky, no simulation read):
 hosts grow and take in companions at the mean rates of simulated halos (Fakhouri, Ma & Boylan-Kolchin 2010), each starts at r200 on orbits seen in simulations (Jiang et al. 2015), moves in an NFW halo plus the host's stars,
 loses mass to tides (Jiang & van den Bosch 2016) and is braked by Chandrasekhar's formula times f. The PULL is the same for every f; only the braking changes. World "stars": only the host's stars brake (f = 0 in the halo).
 The strength at f = 1 is set once by the merging times of Boylan-Kolchin, Ma & Quataert 2008. python3 -B brk1_orbits.py times | run <logM> | table -> _external_data/brk1/orb_*.npz. Information only; adopts nothing."""
import os, sys, json; sys.dont_write_bytecode = True
import numpy as np, ctypes, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data", "brk1"); G = 4.30091e-6; OM, H0 = .307, .0678; ZO = 1 / .842842 - 1; GYR = .97779      # kpc, km/s, Msun; kpc/(km/s) = 0.978 Gyr; H0 in km/s/kpc
E = lambda z: np.sqrt(OM * (1 + z) ** 3 + 1 - OM); FS = (0., .1, .2, .35, .5, .7, 1., 1.4, 2., 3., 5.5)
_z = np.linspace(0, 12, 24001); _t = np.r_[0, np.cumsum(.5 * (1 / ((1 + _z[1:]) * E(_z[1:])) + 1 / ((1 + _z[:-1]) * E(_z[:-1]))) * np.diff(_z))] / H0 * GYR                     # look-back time, Gyr
def delta(z): x = OM * (1 + z) ** 3 / E(z) ** 2 - 1; return 18 * np.pi ** 2 + 82 * x - 39 * x ** 2
def rvir(M, z): return (2 * G * M / (delta(z) * (H0 * E(z)) ** 2)) ** (1 / 3)
def conc(M, z): return 10 ** (.537 + (1.025 - .537) * np.exp(-.718 * z ** 1.08) + (-.097 + .024 * z) * np.log10(M * .678 / 1e12))
def rate(xi, M, z): return .0104 * (M / 1e12) ** .133 * xi ** -1.995 * np.exp((xi / 9.72e-3) ** .263) * (1 + z) ** .0993
def history(M0, z1=5., n=2000):                                          # mean growth, Fakhouri et al. 2010 eq. 2, backwards from the simulation's redshift
    z = np.linspace(ZO, z1, n); M = np.zeros(n); M[0] = M0
    for i in range(1, n): dt = (np.interp(z[i], _z, _t) - np.interp(z[i - 1], _z, _t)) * 1e9; a = M[i - 1]; M[i] = a - 46.1 * (a / 1e12) ** 1.1 * (1 + 1.11 * z[i]) * E(z[i]) * dt if a > 1e9 else a
    return z, np.maximum(M, 1e8)
def stars(M):                                                            # star mass of the host, Moster et al. 2013 at z = 0.1, enough for a small inner term
    x = M / 10 ** 11.65; return 2 * .0345 * M / (x ** -1.06 + x ** .60)
_so = os.path.join(X, "brk1_orbit.so"); _src = os.path.join(HERE, "brk1_orbit.c"); os.makedirs(X, exist_ok=True)
if not os.path.exists(_so) or os.path.getmtime(_so) < os.path.getmtime(_src): subprocess.check_call(["cc", "-O2", "-shared", "-fPIC", "-o", _so + str(os.getpid()), _src, "-lm"]); os.replace(_so + str(os.getpid()), _so)
_L = ctypes.CDLL(_so); D_ = np.ctypeslib.ndpointer(float, flags="C"); I_ = np.ctypeslib.ndpointer(np.int32, flags="C"); _L.orbits.argtypes = [ctypes.c_int, D_, D_, D_, D_, I_, ctypes.c_int] + [D_] * 8 + [ctypes.c_double] * 8 + [D_, I_, D_, D_]
def orbits(r0, vr, vt, m0, k0, t, tr, f, fs, beta, A=.86, zeta=.07, jend=.05, rend=10., mend=.02):   # tr: M, Rv, rs, mu, star mass, star scale, tidal time on the grid t
    c = lambda a: np.ascontiguousarray(a, float); N = len(r0); o = np.zeros((3, N)); st = np.zeros(N, np.int32); _L.orbits(N, c(r0), c(vr), c(vt), c(m0), np.ascontiguousarray(k0, np.int32), len(t), c(t), *[c(a) for a in tr], f, fs, beta, A, zeta, jend, rend, mend, o[0], st, o[1], o[2]); return o[0], st, o[1], o[2]
def halo(M, z): R = rvir(M, z); c = np.clip(conc(M, z), 3, 20); return R, R / c, np.log(1 + c) - c / (1 + c)
def start(M, z, eta, xc):                                                # at the edge, falling, with the energy of a circle at xc R and circularity eta
    R, s, mu = halo(M, z); P = lambda r: -G * M / mu * np.log(1 + r / s) / r; rc = xc * R; v2 = G * M / mu * (np.log(1 + rc / s) - rc / (rc + s)) / rc; En = P(rc) + v2 / 2; J = eta * rc * np.sqrt(v2); r0 = R; vt = J / r0; q = 2 * (En - P(r0)) - vt ** 2
    if q < 0:                                                            # never reaches the edge: start at its far point
        a, b = rc, R
        for _ in range(60): c = (a + b) / 2; a, b = (c, b) if 2 * (En - P(c)) - (J / c) ** 2 > 0 else (a, c)
        r0, vt, q = a, J / a, 0.
    return r0, -np.sqrt(q), vt
J15 = dict(B=[[.049, .548, 1.229], [1.044, 1.535, 3.396], [2.878, 3.946, 2.982]], g=[[.109, .114, .110], [.098, .087, .050], [.071, .030, .012]], s=[[.077, .094, .072], [.073, .083, .118], [.091, .139, .187]], m=[[1.220, 1.231, 1.254], [1.181, 1.201, 1.236], [1.100, 1.100, 1.084]])   # Jiang et al. 2015, table 2
def arrive(M, z, xi, rng):                                               # first crossing of r200 as measured in simulations: total speed over V200 (Voigt), radial share of it (exponential)
    n = len(M); i = np.digitize(xi, [.005, .05]); c = np.clip(np.log10(M) - 12, 0, 2); q = {k: np.array([np.interp(c, [0, 1, 2], v[j]) for j in range(3)])[i, np.arange(n)] for k, v in J15.items()}
    R, rs, mu = halo(M, z); H2 = (H0 * E(z)) ** 2; a, b = .3 * R, 1.2 * R
    for _ in range(50): r = (a + b) / 2; hi = 2 * G * M * (np.log(1 + r / rs) - r / (r + rs)) / mu / r ** 3 > 200 * H2; a, b = np.where(hi, r, a), np.where(hi, b, r)
    V2 = np.sqrt(G * M * (np.log(1 + r / rs) - r / (r + rs)) / mu / r); v = q["m"] + q["s"] * rng.standard_normal(n) + q["g"] * np.tan(np.pi * (rng.uniform(.03, .97, n) - .5)); v = np.clip(v, .6, 1.8); u = rng.uniform(0, 1, n); a, b = np.zeros(n), np.ones(n); F = lambda y: (np.exp(q["B"] * y) - 1 - q["B"] * y) / (np.exp(q["B"]) - 1 - q["B"])
    for _ in range(40): y = (a + b) / 2; up = F(y) < u; a, b = np.where(up, y, a), np.where(up, b, y)
    return np.c_[r, -v * y * V2, v * np.sqrt(1 - y * y) * V2], np.sqrt(1 - y * y)
KW = dict(A=.86, zeta=.07, jend=.05, rend=10., mend=.02)
def tdy(z): return 1.628 / .678 * (delta(z) / 178) ** -.5 / E(z) / GYR
def times(beta, f=1., A=.86, seed=0):                                    # merging times in a halo that does not grow, against Boylan-Kolchin et al. 2008
    M, z = 1e12, 0.; R, s, mu = halo(M, z); td = R / np.sqrt(G * M / R); g = [(xi, eta, xc) for xi in (.05, .1, .2, .3, .5) for eta in (.33, .5, .65, .8) for xc in (.65, .85, 1.)]; q = np.array([start(M, z, e, x) for _, e, x in g]); t = np.array([0., 60. / GYR])
    r, st, m, T = orbits(q[:, 0], q[:, 1], q[:, 2], np.array([x[0] for x in g]) * M, np.zeros(len(g)), t, [np.full(2, v) for v in (M, R, s, mu, 1., 1., tdy(z))], f, 0., beta, A, rend=5., mend=1e-4)
    o = [(xi, e, x, T[i] / td if st[i] == 1 else np.nan, .216 * xi ** -1.3 / np.log(1 + 1 / xi) * np.exp(1.9 * e) * x) for i, (xi, e, x) in enumerate(g)]
    return np.array(o)
if __name__ == "__main__":
    os.makedirs(X, exist_ok=True); mode = sys.argv[1]
    if mode == "times":
        for b in (.5, .7, .9, 1.1, 1.4, 1.8, 2.3): o = times(b); r = np.log(o[:, 3] / o[:, 4]); print(f"beta {b}: ln (time here / published) mean {np.nanmean(r):+.2f}, scatter {np.nanstd(r):.2f}; by mass ratio " + " ".join(f"{x}:{np.nanmean(r[o[:, 0] == x]):+.2f}" for x in (.05, .1, .2, .3, .5)), "not merged", int(np.isnan(r).sum()))
    if mode == "run":                                                    # one host mass, every f: companions that fell in since redshift 5
        lM = float(sys.argv[2]); beta = float(sys.argv[3]) if len(sys.argv) > 3 else .87; tag = sys.argv[4] if len(sys.argv) > 4 else ""; A = float(sys.argv[5]) if len(sys.argv) > 5 else .86; n = int(sys.argv[6]) if len(sys.argv) > 6 else 24000; mend = float(sys.argv[7]) if len(sys.argv) > 7 else .02
        M0 = 10 ** lM; z, M = history(M0); T = np.interp(z, _z, _t); o = np.argsort(-T); z, M, T = z[o], M[o], T[o]; t = (T[0] - T) / GYR; h = [np.array(v) for v in zip(*[halo(a, b) for a, b in zip(M, z)])]; Ms = stars(M); Rs = h[0] * .015 / 1.8153
        rng = np.random.default_rng(int(lM * 100)); k = rng.integers(0, len(z) - 1, n); dz = np.abs(np.gradient(z)); lx = rng.uniform(np.log(.004), np.log(1.), n); xi0 = np.exp(lx); m = xi0 * M0; xi = m / M[k]                       # drawn evenly in ln of mass over today's host
        w = np.where(xi <= 1, rate(np.minimum(xi, 1), M[k], z[k]) * xi, 0) * dz[k] * (len(z) - 1) * np.log(1 / .004) / n; s, eta = arrive(M[k], z[k], xi, rng); g = w > 0; R = {}
        for f, fs in [(f, 1.) for f in FS] + [(0., 0.), (0., 10.)]:
            r, st, mb, te = orbits(s[g, 0], s[g, 1], s[g, 2], m[g], k[g], t, [M, h[0], h[1], h[2], Ms, Rs, tdy(z)], f, fs, beta, A, mend=mend); R[f"{f}|{fs}"] = np.where(st == 0, r, -st.astype(float)).astype("f4")
        np.savez(os.path.join(X, f"orb_{lM:.2f}{tag}.npz"), xi=xi0[g], w=w[g], z=z[k][g], eta=eta[g], Rv=h[0][-1], names=list(R), r=np.array([R[a] for a in R])); print(lM, "Rvir %.0f kpc, taken in since z 5 above a tenth: %.2f, above 0.3: %.2f" % (h[0][-1], w[xi0 > .1].sum(), w[xi0 > .3].sum()), flush=True)
    if mode == "table":
        tag = sys.argv[2] if len(sys.argv) > 2 else ""; B = np.array([.02, .05, .1, .2, .35, .6, 1.]); ED = np.array([30, 60, 100, 150, 250, 500.]); 
        for lM in (12.25, 12.5, 13., 13.5, 14.):
            p = os.path.join(X, f"orb_{lM:.2f}{tag}.npz")
            if not os.path.exists(p): continue
            d = np.load(p); print(f"\nhost log M {lM}, Rvir {float(d['Rv']):.0f} kpc: companions left per host inside 30 to 250 kpc (projected), by mass at infall over the host's mass now\n   f      " + " ".join(f"{a:.2f}-{b:.2f}" for a, b in zip(B[:-1], B[1:])) + "   | ln N(f)/N(1)")
            rng = np.random.default_rng(1); c = rng.uniform(-1, 1, (6, len(d["xi"]))); N = {}
            for a, r in zip(d["names"], d["r"]): R = np.sqrt(1 - c ** 2) * r; q = (r > 0) & (R > 30) & (R < 250); N[a] = np.array([(d["w"] * ((d["xi"] >= u) & (d["xi"] < v)) * q.mean(0)).sum() for u, v in zip(B[:-1], B[1:])])
            for a in d["names"]: print(f"  {str(a):9s} " + " ".join(f"{x:9.3f}" for x in N[a]) + "   | " + " ".join(f"{x:+.2f}" for x in np.log(N[a] / N['1.0|1.0'])))
