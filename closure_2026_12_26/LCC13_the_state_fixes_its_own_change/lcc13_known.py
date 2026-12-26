#!/usr/bin/env python3
"""LCC13: the formulas behind the frozen statements, held against numbers got by another way (finite differences of the action's own density, random fields). No data are read.
Usage: python3 -B lcc13_known.py [mutate]
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys, numpy as np
MUT = len(sys.argv) > 1 and sys.argv[1] == "mutate"
rng = np.random.default_rng(1326); bad = []; pi = np.pi
def say(ok, line):
    print(("ok   " if ok else "FAIL ") + line)
    if not ok: bad.append(line)
# ---------------- the action's density, as in LCC10's body and LCC11's two terms of the helper (all told by N, h, E = K_ij N, slopes of h, sigma-hat = spread L)
def ga(q, s): # s[m][i][j] = d_m h_ij ; Gamma^k_ij
    t = np.einsum('ilj->ilj', s)
    return 0.5 * (np.einsum('kl,ilj->kij', q, s) + np.einsum('kl,jli->kij', q, s) - np.einsum('kl,lij->kij', q, s))
def L3(q, s):
    G = ga(q, s); return np.einsum('ij,kil,ljk->', q, G, G) - np.einsum('ij,kij,lkl->', q, G, G)
def Fl(q, s):
    G = ga(q, s); return np.einsum('ij,kij->k', q, G) - np.einsum('kj,ljl->k', q, G)
class Par: G, a0, D0, eps, Lam = 0.7, 0.9, 0.3, 0.05, 0.13
def flux(e, D0): return max(D0, e / (1 + e)) + Par.eps * e
def push(D, D0):
    if D <= D0: return 0.0
    lo, hi = 0.0, 1.0
    while flux(hi, D0) < D: hi *= 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if flux(mid, D0) < D: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)
def wt(e, D0):  # Int_0^e flux
    e0 = D0 / (1 - D0); f = lambda x: x - np.log1p(x)
    return (D0 * e if e <= e0 else D0 * e0 + f(e) - f(e0)) + Par.eps * e * e / 2
def slope(p, D0): return Par.a0 * push(4 * pi * Par.G * p / Par.a0, D0)
def carry(e, D0): return Par.a0 / (4 * pi * Par.G) * flux(e / Par.a0, D0)
def W(p, D0):     # energy, by the conjugate
    e = push(4 * pi * Par.G * p / Par.a0, D0); return Par.a0 ** 2 / (4 * pi * Par.G) * (0.0 if e == 0 else e * flux(e, D0) - wt(e, D0))
def heavy(p, D0): return p * slope(p, D0) - W(p, D0)
def kmat(N, h, E, sh): return (E - h * sh / np.sqrt(np.linalg.det(h))) / N
def pairs(h, k): K = np.linalg.solve(h, k); return np.trace(K @ K) - np.trace(K) ** 2
def body(N, n, h, E, s, sh, Y, y, P, nu, kap, mu, D0, Mb, xd):  # 16 pi G times gravity's part + the push + one bit of matter per volume
    r = np.sqrt(np.linalg.det(h)); q = np.linalg.inv(h); g4 = 16 * pi * Par.G
    grav = N * r * pairs(h, kmat(N, h, E, sh)) + r * (N * L3(q, s) - n @ Fl(q, s)) - 2 * Par.Lam * N * r
    p = np.sqrt(P @ h @ P)
    return grav + g4 * (r * (P @ y - N * W(p, D0) + Y * nu + kap * mu) - Mb * np.sqrt(N ** 2 - xd @ h @ xd))
def sym(A): return 0.5 * (A + A.T)
def rnd(): # random jets
    h = np.eye(3) + 0.25 * sym(rng.normal(size=(3, 3))); h = h @ h.T
    s = np.array([sym(rng.normal(size=(3, 3))) for _ in range(3)]); return dict(N=1.3 + 0.2 * rng.normal() * 0.5, n=rng.normal(size=3), h=h, E=sym(rng.normal(size=(3, 3))), s=s, sh=rng.normal(),
        Y=rng.normal(), P=0.4 * rng.normal(size=3), nu=rng.normal(), kap=rng.normal(), mu=rng.normal(), D0=Par.D0, Mb=abs(rng.normal()), xd=0.2 * rng.normal(size=3))
g4 = 16 * pi * Par.G
worst = dict(conf=0, energy=0, clock=0, moment=0, mom=0)
for t in range(40):
    J = rnd(); N, n, h, E, s, sh = (J[c] for c in ('N', 'n', 'h', 'E', 's', 'sh')); q = np.linalg.inv(h); r = np.sqrt(np.linalg.det(h)); P = J['P']; p = np.sqrt(P @ h @ P)
    e = slope(p, J['D0']); J['y'] = N * e * (h @ P) / p                                 # the law: slope of Y = N W'(|P|) P_i/|P|
    k = kmat(N, h, E, sh); K = q @ k; kk = np.trace(K @ K); tr = np.trace(K); sig = sh / r
    f, df = rng.normal(), rng.normal(size=3); xd = J['xd']; u2 = xd @ h @ xd / N ** 2; gam = 1 / np.sqrt(1 - u2); d = 1e-5
    R = lambda f0, f1: r * (f0 * L3(q, s) - f1 @ Fl(q, s))
    # 1. gravity's first-slope form when the size alone is changed: h -> h (1 + 2 eps tau)
    c = lambda x: np.sqrt(np.linalg.det(h * (1 + 2 * x * f))) * (N * L3(np.linalg.inv(h * (1 + 2 * x * f)), s * (1 + 2 * x * f) + 2 * x * np.einsum('m,ij->mij', df, h)) - n @ Fl(np.linalg.inv(h * (1 + 2 * x * f)), s * (1 + 2 * x * f) + 2 * x * np.einsum('m,ij->mij', df, h)))
    a = (c(d) - c(-d)) / (2 * d); b = R(f * N, f * n + N * df) + (4.0 if not MUT else 3.9) * r * n @ q @ df; worst['conf'] = max(worst['conf'], abs(a - b) / (1 + abs(a)))
    # 2. clock's rate varied: the energy
    v = lambda x: body(**{**J, 'N': N + x * f, 'n': n + x * df}); a = (v(d) - v(-d)) / (2 * d)
    b = R(f, df) - f * r * (kk - tr ** 2 + 2 * Par.Lam) - g4 * f * r * W(p, J['D0']) - g4 * J['Mb'] * gam * f; worst['energy'] = max(worst['energy'], abs(a - b) / (1 + abs(a)))
    # 3. shape varied by f h, at fixed E and spread L
    v = lambda x: body(**{**J, 'h': h * (1 + x * f), 's': s * (1 + x * f) + x * np.einsum('m,ij->mij', df, h)}); a = (v(d) - v(-d)) / (2 * d)
    b = (-0.5 * N * r * f * (kk - tr ** 2) - 2 * tr * sig * r * f + 0.5 * R(f * N, f * n + N * df) + 2 * r * n @ q @ df - 3 * Par.Lam * N * r * f
         + g4 * r * f * (1.5 * (P @ J['y'] - N * W(p, J['D0']) + J['Y'] * J['nu'] + J['kap'] * J['mu']) - 0.5 * N * e * p) + g4 / 2 * J['Mb'] * N * gam * u2 * f); worst['clock'] = max(worst['clock'], abs(a - b) / (1 + abs(a)))
    # 4. momentum of the shape: d/dE, half of it = sqrt(h)(k^ij - k h^ij)
    X = sym(rng.normal(size=(3, 3))); v = lambda x: body(**{**J, 'E': E + x * X}); a = (v(d) - v(-d)) / (2 * d); Pi = r * (q @ k @ q - tr * q); worst['moment'] = max(worst['moment'], abs(a - 2 * np.sum(Pi * X)) / (1 + abs(a)))
say(worst['conf'] < 1e-6, f"gravity by first slopes when only the size changes: R(h; f N) + 4 sqrt(h) h^ij N_i f_j, 40 random metrics: worst {worst['conf']:.1e}")
say(worst['energy'] < 1e-6, f"clock's rate varied: the energy condition as written: worst {worst['energy']:.1e}")
say(worst['clock'] < 1e-6, f"shape varied by its own multiple: as written (this and the energy give the clock's equation): worst {worst['clock']:.1e}")
say(worst['moment'] < 1e-6, f"momentum of the shape is sqrt(h)(k^ij - k h^ij)/(16 pi G): worst {worst['moment']:.1e}")
# how the momentum changes when only the helper does: d/dh at fixed E, spread L, less the same with sigma' and E' = E + tau h (same k)
w5 = 0
for t in range(40):
    J = rnd(); J['y'] = rng.normal(size=3); h, r, q = J['h'], np.sqrt(np.linalg.det(J['h'])), np.linalg.inv(J['h']); tau = rng.normal(); X = sym(rng.normal(size=(3, 3))); d = 1e-5
    J2 = {**J, 'E': J['E'] + tau * h, 'sh': J['sh'] + tau * r}; g = lambda A: (body(**{**A, 'h': A['h'] + d * X}) - body(**{**A, 'h': A['h'] - d * X})) / (2 * d)
    k = kmat(J['N'], h, J['E'], J['sh']); tr = np.trace(q @ k); Pi = r * (q @ k @ q - tr * q); a = g(J2) - g(J); b = np.sum(X * (-2 * tau * Pi - 2 * tr * tau * r * q)); w5 = max(w5, abs(a - b) / (1 + abs(a)))
say(w5 < 1e-6, f"same k_ij, another helper: the shape's momentum changes faster by -2 tau Pi^ij - 2 k tau sqrt(h) h^ij: worst {w5:.1e}")
# ---------------- the push: the exact inequality for two metrics that differ in size alone
low = 1e9; tight = 0
for t in range(20000):
    psi = np.exp(rng.normal() * 0.5); N, N1 = np.exp(rng.normal(size=2) * 0.3); D0 = rng.uniform(0.05, 0.9); A = rng.normal(size=(3, 3)); h = A @ A.T + 0.2 * np.eye(3); r = np.sqrt(np.linalg.det(h)); q = np.linalg.inv(h)
    def fit(N, h, z): # a flux that belongs to the slope z of Y
        w = z / N; e = np.sqrt(w @ np.linalg.inv(h) @ w)
        if e == 0:
            P = rng.normal(size=3); return P / np.sqrt(P @ h @ P) * rng.uniform() * carry(0, D0), 0.0
        return carry(e, D0) * np.linalg.inv(h) @ w / e, e
    z = rng.normal(size=3) * rng.choice([0, 0.01, 1, 5]); z1 = z + rng.normal(size=3) * rng.choice([0, 0.001, 0.1, 1]) if rng.uniform() < 0.8 else 0 * z
    P, e = fit(N, h, z); P1, e1 = fit(N1, psi * h, z1); r1 = psi ** 1.5 * r; p, p1 = np.sqrt(P @ h @ P), np.sqrt(psi * P1 @ h @ P1)
    U, U1 = r * W(p, D0), r1 * W(p1, D0); T, T1 = N * r * heavy(p, D0), N1 * r1 * heavy(p1, D0)
    gap = (r1 * P1 - r * P) @ (z1 - z) - ((psi - 1) * (T1 / psi - T) + (U1 / np.sqrt(psi) - U) * (N1 * np.sqrt(psi) * (1 if not MUT else 1.2) - N)); size = 1e-9 + abs(U) + abs(U1) + abs(T) + abs(T1)
    low = min(low, gap / size)
say(low > -1e-7, f"the push's inequality, 20000 random pairs, slopes zero or not: smallest gap over size {low:.1e} (never below zero)")
# ---------------- the whole identity on a line of places (all fields random, matter chosen so that energy and clock hold)
n = 96; x = np.arange(n) / n; kx = 2j * pi * np.fft.fftfreq(n, 1 / n)
dx = lambda f: np.real(np.fft.ifft(kx.reshape((n,) + (1,) * (f.ndim - 1)) * np.fft.fft(f, axis=0), axis=0))
def smooth(shape=(), a=0.1): return sum(a / (1 + m) * (np.cos(2 * pi * m * x).reshape((n,) + (1,) * len(shape)) * rng.normal(size=shape) + np.sin(2 * pi * m * x).reshape((n,) + (1,) * len(shape)) * rng.normal(size=shape)) for m in range(1, 4))
def symf(A): return 0.5 * (A + np.swapaxes(A, 1, 2))
one3 = np.eye(3)[None]
def geom(h): r = np.sqrt(np.linalg.det(h)); q = np.linalg.inv(h); hx = dx(h); s = np.zeros((n, 3, 3, 3)); s[:, 0] = hx; return r, q, np.array([L3(q[i], s[i]) for i in range(n)]), np.array([Fl(q[i], s[i])[0] for i in range(n)])
I = lambda f: np.mean(f)
h = one3 + symf(smooth((3, 3), 0.15)); N = 1 + smooth((), 0.1); A = symf(smooth((3, 3), 0.5)); r, q, l3, fl = geom(h)
Km = np.einsum('nij,njk->nik', q, A); Km = Km - np.trace(Km, axis1=1, axis2=2)[:, None, None] * one3 / 3; k0 = 1.7; K = Km + k0 / 3 * one3; Y = smooth((), 0.2); Y -= I(r * Y) / I(r)
nu, c1, G = 0.31, 2.3, Par.G; hv = np.abs(smooth((), 0.2)); U = np.abs(smooth((), 0.3)); kk = lambda K: np.einsum('nij,nji->n', K, K)
Rw = lambda geo, f: geo[0] * (f * geo[2] - dx(f) * geo[3])                              # first-slope form with test f
R3r = r * l3 + dx(r * fl)                                                               # sqrt(h) R3
rho = (R3r - r * (kk(K) - k0 ** 2 + 2 * Par.Lam) - g4 * U) / g4                          # M gamma per coordinate volume, from the energy
S = (c1 * r + 2 * dx(r * q[:, 0, 0] * dx(N)) - 2 * r * N * (kk(K) - Par.Lam) - 24 * pi * G * nu * r * Y - g4 * N * r * hv) / (8 * pi * G * N) - rho   # M gamma u^2, from the clock
u2 = S / rho; p2 = 1 / (1 - u2) * u2; rest = rho / np.sqrt(1 + p2 + 0j)                  # may be unphysical; the identity does not mind
def cG(geo, K, p2, k, f): return I(Rw(geo, f) - f * geo[0] * (kk(K) - k ** 2 + 2 * Par.Lam)) - g4 * I(rest * np.sqrt(1 + p2 + 0j) * f)
def cC(geo, K, p2, N, f): return c1 * I(geo[0] * f) - 2 * I(geo[0] * geo[1][:, 0, 0] * dx(N) * dx(f)) - 2 * I(geo[0] * N * f * (kk(K) - Par.Lam)) - 8 * pi * G * I(rest * (np.sqrt(1 + p2 + 0j) + p2 / np.sqrt(1 + p2 + 0j)) * N * f)
tau = smooth((), 0.4); tau -= I(r * tau) / I(r); al = smooth((), 0.4); geo = (r, q, l3, fl)
B2 = kk(Km); be = 2 * k0 ** 2 / 3 - 2 * Par.Lam; S4 = rest * p2 ** 2 / (1 + p2 + 0j) ** 1.5; fac = 8.0 if not MUT else 7.0
T = 2 * I(r * N * q[:, 0, 0] * dx(tau) ** 2) + I(r * N * tau ** 2 * (fac * B2 - 2 * be)) + 8 * pi * G * I((rho + 4 * S - S4) * N * tau ** 2) + 3 * I(r * (c1 - 24 * pi * G * nu * Y) * tau ** 2) - 2 * g4 * I(r * N * hv * tau ** 2)
out = []
for s in (2e-3, 1e-3, 5e-4):
    h2 = h * (1 + 2 * s * tau)[:, None, None]; g2 = geom(h2); K2 = K - 3 * s * tau[:, None, None] * Km; q2 = p2 * (1 - 2 * s * tau); N2 = N + s * al; f = s * al + s * tau * N
    v = cG(g2, K2, q2, k0, f) - cG(geo, K, p2, k0, f) - s * cG(geo, K, p2, k0, tau * f) + 2 * s * (cC(g2, K2, q2, N2, tau) - cC(geo, K, p2, N, tau)) - 144 * pi * G * nu * s ** 2 * I(r * tau ** 2 * Y) - 4 * g4 * s ** 2 * I(tau ** 2 * N * r * hv)
    out.append(np.real(v / s ** 2))
lim = (8 * out[2] - 6 * out[1] + out[0]) / 3
say(abs(lim - np.real(2 * T)) < 1e-4 * abs(T), f"the identity behind the main statement: the equations' differences to second order give {lim:.8f}, the quadratic form says {np.real(2 * T):.8f}")
# ---------------- where nature stands, both footings (a0 from c H0/5.41 with H0 = 67.4 or 73.0)
for name, H0 in (("canonical, H0 = 67.4", 67.4), ("alt, H0 = 73.0", 73.0)):
    H = H0 / 299792.458; r8 = 3 * 0.315 * H * H; a0 = H / 5.41; m, M, y, D0, C = 0.999, 1.001, 1e-4, 0.08, 5e3 / H   # 1/Mpc; slice 5000 Hubble lengths in size
    fq = 4 * pi * 1.0; nu4 = r8 / 2                                                    # 4 pi G nu at most half of 8 pi G rho
    d1 = (34 * nu4 * y + 128 * a0 ** 2 * D0 ** 2 * y ** 2 / m) / (3 * m * r8); d2 = 9 * nu4 ** 2 * M * C ** 2 * y ** 2 / (2 * m ** 3 * r8)
    say(d1 < 1 and d2 < 1, f"{name}: conditions of the main statement, left side over right: {d1:.1e} and {d2:.1e} (must be below 1), for a slice 5000 Hubble lengths in size")
print("ALL OK" if not bad else f"{len(bad)} FAILED"); sys.exit(bool(bad))
