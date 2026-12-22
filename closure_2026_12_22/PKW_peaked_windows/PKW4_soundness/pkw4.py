#!/usr/bin/env python3
"""PKW4: soundness of the peaked-window law. Rows Q0 to Q6 of CANDIDATES.md.
    python3 -B pkw4.py | MUTATE | MUTATE2 -> pkw4[_TAG].out ; exit 0 = every identity and control holds (the word may still be unfavourable)
Units in the pure-number parts: G = a0 = 1. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, warnings
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, mpmath as mp
from numpy.polynomial.legendre import leggauss
warnings.filterwarnings("ignore", message=".*encountered in matmul.*")      # spurious macOS flags; results are checked finite
HERE = os.path.dirname(os.path.abspath(__file__)); TAG = "_MUTATE2" if "MUTATE2" in sys.argv else "_MUTATE" if "MUTATE" in sys.argv else ""
OUT = []; BAD = []; trap = getattr(np, "trapezoid", None) or np.trapz
def P(s=""): print(s, flush=True); OUT.append(str(s))
def chk(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
    return bool(ok)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; Gk, KP = 4.30091e-6, 3.0857e19; AK = {f: a * KP / 1e6 for f, a in FOOT.items()}; cl = 2.99792458e5

# ---------- e(u) by Mellin transform: (extra pull)/g_N of a point mass = D(p) y^-p for e = u^-p; so e^(p) = N(p)/D(p)
mp.mp.dps = 22
def Dp(p, m, nq=36):
    p = mp.mpc(p); t, w = leggauss(nq); qm = mp.sqrt(3) if m else mp.mpf(9); tot = mp.mpc(0); B = [mp.beta(p + 1 + j, mp.mpf(3) / 2 - p) for j in range(4)]
    for ti, wi in zip(t, w):
        q = qm * (ti + 1) / 2; q2 = q * q; c = 1 - q2 / 3; ww = c**m if m else mp.mpf(1); wp = m * c**(m - 1) if m else mp.mpf(0)
        I = [B[j] * mp.hyp1f1(p + 1 + j, mp.mpf(5) / 2 + j, -q2 / 2) for j in range(4)]; L1 = (q2 * I[1] - 3 * I[0]) / 2; L2 = (q2 * q2 * I[3] - 10 * q2 * I[2] + 15 * I[1]) / 2
        tot += qm * wi / 2 * 4 * mp.pi * q2 * (2 * mp.pi)**-1.5 * mp.exp((p - 1) * q2 / 2) * (2 * mp.pi)**(1.5 * p) * (((2 - p) * ww - c * wp) * L1 - wp / 3 * L2)
    return -2 * mp.pi * (2 * mp.pi)**-1.5 * tot / (mp.mpf(1) / 2 * 2**(p - .5) * mp.gamma(p + 1) / mp.gamma(1.5))
Np = lambda p: mp.mpf(.25)**(mp.mpf(.5) - p) / (2 * p) * mp.beta(1 - p, p - mp.mpf(.5))
class Law:
    def __init__(s, m, steep=False):
        w = np.linspace(0, 14, 281); wt = np.full(281, w[1]); wt[0] /= 2; s.m = s.mw = m; kk = {}; s.lg = np.linspace(np.log(1e-13), np.log(1e8), 8000); T = []
        if m: s.A, s.C = float(1 / Dp(.5, m).real), float(1 / Dp(1, m).real); lines = ((.25, s.lg < -1), (1.25, s.lg >= -1))
        else: s.A, s.C = float(1 / Dp(.5, 0, 90).real), 0.; lines = ((.25, s.lg < -1), (.75, s.lg >= -1))
        nq = 36 if m else 90
        for p0, _ in lines: kk[p0] = np.array([complex(Np(mp.mpc(p0, x)) / Dp(mp.mpc(p0, x), m, nq)) for x in w]) * wt / np.pi
        for o in range(3):
            y = np.zeros_like(s.lg)
            for p0, sel in lines:
                p = p0 + 1j * w; L = s.lg[sel]; y[sel] = (np.exp(-np.outer(L, p)) @ (kk[p0] * (-p)**o)).real + (s.A * (-.5)**o * np.exp(-.5 * L) if p0 == .25 else s.C * (-1.)**o * np.exp(-L))
            T.append(y)
        if steep:      # MUTATE2: e -> e/(1+u)
            u = np.exp(s.lg); g, g1, g2 = 1 / (1 + u), -u / (1 + u)**2, -u * (1 - u) / (1 + u)**3; T = [T[0] * g, T[1] * g + T[0] * g1, T[2] * g + 2 * T[1] * g1 + T[0] * g2]
        s.T = T
    def ev(s, u):
        L = np.log(np.maximum(u, 1e-300)); d = s.lg[1] - s.lg[0]; x = np.clip((L - s.lg[0]) / d, 0, len(s.lg) - 1.001); i = x.astype(int); f = x - i; lo = L < s.lg[0]; ex = np.exp(-.5 * (L - s.lg[0]))
        return [np.where(lo, t[0] * np.where(lo, ex, 1), (1 - f) * t[i] + f * t[i + 1]) for t in s.T]
    def first(s, r, c, rs):      # W/r^2, W_r/r, W_p/r
        e, e1, _ = s.ev(r * rs); m = s.mw; cp = np.maximum(c, 0)
        if m == 0: return e, 2 * e + e1, 0 * e
        w, wp = cp**m, m * cp**(m - 1); return e * w, (2 * e + e1) * w - c * e * wp, e * wp
    def hess(s, r, c, rs):       # W_rr, W_rp, W_pp of W = r^2 e(u) (p/r)^m, p > 0
        e, e1, e2 = s.ev(r * rs); m = s.m; k = 2 - m; cp = np.maximum(c, 0)
        if m == 0: return 2 * e + 3 * e1 + e2, 0 * e, 0 * e
        return (k * (k - 1) * e + (2 * k - 1) * e1 + e2) * cp**m, m * (k * e + e1) * cp**(m - 1), m * (m - 1) * e * cp**(m - 2)
LAW = {m: Law(m, TAG == "_MUTATE2") for m in (3, 4, 0)}
if TAG == "_MUTATE": LAW[3].mw = 1
nu = lambda y: .5 + np.sqrt(.25 + 1 / y)

P("== Q0. The free function e(u)")
def pull(law, M, x, rb=0., smin=1e-8, smax=1e10, n=900, eps=.01):   # G = a0 = 1: extra inward pull at x from mass M in an even medium rb, windows smin < s < smax
    ls = np.arange(np.log(max(smin, 1e-5 * x * x)), np.log(smax), .035); w = np.full(len(ls), .035); w[[0, -1]] /= 2; ph = np.zeros(2); xs = x * np.array([1 - eps, 1 + eps]); t, wt = leggauss(n)
    for l, dw in zip(ls, w):
        s = np.exp(l); q = np.sqrt(3 if law.m else 100) if rb == 0 else np.sqrt(3); a, b = max(0., x * (1 - eps) - 9 * np.sqrt(s)), q * np.sqrt(s)
        if a >= b: continue
        r = a + (b - a) * (t + 1) / 2; dr = wt * (b - a) / 2; K = (2 * np.pi * s)**-1.5 * np.exp(-r * r / 2 / s); rho = M * K + rb; c = M * K * (1 - r * r / 3 / s) / rho; _, Wr, Wp = law.first(rho, c, np.sqrt(s))
        for i, X in enumerate(xs):
            C = (2 * np.pi * s)**-1.5 * s / (2 * r * X); E1, E2 = np.exp(-(r - X)**2 / 2 / s), np.exp(-(r + X)**2 / 2 / s); k0 = C * (E1 - E2); k2 = C * (((r - X)**2 / s - 1) * E1 - ((r + X)**2 / s - 1) * E2) / s
            ph[i] += dw * s * np.sum(4 * np.pi * r * r * dr * rho * (Wr * k0 - s / 3 * Wp * k2))
    return -2 * np.pi * (ph[1] - ph[0]) / (2 * eps * x)
Z = None; ok0 = {}
for m in (3, 4, 0):
    d = []
    for y in (1e-4, 1e-2, .1, 1., 10., 100.): x = y**-.5; d.append((y + pull(LAW[m], 1., x)) / (y * nu(y)) - 1)
    ok0[m] = chk(f"Q0_m{m}", max(map(abs, d)) < 1e-3, f"point mass, pull over the law - 1 at g_N/a0 = 1e-4 .. 100: " + ", ".join(f"{z:+.0e}" for z in d) + f"; e = {LAW[m].A:.4f}/sqrt(u) thin" + (f", {LAW[m].C:.4f}/u dense" if m else ""))
try:
    sys.path.insert(0, os.path.join(HERE, "..", "quick_look")); from peak import BSpline, T as KT
    ZZ = np.load(os.path.join(HERE, "..", "quick_look", "laws.npz")); us = np.geomspace(1e-6, 1e4, 11)
    for m in (3, 4): P(f"   m = {m}: peak.py's e over this one - 1 at u = 1e-6, 1e-5 .. 1e4: " + ", ".join(f"{float(BSpline(KT, ZZ[str(m)], 3)(np.log(u)))/np.sqrt(u)/LAW[m].ev(np.array([u]))[0][0]-1:+.0e}" for u in us))
except Exception as ex: P(f"   peak.py not compared: {type(ex).__name__}")

P("\n== Convexity, window by window")
P("   W = rho^2 e(u) c^m has det(Hessian) = m(m-1) e^2 c^(2m-2) Q(u), Q = f'' + (m-2-f')(1+f')/(m-1), f = ln e, ' = d/dln u. Newton + W: det = m(m-1) e c^(m-2) (2 + e c^m Q).")
uu = np.geomspace(1e-8, 1e6, 6000); CONV = {}; BND = {}
for m in (3, 4):
    e, e1, e2 = LAW[m].ev(uu); f1 = e1 / e; f2 = e2 / e - f1**2; Q = f2 + (m - 2 - f1) * (1 + f1) / (m - 1); neg = Q < -1e-7; CONV[m] = not neg.any(); BND[m] = float((e * Q / 2).min())
    W2 = e * (2 + 0 * uu); P(f"   m = {m}: Q < 0 " + (f"for u from {uu[neg].min():.3g} to {uu[neg].max():.3g}, least {Q.min():.3f}" if neg.any() else "nowhere") + f"; so on EVERY background S >= min(e Q)/2 = {BND[m]:+.4f} (c <= 1), and 1 + S >= {1+BND[m]:.4f}")
Q1 = {m: chk(f"Q1_m{m}", 1 + BND[m] > 0, f"Newton plus extra positive on every background, at every wavelength, by the bound (at least {1+BND[m]:.3f} of Newton's)") for m in (3, 4)}

# ---------- quadratic forms on backgrounds made of Gaussians
def geo(law, dim, comps, ts, k=0., rb=0., cut=0., scale=1.):
    """dim = 1 sheet, 2 thread, 3 lump: transverse Gaussians. comps (mass, b); ripples: transverse Gaussians of widths ts times cos(k x) along. returns extra form A, Newton form N"""
    ts = np.asarray(ts, float); n = len(ts); A, N = np.zeros((n, n)), np.zeros((n, n)); tm = min(ts.min(), min(b for _, b in comps)); bm = max(ts.max(), max(b for _, b in comps)); hi = max(bm * 1e4, 1.) if k == 0 else 40 / k**2
    ls = np.linspace(np.log(max(min(tm, hi) * 1e-4, cut**2)), np.log(max(hi, cut**2 * 50)), 330); d = ls[1] - ls[0]; g_ = np.linspace(0, 1, 420)[1:]; om = {1: 2., 2: 2 * np.pi, 3: 4 * np.pi}[dim]
    for l in ls:
        s = np.exp(l); R = 7 * np.sqrt(s + bm); a = np.sqrt(s + tm); r = a * np.sinh(g_ * np.arcsinh(R / a)); dr = np.gradient(r); vol = om * r**(dim - 1) * dr * s * d * np.exp(-k * k * s)
        g = lambda b: (2 * np.pi * (s + b))**(-dim / 2) * np.exp(-r * r / 2 / (s + b)); pf = lambda b: s / 3 * (dim - r * r / (s + b)) / (s + b)
        rho = rb + sum(M * g(b) for M, b in comps); p = sum(M * g(b) * pf(b) for M, b in comps); ok = rho > 1e-250; rr = np.where(ok, rho, 1.); h = law.hess(rr, np.where(ok, p / rr, 0), np.sqrt(s)); w = vol * ok
        D = np.array([g(t) for t in ts]); Pp = np.array([g(t) * (pf(t) + s * k * k / 3) for t in ts]); X = (D * (h[1] * w)) @ Pp.T; A += (D * (h[0] * w)) @ D.T + X + X.T + (Pp * (h[2] * w)) @ Pp.T; N += 2 * (D * vol) @ D.T
    return A, N
def worst(A, N):
    q = np.sqrt(np.diag(N)); A, N = A / q / q[:, None], N / q / q[:, None]; w, V = np.linalg.eigh(N); kp = w > 1e-7; X = V[:, kp] / np.sqrt(w[kp]); v = np.linalg.eigvalsh(X.T @ A @ X); assert np.isfinite(v).all(); return v[0], v[-1]
P("\n== Q1, Q2 in places (S = extra over Newton's second variation; G = a0 = 1)")
P("   even medium: p = 0, so for m = 3 and 4 all three second derivatives vanish: S = 0 exactly at every wavelength. The plain soft window (m = 0) has S > 0 there.")
low = {3: 9., 4: 9., 0: 9.}
def note(m, v): low[m] = min(low[m], v)
for m in (3, 4):
    for S0 in (.01, .1, 1., 10., 100.):
        row = []
        for k in (.1, .3, 1., 3., 10.): a, n = geo(LAW[m], 1, [(S0, 1.)], [1.], k); v = worst(*geo(LAW[m], 1, [(S0, 1.)], np.geomspace(.1, 10, 7), k))[0]; row.append(f"{a[0,0]/n[0,0]:.3g} ({v:.1e})"); note(m, v)
        if m == 3: P(f"   sheet, Sigma G/a0 = {S0:g}, thickness 1, k = 0.1 .. 10: S of the sheet's own ripple (least over vertical shapes): " + ", ".join(row))
    for S0 in (.01, .1, 1., 10., 100.):
        row = []
        for k in (.1, .3, 1., 3.): a, n = geo(LAW[m], 2, [(S0, 1.)], [1.], k); v = worst(*geo(LAW[m], 2, [(S0, 1.)], np.geomspace(.1, 10, 7), k))[0]; row.append(f"{a[0,0]/n[0,0]:.3g} ({v:.1e})"); note(m, v)
        if m == 3: P(f"   thread, G lambda/(a0 b) = {S0:g}, k = 0.1 .. 3: " + ", ".join(row))
    row = []
    for mu in (.01, .1, 1., 10., 100., 1e3): a, n = geo(LAW[m], 3, [(mu, 1.)], np.geomspace(.03, 300, 12)); v = worst(a, n); row.append(f"{v[0]:.1e} to {v[1]:.2g}"); note(m, v[0])
    P(f"   m = {m}, lone lump, core and surroundings together, G M/(a0 b) = 0.01, 0.1 .. 1e3: least and largest S over round ripples: " + ", ".join(row))
rng = np.random.default_rng(20261222); cnt = 0; worstS = {3: 9., 4: 9.}
NR = 12 if TAG else 160
for i in range(NR):
    dim = int(rng.integers(1, 4)); nc = int(rng.integers(1, 4)); comps = [(10**rng.uniform(-1, 3), 10**rng.uniform(-2, 2)) for _ in range(nc)]; rb = 10**rng.uniform(-6, 0) if rng.random() < .5 else 0.; k = 0. if dim == 3 else 10**rng.uniform(-1.5, 1)
    for m in (3, 4): v = worst(*geo(LAW[m], dim, comps, np.geomspace(.02, 200, 11), k, rb))[0]; worstS[m] = min(worstS[m], v); note(m, v)
P(f"   {NR} random backgrounds (one to three nested Gaussians, sheet, thread or lump, half of them in an even medium), 11 ripple shapes each: least S {worstS[3]:+.1e} (m = 3), {worstS[4]:+.1e} (m = 4)")
lq = np.linspace(np.log(1e-3), np.log(1e4), 1500)
def well(m):      # centre of a point lump: u = 0.0635/s; ripple g(ln s) times the lump. Cost W_pp part 6 c e (2/3)^2 g'^2 (m = 3: m(m-1)), gain e c^m Q g^2; weight e s^-1/2
    s = np.exp(lq); e, e1, e2 = LAW[m].ev((2 * np.pi)**-1.5 / s); f1 = e1 / e; Q = e2 / e - f1**2 + (m - 2 - f1) * (1 + f1) / (m - 1); w = e * s**-.5; d = lq[1] - lq[0]; n = len(lq); a = m * (m - 1) * 4 / 9 * .5 * (w[1:] + w[:-1]) / d**2
    H = np.diag(w * Q) + np.diag(np.r_[a, 0] + np.r_[0, a]) - np.diag(a, 1) - np.diag(a, -1); q = np.sqrt(w); return np.linalg.eigvalsh(H / q / q[:, None])[0]
P(f"   why the negative band does not show: a ripple cannot sit in one window size alone. At a lump's centre the cost of confining it in ln s against the band's gain leaves the lowest value at {well(3):+.1e} (m = 3), {well(4):+.1e} (m = 4)")
Q2avg = {m: low[m] > -1e-12 for m in (3, 4)}; Q2 = {m: Q2avg[m] and CONV[m] for m in (3, 4)}
for m in (3, 4): P(f"{'PASS' if Q2avg[m] else 'FAIL'} Q2a_m{m}: extra part never negative on average in any place tried, least S {low[m]:+.1e} (rounding is about 1e-15)"); P(f"{'PASS' if CONV[m] else 'MISS'} Q2b_m{m}: the convexity test (which would prove it for every background)")

P("\n   second route: energy of a rippled sheet summed on a grid, second difference in the ripple, against the formula")
def grid(law, S0, k, eps=.02):
    out = []
    for ep in (-eps, 0., eps):
        ls = np.linspace(np.log(1e-4 / k**2), np.log(40 / k**2), 300); tot = 0.
        z = np.linspace(-8, 8, 401); x = np.arange(64) / 64 * 2 * np.pi / k
        for l in ls:
            s = np.exp(l); V = 1 + s; zz = z * np.sqrt(V); g = S0 * np.exp(-zz**2 / 2 / V) / np.sqrt(2 * np.pi * V); q = ep * np.exp(-k * k * s / 2) * np.cos(k * x); r = g[:, None] * (1 + q); p = s / 3 * g[:, None] * ((1 - zz**2 / V)[:, None] / V * (1 + q) + k * k * q)
            tot += s * (ls[1] - ls[0]) * np.mean((r * r * law.first(r, p / r, np.sqrt(s))[0]).sum(0)) * (zz[1] - zz[0])
        out.append(tot)
    nw = trap(np.exp(ls) * np.exp(-k * k * np.exp(ls)) / np.sqrt(4 * np.pi * (1 + np.exp(ls))), ls) * S0**2          # Newton: mean of rho_1^2 = 1/2, times 2
    return (out[0] + out[2] - 2 * out[1]) / eps**2 / nw
bad2 = 0.
for S0, k in ((.05, .3), (.05, 1.), (1., 1.), (10., .3)): a, n = geo(LAW[3], 1, [(S0, 1.)], [1.], k); g = grid(LAW[3], S0, k); bad2 = max(bad2, abs(g / (a[0, 0] / n[0, 0]) - 1)); P(f"   Sigma {S0:g}, k {k:g}: formula {a[0,0]/n[0,0]:.4f}, grid {g:.4f}")
R2r = chk("Q2_route2", bad2 < .02, f"the two agree to {bad2:.1e}") if TAG != "_MUTATE" else True

P("\n== Q3. Is the energy bounded below?")
P("   c <= 1 for matter of positive density (a smoothed density is a mixture of Gaussians: -s Lap rho_s/rho_s = 3 - <q^2>), so 0 <= weight <= 1; rho_s <= M (2 pi s)^(-3/2);")
ub = np.geomspace(1e-10, 1e7, 3000); BD = {}
for m in (3, 4):
    e = LAW[m].ev(ub)[0]; ue = np.maximum.accumulate(ub * e); s_ = np.geomspace(1e-12, 1e6, 4000); bd = 2 * np.pi * trap(s_ * s_**-.5 * np.interp(np.log((2 * np.pi)**-1.5 / s_), np.log(ub), ue), np.log(s_)); BD[m] = bd
    r = np.linspace(0, np.sqrt(3), 400)[None, :]; ls = np.linspace(np.log(1e-9), np.log(1e6), 700); s = np.exp(ls)[:, None]; w_, _, _ = LAW[m].first((2 * np.pi * s)**-1.5 * np.exp(-r * r / 2), 1 - r * r / 3, np.sqrt(s)); lone = 2 * np.pi * trap(s[:, 0] * trap(4 * np.pi * r * r * s**1.5 * ((2 * np.pi * s)**-1.5 * np.exp(-r * r / 2))**2 * w_, r[0], axis=1), ls)
    P(f"   m = {m}: extra energy of ANY arrangement of mass M is above -{bd:.1f} G M^2/r_M (r_M^2 = GM/a0, windows up to 1000 r_M; grows as the log of that, as in every such law); one point has -{lone:.1f}")
fin = all(np.isfinite(b) for b in BD.values()); bs = np.geomspace(1e-3, 1e3, 25); st = {}
for m in (3, 4):
    U_ = []
    for b in bs:
        ls = np.linspace(np.log(1e-6 * min(b, 1)), np.log(1e8), 600); s = np.exp(ls)[:, None]; r = np.linspace(0, np.sqrt(3), 300)[None, :]; V = s + b; rho = (2 * np.pi * V)**-1.5 * np.exp(-r * r / 2); w_, _, _ = LAW[m].first(rho, s / V * (1 - r * r / 3), np.sqrt(s)); U_.append(-1 / np.sqrt(4 * np.pi * b) - 2 * np.pi * trap(s[:, 0] * trap(4 * np.pi * r * r * V**1.5 * rho**2 * w_, r[0], axis=1), ls))
    lb = np.log(bs); d1 = np.gradient(U_, lb); d2 = np.gradient(d1, lb); st[m] = float(((d1 + d2) / d1)[2:-2].min())
Q3 = {m: chk(f"Q3_m{m}", fin and st[m] > 0, f"bounded at fixed mass whatever the shape: no gain without end from lumps, threads or rings; a still round gas ball (5/3) is stable at every size (least breathing value {st[m]:.2f}; Newton 0.50)") for m in (3, 4)}

P("\n== Q4. Break-up of discs (own line: speed needed to hold the disc at most 1.25 of the plain algebraic law's)")
CASES = (("faint disc", 5., .3, 21., .05), ("the Sun's place", 44.3, .3, 37., None), ("bright inner disc", 500., .3, 118., None)); gNr = {"the Sun's place": 170.**2 / 8.2, "bright inner disc": 200.**2 / 3.}; Q4 = {}; SK = {}
ks = np.geomspace(.2, 40, 26)
def Sdisc(law, Sg, h, a0, k):
    sc = Gk * Sg * 1e6 / a0; a, n = geo(law, 1, [(sc, h * h)], [h * h], k, cut=.024); return a[0, 0] / geo(law, 1, [(sc, h * h)], [h * h], k)[1][0, 0]
for f in FOOT:
    a0 = AK[f]
    for nm, Sg, h, kap, y in CASES:
        y = y or gNr[nm] / a0; y = y * (AK["canonical"] / a0) if nm == "faint disc" else y; Th = []
        for k in ks: s = np.exp(np.linspace(np.log(1e-6 / k**2), np.log(40 / k**2), 600)); Th.append(2 * k * trap(s * np.exp(-k * k * s) / np.sqrt(4 * np.pi * (s + h * h)), np.log(s)))
        base = 2 * np.pi * Gk * Sg * 1e6 * ks * np.array(Th); alg = nu(y) - 1 / (2 * y * np.sqrt(.25 + 1 / y)); E = {"Newton": 0 * ks, "algebraic": 0 * ks + alg - 1}
        for m in (0, 3, 4): E[f"m = {m}"] = np.array([Sdisc(LAW[m], Sg, h, a0, k) for k in ks])
        sig = {q: float(np.sqrt(max(((base * (1 + z) - kap**2) / ks**2).max(), 0))) for q, z in E.items()}; rate = {q: float(np.sqrt(max((base * (1 + z) - kap**2).max(), 0))) for q, z in E.items()}
        SK[(f, nm)] = E["m = 3"]; r3 = sig["m = 3"] / sig["algebraic"]; r4 = sig["m = 4"] / sig["algebraic"]; Q4[(f, 3)] = Q4.get((f, 3), True) and r3 <= 1.25; Q4[(f, 4)] = Q4.get((f, 4), True) and r4 <= 1.25
        P(f"   {f}, {nm} ({Sg:g} Msun/pc^2, g_N/a0 {y:.2f}): speed needed, km/s: " + ", ".join(f"{q} {v:.1f}" for q, v in sig.items()) + f"; m = 3 over algebraic {r3:.2f}, m = 4 {r4:.2f}")
        P(f"      S of m = 3 at 1/k = 5, 1.5, 0.5, 0.15, 0.05 kpc: " + ", ".join(f"{np.interp(np.log(1/z), np.log(ks), E['m = 3']):.2g}" for z in (5, 1.5, .5, .15, .05)) + f"; algebraic {alg-1:.2g} at all; fastest growth with no random speed, over algebraic: {rate['m = 3']/rate['algebraic']:.2f}")

P("   information only, added after the numbers: real speeds, stars and gas together. Largest 2 pi G k T (1 + S) Sum Sigma/(kappa^2 + k^2 c^2); below 1 the disc holds:")
for f in FOOT:
    for nm, comp, h, kap in (("faint disc", ((5., 8.),), .3, 21.), ("the Sun's place", ((33., 35.), (11.3, 8.)), .3, 37.), ("bright inner disc", ((450., 60.), (50., 10.)), .3, 118.)):
        T_ = np.array([2 * k_ * trap(np.exp(np.linspace(np.log(1e-6 / k_**2), np.log(40 / k_**2), 600)) * np.exp(-k_ * k_ * np.exp(np.linspace(np.log(1e-6 / k_**2), np.log(40 / k_**2), 600))) / np.sqrt(4 * np.pi * (np.exp(np.linspace(np.log(1e-6 / k_**2), np.log(40 / k_**2), 600)) + h * h)), np.linspace(np.log(1e-6 / k_**2), np.log(40 / k_**2), 600)) for k_ in ks])
        q_ = 2 * np.pi * Gk * 1e6 * ks * T_ * sum(a / (kap**2 + ks**2 * b * b) for a, b in comp); P(f"      {f}, {nm}: Newton {q_.max():.2f}, m = 3 {(q_*(1+SK[(f, nm)])).max():.2f}")

P("\n== Q5. Two near bodies and their surroundings")
kk = np.array([3., 10., 30., 100.]); Sh = [geo(LAW[3], 1, [(.05, 1.)], [1.], k) for k in kk]; Sh = np.array([a[0, 0] / n[0, 0] for a, n in Sh]); sl = np.polyfit(np.log(kk[1:]), np.log(np.abs(Sh[1:])), 1)[0]
P(f"   thin sheet, uncut, S at k h = 3, 10, 30, 100: " + ", ".join(f"{z:.1e}" for z in Sh) + f": falls as k^{sl:.2f} (hand: -1.5): the force between small ripples goes back to Newton's")
for y in (1., 100.):
    x = y**-.5; p0 = pull(LAW[3], 1., x); P(f"   one body's own pull at g_N/a0 = {y:g}, even medium of b times (mass / distance^3): change of the extra pull: " + ", ".join(f"b {b:g}: {pull(LAW[3], 1., x, b/x**3)/p0-1:+.1e}" for b in (1e-4, 1e-3, 1e-2, 1e-1)))
P("   So the extra pull of a body IS weakened by an even medium around it, far more than in proportion to b, because wide windows count. (Newton's part never changes.) Galaxies in the mean density of today, if the windows read the full density:")
for f in FOOT:
    for nm, rb in (("ordinary matter 6.7", 6.7), ("all matter 43", 43.)):
        o = []
        for M in (1e9, 1e10, 1e11): rM = np.sqrt(Gk * M / AK[f]); o.append(", ".join(f"{pull(LAW[3], 1., R / rM, rb * rM**3 / M) / pull(LAW[3], 1., R / rM) - 1:+.0%}" for R in (30., 100., 300.)))
        P(f"      {f}, {nm} Msun/kpc^3: change of the extra pull at 30, 100, 300 kpc for 1e9 | 1e10 | 1e11 Msun: " + " | ".join(o))
Q5 = {}; FR = {}
for f in FOOT:
    a0 = AK[f]; rM = np.sqrt(Gk / a0); L = .024 / rM; x = .05 * L; a_ = pull(LAW[3], 1., x, smin=L * L, eps=.02); sat = 9.54 * 4.8481e-9 / rM; ps = a_ * sat / x; frac = ps * sat**2; r100 = a_ / x * (100 * 4.8481e-9 / rM)**3; FR[f] = frac
    Q5[f] = r100 < 1e-6 and sl < -1; P(f"   {f}, cut at 24 pc, a lone star of 1 Msun: extra over Newton {r100:.1e} at 100 AU, {frac:.1e} at Saturn ({ps*FOOT[f]:.1e} m/s^2, line 6.9e-15); it grows as distance cubed. Uncut the star would have the whole law, a0 at Saturn")
    chk(f"Q5_{f}", Q5[f], "with the cut, the pull between near bodies is Newton's, whatever stands around")

P("\n== Q6. The actions of BLW5 with this law")
src = open(os.path.join(HERE, "..", "..", "BLW_window_law", "BLW5_relativity", "blw5.py")).read(); import sympy as sp
ns = {"sp": sp}; exec(src[src.index("al, be, ze"):src.index("RES = {}")], ns); S, k, lam, om, r_, rc_ = (ns[q] for q in ("S", "k", "lam", "om", "r", "rc_")); modes = {}; okA = True; un = -1 / (2 * k**2)
for q in ("W1", "W3", "W4"):
    A, s, v = ns["solve"](q); so = [sp.simplify(z) for z in A.LUsolve(-s)]; Phi = sp.simplify((so[0] - sp.I * om * so[1]) / un); st0 = sp.expand(Phi.subs(om, 0)); slip = sp.simplify((so[0] - sp.I * om * so[1] + so[2]).subs(om, 0)); w = sp.solve(sp.numer(sp.together(A.det())), om**2) if A.det().has(om) else []; modes[q] = (Phi, w)
    okA &= slip == 0 and sp.simplify(st0 - (1 + S) * r_ - (rc_ if q == "W4" else 0)) == 0; P(f"   {q}: at rest Phi = {st0} (times Newton's factor), slip {slip}, waves omega^2 = {w or 'none'}")
chk("Q6_static", okA, "E[phi] is any functional of the slice's matter (Lap phi), so the static limit is this law exactly and light bends as mass pulls; the traceless curvature is untouched, so gravity waves move at c")
P("   What is new. The windows must read the FULL density. Lap phi alone gives the contrast rho - mean, which passes through zero in voids while p > 0; there c has no bound and W grows as (contrast)^(-3/2):")
for z in (1., 1e-1, 1e-2, 1e-3): P(f"      p fixed at 1, density read {z:g}: W = {float((z*z*LAW[3].first(np.array([z]), np.array([1/z]), 1.)[0])[0]):.3g}")
P("   Cure: add the slice mean of the density (one more global quantity). Then rho_s > 0 and c <= 1 in W3 and W4, where phi follows matter alone; in W1 the clock's wave adds to Lap phi, and in empty places could drive it below zero.")
P("   Even universe: p = 0, E = 0, and it stays zero to second order in ripples: the expansion law and linear growth are untouched. In W1 the clock's wave then has no linear form there (energy about |eta|^(3/2)): stiff, positive, but not an ordinary wave.")
def packet(mu, R, b):      # test ripple: a small round lump of width b at distance R from a point-like mass mu; axisymmetric sums
    A = N = 0.; ls = np.linspace(np.log(b * 1e-2), np.log(1e3 * (R * R + b)), 110); t, w = leggauss(40)
    for l in ls:
        s = np.exp(l); V = s + b; h = 6 * np.sqrt(V); z = R + h * np.linspace(-1, 1, 81); q = h * (t + 1) / 2; Zg, Rg = np.meshgrid(z, q, indexing="ij"); dv = 2 * np.pi * Rg * (z[1] - z[0]) * w[None, :] * h / 2 * s * (ls[1] - ls[0]); s1 = s + 1e-4 * R * R
        r2 = Zg**2 + Rg**2; rho = mu * (2 * np.pi * s1)**-1.5 * np.exp(-r2 / 2 / s1); c = s / s1 * (1 - r2 / 3 / s1); ok = rho > 1e-250; H_ = LAW[3].hess(np.where(ok, rho, 1.), np.where(ok, c, 0.), np.sqrt(s)); d2 = (Zg - R)**2 + Rg**2; D = (2 * np.pi * V)**-1.5 * np.exp(-d2 / 2 / V); a = s / V * (1 - d2 / 3 / V)
        A += np.sum(dv * ok * D * D * (H_[0] + 2 * a * H_[1] + a * a * H_[2])); N += np.sum(dv * 2 * D * D)
    return A / N
R6 = {}
for f in FOOT:
    a0 = AK[f]; row = []; mx = 0.
    for M in (1e9, 1e10, 1e11):
        u_ = []
        for R in (30., 100., 300.): rM = np.sqrt(Gk * M / a0); z = max(packet(1., R / rM, (g_ * R / rM)**2) for g_ in (.1, .3, 1.)); u_.append(3 * z * (600 / cl)**2); mx = max(mx, u_[-1])
        row.append(", ".join(f"{z:.0e}" for z in u_))
    R6[f] = mx < .1; P(f"   {f}: W1, galaxy at 600 km/s, change of the extra pull (3 S v^2/c^2, largest S over ripple sizes) at 30, 100, 300 kpc: 1e9 | 1e10 | 1e11 Msun: " + " | ".join(row) + "; W3, W4: of order v^2/c^2 = 4e-06")
    P(f"      frame numbers at Saturn with the cut: alpha1 {-8*FR[f]:.0e}, alpha2 {-FR[f]:.0e} (lines 1e-4, 4e-7); without it alpha2 = {-FOOT[f]/6.52e-5:.1e}: FAILS")

P("\n== Words (member with the cut at 24 pc)"); NM = {"Q0": "Q0 (law around a point mass)", "Q1": "Q1 (total second variation)", "Q2": "Q2 (extra part alone: time field's own wave)", "Q3": "Q3 (energy bound)", "Q4": "Q4 (disc break-up)", "Q5": "Q5 (near bodies)", "Q6": "Q6 (actions)"}
for f in FOOT:
    for m in (3, 4):
        w = {}
        for q in ("W1", "W3", "W4"):
            miss = [n for n, ok in (("Q0", ok0[m]), ("Q1", Q1[m]), ("Q2", q != "W1" or Q2[m]), ("Q3", Q3[m]), ("Q4", Q4[(f, m)]), ("Q5", Q5[f]), ("Q6", okA and (q != "W1" or R6[f]))) if not ok]; w[q] = "HEALTHY AT A PRICE" if not miss else "FAILS AT " + ", ".join(NM[z] for z in miss)
            P(f"   {f:9s} m = {m} {q}{' (post hoc in BLW5)' if q == 'W4' else ''}: {w[q]}" + ("  [on the average test alone Q2 would be met]" if q == "W1" and Q2avg[m] and not Q2[m] else ""))
        lw = w["W3"]; lw = w["W1"] if w["W1"].startswith("HEALTHY") else lw; P(f"   {'LANE WORD' if m == 3 else 'beside    '} {f} m = {m}: {lw}")
P(f"\n{len(BAD)} FAIL {BAD}"); open(os.path.join(HERE, f"pkw4{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if not BAD else 1)
