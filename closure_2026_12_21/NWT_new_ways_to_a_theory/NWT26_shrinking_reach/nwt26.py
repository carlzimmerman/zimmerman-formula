#!/usr/bin/env python3
"""NWT26: a law on baryons only whose reach shrinks into the past (CANDIDATES.md).  python3 -B nwt26.py -> nwt26.out, pass_table.tsv ;  MUTATE: no extra pull in the growth equation, exit 1.
Copied and adapted: web field, growth recipe (nwt9.py); shooting profile, wave matrices with the range term (NWT9R review_check.py).
Information only. Footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import lambertw
MUT = "MUTATE" in sys.argv[1:]; TAG = "_MUTATE" if MUT else ""; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def control(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22
Om, h, fb = 0.315, 0.674, 1 / 6.41; H0 = h * 1e5 / MPC; hc = H0 / C * MPC; FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
E2 = lambda a: Om / a ** 3 + 1 - Om; En = lambda z, n: E2(1 / (1 + z)) ** (n / 2)
W = lambda y: np.sqrt(0.25 + 1 / y) - 0.5; Wm = lambda y: W(y) - 1 / y / (6 * np.sqrt(0.25 + 1 / y))
NS = (4, 6, 8, 10, 12); LX = np.arange(0, 10.01, 0.25); LAM, LOWN = 9.2e-4, 0.014
P(f"NWT26{' MUTATE (no extra pull in the growth equation)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")

# ---- static: everything depends on m = xi E(z)^n only
def profile(M, m, a0, r0=1e-3):
    c = 4.5 * m * (H0 / C) ** 2; u0, u1 = math.log(r0 * MPC), math.log(30 * MPC)
    def rhs(t, y): R = math.exp(t); g = G * y[0] / R ** 2; return [R ** 3 * c * y[1] / G, R * W(g / a0) * g if g > 1e-24 else 0.0]
    e1 = lambda t, y: y[0] - 1e-6 * M; e1.terminal = True; e2 = lambda t, y: y[1]; e2.terminal = True
    shoot = lambda e0: solve_ivp(rhs, (u0, u1), [M, e0], events=[e1, e2], rtol=1e-8, atol=[1e-9 * M, 1e-3], dense_output=True)
    lo, hi = -1e14, 0.0
    for _ in range(55):
        q = 0.5 * (lo + hi); s = shoot(q)
        if len(s.t_events[1]) or (s.status == 0 and s.y[1, -1] > -1): hi = q
        else: lo = q
    s = shoot(lo); return s, lo
def ratio(M, m, a0, R):
    s, _ = profile(M, m, a0); src = lambda R_: float(s.sol(math.log(R_ * MPC))[0]) if math.log(R_ * MPC) < s.t[-1] else 0.0
    R = np.atleast_1d(R); out = []
    for R_ in R:
        g0 = G * M / (R_ * MPC) ** 2; g = G * src(R_) / (R_ * MPC) ** 2; out.append(W(g / a0) * g / (W(g0 / a0) * g0) if g > 0 else 0.0)
    return np.array(out)
def source(M, m, a0, R): s, _ = profile(M, m, a0); return float(s.sol(math.log(R * MPC))[0]) / M if math.log(R * MPC) < s.t[-1] else 0.0
RR = np.geomspace(0.01, 20, 60)
def reach(M, m, a0):
    q = ratio(M, m, a0, RR); i = int(np.argmax(q < 0.9)); return 20.0 if q.min() >= 0.9 else (0.01 if i == 0 else float(np.interp(-0.9, -q[i - 1:i + 1], RR[i - 1:i + 1])))
mroot = lambda f, lo, hi: 10 ** brentq(f, lo, hi, xtol=0.005)

# ---- growth, all pairs at once (RK4), xi E^n carried through every step
kv = np.geomspace(1e-5, 1e2, 6000); itg = lambda F: float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(kv))); q_ = kv / (Om * h * h)
T = np.log(1 + 2.34 * q_) / (2.34 * q_) * (1 + 3.89 * q_ + (16.1 * q_) ** 2 + (5.46 * q_) ** 3 + (6.71 * q_) ** 4) ** -0.25; Pk = kv ** 0.965 * T ** 2; xw = kv * 8 / h
Pk *= 0.81 ** 2 / itg(Pk * (3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3) ** 2 * kv ** 2 / (2 * math.pi ** 2)); GR = 1.5 * H0 ** 2 * Om * math.sqrt(itg(Pk / (2 * math.pi ** 2))) * MPC
def rhsg(t, y, std, dtot0, a0, kM, xi, n, fac):
    a = math.exp(t); e2 = E2(a); om = Om / a ** 3 / e2; f = 2 - 1.5 * om; g = 1.5 * om * ((1 - fb) * y[0] + fb * y[1]); ex = 0.0
    if std is not None and not MUT:
        D = ((1 - fb) * std[0] + fb * std[1]) / dtot0; dn = np.maximum(y[1] / max(std[1], 1e-30), 1e-3); yy = np.maximum(fac * fb * GR * D / a ** 2 * dn / a0, 1e-9)
        kp = kM / a; ex = 1.5 * om * fb * y[1] * kp ** 2 / (kp ** 2 / Wm(yy) + 4.5 * xi * hc ** 2 * e2 ** (n / 2))
    return np.array([y[2], y[3], g - f * y[2], g + ex - f * y[3]])
NST = 1400; STDS = {}
def std_track(ai):
    if ai not in STDS:
        t = np.linspace(math.log(ai), 0, 2 * NST + 1)
        s = solve_ivp(lambda t_, y: rhsg(t_, y, None, 1, 1, 1, 0, 2, 1), (t[0], 0), [1, 0, 1, 0], t_eval=t, rtol=1e-10, atol=1e-13, method="DOP853"); STDS[ai] = (t, s.y)
    return STDS[ai]
AO = {"z4.2": 1 / 5.2, "z3": 0.25, "z2.2": 1 / 3.2, "z2": 1 / 3, "z0": 1.0}
def grow(a0, kM, xi, n, ai=1e-3, fac=1.0):
    """matter and gas growth over standard at the output redshifts, arrays over xi, n"""
    xi, n = np.broadcast_arrays(np.asarray(xi, float), np.asarray(n, float)); t, S = std_track(ai); d0 = (1 - fb) * S[0, -1] + fb * S[1, -1]; H_ = t[2] - t[0]
    y = np.array([np.ones(xi.shape), np.zeros(xi.shape), np.ones(xi.shape), np.zeros(xi.shape)]); Y = [y]; f = lambda i, y_: rhsg(t[i], y_, S[:, i], d0, a0, kM, xi, n, fac)
    for i in range(0, 2 * NST, 2):
        k1 = f(i, y); k2 = f(i + 1, y + H_ / 2 * k1); k3 = f(i + 1, y + H_ / 2 * k2); k4 = f(i + 2, y + H_ * k3); y = y + H_ / 6 * (k1 + 2 * k2 + 2 * k3 + k4); Y.append(y)
    Y = np.array(Y); tt = t[::2]; res = {}
    for nm, a in AO.items():
        j = min(int(np.searchsorted(tt, math.log(a) - 1e-12)), NST); w = 0 if j == 0 else (math.log(a) - tt[j - 1]) / H_
        yy = Y[j - 1] * (1 - w) + Y[j] * w; ss = S[:, ::2][:, j - 1] * (1 - w) + S[:, ::2][:, j] * w
        res[nm] = (((1 - fb) * yy[0] + fb * yy[1]) / ((1 - fb) * ss[0] + fb * ss[1]), yy[1] / ss[1])
    return res
def t2(a0, xi, n, **kw): return np.max([grow(a0, k, xi, n, **kw)[z][0] - 1 for k in (0.05, 0.2) for z in ("z2", "z0")], axis=0)
def t2parts(a0, xi, n): return {(k, z): float(grow(a0, k, xi, n)[z][0]) - 1 for k in (0.05, 0.2) for z in ("z2", "z0")}
def t3(a0, xi, n, **kw): r = grow(a0, 3.0, xi, n, **kw); return np.max([r[z][1] - 1 for z in ("z4.2", "z3", "z2.2")], axis=0)

P("\n== 0. Controls")
for f, w1, w3 in (("canonical", 0.1095, 1.51), ("alt", 0.1221, 1.57)):
    a0 = A0[f]; x1, x3 = [mroot(lambda l: source(1e11 * MS, 10 ** l, a0, R) - 0.81, 3, 8) for R in (1.0, 0.3)]; e1, g3 = float(t2(a0, x1, 2)), float(grow(a0, 3.0, x3, 2)["z3"][1])
    control(f"n2_{f}", MUT or (abs(e1 - w1) < 0.02 * w1 + 0.002 and abs(g3 / w3 - 1) < 0.02), f"n = 2: xi {x1:.2e} at 1 Mpc gives growth +{100*e1:.1f} per cent (NWT9R {100*w1:.1f}); xi {x3:.2e} at 0.3 Mpc gives gas {g3:.2f} (NWT9 {w3})")
inf = max(abs(float(v) - 1) for f in FOOT for n in NS for k in (0.05, 0.2, 3.0) for r in grow(A0[f], k, 1e16, n).values() for v in r); control("xi_infinite", inf < 1e-4, f"xi = 1e16: largest departure from standard growth {inf:.1e}")
def adaptive(a0, kM, xi, n):
    t, S = std_track(1e-3); so = solve_ivp(lambda t_, y: rhsg(t_, y, None, 1, 1, 1, 0, 2, 1), (t[0], 0), [1, 0, 1, 0], rtol=1e-10, atol=1e-13, dense_output=True).sol; s0 = so(0.0); d0 = (1 - fb) * s0[0] + fb * s0[1]
    y = solve_ivp(lambda t_, y: rhsg(t_, y, so(t_), d0, a0, kM, xi, n, 1.0), (t[0], 0), [1, 0, 1, 0], rtol=1e-9, atol=1e-12).y[:, -1]; return ((1 - fb) * y[0] + fb * y[1]) / d0
dv = max(abs(adaptive(A0[f], k, x, n) / float(grow(A0[f], k, x, n)["z0"][0]) - 1) for f, k, x, n in (("canonical", 0.2, 1e4, 4), ("alt", 0.05, 1e3, 8), ("canonical", 3.0, 1e5, 12))); control("integrator", dv < 1e-4, f"fast integrator against an adaptive one: {dv:.1e}")

P("\n== 1. Static limits, in m = xi E(z)^n")
M1, M05, M4 = {}, {}, {}
for f in FOOT:
    a0 = A0[f]; M1[f] = mroot(lambda l: float(ratio(1e11 * MS, 10 ** l, a0, 1.0)[0]) - 0.9, 2, 8); M05[f] = mroot(lambda l: float(ratio(1e11 * MS, 10 ** l, a0, 0.5)[0]) - 0.9, 2, 8)
    M4[f] = {M: mroot(lambda l: float(ratio(M * MS, 10 ** l, a0, 0.01)[0]) - 0.9, 5, 13) for M in (1e10, 1e11)}
    P(f"[{f}] reach 1.0 Mpc needs m <= {M1[f]:.2e}; 0.5 Mpc m <= {M05[f]:.2e}; law at 10 kpc right to 10 per cent needs m <= {M4[f][1e10]:.2e} (1e10 Msun), {M4[f][1e11]:.2e} (1e11)")
RT = {f: [reach(1e11 * MS, 10 ** l, A0[f]) for l in np.arange(2, 10.1, 0.5)] for f in FOOT}
P(f"   E(0.2) = {En(0.2,1):.3f}, E(1) = {En(1,1):.2f}, E(2.5) = {En(2.5,1):.2f}, E(3) = {En(3,1):.2f}")
R02 = lambda f, xi, n: float(np.interp(math.log10(xi) + n * math.log10(En(0.2, 1)), np.arange(2, 10.1, 0.5), RT[f]))

P("\n== 2. Background and health")
def back(xi, n):
    z = np.concatenate([np.linspace(0, 5, 101), np.geomspace(5.1, 1e4, 60)]); e2 = E2(1 / (1 + z)) + 9.1e-5 * (1 + z) ** 4; oc = (1 - fb) * Om * (1 + z) ** 3 / e2; e = xi * e2 ** (n / 2 - 1)
    eta = np.real(lambertw(oc / (3 * e))); share = (n - 1) * 1.5 * e * eta ** 2; return float(eta.max()), float((share + oc * (1 - np.exp(-eta))).max())
P("   exact: eta exp(eta) = Omega_c(z) / (3 xi E^(n-2)), a solution for every xi > 0 (Lean); eta is largest near today for n >= 4")
n_ = sp.symbols("n", positive=True); K_, et = sp.symbols("K eta", positive=True); xis, K0 = sp.symbols("xi K0", positive=True)
Tm = xis * K0 ** 2 * (K_ / K0) ** n_ * et ** 2; e_sym = xis * (K_ / K0) ** (n_ - 2)
cc = [sp.simplify(q) for q in (sp.diff(Tm, K_, 2) / 2 / (e_sym * et ** 2), sp.diff(Tm, K_, et) / (e_sym * K_ * et), sp.diff(Tm, et, 2) / 2 / (e_sym * K_ ** 2))]
P(f"   second variation of the term, in units e eta^2 dK^2, e K eta dK deta, e K^2 deta^2 with e = xi (K/K0)^(n-2): {cc[0]}, {cc[1]}, {cc[2]} (sympy)")
import mpmath as mp
mp.mp.dps = 50
# baryon displacement, cold displacement and eta stay; Phi's constraint gives z = -eta - (rho_b Sb + rho_c Sc)/(4k), phi = eta/W, the shift U is eliminated by its own equation (50 digits: DEPARTURES D1)
def reduced(kk, l_, w_, pb_, pc_, x_, H_, eb_, n):
    kk, l_, w_, pb_, pc_, x_, H_, eb_ = [mp.mpf(v) for v in (kk, l_, w_, pb_, pc_, x_, H_, eb_)]; v = lambda *q: mp.matrix(q); o = lambda p, q: mp.matrix(3, 3) + mp.matrix([[p[i] * q[j] for j in range(3)] for i in range(3)])
    zv = v(-1, -pb_ / (4 * kk), -pc_ / (4 * kk)); ev = v(1, 0, 0); L1 = l_ + x_ * n * (n - 1) / 2 * eb_ ** 2; mx = 6 * n * x_ * H_ * eb_
    A = -2 * (6 + 9 * L1) * o(zv, zv); A[1, 1] += pb_; A[2, 2] += pc_                                  # 1/2 qd A qd
    B = -3 * mx * o(zv, ev)                                                                               # qd B q
    Cc = 4 * kk ** 2 * o(zv, zv) - (4 * kk ** 2 * (1 + 1 / w_) + 18 * x_ * H_ ** 2) * o(ev, ev) - pc_ * kk * (o(v(0, 0, 1), ev) + o(ev, v(0, 0, 1)))
    al = (4 + 6 * L1) * kk * zv + v(0, pb_, pc_); be = mx * kk * ev; ga = -2 * L1 * kk ** 2 + pb_ + pc_    # U (al.qd + be.q) + ga U^2/2
    return A - o(al, al) / ga, B - o(al, be) / ga, Cc - o(be, be) / ga
def wave(xi, n, l_=LAM, N=30, seed=1, etaf=1.0):
    """largest growth^2 over full-law clumping (99 if the kinetic form is not positive); and the closed-form worst case n(n+1)/2 e eta^2"""
    rng = np.random.default_rng(seed); worst = 0.0
    for i in range(N):
        z = 0.0 if i % 3 == 0 else 10 ** rng.uniform(-1, 3); e2 = E2(1 / (1 + z)); om = Om * (1 + z) ** 3 / e2; x_ = xi * e2 ** (n / 2 - 1); eb_ = float(np.real(lambertw((1 - fb) * om / (3 * x_)))); H_ = math.sqrt(1 / (6 * om)); w_ = 10 ** rng.uniform(-2, 2.5); kk = math.sqrt(10 ** rng.uniform(1, 7) / l_)
        A, B, Cc = reduced(kk, l_, w_, fb, 1 - fb, x_, H_, eb_, n)
        if not (A[0, 0] > 0 and A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0] > 0 and mp.det(A) > 0): worst = max(worst, 99.0); continue
        Ai = A ** -1; M = mp.matrix(6, 6); M[0, 3] = M[1, 4] = M[2, 5] = mp.mpf(1); X, Y = Ai * Cc, -Ai * (B - B.T)
        for p in range(3):
            for q in range(3): M[3 + p, q] = X[p, q]; M[3 + p, 3 + q] = Y[p, q]
        ev_ = mp.eig(M, left=False, right=False); worst = max(worst, float(max(max(mp.re(v_) for v_ in ev_), 0) ** 2) / (0.25 * (1 + w_ * fb)))
    zz_ = np.concatenate([[0], np.geomspace(0.01, 1100, 80)]); e2 = E2(1 / (1 + zz_)); oc = (1 - fb) * Om * (1 + zz_) ** 3 / e2; x_ = xi * e2 ** (n / 2 - 1); et_ = np.real(lambertw(oc / (3 * x_))); return worst, float((n * (n + 1) / 2 * x_ * et_ ** 2).max())
HE = {}
for n in NS:
    for lx in LX: HE[(round(lx, 2), n)] = wave(10 ** lx, n)
    ex_ = mroot(lambda l: math.log(wave(10 ** l, n, N=1)[1] / LAM), 0, 8); P(f"   n = {n}: uniform background positive for xi > {ex_:.0f} at lambda 9.2e-4; largest growth^2 over clumping for grid xi above that: {max(v[0] for (l, m), v in HE.items() if m == n and 10**l > ex_):.4f}")
hok = lambda v: v[0] < 1.01 and v[1] < LAM

P("\n== 3. The scan"); TAB = []; WORD = {}
NAMES = ("lenses", "growth", "gas", "discs", "background", "health")
def six(f, xi, n, e2_, e3_, hv):
    a0 = A0[f]; r = R02(f, xi, n); m1 = xi * En(0.2, n) <= M1[f] * 1.0001; b = back(xi, n); d = [xi * En(z, n) <= M4[f][M] for z in (1.0, 2.5) for M in (1e10, 1e11)]
    return r, b, d, [m1, e2_ + LOWN <= 0.02, e3_ <= 0.05, all(d), b[1] < 0.01, hok(hv)]
for f in FOOT:
    a0 = A0[f]; XX, NN = [q.ravel() for q in np.meshgrid(10 ** LX, NS, indexing="ij")]; e2a, e3a = t2(a0, XX, NN), t3(a0, XX, NN); rows = []
    for xi, n, e2_, e3_ in zip(XX, NN, e2a, e3a):
        n = int(n); r, b, d, ok = six(f, xi, n, e2_, e3_, HE[(round(math.log10(xi), 2), n)]); kill = NAMES[ok.index(False)] if False in ok else "none"; rows.append((xi, n, ok))
        TAB.append(f"{f}\t{n}\t{math.log10(xi):.2f}\t{r:.3f}\t{100*(e2_+LOWN):.2f}\t{100*e3_:.1f}\t{''.join('Y' if q else 'n' for q in d)}\t{100*b[1]:.2e}\t{HE[(round(math.log10(xi),2),n)][0]:.3f}\t" + "\t".join("pass" if q else "FAIL" for q in ok) + f"\t{kill}")
    P(f"\n[{f}] edges in xi (exact), by n:   lenses: xi <= ; growth: xi >= (law + lambda's 1.4; law alone in brackets); gas: xi >= ; discs: xi <=")
    win = {}; near = []
    for n in NS:
        x1 = M1[f] / En(0.2, n); x05 = M05[f] / En(0.2, n); x4 = min(M4[f][M] / En(2.5, n) for M in (1e10, 1e11)); ed = lambda F, lev: mroot(lambda l: float(F(a0, 10 ** l, n)) - lev, -3, 12) if not MUT else 1e-3
        g2, g2a, g3 = ed(t2, 0.02 - LOWN), ed(t2, 0.02), ed(t3, 0.05); e1 = float(t2(a0, x1, n)); pt = t2parts(a0, x1, n); near.append((e1, n, x1, pt, float(t3(a0, x1, n)))); win[n] = (x1, g2, g3, x4, x05, g2a)
        Rg = R02(f, g2, n) if g2 > 1 else 99; Rga = R02(f, g2a, n) if g2a > 1 else 99
        P(f"   n {n:2d}: lenses {x1:.2e} (0.5 Mpc: {x05:.2e}); growth {g2:.2e} [{g2a:.2e}]; gas {g3:.2e}; discs {x4:.2e} | at the lens edge growth is +{100*e1:.1f} per cent (z 2 / today at k 0.2: {100*pt[(0.2,'z2')]:.1f} / {100*pt[(0.2,'z0')]:.1f}; k 0.05: {100*pt[(0.05,'z2')]:.1f} / {100*pt[(0.05,'z0')]:.1f}), gas +{100*near[-1][4]:.1f}; growth allows a reach at z 0.2 of {Rg:.2f} [{Rga:.2f}] Mpc")
    # the word: grid pairs plus the exact windows
    alive = [ok for _, _, ok in rows]; word = None
    for i in range(6):
        g_ok = any(all(ok[:i + 1]) for ok in alive); lo = {n: max([0] + ([win[n][1]] if i >= 1 else []) + ([win[n][2]] if i >= 2 else [])) for n in NS}; hi = {n: min([win[n][0]] + ([win[n][3]] if i >= 3 else [])) for n in NS}; w_ok = any(lo[n] <= hi[n] for n in NS) if i <= 3 else g_ok
        if i > 3 and not g_ok:
            for n in NS:
                if lo[n] <= hi[n] and hi[n] > 0:
                    x_ = hi[n]; r, b, d, ok = six(f, x_, n, float(t2(a0, x_, n)), float(t3(a0, x_, n)), wave(x_, n)); w_ok = w_ok or all(ok[:i + 1])
        if not (g_ok or w_ok): word = f"FAILS AT {NAMES[i]}"; break
    WORD[f] = word or "ESCAPES THE CLASH"; near.sort(key=lambda q: q[0]); q = near[0]
    P(f"   nearest pair with the full reach: n = {q[1]}, xi = {q[2]:.2e}: law's growth +{100*q[0]:.1f}, with lambda's share +{100*(q[0]+LOWN):.1f} per cent against 2; gas +{100*q[4]:.1f} per cent against 5")
    cnt = {nm: sum(1 for _, _, ok in rows if False in ok and NAMES[ok.index(False)] == nm) for nm in NAMES}; P(f"   205 grid pairs, first test failed: {cnt}; all six pass: {sum(all(ok) for _, _, ok in rows)}")
    P(f"   reach 0.5 Mpc instead (information): " + "; ".join(f"n {n}: growth window {'OPEN' if win[n][1] <= win[n][4] else 'shut'} [law alone {'OPEN' if win[n][5] <= win[n][4] else 'shut'}], with gas {'OPEN' if max(win[n][1], win[n][2]) <= win[n][4] else 'shut'}, with discs {'OPEN' if max(win[n][1], win[n][2]) <= min(win[n][4], win[n][3]) else 'shut'}" for n in NS))
    NEAR = q; xq, nq = q[2], q[1]
    P(f"   attack on the fail, nearest pair: web field x 1/3, 3, 10: " + ", ".join(f"+{100*float(t2(a0, xq, nq, fac=v)):.1f}" for v in (1/3, 3, 10)) + f" per cent; start at a = 1/3000: +{100*float(t2(a0, xq, nq, ai=1/3000)):.1f}")
    dr = [float(ratio(1e10 * MS, xq * En(z, nq), a0, 0.01)[0]) for z in (1.0, 2.5)]; P(f"   discs at the nearest pair: extra pull at 10 kpc around 1e10 Msun is {dr[0]:.2f} of full at z = 1, {dr[1]:.2f} at z = 2.5 (line 0.90)")
    et = -profile(1e11 * MS, xq * En(0, nq), a0)[1] / C ** 2; ec = -profile(1e14 * MS, xq * En(0, nq), a0, 0.1)[1] / C ** 2; P(f"   wells, warning only: n(n+1)/2 xi eta^2 = {nq*(nq+1)/2*xq*et**2:.1e} (1e11 Msun at 1 kpc), {nq*(nq+1)/2*xq*ec**2:.1e} (1e14 Msun at 100 kpc) against lambda 9.2e-4, today")
P("\n== 3b. How sharp the word is (information; sets no word; added after the scan, DEPARTURES D2)")
def lam_growth(l_, ai, Or, aend):
    def r(t, y): a = math.exp(t); m, rr = Om / a ** 3, Or / a ** 4; e = m + rr + 1 - Om; dl = (-3 * m - 4 * rr) / (2 * e); return [y[1], 1.5 * m / e * (1 + 1.5 * l_) * y[0] - (2 + dl) * y[1]]
    y0 = [1, 0] if Or else [1, 1]; return solve_ivp(r, (math.log(ai), math.log(aend)), y0, rtol=1e-9, atol=1e-12).y[0, -1]
sh = {nm: {l_: [100 * (lam_growth(l_, ai, Or, a) / lam_growth(0, ai, Or, a) - 1) for a in (1 / 3, 1.0)] for l_ in (9.2e-4, 1.3e-3)} for nm, ai, Or in (("matter only, clumping since a = 1.6e-8 as in SHO30's run at k 0.05", 1.6e-8, 0.0), ("with radiation, clumping since a = 1e-7", 1e-7, 9.1e-5))}
for nm, v in sh.items(): P(f"   lambda's own growth, {nm}: " + "; ".join(f"lambda {l_:g}: {q[0]:.2f} / {q[1]:.2f} per cent (z 2 / today)" for l_, q in v.items()))
OWN = sh["with radiation, clumping since a = 1e-7"][9.2e-4][1] / 100
NC = np.arange(4, 12.01, 0.25); BEST = {}
for f in FOOT:
    a0 = A0[f]; xl = M1[f] / En(0.2, NC); xd = np.array([min(M4[f][M] / En(2.5, n) for M in (1e10, 1e11)) for n in NC]); xm = np.minimum(xl, xd); ex, gx = t2(a0, xm, NC), t3(a0, xm, NC); i = int(np.argmin(ex)); BEST[f] = (NC[i], xm[i], ex[i])
    P(f"[{f}] any power 4 to 12, xi as large as lenses and discs allow: smallest law growth +{100*ex[i]:.2f} per cent at n = {NC[i]:.2f}, xi = {xm[i]:.2e} (gas +{100*gx[i]:.2f})")
    for nm, sh_ in (("stored 1.4", LOWN), (f"recomputed {100*OWN:.2f}", OWN), ("none", 0.0)):
        op = NC[(ex + sh_ <= 0.02) & (gx <= 0.05)]; fr = [n for n in NS if n in op]; P(f"      lambda's share {nm} per cent: tests 1 to 4 all met for n in " + (f"{op.min():.2f} to {op.max():.2f}" if len(op) else "no n") + f"; frozen grid: {fr if fr else 'none'}")
    for n in (8, 10):
        x = M1[f] / En(0.2, n); hv = wave(x, n); hv2 = wave(x, n, l_=1.3e-3); b = back(x, n)
        P(f"[{f}] attack on n = {n} at its lens edge xi = {x:.2e}: law growth +{100*float(t2(a0, x, n)):.2f}; web field x 1/3: +{100*float(t2(a0, x, n, fac=1/3)):.2f}, x 3: +{100*float(t2(a0, x, n, fac=3)):.2f}; background {100*b[1]:.1e} per cent; waves {hv[0]:.4f} ({hv2[0]:.4f} at lambda 1.3e-3); reach at z 0.2 for 1e10 / 1e12 Msun: {reach(1e10*MS, x*En(0.2,n), a0):.2f} / {reach(1e12*MS, x*En(0.2,n), a0):.2f} Mpc")
        ro = []
        for z in (0.0, 1.0, 2.5):
            m = x * En(z, n); e = x * En(z, n - 2); w1, w2 = [n * (n + 1) / 2 * e * (profile(M * MS, m, a0, r0)[1] / C ** 2) ** 2 for M, r0 in ((1e11, 2e-3), (1e14, 0.1))]; ro.append(f"z {z:g}: {w1:.1e} / {w2:.1e} (reach {reach(1e11*MS, m, a0):.3f} Mpc)")
        P(f"      wells, n(n+1)/2 e eta^2 against lambda 9.2e-4, galaxy at 2 kpc / cluster at 100 kpc: " + "; ".join(ro))
P("\n== 4. Words")
for f in FOOT: P(f"[{f}] WORD: {WORD[f]}")
EXPECT = {"canonical": "FAILS AT discs", "alt": "FAILS AT discs"}; bad = bool(BAD) or WORD != EXPECT
P(f"\ncontrols failed: {BAD}; words {'differ from' if WORD != EXPECT else 'as'} RESULT.md")
open(os.path.join(HERE, f"nwt26{TAG}.out"), "w").write("\n".join(OUT) + "\n")
open(os.path.join(HERE, f"pass_table{TAG}.tsv"), "w").write("footing\tn\tlog10_xi\treach_z0.2_Mpc\tgrowth_excess_pct_incl_lambda\tgas_excess_pct\tdiscs_z1(1e10,1e11)_z2.5(1e10,1e11)\tbackground_pct\twave_ratio\t" + "\t".join(NAMES) + "\tkilled_by\n" + "\n".join(TAB) + "\n")
sys.exit(1 if bad else 0)
