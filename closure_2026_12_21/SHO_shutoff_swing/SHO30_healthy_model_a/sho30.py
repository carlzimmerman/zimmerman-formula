#!/usr/bin/env python3
"""SHO30: can SHO25's model A be completed to a healthy covariant theory if the cold dark energy is a field of its own?  (CANDIDATES.md, CANDIDATES_R2.md)
    python3 -B sho30.py          -> sho30.out
    python3 -B sho30.py MUTATE   -> sho30_MUTATE.out  (control: the cold component is put back on the clock; the long-wave checks must fail)
Information only. Footings never pooled. kappa = 1/2, 5.41 and the lengths are FITTED. No kappa is computed here."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"; TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); rel = lambda p: os.path.join(REPO, p)
OUT, FAILS = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {msg}")
    if not ok: FAILS.append(n)
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MS, AU, PC, C = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 2.99792458e8; KPC, MPC, GYR = 1e3 * PC, 1e6 * PC, 3.15576e16
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y); lam_ = lambda y: -(1 / y) / (2 * np.sqrt(0.25 + 1 / y)); eta_of = lambda g, a0: (g / a0) ** 2 / (1 + g / a0)
WT = lambda y: nu(y) - 1; WL = lambda y: nu(y) - 1 + lam_(y)
P(f"SHO30{' MUTATE (cold component put back on the clock)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2 FITTED")

# ================================================================= 1. quadratic action on an expanding background, from the covariant action
P("\n== 1. Quadratic action from S = (M/2) sqrt(-g)[R - 2 Lambda - lambda K^2 + alpha A^2] - (rho/2) sqrt(-g)[(d theta)^2 + 1], M = 1/(8 pi G)")
t, x, e, k = sp.symbols("t x epsilon k", positive=True); la, al, M, Lam = sp.symbols("lambda alpha M Lambda", positive=True)
a = sp.Function("a", positive=True)(t); rh = sp.Function("rho", positive=True)(t); z, ph, B, pi, r1 = [sp.Function(n)(t, x) for n in ("z", "ph", "B", "pi", "r1")]
H = sp.diff(a, t) / a; ze = e * z; N = 1 + e * ph; Nx = e * sp.diff(B, x); g = a ** 2 * sp.exp(2 * ze); s3 = a ** 3 * sp.exp(3 * ze); Hd = H + sp.diff(ze, t)
Exx = Hd - (sp.diff(Nx, x) - sp.diff(ze, x) * Nx) / g; Eyy = Hd - sp.diff(ze, x) * Nx / g; R3 = (-4 * sp.diff(ze, x, 2) - 2 * sp.diff(ze, x) ** 2) / g
th = t + e * pi; X_ = (sp.diff(th, t) - Nx / g * sp.diff(th, x)) ** 2 / N ** 2 - sp.diff(th, x) ** 2 / g
L = M / 2 * s3 * ((Exx ** 2 + 2 * Eyy ** 2 - (1 + la) * (Exx + 2 * Eyy) ** 2) / N + N * R3 + N * al * (sp.diff(N, x) / N) ** 2 / g - 2 * Lam * N) + s3 * N * (rh + e * r1) / 2 * (X_ - 1)
order = lambda n: sp.expand(sp.simplify(sp.diff(L, e, n).subs(e, 0) / sp.factorial(n))); L1, L2 = order(1), order(2)
EL = lambda L_, f: sum(s * sp.diff(sp.diff(L_, sp.diff(f, *d) if d else f), *d) if d else sp.diff(L_, f) for s, d in ((1, ()), (-1, (t,)), (-1, (x,)), (1, (x, x)), (1, (t, x))))
Hs, r0 = sp.symbols("H rho0", positive=True); fr = sp.simplify(EL(L1, ph) / a ** 3); Hdot = sp.symbols("Hdot")
want = M * sp.Rational(3, 1) * (sp.diff(a, t) / a) ** 2 * (1 + sp.Rational(3, 2) * la) - rh - M * Lam
check("background", sp.simplify(fr - want) == 0, "3 H^2 (1 + 3 lambda/2) M = rho + M Lambda, so the cosmic G is G/(1 + 3 lambda/2)")
# reduced Lagrangian claimed: S = z - H pi, phi = pi', b eliminated
A_ = sp.Function("S")(t); p_ = sp.Function("p")(t); ad = sp.diff(a, t)
Bk, zk, phk, rk = sp.symbols("Bk zk phk rk"); Z = sp.Function("Z")(t); PI = sp.Function("PI")(t); cos, sin = sp.cos(k * x), sp.sin(k * x)
sub = lambda F: F.subs({z: Z * cos, ph: sp.diff(PI, t) * cos, B: Bk * cos, pi: PI * cos, r1: rk * cos}).doit()
Lk = sp.expand(sub(L2)); Lk = sp.integrate(sp.expand(Lk), (x, 0, 2 * sp.pi / k)) * k / sp.pi; Lk = sp.expand(sp.simplify(Lk))
bs = sp.solve(sp.diff(Lk, Bk), Bk)[0]; Lr = sp.simplify(Lk.subs(Bk, bs)); S_ = Z - H * PI; Sd = sp.diff(S_, t)
claim = M * (2 + 3 * la) * a ** 3 / la * Sd ** 2 + M * al * a * k ** 2 * sp.diff(PI, t) ** 2 / 2 + 2 * M * a * k ** 2 * S_ * (sp.diff(PI, t) + H * PI) + M * a * k ** 2 * S_ ** 2 \
    - 3 * la / (2 * (2 + 3 * la)) * a * rh * k ** 2 * PI ** 2
dif = sp.expand(Lr - claim); EoM = []
for f in (Z, PI):
    E_ = sp.diff(dif, f) - sp.diff(sp.diff(dif, sp.diff(f, t)), t)
    E_ = E_.doit(); hsol = (rh + M * Lam) / (3 * M * (1 + sp.Rational(3, 2) * la)); add = a * (hsol - rh / (M * (2 + 3 * la)))        # a'' from H' = -rho/(M(2+3 lambda))
    for _ in range(3): E_ = E_.subs(sp.diff(a, t, 3), sp.diff(add, t)).subs(sp.diff(a, t, 2), add).subs(sp.diff(rh, t, 2), sp.diff(-3 * H * rh, t)).subs(sp.diff(rh, t), -3 * H * rh).doit()
    E_ = sp.expand(sp.simplify(E_)).subs(sp.diff(a, t) ** 3, sp.diff(a, t) * a ** 2 * hsol).subs(sp.diff(a, t) ** 2, a ** 2 * hsol); EoM.append(sp.simplify(E_))
check("reduced_action", EoM == [0, 0], f"lapse and shift eliminated; same field equations as the covariant action (residual difference {EoM}). With S = curvature on the cold component's own slices:")
P("   L = M(2+3 la)a^3/la S'^2 + (M al a k^2/2) pi'^2 + 2 M a k^2 S (pi' + H pi) + M a k^2 S^2 - 3 la/(2(2+3 la)) a rho k^2 pi^2   (up to a total derivative)")
P("   Both kinetic coefficients are positive for every lambda > 0, alpha > 0, at every wavelength: no ghost. Tensor waves: only the trace K enters, so c_T = c exactly.")

# ================================================================= 2. SHO25's bounds
P("\n== 2. SHO25 section 3, recomputed")
w2 = sp.symbols("w2"); mu2, kk = sp.symbols("mu2 kk", positive=True); Sx, px = sp.symbols("Sx px")
def disp(alpha):
    """omega^2 from L = (2+3la)/la z'^2 + al k^2 phi^2/2 + 2 k^2 phi z + k^2 z^2 (H = 0, no cold field), phi eliminated"""
    f = sp.symbols("f"); l_ = (2 + 3 * la) / la * w2 * Sx ** 2 + alpha * k ** 2 * f ** 2 / 2 + 2 * k ** 2 * f * Sx + k ** 2 * Sx ** 2; f0 = sp.solve(sp.diff(l_, f), f)[0]
    return sp.simplify(sp.solve(sp.expand(l_.subs(f, f0) / Sx ** 2), w2)[0])
ws = disp(al); check("short_waves", sp.simplify(ws - la * k ** 2 * (2 - al) / (al * (2 + 3 * la))) == 0, f"omega^2 = {sp.factor(ws)}: SHO25's formula holds")
wc = sp.simplify(disp(2 + 2 * mu2 / k ** 2)); check("clock_charge", sp.simplify(wc + la * mu2 * k ** 2 / ((2 + 3 * la) * (k ** 2 + mu2))) == 0, f"cold component on the clock (mu_K^2 = mu2, weak field alpha = 2): omega^2 = {wc} < 0 at EVERY k, fastest rate mu_K c sqrt(lambda/(2+3 lambda))")
rate = lambda b, m, kx: math.sqrt(b / (2 + 3 * b) * kx * kx * m * m / (kx * kx + m * m))
P(f"   against C5_health's full expanding run at k = 1e5, mu_K = 4.4e4 H: here {rate(1, 4.4e4, 1e5):.4g} and {rate(1e-3, 4.4e4, 1e5):.4g} H; there {math.sqrt(3.244e8):.4g} and {math.sqrt(8.0978e5):.4g} H")
check("C5_rates", abs(rate(1, 4.4e4, 1e5) / math.sqrt(3.244e8) - 1) < 0.02 and abs(rate(1e-3, 4.4e4, 1e5) / math.sqrt(8.0978e5) - 1) < 0.02, "the closed form agrees with C5's numbers to 2 per cent")
up = lambda m: 2 / m ** 2; HMPC = C / 67.4e3
P(f"   Upper bound (rate <= H): lambda <= 2 (H/mu_K)^2 = {up(4.4e4):.2e} at 1/mu_K = 100 kpc (SHO25 quotes about 1e-9: right there); at form B's adopted mu_K = 1e9 per Mpc it is {up(1e9 * HMPC):.1e};")
P(f"   at the record's element-formation floor 8.89e6 per Mpc {up(8.89e6 * HMPC):.1e}. So SHO25's upper bound is not wrong but far too kind for form B as adopted.")
def rell(l):
    f = lambda tau: abs(complex(0.5, tau) * complex(1.5, tau) - l * (l + 1)) ** 2 / (0.25 + tau * tau + l * (l + 1)); ts = np.linspace(0, 20, 20001); return min(f(q) for q in ts)
c_l = [rell(l) for l in range(0, 8)]; cH = min(c_l); check("sharp_constant", abs(cH - 25 / 36) < 1e-9, f"least of Int (lap u)^2 / Int |grad u|^2/r^2 by multipole l = 0..7: " + ", ".join(f"{q:.4f}" for q in c_l) + "; 25/36 at l = 1. SHO25 used 1/4, which is allowed but not sharp")
SMAX = 1.373                                                                                 # SHO25: largest (negative charge) x r^2 in units sqrt(G M a0)
low = lambda Mx, a0, h=25 / 36: 2 * SMAX * math.sqrt(G * Mx * MS * a0) / C ** 2 / h; LOW = {}
for f in FOOT:
    LOW[f] = {n: low(m, A0[f]) for n, m in (("star", 1), ("galaxy 1e11", 1e11), ("cluster 1e14", 1e14))}
    P(f"[{f}] lambda that is enough for positive static clock energy: " + ", ".join(f"{n} {v:.1e}" for n, v in LOW[f].items()) + f" (SHO25's factor 8: galaxy {low(1e11, A0[f], .25):.1e}, cluster {low(1e14, A0[f], .25):.1e}). Sufficient, not necessary")

# moving source
r_, W, s1 = sp.symbols("r W s1", positive=True); zz, ff = sp.symbols("zz ff")
sol = sp.solve([2 * M * k ** 2 * (1 + r_) * zz + 2 * M * k ** 2 * ff - r_ * s1, M * al * k ** 2 * ff + 2 * M * k ** 2 * zz - s1], [zz, ff], dict=True)[0]   # momentum of the source included
Ge = sp.simplify((-k ** 2 * sol[ff]) / (s1 / (2 * M))); GeW = sp.simplify(Ge.subs(al, 2 * W / (1 + W)))
check("moving_source", sp.simplify(GeW - (1 + W) / (1 - W * r_)) == 0 and sp.simplify(Ge.subs(al, 0)) == 1, "G_eff/G = (1 + W)/(1 - W r), r = (2 + 3 lambda) v^2 cos^2/(lambda c^2); GR when alpha = 0")
chg = sp.simplify((GeW - 1 - W) / W); check("extra_pull_change", sp.simplify(chg - (1 + W) * r_ / (1 - W * r_)) == 0, "the extra pull changes by (1 + W) r/(1 - W r). SHO25 wrote alpha v^2/(lambda c^2): that is the change of alpha, smaller by 2(1 + W)/alpha = (1 + W)^2/W, at least 4")
slip = sp.simplify(sol[zz] / sol[ff] + 1); slipW = sp.simplify(slip.subs(al, 2 * W / (1 + W)))
P(f"   slip of the two potentials for a moving source: 1 + z/phi = {sp.factor(slipW)}")
def lmin(Wx, v, tol=0.1): b = v * 1e3 / C; R = tol / (1 + (1 + tol) * Wx); return 2 * b * b / (R - 3 * b * b) if R > 3 * b * b else float("inf")
LBBN = (1 / 0.94 - 1) * 2 / 3
P(f"   lambda needed for the extra pull to be right within 10 per cent (motion along the wave, the worst direction). Upper limit from element formation {LBBN:.4f}")
for nm, v, y in (("wide binary near the Sun, 370 km/s", 370, 1.1), ("galaxy at 600 km/s, field 0.1", 600, 0.1), ("galaxy at 600 km/s, field 0.01", 600, 0.01), ("galaxy at 600 km/s, field 0.001", 600, 1e-3),
                 ("cluster member 3000 km/s, field 0.5", 3000, 0.5), ("cluster member 3000 km/s, field 0.1", 3000, 0.1), ("3000 km/s, field 0.01", 3000, 0.01), ("3000 km/s, field 0.001", 3000, 1e-3)):
    P(f"      {nm} a0: W = {WT(y):.2f}, lambda >= {lmin(WT(y), v):.1e}{'  ABOVE the element-formation limit' if lmin(WT(y), v) > LBBN else ''}")
ymin = brentq(lambda ly: lmin(WT(10 ** ly), 3000) - LBBN, -4, 0); P(f"      at 3000 km/s a lambda exists only for Newtonian fields above {10 ** ymin:.1e} a0. SHO25's 2.0e-3 is the W = 0 value; at W = 1 it is {lmin(1, 3000):.1e}")
check("lambda_window_health", max(lmin(WT(0.1), 3000), max(LOW[f]["cluster 1e14"] for f in FOOT)) < LBBN, f"health plus moving bodies (3000 km/s, fields above 0.1 a0): {lmin(WT(0.1), 3000):.1e} to {LBBN:.4f}, not empty")

# ================================================================= 3. long waves on an expanding background
P("\n== 3. Growth on an expanding matter background (flat, no Lambda), full reduced system")
def run(kH, lam0, afun, aend=1.0, Om=1.0, x0=0.05, dens=False):
    """H0 = c = M = 1; kH = k c/H0. state S, u, pi, q, delta; q = a alpha pi'. afun(a, delta) = alpha. Returns N, delta"""
    r00 = 3 * Om; HH = lambda a_: math.sqrt((Om * a_ ** -3 + 1 - Om) / (1 + 1.5 * lam0)); ai = Om * (x0 / kH) ** 2; k2 = kH * kH
    def f(Nn, y):
        a_ = math.exp(Nn); h = HH(a_); S, u, p, q, d = y; alp = afun(a_, d); pd = q / (a_ * alp); Sd = lam0 * u / (2 * (2 + 3 * lam0) * a_ ** 3); r = r00 / a_ ** 3
        ud = 2 * a_ * k2 * (pd + S + h * p); qd = -2 * a_ * Sd - 3 * lam0 * a_ * r * p / (2 + 3 * lam0)
        return np.array([Sd, ud, pd, qd, 2 * Sd / lam0 - k2 * p / a_ ** 2]) / h
    s = solve_ivp(f, (math.log(ai), math.log(aend)), [1.0, 0, 0, 0, 0], method="Radau", rtol=1e-7, atol=1e-10, dense_output=dens); return s
if not MUT:
    worst = -1
    for lam0 in (1e-5, 1e-3, 1e-2, 0.04):
        row = []
        for W0 in (0.1, 1.0, 10.0):
            alp = 2 * W0 / (1 + W0); s = run(300.0, lam0, lambda a_, d: alp); n, d = s.t, np.abs(s.y[4]); i = np.searchsorted(n, -1.5); p = np.log(d[-1] / d[i]) / (n[-1] - n[i])
            pmax = 0.25 * (-1 + math.sqrt(1 + 24 * (1 + W0) * (1 + 1.5 * lam0))); row.append((W0, p, pmax)); worst = max(worst, p / pmax)
        P(f"   lambda {lam0:g}: growth power of the cold density, k = 300 H0: " + "; ".join(f"W {w_:g}: {p:.3f} (ordinary growth with G(1+W): {q:.3f})" for w_, p, q in row))
    check("long_waves", worst < 1.02, f"nowhere faster than ordinary growth with G raised to G(1 + W); largest ratio {worst:.3f}. No growing wave of the clock itself")
    s = run(3.0, 1e-2, lambda a_, d: 1.0); check("superhorizon", abs(s.y[0][np.searchsorted(s.t, math.log(1e-3))] - 1) < 0.02, "waves longer than the horizon: the curvature stays constant (one conserved mode, nothing runs away)")
else:
    worst = max(rate(l0, 4.4e4, q) for l0 in (1e-5, 1e-3, 1e-2, 0.04) for q in (1e3, 1e5))
    check("long_waves", worst < 2.0, f"clock-borne cold component at 1/mu_K = 100 kpc: fastest growth {worst:.0f} H, against about 1 H for ordinary growth")
    wl = [float(wc.subs({la: l0, mu2: 4.4e4 ** 2, k: q})) for l0 in (1e-5, 1e-3, 0.04) for q in (1e-2, 1, 1e2, 1e6)]; check("no_wrong_sign", min(wl) >= 0, f"clock-borne cold component: omega^2 from {min(wl):.2e} to {max(wl):.2e} H^2, negative at every wavelength tried")

P("\nStatic external field with a cold component, streaming at v through the clock's frame (WKB, no expansion)")
def roots(Wx, lam0, v, J, k_): # (w - kv)^2 (1 - W(2+3la) w^2/(la k^2)) + J(1+W) = 0, c = 1
    q = Wx * (2 + 3 * lam0) / (lam0 * k_ * k_); return np.roots(np.polyadd(np.polymul([1, -2 * k_ * v, (k_ * v) ** 2], [-q, 0, 1]), [J * (1 + Wx)]))
J = 1.0; bad = 0; res = {}
for Wx in (0.05, 0.5, 3, 30):
    for lam0 in (1e-6, 1e-4, 1e-2):
        for k_ in np.geomspace(1e2, 1e9, 15): bad = max(bad, max(roots(Wx, lam0, 0.0, J, k_).imag) / math.sqrt(J * (1 + Wx)))
check("static_field_at_rest", bad <= 1 + 1e-6, f"cold component at rest: fastest growth is {bad:.4f} of ordinary clumping, at every wavelength and for the slope along and across the field")
cs = lambda Wx, lam0: math.sqrt(lam0 / (Wx * (2 + 3 * lam0)))
for ratio in (0.5, 0.9, 1.5, 4.0):
    v = ratio * cs(1.0, 1e-3); g_ = [max(roots(1.0, 1e-3, v, J, q).imag) for q in (1e4, 1e6, 1e8)]; res[ratio] = g_
    P(f"   stream at {ratio} of the clock's own speed: growth at k = 1e4, 1e6, 1e8 (units of the clumping rate): " + ", ".join(f"{q:.2f}" for q in g_))
fast = max(max(roots(1.0, 1e-3, 4 * cs(1, 1e-3) * m, J, 1e8).imag) for m in np.linspace(0.2, 1, 4001)); pred = math.sqrt(3) / 2 * (2 * cs(1, 1e-3) * 1e8 / 2) ** (1 / 3)
check("stream", max(res[0.5] + res[0.9]) < 4 and fast > 20, f"slower than the clock: bounded. Faster: at the angle where the wave keeps pace the rate is {fast:.0f}, predicted (sqrt3/2)((1+W) J c_s k/2)^(1/3) = {pred:.0f}, growing as k^(1/3): UNSTABLE at short waves")
P("   So the cold component and all bodies must be slower than the clock's speed sqrt(lambda/(W(2+3 lambda))) c. The 10 per cent line above asks for more, so it already secures this")
P("   Key X(chi): on a uniform external field its variation adds only total derivatives at second order (the second derivatives of the background vanish), so nothing there changes. On curved fields it was not computed")

# ================================================================= 4. carriers
P("\n== 4. Carriers of the cold component")
rc, cc, f = sp.symbols("rho_c c2 f", positive=True); pd_ = sp.symbols("pd"); Lf = al * k ** 2 * M * f ** 2 / 2 + rc / (2 * cc) * (pd_ - f) ** 2; f0 = sp.solve(sp.diff(Lf, f), f)[0]; kin = sp.factor(sp.simplify(Lf.subs(f, f0) / pd_ ** 2))
P(f"S1 constrained scalar: section 1 is its action. Healthy for rho > 0. S4 perfect fluid: the same scalar equations; swirling motion has no restoring force and does not grow.")
check("S2", sp.simplify(kin - M * al * k ** 2 * rc / (2 * (M * al * cc * k ** 2 + rc))) == 0, f"P(X) scalar, squared sound speed c2: kinetic coefficient {kin} > 0 for c2 > 0. Healthy; tends to S1 as c2 -> 0; at c2 = 0 exactly it needs the constraint")
bs_ = 0
for Wx in (0.05, 0.5, 3, 30):
    for lam0 in (1e-4, 1e-2):
        for c2 in (1e-12, 1e-8, 1e-4):
            for k_ in np.geomspace(1e2, 1e9, 15):
                q = Wx * (2 + 3 * lam0) / (lam0 * k_ * k_); rts = np.roots(np.polyadd(np.polymul([1, 0, -c2 * k_ * k_], [-q, 0, 1]), [1 + Wx])); bs_ = max(bs_, max(rts.imag) / math.sqrt(1 + Wx))
check("S2_S3_waves", bs_ <= 1 + 1e-6, f"with a sound speed (S2) or wave pressure c2 = k^2/(4 m^2) (S3) growth is never faster than ordinary clumping: largest ratio {bs_:.4f}")
gt = sp.symbols("gt", positive=True); lp = -gt; kS5 = sp.factor((2 + 3 * lp) / lp); wS5 = sp.simplify(-lp / (2 + 3 * lp))
check("S5", kS5.subs(gt, sp.Rational(1, 10)) < 0 and wS5.subs(gt, sp.Rational(1, 10)) > 0 and wS5.subs(gt, 1) < 0 and sp.simplify(wS5 - gt / (2 - 3 * gt)) == 0, f"S1 + (gamma/2)(box theta)^2: kinetic {kS5}, speed^2 {wS5}: ghost for 0 < gt < 2/3, gradient instability above and for gt < 0. DEAD (agrees with CFG152)")
P("S0 (clock-borne): section 2, growing at every wavelength. DEAD for every lambda > 0")

# ================================================================= 5. S3 mass window (M2) and gates
P("\n== 5. Mutation M2: can a light oscillating field stay out of galaxies and still be cold for the CMB?")
hb = 1.054571817e-34; eV = 1.602176634e-19; h = 0.674; Om = 0.315; OC = 0.2645
def kJ(m, a_): return (16 * math.pi * G * OC * 3 * (h * 1e5 / MPC) ** 2 / (8 * math.pi * G) * a_ ** -3) ** 0.25 * math.sqrt(m * eV / C ** 2 / hb) * a_ * MPC
mlo = brentq(lambda l: kJ(10 ** l, 1 / 3400) - 0.2, -30, -20); mhi = lambda v, R: 2 * math.pi * hb / (v * 1e3 * R * KPC) * C ** 2 / eV
P(f"   linear waves at equality cold down to k = 0.2 per Mpc: m >= {10 ** mlo:.1e} eV (own estimate). Wave longer than 100 kpc at 200 km/s: m <= {mhi(200, 100):.1e} eV; longer than 30 kpc at 100 km/s: m <= {mhi(100, 30):.1e} eV")
P(f"   So the CMB alone leaves a window of a factor {mhi(200, 100) / 10 ** mlo:.0f}. The forest closes it: cold to k = 10 per Mpc at z = 5.4 needs m >= {10 ** brentq(lambda l: kJ(10 ** l, 1 / 6.4) - 30, -30, -18):.1e} eV (three times the Jeans wavenumber), and the record's own transfer rows need 7.6e-23 eV against at most 1.3e-24 (factor 57). M2 CLOSED on the record's rows")

P("\n== 6. Growth of structure (G14's growth and lensing rows): the lambda term switches the law on in the web")
kv = np.geomspace(1e-5, 1e2, 6000); Gam = Om * h
def T(q_): q = q_ / (Gam * h); return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25
Pk = kv ** 0.965 * T(kv) ** 2; xw = kv * 8 / h; wn = 3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3; itg = lambda F: float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(kv)))
Pk *= 0.81 ** 2 / itg(Pk * wn ** 2 * kv ** 2 / (2 * math.pi ** 2)); H0 = h * 1e5 / MPC; grms = 1.5 * H0 ** 2 * Om * math.sqrt(itg(Pk / (2 * math.pi ** 2))) * MPC
def Dl(a_): u = np.linspace(1e-6, a_, 4000); F = (u * np.sqrt(Om * u ** -3 + 1 - Om)) ** -3; return 2.5 * Om * math.sqrt(Om * a_ ** -3 + 1 - Om) * float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(u)))
D1 = Dl(1.0); agr = np.geomspace(1e-9, 1, 400); Dg = np.array([Dl(q) if q > 1e-4 else q for q in agr]) / D1
P(f"   typical Newtonian field of the web today (own BBKS spectrum, sigma8 0.81): {grms:.2e} m/s^2; at a = 1/3 {grms * np.interp(1 / 3, agr, Dg) * 9:.2e}")
GROW = {}
def Wmean(y): return (2 * WT(y) + WL(y)) / 3
def growth(foot, lam0, kM, law=True):
    kH = kM * C / (h * 1e5); base = 0.4 * kH ** 2 / Om * 1.0
    def afun(a_, d):
        if not law: Wx = 2e-3
        else:
            Dn = np.interp(a_, agr, Dg); ratio = max(abs(d) / (base * Dn * D1), 1.0) if a_ > 1e-3 else 1.0; y = max(grms * Dn / a_ ** 2 * ratio / A0[foot], 1e-6); Wx = max(float(Wmean(y)), 2e-3)
        return 2 * Wx / (1 + Wx)
    s = run(kH, lam0, afun, Om=Om, dens=True); return {a_: abs(float(s.sol(math.log(a_))[4])) / (base * np.interp(a_, agr, Dg) * D1) for a_ in (1 / 3, 1.0)}
if not MUT:
    s0 = growth("canonical", 1e-7, 0.05, law=False); check("growth_control", abs(s0[1.0] - 1) < 0.02 and abs(s0[1 / 3] - 1) < 0.02, f"law off, lambda 1e-7: growth over the standard one {s0[1/3]:.3f} at z = 2, {s0[1.0]:.3f} today")
    LG = [1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 4e-3, 4e-2]
    for f_ in FOOT:
        for kM in (0.05, 0.2):
            GROW[(f_, kM)] = [growth(f_, l0, kM) for l0 in LG]; P(f"[{f_}] k = {kM}/Mpc, growth over the standard one at z = 2 / today: " + ", ".join(f"{l0:g}: {q[1/3]:.2f}/{q[1.0]:.2f}" for l0, q in zip(LG, GROW[(f_, kM)])))
    for f_ in FOOT:
        F = lambda l: growth(f_, 10 ** l, 0.05)[1 / 3] - 1.020; lg_ = brentq(F, -9, -3, xtol=0.02); GROW[(f_, "max")] = 10 ** lg_; need = lmin(WT(0.01), 600)
        check(f"M3_{f_}", 10 ** lg_ < need, f"growth at k = 0.05/Mpc, z = 2 within 2 per cent needs lambda <= {10 ** lg_:.1e}; galaxies moving at 600 km/s with a field of 0.01 a0 need lambda >= {need:.1e}: NO COMMON VALUE, by a factor {need / 10 ** lg_:.0f}")
    lo_ = growth("canonical", 4e-3, 0.05, law=False); P(f"   lambda's own effect with the law off (weaker expansion for the same matter), lambda 4e-3: growth {lo_[1/3]:.3f} at z = 2, {lo_[1.0]:.3f} today")
    lown = 10 ** brentq(lambda l: growth("canonical", 10 ** l, 0.05, law=False)[1 / 3] - 1.020, -5, -1.5, xtol=0.01); P(f"   the same 2 per cent line on that alone: lambda <= {lown:.1e} (same early amplitude and matter density, nothing refitted), below the {lmin(WT(0.1), 3000):.1e} that 3000 km/s in 0.1 a0 needs")
    P(f"   slower galaxies do not close the gap: 300 km/s at 0.01 a0 needs {lmin(WT(0.01), 300):.1e}")
P("   M1, law on the baryons only: extra pull over the whole Newtonian pull = f_b W(f_b y), f_b = 0.156. Today: " + "; ".join(f"{f_} {0.156 * Wmean(0.156 * grms / A0[f_]):.2f}" for f_ in FOOT) + " (0 is the standard growth; the line allows about 0.02). M1 does not save growth")
P("   M4, lambda keyed on the smoothed field X: web field today over a0 " + "; ".join(f"{f_} {grms / A0[f_]:.4f}" for f_ in FOOT) + ". Galaxy outskirts, dwarfs and Pal 4 have the same values (0.001 to 0.03), so no key in X parts them")
P(f"   At recombination the web field at k = 0.02 / 0.1 per Mpc is about " + " / ".join(f"{3e-5 * kq * 1090 / MPC * C ** 2 / A0['canonical']:.0f}" for kq in (0.02, 0.1)) + " a0 (potential 3e-5), so the law adds " + " / ".join(f"{100 * WT(3e-5 * kq * 1090 / MPC * C ** 2 / A0['canonical']):.0f}" for kq in (0.02, 0.1)) + " per cent there; the CMB peaks were NOT COMPUTED")

P("\n== 7. The other gates")
J_ = json.load(open(rel("closure_2026_12_21/LCR1_looks_like_a_cluster/lcr1.json")))["res"]; D = json.load(open(rel("closure_2026_12_10/DCS1_decoupled_cold_sector/dcs1_gal.json"))); law = lambda gn, a0: gn / 2 + np.sqrt(gn * gn / 4 + a0 * gn)
for f_ in FOOT:
    nd = np.array([q[f_]["need"] - 1 for q in J_.values()]); P(f"[{f_}] M5, X-COP at R500 with the law on: cold mass wanted {np.median(nd):.2f} times the baryons (12 clusters, {nd.min():.2f} to {nd.max():.2f}); the CMB share is 5.41, so {100 * np.median(nd) / 5.41:.0f} per cent of it may be there")
    # own check of the cluster overshoot from need and R: g_obs, g_b recovered from need = g^2/(a0+g)/g_b and R = g/law(g_b)
    ov = []
    for q in J_.values():
        n_, R_ = q[f_]["need"], q[f_]["R"]; sol_ = brentq(lambda l: (lambda gb: (lambda go: go * go / (A0[f_] + go) / gb - n_)(R_ * float(law(gb, A0[f_]))))(10 ** l), -13, -8); gb = 10 ** sol_; ov.append(float(law(6.41 * gb, A0[f_])) / (R_ * float(law(gb, A0[f_]))))
    P(f"[{f_}]    with the full share the pull at R500 is {np.median(ov):.2f} times the measured one (median)")
    q = D["G10a"][f_]; P(f"[{f_}] G10a with an ordinary cold halo (DCS1, record's grader): rms {q['P_Lall']['rms']:.4f} (law on both), {q['P_Lbar']['rms']:.4f} (law on baryons only), {q['law_only']['rms']:.4f} without; line 0.0660")
    check(f"G10a_fails_{f_}", q["P_Lall"]["rms"] > 0.066, "FAILS the gate: SHO25's pass does not survive an ordinary separate cold component")
def spc(a0, mult):
    tab, rr = [], []; X5 = 5.41
    for ln in open(rel("real_research/data/SPARC_Lelli2016c.mrt")):
        w_ = ln.split()
        if len(w_) >= 18 and w_[1].isdigit(): tab.append((w_[0], float(w_[7]), float(w_[13])))
    for nm, L36, MHI in tab:
        p_ = rel(f"real_research/data/sparc_data/{nm}_rotmod.dat")
        if not os.path.exists(p_): continue
        d = np.genfromtxt(p_, comments="#"); 
        if d.ndim != 2 or len(d) < 3: continue
        R, Vo, eV_, Vg, Vd, Vb = (d[:, j] for j in range(6)); Bq = Vg * np.abs(Vg) + .5 * Vd * np.abs(Vd) + .7 * Vb * np.abs(Vb); ok = (R > 0) & (Vo > 0) & (eV_ / np.maximum(Vo, 1e-9) < .1) & (Bq > 0)
        Mb = (0.5 * L36 + 1.33 * MHI) * 1e9
        if not ok.any() or Mb <= 0: continue
        M2 = 6.41 * Mb; c2 = 5.71 * (M2 / (2e12 / .7)) ** -0.084; rho_c = 3 * (7e4 / MPC) ** 2 / (8 * math.pi * G); R2 = (3 * M2 * MS / (4 * math.pi * 200 * rho_c)) ** (1 / 3) / KPC; m = lambda q: np.log1p(q) - q / (1 + q)
        gb = Bq[ok] * 1e6 / (R[ok] * KPC); gc = mult * G * X5 * Mb * MS * m(np.minimum(R[ok], R2) * c2 / R2) / m(c2) / (R[ok] * KPC) ** 2; rr += (np.log10(Vo[ok] ** 2 * 1e6 / (R[ok] * KPC)) - np.log10(law(gb + gc, a0))).tolist()
    return np.array(rr)
for f_ in FOOT: r0_, r1_ = spc(A0[f_], 0), spc(A0[f_], 1); P(f"[{f_}] own quick check on {len(r0_)} SPARC points, fixed mass-to-light: median (measured - law) {np.median(r0_):+.3f} dex without, {np.median(r1_):+.3f} dex with the cold halo; so the law overshoots by {np.median(r0_) - np.median(r1_):.2f} dex more")
for f_ in FOOT:
    a0 = A0[f_]; X0 = eta_of(1.778e-10, a0); Ws = WT(X0); d_ = lambda l0: (1 + Ws) * (2 + 3 * l0) * (3.7e5 / C) ** 2 / l0; sat = {"canonical": 0.902, "alt": 0.988}[f_]; q2 = {"canonical": 1.69e-27, "alt": 1.78e-27}[f_]
    l3 = brentq(lambda l: sat * (1 + d_(10 ** l)) - 1, -8, 0); P(f"[{f_}] Sun moving at 370 km/s: extra pull changes by {d_(2e-3):.1e} at lambda 2e-3. G1 {q2 * (1 + d_(2e-3)):.3g} (line 5.2e-27); G3 worst planet {sat * (1 + d_(2e-3)):.3f} of its line; G3 needs lambda >= {10 ** l3:.1e}")
    Mg = 6e10; Rp = 109 * KPC; gn = lambda s: G * Mg * s * MS / Rp ** 2 / a0; xn = gn(1 + 5.41 * 0.6); P(f"[{f_}] G6: the key at Pal 4 with 60 per cent of a cold share in the Galaxy's field: X = {xn:.3f} (baryons alone {gn(1):.4f}); switch still {100 * math.exp(-(xn / 0.12) ** 2):.0f} per cent open")
rhoc = 0.01 * MS / PC ** 3; P(f"   local cold density 0.01 Msun/pc^3: pull at Saturn {4 / 3 * math.pi * G * rhoc * 9.58 * AU:.1e} m/s^2 (line 6.9e-15), tide {4 * math.pi * G * rhoc / 3:.1e} s^-2 (line 5.2e-27): G1 to G3 untouched")
ap = 7.0e-12; P(f"   G9 at the filter's alpha <= {ap:.0e} (SFR1), khronometric formulas at beta = 0: alpha1 = {-4 * ap:.1e}, alpha2 = {ap / (2 - ap) * (1 - ap * (1 + 4e-3) / 2e-3):.1e} at lambda 2e-3 (lines 1e-4, 4e-7)")
sl = float(slipW.subs({W: 0.6, r_: (2 + 6e-3) * (3.7e5 / C) ** 2 / 2e-3})); P(f"   G5: static bodies have no slip for any lambda. Moving at 370 km/s in a field like the Sun's outer one (W = 0.6): {sl:.1e} at lambda 2e-3, only on scales longer than the filter length")
kc = math.sqrt(math.log(2 * 1.0 / 2e-3)) / (30 * PC); E = 48.0; P(f"   clock waves slower than light exist only below k = {kc:.1e} per m (filter 30 pc); a 3e20 eV particle loses of order G E^2 k^2/c^3 = {G * E * E * kc * kc / C ** 3:.0e} W, {E / (G * E * E * kc * kc / C ** 3) / GYR:.0e} Gyr to stop: no Cherenkov limit here (order of magnitude)")
Vl = lambda s: float(np.sqrt(law(G * 6e10 * s * MS / (8.2 * KPC) ** 2, A0["canonical"]) * 8.2 * KPC)) / 1e3
cM = 5.71 * (6.41 * 6e10 / (2e12 / .7)) ** -0.084; R2 = (3 * 6.41 * 6e10 * MS / (4 * math.pi * 200 * 3 * (7e4 / MPC) ** 2 / (8 * math.pi * G))) ** (1 / 3) / KPC; mm = lambda q: math.log1p(q) - q / (1 + q); s8 = 5.41 * mm(8.2 * cM / R2) / mm(cM)
P(f"   G12: an ordinary cold halo puts {s8:.2f} of the baryons' mass inside 8.2 kpc and raises the law's Milky Way speed there by {100 * (Vl(1 + s8) / Vl(1) - 1):.0f} per cent (point-mass estimate). The registered scorers were NOT RUN")
P(f"\n{len(FAILS)} FAIL {FAILS}"); open(os.path.join(HERE, f"sho30{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
