#!/usr/bin/env python3
"""NWT9: an action whose law reads baryons only (CANDIDATES.md).   python3 -B nwt9.py -> nwt9.out ;  python3 -B nwt9.py MUTATE -> nwt9_MUTATE.out (cold put back on g; exit 1)
Information only. Footings never pooled. kappa = 1/2, 5.41 and L* are FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
MUT = "MUTATE" in sys.argv[1:]; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, FAILS = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: FAILS.append(n)
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MS, AU, C = 6.6743e-11, 1.98892e30, 1.495978707e11, 2.99792458e8; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC
h0, Om, R = 0.674, 0.315, 5.41; H0 = h0 * 1e5 / MPC; fb = 1 / (1 + R)
W = lambda y: np.sqrt(0.25 + 1 / y) - 0.5                       # nu - 1; g^2/(a0+g) = gN  <=>  g = gN (1 + W)
WLg = lambda y: W(y) - (1 / y) / (2 * np.sqrt(0.25 + 1 / y))    # response along the field
Wm = lambda y: (2 * W(y) + WLg(y)) / 3
GATE = {f: {} for f in FOOT}
sc = 0 if MUT else 1        # 1: cold on the lapse N exp(-eta); 0 (MUTATE): cold on g like everything else
P(f"NWT9{' MUTATE (cold put back on the metric of baryons and light)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")

P("\n== 1. C2's static equations, radial fields, from the action (sympy)")
r, Gs, a0s = sp.symbols("r G a0", positive=True)
Ph, Ps, et, vp = [sp.Function(n)(r) for n in ("Phi", "Psi", "eta", "phi")]; rb, rc = sp.Function("rho_b")(r), sp.Function("rho_c")(r); Qf = sp.Function("Q")
d = lambda f: sp.diff(f, r)
grav = 2 * d(Ps) ** 2 - 4 * d(Ph) * d(Ps)                       # sqrt(-g) R, static weak field, N = 1 + Phi, space (1 - 2 Psi)
law = 4 * d(Ph) * d(et) - 2 * d(et) ** 2 - 4 * d(et) * d(vp) + 2 * a0s ** 2 * Qf(d(vp) ** 2 / a0s ** 2)
Lst = r ** 2 * ((grav + law) / (16 * sp.pi * Gs) - rb * Ph - rc * (Ph - sc * et))
EL = lambda f: sp.expand(sp.diff(Lst, f) - d(sp.diff(Lst, d(f))))
lap = lambda f: sp.expand(d(r ** 2 * d(f)))
e_ps, e_ph, e_et, e_vp = EL(Ps), EL(Ph), EL(et), EL(vp)
check("lensing", sp.simplify(e_ps * 4 * sp.pi * Gs - (lap(Ph) - lap(Ps))) == 0, "Psi's equation is lap Phi = lap Psi: light is bent by the same potential that moves matter, cold share included")
# e_ph: lap(Psi) - lap(eta) = 4 pi G (rho_b + rho_c);  e_et: lap(Phi) - lap(eta) - lap(phi) = 4 pi G sc rho_c ... with Psi = Phi
tot = sp.simplify(e_ph * 4 * sp.pi * Gs - (lap(Ps) - lap(et) - 4 * sp.pi * Gs * r ** 2 * (rb + rc)))
P(f"   Phi's equation: lap(Psi - eta) = 4 pi G (rho_b + rho_c), residual {tot}")
src = sp.simplify(sp.expand((e_ph + e_et + e_ps) * 4 * sp.pi * Gs - lap(vp)) / (-4 * sp.pi * Gs * r ** 2))
P(f"   summed equations: lap phi = 4 pi G x [{src}]: the source the law reads")
check("cold_drops_out", sp.simplify(src - rb) == 0, "the law's source holds baryons only")
P("   phi's equation: lap eta = div(Q' grad phi), Q' = nu - 1: eta is the law's extra pull. Baryons and light feel Phi = (Newton of everything) + eta; the cold component feels Phi - eta = Newton of everything")
ff = sp.symbols("A p"); el = sp.solve(sp.diff(4 * ff[0] * r - 2 * r ** 2 - 4 * r * ff[1], r), r)[0]
red = sp.expand((4 * ff[0] * r - 2 * r ** 2 - 4 * r * ff[1]).subs(r, el) - 2 * (ff[0] - ff[1]) ** 2)
check("reduces_to_model_A", red == 0, "with no cold component eta can be eliminated and 4A.Deta - 2|Deta|^2 - 4Deta.Dphi becomes 2|A - Dphi|^2: SHO30's action, exactly")

P("\n== 2. Linear waves: baryons + cold + clock in a uniform field (units 16 pi G = c = 1, slope W; static background, k above the clock's own Jeans scale)")
z, zd, U, F_, e_, f_, Sb, Sc, Sbd, Scd = sp.symbols("z zd U Phi eta phi Sb Sc Sbd Scd"); k, la, w, pb, pc = sp.symbols("k lambda W rho_b rho_c", positive=True)
L2 = (-(6 + 9 * la) * zd ** 2 + (4 + 6 * la) * zd * k * U - la * k ** 2 * U ** 2 + 2 * k ** 2 * z ** 2 + 4 * k ** 2 * z * F_ + 4 * k ** 2 * F_ * e_ - 2 * k ** 2 * e_ ** 2 - 4 * k ** 2 * e_ * f_ + 2 * w * k ** 2 * f_ ** 2
      + pb * (Sbd + U) ** 2 / 2 + pc * (Scd + U) ** 2 / 2 + pb * k * Sb * F_ + pc * k * Sc * (F_ - sc * e_))
sol = sp.solve([sp.diff(L2, q) for q in (U, F_, e_, f_)], [U, F_, e_, f_], dict=True)[0]; Lr = sp.expand(sp.simplify(L2.subs(sol)))
q, qd = [z, Sb, Sc], [zd, Sbd, Scd]
Km = sp.Matrix(3, 3, lambda i, j: sp.diff(Lr, qd[i], qd[j])); Vm = -sp.Matrix(3, 3, lambda i, j: sp.diff(Lr, q[i], q[j]))
mix = [sp.simplify(sp.diff(Lr, qd[i], q[j])) for i in range(3) for j in range(3)]; assert all(m == 0 for m in mix)
kap = la * k ** 2 - (pb + pc) / 2; m3 = sp.factor(sp.simplify(Km.det())); lead = 4 * k ** 2 * pb * pc * (2 + 3 * la) / kap
check("det_kinetic", sp.simplify(m3 - lead) == 0, f"determinant of the kinetic form = {m3} : positive when lambda k^2 > 8 pi G rho")
Kf, Vf = sp.lambdify((k, la, w, pb, pc), Km, "numpy"), sp.lambdify((k, la, w, pb, pc), Vm, "numpy"); worst = far = 0; kmin = 1e9; rng = np.random.default_rng(9)
for _ in range(4000):
    l_, w_, fr = 10 ** rng.uniform(-6, -1.4), 10 ** rng.uniform(-6, 3), rng.uniform(0.02, 0.98); lk = rng.uniform(1, 9); kk = math.sqrt(10 ** lk / l_)
    K_, V_ = np.array(Kf(kk, l_, w_, fr, 1 - fr), float), np.array(Vf(kk, l_, w_, fr, 1 - fr), float); s = 1 / np.sqrt(np.abs(np.diag(K_))); K_ = K_ * np.outer(s, s); V_ = V_ * np.outer(s, s)
    ev = np.linalg.eigvalsh(K_); kmin = min(kmin, ev[0]); o2 = np.linalg.eigvals(np.linalg.solve(K_, V_)); gr = -o2.real.min() / (0.25 * (1 + w_ * fr)); worst = max(worst, gr); far = max(far, gr if lk > 3 else 0)
check("H1_no_ghost", kmin > 0, f"kinetic form positive in 4000 random cases (lambda 1e-6 to 0.04, W 1e-6 to 1e3, baryon share 2 to 98 per cent); smallest scaled eigenvalue {kmin:.2e}")
P(f"   fastest growth squared over 4 pi G (rho + W rho_b): {worst:.4f} over the whole scan, {far:.6f} once lambda k^2 exceeds 1000 x 16 pi G rho")
check("H2_no_gradient_instability", worst < 1.01 and far < 1.0001, "nothing grows faster than clumping with the law's own pull on baryons, at any wavelength scanned")
fast = sp.limit(sp.simplify((Vm[0, 0] / Km[0, 0]).subs({pb: 0, pc: 0})) / k ** 2, k, sp.oo); P(f"   the clock's own wave: omega^2/k^2 = {sp.factor(fast)} (SHO30: lambda/(W(2+3 lambda)))")
for f in FOOT: GATE[f].update(S="cold_drops_out" not in FAILS, H1="H1_no_ghost" not in FAILS, H2="H2_no_gradient_instability" not in FAILS, H3="lensing" not in FAILS)

P("\n== 3. Planets, wave speed, preferred frame: carried from SHO25/SHO30 because C2 without cold IS that action (section 1)")
P("   stored: Saturn 0.902 / 0.988 of its line; tide 1.69e-27 / 1.78e-27 of 5.2e-27 s^-2; alpha1 -3e-11, alpha2 4e-12 (lines 1e-4, 4e-7); tensor waves at c, only the trace K enters. Alt's planet row has a margin of 1 per cent")
rhoL = 0.4 * 1.783e-21; P(f"   cold component near the Sun (0.4 GeV/cm^3, LCDM's local density): pull at Saturn {4*math.pi/3*G*rhoL*9.58*AU:.1e} m/s^2, as in LCDM; baryons and light see it as ordinary mass")
for f in FOOT: GATE[f].update(H4=True, H5=True, H6=True)

P("\n== 4. H7: the expanding universe. A uniform eta(t) enters only through the cold lapse N exp(-eta)")
xi, Hs, rcs, eb, N_, as_ = sp.symbols("xi H rho_c eta_bar N a", positive=True); ad = sp.symbols("adot", positive=True)
Lfrw = lambda X: (-(6 + 9 * la) * as_ * ad ** 2 / N_ - 9 * X * as_ * ad ** 2 / N_ * eb ** 2) / (16 * sp.pi * Gs) - N_ * as_ ** 3 * rcs * sp.exp(-sc * eb)
e0 = sp.simplify(sp.diff(Lfrw(0), eb)); P(f"   as written: dL/d eta_bar = {e0} = 0")
check("H7_as_written", e0 == 0, "the equation of the uniform part has a solution with cold present" if e0 == 0 else "NO solution unless the cold density is zero: C2 as written has no universe with a cold component in it")
eta_bar = Om * R / (1 + R)
P("   rescue (a): add -xi K^2 eta^2 to the bracket. It adds no gradient and vanishes where K = 0; in the universe K = 3H and eta_bar = Omega_c(t)/(3 xi) at first order")
sa = sp.series(sp.diff(Lfrw(xi), eb).subs({N_: 1, as_: 1, ad: Hs}), eb, 0, 2).removeO(); s1 = sp.solve(sa.subs(la, 0).coeff(eb, 1) * eb + sa.coeff(eb, 0), eb)[0] if not MUT else 0
P(f"   first order: eta_bar = {sp.simplify(s1)}")
for X in (30, 100, 1000): P(f"   xi = {X}: eta_bar rises to {R/(1+R)/3/X:.1e} in the matter era (that much change of the cold mass per unit), expansion rate shifted by about {(R/(1+R))**2/X/12:.1e}")

P("\n== 5. What rescue (a) does to the law in galaxies: eta gets a mass, 4.5 xi (H/c)^2 / (1/W)")
def kept(M, rout, X, a0):
    """fraction of the baryons' Newtonian field left as the law's source at rout; point mass, eta -> 0 far away"""
    c = 4.5 * X * (H0 / C) ** 2; r0 = 5 * KPC; rmax = 30 * MPC
    def rhs(u, s): rr = math.exp(u); gN = G * s[0] / rr ** 2; g = max(gN, 1e-22); return [rr ** 3 * c * s[1] / G, rr * W(g / a0) * g if gN > 0 else 0.0]
    def end(e0_):
        ev = lambda u, s: s[0] - 1e-6 * M; ev.terminal = True; ev2 = lambda u, s: s[1]; ev2.terminal = True
        return solve_ivp(rhs, (math.log(r0), math.log(rmax)), [M, e0_], events=[ev, ev2], rtol=1e-8, atol=[1e-9 * M, 1e-3], dense_output=True)
    lo, hi = -1e13, 0.0      # too deep: source used up first; too shallow: eta reaches 0 first
    for _ in range(70):
        m = 0.5 * (lo + hi); s = end(m)
        if len(s.t_events[1]) or (s.status == 0 and s.y[1, -1] > -1): hi = m
        else: lo = m
    s = end(lo); u = min(math.log(rout), s.t[-1]); return float(s.sol(u)[0]) / M
XM = {}; XM1 = {}
for f in FOOT:
    row = [(X, kept(1e11 * MS, 0.3 * MPC, X, A0[f])) for X in (1e3, 1e5, 1e6, 1e7)]
    lim = lambda ro: 10 ** brentq(lambda l: kept(1e11 * MS, ro, 10 ** l, A0[f]) - 0.81, 2, 9, xtol=0.01)
    XM[f], XM1[f] = lim(0.3 * MPC), lim(1.0 * MPC)
    P(f"[{f}] 1e11 Msun of baryons, source left at 0.3 Mpc: " + ", ".join(f"xi {X:.0e}: {q_:.3f}" for X, q_ in row) + f". Pull right to 10 per cent (source 0.81) needs xi <= {XM[f]:.2e} at 0.3 Mpc, {XM1[f]:.2e} at 1 Mpc")
P(f"   health of the new term: the form lambda dK^2 + 4 H Omega_c dK deta + 9 xi H^2 deta^2 is positive when xi > 4 Omega_c^2/(9 lambda) = {4*(R/(1+R))**2/9/8.1e-3:.0f} at lambda 8.1e-3")

P("\n== 6. H8: growth of structure and the CMB, law on the baryons only, clock at rest")
kv = np.geomspace(1e-5, 1e2, 6000); T = lambda q_: np.log(1 + 2.34 * q_) / (2.34 * q_) * (1 + 3.89 * q_ + (16.1 * q_) ** 2 + (5.46 * q_) ** 3 + (6.71 * q_) ** 4) ** -0.25
itg = lambda F, x_=kv: float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(x_))); Pk = kv ** 0.965 * T(kv / (Om * h0 * h0)) ** 2; xw = kv * 8 / h0
Pk *= 0.81 ** 2 / itg(Pk * (3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3) ** 2 * kv ** 2 / (2 * math.pi ** 2)); grms = 1.5 * H0 ** 2 * Om * math.sqrt(itg(Pk / (2 * math.pi ** 2))) * MPC
E2 = lambda a: Om / a ** 3 + 1 - Om
def grow(a0, kM, X, law=True, floor=0.0, ai=1e-3):
    def rhs(u, y):
        a = math.exp(u); e2 = E2(a); om = Om / a ** 3 / e2; q_ = 2 - 1.5 * om; B = 0.0
        if law:
            Dn = max(abs(y[1]) / max(abs(STD(u)), 1e-30), 1e-3) if STD else 1.0
            yy = max(fb * grms * Dstd(a) / a ** 2 * Dn / a0, 1e-9); f1 = 1 / Wm(yy) + floor; kp = kM / a; B = kp ** 2 / (f1 * kp ** 2 + 4.5 * X * (H0 / C * MPC) ** 2 * e2)
        g = 1.5 * om * ((1 - fb) * y[0] + fb * y[1]); return [y[2], y[3], g - q_ * y[2], g + 1.5 * om * fb * B * y[1] - q_ * y[3]]
    s = solve_ivp(rhs, (math.log(ai), 0), [1, 0, 1, 0], rtol=1e-7, atol=1e-10, dense_output=True); return s.sol
STD = None; Dtab = grow(1, 0.1, 0, law=False); tot_ = lambda s, a: (1 - fb) * s(math.log(a))[0] + fb * s(math.log(a))[1]
Dstd = lambda a: tot_(Dtab, a) / tot_(Dtab, 1.0); STD = lambda u: Dtab(u)[1]
def Dg(a): u = np.geomspace(1e-7, a, 6000); return math.sqrt(E2(a)) * itg((u * np.sqrt(E2(u))) ** -3, u)
check("growth_control", abs(Dstd(1 / 3) / (Dg(1 / 3) / Dg(1.0)) - 1) < 0.01, f"law off: growth from z = 2 to today {1/Dstd(1/3):.3f}, textbook {Dg(1.0)/Dg(1/3):.3f}")
P(f"   typical field of the web today {grms:.2e} m/s^2 (all matter), baryons' part {fb*grms:.1e}")
GR = {}
for f in FOOT:
    for X, nm in ((0, "xi 0"), (XM[f], f"xi {XM[f]:.1e} (largest that keeps the law to 0.3 Mpc)")):
        for kM in (0.05, 0.2, 1.0):
            s = grow(A0[f], kM, X); GR[(f, X > 0, kM)] = [tot_(s, a) / tot_(Dtab, a) for a in (1 / 3, 1.0)]
        P(f"[{f}] {nm}: total growth over the standard one, z = 2 / today: " + "; ".join(f"k {kM}: {GR[(f, X > 0, kM)][0]:.2f} / {GR[(f, X > 0, kM)][1]:.2f}" for kM in (0.05, 0.2, 1.0)))
    need = {kM: 10 ** brentq(lambda l: max(tot_(grow(A0[f], kM, 10 ** l), a) / tot_(Dtab, a) for a in (1 / 3, 1.0)) - 1.02, 0, 10, xtol=0.02) for kM in (0.05, 0.2)}
    P(f"[{f}] 2 per cent needs xi >= {need[0.05]:.1e} (k 0.05), {need[0.2]:.1e} (k 0.2); galaxies allow {XM[f]:.1e} (0.3 Mpc) or {XM1[f]:.1e} (1 Mpc): gap at k 0.2 of a factor {need[0.2]/XM[f]:.1f} or {need[0.2]/XM1[f]:.0f}")
    ok = all(abs(v - 1) <= 0.02 for (ff_, x_, kM), v2 in GR.items() if ff_ == f and x_ and kM < 1 for v in v2); check(f"H8_growth_{f}", ok, "growth within 2 per cent at the largest xi galaxies allow"); GATE[f]["H8"] = ok
    fl = brentq(lambda F: max(tot_(grow(A0[f], 0.2, 0, floor=F), a) / tot_(Dtab, a) for a in (1 / 3, 1.0)) - 1.02, 0.01, 1e4)
    P(f"[{f}] rescue (b), a floor on eta's stiffness instead: growth needs floor >= {fl:.1f}, so the law's extra pull is at most {1/fl:.2f} of the baryons' Newtonian pull anywhere; the law at 0.01 a0 wants {W(0.01):.1f}. Dead")
    a_ = 1 / 1091; e2 = Om / a_ ** 3 * (1 + 1 / a_ / 3400)
    for kM in (0.02, 0.1):
        gb = fb * 3e-5 * kM / a_ / MPC * C ** 2 / A0[f]; kp = kM / a_; B0 = float(Wm(gb)); BX = kp ** 2 / (kp ** 2 / B0 + 4.5 * XM[f] * (H0 / C * MPC) ** 2 * e2)
        P(f"[{f}] at recombination, k = {kM}: baryons' field {gb:.1f} a0; extra pull on the baryon-photon fluid over the whole Newtonian pull {100*fb*B0:.1f} per cent with xi 0, {100*fb*BX:.2f} with xi {XM[f]:.1e}. CMB peaks NOT COMPUTED")
P("   rescue (c), eta's stiffness raised by K^2 (natural size 9 H^2 c^2 / a0^2): the clock's own equation makes K uniform, delta K = 2 v g_law / (lambda c^2)")
for f in FOOT: P(f"[{f}] galaxy at 300 km/s, lambda 8.1e-3: delta K / 3H = {2*3e5*A0[f]/(8.1e-3*C**2)/(3*H0):.3f}. K is 3H inside galaxies as in the web, so the key cannot tell them apart. Dead; size today would be {9*H0**2*C**2/A0[f]**2:.0f}")

P("\n== 6b. Own attack on section 6 (added after its numbers; DEPARTURES D2)")
LOWN = lambda l_: 0.02 * l_ / 1.3e-3      # SHO30: lambda alone speeds growth by 2 per cent at lambda 1.3e-3
P(f"   lambda's own growth (stored, SHO30): lambda 9.2e-4 (600 km/s at 0.01 a0) costs {100*LOWN(9.2e-4):.1f} per cent, 8.1e-3 (3000 km/s at 0.1 a0) costs {100*LOWN(8.1e-3):.0f}. Only 9.2e-4 to 1.3e-3 is left; cluster members at 3000 km/s then lose the law by more than 10 per cent")
bar = lambda s, a: s(math.log(a))[1] / Dtab(math.log(a))[1]
for f in FOOT:
    X1 = 10 ** brentq(lambda l: kept(1e11 * MS, 0.1 * MPC, 10 ** l, A0[f]) - 0.81, 2, 10, xtol=0.01); worst_f = 0
    ex = max(tot_(grow(A0[f], 0.2, XM[f]), a) / tot_(Dtab, a) - 1 for a in (1 / 3, 1.0)); P(f"[{f}] k 0.2, law part {100*ex:.2f} per cent + lambda {100*LOWN(9.2e-4):.1f} = {100*(ex+LOWN(9.2e-4)):.2f} per cent (line 2)")
    for X, nm in ((XM[f], "law kept to 0.3 Mpc"), (X1, "law kept only to 0.1 Mpc")):
        v = [(kM, tot_(grow(A0[f], kM, X), 0.25) / tot_(Dtab, 0.25), bar(grow(A0[f], kM, X), 0.25)) for kM in (1.0, 3.0, 10.0)]
        P(f"[{f}] forest scales, z = 3, xi {X:.1e} ({nm}): growth over the standard one, all matter / baryons: " + "; ".join(f"k {kM:g}: {q1:.2f} / {q2:.2f}" for kM, q1, q2 in v))
        if X == XM[f]: vb = v[1][2]
    nf = 10 ** brentq(lambda l: bar(grow(A0[f], 3.0, 10 ** l), 0.25) - 1.05, 2, 12, xtol=0.02)
    P(f"[{f}] gas at k = 3 per Mpc within 5 per cent at z = 3 needs xi >= {nf:.1e}: {nf/XM[f]:.0f} times what the law to 0.3 Mpc allows, {nf/X1:.1f} times what the law to 0.1 Mpc allows")
    n10 = 10 ** brentq(lambda l: bar(grow(A0[f], 10.0, 10 ** l), 0.25) - 1.05, 2, 13, xtol=0.02); P(f"[{f}] the same at k = 10 per Mpc (gas pressure ignored) needs xi >= {n10:.1e}: {n10/X1:.0f} times what the law to 0.1 Mpc allows")
    ok = vb < 1.05 and nf < XM[f]; check(f"H8_forest_{f}", ok, f"gas clumping at k = 3 per Mpc, z = 3: {vb:.2f} times the standard one (line 1.05)"); GATE[f]["H8"] = GATE[f]["H8"] and ok

P("\n   streaming: baryons or cold moving along the wave relative to the clock (lambda 1e-3, W 1 and 10)")
def roots(l_, w_, pb_, pc_, kk, vb_, vc_):
    """growth rates from the full linear system; unknowns z, U, Phi, eta, phi, Sb, Sc and velocities, as sigma M1 + M0 (generalised eigenproblem)"""
    # L = 1/2 X^dag [..] X; rows are the Euler equations in e^{sigma t}, with D = sigma + i k v for each fluid
    n = 9; A = np.zeros((n, n), complex); B = np.zeros((n, n), complex)   # (A + sigma B) x = 0; x = z, zt(=k z'), U, Phi, eta, phi, Sb, Sc, spare
    c = 2 + 3 * l_
    def poly(sg):
        Db, Dc = sg + 1j * kk * vb_, sg + 1j * kk * vc_; m = np.zeros((7, 7), complex); Z, UU, PH, ET, VP, SB, SC = range(7)
        m[Z] = [6 * c * sg * sg + 4 * kk ** 2, -2 * c * kk * sg, 4 * kk ** 2, 0, 0, 0, 0]
        m[UU] = [2 * c * kk * sg, -2 * l_ * kk ** 2 + pb_ + pc_, 0, 0, 0, pb_ * Db, pc_ * Dc]
        m[PH] = [4 * kk ** 2, 0, 0, 4 * kk ** 2, 0, pb_ * kk, pc_ * kk]
        m[ET] = [0, 0, 4 * kk ** 2, -4 * kk ** 2, -4 * kk ** 2, 0, -sc * pc_ * kk]
        m[VP] = [0, 0, 0, -4 * kk ** 2, 4 * w_ * kk ** 2, 0, 0]
        m[SB] = [0, -pb_ * Db, pb_ * kk, 0, 0, -pb_ * Db ** 2, 0]
        m[SC] = [0, -pc_ * Dc, pc_ * kk, -sc * pc_ * kk, 0, 0, -pc_ * Dc ** 2]
        return m
    M0, Mp, Mm = poly(0), poly(1), poly(-1); M2 = (Mp + Mm) / 2 - M0; M1 = (Mp - Mm) / 2; s_ = np.array([kk, kk, 1, 1, 1, 1, 1.])
    BB = np.block([[np.eye(7), np.zeros((7, 7))], [np.zeros((7, 7)), M2]]); AA = np.block([[np.zeros((7, 7)), np.eye(7)], [-M0, -M1]])
    import scipy.linalg as sl; ev = sl.eig(AA, BB, right=False); ev = ev[np.isfinite(ev)]; ev = ev[np.abs(ev) < 1e3 * max(kk, 1)]; return max(ev.real)
for w_ in (1.0, 10.0):
    vcl = math.sqrt(1e-3 / (w_ * 2.003)); base = 0.5 * math.sqrt(1 + w_ * fb)
    for nm, i_ in (("baryons", 0), ("cold", 1)):
        g_ = [[roots(1e-3, w_, fb, 1 - fb, kk, *((x_ * vcl, 0) if i_ == 0 else (0, x_ * vcl))) / base for kk in (1e3, 1e4, 1e5)] for x_ in (0.0, 0.5, 1.0, 1.5)]
        P(f"   W {w_:g}, clock wave speed {vcl*C/1e3:.0f} km/s, {nm} streaming at 0 / 0.5 / 1 / 1.5 of it, growth over the clumping rate at k = 1e3, 1e4, 1e5: " + "; ".join(", ".join(f"{q1:.2f}" for q1 in g1) for g1 in g_))

P("\n== 7. H8: unequal fall of baryons and cold")
for f in FOOT:
    a0 = A0[f]; row = []
    for rk in (20, 50, 100):
        gb = G * 6e10 * MS / (rk * KPC) ** 2; x_ = rk / 20.0; m = lambda q_: math.log(1 + q_) - q_ / (1 + q_); gc = G * R * 6e10 * MS * m(x_) / m(10.0) / (rk * KPC) ** 2; row.append((rk, gb * W(gb / a0) / (gb + gc), gb * W(gb / a0) / a0))
    P(f"[{f}] Milky Way (6e10 Msun, cold halo of 5.41 times that, scale 20 kpc): extra pull on stars over the cold component's pull: " + ", ".join(f"{rk} kpc {q_:.2f}" for rk, q_, _ in row) + ". Line about 0.1 (PROVISIONAL, for satellites held together by cold matter): FLAGGED")
    P(f"[{f}] laboratory: C2 0 exactly (all atoms on one metric). C1, charge = baryon number: unscreened {9.05e-4*a0/7.9:.1e} against 7.0e-15; the law's extra pull on Earth is {a0/7.9:.1e} of g")
P("   stars, gas, dust, antimatter, light, neutrinos: all on g, equal fall exactly. The premise is 'the cold component sits on its own lapse', not 'the law knows baryon number'")

P("\n== 8. The other candidates")
for f in FOOT:
    a0 = A0[f]; v2 = math.sqrt(G * 6e10 * MS * a0); D, b, Rm = 40 * MPC, 8 * KPC, 300 * KPC
    t_ = 2 / C ** 3 * v2 * quad(lambda s: math.log(Rm / math.hypot(b, s)) if math.hypot(b, s) < Rm else 0, 0, Rm, limit=200)[0]
    P(f"[{f}] C3: gravity waves skip eta, light does not: delay from the Milky Way's law potential out to 300 kpc alone {t_:.1e} s, allowed 1.7 s. FAILS H5 (DEC1 has 3.5e7 / 3.9e7 s)")
gb_, gc_, Mf = sp.symbols("g_b g_c"), None, None
P("   C1: photons carry no baryon number, so eta bends no light: at 0.01 a0 lensing sees 1 part in " + f"{1+W(0.01):.0f} of the baryons' dynamical mass. FAILS H3 on both footings")
P("   C4: the function depends on grad(Phi - Phi_c), whose source is rho_b - rho_c: with 5.41 times as much cold the law reads mostly the cold component, with the wrong sign. FAILS S on both footings")

P("\n== 9. Word")
order = ["S", "H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8"]
for f in FOOT:
    GATE[f]["H7"] = not MUT      # with rescue (a)
    fail = [g for g in order if not GATE[f][g]]; P(f"[{f}] C2 with rescue (a): " + ", ".join(f"{g} {'meets' if GATE[f][g] else 'FAILS'}" for g in order)); P(f"[{f}] WORD: " + ("ACTION FOUND" if not fail else f"FAILS AT {fail[0]}"))
exp = {"H7_as_written", "H8_forest_canonical", "H8_forest_alt"}; bad = set(FAILS) != exp
P(f"\nchecks failed: {sorted(FAILS)}; {'not ' if bad else ''}the set reported in RESULT.md")
open(os.path.join(HERE, f"nwt9{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
