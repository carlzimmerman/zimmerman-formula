#!/usr/bin/env python3
"""BLW5: preferred-time actions for the window law. Rows R1 to R9 of CANDIDATES.md.
    python3 -B blw5.py | MUTATE | MUTATE2   -> blw5[_TAG].out ; exit 0 = the lane's identities hold and the word is favourable
MUTATE: deep constant of H times 2/3. MUTATE2: the window energy enters the action with the wrong sign. Both must change the word, exit 1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, sympy as sp, mpmath as mp
from scipy.special import spherical_jn
from scipy.integrate import quad
trapz = getattr(np, 'trapezoid', None) or np.trapz
HERE = os.path.dirname(os.path.abspath(__file__)); TAG = "_MUTATE2" if "MUTATE2" in sys.argv else "_MUTATE" if "MUTATE" in sys.argv else ""
M1 = TAG == "_MUTATE"; SG = -1 if TAG == "_MUTATE2" else 1; OUT = []; BAD = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def chk(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
    return bool(ok)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G, c, pc, Ms, AU = 6.6743e-11, 2.99792458e8, 3.0857e16, 1.98892e30, 1.495979e11
kpc = 1e3 * pc; nu = lambda y: .5 + np.sqrt(.25 + 1 / y)

P("== 0. The law on a window: balls (B) and heat windows (K)")
def HB(u):
    s, q = np.sqrt(u), np.sqrt(u + 16); r = .5 + q / (2 * s) - 4 / (s * q) - 16 / (s * q**3)
    r = np.where(u > 3e3, 1 + 128 / np.maximum(u, 1)**3, r)                                    # series, cancellation in the closed form
    return r - .25 / s / (1 + u) if M1 else r
U = sp.Symbol('u', positive=True); Hs = sp.Rational(1, 2) + sp.sqrt(U + 16) / (2 * sp.sqrt(U)) - 4 / sp.sqrt(U) / sp.sqrt(U + 16) - 16 / sp.sqrt(U) / (U + 16)**sp.Rational(3, 2)
P("   balls, large u: H - 1 = " + str(sp.series(Hs.subs(U, 1 / sp.Symbol('e', positive=True)), sp.Symbol('e', positive=True), 0, 5)).replace("1 + ", "", 1) + "   (e = 1/u)")
EBf = sp.lambdify(U, sp.simplify(sp.diff(U * Hs, U)), 'numpy')
def EB(u): u = np.asarray(u, float); r = np.where(u > 3e3, -256 / np.maximum(u, 1)**3, EBf(u) - 1); return SG * r        # d[u(H-1)]/du
c0 = 4 * np.pi / 3 * np.sqrt(10)
def HKs(u):   # exact series: law around a point mass solved power by power (multiplier D(p) of u^-p)
    mp.mp.dps = 30 + int(.6 * u); u = mp.mpf(u); h = mp.mpf(1) / 2; e = mp.mpf(1) / 2; k = 0; cc = 4 * mp.pi / 3 * mp.sqrt(10); f = mp.mpf(3) / 2
    while True:
        p = mp.mpf(1) / 2 - k; D = 8 * mp.pi * (4 * mp.pi)**(-f * (1 - p)) * (2 - p)**(-f) * ((1 - p) / (4 * (2 - p)))**(p - mp.mpf(1) / 2) * 2 * mp.gamma(f - p)
        t = mp.binomial(mp.mpf(1) / 2, k) * mp.mpf(4)**-k * (u / cc)**(-p) / D * (mp.mpf(2) / 3 if M1 and k == 0 else 1); h += t; e += t * (1 - p); k += 1
        if k > 10 and abs(t) < mp.mpf(10)**-20: return float(h), float(e - 1)
lu = np.linspace(np.log(1e-12), np.log(512), 220); tab = np.array([HKs(float(np.exp(x))) for x in lu]); g1 = np.exp(lu) * (tab[:, 0] - 1)
hi = lu > np.log(60); A_, B_ = np.polyfit(lu[hi], g1[hi]**2, 1)                                    # u(H-1) = sqrt(A ln u + B) beyond the table
def gK(u): x = np.log(np.maximum(u, 1e-300)); y = np.exp(np.interp(x, lu, np.log(np.abs(g1)))); y = np.where(x < lu[0], np.exp(.5 * (x - lu[0])) * abs(g1[0]), y); return np.where(x > lu[-1], np.sqrt(np.maximum(A_ * x + B_, 0)), y)
def HK(u): return 1 + gK(u) / u
def EK(u):
    x = np.log(np.maximum(u, 1e-300)); y = np.interp(x, lu, tab[:, 1]); y = np.where(x < lu[0], np.exp(-.5 * (x - lu[0])) * tab[0, 1], y)
    return SG * np.where(x > lu[-1], A_ / (2 * np.exp(x) * np.sqrt(np.maximum(A_ * x + B_, 1e-9))), y)
for u in (1e-4, 1e-2, 1., 9., 56.25, 500.): P(f"   u {u:8g}: balls H {HB(u):.6f}, extra second derivative E {EB(u):+.3e} | heat H {HK(u):.6f}, E {EK(u):+.3e}")
P(f"   heat windows: deep H sqrt(u) = {HK(1e-10)*1e-5:.4f}; large u: u(H-1) = sqrt({A_:.4f} ln u {B_:+.4f}); series value at u = 1500: {1500*(HKs(1500.)[0]-1):.4f}, fit {gK(1500.):.4f}")

P("\n== R1. Static limit")
al, be, ze, et, ph = sp.symbols('alpha beta zeta eta phi'); k, lam, S = sp.symbols('k lambda S'); r, rc_ = sp.symbols('r r_c'); om = sp.Symbol('omega')
# Fields e^{-i om t + ikx}. lapse 1+alpha, shift D beta, h = e^{2 zeta}. Unit: M2/2 = 1. Extra window energy: + 2 k^2 S phi^2 (S = its second variation over Newton's)
bar = {q: sp.Symbol(str(q) + 'b') for q in (al, be, ze, et, ph)}; I = sp.I; sT, sTb = sp.symbols('T Tb')
def quadL(kind):
    d = lambda q: -I * om * q; db = lambda q: I * om * bar[q]; b = bar; sym = lambda f, g: f[0] * g[1] + f[1] * g[0]
    zd, ed = (d(ze), db(ze)), (d(et), db(et))
    if kind in ("W3", "W4"): zd = (zd[0] + sT, zd[1] + sTb)                                              # multiplier of the momentum constraint (NWT3 E4)
    B, a_, z_, e_, f_ = (be, b[be]), (al, b[al]), (ze, b[ze]), (et, b[et]), (ph, b[ph]); K = (3 * zd[0] + k**2 * B[0], 3 * zd[1] + k**2 * B[1])
    L = -6 * sym(zd, zd) - 4 * k**2 * sym(zd, B) + 2 * k**2 * sym(z_, z_) + 4 * k**2 * sym(a_, z_)
    L += 4 * k**2 * sym(a_, e_) - 2 * k**2 * sym(e_, e_) - 4 * k**2 * sym(e_, f_) + 2 * k**2 * S * sym(f_, f_)
    if kind == "W1": L += -4 * sym(ed, K)
    if kind in ("W1", "W2"): L += -lam * sym(K, K)
    L += -2 * r * (a_[0] + a_[1]) + 2 * ((-I * om * r) * B[1] + (I * om * r) * B[0])                  # dust: density r, flux fixed by its conservation
    if kind == "W4": L += -2 * rc_ * (a_[0] + a_[1] - e_[0] - e_[1]) + 2 * ((-I * om * rc_) * B[1] + (I * om * rc_) * B[0])   # cold on lapse N e^-(eta - mean)
    return sp.expand(L)
def solve(kind):
    L = quadL(kind); c_ = kind in ("W3", "W4"); v = [al, be, ze, et, ph] + ([sT] if c_ else []); vb = [bar[q] for q in v[:5]] + ([sTb] if c_ else [])
    # normalisation: the source terms are linear, quadratic ones doubled -> EL from d/d(conjugate)
    eq = [sp.diff(L, q) for q in vb]; A = sp.Matrix(len(v), len(v), lambda i, j: sp.diff(eq[i], v[j])); s = sp.Matrix([e.subs({q: 0 for q in v}) for e in eq]); return A, s, v
RES = {}
for kind in ("W1", "W2", "W3"):
    A, s, v = solve(kind); sol = A.LUsolve(-s); sol = [sp.simplify(q) for q in sol]; Phi = sp.simplify(sol[0] - I * om * sol[1]); Psi = -sol[2]
    ratio = sp.factor(sp.simplify(Phi / (-r / (2 * k**2)))); det = sp.factor(A.det()); RES[kind] = (ratio, det, sp.simplify(Phi - Psi), sol)
    P(f"   {kind}: Phi/Phi_N = {ratio};  slip Phi - Psi = {sp.factor(sp.simplify(Phi-Psi))};  phi/phi_N = {sp.simplify(sol[4]/(-r/(2*k**2)))}")
R1x = all(sp.simplify(RES[q][0].subs(om, 0) - 1 - S) == 0 for q in RES)
chk("R1a", R1x, "all three: static pull = (1 + S) Newton: matter sources phi alone (Lap phi = 4 pi G rho) and eta = -dE/dmu, so Phi = window law of rho, exactly at weak field")
P("   nonlinearly: every static term but E[phi] is bilinear, so d/dphi gives Lap eta/(4 pi G) = -Lap(dE/dmu)/(4 pi G): eta = dU_ex/drho, U_ex = -E, the frozen energy")
A, s, v = solve("W4"); s4 = [sp.simplify(q) for q in A.LUsolve(-s)]; un = -1 / (2 * k**2); Ph4 = sp.expand(sp.simplify((s4[0] - I * om * s4[1]).subs(om, 0) / un)); co4 = sp.expand(sp.simplify((s4[0] - s4[3] - I * om * s4[1]).subs(om, 0) / un)); ps4 = sp.expand(sp.simplify(-s4[2].subs(om, 0) / un))
P(f"   W4 (post hoc, DEPARTURES D3: W3 with the cold component on lapse N e^-(eta - mean)): stars and light feel {Ph4}, light's second potential {ps4}, cold feels {co4} (times Newton's 1/k^2 factor); determinant {sp.factor(A.det())}")
R1w4 = chk("R1c", sp.simplify(Ph4 - (1 + S) * r - rc_) == 0 and sp.simplify(ps4 - Ph4) == 0 and sp.simplify(co4 - r - rc_) == 0 and not A.det().has(om), "W4: the windows read ordinary matter only, no slip with cold present, cold feels Newton's pull of everything, no wave")
RES["W4"] = (sp.simplify((s4[0] - I * om * s4[1]).subs(rc_, 0) / (un * r)), A.det(), sp.simplify((s4[0] - I * om * s4[1] + s4[2]).subs(rc_, 0)), s4)
def pullB(y): return quad(lambda R: (R * R - .25) / R**5 * HB(y / R**2), .5, np.inf, limit=400, epsabs=0, epsrel=1e-10)[0]
def pullK(y, x=1., smin=0., part=False, n=500, sg=(-7., 16., 700)):    # GM = 1, a0 = 1/y; pull at x from the mass's heat windows
    ls = np.linspace(*sg) if smin == 0 else np.linspace(np.log(smin), np.log(smin) + 14, 700); st = 0.
    w = np.full(len(ls), ls[1] - ls[0]); w[[0, -1]] /= 2; t, wt = np.polynomial.legendre.leggauss(n)
    for l, dw in zip(ls, w):
        s_ = np.exp(l); rs = np.sqrt(s_); hi_ = x + 13 * rs; lo = max(0., (x / 2 - 9 * rs)); q = lo + (hi_ - lo) * (t + 1) / 2; dq = wt * (hi_ - lo) / 2
        K = (4 * np.pi * s_)**-1.5 * np.exp(-q * q / 4 / s_); u = K * np.sqrt(s_) * c0 * y; b = q * x / 2 / s_; sm = b < 1e-2; bb = np.where(sm, 1, b)
        E1, E2 = np.exp(-(q - x)**2 / 4 / s_), np.exp(-(q + x)**2 / 4 / s_); g0 = np.exp(-(q * q + x * x) / 4 / s_)
        i0 = np.where(sm, 2 * g0, (E1 - E2) / bb); i1 = np.where(sm, 2 * b / 3 * g0, (E1 + E2) / bb - (E1 - E2) / bb**2)
        f = np.where(u > 1e-290, (HK(np.maximum(u, 1e-290)) - (1 if part else 0)) * K, 0.)
        st += dw * s_ * np.sum(dq * 2 * np.pi * q * q * f * (x * i0 - q * i1)) / (2 * s_) * (4 * np.pi * s_)**-1.5
    return 8 * np.pi * st
dev = {"B": 0., "K": 0.}
for y in (1e-4, 1e-2, .3, 1., 10., 100.):
    a_, b_ = pullB(y) / nu(y) - 1, pullK(y) / nu(y) - 1; dev["B"] = max(dev["B"], abs(a_)); dev["K"] = max(dev["K"], abs(b_)); P(f"   point mass, g_N/a0 = {y:7g}: pull over the law - 1: balls {a_:+.1e}, heat {b_:+.1e}")
R1 = {q: chk("R1b_" + q, dev[q] < 1e-3, f"{'balls' if q == 'B' else 'heat windows'} give g^2/(a0+g) = g_N around a point mass, worst {dev[q]:.1e} (scale free, so both footings)") for q in "BK"}

P("\n== R2. Slip")
R2 = chk("R2", all(sp.simplify(q[2].subs(om, 0)) == 0 for q in RES.values()), "Phi = Psi for a source at rest in every action, any S: light bends as mass pulls. Rest: the windows' own stress, of order Phi/c^2 (1e-6 for a galaxy)")
P("\n== R3. Gravity waves")
P("   sigma_ab appears in none of the actions: J = D.A + A^2 - n.K - K^2/3 (NWT8 A3); eta, phi, lambda and the constraint see only traces. So kinetic : gradient of the transverse part is GR's.")
for f, a0 in FOOT.items():
    P(f"   {f}: heat flow on a rippled slice changes at second order without derivatives of the ripple (h^2 d d m), a mass-like term of order (g/(k c^2))^2: for g = a0, 1e-9 Hz: {(a0/c**2/(2*np.pi*1e-9/c))**2:.0e}, 100 Hz: {(a0/c**2/(2*np.pi*100/c))**2:.0e}")
R3 = True

P("\n== R4. Waves of the clock")
W = {}
for kind in ("W1", "W2", "W3"):
    det = sp.numer(sp.together(RES[kind][1])); ss = sp.solve(det, om**2) if det.has(om) else []; W[kind] = ss; P(f"   {kind}: determinant {RES[kind][1]};  omega^2 = {ss if ss else 'no wave: every equation is elliptic'}")
# reduced actions, by hand and checked: W1: zeta = -eta, L = 6 z'^2 - (2 k^2/S) z^2 ; W2: L = (6 + 4/lam) z'^2 - (2 k^2/S) z^2
ok = sp.simplify(W["W1"][0] - k**2 / (3 * S)) == 0 and sp.simplify(W["W2"][0] - lam * k**2 / (S * (2 + 3 * lam))) == 0 and not W["W3"]
chk("R4a", ok, "one scalar in W1 (speed^2 = 1/(3S)) and W2 (lambda/(S(2+3 lambda))), none in W3. Kinetic terms 6 and 6 + 4/lambda positive; gradient term 2k^2/S: the sign of S decides")
z1, K_, lm = sp.symbols('zd K lam', positive=True); sg_ = sp.Symbol('sigd')
P("   W1's clock: in the kinetic part K enters as -4(zeta' + eta')K - lambda K^2; around a halo -(8/3) eta_bar K^2 is added (from -n.K - K^2/3 by parts). With zeta + eta = sigma: +4 sigma'^2/(lambda + (8/3) eta_bar), eta_bar < 0")
P("   -> safe where lambda > (8/3)|eta_bar|; lambda = 0 leaves K undetermined in empty space (NWT8's worry). lambda is that price.")
def Sbar(q, win, cut=0.):    # uniform density, wavenumber k: q = (4 pi/3) G rho/(a0 k); cut = k L*
    if win == "B": x = np.geomspace(max(cut, 1e-6), max(cut, 1e-6) * 1e10 if cut > 1 else 1e5, 60000); y = 4 * spherical_jn(1, x)**2 * EB(q * x)
    else: x = np.geomspace(max(cut, 1e-6), max(12., 2 * cut), 8000); s_ = x * x / 10; y = 4 * s_ * np.exp(-2 * s_) * EK(q * x)   # 2 ds k^2 e^{-2k^2 s}, ds = 2 s dln x
    return float(trapz(y, np.log(x)))
P(f"   control (Newton, E = 1): balls {trapz(4*spherical_jn(1,np.geomspace(1e-6,1e5,60000))**2,np.log(np.geomspace(1e-6,1e5,60000))):.4f}")
qs = [1e-3, .01, .1, .3, 1., 2., 3., 5., 10., 100.]; SB, SK = [Sbar(q, "B") for q in qs], [Sbar(q, "K") for q in qs]
for q, a_, b_ in zip(qs, SB, SK): P(f"   uniform density, (4 pi/3) G rho/(k a0) = {q:6g}: S balls {a_:+.4e} | S heat {b_:+.4e}")
Iinf = quad(lambda u: u * (float(HB(np.array(u))) - 1), 0, 50)[0] + 128 / 50; P(f"   balls, dense limit: S = -(4/9) I/q^2, I = Int u(H-1)du = {Iinf:.4f}: at q = 100 {-4/9*Iinf/1e4:.3e}")
uu = np.geomspace(1e-10, 1e5, 4000); minB, minK = EB(uu).min(), EK(uu).min(); uc = float(uu[np.argmax(EB(uu) < 0)]) if minB < 0 else np.inf; tot = 1 + minB
P(f"   E(u) = d[u(H-1)]/du over u = 1e-10 to 1e5: balls {minB:+.3e} at least (negative beyond u = {uc:.2f}); 1 + E at least {tot:.3f}; heat {minK:+.3e} at least")
xs = np.geomspace(1.2, 12, 60); qc = next((q for q in xs if Sbar(q, "B") < 0), None)
P(f"   balls: S < 0 for (4 pi/3) G rho/(k a0) above {qc if qc is None else round(qc,2)}, that is, for a body whose surface gravity is a few a0 or more")
for f, a0 in FOOT.items():
    for nm, rho, R_ in (("bulge, 1e10 Msun in 1 kpc, waves of 1/k = 0.5 kpc", 1e10 * Ms / (4 * np.pi / 3 * kpc**3), .5 * kpc), ("cluster of 1e6 Msun in 3 pc (P only)", 1e6 * Ms / (4 * np.pi / 3 * (3 * pc)**3), 1.5 * pc)):
        q = 4 * np.pi / 3 * G * rho * R_ / a0; cut = 24 * pc / R_ if "bulge" in nm else 0; s_ = Sbar(q, "B", cut)
        if s_ < 0: P(f"   {f}: {nm}: q = {q:.2f}, S = {s_:+.2e}: grows e-fold in {R_/c*np.sqrt(3*abs(s_))/3.156e7:.1e} yr (W1), {R_/c*np.sqrt(abs(s_)*(2+3e-3)/1e-3)/3.156e7:.1e} yr (W2, lambda 1e-3); shorter waves faster")
        else: P(f"   {f}: {nm}: q = {q:.2f}, S = {s_:+.2e}")
R4 = {("W1", "B"): min(SB) > 0 and minB >= 0, ("W1", "K"): minK > 0 and min(SK) > 0, ("W3", "B"): tot > 0 and 1 + min(SB) > 0, ("W3", "K"): 1 + minK > 0}
R4[("W4", "B")], R4[("W4", "K")] = R4[("W3", "B")], R4[("W3", "K")]
Ecr = 48.; Hb = 3.1615e-26   # 3e20 eV; hbar c
ch = {q: G * Ecr**2 * kk**2 / c**3 for q, kk in (("P", Ecr / Hb), ("L", 1 / (24 * pc)))}; R4c = {q: Ecr / z > 1e14 for q, z in ch.items()}
P(f"   cosmic rays outrun the clock's wave where 3S > 1 and lose energy to it, about G E^2 k^2/c^3 (order of magnitude), k up to where S fades. At 3e20 eV: uncut (S grows with k) loss time {Ecr/ch['P']:.0e} s; cut at 24 pc {Ecr/ch['L']:.0e} s; needed about 1e14 s. So W1 and W2 need the cut; W3 and W4 have no wave to lose energy to.")
for f, a0 in FOOT.items():
    e_ = np.sqrt(G * 1e14 * Ms * a0) / c**2 * np.log(20); P(f"   {f}: W1's lambda: |eta| of a cluster of 1e14 Msun of ordinary matter, over a factor 20 in radius: {e_:.1e}, so lambda above {8/3*e_:.1e}; 3e-4 used")
R4[("W2", "B")] = R4[("W1", "B")]; R4[("W2", "K")] = R4[("W1", "K")]
P("   any background: S's quadratic form is the sum over windows of E(u)(delta M)^2, so E >= 0 everywhere gives S >= 0 (Lean). A cut at L* or T(D)'s switch keeps it: the switch adds a positive step to W'.")
P("   words of R4: " + ", ".join(f"{a}/{b} {'ok' if v else 'FAILS'}" for (a, b), v in sorted(R4.items())))

P("\n== R5. Energy")
P("   second variation of the static energy: -(1/2) Sum (Newton)(1 + E)(delta M)^2, the sign and size of Newton's (1 + E > 0): not a new kind of instability; pressure or random motions hold it as they hold Newton's")
fk = np.exp(lu); Fk = np.concatenate([[2 / 3 * fk[0] * g1[0]], 2 / 3 * fk[0] * g1[0] + np.cumsum(np.diff(fk) * (g1[1:] + g1[:-1]) / 2)])
def FK(u): x = np.log(np.maximum(u, 1e-300)); y = np.exp(np.interp(x, lu, np.log(np.abs(Fk)))); y = np.where(x < lu[0], abs(Fk[0]) * np.exp(1.5 * (x - lu[0])), y); return np.where(x > lu[-1], Fk[-1] + (gK(np.maximum(u, 1)) + g1[-1]) / 2 * (u - fk[-1]), y)
def Eex(y, b, smax=1e6, s0=1e-9):   # Gaussian blob of heat width b (GM = 1, a0 = 1/y at x = 1); extra energy in units G M^2; windows s0 < s < smax
    ls = np.linspace(np.log(s0), np.log(smax), 900); s_ = np.exp(ls)[:, None]; q = np.linspace(0, 12, 700)[None, :] * np.sqrt(s_ + b); m = (4 * np.pi * (s_ + b))**-1.5 * np.exp(-q * q / 4 / (s_ + b)); kap = c0 * y * np.sqrt(s_)
    w = 8 * np.pi / kap**2 * FK(kap * m); return float(trapz(s_[:, 0] * trapz(4 * np.pi * q * q * w, q, axis=1), ls))
e = [(b, Eex(1., b)) for b in (1., 1e-1, 1e-2, 1e-3, 1e-4, 0.)]; P("   squeezing a Gaussian of rms sqrt(6b) (units r_M = 1): extra energy / G M^2: " + ", ".join(f"b {b:g}: {-v:.4f}" for b, v in e) + "; Newton's " + ", ".join(f"{-1/np.sqrt(8*np.pi*b):.3g}" for b, _ in e[:-1]))
R5a = abs(e[-1][1] - e[-2][1]) < .05 * abs(e[-1][1]) and np.isfinite(e[-1][1]); chk("R5a", R5a, "extra energy stays finite when matter is squeezed to a point: no runaway from small windows; only Newton's own term grows")
bs = np.geomspace(1e-4, 1e4, 33); worst = 9e9
Ut = np.array([-1 / np.sqrt(8 * np.pi * b) - Eex(1., b, 1e9) for b in bs]); lb = np.log(bs); d1 = np.gradient(Ut, lb); d2 = np.gradient(d1, lb); stab = d2 + d1    # gas 5/3: T ~ 1/b
worst = float((stab[2:-2] / d1[2:-2]).min()); R5b = chk("R5b", worst > 0, f"still round gas ball (5/3) held by the law: breathing second variation positive at every size, smallest {worst:.2f} of the binding slope (Newton alone 0.5)")
KS = .5 * float(HK(1e-10) * 1e-5)
def selfB(m, a0, rmin, rmax):  # (4 pi/3) R^3 (a0^2/(pi G R)) F(u), F = Int u(H-1)
    R = np.geomspace(rmin, rmax, 4000); u = G * m / a0 / R**2; gu = np.geomspace(1e-60, 1e30, 40000); F = np.cumsum(np.concatenate([[0], np.diff(gu) * .5 * ((gu * (HB(gu) - 1))[1:] + (gu * (HB(gu) - 1))[:-1])])); return trapz(R * 4 / 3 * R**2 * a0**2 / G * np.interp(np.log(u), np.log(gu), F), np.log(R))
bodies = (("proton", 1.67e-27), ("1 kg", 1.), ("Moon", 7.35e22), ("Earth", 5.97e24), ("Sun", Ms)); R5c = True
for f, a0 in FOOT.items():
    row = []
    for nm, m in bodies:
        rM = np.sqrt(G * m / a0); x = [selfB(m, a0, lo, 4e3 * 1e3 * kpc) / (m * c * c) for lo in (rM * 1e-3, 24 * pc)]; row.append(f"{nm} {x[0]:.1e} / {x[1]:.1e}"); R5c &= x[0] < 1e-13 or nm == "Sun"
    P(f"   {f}: extra energy of a body's own windows over m c^2, all windows / only beyond 24 pc: " + ", ".join(row))
chk("R5c", R5c, "that is also the size of any change of a body's inertia (order one times it): under 1e-13 for atoms, laboratory bodies, Earth and Moon. It grows as m^(3/2), so it is not strictly universal")
for f, a0 in FOOT.items():
    rho = 1e-21; P(f"   {f}: cold gas at {rho:g} kg/m^3 without the cut: S at 1/k = 100, 1, 0.01 pc: " + ", ".join(f"{Sbar(4*np.pi/3*G*rho*l*pc/a0,'B'):.3g}" for l in (100, 1, .01)) + "; with the cut at 24 pc: " + ", ".join(f"{Sbar(4*np.pi/3*G*rho*l*pc/a0,'B',24/l):.2g}" for l in (100, 1, .01)))
P("   Without the cut S grows as k^(1/2): clumping of pressureless matter has no fastest rate (every bare galaxy law shares this). Any pressure wins, k^2 against k^(1/2). With the cut the rate is bounded.")

P("\n== R6. Moving galaxy, 600 km/s")
x2 = sp.Symbol('v2')
for q in ("W1", "W2", "W3", "W4"): W[q + "s"] = sp.lambdify((S, lam, x2), sp.simplify(((RES[q][0].subs(om, sp.sqrt(x2) * k) - 1) / S)), 'numpy')
v2 = (6e5 / c)**2; LAM = {"W1": 3e-4, "W2": 9.2e-4, "W3": 0., "W4": 0.}; R6 = {}
for f, a0 in FOOT.items():
    for win, E in (("B", EB), ("K", EK)):
        for q in ("W1", "W2", "W3", "W4"):
            row = [[abs(float(W[q + "s"](abs(float(E(G * m * Ms / a0 / (r_ * kpc)**2))), max(LAM[q], 1e-9), v2)) - 1) for r_ in (30, 100, 300)] for m in (1e9, 1e10, 1e11)]; mx = max(max(z) for z in row); R6[(q, win, f)] = mx < .10
            P(f"   {f} {q}/{win}: change of the law's extra pull, 1e9 | 1e10 | 1e11 Msun at 30, 100, 300 kpc: " + " | ".join(", ".join(f"{z:.1e}" for z in t) for t in row) + f"  -> {'kept' if mx < .1 else 'NOT kept'}")
P("   W1, W3, W4: matter alone fixes phi at each moment, nothing is left behind and no charge is needed. W2: the clock's wave is slow, so light galaxies outrun it far out.")

P("\n== R7. Sun: frame numbers, pull and tide at Saturn, extra part only beyond 24 pc")
dS = 9.54 * AU; Ls = 24 * pc; R7 = {}
for f, a0 in FOOT.items():
    gN = G * Ms / dS**2; aB = quad(lambda R: G * Ms * (R * R - dS * dS / 4) / R**5 * (float(HB(np.array(G * Ms / a0 / R**2))) - 1), Ls, 100 * Ls)[0]
    rn = .1 * Ms / pc**3; aN = quad(lambda R: G * Ms * R**-3 * float(EBf(4 * np.pi / 3 * G * rn * R / a0) - 1), Ls, 100 * Ls)[0]
    y = gN / a0; d_ = 1e-3 * Ls; aK = pullK(G * Ms / d_**2 / a0, 1., (Ls / d_)**2 / 10, True) * G * Ms / d_**2 * dS / d_
    for nm, a_, tide in (("balls, Sun alone", aB, None), ("balls, stars of 0.1 Msun/pc^3 in them", aN, None), ("heat, Sun alone", aK, aK / dS)):
        w_ = a_ / gN; a1, a2 = -8 * w_ / (1 + w_), -w_ / (1 + w_); R7[(nm[0].upper() if nm[0] == "b" else "K", f)] = R7.get((nm[0].upper() if nm[0] == "b" else "K", f), True) and abs(a1) < 1e-4 and abs(a2) < 4e-7
        P(f"   {f} {nm}: extra pull at Saturn {a_:.1e} m/s^2 ({'OVER' if a_ > 6.9e-15 else 'under'} 6.9e-15)" + (f", tide {tide:.0e} s^-2 (line 5.2e-27)" if tide else " (constant in size, points at the Sun)") + f"; alpha1 {a1:.0e}, alpha2 {a2:.0e}; W2 adds {2*w_*w_/9.2e-4:.0e} to alpha2")
for f, a0 in FOOT.items():
    gN = G * Ms / dS**2; w_ = float(nu(gN / a0)) - 1; R7[("P", f)] = abs(8 * w_) < 1e-4 and abs(w_) < 4e-7
    P(f"   {f} WITHOUT the cut (P): extra pull {w_*gN:.1e} m/s^2, alpha1 {-8*w_:.0e}, alpha2 {-w_:.0e} (line 4e-7): {'ok' if R7[('P', f)] else 'FAILS'}")
R7P = {f: R7.pop(("P", f)) for f in FOOT}
R7 = {("B" if a == "B" else "K", f): v for (a, f), v in R7.items()}

P("\n== R8. The even universe")
N_, a__, ad, et_ = sp.symbols('N a adot eta'); Kb = 3 * ad / a__ / N_; L0 = N_ * a__**3 * (-6 * (ad / a__ / N_)**2 - lam * Kb**2); fr = sp.simplify(sp.diff(L0, N_) / a__**3)
P(f"   lapse equation: {sp.factor(fr.subs(N_,1))} = 16 pi G rho: H^2 (1 + 3 lambda/2) = 8 pi G rho/3. A uniform world has phi = 0 (it is sourced by the contrast, the mean being balanced by H^2), so every window is empty: E = 0.")
P("   Added to the expansion law: only 3 lambda/2, a rescaling of G: zero in W3; 0.05 per cent in W1 (lambda 3e-4), 0.14 in W2 (9.2e-4). Condition: eta must have no uniform part (J's mean would force a'' = 0: NWT9's H7); W2 needs xi for it.")
for f, a0 in FOOT.items():
    H0 = 67.4e3 / 3.0857e22; rc = 3 * H0**2 / 8 / np.pi / G; Rh = c / H0; o = []
    for nm, om_ in (("ordinary matter", .0493), ("all matter", .315)):
        R = np.geomspace(1e-4 * Rh, Rh, 3000); u = 4 * np.pi / 3 * G * om_ * rc * R / a0; gu = np.geomspace(1e-14, 1e4, 20000); hh = gu * (HB(gu) - 1); F = np.concatenate([[0], np.cumsum(np.diff(gu) * (hh[1:] + hh[:-1]) / 2)]); o.append(f"{nm} {trapz(a0**2/np.pi/G*np.interp(u,gu,F),np.log(R))/(rc*c*c):.1e}")
    P(f"   {f}: had the windows read the mean density itself, balls up to c/H0 would hold extra energy of (share of the critical density) " + ", ".join(o) + ", growing with the largest ball. Reading Lap phi avoids it.")
R8 = True
P("\n== R9. Cause")
P("   eta and phi adjust at once across a slice (elliptic; -Lap^-1 and e^(s Lap), falling off far away or mean removed). Signals can outrun light but always run forward in the one time: criterion B met, criterion A not, as NWT3's constructions and form B.")

P("\n== Words")
name = {"R1": "R1 (static law)", "R4": "R4 (waves of the clock)", "R6": "R6 (moving galaxy)", "R7": "R7 (frame numbers)", "R5": "R5 (energy)"}; WORD = {}
for f in FOOT:
    for q in ("W1", "W2", "W3", "W4"):
        for w_ in "BK":
            for cu in "PL":
                miss = [n for n, ok in (("R1", R1[w_] and R1x and (q != "W4" or R1w4)), ("R4", R4[(q, w_)] and (q in ("W3", "W4") or R4c[cu])), ("R5", R5a and R5b and R5c), ("R6", R6[(q, w_, f)]), ("R7", R7[(w_, f)] if cu == "L" else R7P[f])) if not ok]
                WORD[(f, q, w_, cu)] = "HEALTHY AT A PRICE" if not miss else "FAILS AT " + ", ".join(name[m] for m in miss)
                P(f"   {f:9s} {q} {'balls' if w_ == 'B' else 'heat '} {'uncut (P)' if cu == 'P' else 'cut (L)  '}: {WORD[(f, q, w_, cu)]}")
    best = [k_ for k_, v_ in WORD.items() if k_[0] == f and v_.startswith("HEALTHY")]; frozen = [k_ for k_ in best if k_[1] != "W4"]
    P(f"   LANE WORD {f}: {'HEALTHY AT A PRICE: ' + ', '.join('/'.join(z[1:]) for z in best) if frozen else WORD[(f, 'W3', 'B', 'L')]}")
good = all(any(v.startswith("HEALTHY") for (g, *_), v in WORD.items() if g == f) for f in FOOT)
P(f"\n{len(BAD)} FAIL {BAD}"); open(os.path.join(HERE, f"blw5{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if good and not BAD else 1)
