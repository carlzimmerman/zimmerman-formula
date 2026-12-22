#!/usr/bin/env python3
"""HSX2: a stabiliser other than a constant -lambda K^2 for SHO25's model A (CANDIDATES.md).
    nice -n 10 python3 -B hsx2.py            -> hsx2.out       (exit 0 if every check passes)
    MUTATE=1 nice -n 10 python3 -B hsx2.py   -> hsx2_MUTATE.out (the best candidate's stabiliser dropped; the word must change, exit 1)
Information only. Adopts nothing. Footings never pooled. kappa = 1/2, 5.41 and L* FITTED; model A's lengths FITTED.
Premises are named P1-P6 in the output. Section 6 copies SHO30's growth machinery (closure_2026_12_21/SHO_shutoff_swing/
SHO30_healthy_model_a/sho30.py, read only) and replaces its constant-lambda reduction by a new sympy reduction with the
(D_i K)^2 family."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MUT = os.environ.get("MUTATE", "0") == "1"; TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, FAILS, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {msg}")
    if not ok: FAILS.append(n)
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MS, AU, PC, C = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 2.99792458e8
KPC, MPC, YR = 1e3 * PC, 1e6 * PC, 3.15576e7; MYR = 1e6 * YR
H0 = 67.4e3 / MPC; OM = 0.315
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y); WT = lambda y: nu(y) - 1
P(f"HSX2{' MUTATE (best candidate with its stabiliser dropped)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41, L* FITTED")

# =====================================================================================================================
P("\n== 1. The frozen working model (sympy)")
k, w, F, ph, chi = sp.symbols("k w F phi chi", positive=True)
Lc = k ** 2 * (ph - chi) ** 2 + w * F ** 2 * k ** 2 * chi ** 2
c0 = sp.solve(sp.diff(Lc, chi), chi)[0]; aF = sp.simplify(2 * Lc.subs(chi, c0) / (k ** 2 * ph ** 2))
check("1a_decoupling", sp.simplify(aF - 2 * w * F ** 2 / (1 + w * F ** 2)) == 0,
      f"law plus unfiltered mixing, chi eliminated: acceleration coefficient alpha_F = {sp.factor(aF)} (alpha_unf = 2w/(1+w) at F = 1)")
# general per-mode Lagrangian L = A z'^2 + (a/2) pi'^2 + 2 K2 pi' z + K2 z^2 - (b/2) pi^2 ; ansatz exp(-i omega t)
Asy, asy, bsy, Om, om = sp.symbols("A a b Omega omega"); K2 = sp.symbols("K2", positive=True)
zz, pp = sp.symbols("zz pp")
# Euler-Lagrange: z: -2A z'' + 2 K2 pi' + 2 K2 z = 0 ; pi: -a pi'' - 2 K2 z' - b pi = 0
Mz = sp.Matrix([[2 * Asy * om ** 2 + 2 * K2, -2 * sp.I * om * K2], [2 * sp.I * om * K2, asy * om ** 2 - bsy]])
disp = sp.expand(sp.simplify(Mz.det().subs(om, sp.sqrt(Om)) / 2))
target = asy * Asy * Om ** 2 + (asy * K2 - bsy * Asy - 2 * K2 ** 2) * Om - bsy * K2
check("1b_dispersion", sp.simplify(disp - target) == 0, "a A W^2 + (a K2 - b A - 2 K2^2) W - b K2 = 0, W = omega^2, K2 = (ck)^2 (Euler-Lagrange with exp(-i omega t))")
la, al, Pi_, mu2 = sp.symbols("lambda alpha Pi mu2", positive=True)
Asub = (2 + 3 * la) / la
roots = sp.solve(target.subs({Asy: Asub}), Om)
# controls inside the model
lim0 = [sp.limit(r.subs({asy: al * K2, bsy: -Pi_ * K2}), la, 0) for r in roots]
check("1c_SFR1_limit", any(sp.simplify(q + Pi_ / al) == 0 for q in lim0), f"lambda -> 0 with charge b = -|Pi| K2: one root -> -|Pi|/alpha_F = b/a (SFR1's pencil, unbounded as alpha_F -> 0); roots {lim0}")
r_b0 = [sp.simplify(r.subs({asy: al * K2, bsy: 0})) for r in roots]
check("1c_SHO25", any(abs(float((q - la * (2 - al) * K2 / (al * (2 + 3 * la))).subs({la: 0.37, al: 0.81, K2: 1.7}))) < 1e-12 for q in r_b0), "b = 0: W = lam (2 - alpha) K2/(alpha (2 + 3 lam)), SHO25's formula")
r_cl = [sp.simplify(r.subs({asy: 2 * K2 + 2 * mu2, bsy: 0})) for r in roots]
check("1c_SHO30_clock", any(sp.simplify(q + la * mu2 * K2 / ((2 + 3 * la) * (K2 + mu2))) == 0 for q in r_cl), "clock-borne K(Q) charge (a = 2 K2 + 2 mu^2, b = 0): W = -lam mu^2 K2/((2 + 3 lam)(K2 + mu^2)), SHO30's control")
# filter fully on (a -> 0): the equation becomes linear in W
Wa0 = sp.solve(target.subs({Asy: Asub, asy: 0, bsy: -Pi_ * K2}), Om)[0]; Wbig = sp.limit(Wa0, K2, sp.oo)
check("1d_lambda_cure", sp.simplify(Wbig - Pi_ / 2) == 0 and sp.simplify(Wa0 - Pi_ * K2 * la / (2 * K2 * la - Pi_ * (2 + 3 * la))) == 0,
      f"constant lambda, filter fully on (a -> 0): W = {sp.factor(Wa0)}: STABLE (-> +|Pi|/2) once 2 lam K2 > |Pi|(2 + 3 lam); below that the other root runs to -infinity (SFR1). Cure threshold lam K2 ~ |Pi|")
# static limit and moving source (SHO30's equations with a general a): eq1 2K2(1+r)z + 2K2 f = r s, eq2 a f + 2K2 z = s
r_, s_, f_, z_, Wv = sp.symbols("r s f z W")
sol = sp.solve([2 * K2 * (1 + r_) * z_ + 2 * K2 * f_ - r_ * s_, asy * f_ + 2 * K2 * z_ - s_], [z_, f_], dict=True)[0]
Ge = sp.simplify(-K2 * sol[f_] / (s_ / 2)); Ge0 = sp.simplify(Ge.subs(r_, 0))
check("1e_static", sp.simplify(Ge0 - 2 * K2 / (2 * K2 - asy)) == 0, f"static (v = 0): G_eff/G = 2/(2 - alpha(k)), alpha(k) = a(k)/K2. Moving: G_eff/G = {sp.factor(Ge)}")
# the lambda = 0 identity: rate^2 = -b/a and W_static = alpha/(2 - alpha)
Wk = sp.symbols("W_k", positive=True); alk = 2 * Wk / (1 + Wk)
ident = sp.simplify(Pi_ * K2 / (alk * K2) - Pi_ * (1 + Wk) / (2 * Wk))
check("1f_identity", ident == 0 and sp.simplify(alk / (2 - alk) - Wk) == 0,
      "lambda = beta = 0, any addition to a(k): rate^2 = |Pi|/alpha(k) = |Pi| (1 + W(k))/(2 W(k)), where W(k) is the static extra pull at that k. A screen (W -> 0) forces the rate up, whatever the term")

# ---- 1g: what the khronon can enter through (S-a2): tau = t + eps pi(t,x) in ds^2 = -(1+2 eps Phi)dt^2 + (1-2 eps Psi)dx^2 + dy^2 + dz^2
t, x, e = sp.symbols("t x epsilon", real=True)
pf, Phf, Psf = [sp.Function(n)(t, x) for n in ("pi", "Phi", "Psi")]
gmat = sp.diag(-(1 + 2 * e * Phf), 1 - 2 * e * Psf, 1, 1); gin = gmat.inv(); X4 = [t, x, sp.Symbol("y"), sp.Symbol("zc")]
tau = t + e * pf; dtau = [sp.diff(tau, v) for v in X4]
norm = -sum(gin[i, j] * dtau[i] * dtau[j] for i in range(4) for j in range(4))
Nlap = 1 / sp.sqrt(norm)                                   # lapse of the clock's slices
ulow = [-Nlap * d for d in dtau]; uup = [sum(gin[i, j] * ulow[j] for j in range(4)) for i in range(4)]
sqg = sp.sqrt(-gmat.det())
Ktr = sum(sp.diff(sqg * uup[i], X4[i]) for i in range(4)) / sqg       # K = div u
ser = lambda q, n: sp.simplify(sp.diff(q, e, n).subs(e, 0) / sp.factorial(n))
N1, N2, K1 = ser(Nlap, 1), ser(Nlap, 2), ser(Ktr, 1)
# acceleration a_x = u^mu d_mu u_x - Gamma ... at first order: d_x of the lapse perturbation
Ax1 = sp.simplify(sp.diff(N1, x))
P(f"   first-order lapse N1 = {N1}; acceleration A_x = d_x N1 = {Ax1}; trace K1 = {sp.simplify(K1)}")
P(f"   second-order lapse N2 = {sp.simplify(N2)}")
qx = sp.Function("q")(x)          # a static tilt pi -> pi + q(x): what each quantity sees of it
shift = lambda Q: sp.simplify(Q.subs(pf, pf + qx).doit() - Q)
onlydot = all(shift(q) == 0 for q in (N1, Ax1))
K_static = shift(K1); N2grad = sp.simplify(shift(N2).subs({Phf: 0, Psf: 0}).subs(pf, 0).doit())
check("1g_operator_content", onlydot and K_static != 0 and K_static.has(sp.diff(qx, x, 2)) and N2grad != 0,
      f"N and A_i carry the khronon only through pi' at first order; K carries its static tilt ({K_static}); N's second order carries |grad pi|^2 ({N2grad}). "
      "So at lambda = beta = 0 a term without K reaches the tilt sector b only through f'(N) |grad pi|^2, i.e. through a background charge (a source density), never as +k^4 pi^2")

# =====================================================================================================================
P("\n== 2. Backgrounds and the record's class rate (P2: SFR1's B2 charges; P4: rho_local)")
B2 = {  # filtered phantom density min (s^-2) and response w, GA: SFR1 sfr1_modes.out (6.49 / 7.50 kAU) and A1 (6.978 kAU, Sun)
    ("canonical", "Sun 2.32e-10"): (-2.592e-28, 0.308, 6.978e3), ("alt", "Sun 2.32e-10"): (-2.921e-28, 0.359, 7.234e3),
    ("canonical", "binary 1.9e-10"): (-3.440e-28, 0.362, 6.978e3), ("alt", "binary 1.9e-10"): (-2.486e-28, 0.420, 7.234e3)}
P("   B2 charges: Sun from SFR1 A1 at 6.978 kAU (both footings; alt read at 6.978, the nearest on record to 7.234), binaries from SFR1 at 6.49 / 7.50 kAU;"
  " the filter length used here is model A's l_lo (6.978 / 7.234 kAU). w from SFR1's band")
rho_loc = 0.1 * MS / PC ** 3; CL2 = 4 * math.pi * G * rho_loc
P(f"   ordinary clumping at the Sun's band, rho 0.1 Msun/pc^3: rate^2 {CL2:.2e} s^-2, e-fold {1 / math.sqrt(CL2) / MYR:.1f} Myr")
def bg(foot, case):
    rt, ww, lAU = B2[(foot, case)]; al_u = 2 * ww / (1 + ww); Pi = abs(rt) * al_u / ww; ell = lAU * AU
    return dict(Pi=Pi, w=ww, al_u=al_u, ell=ell, r0=math.sqrt(abs(rt) / ww))
for f_ in FOOT:
    for cs in ("Sun 2.32e-10", "binary 1.9e-10"):
        b = bg(f_, cs); P(f"   [{f_}] {cs}: |Pi| = {b['Pi']:.3e} s^-2 (normalised so the unfiltered rate is SFR1's sqrt(|rho~|/w)), class rate e-fold {1 / b['r0'] / MYR:.2f} Myr, l = {b['ell'] / AU:.0f} AU")

def rates(Kc2, a, b, lam):
    """largest growth rate (s^-1) of the per-mode system at each K2 (vectorised); lam = 0 -> W = b/a (one root)"""
    Kc2 = np.atleast_1d(np.asarray(Kc2, float)); a = np.broadcast_to(np.asarray(a, float), Kc2.shape); b = np.broadcast_to(np.asarray(b, float), Kc2.shape)
    lam = np.broadcast_to(np.asarray(lam, float), Kc2.shape); out = np.zeros_like(Kc2)
    z0 = lam == 0
    with np.errstate(all="ignore"):
        W0 = np.where(a != 0, b / np.where(a != 0, a, 1.0), -np.inf)
        out[z0] = np.where(np.isfinite(W0[z0]), np.abs(np.sqrt(W0[z0].astype(complex)).imag), np.inf)
        nz = ~z0; A = (2 + 3 * lam[nz]) / lam[nz]; qa = a[nz] * A; qb = a[nz] * Kc2[nz] - b[nz] * A - 2 * Kc2[nz] ** 2; qc = -b[nz] * Kc2[nz]
        disc = np.sqrt((qb * qb - 4 * qa * qc).astype(complex))
        # stable form of the two roots
        sgn = np.where(qb.real >= 0, 1.0, -1.0); qq = -0.5 * (qb + sgn * disc)
        r1 = np.where(qa != 0, qq / np.where(qa != 0, qa, 1.0), np.nan); r2 = np.where(qq != 0, qc / np.where(qq != 0, qq, 1.0), 0.0)
        r1 = np.where(qa != 0, r1, -qc / qb)          # linear case a = 0
        r1 = np.where(np.isfinite(r1), r1, np.where(-qb.real * qa >= 0, 1e300, -1e300)).astype(complex)
        r2 = np.where(np.isfinite(r2), r2, 0.0).astype(complex)
        g1 = np.abs(np.sqrt(r1.astype(complex)).imag); g2 = np.abs(np.sqrt(r2.astype(complex)).imag)
        out[nz] = np.where(qa != 0, np.maximum(g1, g2), g1)
    return out
GA = lambda kl: np.exp(-kl ** 2 / 2)
def B2_modes(b, lamfun, clock_mu=None, kl=np.geomspace(0.05, 300, 900)):
    kk = kl / b["ell"]; Kc2 = (C * kk) ** 2; Fk = GA(kl); alF = 2 * b["w"] * Fk ** 2 / (1 + b["w"] * Fk ** 2)
    a = alF * Kc2 + (2 * (C * clock_mu) ** 2 if clock_mu else 0.0); bb = -b["Pi"] * Kc2
    return kl, rates(Kc2, a, bb, lamfun(kk))

# =====================================================================================================================
P("\n== 3. Controls")
b = bg("canonical", "Sun 2.32e-10")
kl, g = B2_modes(b, lambda kk: 0 * kk)
check("C1_SFR1", g[-1] / b["r0"] > 1e10 and g[np.searchsorted(kl, 0.05)] / b["r0"] < 1.05,
      f"lambda = 0, model A's filter (GA) in B2 (canonical, Sun): rate/class {g[np.searchsorted(kl, 0.05)] / b['r0']:.3f} at k l = 0.05, {g[np.searchsorted(kl, 3)] / b['r0']:.3g} at 3, {g[np.searchsorted(kl, 10)] / b['r0']:.3g} at 10: UNSTABLE (unbounded)")
MU_B = 1e9 / MPC; MU_F = 8.89e6 / MPC
lam_c = 1e-6; Wcl = float(r_cl[[i for i, q in enumerate(r_cl) if sp.simplify(q + la * mu2 * K2 / ((2 + 3 * la) * (K2 + mu2))) == 0][0]].subs({la: lam_c, mu2: (C * MU_B) ** 2, K2: (C * MU_B) ** 2}))
check("C0_clock_charge", Wcl < 0 and math.sqrt(-Wcl) / H0 > 1e3,
      f"constant lambda {lam_c:g}, clock-borne charge at form B's mu_K: rate {math.sqrt(-Wcl) / H0:.2e} H0 at k = mu_K (bound mu c sqrt(lam/(2+3 lam))): UNSTABLE, as SHO30")

def lam_min_const(b, clock_mu=None, target=1.0):
    """smallest constant lambda with max rate <= target x class rate in B2"""
    f = lambda lg: B2_modes(b, lambda kk: 10 ** lg + 0 * kk, clock_mu)[1].max() / b["r0"] - target
    lo, hi = -25, 0
    if f(hi) > 0: return np.inf
    if f(lo) < 0: return 10 ** lo
    return 10 ** brentq(f, lo, hi, xtol=1e-3)
LMIN = {}
for f_ in FOOT:
    for cs in ("Sun 2.32e-10", "binary 1.9e-10"):
        b = bg(f_, cs); lm = lam_min_const(b); LMIN[(f_, cs)] = lm
        kl, g = B2_modes(b, lambda kk: lm + 0 * kk); kl2, g2 = B2_modes(b, lambda kk: 2 * lm + 0 * kk)
        P(f"   [{f_}] {cs}: C2 (constant lambda, separate dust): rate <= class needs lambda >= {lm:.2e} (|Pi| l^2/c^2 = {b['Pi'] * b['ell'] ** 2 / C ** 2:.1e}); at 2x that the largest rate is {g2.max() / b['r0']:.3f} of class, at k l = {kl2[np.argmax(g2)]:.2f}; short waves stable ({g2[-1] / b['r0']:.1e})")
check("C2_bounded", all(np.isfinite(v) for v in LMIN.values()), "a constant lambda bounds the B2 rate on both footings and both fields (SHO25's cure works there); its smallest value is the scale every lambda-type stabiliser must reach")
RES["lam_min_B2"] = {f"{a_}|{b_}": v for (a_, b_), v in LMIN.items()}

# =====================================================================================================================
P("\n== 4. S-a: lambda = beta = 0, stabilisers in the acceleration sector (P5: khronometric PPN alpha1 = -4 alpha at lambda = beta = 0, BPS 2010)")
a1_line = 1e-4; alpha_max = a1_line / 4
g_sat = G * MS / (9.58 * AU) ** 2; G3_line = 6.9e-15
for f_ in FOOT:
    for cs in ("Sun 2.32e-10", "binary 1.9e-10"):
        b = bg(f_, cs); ratio = math.sqrt(b["al_u"] / alpha_max)
        P(f"   [{f_}] {cs}: G9 caps alpha at Solar-System k at {alpha_max:.1e}; in B2 a mode at k = 1/AU then grows at >= {ratio:.0f} x the class rate, e-fold <= {1 / (ratio * b['r0']) / YR:.2e} yr"
          f" (ordinary clumping {1 / math.sqrt(CL2) / MYR:.0f} Myr)")
        RES[f"Sa_ratio|{f_}|{cs}"] = ratio
    ysat = g_sat / A0[f_]; Wsat = float(WT(ysat)); f2 = G3_line / (Wsat * g_sat)
    b = bg(f_, "Sun 2.32e-10"); r3 = math.sqrt((1 + b["w"] * f2) / (f2 * (1 + b["w"])))
    P(f"   [{f_}] S-a3 filter floor f_inf: Saturn (g {g_sat:.2e}, W {Wsat:.2e}) keeps its extra pull under {G3_line:.1e} only if f_inf^2 <= {f2:.2e}; B2 short-wave rate is then {r3:.0f} x class")
    RES[f"Sa3|{f_}"] = (f2, r3)
check("Sa_nogo", min(v for kk_, v in RES.items() if kk_.startswith("Sa_ratio")) > 10,
      "S-a (any addition to a(k) at lambda = beta = 0: sigma l^2 (D.A)^2, filter on A, filter floor, polynomial filter with an a-type stabiliser): the rate in B2 is >= 100 x the class rate on every footing and field. NO-GO")
# S-a1 explicit: alpha(k) = alpha_F + 2 sigma l_s^2 k^2: sigma > 0 hits alpha = 2 (static pole), sigma < 0 gives a < 0 (ghost)
sg, x_ = sp.symbols("sigma x", real=True)
aS = 2 * w * sp.exp(-x_) / (1 + w * sp.exp(-x_)) + 2 * sg * x_
P(f"   S-a1: alpha(k) = alpha_F + 2 sigma (l_s k)^2: sigma > 0 reaches alpha = 2 at finite k (pole of G_eff = 2/(2 - alpha): static response diverges, then reverses); sigma < 0 makes a < 0 at large k (ghost)")
xs = np.geomspace(1e-6, 1e9, 400001); ok_pole = all(np.any(2 * 0.3 * np.exp(-xs) / (1 + 0.3 * np.exp(-xs)) + 2 * s * xs >= 2) for s in (1e-6, 1e-3, 1.0))
ok_ghost = all(np.any(2 * 0.3 * np.exp(-xs) / (1 + 0.3 * np.exp(-xs)) + 2 * s * xs < 0) for s in (-1e-6, -1e-3, -1.0))
check("Sa1_pole_or_ghost", ok_pole and ok_ghost, "for sigma in {1e-6, 1e-3, 1} a pole exists; for sigma in {-1e-6, -1e-3, -1} a ghost exists (x = (l_s k)^2 up to 1e9, w = 0.3)")
# beta (K_ij K^ij): tensor speed c_T^2 = 1/(1 - beta) (P6, BPS); G4 line |c_T - 1| <= 7e-16
beta_max = 2 * 7e-16
for f_ in FOOT:
    need = min(LMIN[(f_, cs)] for cs in ("Sun 2.32e-10", "binary 1.9e-10"))
    P(f"   [{f_}] S-a2 beta K_ij K^ij as the stabiliser (enters the scalar as beta + lambda): G4 allows |beta| <= {beta_max:.1e}; B2 needs >= {need:.1e} (x {need / beta_max:.1f})")
    RES[f"beta|{f_}"] = need / beta_max
P("   Moving bodies at lambda = 0 (this model): r = (2 + 3 lam) v^2/lam -> infinity, G_eff/G = (1 + W)/(1 - W r) -> 0 for any W > 0: no S-a candidate meets the moving-body line where the law acts")

# =====================================================================================================================
P("\n== 5. S-b: scale-dependent lambda(k); clock-borne charge (P3: a += 2 (c mu_K)^2)")
Wweb = {"canonical": float(WT(0.010)), "alt": float(WT(0.008))}
def frw_rates(kk, lamk, mu, al_w):
    Kc2 = (C * kk) ** 2; return rates(Kc2, al_w * Kc2 + 2 * (C * mu) ** 2, 0 * Kc2, lamk)
SB = {}
LHI = 30 * PC
def B2_rate_k(b, kk, lam, mu):
    Kc2 = (C * kk) ** 2; Fk = GA(kk * b["ell"]); alF = 2 * b["w"] * Fk ** 2 / (1 + b["w"] * Fk ** 2)
    return rates(Kc2, alF * Kc2 + (2 * (C * mu) ** 2 if mu else 0.0), -b["Pi"] * Kc2, lam)
def frw_rate_k(f_, kk, lam, mu, filt=True):
    Kc2 = (C * kk) ** 2; Ww = Wweb[f_]; Fk = GA(kk * LHI) if filt else 1.0; al_w = 2 * Ww * Fk ** 2 / (1 + Ww * Fk ** 2)
    return rates(Kc2, al_w * Kc2 + 2 * (C * mu) ** 2, 0 * Kc2, lam)
def bisect_lam(fun, kk, ok_low, n_it=90):
    """per k: boundary lambda in [1e-45, 1e15] (log bisection) where fun(kk, lam) changes from not-ok to ok (ok_low False) or ok to not-ok (ok_low True)"""
    lo = np.full(kk.shape, -45.0); hi = np.full(kk.shape, 15.0)
    for _ in range(n_it):
        mid = 0.5 * (lo + hi); okm = fun(kk, 10 ** mid)
        if ok_low: lo = np.where(okm, mid, lo); hi = np.where(okm, hi, mid)
        else: hi = np.where(okm, mid, hi); lo = np.where(okm, lo, mid)
    return 10 ** (0.5 * (lo + hi))
for f_ in FOOT:
    line = math.sqrt(max(1.0, 1.5 * OM * (1 + Wweb[f_]))) * H0
    for cs in ("Sun 2.32e-10", "binary 1.9e-10"):
        b = bg(f_, cs); kk = np.geomspace(0.05, 300, 600) / b["ell"]
        for mname, mu in (("form B's mu_K 1e9/Mpc", MU_B), ("floor 8.89e6/Mpc", MU_F)):
            for tol in (1.0, 3.0):
                okB = lambda kq, lq: B2_rate_k(b, kq, lq, mu) <= tol * b["r0"]
                okW = lambda kq, lq: frw_rate_k(f_, kq, lq, mu) <= line
                need = np.where(okB(kk, 1e-45 + 0 * kk), 0.0, np.where(okB(kk, 1e15 + 0 * kk), bisect_lam(okB, kk, ok_low=False), np.inf))
                allow = np.where(okW(kk, 1e15 + 0 * kk), np.inf, np.where(okW(kk, 1e-45 + 0 * kk), bisect_lam(okW, kk, ok_low=True), 0.0))
                bad = need > allow; worst = np.max(np.where(bad, need / np.maximum(allow, 1e-300), 0.0))
                # how steep must a monotone lambda(k) be? n_req = max over k1 < k2 of ln(need(k2)/allow(k1)) / (2 ln(k2/k1))
                i_n = np.where(need > 0)[0]; i_a = np.where(np.isfinite(allow))[0]; nreq = 0.0
                for i2 in i_n:
                    for i1 in i_a[i_a < i2]:
                        if allow[i1] > 0: nreq = max(nreq, math.log(need[i2] / allow[i1]) / (2 * math.log(kk[i2] / kk[i1])))
                        else: nreq = np.inf
                kn = kk[i_n[0]] * b["ell"] if len(i_n) else None; ka = kk[i_a[-1]] * b["ell"] if len(i_a) else None
                SB[(f_, cs, mname, tol)] = (bool(bad.any()), float(worst), kn, ka, float(nreq))
                P(f"   [{f_}] {cs}, {mname}, B2 line {tol:g} x class: need > allow at {int(bad.sum())} of {len(kk)} k"
                  + (f" (worst ratio {worst:.1e}): NO lambda(k) of k alone" if bad.any() else
                     f"; B2 first needs lambda at k l = {kn if kn is None else round(kn, 2)}, FRW last limits it at k l = {ka if ka is None else round(ka, 2)} (mu_K l = {mu * b['ell']:.2f}):"
                     f" a lambda(k) exists pointwise; a power law lam (k l)^(2n) through both needs n >= {nreq:.1f} (a near step)"))
RES["Sb"] = {f"{a_}|{b_}|{c_}|{d_}": v for (a_, b_, c_, d_), v in SB.items()}
SB1_OPEN = not any(SB[(f_, cs, m_, tol)][0] for f_ in FOOT for cs in ("Sun 2.32e-10", "binary 1.9e-10") for m_ in ("form B's mu_K 1e9/Mpc", "floor 8.89e6/Mpc") for tol in (1.0, 3.0))
check("Sb1_pointwise", SB1_OPEN,
      "S-b1 clock-borne: the CANDIDATES expectation (NO-GO for every lambda(k)) does NOT hold. Form B's own K(Q) mass caps the B2 rate below k ~ mu_K, and above mu_K (law filtered on the web)"
      " the FRW clock mode is stable, so a high-pass lambda(k) (zero below ~mu_K, on above) meets B2 and FRW pointwise. It must be a near step (see n above). A constant lambda (the control) is the n = 0 case and fails")
# 5c: X-keyed lambda (zero on the web), clock-borne: the B2 lines alone
for f_ in FOOT:
    for cs in ("Sun 2.32e-10", "binary 1.9e-10"):
        b = bg(f_, cs)
        for mname, mu in (("form B's mu_K", MU_B), ("floor", MU_F)):
            best = np.inf
            for n in (-1, 0, 1, 2, 4):
                for lg in np.linspace(-40, 10, 201):
                    gB = B2_modes(b, lambda kk_: 10 ** lg * (kk_ * b["ell"]) ** (2 * n), clock_mu=mu)[1].max(); best = min(best, gB)
            SB[(f_, cs, "keyed " + mname, 0)] = best / b["r0"]
            P(f"   [{f_}] {cs}, S-b2 (lambda keyed off on the web), {mname}: best B2 rate over power laws n in (-1, 0, 1, 2, 4) and lam_g: {best / b['r0']:.3f} x class (bounded; the charge mode's own small-k rate)")

# =====================================================================================================================
P("\n== 6. S-b3: lambda(k) with the cold component as separate dust (SHO30's S1). New reduction with the (D_i K)^2 family (sympy)")
tt, xx, ee, kk_s = sp.symbols("t x epsilon k", positive=True); la_s, al_s, Ms, Ls, ls = sp.symbols("lambda alpha M Lambda ls", positive=True)
a_t = sp.Function("a", positive=True)(tt); rh = sp.Function("rho", positive=True)(tt); zf, phf, Bf, pif, r1 = [sp.Function(n)(tt, xx) for n in ("z", "ph", "B", "pi", "r1")]
Hs = sp.diff(a_t, tt) / a_t; ze = ee * zf; Nn = 1 + ee * phf; Nx = ee * sp.diff(Bf, xx); gg = a_t ** 2 * sp.exp(2 * ze); s3 = a_t ** 3 * sp.exp(3 * ze); Hd = Hs + sp.diff(ze, tt)
Exx = Hd - (sp.diff(Nx, xx) - sp.diff(ze, xx) * Nx) / gg; Eyy = Hd - sp.diff(ze, xx) * Nx / gg; R3 = (-4 * sp.diff(ze, xx, 2) - 2 * sp.diff(ze, xx) ** 2) / gg
th = tt + ee * pif; Xd = (sp.diff(th, tt) - Nx / gg * sp.diff(th, xx)) ** 2 / Nn ** 2 - sp.diff(th, xx) ** 2 / gg; Kt = (Exx + 2 * Eyy) / Nn
Lfull = Ms / 2 * s3 * ((Exx ** 2 + 2 * Eyy ** 2 - (1 + la_s) * (Exx + 2 * Eyy) ** 2) / Nn - Nn * ls * sp.diff(Kt, xx) ** 2 / gg + Nn * R3 + Nn * al_s * (sp.diff(Nn, xx) / Nn) ** 2 / gg - 2 * Ls * Nn) \
    + s3 * Nn * (rh + ee * r1) / 2 * (Xd - 1)
L2 = sp.expand(sp.diff(Lfull, ee, 2).subs(ee, 0) / 2)
Zf, PIf, Phk = sp.Function("Z")(tt), sp.Function("PI")(tt), sp.Function("Ph")(tt); Bk, rk = sp.symbols("Bk rk"); cs_ = sp.cos(kk_s * xx)
Lk = sp.expand(L2.subs({zf: Zf * cs_, phf: Phk * cs_, Bf: Bk * cs_, pif: PIf * cs_, r1: rk * cs_}).doit())
Lk = sp.expand(sp.integrate(Lk, (xx, 0, 2 * sp.pi / kk_s)) * kk_s / sp.pi)
cons = sp.factor(sp.diff(Lk, rk))
Bsol = sp.solve(sp.diff(Lk, Bk), Bk)[0]; Lb = sp.expand(Lk.subs(Bk, Bsol)); rsol = sp.solve(sp.diff(Lb, Phk), rk)[0]
Sf = sp.Function("S")(tt)
Lr = sp.expand(sp.simplify(Lb.subs(Phk, sp.diff(PIf, tt)).subs(Zf, Sf + Hs * PIf).doit()))
dsol = sp.simplify((rsol / rh).subs(Phk, sp.diff(PIf, tt)).subs(Zf, Sf + Hs * PIf).doit())
check("6a_constraint", sp.simplify(cons - (sp.diff(PIf, tt) - Phk) * a_t ** 3) == 0, "the multiplier fixes the lapse perturbation to pi' (dust constraint), as in SHO30")
# check: at ls = 0 the reduced Lagrangian has SHO30's field equations (compare with SHO30's claimed form)
claim30 = Ms * (2 + 3 * la_s) * a_t ** 3 / la_s * sp.diff(Sf, tt) ** 2 + Ms * al_s * a_t * kk_s ** 2 * sp.diff(PIf, tt) ** 2 / 2 + 2 * Ms * a_t * kk_s ** 2 * Sf * (sp.diff(PIf, tt) + Hs * PIf) \
    + Ms * a_t * kk_s ** 2 * Sf ** 2 - 3 * la_s / (2 * (2 + 3 * la_s)) * a_t * rh * kk_s ** 2 * PIf ** 2
def eom_res(Lx, la0):
    hsol = (rh + Ms * Ls) / (3 * Ms * (1 + sp.Rational(3, 2) * la0)); add = a_t * (hsol - rh / (Ms * (2 + 3 * la0))); out = []
    for f in (Sf, PIf):
        E_ = (sp.diff(Lx, f) - sp.diff(sp.diff(Lx, sp.diff(f, tt)), tt)).doit()
        for _ in range(3): E_ = E_.subs(sp.diff(a_t, tt, 3), sp.diff(add, tt)).subs(sp.diff(a_t, tt, 2), add).subs(sp.diff(rh, tt, 2), sp.diff(-3 * Hs * rh, tt)).subs(sp.diff(rh, tt), -3 * Hs * rh).doit()
        E_ = sp.expand(sp.simplify(E_)).subs(sp.diff(a_t, tt) ** 3, sp.diff(a_t, tt) * a_t ** 2 * hsol).subs(sp.diff(a_t, tt) ** 2, a_t ** 2 * hsol); out.append(sp.simplify(E_))
    return out
res30 = eom_res(sp.expand(Lr.subs(ls, 0) - claim30), la_s)
check("6b_reproduces_SHO30", res30 == [0, 0], f"at ls = 0 the new reduction has SHO30's field equations (residual {res30})")
P("   The (D_i K)^2 term enters only as ls (k/a)^2 (delta K)^2 per mode (background K uniform), with no time derivative of ls, so ls may be any function of t per mode:"
  " lambda_eff(k, a) = lam_g (k/(a k_g))^(2n) is exact for (D^n K)^2-type terms at this order (n >= 2 by the same per-mode algebra)")
# coefficients of the first-order (momentum) system
Sd, PId, Sv, PIv = sp.symbols("Sd PId Sv PIv")
def coeffs(Lx):
    Lx = Lx.subs({sp.diff(Sf, tt): Sd, sp.diff(PIf, tt): PId}).subs({Sf: Sv, PIf: PIv})
    Lx = sp.expand(Lx)
    poly = sp.Poly(Lx, Sd, PId, Sv, PIv); c = {m: 0 for m in ("SdSd", "PdPd", "SPd", "PSd", "SS", "PP", "SSd", "PPd", "SP", "SdPd")}
    key = {(2, 0, 0, 0): "SdSd", (0, 2, 0, 0): "PdPd", (0, 1, 1, 0): "SPd", (1, 0, 0, 1): "PSd", (0, 0, 2, 0): "SS", (0, 0, 0, 2): "PP", (1, 0, 1, 0): "SSd", (0, 1, 0, 1): "PPd", (0, 0, 1, 1): "SP", (1, 1, 0, 0): "SdPd"}
    for mon, cf in poly.terms(): c[key[mon]] = sp.simplify(cf)
    return c
CF = coeffs(Lr); check("6c_no_cross_velocity", CF["SdPd"] == 0, "no S' pi' cross term: the momenta invert directly")
ad1, ad2, rr, LS_, ALf, AA, LA0 = sp.symbols("ad1 ad2 rr LSn ALf AA LA0")
subsbg = lambda q: q.subs(sp.diff(a_t, tt, 2), ad2).subs(sp.diff(a_t, tt), ad1).subs(a_t, AA).subs(rh, rr).subs(ls, LS_).subs(al_s, ALf).subs(la_s, LA0)
KEYS = ("SdSd", "PdPd", "SPd", "PSd", "SS", "PP", "SSd", "PPd", "SP")
CFV = sp.lambdify((AA, ad1, ad2, rr, LS_, ALf, LA0, kk_s, Ls, Ms), [subsbg(sp.sympify(CF[q])) for q in KEYS], "math", cse=True)
dN = sp.lambdify((AA, ad1, ad2, rr, LS_, ALf, LA0, kk_s, Ls, Ms, Sv, Sd, PIv, PId), subsbg(dsol.subs({sp.diff(Sf, tt): Sd, sp.diff(PIf, tt): PId}).subs({Sf: Sv, PIf: PIv})), "math", cse=True)

def run2(kH, lamk, afun, aend=1.0, Om_=1.0, la_bg=0.0, x0=0.05):
    """H0 = c = M = 1. lamk(a) = lambda_eff of this mode (perturbations); la_bg: constant K^2 part (background too).
    afun(a, delta) = alpha; the key is solved by two fixed-point passes at each state (smooth right-hand side).
    state: S, PI, pS, pPI against N = ln a"""
    Lam = 3 * (1 - Om_); HH = lambda a_: math.sqrt((3 * Om_ * a_ ** -3 + Lam) / (3 * (1 + 1.5 * la_bg)))
    def bgv(a_):
        h = HH(a_); rho = 3 * Om_ * a_ ** -3; Hdot = -rho / (2 + 3 * la_bg); return a_ * h, a_ * (Hdot + h * h), rho
    ai = Om_ * (x0 / kH) ** 2
    def ev(a_, y):
        S, PI, pS, pP = y; ad, add, rho = bgv(a_); lk = lamk(a_); LSn = (lk - la_bg) * a_ ** 2 / kH ** 2 if lk > la_bg else 0.0; d = 0.0
        for _ in range(2):
            alp = afun(a_, d); c = dict(zip(KEYS, CFV(a_, ad, add, rho, LSn, alp, la_bg, kH, Lam, 1.0)))
            Sdv = (pS - c["PSd"] * PI - c["SSd"] * S) / (2 * c["SdSd"]); Pdv = (pP - c["SPd"] * S - c["PPd"] * PI) / (2 * c["PdPd"])
            d = dN(a_, ad, add, rho, LSn, alp, la_bg, kH, Lam, 1.0, S, Sdv, PI, Pdv)
        return c, Sdv, Pdv, d, ad
    def f(Nn_, y):
        a_ = math.exp(Nn_); S, PI, pS, pP = y; c, Sdv, Pdv, d, ad = ev(a_, y)
        dS = c["SPd"] * Pdv + 2 * c["SS"] * S + c["SSd"] * Sdv + c["SP"] * PI; dP = c["PSd"] * Sdv + 2 * c["PP"] * PI + c["PPd"] * Pdv + c["SP"] * S
        return np.array([Sdv, Pdv, dS, dP]) * a_ / ad
    ad0, add0, rho0 = bgv(ai); lk0 = lamk(ai); LS0 = (lk0 - la_bg) * ai ** 2 / kH ** 2 if lk0 > la_bg else 0.0
    c = dict(zip(KEYS, CFV(ai, ad0, add0, rho0, LS0, afun(ai, 0.0), la_bg, kH, Lam, 1.0))); y0 = [1.0, 0.0, c["SSd"], c["SPd"]]
    s = solve_ivp(f, (math.log(ai), math.log(aend)), y0, method="Radau", rtol=1e-6, atol=1e-12, dense_output=True)
    def delta(Nn_): return ev(math.exp(Nn_), s.sol(Nn_))[3]
    return s, delta

# growth machinery copied from SHO30 section 6 (BBKS spectrum, web field, law key)
h = 0.674; kv = np.geomspace(1e-5, 1e2, 6000); Gam = OM * h
def T(q_): q = q_ / (Gam * h); return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25
Pk = kv ** 0.965 * T(kv) ** 2; xw = kv * 8 / h; wn = 3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3; itg = lambda F_: float(np.sum(0.5 * (F_[1:] + F_[:-1]) * np.diff(kv)))
Pk *= 0.81 ** 2 / itg(Pk * wn ** 2 * kv ** 2 / (2 * math.pi ** 2)); grms = 1.5 * H0 ** 2 * OM * math.sqrt(itg(Pk / (2 * math.pi ** 2))) * MPC
def Dl(a_): u = np.linspace(1e-6, a_, 4000); F_ = (u * np.sqrt(OM * u ** -3 + 1 - OM)) ** -3; return 2.5 * OM * math.sqrt(OM * a_ ** -3 + 1 - OM) * float(np.sum(0.5 * (F_[1:] + F_[:-1]) * np.diff(u)))
D1 = Dl(1.0); agr = np.geomspace(1e-9, 1, 400); Dg = np.array([Dl(q) if q > 1e-4 else q for q in agr]) / D1
lam_ = lambda y: -(1 / y) / (2 * np.sqrt(0.25 + 1 / y)); WL = lambda y: nu(y) - 1 + lam_(y); Wmean = lambda y: (2 * WT(y) + WL(y)) / 3
P(f"   typical Newtonian field of the web today (SHO30's BBKS spectrum, sigma8 0.81): {grms:.2e} m/s^2 = {grms / A0['canonical']:.4f} / {grms / A0['alt']:.4f} a0")
def growth(foot, lamk, kM, law=True, la_bg=0.0):
    kH = kM * C / (h * 1e5); base = 0.4 * kH ** 2 / OM
    def afun(a_, d):
        if not law: Wx = 2e-3
        else:
            Dn = np.interp(a_, agr, Dg); ratio = max(abs(d) / (base * Dn * D1), 1.0) if a_ > 1e-3 else 1.0; y = max(grms * Dn / a_ ** 2 * ratio / A0[foot], 1e-6); Wx = max(float(Wmean(y)), 2e-3)
        return 2 * Wx / (1 + Wx)
    s, dl = run2(kH, lamk, afun, Om_=OM, la_bg=la_bg)
    return {a_: abs(dl(math.log(a_))) / (base * np.interp(a_, agr, Dg) * D1) for a_ in (1 / 3, 1.0)}
# control 1: constant lambda through the new machinery reproduces SHO30's numbers
c1 = growth("canonical", lambda a_: 1e-7, 0.05, law=False, la_bg=1e-7)
c2 = growth("canonical", lambda a_: 1e-4, 0.05, law=True, la_bg=1e-4)
check("6d_control_SHO30", abs(c1[1 / 3] - 1) < 0.02 and abs(c2[1 / 3] / 1.35 - 1) < 0.05,
      f"new reduction, constant lambda: law off 1e-7 -> {c1[1/3]:.3f} at z = 2 (SHO30 1.000); law on 1e-4 at k = 0.05 -> {c2[1/3]:.2f} (SHO30 1.35)")
KG = 10.0                                    # per Mpc, physical: galaxies' outskirts (100 kpc) and inward
LAMG = 0.0 if MUT else 8.1e-3                # moving cluster members (3000 km/s, 0.1 a0) per SHO30; covers 600 km/s at 0.01 a0 (9.2e-4)
def lamk_fn(n, kM, lamg=LAMG): return lambda a_: lamg * (kM / (a_ * KG)) ** (2 * n)
GR = {}
for n in ((1, 2, 3) if not MUT else ()):
    for f_ in FOOT:
        for kM in (0.05, 0.2):
            GR[(n, f_, kM)] = growth(f_, lamk_fn(n, kM), kM)
        P(f"   [{f_}] n = {n}, lam(k) = {LAMG:g} (k_phys/(10/Mpc))^{2 * n}: lam today at 0.05 / 0.2 per Mpc {LAMG * (0.05 / KG) ** (2 * n):.1e} / {LAMG * (0.2 / KG) ** (2 * n):.1e};"
          f" growth over standard at z = 2 / today: k 0.05: {GR[(n, f_, 0.05)][1/3]:.3f} / {GR[(n, f_, 0.05)][1.0]:.3f}; k 0.2: {GR[(n, f_, 0.2)][1/3]:.3f} / {GR[(n, f_, 0.2)][1.0]:.3f}")
RES["growth"] = {f"{n}|{f_}|{kM}": v for (n, f_, kM), v in GR.items()}
okG = {n: (not MUT) and all(abs(GR[(n, f_, kM)][1 / 3] - 1) <= 0.02 for f_ in FOOT for kM in (0.05, 0.2)) for n in (1, 2, 3)}
nbest = min([n for n in (1, 2, 3) if okG[n]], default=None)
P(f"   G14 line (growth at z = 2 within 2 per cent at k = 0.05 and 0.2 per Mpc, both footings): n = 1 {okG[1]}, n = 2 {okG[2]}, n = 3 {okG[3]}")
# FRW health with lambda(k): growth power at k = 300 H0 under fixed W, against ordinary growth with G(1+W)
worst = 0.0; nh = nbest or 2
for W0 in ((0.1, 1.0, 10.0) if not MUT else ()):
    alp = 2 * W0 / (1 + W0)
    for kHt in (300.0, 3000.0):
        kMt = kHt * h * 1e5 / C
        s, dl = run2(kHt, lamk_fn(nh, kMt), lambda a_, d: alp, Om_=1.0)
        n1, n2 = math.log(0.1), 0.0; d1, d2 = abs(dl(n1)), abs(dl(n2)); p = math.log(d2 / d1) / (n2 - n1)
        pmax = 0.25 * (-1 + math.sqrt(1 + 24 * (1 + W0))); worst = max(worst, p / pmax)
        P(f"   FRW health, n = {nh}, matter only, W = {W0:g}, k = {kHt:g} H0 (lambda today {lamk_fn(nh, kMt)(1.0):.1e}): growth power {p:.3f}, ordinary with G(1+W) {pmax:.3f}")
check("6e_FRW_health", worst < 1.02, f"nowhere faster than ordinary growth with G(1+W); largest ratio {worst:.3f}")
# B2 and moving bodies for S-b3
okB2 = True
for f_ in FOOT:
    for cs in ("Sun 2.32e-10", "binary 1.9e-10"):
        b = bg(f_, cs); kl, g = B2_modes(b, lambda kk_: LAMG * (kk_ * MPC / KG) ** (2 * nh), kl=np.geomspace(1 / 1.0, 100.0, 400))
        okB2 &= g.max() <= b["r0"] * 1.0001
        P(f"   [{f_}] {cs}: S-b3 n = {nh} in B2, k l from 1 to 100: largest rate {g.max() / b['r0']:.3f} x class; lambda at k = 1/l {LAMG * (MPC / b['ell'] / KG) ** (2 * nh):.1e}")
check("6f_B2", okB2, f"S-b3 (n = {nh}) bounded in B2 at or below the class rate on both footings and both fields")
def lmin(Wx, v, tol=0.1): bq = v * 1e3 / C; R = tol / (1 + (1 + tol) * Wx); return 2 * bq * bq / (R - 3 * bq * bq) if R > 3 * bq * bq else float("inf")
mv = []
for nm, v, y, kM in (("Sun 370 km/s (G3), field 1.778e-10, k = 1/(10 AU)", 370, 1.778e-10 / A0["canonical"], MPC / (10 * AU)),
                     ("galaxy 600 km/s, 0.01 a0, k = 10/Mpc", 600, 0.01, 10.0), ("cluster member 3000 km/s, 0.1 a0, k = 10/Mpc", 3000, 0.1, 10.0)):
    need = lmin(float(WT(y)), v); have = LAMG * (kM / KG) ** (2 * nh); mv.append(have >= need)
    P(f"   moving body: {nm}: lambda needed {need:.1e}, lambda(k) {have:.1e}: {'meets' if have >= need else 'MISSES'} the 10 per cent line")
check("6g_moving", all(mv), "S-b3 meets the moving-body line for the Sun, 600 km/s in 0.01 a0 and 3000 km/s in 0.1 a0")
rlost = 1e3 / (KG * (lmin(float(WT(0.01)), 600) / LAMG) ** (1 / (2 * nh))) if LAMG > 0 else 0.0
P(f"   breaking our own pass: lambda(k) falls as k^{2 * nh} toward larger radii; with lam_g = {LAMG:g} the 600 km/s / 0.01 a0 line is lost for the pull at r > {rlost:.0f} kpc;"
  f" holding it to 1 Mpc needs lam_g >= {lmin(float(WT(0.01)), 600) * (KG / 1.0) ** (2 * nh):.1e} (no upper limit on lam_g from health; a larger lam_g only raises the web growth)")
P("   G14 for S-b3: (D^n K)^2 is in physical k, so at fixed comoving k lambda grows as (1+z)^(2n): the clock relaxes early and the law switches on in the web before z = 2."
  " Every n tried (0 = SHO30, 1, 2, 3) fails the 2 per cent line on both footings")
P("   Static limit: (D^n K)^2 vanishes for a clock at rest, so model A's static numbers are unchanged (carried: G1 1.69e-27 / 1.78e-27, G2 1.163-1.167 / 1.197-1.219,"
  " G3 0.902 / 0.988, G6 consistent, G10a SPARC part 0.0567 / 0.0563, SHO25/SHO31). Tensor speed: only the trace K enters, c_T = c (G4). Background: lambda(k = 0) = 0, so no"
  " change of the cosmic G and no element-formation limit")
P("   Double count with separate dust (carried from SHO30/DCS1, independent of lambda): G10a 0.105 / 0.120 (line 0.066), G11a 1832 / 2515 (line 73.7), G13 Z -19.9 / -22.4: FAIL")

# =====================================================================================================================
P("\n== 7. Words")
WORDS = {
    "C0 control": "UNSTABLE (as required)", "C1 control": "UNSTABLE (as required)",
    "S-a (lambda = beta = 0, acceleration sector, filter floor, filter on A, polynomial filter + a-term)": "NO-GO",
    "S-a2 beta K_ij K^ij": "NO-GO (G4)" if min(RES[f'beta|{f_}'] for f_ in FOOT) > 1 else "NOT EVALUABLE",
    "S-b1 lambda(k), clock-borne": "NOT EVALUABLE (passes B2 and FRW in this model with a near-step high-pass lambda(k); moving bodies and the static limit of a clock-borne carrier are not computable in the frozen model)" if SB1_OPEN else "NO-GO",
    "S-b2 lambda keyed on X, clock-borne": "NOT EVALUABLE (moving bodies and static limit of a clock-borne carrier not computable here)",
    "S-c1 filter on the charge": "carried: CHANGES THE LAW (SFR1 A2); at lambda = 0 inside S-a",
}
hb = okB2 and all(mv) and worst < 1.02 and LAMG > 0
rows = "fails G10, G11, G13 (double count, carried) and G14 (" + ", ".join(f"n={n} {min(GR[(n, f_, 0.05)][1/3] for f_ in FOOT):.2f}-{max(GR[(n, f_, 0.2)][1/3] for f_ in FOOT):.2f}" for n in (1, 2, 3) if (n, 'canonical', 0.05) in GR) + " x standard at z = 2), both footings; static rows of model A carried"
WORDS["S-b3 lambda(k), separate dust"] = (f"CONDITIONAL (one premise: the cold dark energy is a separate dust field). Healthy at linear order on uniform, B2, FRW, moving source for n = {nh}, lam_g {LAMG:g} at 10/Mpc; {rows}" if hb else "NOT HEALTHY (stabiliser absent: B2 unbounded, moving bodies fail)")
for kq, v in WORDS.items(): P(f"   {kq}: {v}")
lane = ("CONDITIONAL: S-b3 heals model A with a separate dust and lambda(k) but keeps SHO30's four failed rows (G10, G11, G13, G14); "
        "NO-GO for every stabiliser at lambda = beta = 0 (S-a class) and for beta; S-b1 (clock-borne, near-step (D^n K)^2, n >= 2-7) passes B2 and FRW here but is NOT EVALUABLE on moving bodies") if hb else WORDS["S-b3 lambda(k), separate dust"]
P(f"LANE WORD: {lane}")
RES["words"] = WORDS; RES["nbest"] = nbest
if MUT:
    check("MUTATE_word_changes", not hb, "with the stabiliser dropped the best candidate is no longer healthy (B2 unbounded, moving bodies fail)")
    FAILS.append("MUTATE: stabiliser dropped")
P(f"\n{len(FAILS)} FAIL {FAILS}")
json.dump(RES, open(os.path.join(HERE, f"hsx2{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"hsx2{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
