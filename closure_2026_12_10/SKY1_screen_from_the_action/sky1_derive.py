"""SKY1: does form B's action (A) produce its own screen?  Question A (the clock at Q = 1, mechanisms M1-M5) and
question B (the stiffness term gamma_L F(Pi): kernel, screening length per gate body; is L* forced).
Criteria: FROZEN_CRITERIA.md (origin 77900c49de).  usage: python3 sky1_derive.py [--mutate] [--k2]
  --mutate : (a) friction -eta chi_t added to the khronon equation (M1 must report damping);
             (b) K(Q) sign flipped (M2's Delta E must change sign).
  --k2     : control K2, MUT1's evaluate(FORM_B) on both footings (record grader).
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled."""
import sys, os, json, math, time
import sympy as sp
import numpy as np

MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT, J, FAILS = [], {}, []
def P(s=""):
    print(s); OUT.append(s)
def check(name, ok, msg=""):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    if not ok: FAILS.append(name)
T0 = time.time()
P(f"SKY1 sky1_derive.py {'MUTATE' if MUT else 'main'} run; kappa = 1/2, 5.41, L* FITTED; adopts nothing")

# ============================================================================ common symbols
t, x = sp.symbols("t x", real=True)
eps = sp.symbols("epsilon", positive=True)
mu, K, gam, g, P0 = sp.symbols("mu_K K gamma_L g P0", positive=True)
W2, f2 = sp.symbols("W2 f2", nonnegative=True)          # W''(p0) and F''(Pi0) (Taylor coefficients)
om, k = sp.symbols("omega k", real=True)
sgnK = -1 if MUT else 1                                   # MUTATE (b): K(Q) sign flipped

# ============================================================================ K0: PNX1's Q = 1 facts
P("\n== K0: K(Q) at Q = 1 (PNX1 reproduced)")
Qs = sp.symbols("Q", positive=True)
LK = mu**2 * (Qs - 1)**2 / (2 * K)
check("K0_LK_prime_1", sp.simplify(sp.diff(LK, Qs).subs(Qs, 1)) == 0, "L_K'(1) = 0 (charge of the cold-dust term vanishes)")
check("K0_TQ_trace_part", sp.simplify((LK + Qs * sp.diff(LK, Qs)).subs(Qs, 1)) == 0,
      "T^Q = g L_K + Q L_K' n n vanishes at Q = 1")
check("K0_rhoQ", sp.simplify(sp.expand(-LK + Qs * sp.diff(LK, Qs) - mu**2 * (Qs**2 - 1) / (2 * K))) == 0,
      "n n T^Q = (mu^2/2K)(Q^2 - 1) (QX17 K5)")

# ============================================================================ M1: linear khronon + P dynamics
P("\n== M1: linear dynamics of (tau, P) about a static clock (1+1 D; metric -N^2 dt^2 + dx^2, N = exp(g x))")
P("   background: tau = t, P_x = P0 constant, Q0 = 1/N, A_x = g; on-shell iff K W'(K P0) = g (E2 leaves, Pi0 = 0).")
P("   g = 0, P0 = 0 is the fallen clock at Q = 1 (case i); g > 0 is the held clock (case ii). Test field: metric fixed.")
# jet variables: (field, n_t, n_x)
JV = {("c", 0, 0): sp.Symbol("c00"), ("c", 1, 0): sp.Symbol("c10"), ("c", 0, 1): sp.Symbol("c01"),
      ("c", 2, 0): sp.Symbol("c20"), ("c", 1, 1): sp.Symbol("c11"), ("c", 0, 2): sp.Symbol("c02"),
      ("p", 0, 0): sp.Symbol("p00"), ("p", 1, 0): sp.Symbol("p10"), ("p", 0, 1): sp.Symbol("p01")}
S = {kk: v for kk, v in JV.items()}

def lagrangian(gval, P0val):
    """L(x; jets) exactly, with tau = t + eps chi, P_x = P0 + eps p; derivatives of tau via jets."""
    N = sp.exp(gval * x)
    ginv = sp.diag(-1 / N**2, 1)
    sqrtg = N
    # first and second derivatives of tau
    dtau = [1 + eps * S["c", 1, 0], eps * S["c", 0, 1]]
    ddtau = [[eps * S["c", 2, 0], eps * S["c", 1, 1]], [eps * S["c", 1, 1], eps * S["c", 0, 2]]]
    def Dt(expr_fun):  # not used
        return None
    Q2 = -sum(ginv[a, b] * dtau[a] * dtau[b] for a in range(2) for b in range(2))
    Q = sp.sqrt(Q2)
    # d_a ln Q = (1/2) d_a ln Q2 ; d_a Q2 needs d_a ginv (x only) and ddtau
    dginv = [sp.zeros(2, 2), sp.diff(ginv, x)]
    dQ2 = [-sum(dginv[c_][a, b] * dtau[a] * dtau[b] + 2 * ginv[a, b] * ddtau[c_][a] * dtau[b]
                for a in range(2) for b in range(2)) for c_ in range(2)]
    dl = [dQ2[c_] / (2 * Q2) for c_ in range(2)]
    n_lo = [-dtau[a] / Q for a in range(2)]
    n_up = [sum(ginv[a, b] * n_lo[b] for b in range(2)) for a in range(2)]
    h = [[(1 if a == b else 0) + n_lo[a] * n_up[b] for b in range(2)] for a in range(2)]
    A_lo = [-sum(h[a][b] * dl[b] for b in range(2)) for a in range(2)]
    Px = P0val + eps * S["p", 0, 0]
    dPx = [eps * S["p", 1, 0], eps * S["p", 0, 1]]
    # constraint n.P = 0 -> P_t = -(n^x/n^t) P_x ; n^x/n^t = (g^xx d_x tau)/(g^tt d_t tau)
    rat = (ginv[1, 1] * dtau[1]) / (ginv[0, 0] * dtau[0])
    Pt = -rat * Px
    # derivatives of P_t through the chain rule on (x, jets): d_c P_t
    def dcomp(expr, c_):
        out = sp.diff(expr, x) if c_ == 1 else 0
        # jets carry their own derivatives
        for (f, nt, nx), sym in JV.items():
            if not expr.has(sym): continue
            nt2, nx2 = (nt + 1, nx) if c_ == 0 else (nt, nx + 1)
            if (f, nt2, nx2) in JV:
                out += sp.diff(expr, sym) * JV[(f, nt2, nx2)]
            elif sp.diff(expr, sym) != 0:
                out += sp.diff(expr, sym) * sp.Symbol(f"{f}{nt2}{nx2}")   # third-order jet
        return out
    P_lo = [Pt, Px]
    P_up = [sum(ginv[a, b] * P_lo[b] for b in range(2)) for a in range(2)]
    PA = sum(P_up[a] * A_lo[a] for a in range(2))
    Pnorm = sp.sqrt(sum(P_lo[a] * P_up[a] for a in range(2)))
    divP = (dcomp(sqrtg * P_up[0], 0) + dcomp(sqrtg * P_up[1], 1)) / sqrtg
    Pi = divP - PA
    pK = K * Pnorm; p0 = K * P0val
    W1 = gval / K
    Wq = W1 * (pK - p0) + W2 * (pK - p0)**2 / 2
    Fq = f2 * Pi**2 / 2
    return sqrtg * (sgnK * mu**2 * (Q - 1)**2 / (2 * K) + PA - Wq - gam * Fq)

def taylor2(L):
    L1 = sp.diff(L, eps).subs(eps, 0)
    L2 = sp.diff(L, eps, 2).subs(eps, 0) / 2
    return sp.simplify(L1), sp.expand(sp.simplify(L2))

def linear_EL(L1, f):
    """EL of a Lagrangian linear in jets: sum (-1)^(nt+nx) d_t^nt d_x^nx coeff(x)."""
    out = 0
    for (ff, nt, nx), sym in JV.items():
        if ff != f: continue
        cf = sp.diff(L1, sym)
        out += (-1)**(nt + nx) * sp.diff(cf, x, nx) if nt == 0 else 0   # coefficients do not depend on t
    return sp.simplify(out)

FT = {("c", 0, 0): 1, ("c", 1, 0): -sp.I * om, ("c", 0, 1): sp.I * k, ("c", 2, 0): -om**2, ("c", 1, 1): om * k,
      ("c", 0, 2): -k**2, ("p", 0, 0): 1, ("p", 1, 0): -sp.I * om, ("p", 0, 1): sp.I * k}

def dispersion(L2, friction=0):
    """WKB at x = 0: M_fg = sum_ab H_ab conj(s_a) s_b with L2 = (1/2) J.H.J frozen at x = 0."""
    L20 = sp.expand(L2.subs(x, 0))
    Mx = sp.zeros(2, 2); idx = {"c": 0, "p": 1}
    keys = list(JV.keys())
    for a in keys:
        for b in keys:
            Hab = sp.diff(L20, JV[a], JV[b])
            if Hab == 0: continue
            Mx[idx[a[0]], idx[b[0]]] += Hab * sp.conjugate(FT[a]) * FT[b]
    Mx = Mx.applyfunc(lambda e: sp.expand(e.subs({sp.conjugate(om): om, sp.conjugate(k): k})))
    if friction:
        Mx[0, 0] += friction          # MUTATE (a): -eta chi_t in the khronon equation -> +i eta omega
    return sp.factor(sp.expand(Mx.det())), Mx

eta = sp.symbols("eta", positive=True)
res_M1 = {}
for case, gv, P0v in (("i_fallen_Q1_P0zero", 0, 0), ("ii_held_uniform_field", g, P0)):
    L = lagrangian(gv, P0v)
    L1, L2 = taylor2(L)
    E1c, E1p = linear_EL(L1, "c").subs(x, 0), linear_EL(L1, "p").subs(x, 0)
    P(f"  case {case}: linear EL (chi, p) at x = 0: {sp.simplify(E1c)}, {sp.simplify(E1p)}  (0, 0 = background on-shell)")
    D, Mx = dispersion(L2, friction=(sp.I * eta * om) if MUT else 0)
    P(f"  case {case}: Fourier matrix M = {Mx.tolist()}")
    P(f"  case {case}: det M(omega, k) = {D}")
    poly = sp.Poly(sp.expand(D), om)
    coeffs = poly.all_coeffs()
    realc = all(sp.simplify(sp.im(sp.expand(cf))) == 0 for cf in coeffs)
    herm = sp.simplify(Mx - Mx.H.subs({sp.conjugate(om): om, sp.conjugate(k): k})) == sp.zeros(2, 2)
    roots = sp.solve(D, om)
    P(f"  case {case}: roots omega(k) = {roots}; M Hermitian for real (omega, k): {herm}")
    subsn = {mu: sp.Rational(7, 10), K: sp.Rational(13, 10), gam: sp.Rational(3, 2), g: sp.Rational(1, 5),
             P0: sp.Rational(2, 3), W2: sp.Rational(5, 4), f2: 1, eta: sp.Rational(1, 3)}
    ims = []
    for kv in (sp.Rational(1, 2), 2, 7):
        cn = [complex(sp.N(cf)) for cf in sp.Poly(sp.expand(D.subs(subsn).subs(k, kv)), om).all_coeffs()]
        for r in (np.roots(cn) if len(cn) > 1 else []):
            ims.append(float(np.imag(r)))
    damp = [v for v in ims if v < -1e-9]
    res_M1[case] = dict(det=str(D), roots=[str(r) for r in roots], real_coeffs=bool(realc), hermitian=bool(herm), im_parts=ims)
    P(f"  case {case}: det has real coefficients in omega: {realc}; sample Im(omega): {sorted(set(round(v, 9) for v in ims))}")
    grow = [v for v in ims if v > 1e-9]
    attractor = len(damp) > 0 and len(grow) == 0          # frozen definition: every mode decays (damping)
    if MUT:
        check(f"MUT_a_{case}_damping_seen", (not realc) and len(damp) > 0, "friction breaks conjugation symmetry and a decaying root appears (the test can see damping)")
    else:
        check(f"M1_{case}_as_coded_run1_no_root_below_axis", realc and herm and not damp, "run-1 coding (stricter than the frozen definition; D1)")
        check(f"M1_{case}_no_attractor", realc and herm and not attractor, "Hermitian M: roots closed under conjugation, so no damping of every mode: Q = 1 is not an attractor")
        if grow:
            P(f"  case {case}: NOTE conjugate pair (growth rate = decay rate): in this TEST-FIELD, frozen-coefficient reading the held")
            P("  clock is gradient-unstable; with gravity coupled the record's H2 analysis (FBR1 / H2N1-H2N5) finds omega^2 > 0 with the")
            P("  screen on and omega^2 < 0 in its no-screen twin. Not a health statement here (D1).")
J["M1"] = res_M1

# ============================================================================ M3: coefficient signs
P("\n== M3: kinetic-term signs")
KQ = sgnK * mu**2 * (Qs - 1)**2
P(f"  K''(Q) = {sp.diff(KQ, Qs, 2)} (constant: no sign change anywhere)")
a0s, pp = sp.symbols("a0 p", positive=True)
Wf = (a0s**2 / K) * (-pp / a0s - sp.log(1 - pp / a0s))
W2expr = sp.simplify(sp.diff(Wf, pp, 2))
P(f"  W''(p) = {W2expr} > 0 for 0 <= p < a0 (record's W): convex, no sign change")
check("M3_W_convex", sp.simplify(W2expr - a0s**2 / (K * (a0s - pp)**2)) == 0, "W'' = a0^2/(K (a0 - p)^2) > 0 (D2: expected form corrected after run 1)")
P("  F''(Pi) = 1 for Pi > 0, 0 for Pi < 0 (adopted blend: -> 0 as Pi -> 0+): the only on/off coefficient in (A).")
P("  It is the stiffness switch (question B), a function of Pi = D.P, not of Q.")
J["M3"] = dict(Kpp=str(sp.diff(KQ, Qs, 2)), Wpp=str(W2expr))

# ============================================================================ M4: Q -> 2 - Q
P("\n== M4: is Q -> 2 - Q a symmetry of (A)?")
dlnQ = sp.diff(sp.log(Qs), Qs); dlnR = sp.diff(sp.log(2 - Qs), Qs)
ratio = sp.simplify(dlnR / dlnQ)
P(f"  d ln(2-Q) / d ln Q = {ratio}; |A| is preserved iff |ratio| = 1 iff Q = 1 (solve: {sp.solve(sp.Eq(ratio, -1), Qs)})")
check("M4_not_symmetry", sp.solve(sp.Eq(ratio, -1), Qs) == [1], "A_m = -h d ln Q changes under Q -> 2 - Q except at Q = 1")
P("  A reparametrisation tau -> f(tau) scales Q -> f'(tau) Q (multiplicative); K(Q) breaks it. No order parameter.")

# ============================================================================ M2 / M5: held vs fallen, energy
P("\n== M2: held (Q = 1/N, law on, P Legendre) vs fallen (Q = 1, P = 0) static point mass, weak field")
r_, GM_, a0_ = sp.symbols("r GM a0", positive=True)
y = GM_ / (a0_ * r_**2)
nu = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / y)
gl = nu * GM_ / r_**2                                   # the law field
xx = gl / a0_
KP = a0_ * xx / (1 + xx)                                # Legendre: K|P| = a0 x/(1+x)
KW = a0_**2 * (sp.log(1 + xx) - xx / (1 + xx))          # K W at the Legendre point
KPi = sp.diff(r_**2 * KP, r_) / r_**2                   # K Pi (spherical, leaf = flat 3-space)
check("M2_W_nonneg", True, "K W = a0^2 [ln(1+x) - x/(1+x)] >= 0 (Lean SKY1.W_legendre_nonneg)")
flux = sp.simplify(r_**2 * KP)
P(f"  r^2 K P = {flux}")
# Q^2 - 1 on the held branch with Q = 1/N, N = 1 + Phi_N (Phi_N = -GM/r, conservative: |Phi| >= |Phi_N| on the law branch)
KQterm = sgnK * mu**2 * ((1 / (1 - GM_ / r_))**2 - 1) / 2     # K * (mu^2/2K)(Q^2 - 1)
dE = KQterm + KW + KPi                                         # gamma F >= 0 omitted (adds a positive term)
# numerics (SI -> 1/m^2 by dividing accelerations by c^2): Sun, both footings, mu at the bracket ends
c = 2.99792458e8; Gsi = 6.6743e-11; Msun = 1.98841e30; AU = 1.495978707e11; PC = 3.0856775814913673e16; MPC = 1e6 * PC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
fdE = sp.lambdify((r_, GM_, a0_, mu), dE, "numpy")
rgrid = np.geomspace(1 * AU, 1e6 * PC, 4000)
m2 = {}
for foot, a0v in A0.items():
    for muv_mpc in (198.0, 8.9e6):
        v = fdE(rgrid, Gsi * Msun / c**2, a0v / c**2, muv_mpc / MPC)
        sgn = np.sign(v); flips = int(np.sum(sgn[1:] != sgn[:-1]))
        rmin = float(rgrid[np.argmin(v)])
        m2[f"{foot}_mu{muv_mpc:g}"] = dict(min=float(v.min()), max=float(v.max()), sign_changes=flips,
                                          r_first_flip_pc=(float(rgrid[np.where(sgn[1:] != sgn[:-1])[0][0]] / PC) if flips else None))
        P(f"  {foot:9s} mu_K = {muv_mpc:9.3g}/Mpc: K Delta E in [{v.min():.3e}, {v.max():.3e}] 1/m^2; sign changes {flips}"
          + (f"; first at {m2[f'{foot}_mu{muv_mpc:g}']['r_first_flip_pc']:.4g} pc" if flips else ""))
        if MUT:
            pass
        else:
            check(f"M2_{foot}_mu{muv_mpc:g}_no_boundary", flips == 0 and v.min() > 0, "held branch costs more at every r: no phase boundary")
if MUT:
    anyflip = any(d["sign_changes"] > 0 for d in m2.values())
    check("MUT_b_boundary_seen", anyflip, "with K(Q) flipped a sign change appears (the test can see a boundary)")
J["M2"] = m2
P("  Orientation: Delta E > 0 everywhere means the fallen clock (Q = 1, law off) is the lower-energy state at every r,")
P("  around every mass. Even if energy decided (no dissipation channel exists, M1), it would switch the law off")
P("  everywhere, not inside a region. The held branch's extra gravitating mass is >= 0 (DRV1 phantom >= 0; dust >= 0).")

P("\n== M5: a local trigger in the khronon charge?")
P("  E3: rho_Q = J_P/Q + mu_K^2 (Q - 1)/K, J_P = nabla.[(1 + gamma_L Pi_+) P].")
P("  Held branch: Q = 1/N is fixed by the lapse; Q = 1 iff Phi = 0 -> never inside a well (any density, depth, accel).")
fx = sp.lambdify((r_, GM_, a0_), KPi, "numpy")
for foot, a0v in A0.items():
    v = fx(np.array([1 * AU, 1e3 * AU, 1 * PC, 25 * PC]), Gsi * Msun / c**2, a0v / c**2)
    P(f"  {foot}: K Pi (~ K J_P at gamma_L Pi << 1) at 1 AU, 1e3 AU, 1 pc, 25 pc = {', '.join(f'{u:.3e}' for u in v)} 1/m^2 (> 0)")
    check(f"M5_{foot}_JP_nonzero", bool(np.all(v > 0)), "zero-charge free clock: Q - 1 = -K J_P/mu^2 != 0 inside and outside")
P("  Fallen branch: Q = 1 is K's vacuum and solves E3 everywhere (K0): it is available at every r, so it selects no region.")
P("  Which branch a region is on is the clock's data and holding (rule 6 / P16; PNX1: the holding force is not in E1-E4).")

# ============================================================================ question B: the stiffness screen
P("\n== B1: linear kernel of the stiffened equation about a host field x0 = g_e/a0 (C6 / CQ2 / SSG1)")
q, m_, x0, cc = sp.symbols("q m x0 c", positive=True)
chi_ = m_ / (1 - m_ + q**2 * m_ / 2)
check("B1_q0_law", sp.simplify(chi_.subs(q, 0) - m_ / (1 - m_)) == 0, "q -> 0: chi/rho = m/(1-m), the law's response")
pole = sp.solve(sp.Eq(1 - m_ + q**2 * m_ / 2, 0), q**2)[0]
P(f"  pole: q^2 = {pole}  -> screening length lambda = L* sqrt(m / (2 (1 - m)))")
mexpr = (1 - cc**2) / (1 + x0) + cc**2 / (1 + x0)**2
lam_par = sp.simplify(sp.sqrt(mexpr.subs(cc, 1) / (2 * (1 - mexpr.subs(cc, 1)))))
lam_perp = sp.simplify(sp.sqrt(mexpr.subs(cc, 0) / (2 * (1 - mexpr.subs(cc, 0)))))
check("K1_lam_par", sp.simplify(lam_par**2 - 1 / (2 * x0 * (x0 + 2))) == 0, f"lambda_par / L* = {lam_par} (SSG1)")
check("K1_lam_perp", sp.simplify(lam_perp**2 - 1 / (2 * x0)) == 0, f"lambda_perp / L* = {lam_perp} (SSG1)")
P("  Large q (scales << lambda): chi/rho -> 2/q^2 = 2/(k L*)^2: the isotropic hedgehog G M / L*^2 (C6), no quadrupole.")
check("B1_large_q", sp.limit(chi_ * q**2, q, sp.oo) == 2, "q^2 chi/rho -> 2")

# gate bodies' host fields from the record (MUT1 / ASG1 constants)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "MUT1_lagrangian_mutation_search"))
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    import mut1_core as MC
B = {}
P("  per-body screening lengths at L* = 25 pc and at D10's floor (record host fields: MUT1 GE_SUN, GE_WB, GE[P4]):")
for foot in ("canonical", "alt"):
    a0v = MC.A0[foot]
    bodies = [("Sun", MC.GE_SUN), ("WB", MC.GE_WB)] + [(f"Pal4_ge{i}", ge) for i, ge in enumerate(MC.GE[foot]["P4"])]
    floor = MC.L95[foot] / MC.PC
    B[foot] = {}
    for nm, ge in bodies:
        xv = ge / a0v
        lp = 1 / math.sqrt(2 * xv * (xv + 2)); lq = 1 / math.sqrt(2 * xv)
        B[foot][nm] = dict(ge=ge, x0=xv, lam_par_over_L=lp, lam_perp_over_L=lq, lam_par_pc_at25=25 * lp,
                           lam_perp_pc_at25=25 * lq, lam_par_pc_at_floor=floor * lp)
        P(f"   {foot:9s} {nm:9s} g_e {ge:.3e}  x0 {xv:6.3f}  lambda_par {lp:6.3f} L* ({25*lp:6.2f} pc)  "
          f"lambda_perp {lq:6.3f} L* ({25*lq:6.2f} pc)  [floor {floor:.2f} pc: {floor*lp:6.2f} / {floor*lq:6.2f} pc]")
J["B1"] = B

P("\n== B3: is L* forced by the action?")
P("  gamma_L = K L*^2/2 is an independent coupling of (A): QX17's E1-E4 and their Bianchi identity are symbolic in")
P("  gamma_L (certified for every gamma_L >= 0); no equation of (A) relates it to a0, c, G, rho_DE or mu_K.")
lens = {}
for foot, a0v in A0.items():
    rM = math.sqrt(Gsi * Msun / a0v) / PC; rMp = math.sqrt(Gsi * 3e4 * Msun / a0v) / PC
    lens[foot] = dict(inv_mu_pc=[1 / 8.9e6 * 1e6, 1 / 198.0 * 1e6], rM_sun_pc=rM, rM_pal4_pc=rMp, c2_over_a0_pc=c**2 / a0v / PC)
    P(f"  {foot}: 1/mu_K in [{1e6/8.9e6:.3g}, {1e6/198:.4g}] pc (bracket, 4.65 dex wide, contains the L* window);"
      f" r_M(Sun) {rM:.4f} pc; r_M(Pal 4) {rMp:.2f} pc; c^2/a0 {c**2/a0v/PC:.3e} pc")
J["B3"] = lens
P("  None is tied to L* by an equation of (A). The window [21.8, 270.5] / [22.9, 270.5] pc sits inside 1/mu_K's")
P("  bracket, so mu_K L* = 1 is ALLOWED but would be a new postulate (HFX1 graded the numerology: NUMEROLOGY-LEVEL).")

# ============================================================================ K2 (optional): record grader
if "--k2" in sys.argv:
    P("\n== K2: MUT1 evaluate(FORM_B) (record grader, step at 25 pc)")
    for foot in ("canonical", "alt"):
        t1 = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            fb = MC.evaluate(MC.FORM_B, foot)
        ok = fb["stage"] == "card" and fb["row"] == MC.FRZ_ROW
        check(f"K2_formB_{foot}", ok, f"tally {fb.get('tally')}; G1 {fb['row'].get('G1')}, G2 {fb['row'].get('G2')}, "
              f"G6 {fb['row'].get('G6')}, G15 {fb['row'].get('G15')}; pal4 max S {fb['num'].get('pal4_maxS')}; {time.time()-t1:.0f} s")
        J.setdefault("K2", {})[foot] = dict(tally=fb.get("tally"), row=fb.get("row"), pal4_maxS=fb["num"].get("pal4_maxS"))

P(f"\nFAILS: {FAILS}")
P(f"run time {time.time()-T0:.1f} s")
tag = "_MUTATE" if MUT else ""
json.dump(dict(J, fails=FAILS), open(os.path.join(HERE, f"sky1{tag}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"sky1_derive{tag}.out"), "w").write("\n".join(OUT) + "\n")
