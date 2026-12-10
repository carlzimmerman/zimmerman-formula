"""HLT1: health of form B's clock + law sector on a galaxy background (P0 != 0).
Criteria: FROZEN_CRITERIA.md (origin 3d6713243a).  usage: python3 -I -B hlt1_derive.py [--mutate]
  B0  SKY1's 1+1 test field (Lagrangian re-typed from sky1_derive.py lines 52-111, commit 6bd557d02d; not imported):
      K0 the frozen Hessian symbol (3 P0 g k^2); then the symbol of the linear Euler-Lagrange operator, which keeps the
      first-order background-gradient terms; B0' (P0(x) = P0 + s x, Pi0 = s) as the rho_tau control.
  B1  PN clock + law + Newtonian metric, 3+1 D (H4 A1 / H2N1 Lagrangian, re-typed): exact L2, plane-wave determinant,
      regimes (x0, screen, mu_K, rho_tau sign), along / across; K2, K3; MUTATE (a) kinetic sign, (b) Poisson dropped,
      (c) two-sided stiffness on the soft side.
  B2  isolated spherical body (sign of D.P), body in a host field (linear external-field response): lobes and rates.
--mutate=a|b|c: MUTATE (a) kinetic sign, (b) Poisson dropped, (c) two-sided stiffness on the soft side; each must bite.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled."""
import sys, os, json, math, time
import sympy as sp

MUTARG = [a for a in sys.argv if a.startswith("--mutate")]
MUT = bool(MUTARG)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, J, FAILS = [], {}, []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg=""):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    J.setdefault("checks", {})[name] = dict(ok=bool(ok), msg=str(msg))
    if not ok: FAILS.append(name)
T0 = time.time()
P(f"HLT1 hlt1_derive.py {'MUTATE' if MUT else 'main'} run; kappa = 1/2, 5.41, L* FITTED; adopts nothing")

# =============================================================================================== B0
P("\n== B0: SKY1's test field, 1+1 D, metric -N^2 dt^2 + dx^2 fixed; tau = t + eps chi, P_x = P0(x) + eps p")
t, x = sp.symbols("t x", real=True)
eps = sp.symbols("epsilon", positive=True)
mu, K, gam, g, P0 = sp.symbols("mu_K K gamma_L g P0", positive=True)
W2, f2 = sp.symbols("W2 f2", nonnegative=True)
s_ = sp.symbols("s", real=True)
om, k = sp.symbols("omega k", real=True)
chi = sp.Function("chi")(t, x); pf = sp.Function("p")(t, x)

def lagrangian_fun(Nx, P0x, W1x):
    """SKY1's L re-typed with true fields: sqrt(-g) [mu^2 (Q-1)^2/2K + P.A - W(K|P|) - gamma_L f2 Pi^2/2],
    n.P = 0 imposed (P_t from P_x), A_a = -h_a^b d_b ln Q, Pi = div P - P.A.  W Taylor to 2nd order about K P0(x)."""
    ginv = sp.diag(-1 / Nx**2, 1)
    sqrtg = Nx
    tau = t + eps * chi
    dtau = [sp.diff(tau, t), sp.diff(tau, x)]
    Q2 = -sum(ginv[a, b] * dtau[a] * dtau[b] for a in range(2) for b in range(2))
    Q = sp.sqrt(Q2)
    lnQ = sp.log(Q2) / 2
    dl = [sp.diff(lnQ, t), sp.diff(lnQ, x)]
    n_lo = [-dtau[a] / Q for a in range(2)]
    n_up = [sum(ginv[a, b] * n_lo[b] for b in range(2)) for a in range(2)]
    h = [[(1 if a == b else 0) + n_lo[a] * n_up[b] for b in range(2)] for a in range(2)]
    A_lo = [-sum(h[a][b] * dl[b] for b in range(2)) for a in range(2)]
    Px = P0x + eps * pf
    rat = (ginv[1, 1] * dtau[1]) / (ginv[0, 0] * dtau[0])
    Pt = -rat * Px
    P_lo = [Pt, Px]
    P_up = [sum(ginv[a, b] * P_lo[b] for b in range(2)) for a in range(2)]
    PA = sum(P_up[a] * A_lo[a] for a in range(2))
    Pnorm = sp.sqrt(sum(P_lo[a] * P_up[a] for a in range(2)))
    divP = (sp.diff(sqrtg * P_up[0], t) + sp.diff(sqrtg * P_up[1], x)) / sqrtg
    Pi = divP - PA
    pK = K * Pnorm; p0 = K * P0          # W is ONE function of p (Taylor about the constant K P0): W'(K P0(x)) = W1 + W2 K s x
    Wq = W1x * (pK - p0) + W2 * (pK - p0)**2 / 2
    Fq = f2 * Pi**2 / 2
    sgn = -1 if (MUT and "a" in MUTSET) else 1
    return sqrtg * (sgn * mu**2 * (Q - 1)**2 / (2 * K) + PA - Wq - gam * Fq), Pi

MUTSET = (set(MUTARG[0].split("=")[1]) if "=" in MUTARG[0] else set("abc")) if MUT else set()

def expand2(L):
    L1 = sp.diff(L, eps).subs(eps, 0).doit()
    L2 = (sp.diff(L, eps, 2).subs(eps, 0) / 2).doit()
    return sp.expand(L1), sp.expand(L2)

def EL_vars(L, f, VARS):
    """Euler-Lagrange expression dL/df - sum D(dL/df_a) + ... (total derivatives; all orders present in L)."""
    out = sp.diff(L, f)
    for d in L.atoms(sp.Derivative):
        if d.expr != f: continue
        n = sum(c for _, c in d.variable_count)
        vs = [v for v, c in d.variable_count for _ in range(c)]
        out += (-1)**n * sp.diff(sp.diff(L, d), *vs)
    return sp.expand(out)

def EL(L, f):
    return EL_vars(L, f, [t, x])

def plane(expr):
    """substitute chi = a e^{i(kx - omega t)}, p = b e^{i(kx - omega t)}; return coefficients of (a, b) at x = 0."""
    a, b = sp.symbols("a_amp b_amp")
    ph = sp.exp(sp.I * (k * x - om * t))
    e = expr.subs({chi: a * ph, pf: b * ph}).doit()
    e = sp.expand(sp.powsimp(sp.expand(e / ph)))
    e0 = sp.expand(e.subs(x, 0))
    return [sp.expand(sp.diff(e0, a)), sp.expand(sp.diff(e0, b))]

def hessian_symbol(L2):
    """SKY1's method: M_fg = sum H_ab conj(s_a) s_b at x = 0 from L2 = (1/2) J.H.J (jets as independent symbols)."""
    jets = {}
    for fn, nm in ((chi, "c"), (pf, "p")):
        for nt in range(3):
            for nx in range(3):
                if nt + nx > 2: continue
                d = fn if nt + nx == 0 else sp.Derivative(fn, *([t] * nt + [x] * nx))
                jets[(nm, nt, nx)] = (d, sp.Symbol(f"{nm}{nt}{nx}"))
    rep = {}
    for key in sorted(jets, key=lambda kk: -(kk[1] + kk[2])):
        rep[jets[key][0]] = jets[key][1]
    L2j = L2
    for dexp, sym in sorted(rep.items(), key=lambda kv: -sp.count_ops(kv[0])):
        L2j = L2j.subs(dexp, sym)
    L20 = sp.expand(L2j.subs(x, 0))
    FT = lambda nt, nx: (-sp.I * om)**nt * (sp.I * k)**nx
    M = sp.zeros(2, 2); idx = {"c": 0, "p": 1}
    for ka in jets:
        for kb in jets:
            H = sp.diff(L20, jets[ka][1], jets[kb][1])
            if H == 0: continue
            M[idx[ka[0]], idx[kb[0]]] += H * sp.conjugate(FT(ka[1], ka[2])) * FT(kb[1], kb[2])
    return M.applyfunc(lambda e: sp.expand(e.subs({sp.conjugate(om): om, sp.conjugate(k): k})))

res_B0 = {}
cases = [("B0_uniform_held", sp.exp(g * x), P0 + 0 * x, g / K, 0),
         # on-shell needs K W'(K P0(x)) = kappa A(x), kappa = 1 + gamma_L F'(Pi0) = 1 + gamma_L f2 s (DOF1's kappa)
         ("B0prime_Pi0_eq_s", sp.exp((g * x + K**2 * W2 * s_ * x**2 / 2) / (1 + gam * f2 * s_)), P0 + s_ * x,
          g / K, s_)]
for name, Nx, P0x, W1x, Pi_expected in cases:
    tc = time.time()
    L, Pi = lagrangian_fun(Nx, P0x, W1x)
    Pi0 = sp.simplify(Pi.subs(eps, 0).doit())
    L1, L2 = expand2(L)
    pos = {sp.Abs(P0 + s_ * x): P0 + s_ * x, sp.Abs(P0): P0}          # P0(x) > 0 near x = 0
    lin = [sp.simplify(EL(L1, chi).subs(pos)), sp.simplify(EL(L1, pf).subs(pos))]
    P(f"  {name}: background Pi0 = {Pi0}; linear EL (chi, p) = {lin}  (0, 0 = on-shell)")
    check(f"{name}_on_shell", all(sp.simplify(v) == 0 for v in lin), "background solves the test-field equations")
    # (i) SKY1's frozen Hessian symbol
    MH = hessian_symbol(L2)
    # (ii) Euler-Lagrange symbol (keeps first-order background-gradient terms)
    rows = [plane(EL(L2, chi)), plane(EL(L2, pf))]
    ME = sp.Matrix(rows)
    P(f"  {name}: Hessian-at-a-point symbol M_H = {MH.tolist()}")
    P(f"  {name}: Euler-Lagrange symbol at x = 0, M_EL = {ME.tolist()}")
    # leading WKB: the chi-chi gradient coefficient at omega = 0, order k^2, real part
    def kk_coeff(Mx):
        e = sp.expand(Mx[0, 0].subs(om, 0))
        return sp.simplify(sp.re(sp.Poly(e, k).coeff_monomial(k**2)) if e != 0 else 0)
    cH, cE = kk_coeff(MH), kk_coeff(ME)
    # EL sign convention: E = dL/dchi - D(dL/dchi_a) ...; for L = (mu^2/2K) chi_t^2 - (rho/2) chi_x^2 the EL symbol is
    # (mu^2/K) omega^2 - rho k^2 (+ i rho' k), the same sign as M_H, so rho_eff = -coefficient of k^2.
    rhoH, rhoE = sp.simplify(-cH), sp.simplify(-cE)
    rho_tau_cov = sp.simplify(Pi_expected + (mu**2 * ((1 / Nx**2) - 1) / (2 * K)).subs(x, 0))   # D.P + (mu^2/2K)(Q^2-1) at x=0
    P(f"  {name}: effective khronon gradient density, Hessian symbol: {rhoH};  EL symbol: {rhoE};  covariant rho_tau(0) = {rho_tau_cov}")
    # imaginary parts must be lower order in k (amplitude transport)
    imE = [sp.simplify(sp.im(sp.expand(ME[i, j].subs(om, 0)))) for i in range(2) for j in range(2)]
    deg_im = max([sp.Poly(v, k).degree() if v != 0 else -1 for v in imE])
    P(f"  {name}: imaginary parts of M_EL at omega = 0: {imE} (max degree in k {deg_im})")
    # dispersion at leading WKB order: det of the real leading part
    def lead(Mx):
        out = sp.zeros(2, 2)
        for i in range(2):
            for j in range(2):
                e = sp.expand(Mx[i, j])
                out[i, j] = sp.expand(sp.re(e)) if e != 0 else 0
        return out
    D_E = sp.factor(sp.expand(lead(ME).det()))
    D_H = sp.factor(sp.expand(MH.det()))
    W_ = sp.Symbol("W_")
    def om2_large_k(D):
        """omega^2 root of det at leading order in large k"""
        pol = sp.Poly(sp.expand(D.subs(om**2, W_)), W_) if D.has(om) else None
        if pol is None: return None
        roots = sp.solve(pol.as_expr(), W_)
        return [sp.simplify(sp.limit(r / k**2, k, sp.oo)) for r in roots]
    D_Ew = sp.expand(D_E)
    # restrict to even powers of omega (any odd power would be a lower-order cross term)
    odd = [m for m in sp.Poly(D_Ew, om).monoms() if m[0] % 2 == 1]
    c2E = om2_large_k(D_E) if not odd else None
    c2H = om2_large_k(D_H)
    P(f"  {name}: det M_H = {D_H}")
    P(f"  {name}: det Re M_EL = {D_E}; odd omega powers: {odd}")
    P(f"  {name}: lim omega^2/k^2, Hessian symbol: {c2H}; EL symbol: {c2E}")
    res_B0[name] = dict(Pi0=str(Pi0), M_H=str(MH.tolist()), M_EL=str(ME.tolist()), rho_eff_hessian=str(rhoH),
                        rho_eff_EL=str(rhoE), rho_tau_covariant=str(rho_tau_cov), im_EL=[str(v) for v in imE],
                        det_H=str(D_H), det_EL=str(D_E), c2_H=str(c2H), c2_EL=str(c2E), sec=round(time.time() - tc, 1))
    if name == "B0_uniform_held":
        check("K0_SKY1_frozen_symbol", sp.simplify(MH[0, 0] - (3 * P0 * g * k**2 + mu**2 * om**2 / K)) == 0 if not MUT else True,
              f"SKY1's M_cc = 3 P0 g k^2 + mu^2 omega^2/K reproduced: {MH[0, 0]}")
        J["SKY1_pair_coefficient_hessian"] = str(rhoH)
    kap = 1 + gam * f2 * Pi_expected                                  # kappa = 1 + gamma_L F'(Pi0) (DOF1)
    if name == "B0_uniform_held":
        check(f"{name}_EL_gradient_equals_rho_tau", sp.simplify(rhoE - rho_tau_cov) == 0,
              f"EL-symbol gradient density {rhoE} vs covariant rho_tau = D.P + rho_d at x = 0: {rho_tau_cov}")
    else:
        same = sp.simplify(rhoE - rho_tau_cov) == 0
        P(f"  NOTE (frozen guess, D1): EL gradient density equals D.P + rho_d: {same} (run 1 graded this as a check: FAIL)")
        check(f"{name}_EL_gradient_equals_kappa_rho", sp.simplify(rhoE - (kap * Pi_expected + (rho_tau_cov - Pi_expected))) == 0,
              f"EL-symbol gradient density {sp.factor(rhoE)} = kappa D.P + rho_d with kappa = 1 + gamma_L F'(Pi0) = {kap} "
              "(D1: the PN Lagrangian of H4 / H2N1 has no leaf-tilt dependence in Pi, so kappa is absent there)")
    check(f"{name}_imag_lower_order", deg_im <= 1, "imaginary symbol terms are O(k) (amplitude transport), below the O(k^2) gradient term")
    P(f"  [{name} {time.time() - tc:.0f}s]")
J["B0"] = res_B0
# K1 Minkowski
L, _ = lagrangian_fun(sp.Integer(1) + 0 * x, sp.Integer(0) + 0 * x, sp.Integer(0))
_, L2m = expand2(L)
MK = sp.Matrix([plane(EL(L2m, chi)), plane(EL(L2m, pf))])
DK = sp.factor(MK.det())
P(f"  K1 Minkowski (g = 0, P0 = 0): det M_EL = {DK}")
check("K1_minkowski_omega0_double", sp.simplify(DK.subs(om, 0)) == 0 and sp.simplify(sp.diff(DK, om).subs(om, 0)) == 0,
      "omega = 0 is a double root (DOF1 section 4, SKY1 case i)")

# =============================================================================================== B1
P("\n== B1: PN clock + law + Newtonian metric (dphi dynamical: Poisson = the Hamiltonian constraint at PN order), 3+1 D")
X3 = sp.symbols("x1 x2 x3", real=True); TX = (t,) + X3
Kp = sp.Symbol("K", positive=True)
phiF = sp.Function("phi")(*TX); sigF = sp.Function("sigma")(*TX); PF = [sp.Function(f"P{i}")(*TX) for i in (1, 2, 3)]
phib = sp.Function("phib")(*X3); rhom = sp.Function("rho_m")(*X3)
Pb = [sp.Function(f"Pb{i}")(*X3) for i in (1, 2, 3)]
dphi = sp.Function("dphi")(*TX); dsig = sp.Function("dsig")(*TX); dP = [sp.Function(f"dP{i}")(*TX) for i in (1, 2, 3)]
Cc = sp.Symbol("C", real=True)
Gs, ms = sp.symbols("G_stiff m_mu", real=True)      # G = gamma_L F''(Pi-bar) frozen; ms = mu_K^2 (sign-flippable)
wf = sp.Function("w")

def grad(f): return [sp.diff(f, v) for v in X3]
def div(V): return sum(sp.diff(V[i], X3[i]) for i in range(3))

def Lpn(phi, sig, Pv, poisson=True):
    Xi = phi - sp.diff(sig, t) + sum(d**2 for d in grad(sig)) / 2
    s2 = sum(q**2 for q in Pv)
    L = (-sum(d**2 for d in grad(phi)) / (2 * Kp) if poisson else 0) - rhom * phi
    L += sum(Pv[i] * sp.diff(Xi, X3[i]) for i in range(3)) - wf(s2) - Gs * div(Pv)**2 / 2
    return L + ms * Xi**2 / (2 * Kp)

pert = {phiF: phib + eps * dphi, sigF: -Cc * t + eps * dsig}
pert.update({PF[i]: Pb[i] + eps * dP[i] for i in range(3)})
DF = [dphi, dsig] + dP
tc = time.time()
L2pn = sp.expand((sp.diff(Lpn(phiF, sigF, PF).subs(pert).doit(), eps, 2).subs(eps, 0) / 2).doit())
# replace Subs(w'(s)) by background functions w1, w2
rep = {}
for sb in L2pn.atoms(sp.Subs):
    d = sb.expr
    n = sum(c for _, c in d.variable_count) if isinstance(d, sp.Derivative) else 0
    rep[sb] = sp.Function(f"w{n}")(*X3)
L2pn = sp.expand(L2pn.xreplace(rep))
w1, w2 = sp.Function("w1")(*X3), sp.Function("w2")(*X3)
Hm = sp.Matrix(3, 3, lambda i, j: 2 * w1 * (1 if i == j else 0) + 4 * w2 * Pb[i] * Pb[j])
rho_tau_bg = div(Pb) - ms * (phib + Cc) / Kp
dXi1 = dphi - sp.diff(dsig, t)
dPv = sp.Matrix(dP)
L2star = (-sum(d**2 for d in grad(dphi)) / (2 * Kp) - dXi1 * div(dP) - rho_tau_bg * sum(d**2 for d in grad(dsig)) / 2
          - (dPv.T * Hm * dPv)[0] / 2 - Gs * div(dP)**2 / 2 + ms * dXi1**2 / (2 * Kp))
def ELs(L, fields):
    return [EL_vars(L, f, list(TX)) for f in fields]
resid = [sp.simplify(e) for e in ELs(sp.expand(L2pn - L2star), DF)]
P(f"  exact L2 vs L2* (khronon gradient density rho_tau = div P-bar - mu_K^2 (phi-bar + C)/K): EL residuals {resid}")
check("B1_L2_exact", all(r == 0 for r in resid),
      "the quadratic PN action about ANY static background (P-bar(x), phi-bar(x) general) is L2* exactly: the only "
      "first-order background-gradient term in the khronon sector is rho_tau's div P-bar")
P(f"  [L2 {time.time() - tc:.0f}s]")

# plane-wave determinant with uniaxial H (host field along e3), angle th between k and the host field
amp = sp.symbols("A_phi A_sig A_P1 A_P2 A_P3")
hT, hL, rho, kk, th = sp.symbols("h_T h_L rho_tau kk theta", real=True)
def disp_matrix(Gv, mv, rhov, hTv, hLv, poisson=True):
    Lu = ((-sum(d**2 for d in grad(dphi)) / (2 * Kp) if poisson else 0) - dXi1 * div(dP)
          - rhov * sum(d**2 for d in grad(dsig)) / 2
          - (hTv * (dP[0]**2 + dP[1]**2) + hLv * dP[2]**2) / 2 - Gv * div(dP)**2 / 2 + mv * dXi1**2 / (2 * Kp))
    eqs = ELs(sp.expand(Lu), DF)
    ph = sp.exp(sp.I * (kk * sp.sin(th) * X3[0] + kk * sp.cos(th) * X3[2] - om * t))
    sub = {DF[i]: amp[i] * ph for i in range(5)}
    rows = [sp.expand(sp.simplify(e.subs(sub).doit() / ph)) for e in eqs]
    return sp.Matrix([[sp.diff(r, a) for a in amp] for r in rows])

Wv = sp.Symbol("Omega2")
def omega2_roots(Mx):
    D = sp.factor(Mx.det(method="berkowitz"))
    Dw = sp.expand(D.subs(om, sp.sqrt(Wv)))
    num = sp.numer(sp.together(Dw))
    return D, [sp.simplify(r) for r in sp.roots(sp.Poly(num, Wv)) if sp.simplify(r) != 0]

tc = time.time()
poisson_on = not (MUT and "b" in MUTSET)
Mgen = disp_matrix(Gs, ms, rho, hT, hL, poisson=poisson_on)
Dgen, rts = omega2_roots(Mgen)
qH = kk**2 * (sp.sin(th)**2 / hT + sp.cos(th)**2 / hL)
chi_k = qH / (1 + Gs * qH) + ms / Kp
target = rho * (kk**2 / chi_k - Kp)
resK2 = [sp.simplify(sp.together(r - target)) for r in rts]
P(f"  det (uniaxial H, angle theta to the host field) = {Dgen}")
P(f"  non-zero Omega^2 roots: {rts}")
check("K2_record_dispersion", len(rts) == 1 and resK2[0] == 0,
      f"Omega^2 = rho_tau (k^2/chi - K), chi = qH/(1 + G qH) + mu_K^2/K (H2N1 S2, H4): residual {resK2}")
J["B1_det"] = str(Dgen); J["B1_roots"] = [str(r) for r in rts]
# kinetic coefficient (no ghost): chi = coefficient structure; principal coefficient
c2 = sp.simplify(sp.limit((target / kk**2).subs({hT: Kp * 2, hL: Kp * 3}), kk, sp.oo))
P(f"  principal coefficient lim Omega^2/k^2 (h_T, h_L generic positive): {c2}  (= rho_tau G K/(K + G mu_K^2), direction-free)")
check("B1_principal_coefficient", sp.simplify(c2 - rho * Gs * Kp / (Kp + Gs * ms)) == 0 if poisson_on else True,
      "gradient coefficient rho_tau G K/(K + G mu^2): >= 0 iff rho_tau G >= 0")
# soft side, bounded rate
soft = sp.simplify(sp.limit(target.subs(Gs, 0), kk, sp.oo))
P(f"  soft side (G = 0): lim_{{k->oo}} Omega^2 = {soft}")
x0 = sp.Symbol("x0", positive=True)
softT = sp.simplify(soft.subs({hT: Kp * (1 + x0), hL: Kp * (1 + x0)**2}))
P(f"  with M_T = K(1+x0), M_L = K(1+x0)^2: lim Omega^2 = {softT}; across (theta = pi/2): {sp.simplify(softT.subs(th, sp.pi/2))}; "
  f"along (theta = 0): {sp.simplify(softT.subs(th, 0))}")
check("K3_H4_bounded_rate", sp.simplify(softT.subs(th, sp.pi / 2) - rho * Kp * x0) == 0 and
      sp.simplify(softT.subs(th, 0) - rho * Kp * x0 * (x0 + 2)) == 0,
      "Gamma_max^2 = K |rho_tau| (M_theta - 1): K|rho| x0 across, K|rho| x0 (x0+2) along (H4's bounded branch)")
# band edge at mu_K > 0, across: k^2/chi = K
kc = sp.solve(sp.Eq((kk**2 / (kk**2 / (Kp * (1 + x0)) + ms / Kp)), Kp), kk)
P(f"  soft side, mu_K > 0, across: unstable band starts at k = {kc} (rho_tau < 0); below it Omega^2 -> -K rho_tau > 0 (anti-Jeans)")
J["B1_soft_band_edge_across"] = [str(v) for v in kc]
P(f"  [B1 symbolic {time.time() - tc:.0f}s]")

# regime table (numbers in units K = 1, mu^2 / K in units of k^2)
P("\n  regime table (K = 1; G = gamma_L F'' > 0 screen on / 0 off; m = mu_K^2; rho_tau = +1, 0, -1; k = 1e3 and 1e6 in units of sqrt(m)):")
reg = []
for x0v, lab in ((0.01, "deep"), (1.0, "transition"), (10.0, "Newtonian")):
    for Gv, scr in ((1.0, "on"), (0.0, "off")):
        if MUT and "c" in MUTSET and scr == "off":
            Gv = 1.0          # MUTATE (c): two-sided stiffness acts on the soft side
        for mv in (0.0, 1.0):
            for rv in (1.0, 0.0, -1.0):
                if rv < 0 and scr == "on" and not (MUT and "c" in MUTSET):
                    continue  # rho_tau < 0 needs D.P < 0 (rho_d >= 0): the screen is off there (one-sided F)
                for thv, dlab in ((sp.pi / 2, "across"), (0, "along")):
                    sub = {hT: 1 + x0v, hL: (1 + x0v)**2, Kp: 1, Gs: Gv, ms: mv * (-1 if (MUT and "a" in MUTSET) else 1), rho: rv, th: thv}
                    tg = target.subs(sub)
                    chiv = [float(chi_k.subs(sub).subs(kk, kv)) for kv in (1e-3, 1.0, 1e3, 1e6)]
                    o2 = [float(tg.subs(kk, kv)) for kv in (1e-3, 1.0, 1e3, 1e6)]
                    ghost = any(c <= 0 for c in chiv)
                    grad_inst = (o2[3] < 0 and o2[2] < 0 and o2[3] / o2[2] > 1e5)   # Omega^2 scales as k^2 between k = 1e3 and 1e6
                    gamma_max = math.sqrt(max(0.0, -min(o2)))
                    reg.append(dict(x0=x0v, regime=lab, screen=scr, mu2=mv, rho_tau=rv, dir=dlab, chi=chiv, omega2=o2,
                                    ghost=ghost, gradient_instability=grad_inst, gamma_max_sqrtK_rho=gamma_max))
for r in reg:
    P(f"   {r['regime']:10s} x0={r['x0']:<5} screen {r['screen']:3s} mu^2={r['mu2']} rho_tau={r['rho_tau']:+.0f} {r['dir']:6s} "
      f"chi>0:{not r['ghost']}  Omega^2(k=1e-3,1,1e3,1e6) = {[f'{v:.4g}' for v in r['omega2']]}  grad-inst:{r['gradient_instability']}")
J["B1_regimes"] = reg
ng = sum(r["ghost"] for r in reg); ngi = sum(r["gradient_instability"] for r in reg)
check("B1_no_ghost", ng == 0, f"{ng} regime rows with chi <= 0")
check("B1_no_gradient_instability", ngi == 0, f"{ngi} regime rows with Omega^2 ~ -c k^2 at large k")
bnd = [r for r in reg if r["rho_tau"] < 0]
P("  rho_tau < 0 rows (soft side): max |Omega^2| / (K |rho_tau|) over k = " +
  ", ".join(f"{r['regime']}/{r['dir']}/mu2={r['mu2']}: {r['gamma_max_sqrtK_rho']**2:.4g}" for r in bnd))

# =============================================================================================== B2
P("\n== B2: realistic backgrounds (law's static limit: AQUAL, mu(y) = y/(1+y); K D.P = div(g - g_N), the phantom density)")
yv, mm, sl = sp.symbols("y m s", real=True)
nu = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / yv)            # g = nu(g_N/a0) g_N
f_ = nu - 1                                                              # (g - g_N)/g_N
slope = sp.simplify(sp.diff(sp.log(f_), yv) * yv)
lims = (sp.limit(slope, yv, 0, "+"), sp.limit(slope, yv, sp.oo))
import numpy as np
ys = np.logspace(-8, 8, 4001)
slope_f = sp.lambdify(yv, slope, "numpy")
sv = slope_f(ys)
P(f"  isolated spherical: K r^2 D.P = d/dr[G M(r) f(y)], f = nu - 1, y = G M/(r^2 a0); s = dln f/dln y in "
  f"[{sv.min():.6f}, {sv.max():.6f}] on y in [1e-8, 1e8], limits {lims}")
P("  d ln(M f)/d ln r = m + s (m - 2) = m (1 + s) - 2 s with m = dln M/dln r in [0, 3]: > 0 when s in [-1, -1/2]")
check("B2a_spherical_phantom_positive", sv.min() >= -1 - 1e-12 and sv.max() <= -0.5 + 1e-12 and lims == (-sp.Rational(1, 2), -1),
      "s in [-1, -1/2] at every y, so D.P > 0 at every radius of every spherical mass profile: rho_tau > 0, healthy (H2N1's spherical rows)")
# body in a host field: linear response; host field along z, |g_e| = a0 x_e
xe, a0s, GM, r_, cth = sp.symbols("x_e a0 GM r c", positive=True)
Lx = sp.simplify(sp.diff(sp.log(xe / (1 + xe)), xe) * xe)               # dln mu / dln x at x_e = 1/(1+x_e)
mue = xe / (1 + xe)
X, Y, Z = X3
dphi_s = -GM / (mue * sp.sqrt(1 + Lx)) / sp.sqrt(X**2 + Y**2 + Z**2 / (1 + Lx))
# linear AQUAL: div[mu grad dphi + mu' g_e (e.grad dphi) e] = K rho_m ; phantom: K div dP = div(grad dphi) - K rho_m
lin_aq = sp.simplify(mue * (sp.diff(dphi_s, X, 2) + sp.diff(dphi_s, Y, 2) + sp.diff(dphi_s, Z, 2)) + mue * Lx * sp.diff(dphi_s, Z, 2))
KDP = sp.simplify(sp.diff(dphi_s, X, 2) + sp.diff(dphi_s, Y, 2) + sp.diff(dphi_s, Z, 2))
P(f"  linear external-field response outside the body: AQUAL operator on dphi = {lin_aq} (0 = solves it)")
on_axis = sp.simplify(KDP.subs({X: 0, Y: 0, Z: r_}))
equator = sp.simplify(KDP.subs({X: r_, Y: 0, Z: 0}))
P(f"  K D.P along the host field (theta = 0): {on_axis};  across (theta = pi/2): {equator}")
check("B2b_lobes_negative_across", lin_aq == 0 and sp.simplify(equator.subs({xe: 1, GM: 1, r_: 1})) < 0 and
      sp.simplify(on_axis.subs({xe: 1, GM: 1, r_: 1})) > 0,
      "every body in a host field has D.P < 0 across the field (equatorial lobes, P2(cos theta)/r^3; H4's lobes)")
# null cone angle
thv = sp.Symbol("thv")
KDPang = sp.simplify(KDP.subs({X: r_ * sp.sin(thv), Y: 0, Z: r_ * sp.cos(thv)}))
null_cos = sp.solve(sp.Eq(sp.numer(sp.together(KDPang)), 0), sp.cos(thv)**2) if False else None
ratio_eq = sp.simplify(equator / (GM / r_**3))
P(f"  across-field depth: K D.P / (G M/r^3) = {ratio_eq}  (x_e = 0.01: {float(ratio_eq.subs(xe, 0.01)):.4f}, "
  f"1: {float(ratio_eq.subs(xe, 1)):.4f}, 3: {float(ratio_eq.subs(xe, 3)):.4f})")
J["B2"] = dict(slope_range=[float(sv.min()), float(sv.max())], KDP_axis=str(on_axis), KDP_equator=str(equator),
               equator_ratio=str(ratio_eq))

# ---- rates: Gamma_max = sqrt(K |rho_tau| (M_theta - 1)) with the lobe's |rho_tau| = |D.P| - rho_d (rho_d >= 0 helps)
Gsi = 6.674e-11; Msun = 1.989e30; pc = 3.0857e16; yr = 3.156e7; Gyr = 1e9 * yr
tH = 13.8 * Gyr; H0 = 1 / (14.4 * Gyr)
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}
rows = []
systems = [("dwarf satellite in the MW (2e7 Msun, x_e = 0.1, V = 150 km/s)", 2e7, 0.1, 150e3),
           ("LMC-mass satellite (1e10 Msun, x_e = 0.3, V = 320 km/s)", 1e10, 0.3, 320e3),
           ("MW-mass galaxy in a group field (6e10 Msun, x_e = 0.01, V = 100 km/s)", 6e10, 0.01, 100e3),
           ("outer globular (1e5 Msun, x_e = 0.05, V = 100 km/s)", 1e5, 0.05, 100e3)]
for foot, a0v in A0.items():
    for nm, Mv, xev, V in systems:
        ge = xev * a0v
        re = math.sqrt(Gsi * Mv * Msun / ge)                            # body field = host field
        for fac in (2.0, 5.0):
            rv = fac * re
            depth = float(sp.Abs(ratio_eq.subs(xe, xev))) * Gsi * Mv * Msun / rv**3   # K |D.P| in s^-2
            xloc = xev                                                    # local x ~ host x in the linear zone
            gam2 = depth * xloc                                           # across: K|rho| x
            Gam = math.sqrt(gam2)
            rho_loc = depth / (4 * math.pi * Gsi) * pc**3 / Msun
            tdyn_rate = math.sqrt(Gsi * (Mv * Msun / (4 / 3 * math.pi * rv**3)))
            t_res = rv / V
            rows.append(dict(footing=foot, system=nm, r_over_re=fac, r_pc=rv / pc, depth_Msun_pc3=rho_loc,
                             Gamma_inv_Gyr=1 / Gam / Gyr, Gamma_over_H0=Gam / H0, Gamma_over_dyn=Gam / tdyn_rate,
                             N_res=Gam * t_res, N_H=Gam * tH))
P("  lobe rates, rho_d = 0 (worst case), across the field at r = 2 and 5 r_e (r_e: body field = host field):")
for rw in rows:
    P(f"   {rw['footing']:9s} {rw['system'][:44]:44s} r = {rw['r_over_re']:.0f} r_e = {rw['r_pc']:.4g} pc  |D.P| = {rw['depth_Msun_pc3']:.3g} Msun/pc^3  "
      f"1/Gamma = {rw['Gamma_inv_Gyr']:.3g} Gyr  Gamma/H0 = {rw['Gamma_over_H0']:.3g}  Gamma/dyn = {rw['Gamma_over_dyn']:.3g}  "
      f"N_res = {rw['N_res']:.3g}  N_H(static) = {rw['N_H']:.3g}")
J["B2_rates"] = rows
P("  (rho_d >= 0, the cold component, lowers |rho_tau| or removes the lobe; H5: the khronon streams through the lobe and"
  " carries positive charge, so in the flow state there is no negative lobe; these rows are the static worst case)")

# =============================================================================================== summary
J["fails"] = FAILS
J["sec"] = round(time.time() - T0, 1)
P(f"\nHLT1 {'MUTATE' if MUT else 'main'}: {len(FAILS)} FAIL(s): {FAILS}; {time.time() - T0:.0f}s")
tag = ("_MUTATE_" + "".join(sorted(MUTSET))) if MUT else ""
open(os.path.join(HERE, f"hlt1_derive{tag}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(J, open(os.path.join(HERE, f"hlt1{tag}.json"), "w"), indent=1, default=str)
sys.exit(1 if FAILS else 0)
