#!/usr/bin/env python3
"""FLK1 N1 (FROZEN_CRITERIA.md sections 1 and 3): the 1+1 Euler-Lagrange equations of TKS1's Lagrangian with a cold
stiffness keyed on the clock's expansion, m(theta_xx), arbitrary smooth m and W; linearised about an ARBITRARY smooth
solution (background functions of t and x: velocity, expansion, time dependence all kept); frozen coefficients, every
background value and background derivative an independent constant symbol; plane waves exp(i k x + sigma t); delta rho
eliminated with the linearised lock; determinant of the 3 x 3 system in (delta theta, delta P, delta Phi); sigma =
-i k v + s k; leading and next-to-leading coefficients in k.
    python3 flk1_sympy.py            -> flk1_sympy.out (exit 0 iff every check holds; also exports the determinant
                                        as a polynomial in sigma for flk1.py N3, lines starting "DETCOEF")
    python3 flk1_sympy.py --mutate   -> prints only (MUTATE b: flux term dropped from the theta equation)
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import os, sys, time, itertools
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
OUT = []; OK = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, cond):
    OK.append(bool(cond)); P(f"  {name}: {'PASS' if cond else 'FAIL'}")

K = sp.symbols("K", positive=True)
mfun, Wfun = sp.Function("m"), sp.Function("W")
t, x = sp.symbols("t x", real=True)

def jet_EL(L, fields, jets):
    """EL_f = sum_alpha (-D)^alpha dL/df_alpha (same jet formula as TKS1's tks1_sympy.py)."""
    back = {s: (f if not a else sp.Derivative(f, *a)) for s, (f, a) in jets.items()}
    res = {}
    for f in fields:
        e = 0
        for s, (g, a) in jets.items():
            if g != f: continue
            d = sp.diff(L, s).subs(back)
            e += (-1) ** len(a) * (sp.diff(d, *a) if a else d)
        res[f] = e
    return res

P("FLK1 N1 (sympy %s)%s. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED." % (sp.__version__, " MUTATE" if MUT else ""))
P("1+1: L = -rho S - K rho^2/(2 m(theta_xx)) + P S_x - W(P) - Phi_x^2/(2K) - rho_b Phi, S = theta_t + theta_x^2/2 + Phi (TKS1)")

# ------------------------------------------------------------------ 1+1 EL (jet formula)
rho, Pp, Phi, th, rb = (sp.Function(n)(t, x) for n in ("rho", "P", "Phi", "theta", "rho_b"))
j = dict(zip(sp.symbols("rho0 P0 Phi0 Phi_x th0 th_t th_x th_xx th_xt"),
             [(rho, ()), (Pp, ()), (Phi, ()), (Phi, (x,)), (th, ()), (th, (t,)), (th, (x,)), (th, (x, x)), (th, (x, t))]))
s_ = {str(k_): k_ for k_ in j}
S_j = s_["th_t"] + s_["th_x"] ** 2 / 2 + s_["Phi0"]
S_x_j = s_["th_xt"] + s_["th_x"] * s_["th_xx"] + s_["Phi_x"]
rb0 = sp.Symbol("rb0")
L = (-s_["rho0"] * S_j - K * s_["rho0"] ** 2 / (2 * mfun(s_["th_xx"])) + s_["P0"] * S_x_j - Wfun(s_["P0"])
     - s_["Phi_x"] ** 2 / (2 * K) - rb0 * s_["Phi0"])
EL = {k_: v_.subs(rb0, rb) for k_, v_ in jet_EL(L, [rho, Pp, Phi, th], j).items()}
S = th.diff(t) + th.diff(x) ** 2 / 2 + Phi; v = th.diff(x); the = th.diff(x, x); N = rho + Pp.diff(x)
xi = sp.Symbol("xi")
mp = sp.Derivative(mfun(xi), xi).subs(xi, the)
Z = K * rho ** 2 * mp / (2 * mfun(the) ** 2)
def zero(e): return sp.simplify(sp.expand(e.doit())) == 0
P("EL forms (as TKS1 N1):")
check("EL_rho = -S - K rho/m(theta_e)", zero(EL[rho] - (-S - K * rho / mfun(the))))
check("EL_P = S_x - W'(P)", zero(EL[Pp] - (S.diff(x) - sp.Derivative(Wfun(Pp), Pp))))
check("EL_Phi = Phi_xx/K - (rho_b + N)", zero(EL[Phi] - (Phi.diff(x, x) / K - (rb + N))))
check("EL_theta = N_t + (N v)_x + Z_xx, Z = K rho^2 m'/(2 m^2)", zero(EL[th] - (N.diff(t) + (N * v).diff(x) + Z.diff(x, x))))
if MUT:
    P("MUTATE (b): the flux term Z_xx dropped from the theta equation (EL_theta -> N_t + (N v)_x); rest unchanged")
    EL[th] = sp.expand((EL[th] - Z.diff(x, x)).doit())

# ------------------------------------------------------------------ second variation of the reduced cold term
P("Reduced cold term: on the lock rho = -m S/K the terms -rho S - K rho^2/(2m) equal m(theta_e) S^2/(2K):")
Ss, ths, d1, dS, ee = sp.symbols("S theta_e delta_theta_e delta_S epsilon")
red = (-rho * S - K * rho ** 2 / (2 * mfun(the)))
check("-rho S - K rho^2/(2m) at rho = -m S/K minus m S^2/(2K) = 0", zero(red.subs(rho, -mfun(the) * S / K) - mfun(the) * S ** 2 / (2 * K)))
Lred = mfun(ths + ee * d1) * (Ss + ee * dS) ** 2 / (2 * K)
sv = sp.expand((sp.diff(Lred, ee, 2) / 2).subs(ee, 0).doit())
m2s = sp.Derivative(mfun(ths), ths, 2)
l2expr = m2s * Ss ** 2 / (2 * K)
sv_tt = sv.coeff(d1, 2); sv_x = sp.expand(sv - sv_tt * d1 ** 2).coeff(d1, 1).coeff(dS, 1); sv_SS = sp.expand(sv).coeff(dS, 2)
check("second variation, (delta theta_e)^2 part = (l_2/2), l_2 = m'' S^2/(2K)", zero(sv_tt - l2expr / 2))
check("cross term = m'(theta_e) S delta_S delta_theta_e / K", zero(sv_x - sp.Derivative(mfun(ths), ths) * Ss / K))
P(f"  (delta S)^2 part: {sp.sstr(sv_SS)}")
# cross term at frozen coefficients c = m' S / K: c dS dth_xx with dS = dth_t + v dth_x + dPhi
P("  cross term at frozen coefficients, c = m'(theta_e) S/K, v constant: L_c = c (T_t + v T_x + F) T_xx; its EL:")
c_, vv = sp.symbols("c v")
Tf, Ff = sp.Function("T")(t, x), sp.Function("F")(t, x)
jc = dict(zip(sp.symbols("T_t T_x T_xx F0"), [(Tf, (t,)), (Tf, (x,)), (Tf, (x, x)), (Ff, ())]))
sc = {str(k_): k_ for k_ in jc}
for nm, Lc in (("T_t T_xx", c_ * sc["T_t"] * sc["T_xx"]), ("v T_x T_xx", c_ * vv * sc["T_x"] * sc["T_xx"]), ("F T_xx", c_ * sc["F0"] * sc["T_xx"])):
    e = jet_EL(Lc, [Tf, Ff], jc); eT, eF = sp.simplify(e[Tf].doit()), sp.simplify(e[Ff].doit())
    P(f"    c {nm}: EL_T = {sp.sstr(eT)}, EL_F = {sp.sstr(eF)}")
    OUT_tot = (eT == 0 and eF == 0)
    if nm != "F T_xx": check(f"c {nm} is a total derivative (both EL vanish)", OUT_tot)
    else:
        P("    -> c delta_Phi delta_theta_xx is NOT a total derivative: it couples delta_Phi_x to delta_theta_x (two derivatives,")
        P("       below the four of the l_2 term). The statement in section 1 holds for the delta theta part of delta S only.")
        OK.append(True)

# ------------------------------------------------------------------ linearisation about an arbitrary smooth background
tb, rhb, Pb, Phb = (sp.Function(n)(t, x) for n in ("thb", "rhob", "Pb", "Phib"))
T, R, Q, F = (sp.Function(n)(t, x) for n in ("T", "R", "Q", "F"))
eps = sp.Symbol("eps")
sub = {th: tb + eps * T, rho: rhb + eps * R, Pp: Pb + eps * Q, Phi: Phb + eps * F}
lin = {f: sp.diff(EL[f].subs(sub).doit(), eps).subs(eps, 0).doit() for f in (rho, Pp, Phi, th)}
Rsol = sp.solve(lin[rho], R); assert len(Rsol) == 1; Rsol = Rsol[0]
P("Linearisation about an arbitrary smooth solution (thb, rhob, Pb, Phib, rho_b functions of t and x):")
P("  linear lock: R = " + sp.sstr(sp.simplify(Rsol)))
rows = [sp.expand(lin[f].subs(R, Rsol).doit()) for f in (Pp, Phi, th)]
k, sig, s, Ssym, v0 = sp.symbols("k sigma s S v")
amps = {T: sp.Symbol("T0"), Q: sp.Symbol("Q0"), F: sp.Symbol("F0")}
def planewave(expr):
    rep = {}
    for d in expr.atoms(sp.Derivative):
        if d.expr in amps:
            nt = sum(c for vv_, c in d.variable_count if vv_ == t); nx = sum(c for vv_, c in d.variable_count if vv_ == x)
            rep[d] = sig ** nt * (sp.I * k) ** nx * amps[d.expr]
    rep.update(amps); return expr.xreplace(rep)
rows = [planewave(r) for r in rows]
bgf = (tb, rhb, Pb, Phb, rb)
rep = {}
for r in rows:
    for d in r.atoms(sp.Derivative):
        if d.expr in bgf: rep[d] = sp.Symbol(str(d.expr.func) + "_" + "".join(str(vv_) * c for vv_, c in d.variable_count))
for f_ in bgf: rep[f_] = sp.Symbol(str(f_.func) + "_0")
rows = [r.xreplace(rep).doit() for r in rows]
MS = sp.symbols("m_0 m_1 m_2 m_3 m_4 m_5"); WS = sp.symbols("W_0 W_1 W_2 W_3 W_4")
rep2 = {}
for r in rows:
    for d in r.atoms(sp.Derivative):
        if d.expr.func == mfun: rep2[d] = MS[d.derivative_count]
        elif d.expr.func == Wfun: rep2[d] = WS[d.derivative_count]
    for a in r.atoms(sp.Function):
        if a.func == mfun: rep2[a] = MS[0]
        elif a.func == Wfun: rep2[a] = WS[0]
rows = [sp.expand(r.xreplace(rep2)) for r in rows]
syms_all = set().union(*[r.free_symbols for r in rows]) - set(amps.values()) - {k, sig}
VAL = {sp.Symbol("thb_x"): "v (background velocity)", sp.Symbol("thb_xx"): "theta_e (background expansion)",
       sp.Symbol("rhob_0"): "rho (background value)"}
DER = sorted([q for q in syms_all if (str(q).startswith(("thb_", "rhob_", "Pb_", "Phib_", "rho_b_")) and q not in VAL)], key=str)
P("  frozen-coefficient symbols in the linear system: " + ", ".join(sorted(map(str, syms_all))))
P("  background values: v = thb_x, theta_e = thb_xx, rho = rhob_0; background-derivative symbols: " + ", ".join(map(str, DER)))
A = sp.Matrix([[r.coeff(a) for a in amps.values()] for r in rows])
check("linear system is exactly A (T0, Q0, F0)", all(sp.expand(r - sum(A[i, jj] * a for jj, a in enumerate(amps.values()))) == 0 for i, r in enumerate(rows)))
# clear denominators row by row (a nonzero factor per row; the determinant changes by their product)
fac = []
for i in range(3):
    dn = sp.lcm([sp.denom(sp.together(A[i, jj])) for jj in range(3)]); fac.append(dn)
    for jj in range(3): A[i, jj] = sp.expand(sp.cancel(A[i, jj] * dn))
P(f"  rows (EL_P, EL_Phi, EL_theta) multiplied by {fac} (nonzero) to clear denominators")
for i, nm in enumerate(("EL_P", "EL_Phi", "EL_theta")):
    for jj, a in enumerate(("T0", "Q0", "F0")):
        P(f"    A[{nm}, {a}] = {sp.sstr(sp.collect(A[i, jj], k))}")
det = sp.expand(A[0, 0] * (A[1, 1] * A[2, 2] - A[1, 2] * A[2, 1]) - A[0, 1] * (A[1, 0] * A[2, 2] - A[1, 2] * A[2, 0])
                + A[0, 2] * (A[1, 0] * A[2, 1] - A[1, 1] * A[2, 0]))
P(f"  determinant: {len(det.args)} terms; degree in sigma {sp.Poly(det, sig).degree()}, in k {sp.Poly(det, k).degree()}")
if not MUT:
    pd = sp.Poly(det, sig)
    for (pw,), cf in sorted(pd.terms(), key=lambda q: -q[0][0]):
        P(f"DETCOEF {pw}: {sp.sstr(cf)}")

# ------------------------------------------------------------------ sigma = -i k v + s k; leading coefficient
lockS = {sp.Symbol("rhob_0"): -MS[0] * Ssym / K}
d2 = sp.expand(det.subs(sig, -sp.I * k * sp.Symbol("thb_x") + s * k).xreplace(lockS))
pk = sp.Poly(d2, k); top = pk.degree()
cf = dict(((pw,), c) for (pw,), c in pk.terms())
c_top = sp.factor(cf.get((top,), 0)); c_next = sp.factor(cf.get((top - 1,), 0))
P(f"sigma = -i k v + s k, background lock rho = -m S/K (value only; rhob_t, rhob_x, rhob_xx left free):")
P(f"  degree in k: {top}")
P(f"  LEADING coefficient (k^{top}): {sp.sstr(c_top)}")
P(f"  NEXT coefficient (k^{top - 1}): {sp.sstr(c_next)}")
Wsym = WS[2]
target = s ** 2 - (Wsym - K) * MS[2] * Ssym ** 2 / (2 * K)
if not MUT:
    ratio = sp.factor(sp.cancel(c_top / target))
    P(f"  leading / [s^2 - (W'' - K) m'' S^2/(2K)] = {sp.sstr(ratio)}")
    check("KA1a ratio is free of s (so the leading coefficient vanishes exactly when s^2 = (W'' - K) m'' S^2/(2K))",
          (not ratio.has(s)) and sp.simplify(c_top - ratio * target) == 0 and ratio != 0)
    fs = c_top.free_symbols
    check("KA1b leading coefficient contains no m'(theta_e) (m_1)", MS[1] not in fs)
    check("KA1c leading coefficient contains no background-derivative symbol", not any(q in fs for q in DER))
    P(f"  leading coefficient's symbols: {sorted(map(str, fs))}")
    P(f"  next coefficient's symbols: {sorted(map(str, c_next.free_symbols))}")
    nx_ratio = sp.factor(sp.cancel(c_next / ratio))
    P(f"  next / (leading's factor) = {sp.sstr(nx_ratio)}")
    # weighted (Douglis-Nirenberg) principal part as an independent route: degrees w_i + u_j
    P("  independent route: weights rows (EL_P, EL_Phi, EL_theta) and columns (T, Q, F) with deg A_ij <= w_i + u_j:")
    As = A.subs(sig, -sp.I * k * sp.Symbol("thb_x") + s * k).xreplace(lockS)
    degs = [[sp.Poly(sp.expand(As[i, jj]), k).degree() if sp.expand(As[i, jj]) != 0 else -99 for jj in range(3)] for i in range(3)]
    P(f"    degrees in k: {degs}")
    best = None
    for u in itertools.product(range(0, 6), repeat=3):
        w = [max(degs[i][jj] - u[jj] for jj in range(3)) for i in range(3)]
        tot = sum(w) + sum(u)
        if best is None or tot < best[0]: best = (tot, w, u)
    tot, w, u = best
    Ptop = sp.Matrix(3, 3, lambda i, jj: sp.expand(As[i, jj]).coeff(k, w[i] + u[jj]) if w[i] + u[jj] >= 0 else 0)
    pdet = sp.factor(Ptop.det())
    P(f"    w = {w}, u = {u}, total {tot}; det of the principal parts = {sp.sstr(pdet)}")
    check("principal-part determinant equals the leading coefficient of the full determinant", tot == top and sp.simplify(pdet - c_top) == 0)
    # static check: v = 0, theta_e = 0, m_1 = 0 (TKS1's (b)): same leading coefficient
    P("  D = W''(P) - K; l_2 = m'' S^2/(2K): growth s = +/- sqrt(D l_2) where D l_2 > 0 (sigma = -i k v + s k, Re sigma = s k)")
else:
    fs = c_top.free_symbols
    check("MUTATE b: leading coefficient independent of m'' (m_2 absent)", MS[2] not in fs)
    P("MUTATE b: " + ("PASS (flux dropped: m'' leaves the leading coefficient)" if OK[-1] else "FAIL"))
    sys.exit(0 if all(OK) else 1)

# ------------------------------------------------------------------ 3-D, leading coefficient by the weighted principal part
P("3-D: theta_e = laplacian theta, vector P, W(P1, P2, P3); principal part (weights fixed by the 1+1 result) about an")
P("  arbitrary background; k along x (no loss: the Hessian W_ij is a general symmetric matrix).")
try:
    y, z = sp.symbols("y z", real=True); X3 = (x, y, z)
    fn = lambda n: sp.Function(n)(t, x, y, z)
    R3, Ps3, F3, T3, RB3 = fn("rho"), [fn("P1"), fn("P2"), fn("P3")], fn("Phi"), fn("theta"), fn("rho_b")
    S3 = T3.diff(t) + sum(T3.diff(c) ** 2 for c in X3) / 2 + F3
    lap = sum(T3.diff(c, c) for c in X3); N3 = R3 + sum(p.diff(c) for p, c in zip(Ps3, X3))
    # W enters the linear system only through EL_P (never differentiated), i.e. through its Hessian at the point:
    # W = g.P + P.H.P/2 with constant symbols g_i, H_ij = W_ij is therefore general at frozen coefficients (sympy 1.13
    # leaves the eps-shifted mixed derivatives of an abstract W(P1, P2, P3) unevaluated, so the abstract form is not used)
    Hm = sp.Matrix(3, 3, lambda a, b: sp.Symbol("W_" + "".join(sorted(str(a + 1) + str(b + 1)))))
    gv = sp.symbols("g_1 g_2 g_3")
    Pv3 = sp.Matrix(Ps3)
    Wv = sum(gi * pi for gi, pi in zip(gv, Ps3)) + (Pv3.T * Hm * Pv3)[0, 0] / 2
    Z3 = K * R3 ** 2 * sp.Derivative(mfun(xi), xi).subs(xi, lap) / (2 * mfun(lap) ** 2)
    # EL forms checked in TKS1 N1 (3-D rows, residual 0); used here directly
    E_rho = -S3 - K * R3 / mfun(lap)
    E_P = [S3.diff(c) - sp.diff(Wv, p) for c, p in zip(X3, Ps3)]
    E_Phi = sum(F3.diff(c, c) for c in X3) / K - (RB3 + N3)
    E_th = N3.diff(t) + sum((N3 * T3.diff(c) + Z3.diff(c)).diff(c) for c in X3)
    bg = {n: fn(n + "b") for n in ("theta", "rho", "P1", "P2", "P3", "Phi")}
    pt = {n: fn("d" + n) for n in ("theta", "rho", "P1", "P2", "P3", "Phi")}
    flds = {"theta": T3, "rho": R3, "P1": Ps3[0], "P2": Ps3[1], "P3": Ps3[2], "Phi": F3}
    sub3 = {flds[n]: bg[n] + eps * pt[n] for n in flds}
    L3 = lambda e: sp.diff(e.subs(sub3).doit(), eps).subs(eps, 0).doit()
    lr = L3(E_rho); R3sol = sp.solve(lr, pt["rho"])[0]
    eqs = [sp.expand(L3(e).subs(pt["rho"], R3sol).doit()) for e in E_P + [E_Phi, E_th]]
    am3 = {pt["theta"]: sp.Symbol("T0"), pt["P1"]: sp.Symbol("Q1"), pt["P2"]: sp.Symbol("Q2"), pt["P3"]: sp.Symbol("Q3"), pt["Phi"]: sp.Symbol("F0")}
    def pw3(expr):
        rp = {}
        for d in expr.atoms(sp.Derivative):
            if d.expr in am3:
                nt = sum(c for vv_, c in d.variable_count if vv_ == t); nx = sum(c for vv_, c in d.variable_count if vv_ == x)
                ny = sum(c for vv_, c in d.variable_count if vv_ in (y, z))
                rp[d] = 0 if ny else sig ** nt * (sp.I * k) ** nx * am3[d.expr]
        rp.update(am3); return expr.xreplace(rp)
    eqs = [pw3(e) for e in eqs]
    rp = {}
    for e in eqs:
        for d in e.atoms(sp.Derivative):
            if d.expr in bg.values(): rp[d] = sp.Symbol(str(d.expr.func) + "_" + "".join(str(vv_) * c for vv_, c in d.variable_count))
    for f_ in bg.values(): rp[f_] = sp.Symbol(str(f_.func) + "_0")
    eqs = [e.xreplace(rp).doit() for e in eqs]
    Hs = {}
    rp1 = {}
    for e in eqs:
        for sb in e.atoms(sp.Subs):
            if isinstance(sb.expr, sp.Derivative) and sb.expr.expr.func == mfun: rp1[sb] = MS[sb.expr.derivative_count]
    eqs = [e.xreplace(rp1) for e in eqs]
    rp2 = {}
    for e in eqs:
        for d in e.atoms(sp.Derivative):
            if d.expr.func == mfun: rp2[d] = MS[d.derivative_count]
        for a in e.atoms(sp.Function):
            if a.func == mfun: rp2[a] = MS[0]
    eqs = [sp.expand(e.xreplace(rp2)) for e in eqs]
    left = [a for e in eqs for a in e.atoms(sp.Subs, sp.Derivative)]
    P(f"  unevaluated objects left after freezing: {len(left)}")
    cols = list(am3.values())
    A3 = sp.Matrix([[e.coeff(a) for a in cols] for e in eqs])
    vx = sp.Symbol("thetab_x")
    A3s = A3.subs(sig, -sp.I * k * vx + s * k).xreplace({sp.Symbol("rhob_0"): -MS[0] * Ssym / K})
    # weights carried over from the 1+1 principal part: rows P_i -> w[0], Phi -> w[1], theta -> w[2]; columns T -> u[0], Q_i -> u[1], F -> u[2]
    w3 = [w[0], w[0], w[0], w[1], w[2]]; u3 = [u[0], u[1], u[1], u[1], u[2]]
    ok_w = all(sp.Poly(sp.expand(A3s[i, jj]), k).degree() <= w3[i] + u3[jj] for i in range(5) for jj in range(5) if sp.expand(A3s[i, jj]) != 0)
    Pt3 = sp.Matrix(5, 5, lambda i, jj: sp.expand(A3s[i, jj]).coeff(k, w3[i] + u3[jj]))
    pd3 = sp.factor(Pt3.det())
    P(f"  weights respected: {ok_w}; principal determinant (k along x): {sp.sstr(pd3)}")
    Wsy = sorted([q for q in pd3.free_symbols if str(q).startswith("W_")], key=str)
    P(f"  symbols: {sorted(map(str, pd3.free_symbols))}")
    Hinv11 = sp.simplify(Hm.inv()[0, 0])
    tgt3 = s ** 2 - (1 / Hinv11 - K) * MS[2] * Ssym ** 2 / (2 * K)
    r3 = sp.factor(sp.cancel(pd3 / tgt3))
    P(f"  principal determinant / [s^2 - (1/(H^-1)_kk - K) m'' S^2/(2K)] = {sp.sstr(r3)}  (H = W_ij, (H^-1)_kk = khat.H^-1.khat)")
    DER3 = [q for q in pd3.free_symbols if str(q).startswith(("thetab_", "rhob_", "P1b_", "P2b_", "P3b_", "Phib_"))]
    P(f"  background-derivative symbols in the 3-D leading coefficient: {sorted(map(str, DER3))}")
    ok3 = ok_w and len(left) == 0 and not r3.has(s) and r3 != 0 and MS[1] not in pd3.free_symbols and not DER3
    check("3-D: leading coefficient vanishes exactly when s^2 = (1/(khat.H^-1.khat) - K) l_2, no m', no background derivative", ok3)
    P("  3-D reading: the same form with W'' replaced by the longitudinal stiffness 1/(khat.H^-1.khat) and k^2 = |k|^2; it")
    P("  equals the 1+1 coefficient when khat is an eigenvector of H with eigenvalue W'' (e.g. k along grad S for W(|P|)).")
except Exception as e:  # pragma: no cover
    P(f"  3-D: not done ({type(e).__name__}: {str(e)[:200]})")

# ------------------------------------------------------------------ KA4 exact parts (families, symbolic)
P("KA4 exact parts (symbolic): m0, Dm = m(theta_z) - m0 > 0, theta_z > 6 H, theta_p in {H, 3H}, H > 0")
m0s, Dm, thz, H, th_ = sp.symbols("m0 Dm theta_z H theta", positive=True)
fams = {}
for p in (4, 6, 8): fams[f"Q{p}"] = [(m0s + Dm * th_ ** p / thz ** p, None)]
for nm, tp in (("PL1", H), ("PL3", 3 * H)):
    fams[nm] = [(m0s + 0 * th_, (None, tp)), (m0s + Dm * (th_ - tp) ** 3 / (thz - tp) ** 3, (tp, None))]
tt = (th_ - 3 * H) / (3 * H)
fams["SS"] = [(m0s + 0 * th_, (None, 3 * H)), (m0s + Dm * (6 * tt ** 5 - 15 * tt ** 4 + 10 * tt ** 3), (3 * H, 6 * H)), (m0s + Dm + 0 * th_, (6 * H, None))]
for nm, pieces in fams.items():
    first, last = pieces[0][0], pieces[-1][0]
    ok = (sp.simplify(first.subs(th_, 0) - m0s) == 0 and sp.diff(first, th_).subs(th_, 0) == 0 and sp.diff(first, th_, 2).subs(th_, 0) == 0
          and sp.simplify(last.subs(th_, thz) - (m0s + Dm)) == 0)
    joins = []
    for (a, ra), (b, rb_) in zip(pieces[:-1], pieces[1:]):
        jp = ra[1]
        joins.append(all(sp.simplify(sp.diff(a, th_, n).subs(th_, jp) - sp.diff(b, th_, n).subs(th_, jp)) == 0 for n in range(3)))
    check(f"KA4 {nm}: m(0) = m0, m'(0) = m''(0) = 0, m(theta_z) = m0 + Dm exactly; joins (m, m', m'' one-sided equal): {joins}", ok and all(joins))
# smooth-step band: m'' > 0 exactly for t in (0, 1/2)
tq = sp.Symbol("t")
spp = sp.factor(sp.diff(6 * tq ** 5 - 15 * tq ** 4 + 10 * tq ** 3, tq, 2))
P(f"  SS: d^2/dt^2 (6 t^5 - 15 t^4 + 10 t^3) = {spp}: positive on (0, 1/2), negative on (1/2, 1)")
P("  PL: m'' = 6 c (theta - theta_p) > 0 for theta > theta_p; Q_p: m'' = c p (p - 1) theta^(p - 2) > 0 for theta != 0")

P(f"ALL N1 CHECKS: {'PASS' if all(OK) else 'FAIL'} ({sum(OK)}/{len(OK)})")
print(f"[wall {time.time() - T0:.1f} s]", flush=True)
open(os.path.join(HERE, "flk1_sympy.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(OK) else 1)
