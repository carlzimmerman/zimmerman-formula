#!/usr/bin/env python3
"""EGR1 N1 (FROZEN_CRITERIA.md sections 1 and 3): the 1+1 Euler-Lagrange equations of
L_reg = L_TKS1 - (1/2) c(P) theta_xxx^2 (constant c = the special case c' = 0), general smooth m(theta_e), W(P), c(P);
KA1a (inert on theta = alpha + beta x + gamma x^2/2), KA1b (charge law, sign included), KA1c (c(0) = 0: linearised
about P = 0 and uniform expansion equals c = 0), KA2 (static uniform frozen background: determinant = factor x
(sigma^2 A + N_eff J)), KA3 (arbitrary moving background, every background derivative its own symbol: leading
behaviour for W'' > K with sigma = omega k^2, and for W'' = K with sigma = -i k v + s k), the next-to-leading
coefficient in case (a), and the part of the action quadratic in the clock's perturbation.
    python3 egr1_sympy.py   -> egr1_sympy.out (exit 0 iff every check holds; exports the determinant as a polynomial
                               in sigma for egr1.py, lines starting "DETCOEF")
Code copied (not imported) from FLK1's flk1_sympy.py: jet_EL, the linearisation / plane-wave / freezing steps, the
row clearing and the determinant; extended by the regulator and by c(P)'s derivatives as symbols c_0, c_1, ...
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import os, sys, time
if os.environ.get("PYTHONHASHSEED") != "0":            # sympy's printed term order follows string hashing: fix it so re-runs are byte-identical
    os.execve(sys.executable, [sys.executable] + sys.argv, dict(os.environ, PYTHONHASHSEED="0"))
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []; OK = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, cond):
    OK.append(bool(cond)); P(f"  {name}: {'PASS' if cond else 'FAIL'}")

K = sp.symbols("K", positive=True)
mfun, Wfun, cfun = sp.Function("m"), sp.Function("W"), sp.Function("c")
t, x = sp.symbols("t x", real=True)

def jet_EL(L, fields, jets):
    """EL_f = sum_alpha (-D)^alpha dL/df_alpha (copied from flk1_sympy.py)."""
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

P("EGR1 N1 (sympy %s). Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED." % sp.__version__)
P("1+1: L_reg = -rho S - K rho^2/(2 m(theta_xx)) + P S_x - W(P) - Phi_x^2/(2K) - rho_b Phi - (1/2) c(P) theta_xxx^2,")
P("     S = theta_t + theta_x^2/2 + Phi (TKS1's L plus the regulator); constant c = the case c'(P) = 0")

# ------------------------------------------------------------------ EL (jet formula)
rho, Pp, Phi, th, rb = (sp.Function(n)(t, x) for n in ("rho", "P", "Phi", "theta", "rho_b"))
names = "rho0 P0 Phi0 Phi_x th0 th_t th_x th_xx th_xt th_xxx"
j = dict(zip(sp.symbols(names), [(rho, ()), (Pp, ()), (Phi, ()), (Phi, (x,)), (th, ()), (th, (t,)), (th, (x,)), (th, (x, x)),
                                 (th, (x, t)), (th, (x, x, x))]))
s_ = {str(k_): k_ for k_ in j}
S_j = s_["th_t"] + s_["th_x"] ** 2 / 2 + s_["Phi0"]
S_x_j = s_["th_xt"] + s_["th_x"] * s_["th_xx"] + s_["Phi_x"]
rb0 = sp.Symbol("rb0")
L_T = (-s_["rho0"] * S_j - K * s_["rho0"] ** 2 / (2 * mfun(s_["th_xx"])) + s_["P0"] * S_x_j - Wfun(s_["P0"])
       - s_["Phi_x"] ** 2 / (2 * K) - rb0 * s_["Phi0"])
L_R = L_T - cfun(s_["P0"]) * s_["th_xxx"] ** 2 / 2
EL = {k_: v_.subs(rb0, rb) for k_, v_ in jet_EL(L_R, [rho, Pp, Phi, th], j).items()}
EL0 = {k_: v_.subs(rb0, rb) for k_, v_ in jet_EL(L_T, [rho, Pp, Phi, th], j).items()}
S = th.diff(t) + th.diff(x) ** 2 / 2 + Phi; v = th.diff(x); the = th.diff(x, x); N = rho + Pp.diff(x)
xi = sp.Symbol("xi")
mp = sp.Derivative(mfun(xi), xi).subs(xi, the)
cp = sp.Derivative(cfun(xi), xi).subs(xi, Pp)
Z = K * rho ** 2 * mp / (2 * mfun(the) ** 2)
def zero(e): return sp.simplify(sp.expand(e.doit())) == 0
P("EL forms of L_reg:")
check("EL_rho = -S - K rho/m(theta_e)  (unchanged)", zero(EL[rho] - (-S - K * rho / mfun(the))))
check("EL_P = S_x - W'(P) - (1/2) c'(P) theta_xxx^2", zero(EL[Pp] - (S.diff(x) - sp.Derivative(Wfun(Pp), Pp) - cp * th.diff(x, 3) ** 2 / 2)))
check("EL_Phi = Phi_xx/K - (rho_b + N)  (unchanged)", zero(EL[Phi] - (Phi.diff(x, x) / K - (rb + N))))
check("EL_theta = N_t + (N v)_x + Z_xx + d_x^3 (c(P) theta_xxx), Z = K rho^2 m'/(2 m^2)",
      zero(EL[th] - (N.diff(t) + (N * v).diff(x) + Z.diff(x, x) + (cfun(Pp) * th.diff(x, 3)).diff(x, 3))))
P("  added terms: EL_P gains -(1/2) c'(P) theta_xxx^2; EL_theta gains + d_x^3 (c theta_xxx); EL_rho, EL_Phi unchanged.")

# KA1b charge law
P("KA1b charge law: EL_theta = 0 on the lock rho = -m S/K:")
Zlock = sp.simplify(Z.subs(rho, -mfun(the) * S / K))
check("Z on the lock = m'(theta_e) S^2/(2K)", zero(Zlock - mp * S ** 2 / (2 * K)))
claw = -(mp * S ** 2 / (2 * K)).diff(x, 2) - (cfun(Pp) * th.diff(x, 3)).diff(x, 3)
rest = EL[th] - (N.diff(t) + (N * v).diff(x))
check("KA1b N_t + (N v)_x = -d_x d_x[m' S^2/(2K)] - d_x^3 (c theta_xxx)  (EL_theta = 0 solved for N_t + (N v)_x, lock used)",
      zero((-rest).subs(rho, -mfun(the) * S / K) - claw))

# KA1a inert on quadratic theta
P("KA1a theta = alpha(t) + beta(t) x + gamma(t) x^2/2 (rho, P, Phi arbitrary): every added term of every equation:")
al, be, ga = (sp.Function(n)(t) for n in ("alpha", "beta", "gamma"))
thq = al + be * x + ga * x ** 2 / 2
ok1a = True
for f_, nm in ((rho, "rho"), (Pp, "P"), (Phi, "Phi"), (th, "theta")):
    added = sp.expand((EL[f_] - EL0[f_]).subs(th, thq).doit())
    P(f"    EL_{nm} (L_reg) - EL_{nm} (L_TKS1) on the quadratic clock: {sp.simplify(added)}")
    ok1a &= (sp.simplify(added) == 0)
check("KA1a every added term is identically zero", ok1a)

# ------------------------------------------------------------------ linearisation (copied from flk1_sympy.py, extended)
tb, rhb, Pb, Phb = (sp.Function(n)(t, x) for n in ("thb", "rhob", "Pb", "Phib"))
T, R, Q, F = (sp.Function(n)(t, x) for n in ("T", "R", "Q", "F"))
eps = sp.Symbol("eps")
def linearise(ELd, bgsub=None):
    sub = {th: tb + eps * T, rho: rhb + eps * R, Pp: Pb + eps * Q, Phi: Phb + eps * F}
    out = {}
    for f in (rho, Pp, Phi, th):
        e = ELd[f].subs(sub).doit()
        if bgsub: e = e.subs(bgsub).doit()
        out[f] = sp.diff(e, eps).subs(eps, 0).doit()
    return out

# KA1c: c(0) = 0, background P = 0 everywhere and uniform expansion theta = alpha + beta x + gamma x^2/2
P("KA1c c(0) = 0; background P = 0 (all t, x) and theta = alpha(t) + beta(t) x + gamma(t) x^2/2; rho, Phi backgrounds arbitrary:")
ok1c = True
for f_, nm in ((rho, "rho"), (Pp, "P"), (Phi, "Phi"), (th, "theta")):
    out = []
    for ELd in (EL, EL0):
        e = ELd[f_].subs({th: thq + eps * T, rho: rhb + eps * R, Pp: 0 + eps * Q, Phi: Phb + eps * F}).doit()
        e = sp.diff(e, eps).subs(eps, 0).doit()
        out.append(e)
    d = sp.expand((out[0] - out[1]).doit())
    d = d.subs(cfun(0), 0)
    d = sp.simplify(d.doit())
    P(f"    linearised EL_{nm}: (with c) - (c = 0) = {d}")
    ok1c &= (d == 0)
check("KA1c the linearised equations equal those with c = 0", ok1c)
P("  (with c(0) != 0 the theta row would differ by c(0) T_xxxxxx: the check is not empty)")

# full linearisation about an arbitrary smooth background
lin = linearise(EL)
Rsol = sp.solve(lin[rho], R); assert len(Rsol) == 1; Rsol = Rsol[0]
P("Linearisation about an arbitrary smooth solution (thb, rhob, Pb, Phib, rho_b functions of t and x), as FLK1, regulator included:")
P("  linear lock: R = " + sp.sstr(sp.simplify(Rsol)))
rows = [sp.expand(lin[f].subs(R, Rsol).doit()) for f in (Pp, Phi, th)]
k, sig, s, Ssym, om = sp.symbols("k sigma s S omega")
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
MS = sp.symbols("m_0 m_1 m_2 m_3 m_4 m_5 m_6 m_7"); WS = sp.symbols("W_0 W_1 W_2 W_3 W_4 W_5"); CS = sp.symbols("c_0 c_1 c_2 c_3 c_4 c_5")
rep2 = {}
for r in rows:
    for d in r.atoms(sp.Derivative):
        if d.expr.func == mfun: rep2[d] = MS[d.derivative_count]
        elif d.expr.func == Wfun: rep2[d] = WS[d.derivative_count]
        elif d.expr.func == cfun: rep2[d] = CS[d.derivative_count]
    for a in r.atoms(sp.Function):
        if a.func == mfun: rep2[a] = MS[0]
        elif a.func == Wfun: rep2[a] = WS[0]
        elif a.func == cfun: rep2[a] = CS[0]
rows = [sp.expand(r.xreplace(rep2)) for r in rows]
check("no unevaluated derivative / function objects left after freezing", len([a for r in rows for a in r.atoms(sp.Derivative, sp.Subs)]) == 0
      and len([a for r in rows for a in r.atoms(sp.core.function.AppliedUndef)]) == 0)
syms_all = set().union(*[r.free_symbols for r in rows]) - set(amps.values()) - {k, sig}
VAL = {sp.Symbol("thb_x"), sp.Symbol("thb_xx"), sp.Symbol("rhob_0")}
DER = sorted([q for q in syms_all if (str(q).startswith(("thb_", "rhob_", "Pb_", "Phib_", "rho_b_")) and q not in VAL)], key=str)
P("  frozen-coefficient symbols: " + ", ".join(sorted(map(str, syms_all))))
P("  background values: v = thb_x, theta_e = thb_xx, rho = rhob_0; background-derivative symbols: " + ", ".join(map(str, DER)))
A = sp.Matrix([[r.coeff(a) for a in amps.values()] for r in rows])
check("linear system is exactly A (T0, Q0, F0)", all(sp.expand(r - sum(A[i, jj] * a for jj, a in enumerate(amps.values()))) == 0 for i, r in enumerate(rows)))
fac = []
for i in range(3):
    dn = sp.lcm([sp.denom(sp.together(A[i, jj])) for jj in range(3)]); fac.append(dn)
    for jj in range(3): A[i, jj] = sp.expand(sp.cancel(A[i, jj] * dn))
P(f"  rows (EL_P, EL_Phi, EL_theta) multiplied by {fac} (nonzero) to clear denominators")
for i, nm in enumerate(("EL_P", "EL_Phi", "EL_theta")):
    for jj, a in enumerate(("T0", "Q0", "F0")):
        st = sp.sstr(sp.collect(A[i, jj], k)); P(f"    A[{nm}, {a}] = {st[:600]}{' ...' if len(st) > 600 else ''}")
det = sp.expand(A.det(method="berkowitz"))
P(f"  determinant: {len(det.args)} terms; degree in sigma {sp.Poly(det, sig).degree()}, in k {sp.Poly(det, k).degree()}")
pd = sp.Poly(det, sig)
for (pw,), cf in sorted(pd.terms(), key=lambda q: -q[0][0]):
    P(f"DETCOEF {pw}: {sp.sstr(cf)}")

# ------------------------------------------------------------------ KA2 static uniform frozen background
P("KA2 static uniform frozen background: v = 0, theta_e = thb_xx kept, m' = 0, every background-derivative symbol 0 except")
P("    P_x (= Nbar - rho, the background charge is N = rho + P_x), c frozen (c_1 = c_2 = ... = 0), lock rho = -m S/K:")
Nb, Wpp, l2s, cc = sp.symbols("Nbar Wpp l_2 c", real=True)
sub2 = {q: 0 for q in DER if str(q) != "Pb_x"}
sub2.update({sp.Symbol("thb_x"): 0, MS[1]: 0, sp.Symbol("Pb_x"): Nb - sp.Symbol("rhob_0")})
sub2.update({c_: 0 for c_ in CS[1:]})
P("    the kinematic expansion v_x = thb_xx (a velocity gradient) is set to 0; m and its derivatives m_0, m_2 stay free values")
P("    (so 'constant theta_e' enters only through m(theta_e), m''(theta_e)); the case thb_xx != 0 is printed after the check")
det2e = sp.expand(det.xreplace(sub2).xreplace({sp.Symbol("rhob_0"): -MS[0] * Ssym / K}).xreplace({WS[2]: Wpp, CS[0]: cc}))
det2 = sp.expand(det2e.xreplace({sp.Symbol("thb_xx"): 0}))
Aexp = MS[0] / K + k ** 2 / Wpp; Jexp = k ** 2 * (Wpp - K) / Wpp - MS[0]
l2expr = MS[2] * Ssym ** 2 / (2 * K); Neff = Nb - l2expr * k ** 2 + cc * k ** 4
tgt = sig ** 2 * Aexp + Neff * Jexp
r2 = sp.factor(sp.cancel(det2 / tgt))
P(f"  determinant / (sigma^2 A + N_eff J) = {sp.sstr(r2)}")
P("    with A = m/K + k^2/W'', J = k^2 (W'' - K)/W'' - m, N_eff = Nbar - l_2 k^2 + c k^4, l_2 = m'' S^2/(2K)")
check("KA2 the ratio is free of sigma, nonzero, and det = ratio x (sigma^2 A + N_eff J) exactly",
      (not r2.has(sig)) and r2 != 0 and sp.expand(det2 - sp.expand(r2 * tgt)) == 0)
P(f"  (the factor contains k: {r2.has(k)}; it vanishes only if m_0, K, W'' or k vanish)")
P(f"  with the kinematic thb_xx = theta_e kept: det - factor x (sigma^2 A + N_eff J) = {sp.sstr(sp.factor(sp.expand(det2e - sp.expand(r2 * tgt))))}")
P("    (expansion terms sigma theta_e and theta_e^2 at k^2 order relative to the k^4 sigma^2 term: subleading; not part of section 1)")
sol2 = sp.solve(tgt, sig ** 2)
P(f"  sigma^2 = {sp.sstr(sp.factor(sol2[0]))}")
lawoff = sp.factor(sp.cancel(sol2[0].subs(Wpp, K)))
P(f"  law off (W'' = K): sigma^2 = {sp.sstr(lawoff)}")
check("law off: sigma^2 = K m N_eff/(m + k^2)", sp.simplify(lawoff - K * MS[0] * Neff / (MS[0] + k ** 2)) == 0)
lead_on = sp.limit(sol2[0] / k ** 4, k, sp.oo); lead_off = sp.limit(lawoff / k ** 2, k, sp.oo)
P(f"  sigma^2 / k^4 as k -> oo (W'' != K): {sp.sstr(sp.factor(lead_on))};  law off sigma^2 / k^2 as k -> oo: {sp.sstr(lead_off)}")
check("short waves: sigma^2 -> -(W'' - K) c k^4 (law on), K m c k^2 (law off)",
      sp.simplify(lead_on + (Wpp - K) * cc) == 0 and sp.simplify(lead_off - K * MS[0] * cc) == 0)

# ------------------------------------------------------------------ KA3 arbitrary moving background
lockS = {sp.Symbol("rhob_0"): -MS[0] * Ssym / K}
def lead_next(dd, sigsub):
    d2 = sp.expand(dd.subs(sig, sigsub).xreplace(lockS))
    pk = sp.Poly(d2, k); top = pk.degree()
    cf = dict(((pw,), c) for (pw,), c in pk.terms())
    return top, sp.expand(cf.get((top,), 0)), sp.expand(cf.get((top - 1,), 0))
vS = sp.Symbol("thb_x")
P("KA3 arbitrary moving background (every background derivative its own symbol; lock fixes rho's value only):")
detC = det.xreplace({c_: 0 for c_ in CS[1:]})       # constant c
# (a) W'' != K, sigma = omega k^2
top, ca, na = lead_next(detC, om * k ** 2)
tga = om ** 2 + (WS[2] - K) * CS[0]
ra = sp.factor(sp.cancel(ca / tga))
P(f"  (a) constant c, sigma = omega k^2: degree in k {top}; leading coefficient = {sp.sstr(sp.factor(ca))}")
P(f"      leading / [omega^2 + (W'' - K) c] = {sp.sstr(ra)}")
fa = ca.free_symbols
check("KA3a leading coefficient vanishes exactly when omega^2 = -(W'' - K) c (ratio free of omega, nonzero), no background-derivative symbol",
      (not ra.has(om)) and ra != 0 and sp.expand(ca - sp.expand(ra * tga)) == 0 and not any(q in fa for q in DER))
P(f"      leading coefficient's symbols: {sorted(map(str, fa))}")
# (b) W'' = K, sigma = -i k v + s k
detCb = detC.xreplace({WS[2]: K})
topb, cb, nb_ = lead_next(detCb, -sp.I * k * vS + s * k)
tgb = s ** 2 - K * MS[0] * CS[0]
rb_ = sp.factor(sp.cancel(cb / tgb))
P(f"  (b) constant c, W'' = K, sigma = -i k v + s k: degree in k {topb}; leading coefficient = {sp.sstr(sp.factor(cb))}")
P(f"      leading / [s^2 - K m c] = {sp.sstr(rb_)}")
fb = cb.free_symbols
check("KA3b leading coefficient vanishes exactly when s^2 = K m c (ratio free of s, nonzero), no background-derivative symbol",
      (not rb_.has(s)) and rb_ != 0 and sp.expand(cb - sp.expand(rb_ * tgb)) == 0 and not any(q in fb for q in DER))
P(f"      leading coefficient's symbols: {sorted(map(str, fb))}")
# c(P) general (information beside KA3)
topg, cg, ng = lead_next(det, om * k ** 2)
rg = sp.factor(sp.cancel(cg / tga))
P(f"  beside KA3 (information): c(P) general (c_1, c_2 kept), sigma = omega k^2: degree {topg}; leading coefficient = {sp.sstr(sp.factor(cg))}")
P(f"      leading / [omega^2 + (W'' - K) c] = {sp.sstr(rg)};  background-derivative symbols in it: {sorted(str(q) for q in cg.free_symbols if q in DER)}")
topgb, cgb, ngb = lead_next(det.xreplace({WS[2]: K}), -sp.I * k * vS + s * k)
P(f"      c(P) general, W'' = K, sigma = -i k v + s k: degree {topgb}; leading = {sp.sstr(sp.factor(cgb))}  (free of s: wrong scaling when thb_xxx != 0)")
om2 = sp.solve(cg, om ** 2)[0] if sp.solve(cg, om ** 2) else None
P(f"      c(P) general, sigma = omega k^2 (any W''): leading coefficient vanishes at omega^2 = {sp.sstr(sp.factor(om2))}")
chk_om2 = sp.simplify(om2 - (-(WS[2] - K) * CS[0] + (CS[1] ** 2 - CS[0] * CS[2] / 2) * sp.Symbol("thb_xxx") ** 2)) == 0
P(f"      = -(W'' - K) c + (c'^2 - c c''/2) theta_xxx^2 : {chk_om2}")
P("FLAG (information, not a known answer): with c = c(P) and a background expansion gradient theta_xxx != 0 the principal")
P("      symbol gains (c'^2 - c c''/2) theta_xxx^2 from the P equation's -(1/2) c'(P) theta_xxx^2 term.")
us, lam_ = sp.symbols("u lam", positive=True); a0_ = sp.Symbol("a0", positive=True); Pq = sp.Symbol("P", positive=True)
W2l = K / (1 - K * Pq / a0_) ** 2; cl = lam_ * (W2l - K)
om2l = sp.factor(sp.simplify((-(W2l - K) * cl + (sp.diff(cl, Pq) ** 2 - cl * sp.diff(cl, Pq, 2) / 2) * sp.Symbol("theta_xxx") ** 2).subs(Pq, us * a0_ / K)))
P("      For the law-keyed c = lam (W'' - K), W'' = K/(1 - u)^2, u = K P/a0 (P > 0):")
P(f"      omega^2 = {sp.sstr(om2l)}")
tgt_l = -lam_ * (K * us * (2 - us) / (1 - us) ** 2) ** 2 + lam_ ** 2 * sp.Symbol("theta_xxx") ** 2 * K ** 4 * (1 + 3 * (1 - us) ** 2) / (a0_ ** 2 * (1 - us) ** 6)
P(f"      = -lam D^2 + lam^2 theta_xxx^2 K^4 [1 + 3 (1-u)^2] / (a0^2 (1-u)^6), D = K u (2-u)/(1-u)^2 : {sp.simplify(om2l - tgt_l) == 0}")
P("      positive (growth ~ k^2) once theta_xxx^2 > D^2 a0^2 (1-u)^6 / (lam K^4 [1 + 3 (1-u)^2]); at the law's edge (u -> 0+,")
P("      D -> 0) every theta_xxx != 0 gives omega^2 -> 4 lam^2 K^4 theta_xxx^2 / a0^2 > 0. Not covered by section 1 (static / uniform")
P("      backgrounds only, where theta_xxx = 0); a constant c has c' = 0 and no such term.")
OM2_CP = om2

# next-to-leading, case (a), c(P) general: root sigma = omega0 k^2 + tau k + ...
P("  next-to-leading coefficient, case (a), c(P) general (k^(top-1)):")
P(f"      {sp.sstr(sp.factor(ng))[:3000]}")
w0 = sp.Symbol("w", positive=True)                  # omega0 = +/- i w, w = sqrt((W'' - K) c)
Lp = sp.diff(cg, om)
res_tau = {}
for sgn in (1, -1):
    o0 = sgn * sp.I * w0
    tau = sp.simplify(-(ng.subs(om, o0)) / (Lp.subs(om, o0)))
    tau = sp.simplify(tau.subs(CS[0], w0 ** 2 / (WS[2] - K)))
    res_tau[sgn] = tau
    P(f"      omega0 = {'+' if sgn > 0 else '-'}i sqrt(D c): tau = {sp.sstr(tau)}")
# real part on real backgrounds
realsyms = {q: sp.Symbol(str(q), real=True) for q in set().union(*[e.free_symbols for e in res_tau.values()]) if q not in (w0, K)}
for sgn in (1, -1):
    tr = res_tau[sgn].xreplace(realsyms)
    re_ = sp.simplify(sp.re(sp.expand_complex(tr))); im_ = sp.simplify(sp.im(sp.expand_complex(tr)))
    P(f"      omega0 = {'+' if sgn > 0 else '-'}i sqrt(D c): Re tau = {sp.sstr(sp.factor(re_))};  Im tau = {sp.sstr(sp.factor(im_))}")
    res_tau[sgn] = (re_, im_)
# lead's estimate: +-(3/2) sqrt(D c) c_x / c, c_x = c_1 P_x
cx_est = (sp.Rational(3, 2) * w0 * CS[1] * sp.Symbol("Pb_x") / (w0 ** 2 / (WS[2] - K))).xreplace(realsyms)
for sgn in (1, -1):
    dif = sp.simplify(res_tau[sgn][0] - sgn * cx_est)
    P(f"      Re tau - ({'+' if sgn > 0 else '-'})(3/2) sqrt(D c)(c_x/c) [c_x = c_1 P_x] = {sp.sstr(sp.factor(dif))}")
# static layout reduction: v = 0, time derivatives 0, theta_e = 0 (rest), m' = 0
stat = {sp.Symbol(n, real=True): 0 for n in ("thb_x", "thb_xx", "thb_tx", "thb_txx", "thb_xxx", "thb_xxxx", "thb_xxxxx", "thb_xxxxxx",
                                            "rhob_t", "rhob_tx", "rhob_txx", "Pb_t", "Pb_tx", "Pb_txx", "thb_txxx", "m_1")}
for sgn in (1, -1):
    rs = sp.factor(sp.simplify(res_tau[sgn][0].xreplace(stat)))
    P(f"      static layout at rest (v = 0, time derivatives 0, theta_e = theta_xxx = ... = 0, m' = 0): Re tau ({'+' if sgn > 0 else '-'}) = {sp.sstr(rs)}")
    dif = sp.simplify(rs - sgn * cx_est)
    P(f"        minus the lead's ({'+' if sgn > 0 else '-'})(3/2) sqrt(D c) c_x/c = {sp.sstr(sp.factor(dif))}")
RE_TAU_STATIC = sp.factor(sp.simplify(res_tau[1][0].xreplace(stat)))
P(f"RETAU_STATIC: {sp.sstr(RE_TAU_STATIC)}")
P(f"RETAU_FULL_PLUS: {sp.sstr(res_tau[1][0])}")

# ------------------------------------------------------------------ quadratic form in the clock's perturbation
P("Quadratic form: second variation of L_reg in theta (rho, P, Phi held), any smooth background, up to total derivatives:")
T2 = sp.Function("T")(t, x)
def Lfull(thf):
    Sf = thf.diff(t) + thf.diff(x) ** 2 / 2 + Phi
    return (-rho * Sf - K * rho ** 2 / (2 * mfun(thf.diff(x, 2))) + Pp * Sf.diff(x) - Wfun(Pp) - Phi.diff(x) ** 2 / (2 * K)
            - rb * Phi - cfun(Pp) * thf.diff(x, 3) ** 2 / 2)
Lq = sp.diff(Lfull(th + eps * T2), eps, 2).subs(eps, 0).doit() / 2
the_b = th.diff(x, 2)
inv2 = sp.diff(1 / mfun(xi), xi, 2).subs(xi, the_b)
l2g = -K * rho ** 2 * inv2 / 2
Qt = -sp.Rational(1, 2) * ((rho + Pp.diff(x)) * T2.diff(x) ** 2 - l2g * T2.diff(x, 2) ** 2 + cfun(Pp) * T2.diff(x, 3) ** 2)
dq = sp.expand((Lq - Qt).doit())
from sympy.calculus.euler import euler_equations
eq = euler_equations(dq, [T2], [t, x])
okq = all(sp.simplify(e.lhs.doit()) == 0 for e in eq)
check("L2 - (-(1/2)[N T_x^2 - l_2g T_xx^2 + c T_xxx^2]) has zero Euler-Lagrange expression in T (a total derivative), N = rho + P_x,"
      " l_2g = -(K rho^2/2) (1/m)''(theta_e)", okq)
l2lock = sp.simplify((l2g.subs(rho, -mfun(the_b) * S / K)).doit())
P(f"  l_2g on the lock rho = -m S/K: {sp.sstr(l2lock)}")
mpp_e = sp.Derivative(mfun(xi), xi, 2).subs(xi, the_b); mp_e = sp.Derivative(mfun(xi), xi).subs(xi, the_b)
check("l_2g on the lock = m'' S^2/(2K) - m'^2 S^2/(K m): equals l_2 = m'' S^2/(2K) where m' = 0 (static layout at rest)",
      zero(l2lock - (mpp_e * S ** 2 / (2 * K) - mp_e ** 2 * S ** 2 / (K * mfun(the_b)))))
P("  -> the lead's -(1/2)[Nbar th_x^2 - l_2 th_xx^2 + c th_xxx^2] holds with rho, P, Phi held, where m' = 0; where m' != 0")
P("     l_2 is replaced by l_2 - m'^2 S^2/(K m) (rho held; on the reduced, rho-eliminated form the (delta S)^2 and cross terms")
P("     of FLK1 N1 enter instead). The difference to L2 is the total derivative d_x(P T_x^2/2).")

# ------------------------------------------------------------------ the P equation of the law-keyed form at P = 0
P("N4 item (printed): law-keyed c(P) = lam (W''(P) - K), W'' = K/(1 - K|P|/a0)^2 (the record's law, u = K|P|/a0):")
Ps, a0s, lam = sp.symbols("P a0 lam", real=True)
Wpp_p = K / (1 - K * Ps / a0s) ** 2
cpos = lam * (Wpp_p - K)
P(f"  P > 0: c = {sp.sstr(sp.factor(cpos))}, c'(P) = {sp.sstr(sp.factor(sp.diff(cpos, Ps)))}, c'(0+) = {sp.sstr(sp.diff(cpos, Ps).subs(Ps, 0))}")
P("  P < 0: c'(0-) = -" + sp.sstr(sp.diff(cpos, Ps).subs(Ps, 0)))
P("  P equation: S_x - W'(P) - (lam/2) W'''(P) theta_xxx^2 = 0; at P = 0: S_x = (lam/2) W'''(0+-) theta_xxx^2 with W'''(0+-) = +-2 K^2/a0:")
P("  one-sided values differ wherever theta_xxx != 0, so the P equation is set-valued at P = 0 (S_x in [-1, 1] x lam K^2 theta_xxx^2/a0).")

P(f"ALL N1 CHECKS: {'PASS' if all(OK) else 'FAIL'} ({sum(OK)}/{len(OK)})")
print(f"[wall {time.time() - T0:.1f} s]", flush=True)
open(os.path.join(HERE, "egr1_sympy.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(OK) else 1)
