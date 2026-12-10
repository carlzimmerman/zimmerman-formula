"""FPC1 addendum A6: the clock composite's sign (sympy only; no data, no solver).

Part A  weak-field expansion of the clock scalar Q = sqrt(-g^{mn} d_m tau d_n tau) (QX17 section 1, used by C5's A and
        Q and by action (A)), tau = t + xi (QX17: n_m = -d_m tau / Q future-pointing), metric
        ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2 (+ dy^2, dz^2 in 3+1).  NR counting: Phi, Psi, xi_t ~ e^2, xi_x ~ e,
        each t-derivative one more power of e.  Also the leaf normal's velocity n^x / n^t and the acceleration
        A_x = -h_x^n d_n ln Q (QX17), to leading order.
Part B  the Lagrangian family of A4 with psi = Phi + s_t xi_t + s_q xi_x^2/2:
        EL identities (charge, flux, Poisson source), ZBS2's law-part = phantom identity, the Euler identity.
Part C  linear dispersion about a uniform charge, from the Lagrangian, for the four (s_t, s_q), in two limits:
        (i) the law term kept with chi frozen (A^2/2K at linear order; PIK2 KA4's limit), (ii) the law term absent
        (the n = 1 polytrope; KA4's / KD1's limit).
Part D  the record's v3s reduction (FLH1 / JSS1: Y = theta_t + theta_x^2/2 + Phi) mapped onto (s_t, s_q).
"""
import sympy as sp

out = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


e = sp.Symbol("e", positive=True)

# ---------------------------------------------------------------- Part A: Q
say("== Part A: the clock scalar Q, tau = t + xi, ds^2 = -(1+2Phi)dt^2 + (1-2Psi)dx_i^2 ==")
p, s, a = sp.symbols("Phi Psi xi_t", real=True)
b1, b2, b3 = sp.symbols("xi_x xi_y xi_z", real=True)
gtt_inv = -1 / (1 + 2 * p)
gxx_inv = 1 / (1 - 2 * p * 0 - 2 * s)
for label, bs in (("1+1", [b1]), ("3+1", [b1, b2, b3])):
    Q2 = -(gtt_inv * (1 + a) ** 2 + gxx_inv * sum(bb ** 2 for bb in bs))
    sub = {p: e ** 2 * p, s: e ** 2 * s, a: e ** 2 * a, **{bb: e * bb for bb in bs}}
    Q = sp.sqrt(Q2.subs(sub, simultaneous=True))
    Qs = sp.expand(sp.series(Q, e, 0, 3).removeO().subs(e, 1))
    mlnQ = sp.expand(sp.series(-sp.log(Q), e, 0, 3).removeO().subs(e, 1))
    say(f"  [{label}] Q to O(e^2)       =", Qs)
    say(f"  [{label}] -ln Q to O(e^2)   =", mlnQ)
    grad2 = sum(bb ** 2 for bb in bs)
    st_, sq_ = None, None
    resid_true = sp.simplify(mlnQ - (p - a + grad2 / 2))
    resid_rec = sp.simplify(mlnQ - (p - a - grad2 / 2))
    say(f"  [{label}] -ln Q - (Phi - xi_t + |grad xi|^2/2) =", resid_true, " (0 => s_t = -1, s_q = +1)")
    say(f"  [{label}] -ln Q - (Phi - xi_t - |grad xi|^2/2) =", resid_rec, " (ZBS2 line 67's composite)")

# leaf normal and its velocity; acceleration A_x = -h_x^n d_n l (QX17), 1+1, jet algebra with NR weights
say("  leaf normal (1+1): n_m = -d_m tau / Q; n^t, n^x and the normal's velocity n^x/n^t")
Q2 = (1 + a) ** 2 / (1 + 2 * p) - b1 ** 2 / (1 - 2 * s)
Qx = sp.sqrt(Q2)
n_t, n_x = -(1 + a) / Qx, -b1 / Qx
nT, nX = -(1 + 2 * p) ** -1 * n_t, (1 - 2 * s) ** -1 * n_x
sub1 = {p: e ** 2 * p, s: e ** 2 * s, a: e ** 2 * a, b1: e * b1}
nTs = sp.series(nT.subs(sub1, simultaneous=True), e, 0, 3).removeO().subs(e, 1)
vel = sp.series((nX / nT).subs(sub1, simultaneous=True), e, 0, 3).removeO().subs(e, 1)
say("    n^t =", sp.expand(nTs), " (> 0: future-pointing)")
say("    n^x / n^t to O(e^2) =", sp.expand(vel), " => the normal (clock dust) moves with v = -xi_x")
# A_x = -(h_x^t d_t l + h_x^x d_x l), h_x^n = delta_x^n + n_x n^n, l = ln Q
# jet: d_x l = l_a a_x + l_b b_x + l_p p_x + l_s s_x ; d_t l = l_a a_t + l_b b_t + l_p p_t + l_s s_t
ax, bx, px, sx, at, bt, pt, st = sp.symbols("xi_tx xi_xx Phi_x Psi_x xi_tt xi_xt Phi_t Psi_t", real=True)
l = sp.log(Qx)
dxl = sp.diff(l, a) * ax + sp.diff(l, b1) * bx + sp.diff(l, p) * px + sp.diff(l, s) * sx
dtl = sp.diff(l, a) * at + sp.diff(l, b1) * bt + sp.diff(l, p) * pt + sp.diff(l, s) * st
hxt, hxx = n_x * nT, 1 + n_x * nX
Ax = -(hxt * dtl + hxx * dxl)
# weights: x-derivative keeps the weight; t-derivative adds one
subA = {**sub1, ax: e ** 2 * ax, bx: e * bx, px: e ** 2 * px, sx: e ** 2 * sx,
        at: e ** 3 * at, bt: e ** 2 * bt, pt: e ** 3 * pt, st: e ** 3 * st}
Axs = sp.expand(sp.series(Ax.subs(subA, simultaneous=True), e, 0, 3).removeO().subs(e, 1))
say("    A_x to O(e^2) =", Axs)
say("    A_x - d_x(Phi - xi_t + xi_x^2/2) =", sp.simplify(Axs - (px - ax + b1 * bx)),
    " (xi_tx = xi_xt)")

# ---------------------------------------------------------------- Part B: the Lagrangian family
say("\n== Part B: L = (1/2K)(-Phi_x^2 + (psi_x - chi_x)^2 + S W_Q + mu^2 psi^2) - rho_b Phi, "
    "psi = Phi + s_t xi_t + s_q xi_x^2/2 ==")
t, x = sp.symbols("t x", real=True)
K, mu, a0 = sp.symbols("K mu a0", positive=True)
s_t, s_q = sp.symbols("s_t s_q", real=True)
Phi = sp.Function("Phi")(t, x); xi = sp.Function("xi")(t, x); chi = sp.Function("chi")(t, x)
rho_b = sp.Function("rho_b")(t, x); Sx = sp.Function("S")(t, x); Qf = sp.Function("Qk")
D = sp.diff


def EL(L, f, vars_):
    o = D(L, f)
    for v in vars_:
        o -= D(D(L, sp.Derivative(f, v)), v)
    for i, v in enumerate(vars_):
        for w in vars_[i:]:
            d = sp.Derivative(f, v, w)
            if L.has(d):
                o += D(D(L, d), v, w)
    return sp.expand(o)


def lag(psi, law=1, chi_f=chi, sw=True):
    g2 = D(chi_f, x) ** 2
    WQ = (a0 ** 2 * Qf(g2 / a0 ** 2) - g2) if sw else 0
    return (sp.Rational(1, 2) / K) * (-D(Phi, x) ** 2 + law * (D(psi, x) - D(chi_f, x)) ** 2 + Sx * WQ
                                       + mu ** 2 * psi ** 2) - rho_b * Phi


psiG = Phi + s_t * D(xi, t) + s_q * D(xi, x) ** 2 / 2
LG = lag(psiG)
N = (D(psiG, x, 2) - D(chi, x, 2)) / K - mu ** 2 * psiG / K          # A4's N (ZBS2's noether_shift, s_t = -1)
Exi = EL(LG, xi, [t, x])
r1 = sp.simplify(sp.expand(Exi - (s_t * D(N, t) + s_q * D(D(xi, x) * N, x))))
say("  EL_xi - [ s_t d_t N + s_q d_x(xi_x N) ] =", r1, "  (general real s_t, s_q)")
r1b = sp.simplify(sp.expand(Exi + (D(N, t) + D(D(xi, x) * N, x))).subs({s_t: -1, s_q: -1}))
say("  record (-1,-1): d_t N + d_x(xi_x N) + EL_xi =", r1b, "  (A4's C1)")
r1c = sp.simplify(sp.expand(Exi + (D(N, t) - D(D(xi, x) * N, x))).subs({s_t: -1, s_q: 1}))
say("  covariant (-1,+1): d_t N - d_x(xi_x N) + EL_xi =", r1c, "  (charge velocity -xi_x)")
r1d = sp.simplify(sp.expand(Exi + (D(N, t) + D(D(xi, x) * N, x))).subs({s_t: -1, s_q: 1}))
say("  covariant (-1,+1) with the record's flux sign: d_t N + d_x(xi_x N) + EL_xi =",
    "nonzero" if r1d != 0 else 0, "(twin A6-M2's claim)")
Noe = sp.expand(D(LG, sp.Derivative(xi, t)) - D(D(LG, sp.Derivative(xi, t, x)), x))
say("  Noether charge dL/dxi_t - d_x dL/dxi_tx + s_t N =", sp.simplify(Noe + s_t * N),
    "  => Noether charge = -s_t N, so ZBS2 D1's sigma = -s_t")
EPhi = EL(LG, Phi, [t, x])
r2 = sp.simplify(sp.expand(EPhi - (D(Phi, x, 2) / K - rho_b - N)))
say("  EL_Phi - (Phi_xx/K - rho_b - N) =", r2, "  (Poisson source +N for every s_t, s_q)")
Echi = EL(LG, chi, [t, x])
pX = sp.Symbol("pX")
g2 = D(chi, x) ** 2
dW = D((a0 ** 2 * Qf(pX ** 2 / a0 ** 2) - pX ** 2), pX).subs(pX, D(chi, x))
phantom = D(Sx * dW, x) / (2 * K)
r3 = sp.simplify(sp.expand(N.subs(mu, 0) - phantom - Echi))
say("  (law part of N) - (screened phantom) - EL_chi =", r3, "  (ZBS2's Q1 identity, every s_t, s_q)")

# Euler identity (kinematic)
v = s_t * s_q * D(xi, x)
euler = sp.expand(D(v, t) + v * D(v, x) - s_q * (D(psiG, x) - D(Phi, x)))
say("  v = s_t s_q xi_x:  v_t + v v_x - s_q(psi_x - Phi_x) =", sp.factor(euler),
    "  => 0 when s_t^2 = 1")
for (a_, b_) in ((-1, -1), (-1, 1), (1, 1), (1, -1)):
    say(f"    (s_t, s_q) = ({a_:+d},{b_:+d}): residual =", sp.simplify(euler.subs({s_t: a_, s_q: b_})),
        f"; v = {a_ * b_:+d} xi_x; Euler: v_t + v v_x = {'+' if b_ > 0 else '-'}(psi_x - Phi_x)")

# ---------------------------------------------------------------- Part C: dispersion from the Lagrangian
say("\n== Part C: linear dispersion about a uniform charge N0 (rho_b = -N0: Jeans swindle), from the Lagrangian ==")
N0, c, eps = sp.symbols("N0 c epsilon", real=True)
k, w = sp.symbols("k omega", positive=True)
A_, B_ = sp.symbols("A B")
fa = sp.Function("a")(t, x); fb = sp.Function("b")(t, x)


def dispersion(law, stv, sqv):
    psi = Phi + stv * D(xi, t) + sqv * D(xi, x) ** 2 / 2
    L = (sp.Rational(1, 2) / K) * (-D(Phi, x) ** 2 + law * D(psi, x) ** 2 + mu ** 2 * psi ** 2) - rho_b * Phi
    # background: xi = c t, Phi = 0; psi0 = s_t c; N0 = -mu^2 psi0 / K  =>  c = -K N0 / (mu^2 s_t)
    cval = -K * N0 / (mu ** 2 * stv)
    eqs = []
    for f in (xi, Phi):
        E = EL(L, f, [t, x])
        E = E.subs(rho_b, -N0)
        E = E.subs({xi: cval * t + eps * fa, Phi: eps * fb}).doit()
        E1 = sp.expand(D(E, eps).subs(eps, 0))
        E0 = sp.simplify(E.subs(eps, 0))
        assert E0 == 0, (f, E0)
        ph = sp.exp(sp.I * (k * x - w * t))
        E1 = E1.subs({fa: A_ * ph, fb: B_ * ph}).doit()
        eqs.append(sp.simplify(sp.expand(E1 / ph)))
    M = sp.Matrix([[sp.diff(q, A_), sp.diff(q, B_)] for q in eqs])
    det = sp.factor(M.det())
    sol = sp.solve(det, w ** 2) if det.has(w) else []
    if not sol:
        sol = [sp.simplify(sp.solve(det.subs(w, sp.sqrt(sp.Symbol("W2"))), sp.Symbol("W2"))[0])]
    return [sp.factor(sp.simplify(q)) for q in sol]


W2 = sp.Symbol("W2")
for law, lab in ((1, "(i) law term kept, chi frozen (A^2/2K)"), (0, "(ii) law term absent (polytrope)")):
    say(f"  {lab}:")
    for (a_, b_) in ((-1, -1), (-1, 1), (1, 1), (1, -1)):
        sol = dispersion(law, a_, b_)
        say(f"    (s_t, s_q) = ({a_:+d},{b_:+d}): omega^2 =", sol)
        target = (-b_ * K * N0 * mu ** 2 / (k ** 2 + mu ** 2)) if law == 1 else (b_ * K * N0 * (k ** 2 - mu ** 2) / mu ** 2)
        say("        omega^2 - target =", sp.simplify(sol[0] - target),
            "; target =", target)

say("  physical density = N (Poisson source +N, Part B). For N0 > 0:")
say("    (i):  s_q = +1 => omega^2 = -K N0 mu^2/(k^2+mu^2) < 0 at every k (growth; Jeans scale mu);")
say("          s_q = -1 => omega^2 = +K N0 mu^2/(k^2+mu^2) > 0 (oscillation, the charge repels itself).")
say("    (ii): s_q = +1 => omega^2 = K N0 (k^2 - mu^2)/mu^2: unstable for k < mu (record's n = 1 polytrope, KD1 / KA4);")
say("          s_q = -1 => omega^2 = -K N0 (k^2 - mu^2)/mu^2: unstable for every k > mu, rate unbounded in k.")

# ---------------------------------------------------------------- Part D: the record's v3s reduction
say("\n== Part D: the record's v3s reduction (FLH1 L2, JSS1, SMF1): Y = theta_t + theta_x^2/2 + Phi ==")
th = sp.Function("theta")(t, x)
Y = D(th, t) + D(th, x) ** 2 / 2 + Phi
Ymap = sp.expand(Y.subs(th, -xi).doit())
say("  Y with theta = -xi:", Ymap)
say("  Y - (Phi - xi_t + xi_x^2/2) =", sp.simplify(Ymap - (Phi - D(xi, t) + D(xi, x) ** 2 / 2)),
    "  => v3s's record reduction is (s_t, s_q) = (-1, +1) in xi, (+1, +1) in theta: s_q = +1")

open(__file__.replace(".py", ".out"), "w").write("\n".join(out) + "\n")
