#!/usr/bin/env python3
"""H2N1 route (i), symbolic (sympy). Criteria FROZEN_CRITERIA.md (d10bb6a4cc), sections 3 (S1-S4), 4 (K2), 5 (TW2, TW3).

S1  L2 of V3X's PN Lagrangian with the stiffness replaced by a GENERIC F(div P): equals V3X's L2s with gamma_L -> F''(Pi-bar)
    (EL residuals 0); with F = gamma Pi^2/2 it is V3X's L2s exactly (K2a).
S2  plane-wave determinant of the 5-field L2, H = diag(h1, h2, h3), general xi, G, mu, rho: the non-zero root
    Omega^2 = rho (k^2/chi - K), chi = xi.(H + G xi xi^T)^-1.xi + mu^2/K.
S3  principal limit c^2 = rho G K/(K + G mu^2); Sherman-Morrison; reduction to I1-I6; K2b (V3X W4c-c-sym form).
S4  the adopted blend's f'' (AC21 iter_6 form.json): exact real-root isolation on every piece.
TW2 wrong-sign Pi^6 (G < 0): c^2 < 0; TW3 h < K: a negative full root at mu = 0 (counter-instances).

Lagrangian code follows rebuild_2026_10_22/V3X_v3s_close_undecided/v3x_w4c_health.py lines 100-175 (commit ee4210e959),
re-typed here with the stiffness generalised; V3X's file is not imported or edited.
Run: nice -n 10 python3 -I -B h2n1_symbol.py   -> h2n1_symbol.json, h2n1_symbol.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json, time
from itertools import combinations_with_replacement
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT, RES, CHK = [], {}, {}
T0 = time.time()


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    CHK[name] = bool(ok); RES.setdefault("checks", {})[name] = dict(ok=bool(ok), detail=str(detail))
    P(f"{name} {'PASS' if ok else 'FAIL'} {detail}")


P("H2N1 route (i): symbolic principal symbol of form B's PN quadratic action with the Pi^6 blend")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")

# ------------------------------------------------------------------------------------------------------ S1
t, x, y, z = sp.symbols("t x y z", real=True)
X3 = (x, y, z); TX = (t, x, y, z)
K = sp.Symbol("K", positive=True)
gam, muK, Cc, eps = sp.symbols("gamma_L mu_K C epsilon", real=True)
wf = sp.Function("w"); Ff = sp.Function("F")
phib = sp.Function("phib")(x, y, z); rhob = sp.Function("rho_b")(x, y, z)
Pb = [sp.Function(f"Pb{i}")(x, y, z) for i in (1, 2, 3)]
dphi = sp.Function("dphi")(*TX); dsig = sp.Function("dsig")(*TX); dP = [sp.Function(f"dP{i}")(*TX) for i in (1, 2, 3)]
phiF = sp.Function("phi")(*TX); sigF = sp.Function("sigma")(*TX); PF = [sp.Function(f"P{i}")(*TX) for i in (1, 2, 3)]
Th = sp.Function("Theta2")(x, y, z)          # F''(div P-bar) as a background function


def grad(f): return [sp.diff(f, v) for v in X3]
def div(V): return sum(sp.diff(V[i], X3[i]) for i in range(3))


def Lag(phi, sig, Pv, stiff):
    Xi = phi - sp.diff(sig, t) + sum(d ** 2 for d in grad(sig)) / 2
    s = sum(p ** 2 for p in Pv)
    L = -sum(d ** 2 for d in grad(phi)) / (2 * K) - rhob * phi
    L += sum(Pv[i] * sp.diff(Xi, X3[i]) for i in range(3)) - wf(s) - stiff(div(Pv))
    return L + muK ** 2 * Xi ** 2 / (2 * K)


def wrepl(e):
    """Subs(d^n w (s-bar)) -> w_n(x,y,z); Subs(d^2 F (Pi-bar)) -> Theta2(x,y,z); d^1 F -> F1 (must cancel)."""
    e = e.doit()
    mp_ = {}
    for sb in e.atoms(sp.Subs):
        d = sb.expr
        if isinstance(d, sp.Derivative) and d.expr.func == wf:
            n = sum(c for _, c in d.variable_count); mp_[sb] = sp.Function(f"w{n}")(x, y, z)
        elif isinstance(d, sp.Derivative) and d.expr.func == Ff:
            n = sum(c for _, c in d.variable_count)
            mp_[sb] = Th if n == 2 else sp.Function(f"F{n}")(x, y, z)
    e = e.xreplace(mp_)
    # derivatives evaluated directly (no Subs) when the argument is a plain symbol are not expected here
    return sp.expand(e)


def EL(L, fields):
    order = max([sum(c for _, c in d.variable_count) for d in L.atoms(sp.Derivative) if d.expr in fields] + [0])
    out = []
    for f in fields:
        eq = sp.diff(L, f)
        for i in range(1, order + 1):
            for p_ in combinations_with_replacement(TX, i):
                eq += (-1) ** i * sp.diff(sp.diff(L, sp.diff(f, *p_)), *p_)
        out.append(sp.expand(eq))
    return out


pert = {phiF: phib + eps * dphi, sigF: -Cc * t + eps * dsig}
pert.update({PF[i]: Pb[i] + eps * dP[i] for i in range(3)})
DF = [dphi, dsig] + dP
w1, w2 = sp.Function("w1")(x, y, z), sp.Function("w2")(x, y, z)
H = sp.Matrix(3, 3, lambda i, j: 2 * w1 * (1 if i == j else 0) + 4 * w2 * Pb[i] * Pb[j])
rho_tau = div(Pb) - muK ** 2 * (phib + Cc) / K
dXi1 = dphi - sp.diff(dsig, t)
dPv = sp.Matrix(dP)


def L2_star(stiff_coeff):
    return (-sum(d ** 2 for d in grad(dphi)) / (2 * K) - dXi1 * div(dP) - rho_tau * sum(d ** 2 for d in grad(dsig)) / 2
            - (dPv.T * H * dPv)[0] / 2 - stiff_coeff / 2 * div(dP) ** 2 + muK ** 2 * dXi1 ** 2 / (2 * K))


s1 = {}
# generic F
Lfull = Lag(phiF, sigF, PF, lambda D: Ff(D))
L2 = wrepl(sp.diff(Lfull.subs(pert).doit(), eps, 2).subs(eps, 0) / 2)
has_F1 = any(a.func.__name__ == "F1" for a in L2.atoms(sp.Function))
r_s1 = [sp.simplify(e) for e in EL(sp.expand(L2 - L2_star(Th)), DF)]
ok_s1 = all(r == 0 for r in r_s1) and not has_F1
s1["generic_F_EL_residuals"] = [str(r) for r in r_s1]; s1["F_prime_appears_in_L2"] = has_F1
check("S1", ok_s1, f"generic stiffness F(div P): EL(L2 - L2s[gamma_L -> F''(Pi-bar)]) residuals {[str(r) for r in r_s1]}; "
      f"F'(Pi-bar) absent from L2: {not has_F1} (div P is linear in P in flat PN, so the blend enters L2 only as Theta = f'')")
# linearised EL of the full Lagrangian = EL(L2)
ELfull = EL(Lfull, [phiF, sigF] + PF)
lin = [wrepl(sp.diff(e.subs(pert).doit(), eps).subs(eps, 0)) for e in ELfull]
F3 = sp.Function("F3")(x, y, z)
chain = {sp.Derivative(Th, v): F3 * sp.diff(div(Pb), v) for v in X3}     # d Theta2 = F3(Pi-bar) d Pi-bar (chain rule)
r_s1b = [sp.simplify(sp.expand(a_.subs(chain).doit()) - b_) for a_, b_ in zip(EL(L2, DF), lin)]
check("S1b", all(r == 0 for r in r_s1b), f"EL(L2) = linearised EL(L) with generic F (d Theta = F3(Pi-bar) d Pi-bar, chain rule): "
      f"residuals {[str(r) for r in r_s1b]}")
# K2a: F = gamma Pi^2/2 -> V3X's L2s (Theta = 1)
Lq = Lag(phiF, sigF, PF, lambda D: gam / 2 * D ** 2)
L2q = wrepl(sp.diff(Lq.subs(pert).doit(), eps, 2).subs(eps, 0) / 2)
r_k2a = [sp.simplify(e) for e in EL(sp.expand(L2q - L2_star(gam)), DF)]
check("K2a", all(r == 0 for r in r_k2a), f"Pi^6 term off (F = gamma Pi^2/2): L2 = V3X's L2s, EL residuals {[str(r) for r in r_k2a]}")
RES["S1"] = s1
P(f"  [S1 {time.time() - T0:.0f}s]")

# ------------------------------------------------------------------------------------------------------ S2
k1, k2, k3 = sp.symbols("xi1 xi2 xi3", real=True)
om = sp.Symbol("omega")
h1, h2, h3 = sp.symbols("h1 h2 h3", positive=True)
G, mu, rho = sp.symbols("G mu rho", real=True)
W2 = sp.Symbol("W2")
amp = sp.symbols("A_phi A_sig A_P1 A_P2 A_P3")
Hd = sp.diag(h1, h2, h3)


def plane_wave_matrix(Hm, Gv, muv, rhov, xis):
    Lu = (-sum(d ** 2 for d in grad(dphi)) / (2 * K) - dXi1 * div(dP) - rhov * sum(d ** 2 for d in grad(dsig)) / 2
          - (dPv.T * Hm * dPv)[0] / 2 - Gv / 2 * div(dP) ** 2 + muv ** 2 * dXi1 ** 2 / (2 * K))
    ELu = EL(sp.expand(Lu), DF)
    ph = sp.exp(sp.I * (xis[0] * x + xis[1] * y + xis[2] * z - om * t))
    subsw = {DF[i]: amp[i] * ph for i in range(5)}
    rows = [sp.expand(sp.simplify(e.subs(subsw).doit() / ph)) for e in ELu]
    return sp.Matrix([[sp.diff(rw, a_) for a_ in amp] for rw in rows])


Msys = plane_wave_matrix(Hd, G, mu, rho, (k1, k2, k3))
det = sp.factor(Msys.det(method="berkowitz"))
k2s = k1 ** 2 + k2 ** 2 + k3 ** 2
xiv = sp.Matrix([k1, k2, k3])
SP = Hd + G * xiv * xiv.T
sigXi = sp.simplify((xiv.T * SP.inv() * xiv)[0])
qH = k1 ** 2 / h1 + k2 ** 2 / h2 + k3 ** 2 / h3
sm_res = sp.simplify(sigXi - qH / (1 + G * qH))
chi = qH / (1 + G * qH) + mu ** 2 / K
disp = sp.together(rho * (k2s / chi - K))
detW = sp.expand(det.subs(om, sp.sqrt(W2)))
pol = sp.Poly(sp.numer(sp.together(detW)), W2)
roots_W = sp.roots(pol)
nz = [sp.simplify(r) for r in roots_W if sp.simplify(r) != 0]
res_disp = [sp.simplify(sp.together(r - disp)) for r in nz]
zero_mult = roots_W.get(sp.Integer(0), 0)
ok_s2 = len(nz) == 1 and res_disp[0] == 0
RES["S2"] = dict(det=str(det), nonzero_roots=[str(r) for r in nz], zero_root_multiplicity=int(zero_mult),
                 residual_vs_rho_k2_over_chi_minus_K=[str(r) for r in res_disp], sherman_morrison_residual=str(sm_res))
check("S2", ok_s2 and sm_res == 0,
      f"5-field plane-wave det, H = diag(h1,h2,h3), general xi, G, mu, rho: degree {pol.degree()} in omega^2; omega^2 = 0 root "
      f"multiplicity {zero_mult}; the one non-zero root minus rho (k^2/chi - K), chi = xi.(H + G xi xi^T)^-1.xi + mu^2/K: "
      f"{[str(r) for r in res_disp]}; Sherman-Morrison xi.S_P^-1.xi = qH/(1 + G qH): residual {sm_res}")
P(f"  [S2 {time.time() - T0:.0f}s]")

# ------------------------------------------------------------------------------------------------------ S3
s_, e1, e2, e3 = sp.symbols("s e1 e2 e3", positive=True)
scal = {k1: s_ * e1, k2: s_ * e2, k3: s_ * e3}
Gp = sp.Symbol("Gp", positive=True); rp = sp.Symbol("rhop", positive=True); mup = sp.Symbol("mup", nonnegative=True)
dsc = sp.simplify(disp.subs({G: Gp, rho: rp, mu: mup}).subs(scal) / s_ ** 2)
lead = sp.simplify(sp.limit(dsc, s_, sp.oo))
lead_expect = rp * Gp * K / (K + Gp * mup ** 2)
lead_res = sp.simplify(lead - lead_expect * 1)                 # independent of the direction e
lead_dir_free = all(sp.diff(lead, v) == 0 for v in (e1, e2, e3, h1, h2, h3)) if lead_res == 0 else False
# with |e| = 1 the limit carries (e1^2+e2^2+e3^2); check the normalised form
lead_n = sp.simplify(lead.subs(e3, sp.sqrt(1 - e1 ** 2 - e2 ** 2)))
lead_res_n = sp.simplify(lead_n - lead_expect)
# mu = 0 decomposition: Omega^2 = rho [G k^2 + (k^2/qH - K)]
dec_res = sp.simplify(sp.together(disp.subs(mu, 0) - rho * (G * k2s + (k2s / qH - K))))
# k^2/qH - K >= 0 under h_i >= K: k^2 - K qH = sum xi_i^2 (1 - K/h_i)
lem_res = sp.simplify(sp.expand(k2s - K * qH - sum(v ** 2 * (1 - K / hh) for v, hh in ((k1, h1), (k2, h2), (k3, h3)))))
# G = 0 (Theta = 0, q <= 0): the root is order zero, rho K (M_xi - 1)
g0 = sp.simplify(sp.limit(disp.subs({G: 0, mu: 0}).subs(scal) / s_ ** 2, s_, sp.oo))
# K2b: V3X W4c-c-sym form at mu = 0
k2b_res = sp.simplify(sp.together(disp.subs(mu, 0) - (rho * k2s * (G + 1 / qH) - K * rho)))
# K2c: FBR1 D2 / V3X b0 uniaxial form with mu
MT, ML, th_, kk = sp.symbols("M_T M_L theta k", positive=True)
uni = {h1: K * MT, h2: K * MT, h3: K * ML, k1: kk * sp.sin(th_), k2: 0, k3: kk * sp.cos(th_)}
Mth = 1 / (sp.cos(th_) ** 2 / ML + sp.sin(th_) ** 2 / MT)
chi_b0 = kk ** 2 / (K * Mth + G * kk ** 2) + mu ** 2 / K
k2c_res = sp.simplify(sp.together(disp.subs(uni) - rho * (kk ** 2 / chi_b0 - K)))
ok_s3 = lead_res_n == 0 and dec_res == 0 and lem_res == 0
RES["S3"] = dict(principal_limit=str(lead), principal_limit_unit_xi=str(lead_n), expected=str(lead_expect),
                 mu0_decomposition_residual=str(dec_res), lemma_k2_minus_KqH_residual=str(lem_res),
                 G0_order0_limit=str(g0),
                 inequalities=["I1 K > 0", "I2 gamma_L > 0", "I3 f''(q) >= 0 for all q, > 0 for q > 0", "I4 h_i >= K (M_T, M_L >= 1)",
                               "I5 rho_tau > 0", "I6 mu^2 >= 0"],
                 reduction=["G1: gamma_L Theta (xi.dP)^2 >= 0 <= I2, I3",
                            "G2: v.(H + G xi xi^T).v = sum h_i v_i^2 + G (xi.v)^2 >= K |v|^2 > 0 <= I1, I4, G >= 0",
                            "G3: xi.S_P^-1.xi = qH/(1 + G qH) > 0 <= I1, I4, G >= 0, xi != 0",
                            "G4: rho_tau |xi|^2 > 0 <= I5",
                            "G5: c^2 = rho G K/(K + G mu^2) > 0 <= I1, I2, I3 (q > 0), I5, I6; mu = 0 full root rho [G k^2 + sum xi_i^2 (1 - K/h_i)/qH ...] >= rho G k^2 > 0"])
check("S3", ok_s3, f"principal limit Omega^2/|xi|^2 -> {lead_n} for every unit xi (expected rho G K/(K + G mu^2); residual {lead_res_n}; "
      f"no h, no direction); mu = 0: Omega^2 = rho [G k^2 + (k^2/qH - K)] (residual {dec_res}); k^2 - K qH = sum xi_i^2 (1 - K/h_i) "
      f"(residual {lem_res}) >= 0 under h_i >= K; G = 0 (q <= 0): lim Omega^2/|xi|^2 = {g0} (no |xi|^2 term: the root is order 0, degenerate)")
check("K2b", k2b_res == 0 and k2c_res == 0,
      f"Pi^6 term off (G = gamma_L Theta, Theta = 1): root = rho |xi|^2 (gamma_L + 1/(xi.H^-1.xi)) - K rho (V3X W4c-c-sym) residual {k2b_res}; "
      f"uniaxial H with mu = FBR1 D2 / V3X b0 rho (k^2/chi - K) residual {k2c_res}")
P(f"  [S3 {time.time() - T0:.0f}s]")

# ------------------------------------------------------------------------------------------------------ S4: the blend
form = json.load(open(os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay", "form.json")))
q = sp.Symbol("q", real=True)
pieces = [(sp.Rational(lo), sp.Rational(hi), sp.sympify(e, locals={"q": q})) for lo, hi, e in form["pieces"]]
s4 = []
ok_s4 = True
mp.mp.dps = 50
fmax = sp.Integer(0)
for lo, hi, e in pieces:
    pol_ = sp.Poly(sp.expand(e), q)
    nroots_closed = pol_.count_roots(lo, hi)             # roots in [lo, hi] (sympy: closed interval)
    v_lo, v_hi = e.subs(q, lo), e.subs(q, hi)
    # interior minimum: real roots of f''' in (lo, hi)
    d1 = sp.Poly(sp.diff(e, q), q)
    crit = [r for r in d1.real_roots() if lo < r < hi]
    cvals = [(sp.N(r, 30), sp.N(e.subs(q, r), 30)) for r in crit]
    cand = [(sp.N(lo, 30), sp.N(v_lo, 30)), (sp.N(hi, 30), sp.N(v_hi, 30))] + cvals
    qmin, vmin = min(cand, key=lambda c: c[1])
    qmx, vmx = max(cand, key=lambda c: c[1])
    fmax = max(fmax, vmx)
    if lo == 0:
        ok_piece = nroots_closed >= 1 and v_lo == 0 and pol_.count_roots(sp.Rational(1, 10 ** 30), hi) == 0 and v_hi > 0
        note = "zero only at q = 0 (f'' = A q^4)"
    else:
        ok_piece = nroots_closed == 0 and v_lo > 0 and v_hi > 0
        note = "no root in the closed piece, both ends > 0"
    ok_s4 &= bool(ok_piece)
    s4.append(dict(lo=str(lo), hi=str(hi), degree=pol_.degree(), roots_in_closed_piece=int(nroots_closed),
                   f2_lo=str(v_lo), f2_hi=str(v_hi), f2_lo_float=float(v_lo), f2_hi_float=float(v_hi),
                   min_at=str(qmin), min_value=str(vmin), max_at=str(qmx), max_value=str(vmx), ok=bool(ok_piece), note=note))
# continuity of f'' at the knots and at q = 1 (value 1), q = 0 (value 0)
knots = [(pieces[i][2].subs(q, pieces[i][1]), pieces[i + 1][2].subs(q, pieces[i + 1][0])) for i in range(len(pieces) - 1)]
cont = all(sp.simplify(a_ - b_) == 0 for a_, b_ in knots)
at1 = pieces[-1][2].subs(q, 1)
A4 = sp.Poly(pieces[0][2], q).coeff_monomial(q ** 4)
ok_s4 &= cont and at1 == 1 and A4 == sp.Rational(734183424, 8922115)
glob_min_pos = min((p_ for p_ in s4 if p_["lo"] != "0"), key=lambda p_: float(p_["min_value"]))
RES["S4"] = dict(pieces=s4, continuity_at_knots=cont, f2_at_1=str(at1), A_first_piece=str(A4), f2_max=str(fmax),
                 f2_below_0="0 (f = 0 for q <= 0)", f2_above_1="1 (f = q^2/2)",
                 smallest_interior_min=dict(at=glob_min_pos["min_at"], value=glob_min_pos["min_value"]))
check("S4", ok_s4, f"blend f'' (form.json, 4 exact pieces): piece 1 = {A4} q^4 (zero only at 0); pieces 2-4: no real root in the "
      f"closed piece, ends > 0 (exact Sturm count); f'' continuous at the knots {cont}, f''(1-) = {at1}; f'' = 0 for q <= 0, 1 for "
      f"q >= 1: so f'' >= 0 for every real q and f'' > 0 for every q > 0 (I3, exact). Smallest interior minimum "
      f"{float(glob_min_pos['min_value']):.6g} at q = {float(glob_min_pos['min_at']):.6f}; max f'' {float(fmax):.6g}")
for p_ in s4:
    P(f"    piece ({p_['lo']}, {p_['hi']}] deg {p_['degree']}: roots in closed piece {p_['roots_in_closed_piece']}; f'' ends "
      f"{p_['f2_lo_float']:.6g} / {p_['f2_hi_float']:.6g}; min {float(p_['min_value']):.6g} at {float(p_['min_at']):.6f}; "
      f"max {float(p_['max_value']):.6g}")
P(f"  [S4 {time.time() - T0:.0f}s]")

# ------------------------------------------------------------------------------------------------------ twins (algebraic)
# TW2: wrong-sign Pi^6 (G < 0, i.e. Theta = -f''): the principal coefficient is negative for every direction
tw2 = sp.simplify(lead_expect.subs(Gp, -Gp))                  # rho (-G) K / (K - G mu^2)
inst = {rp: 1, Gp: sp.Rational(1, 2), K: 1, mup: 0}
tw2_val = tw2.subs(inst)
tw2_val_mu = sp.simplify(tw2.subs({rp: 1, Gp: sp.Rational(1, 2), K: 1, mup: 1}))   # K - G mu^2 = 1/2 > 0: still negative
# a full-root instance: G = -1/2, rho = 1, K = 1, h = 1, mu = 0, xi = (10,0,0): Omega^2 = 1 [-(1/2) 100 + 0] < 0
tw2_root = sp.simplify(disp.subs({G: -sp.Rational(1, 2), rho: 1, K: 1, mu: 0, h1: 1, h2: 1, h3: 1, k1: 10, k2: 0, k3: 0}))
ok_tw2 = tw2_val < 0 and tw2_val_mu < 0 and tw2_root < 0
check("TW2-alg", ok_tw2, f"wrong-sign Pi^6 (Theta -> -f''): principal coefficient {tw2} -> {tw2_val} (mu = 0), {tw2_val_mu} (mu = 1, "
      f"K - G mu^2 > 0); full root at G = -1/2, rho = K = h = 1, xi = (10,0,0): {tw2_root} < 0 (bites)")
# TW3: h < K (non-convex W): mu = 0, G small, the full root is negative for some xi
tw3_root = sp.simplify(disp.subs({G: sp.Rational(1, 1000), rho: 1, K: 1, mu: 0, h1: sp.Rational(1, 2), h2: 1, h3: 1, k1: 1, k2: 0, k3: 0}))
check("TW3-alg", tw3_root < 0, f"h1 = K/2 < K, G = 1/1000, rho = K = 1, mu = 0, xi = (1,0,0): full root {tw3_root} < 0 "
      f"(counter-instance: I4 is needed for G5's full-root line at mu = 0)")
RES["twins"] = dict(TW2_principal=str(tw2), TW2_value=str(tw2_val), TW2_value_mu1=str(tw2_val_mu), TW2_root=str(tw2_root),
                    TW3_root=str(tw3_root))

RES["seconds"] = round(time.time() - T0, 1)
npass = sum(CHK.values())
P(f"H2N1 route (i): {npass}/{len(CHK)} checks PASS ({RES['seconds']} s)")
json.dump(RES, open(os.path.join(HERE, "h2n1_symbol.json"), "w"), indent=1)
open(os.path.join(HERE, "h2n1_symbol.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if npass == len(CHK) else 1)
