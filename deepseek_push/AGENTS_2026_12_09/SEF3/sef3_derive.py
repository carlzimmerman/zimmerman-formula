#!/usr/bin/env python3
"""SEF3 stage A: the quadratic action of the C5/khronon screen with SEF2's bare cross term q = 2u A.Dchi.

Fields: Phi (lapse / physical potential), a = xidot (the clock's shift, the only time derivative), chi (the C5
field), T (the screen key, a composite auxiliary, T = c^2 sqrt((2/3) X^TF.X^TF) + T_host).

Frozen-Fourier k = 1 units as in SEF2/SFR1 (4 pi G = 1), every term carrying an overall k^2.
Outputs: kinetic matrix M, det M, reduced symbol K_kin, static law, the S' operator, and the exact statement of
what the cross term does to the static equations.
    python3 sef3_derive.py   ->  sef3_derive.out / sef3_derive.json
Information only. Adopts nothing, changes no gate word. kappa = 1/2, 5.41, ell FITTED. Footings never pooled.
"""
import os, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, RES = [], {}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


Ph, a, ch, m, F2, w, rho, u = sp.symbols('Phi a chi m F2 w rho u', real=True)
kap = 2 * u - u ** 2
K0 = sp.simplify(kap / (1 - kap))
lam = sp.symbols('lambda_s', positive=True)

# ---------------------------------------------------------------- A. kinetic matrix
P("== A. Kinetic matrix in (Phi, a, chi), k = 1 ==")
# L/k^2 = -Phi^2 + (Phi - a - chi)^2 + w F^2 chi^2 + 2 u (Phi - a) chi
L = -Ph ** 2 + (Ph - a - ch) ** 2 + w * F2 * ch ** 2 + 2 * u * (Ph - a) * ch
P(f"  L/k^2 = {sp.expand(L)}")
M = sp.Matrix(3, 3, lambda i, j: sp.expand(sp.diff(L, [Ph, a, ch][i], [Ph, a, ch][j])) / 2)
P(f"  M (basis Phi, a, chi) = {M.tolist()}")
det = sp.factor(sp.simplify(M.det()))
P(f"  det M = {det}   (-(w F^2 + kappa), kappa = 2u - u^2)")
RES['detM'] = str(det)
RES['detM_plus'] = str(sp.simplify(det + (w * F2 + kap)))

# a = xidot is NOT varied (it is the external clock velocity, SEF2's `a`). Eliminate the auxiliary Phi and chi.
eqP = sp.expand(sp.diff(L, Ph))
eqC = sp.expand(sp.diff(L, ch))
P(f"  Phi equation (a constraint, M_PhiPhi = 0): {eqP} = 0")
P(f"  chi equation: {eqC} = 0")
sol = sp.solve([eqP, eqC], [Ph, ch], dict=True)[0]
P(f"  ->  chi = {sp.factor(sp.simplify(sol[ch]))},  Phi = {sp.factor(sp.simplify(sol[Ph]))}")
L3 = sp.expand(L.subs(sol))
Kkin = sp.simplify(sp.expand(L3) / a ** 2)
P(f"  after chi: L/k^2 = a^2 * ({sp.factor(Kkin)})")
chkK = sp.simplify(Kkin - (K0 + (1 + K0) * w * F2))
P(f"  K_kin/k^2 = K0 + (1+K0) w F^2 ?  residual {chkK}   (K0 = kappa/(1-kappa) = {K0})")
RES['Kkin'] = str(sp.factor(Kkin))
RES['Kkin_check'] = str(chkK)

# inertia of M on the constraint surface: sign of the reduced symbol
P("  ghost test: the only reduced kinetic entry is K_kin; K_kin > 0 on F^2 in [0,1]")
P("    iff kappa > 0 and F^2 >= 0 and w > 0  ->  0 < u < 1.")
P(f"    at F^2 = 0: K_kin = {sp.simplify(K0)};  at F^2 = 1: K_kin = {sp.simplify(K0 + (1 + K0) * w)}")
for uv in (-0.1, 0.0, 1e-6, 0.5, 0.999, 1.0, 1.2):
    kv = 2 * uv - uv ** 2
    k0v = kv / (1 - kv) if abs(1 - kv) > 1e-300 else float('inf')
    P(f"    u = {uv:+.6g}: kappa = {kv:+.6g}, K0 = {k0v:+.6g}, {'GHOST' if k0v < 0 else 'no ghost'}")
def _k0(uv):
    kv = 2 * uv - uv ** 2
    return (kv, (kv / (1 - kv)) if abs(1 - kv) > 1e-300 else float('inf'))


RES['u_sweep'] = {str(uv): _k0(uv) for uv in (-0.1, 0.0, 1e-6, 5e-6, 1.25e-5, 0.5, 0.999, 1.2, 1.9, 2.1)}

# inertia of the full 3x3 (needed because det M > 0 alone does not settle it)
P("  full 3x3 inertia: negative eigenvalue count of M over (F^2, w, u)")
neg = []
for fv in (0.0, 0.5, 1.0):
    for wv in (0.3084, 0.3588):
        for uv in (-0.1, 0.0, 1e-6, 5e-6, 1.25e-5, 0.5, 0.999):
            Mv = M.subs({F2: fv, w: wv, u: uv})
            ev = Mv.eigenvals()
            nneg = sum((1 if sp.re(e) < 0 else 0) * n for e, n in ev.items() if abs(sp.im(e)) < 1e-12)
            neg.append((fv, wv, uv, nneg))
for uv in (-0.1, 0.0, 1e-6, 5e-6, 1.25e-5, 0.5, 0.999):
    counts = sorted(set(x[3] for x in neg if x[2] == uv))
    P(f"    u = {uv:+.6g}: negative-eigenvalue counts {counts} on the (F^2, w) grid")
RES['inertia_neg_counts'] = {str(uv): sorted(set(x[3] for x in neg if x[2] == uv))
                             for uv in (-0.1, 0.0, 1e-6, 5e-6, 1.25e-5, 0.5, 0.999)}

# ---------------------------------------------------------------- B. static equations and the exact law
P("\n== B. Static equations (k = 1, 4 pi G = 1) ==")
# the chi^2 coefficient's VALUE takes the secant m; its VARIATION takes the tangent w (SEF2's split)
Ls = -Ph ** 2 + (Ph - a - ch) ** 2 + m * F2 * ch ** 2 + 2 * u * (Ph - a) * ch + 2 * Ph * rho
eq1 = sp.expand(sp.diff(Ls, Ph))
eq2_v = sp.expand(sp.diff(Ls, ch))                     # value (secant)
eq2 = eq2_v.subs(2 * m * F2 * ch, 2 * w * F2 * ch)     # tangent
P(f"  d/dPhi (value, secant):  {eq1} = 0")
P(f"  d/dchi (variation, tangent):  {eq2} = 0")
s1 = sp.solve(eq1, ch)[0]
P(f"  chi = {sp.factor(s1)}")
s2 = sp.simplify(sp.solve(eq2.subs(ch, s1), Ph)[0])
P(f"  Phi = {sp.factor(s2)}")
s2a = sp.simplify(s2.subs(a, 0))
P(f"  static (a = 0): Phi = {sp.factor(s2a)}")
chk = sp.simplify(s2a / (rho * (1 + m * F2) / (1 - u) ** 2) - 1)
P(f"  Phi / [rho (1 + m F^2)/(1-u)^2] - 1 = {chk}   (secant value; SEF2's exact law)")
RES['static_law'] = str(sp.factor(s2a))
RES['static_law_check'] = str(chk)
# the value relation with the secant (SEF2's law is the value relation, w=m)
s2m = sp.simplify(sp.solve(eq2_v.subs(ch, s1), Ph)[0].subs(a, 0))
P(f"  with the secant in the value: Phi = {sp.factor(s2m)};  residual {sp.simplify(s2m / (rho * (1 + m * F2) / (1 - u) ** 2) - 1)}")
RES['static_law_secant'] = str(sp.factor(s2m))
# the same with the screen: m F^2 -> S0 m F^2
S0 = sp.symbols('S0', positive=True)
Ls2 = -Ph ** 2 + (Ph - a - ch) ** 2 + S0 * m * F2 * ch ** 2 + 2 * u * (Ph - a) * ch + 2 * Ph * rho
s1s = sp.solve(sp.diff(Ls2, Ph), ch)[0]
eq2s_v = sp.diff(Ls2, ch)
eq2s = eq2s_v.subs(2 * S0 * m * F2 * ch, 2 * S0 * w * F2 * ch)
s2s = sp.simplify(sp.solve(eq2s.subs(ch, s1s), Ph)[0].subs(a, 0))
s2s_m = sp.simplify(sp.solve(eq2s_v.subs(ch, s1s), Ph)[0].subs(a, 0))
P(f"  with the screen S0 (secant value): Phi = {sp.factor(s2s_m)}")
RES['static_law_screen'] = str(sp.factor(s2s_m))
r0 = sp.simplify(s2s_m.subs(u, 0))
P(f"  ratio to the u = 0 carrier: {sp.factor(sp.simplify(s2s_m / r0))}   (chi -> chi/(1-u), Phi -> Phi/(1-u)^2, same S0)")
RES['static_rescale'] = str(sp.factor(sp.simplify(s2s_m / r0)))

# position-space form: the two Laplacians
P("\n  position space (standard 4 pi G = 1, laplacian -> k^2, chi = phi_N):")
P("    laplacian chi = rho/(1-u)")
P("    (1-u) laplacian Phi = div[ S(T) nu(|grad chi|/a0) grad chi ] + S' term")
P("  so grad chi = grad phi_N/(1-u) and the S' term's coefficient carries no u.")

# ---------------------------------------------------------------- C. the screen's key variation
P("\n== C. Screen expansion: the S' operator and what the cross term can touch ==")
P("  delta[S W_Q] = S * 2m G_i d_i(dchi)  +  S' W_Q * (2/3)(c^2/K) X^TF_ij d_i d_j(dchi)")
P("  delta S / delta(dchi) = -2 d_i[S m G_i]  +  (2/3) d_i d_j[ S' W_Q c^2 X^TF_ij / K ]")
P("  rank: the first is a vector divergence (one derivative, rank 1 in the background field), the second")
P("  a double divergence of a traceless tensor (two derivatives, l = 0 + l = 2).  Different operators.")
P("  the cross term q = 2u A.Dchi contributes 2u d_i(Phi - xidot) d_i(dchi): a vector contraction only,")
P("  and with the background A = grad Phi_b it is 2u G_i d_i(dchi), i.e. the SAME vector rank as the")
P("  template's first term - not as the S' term.")
P("  -> the S' operator's coefficient has NO u in it. The cross term cannot change it except by rescaling chi.")

P("\n  cancellation would require  2 u(x) G_i = -(2/3) d_j[ S'(K) W_Q c^2 X^TF_ij / K ]  for every i,")
P("  i.e. u(x) = -d_j[ S'(K) W_Q X^TF_ij / K ] / (3 G_i).  Section D computes that ratio at the Sun and in a binary.")

# ---------------------------------------------------------------- D. dispersion with the floor
P("\n== D. Dispersion relation with the SEF2 floor ==")
rho_t, ls = sp.symbols('rho_tilde lambda_s', real=True)
# K_kin dt^2 + (rho~ k^2 + lambda_s c^2 k^4) = 0
k2, cc = sp.symbols('k^2 c^2', positive=True)
dis = sp.simplify(-(rho_t * k2 + ls * cc * k2 ** 2) / (k2 * (K0 + (1 + K0) * w * F2)))
P(f"  omega^2 = (rho~ k^2 + lambda_s c^2 k^4) / (k^2 [K0 + (1+K0) w F^2]) = {dis}")
P("  F^2 -> 0 (outside the filter): omega^2 -> rho~/K0 + lambda_s c^2 k^2/K0  (both bounded)")
P("  without the floor (K0 = 0): omega^2 -> rho~/(w F^2) -> -infinity, SFR1's unbounded growth")
RES['dispersion'] = str(dis)

json.dump(RES, open(os.path.join(HERE, 'sef3_derive.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'sef3_derive.out'), 'w').write("\n".join(OUT) + "\n")
