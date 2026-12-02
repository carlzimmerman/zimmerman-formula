#!/usr/bin/env python3
"""famE / e0_bde_static.py -- the static weak-field limit of the published family-E precedent, derived, not assumed.

Babichev, Deffayet & Esposito-Farese 2011 (BDE11), "Improving relativistic MOND with Galileon k-mouflage",
PRD 84, 061502(R), arXiv:1106.2538 (read at the arXiv HTML; PROVISIONAL look-up):
    S = (c^3/4 pi G) Int sqrt(-g) [ R/4 - (eps/2) s - (c^2/3 a0) s sqrt|s|
                                    - (k/3) eps^{abcd} eps^{mnrs} phi_a phi_m phi_{;bn} R_{cdrs} ] + S_m[g~],
    s = g^{mn} phi_m phi_n,   g~ = e^{-2 phi} g - 2 sinh(2 phi) U U   (TeVeS-type disformal coupling, U a unit timelike vector).
Its eq. (8) (spherical, static, Schwarzschild background): (4 k r_s / r^2) phi'^2 + (r^2 c^2/a0) phi'^2 + eps r^2 phi' = r_s/2.

What this script does (exact symbolic algebra, sympy):
 A1  the Galileon term on a static weak-field background, reduced from 4D to 3D. Only R_{0m0n} = tidal tensor of the
     Newtonian potential survives at first order; the reduction is compared with the closed 3D form
         l(phi; e) = -|grad phi|^2 (H:e) + 2 grad phi.H.e.grad phi - tr(H) grad phi.e.grad phi,
     H = Hessian of phi, e = Hessian of the Newtonian potential (in units of c^2).
 A2  the spherical first integral: the 3D form reproduces the published eq. (8) coefficient 4 k r_s/r^2 (the overall
     sign of the Riemann convention is fixed by requiring the published screening sign; the relative structure is not).
 A3  the Euler-Lagrange equation in jet form: third derivatives of phi cancel (second-order, Galileon structure).
 A4  linearisation: the principal symbol of the perturbation operator, written out for later scripts (pickled lambdas
     are not used; the coefficient formulas are re-derived on import by e_common.py).
Units used downstream: G M = a0 = 1 (lengths in r_M = sqrt(GM/a0)), chi = c^2 phi in units of a0 r_M; then the static
Lagrangian is  L = -(eps/2)|p|^2 - (1/3)|p|^3 - (rV^4/6) l(chi; e1),  e1 = Hess(-1/r),  rV^4 = 8 k G M a0 / c^4.
kappa = 1/2 FITTED. Footings never pooled. No DR4 number is used.

Usage: python3 e0_bde_static.py [--twin]   (twin: drops the factor 2 of the middle term of l; A1/A2 must fail)
"""
import itertools
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
TWIN = "--twin" in sys.argv
CHECKS = []


def check(label, ok, detail=""):
    CHECKS.append((label, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}  {detail}")


x, y, z, lam = sp.symbols("x y z lambda", real=True)
X3 = (x, y, z)
Psi = sp.Function("Psi")(x, y, z)
phi = sp.Function("phi")(x, y, z)
coords = (sp.Symbol("t"),) + X3

# ---------------------------------------------------------------- A1: 4D -> 3D reduction at first order in Psi
# metric g = eta + h, eta = diag(-1,1,1,1), h_00 = -2 lam Psi, h_ij = -2 lam Psi delta_ij  (static weak field, c = 1)
eta = sp.diag(-1, 1, 1, 1)
h = sp.zeros(4, 4)
h[0, 0] = -2 * lam * Psi
for i in range(1, 4):
    h[i, i] = -2 * lam * Psi


def d(f, a):
    return 0 if a == 0 else sp.diff(f, coords[a])


# linearised Riemann R_{abcd} = 1/2 (h_ad,bc + h_bc,ad - h_ac,bd - h_bd,ac)
def Riem(a, b, c, dd):
    return sp.Rational(1, 2) * (d(d(h[a, dd], b), c) + d(d(h[b, c], a), dd) - d(d(h[a, c], b), dd) - d(d(h[b, dd], a), c))


Rc = {}
for a, b, c, dd in itertools.product(range(4), repeat=4):
    Rc[(a, b, c, dd)] = sp.simplify(Riem(a, b, c, dd))

dphi = [0] + [sp.diff(phi, v) for v in X3]                       # static: phi_0 = 0
ddphi = [[0] * 4 for _ in range(4)]                               # phi_{;bn} at zeroth order (Gamma terms x R are O(lam^2))
for i in range(1, 4):
    for j in range(1, 4):
        ddphi[i][j] = sp.diff(phi, X3[i - 1], X3[j - 1])

perms = [(p, sp.combinatorics.Permutation(list(p)).signature()) for p in itertools.permutations(range(4))]
Lgal = 0
for (pa, sa) in perms:
    al, be, ga, de = pa
    if dphi[al] == 0 or ddphi[be][0] == 0 and be == 0:
        pass
    for (pm, sm) in perms:
        mu, nu, rh, si = pm
        term = dphi[al] * dphi[mu] * ddphi[be][nu] * Rc[(ga, de, rh, si)]
        if term != 0:
            Lgal += sa * sm * term
Lgal = sp.expand(Lgal)
# closed 3D form with e = Hess(Psi)
p = sp.Matrix([sp.diff(phi, v) for v in X3])
H = sp.Matrix(3, 3, lambda i, j: sp.diff(phi, X3[i], X3[j]))
E = sp.Matrix(3, 3, lambda i, j: sp.diff(Psi, X3[i], X3[j]))
mid = 1 if TWIN else 2
ell = -(p.dot(p)) * sum(H[i, j] * E[i, j] for i in range(3) for j in range(3)) \
    + mid * (p.T * H * E * p)[0, 0] - H.trace() * (p.T * E * p)[0, 0]
# the reduction holds in vacuum (lap Psi = 0); impose it by replacing Psi_zz -> -Psi_xx - Psi_yy
lapsub = {sp.diff(Psi, z, 2): -sp.diff(Psi, x, 2) - sp.diff(Psi, y, 2)}
Lg_vac = sp.expand(Lgal.subs(lapsub))
ell_vac = sp.expand(ell.subs(lapsub))
# find C with Lgal = C * lam * ell  (both cubic in phi derivatives, linear in Psi'')
ratio = None
for term in sp.Add.make_args(ell_vac):
    c_ell = term.as_coeff_Mul()[0]
    mono = term / c_ell
    c_L = sp.expand(Lg_vac).coeff(mono) if False else None
    break
# robust: solve C from a least-squares-free identity test at random symbolic substitution
C = sp.Symbol("C")
diffexpr = sp.expand(Lg_vac - C * lam * ell_vac)
Csol = sp.solve(sp.Poly(diffexpr, *[a for a in diffexpr.atoms(sp.Derivative)]).coeffs()[0], C)
Cval = Csol[0] if Csol else None
resid = sp.simplify(sp.expand(Lg_vac - Cval * lam * ell_vac)) if Cval is not None else None
print("A1  4D Galileon term on the static weak-field background, reduced to 3D:")
print(f"    eps eps phi_a phi_m phi_bn R_cdrs = C * l(phi; Hess Psi) with C = {Cval}  (vacuum lap Psi = 0)")
check("A1 the 4D -> 3D reduction equals C x l(phi; e) exactly (residual 0)", resid == 0, f"residual {resid}")

# ---------------------------------------------------------------- A2: spherical first integral vs BDE11 eq. (8)
r, rs, k = sp.symbols("r r_s k", positive=True)
f = sp.Function("f")
# spherical: phi = f(r), Psi = -rs/(2r); evaluate l at a point on the z axis is not general -> use spherical formulas:
# grad phi = f' rhat, H = f'' rr + (f'/r) P, e = e_r rr + e_t P with e_r = Psi'', e_t = Psi'/r
fp, fpp = sp.symbols("fp fpp")
Psi_r = -rs / (2 * r)
e_r = sp.diff(Psi_r, r, 2)
e_t = sp.diff(Psi_r, r) / r
Hrr, Htt = fpp, fp / r
HE = Hrr * e_r + 2 * Htt * e_t
pHEp = fp * Hrr * e_r * fp
ell_sph = sp.simplify(-fp ** 2 * HE + mid * pHEp - (Hrr + 2 * Htt) * fp ** 2 * e_r)
print(f"A2  spherical: l = {ell_sph}")
# full scalar Lagrangian (per c^3/4 pi G): L = -(eps/2) fp^2 - (c^2/3a0) fp^3 - (k/3) C l ; radial EL flux F = -d(r^2 L)/d fp
eps_, c, a0 = sp.symbols("epsilon c a_0", positive=True)
Lsph = -(eps_ / 2) * fp ** 2 - (c ** 2 / (3 * a0)) * fp ** 3 - (k / 3) * Cval * ell_sph
flux = sp.simplify(-sp.diff(r ** 2 * Lsph, fp))
print(f"    radial flux r^2 dL/dphi' (sign: source positive) = {sp.expand(flux)}")
target = 4 * k * rs / r ** 2 * fp ** 2 + r ** 2 * c ** 2 / a0 * fp ** 2 + eps_ * r ** 2 * fp
sgn_fix = None
for sgn in (1, -1):
    # the Riemann sign convention flips the Galileon term only
    Ltry = -(eps_ / 2) * fp ** 2 - (c ** 2 / (3 * a0)) * fp ** 3 - sgn * (k / 3) * Cval * ell_sph
    ftry = sp.simplify(-sp.diff(r ** 2 * Ltry, fp))
    if sp.simplify(ftry - target) == 0:
        sgn_fix = sgn
check("A2 with the Riemann sign that screens, the flux is BDE11 eq. (8): 4 k r_s/r^2 phi'^2 + r^2 c^2/a0 phi'^2 + eps r^2 phi'",
      sgn_fix is not None, f"sign factor {sgn_fix}")
# the published small-distance solution phi' = r / sqrt(8k)
sol = sp.solve(sp.Eq(4 * k * rs / r ** 2 * fp ** 2, rs / 2), fp)
check("A2b small-distance solution phi' = r/sqrt(8k) (published, M-independent)",
      any(sp.simplify(s_ - r / sp.sqrt(8 * k)) == 0 for s_ in sol), f"{sol}")

# ---------------------------------------------------------------- A3: Euler-Lagrange in jet form; third derivatives cancel
# jet symbols
P = sp.symbols("p1:4")
Hs = {}
for i in range(3):
    for j in range(i, 3):
        Hs[(i, j)] = Hs[(j, i)] = sp.Symbol(f"h{i+1}{j+1}")
T3 = {}
for i in range(3):
    for j in range(3):
        for l in range(3):
            key = tuple(sorted((i, j, l)))
            T3[(i, j, l)] = sp.Symbol("t" + "".join(str(q + 1) for q in key))
e2 = {}
for i in range(3):
    for j in range(i, 3):
        e2[(i, j)] = e2[(j, i)] = sp.Symbol(f"e{i+1}{j+1}")
e3 = {}
for i in range(3):
    for j in range(3):
        for l in range(3):
            key = tuple(sorted((i, j, l)))
            e3[(i, j, l)] = sp.Symbol("de" + "".join(str(q + 1) for q in key))
e4 = {}
for i, j, l, m in itertools.product(range(3), repeat=4):
    key = tuple(sorted((i, j, l, m)))
    e4[(i, j, l, m)] = sp.Symbol("dde" + "".join(str(q + 1) for q in key))
Pm = sp.Matrix(P)
Hm = sp.Matrix(3, 3, lambda i, j: Hs[(i, j)])
Em = sp.Matrix(3, 3, lambda i, j: e2[(i, j)])
ell_jet = -(Pm.dot(Pm)) * sum(Hm[i, j] * Em[i, j] for i in range(3) for j in range(3)) \
    + mid * (Pm.T * Hm * Em * Pm)[0, 0] - Hm.trace() * (Pm.T * Em * Pm)[0, 0]


def Dtot(expr, a):
    """total derivative d/dx_a on the jet (phi derivatives up to third order, e up to fourth)."""
    out = 0
    for i in range(3):
        out += sp.diff(expr, P[i]) * Hs[(i, a)]
    for i in range(3):
        for j in range(i, 3):
            out += sp.diff(expr, Hs[(i, j)]) * T3[(i, j, a)]
    for i in range(3):
        for j in range(i, 3):
            out += sp.diff(expr, e2[(i, j)]) * e3[(i, j, a)]
    seen = set()
    for i in range(3):
        for j in range(3):
            for l in range(3):
                key = tuple(sorted((i, j, l)))
                if key in seen:
                    continue
                seen.add(key)
                out += sp.diff(expr, e3[(i, j, l)]) * e4[(i, j, l, a)]
    return out


def dL_dH(expr, i, j):
    s_ = sp.diff(expr, Hs[(i, j)])
    return s_ if i == j else s_ / 2          # symmetric-matrix derivative convention


EL = 0
for i in range(3):
    EL += -Dtot(sp.diff(ell_jet, P[i]), i)
for i in range(3):
    for j in range(3):
        EL += Dtot(Dtot(dL_dH(ell_jet, i, j), i), j)
EL = sp.expand(EL)
# vacuum: tr e = 0 and its derivatives
vac = {e2[(2, 2)]: -e2[(0, 0)] - e2[(1, 1)]}
for i in range(3):
    vac[e3[(i, 2, 2)]] = -e3[(i, 0, 0)] - e3[(i, 1, 1)]
for i in range(3):
    for j in range(3):
        vac[e4[(i, j, 2, 2)]] = -e4[(i, j, 0, 0)] - e4[(i, j, 1, 1)]
EL_v = sp.expand(EL.subs(vac))
third = [s_ for s_ in EL_v.free_symbols if s_.name.startswith("t")]
check("A3 Euler-Lagrange of l is second order (all third derivatives of phi cancel, vacuum)", len(third) == 0,
      f"third-derivative symbols left: {sorted(s_.name for s_ in third)}")
json.dump({"EL_galileon_jet": sp.srepr(EL_v), "C_reduction": str(Cval), "riemann_sign_fix": sgn_fix,
           "note": "EL of l(phi;e) per unit coefficient; full static L = -(eps/2)|p|^2 - (1/3)|p|^3 - (rV^4/6) l(chi; Hess(-1/r))"},
          open(os.path.join(HERE, "e0_bde_static_TWIN.json" if TWIN else "e0_bde_static.json"), "w"), indent=1)

# ---------------------------------------------------------------- A4: in our units the coefficient is rV^4/6
# per (a0 c^4): L = -(eps/2)|p|^2 - (1/3)|p|^3 + K l, flux r^2 J = r^2 p^2 + eps r^2 p - 3 K l_coef ...
Kc = sp.Symbol("K")
fp_ = sp.Symbol("q", positive=True)
ell_unit = ell_sph.subs(rs, 2)                 # GM = 1, c = 1 => r_s = 2 in units where Psi = -1/r
Lu = -(1 / sp.Integer(3)) * fp_ ** 3 + Kc * ell_unit.subs(fp, fp_)
flux_u = sp.expand(-sp.diff(r ** 2 * Lu, fp_))
rV = sp.Symbol("r_V", positive=True)
Ksol = sp.solve(sp.Eq(flux_u.coeff(fp_, 2) - r ** 2, rV ** 4 / r ** 2), Kc)
check("A4 in units GM = a0 = 1 (Psi = -1/r) the Galileon coefficient is K = -rV^4/6 with rV^4 = 8 k G M a0/c^4",
      len(Ksol) == 1 and sp.simplify(Ksol[0] + rV ** 4 / 6) == 0, f"K = {Ksol}")

# ---------------------------------------------------------------- A5: independent route to the perturbation stiffness
# second variation of the action in spherical coordinates around an isolated spherical background (no jets, no symbol):
# chi = chibar(r) + delta f(r) P_l(cos th); integrate r^2 sin th l_2 over th; reduce to  Kr(r) f'^2 + Kperp(r) f^2  by parts.
th, dl = sp.symbols("theta delta")
rr_ = sp.Symbol("r", positive=True)
chib = sp.Function("chib")(rr_)
ff = sp.Function("f")(rr_)
res_A5 = {}
for lval in (1, 2):
    Pl = sp.legendre(lval, sp.cos(th))
    ch = chib + dl * ff * Pl
    cr, ct = sp.diff(ch, rr_), sp.diff(ch, th)
    pv = [cr, ct / rr_, 0]
    Hrr = sp.diff(ch, rr_, 2)
    Hrt = sp.diff(ch, rr_, th) / rr_ - ct / rr_ ** 2
    Htt = sp.diff(ch, th, 2) / rr_ ** 2 + cr / rr_
    Hpp = cr / rr_ + sp.cos(th) / sp.sin(th) * ct / rr_ ** 2
    Hm = sp.Matrix([[Hrr, Hrt, 0], [Hrt, Htt, 0], [0, 0, Hpp]])
    Em = sp.diag(-2, 1, 1) / rr_ ** 3
    pm = sp.Matrix(pv)
    lsph = -(pm.dot(pm)) * sum(Hm[i, j] * Em[i, j] for i in range(3) for j in range(3)) \
        + mid * (pm.T * Hm * Em * pm)[0, 0] - Hm.trace() * (pm.T * Em * pm)[0, 0]
    l2 = sp.diff(lsph, dl, 2).subs(dl, 0) / 2
    dens = sp.expand(rr_ ** 2 * sp.sin(th) * l2)
    L2r = sp.simplify(sp.integrate(sp.expand(dens.subs(sp.cos(th), sp.Symbol("u")).subs(sp.sin(th), sp.sqrt(1 - sp.Symbol("u") ** 2))
                                             ) if False else dens, (th, 0, sp.pi)))
    # Euler-Lagrange of the radial Lagrangian in f
    ELf = sp.simplify(sp.euler_equations(L2r, [ff], [rr_])[0].lhs)
    # deep Galileon regime chibar' = r / rV^2 -> power law f = r^s
    rVs, s_ = sp.symbols("r_V s", positive=True)
    deep = ELf.subs(chib, rr_ ** 2 / (2 * rVs ** 2)).doit()
    deep = sp.simplify(deep.subs(ff, rr_ ** s_).doit() / rr_ ** s_)
    sc = sp.Symbol("sc")
    poly = sp.simplify(deep.subs(s_, sc) * rr_ ** 3 * rVs ** 2)
    roots = sp.solve(poly, sc)
    # coefficient of f'' (radial stiffness) and of f with l(l+1) (angular stiffness) in the deep regime
    ELd = sp.expand(ELf.subs(chib, rr_ ** 2 / (2 * rVs ** 2)).doit())
    c2 = sp.simplify(ELd.coeff(sp.Derivative(ff, (rr_, 2))))
    c0 = sp.simplify(ELd.coeff(ff))
    res_A5[lval] = {"EL": str(ELf), "deep_f2_coeff": str(c2), "deep_f_coeff": str(c0), "deep_exponents": [str(v) for v in roots],
                    "indicial": str(sp.expand(poly)), "_c2": c2, "_c0": c0, "_roots": roots}
    print(f"A5  l = {lval}: deep Galileon regime, coefficient of f'' = {c2}, of f = {c0}; power-law exponents s = {roots}")
# angular stiffness sign: for a static mode equation  c2 f'' + ... + c0 f = 0  (from an action with +Kr f'^2 + Kperp f^2),
# elliptic and positive needs c2 and -c0 of the same sign (c0 = -l(l+1) A_perp, c2 = A_rr in the operator form)
c2_2 = res_A5[2]["_c2"]
c0_2 = res_A5[2]["_c0"]
same_sign = sp.simplify(c2_2 * c0_2)
print(f"    l = 2: product (coefficient of f'') x (coefficient of f) = {same_sign}  (> 0 means radial and angular stiffness of opposite sign)")
check("A5 independent spherical-coordinate route: in the deep Galileon regime the angular stiffness has the OPPOSITE sign to the radial one",
      bool(sp.simplify(same_sign).is_positive), f"A5 product {same_sign}")
r2 = [complex(v) for v in res_A5[2]["_roots"]]
print(f"    l = 2 deep indicial polynomial: {res_A5[2]['indicial']} = 0 -> s = {r2}")
check("A5b l = 2 has no real power-law solution in the deep regime (complex exponents: the static equation is not elliptic)",
      all(abs(v.imag) > 1e-9 for v in r2) and len(r2) == 2, f"Re s = {r2[0].real:.4f}, Im s = +-{abs(r2[0].imag):.4f}")
check("A5c l = 1 passes unscreened: exponent s = 1 (uniform field)", any(abs(complex(v) - 1) < 1e-12 for v in res_A5[1]["_roots"]),
      f"{res_A5[1]['_roots']}")
for lv in res_A5:
    for kk in ("_c2", "_c0", "_roots"):
        res_A5[lv].pop(kk)
json.dump(res_A5, open(os.path.join(HERE, "e0_bde_A5_TWIN.json" if TWIN else "e0_bde_A5.json"), "w"), indent=1)

print()
nf = sum(1 for _, ok, _ in CHECKS if not ok)
print(f"e0_bde_static: {len(CHECKS) - nf}/{len(CHECKS)} checks pass" + (" (TWIN)" if TWIN else ""))
sys.exit(1 if nf else 0)
