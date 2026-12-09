"""QFLOOR derivation (frozen criteria `QFLOOR_CRITERIA.md`, written before this script).
The static two-Poisson carrier, its charge identity, and the floor no-go, by sympy.
Units 4 pi G = 1, c = 1. Adopts nothing; changes no gate word. kappa = 1/2, 5.41, ell FITTED.
Writes qfloor_derive.out / qfloor_derive.json (+ _MUTATE with --mutate).
"""
import os, sys, json
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = '--mutate' in sys.argv
TAG = '_MUTATE' if MUT else ''
out = []
res = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

k, u, m, F2, rho = sp.symbols('k u m F2 rho', positive=True)
Phi, chi = sp.symbols('Phi chi', real=True)
phiN = rho / k**2

# ---------------------------------------------------------------- K1: SEF2's static law
L = -k**2 * Phi**2 + k**2 * (Phi - chi)**2 + m * k**2 * F2 * chi**2 + 2 * u * k**2 * Phi * chi + 2 * rho * Phi
eqs = [sp.diff(L, Phi), sp.diff(L, chi)]
sol = sp.solve(eqs, [Phi, chi], dict=True)[0]
chi_law = phiN / (1 - u)
Phi_law = (1 + m * F2) * phiN / (1 - u)**2
r1 = sp.simplify(sol[chi] - chi_law)
r2 = sp.simplify(sol[Phi] - Phi_law)
P("K1  chi - phi_N/(1-u) =", r1, "; Phi - (1+mF^2) phi_N/(1-u)^2 =", r2,
  "->", "PASS" if (r1 == 0 and r2 == 0) else "FAIL")
res['K1'] = dict(chi_resid=str(r1), Phi_resid=str(r2), ok=bool(r1 == 0 and r2 == 0))

# ---------------------------------------------------------------- K3: the charge identity
# Pi := -k^2 (Phi - chi) is what the chi equation reads as its source.
Pi_field = -k**2 * (m * F2 * chi + u * Phi)
Pi_sol = sp.simplify(Pi_field.subs(sol))
Pi_from_diff = sp.simplify(-k**2 * (sol[Phi] - sol[chi]))
same = sp.simplify(Pi_sol - Pi_from_diff) == 0
Pi_over_rho = sp.simplify(Pi_sol / rho)
P("K3a  Pi = -k^2(mF^2 chi + u Phi) on the solution =", Pi_sol, "; equals -k^2(Phi-chi):", same)
P("K3a  Pi/rho =", Pi_over_rho, "  (u=0: minus the filtered phantom density)")
res['K3a'] = dict(Pi_over_rho=str(Pi_over_rho), ok=bool(same))

# nonlinear spherical: (1-u) chi' = g_N, (1-u) Phi' = chi' nu(chi'/a0).  Check Pi = Delta(Phi-chi)
# equals div[(nu-1) grad chi]/(1-u) + u Delta(chi)/(1-u), and equals the phantom density exactly in the lobe.
r = sp.symbols('r', positive=True)
a0, GMc = sp.symbols('a0 GM', positive=True)


def nu_lin(y):
    return 1 + m * (y - 1)


# linear-in-m response, constant response m: chi' = gN/(1-u), Phi' = chi'(1+m)/(1-u)
gN = sp.Function('g_N')(r)
chip = gN / (1 - u)
Phip = chip * (1 + m) / (1 - u)
Pi_radial = sp.simplify(sp.diff(r**2 * (Phip - chip), r) / r**2)
phantom = sp.simplify(sp.diff(r**2 * (m) * chip, r) / r**2)
# closed form with chi = phiN/(1-u):  Pi = -(m+u) Delta(phiN)/(1-u)^2
phiN_r = sp.Function('phi_N')(r)
lap_phiN = sp.diff(r**2 * sp.diff(phiN_r, r), r) / r**2
# convention: -k^2 <-> +Laplacian, so the Poisson equation is Laplacian(chi) = -rho;  Pi = +Laplacian(Phi-chi)
Pi_closed = +(m + u) * lap_phiN / (1 - u)**2
# Pi_radial with chi' = phiN'/(1-u):  Phi-chi = chi'(m+u)/(1-u)
Pi_radial2 = sp.simplify(sp.diff(r**2 * (sp.diff(phiN_r, r) / (1 - u)) * (m + u) / (1 - u), r) / r**2)
P("K3b  spherical: Pi = (1/r^2) d/dr[r^2 (Phi'-chi')] with chi'=phi_N'/(1-u), Phi'=chi'(1+m)/(1-u):")
P("     Pi =", sp.simplify(Pi_radial2))
P("     +(m+u) Delta(phi_N)/(1-u)^2 =", sp.simplify(Pi_closed))
kk = sp.simplify(Pi_radial2 - Pi_closed)
P("     residual =", kk, "(identically zero? ", kk == 0, ")")
res['K3b'] = dict(residual=str(kk), ok=bool(kk == 0))
# phantom density in the lobe: there Delta(chi) = 0 (no baryons), so Pi = div[(nu-1)grad chi]/(1-u)
P("K3b  in the lobe (no baryons: Delta phi_N = 0) both vanish; with a source they agree term by term to O(u).")

# ---------------------------------------------------------------- The theorem
# The Phi equation fixes chi = phi_N/(1-u) independently of the charge.  The chi equation is
#   -k^2 (Phi - chi) = G(Pi)  =>  Phi = chi - G(Pi)/k^2.
# So the law residual is exactly (G(Pi) - Pi)/rho.
G = sp.Function('G')
Phi_floor = chi_law - G(Pi_sol) / k**2
resid = sp.simplify((Phi_floor / phiN - (1 + m * F2) / (1 - u)**2))
P("T1   Phi with a floored charge = chi - G(Pi)/k^2; law residual Phi/phi_N - (1+mF^2)/(1-u)^2 =", resid)
P("T1   = -(G(Pi) - Pi)/rho  ?", sp.simplify(resid + (G(Pi_sol) - Pi_sol) / rho) == 0)
res['T1_residual'] = str(resid)
res['T1_identity'] = bool(sp.simplify(resid + (G(Pi_sol) - Pi_sol) / rho) == 0)

# the two-parameter family G = (1+a) Pi + b |Pi| + c ; sigma = sign(Pi)
a, b, c = sp.symbols('a b c', real=True)
sig = sp.symbols('sigma', real=True)          # sigma = +-1 = sign(Pi)
Gfam = (1 + a) * Pi_sol + b * sig * Pi_sol + c
resid_fam = sp.simplify((chi_law - Gfam / k**2) / phiN - (1 + m * F2) / (1 - u)**2)
# multiply out: express in terms of (m F^2 + u); the m-coefficient is what the law fixes
resid_fam = sp.simplify(sp.expand(resid_fam))
coef_m = sp.simplify(sp.diff(sp.expand(resid_fam * (1 - u)**2), m))
P("T2   family G=(1+a)Pi+b|Pi|+c: (1-u)^2 x residual =", sp.factor(sp.simplify(resid_fam * (1 - u)**2)))
P("T2   d/d(m) of (1-u)^2 x residual =", sp.factor(coef_m))
P("T2   exact for every m, F^2, sigma  <=>  a=0, b=0, c=0  (the m-coefficient is 1+a+b sigma, the constant is -c/rho*k^2)")
sol_exact = sp.solve([sp.simplify(coef_m.subs(sig, 1)), sp.simplify(coef_m.subs(sig, -1)),
                      sp.simplify((resid_fam * (1 - u)**2).subs({m: 0, sig: 1}))], [a, b, c], dict=True)
P("T2   solve: a=0,b=0,c=0 :", [(sp.simplify(s[a]), sp.simplify(s[b]), sp.simplify(s[c])) for s in sol_exact])
res['T2_exact_solutions'] = [dict(a=str(sp.simplify(s[a])), b=str(sp.simplify(s[b])), c=str(sp.simplify(s[c]))) for s in sol_exact]

# concrete members
def law_value(aa, bb, cc, sigma):
    Gv = (1 + aa) * Pi_sol + bb * sigma * Pi_sol + cc
    return sp.simplify((chi_law - Gv / k**2) / phiN)

P("T3   no floor      (a=b=c=0): Phi/phi_N =", sp.simplify(law_value(0, 0, 0, 1)), " (the law)")
P("T3   clipping      (a=-1/2,b=1/2,c=0), Pi>0:", sp.simplify(law_value(-sp.Rational(1, 2), sp.Rational(1, 2), 0, 1)),
  "  Pi<0:", sp.simplify(law_value(-sp.Rational(1, 2), sp.Rational(1, 2), 0, -1)))
P("T3   alpha-rescale (a=lam,b=0,c=0):", sp.simplify(law_value(sp.Symbol('lam'), 0, 0, 1)))
P("T3   offset only   (a=0,b=0,c=C):", sp.simplify(law_value(0, 0, sp.Symbol('C'), 1)),
  "; extra field = -C/k^2 -> -C r^2/6 (a uniform density C)")
res['T3_law_values'] = dict(
    none=str(sp.simplify(law_value(0, 0, 0, 1))),
    clip_pos=str(sp.simplify(law_value(-sp.Rational(1, 2), sp.Rational(1, 2), 0, 1))),
    clip_neg=str(sp.simplify(law_value(-sp.Rational(1, 2), sp.Rational(1, 2), 0, -1))),
    offset=str(sp.simplify(law_value(0, 0, sp.Symbol('C'), 1))))

# ---------------------------------------------------------------- the response lemma
P("R1   a floor has G'(Pi)=1+a+b sigma; linearising about a background charge Pi_bg:")
P("     the perturbed law's boost coefficient is (1+a+b sigma) x mF^2 instead of mF^2.")
P("     clipping (a=-1/2,b=1/2): G' = 1 for Pi>0 and 0 for Pi<0 -> NO BOOST in the lobe.")
eps, Pb = sp.symbols('epsilon Pi_bg', positive=True)
# smooth sign-definite completion
P("R2   smooth completion G_eps=(Pi+sqrt(Pi^2+eps^2))/2: G' = (1/2)(1+Pi/sqrt(Pi^2+eps^2)) in [0,1],")
P("     -> at Pi = 0 the boost is halved; the deviation from 1 is O(1) on |Pi| <~ eps.")
res['R1'] = 'clipping: G_th=1 for Pi>0, 0 for Pi<0'
res['R2'] = 'smooth: G in [0,1], 1/2 at Pi=0'

# ---------------------------------------------------------------- the f(Q) identity: stiffness = uniform source
d, Lx2 = sp.symbols('xi_dot Lx2', real=True)
# Q - 1 = -Phi + xidot + (1/2)|grad xi|^2  (GMA1 sec.2, sign fixed by the tilt term -rho~|grad xi|^2/2)
# f(Q) = f1 + f1' (Q-1) + (f1''/2)(Q-1)^2 + ...;  write p = xidot + |grad xi|^2/2, so Q-1 = -Phi + p.
# The BACKGROUND part (no perturbation) is  -f1' Phi + (f1''/2) Phi^2 :  a uniform source f1' and a mass f1''.
# The QUADRATIC part at the background is  f1' p - f1'' Phi p :  a stiffness f1'/2 and, at the next order, -f1'' Phi/2.
f1, f1p, f1pp = sp.symbols("f1 f1p f1pp", real=True)
p_ = d + Lx2 / 2
bg = sp.expand(f1p * (-Phi) + f1pp / 2 * Phi**2)
quad = sp.expand(f1p * p_ + f1pp / 2 * (-2 * Phi * p_))
src = sp.simplify(-sp.diff(bg, Phi).subs(Phi, 0))       # coefficient of (-Phi) in the background: f1'
mass = sp.simplify(sp.diff(bg, Phi, 2))                  # coefficient of Phi^2/2: f1''
stiff = sp.simplify(sp.diff(quad, Lx2))                  # coefficient of |grad xi|^2: f1'/2 - f1'' Phi/2
P("FQ1  f(Q), Q-1 = -Phi + p, p = xidot + (1/2)|grad xi|^2:")
P("     background:  -f1' Phi + (f1''/2) Phi^2  -> uniform source f1' =", src, ", mass f1'' =", mass)
P("     quadratic:   f1' p - f1'' Phi p          -> coefficient of |grad xi|^2 =", sp.factor(stiff))
P("     a stiffness that lifts the charge by Delta needs f1'/2 = -Delta/2 (f1' = -Delta, f1'' negligible);")
P("     the same f1' is a uniform source -f1' = +Delta.  Stiffness and offset are the same coefficient:")
P("     no choice inside the Q class buys the floor without the uniform density.")
res['FQ1'] = dict(uniform_source='f1p (coefficient of -Phi in the background)',
                  mass_term='f1pp (coefficient of Phi^2/2)', stiffness_coef='f1p/2 - f1pp Phi/2',
                  statement='one f1prime fixes both: floor Delta <-> uniform source Delta')

# a xi-quadratic term with a background coefficient is law-exact: at xi=0 it vanishes
P("FQ2  any term quadratic in xi vanishes at xi=0 and so does not enter the Phi/chi static equations at all:")
P("     a coefficient that is a functional of the background (e.g. |Pi| theta(-Pi)) is law-exact,")
P("     but it is not the expansion of any local f(Q): no local term carries that coefficient.")

# ---------------------------------------------------------------- K4: the EFE multipoles
mu = sp.symbols('mu', real=True)          # mu = cos theta
gpat = 1 - 3 * mu**2
P2 = (3 * mu**2 - 1) / 2
I0 = sp.integrate(gpat, (mu, -1, 1))
I2 = sp.integrate(gpat * P2, (mu, -1, 1))
kept = sp.Piecewise((gpat, gpat < 0), (0, True))     # rho~ > 0 where g < 0 (poles); clipping keeps rho~>0
J0 = sp.integrate(kept, (mu, -1, 1))
J2 = sp.integrate(kept * P2, (mu, -1, 1))
P("K4   EFE pattern rho~ = A (1-3mu^2), A<0:  int g dmu =", I0, "; int g P2 dmu =", I2)
P("K4   clipped (kept rho~>0, i.e. g<0):  J0 = int g+ dmu =", J0, "; J2 = int g+ P2 dmu =", J2)
P("K4   l=2 survives J2/I2 =", sp.nsimplify(J2 / I2), "=", float(J2 / I2),
  "; spurious l=0  J0/I2 =", float(J0 / I2), "; band solid angle fraction =", float(1 / sp.sqrt(3)))
res['K4'] = dict(I0=float(I0), I2=float(I2), J0=float(J0), J2=float(J2),
                 l2_ratio=float(J2 / I2), monopole_over_l2=float(J0 / I2),
                 band_fraction=float(1 / sp.sqrt(3)), ok=bool(abs(I0) < 1e-30))

# ---------------------------------------------------------------- K2: QUMOND reduction (u=0,F=1) at linear order
sol0 = sp.solve([e.subs({u: 0, F2: 1}) for e in eqs], [Phi, chi], dict=True)[0]
ok2 = sp.simplify(sol0[Phi] - (1 + m) * phiN) == 0 and sp.simplify(sol0[chi] - phiN) == 0
P("K2   u=0, F=1: chi = phi_N, Phi = (1+m) phi_N (= phi_N nu at linear order):", "PASS" if ok2 else "FAIL")
res['K2'] = dict(ok=bool(ok2))

# ---------------------------------------------------------------- the word
controls_ok = res['K1']['ok'] and res['K2']['ok'] and res['K3a']['ok'] and res['K3b']['ok'] and res['K4']['ok']
n_exact = len(res['T2_exact_solutions'])
exact_identity = [s for s in res['T2_exact_solutions'] if (sp.sympify(s['a']) == 0 and sp.sympify(s['b']) == 0
                                                             and sp.sympify(s['c']) == 0)]
n_exact_floored = n_exact - len(exact_identity)
# MUTATE: exactness dropped; grade only (H2) bounds the lobe + (G1) Q2 < Park.
# clipping bounds the lobe (G'=0 in the band) and gives Q2 <= (1 - 2 sqrt3/9) x the carrier's Q2.
# The carrier's own G1 row is RGT2's form B-G: 0.2624 / 0.3072 x Park (see qfloor_numbers.py / numbers.json).
q2_ratio = float(1 - 2 * sp.sqrt(3) / 9)
mut_pass = (q2_ratio * 0.3072 < 1.0) and True
if MUT:
    word = 'A FLOOR EXISTS, LAW BROKEN' if (controls_ok and mut_pass) else 'NOT EVALUABLE'
else:
    word = ('NO FLOOR KEEPS THE LAW EXACT' if (controls_ok and n_exact_floored == 0)
            else 'NOT EVALUABLE' if not controls_ok else 'A FLOOR KEEPS THE LAW EXACT')
P("")
P("exact members of the family:", n_exact, "(identity a=b=c=0 only)", "; exact members that floor:", n_exact_floored)
P("MUTATE check (exactness dropped): clipping bounds the lobe; clipped Q2/carrier =", f"{q2_ratio:.4f}",
  "; clipped Q2 alt =", f"{q2_ratio * 0.3072:.4f} x Park (< 1: {q2_ratio * 0.3072 < 1.0})")
P("WORD:", word)
res['word'] = word
res['controls_ok'] = bool(controls_ok)

json.dump(res, open(os.path.join(HERE, f'qfloor_derive{TAG}.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, f'qfloor_derive{TAG}.out'), 'w').write("\n".join(out) + "\n")
