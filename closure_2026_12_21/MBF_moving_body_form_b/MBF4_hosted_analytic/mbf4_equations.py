"""MBF4 equations (sympy): form B / v3s weak-field system for a hosted body in a uniform host field.

H-C3 (the free-fall map x' = x - g t^2/2), H-C2 (the static EFE held state), the co-falling held state of effect (ii)
(multi-stream), its momentum balance (U1 T3) and the linear-dielectric consistency identity, and the single-stream
capture criterion (KSD1 Lambda_N).
Premises: covariant_push_2026_10_22/V3_FULL_PICTURE.md lines 47 and 53-56 (read only). Information only; kappa = 1/2,
5.41 and L* FITTED; footings never pooled. The charge is cold dark energy, never a particle.
MUTATE=1 plants wrong terms (listed at each M-tag), writes mbf4_equations_MUTATE.out / .json and must exit 1.
"""
import json, os, sys
import sympy as sp

MUT = os.environ.get("MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "_MUTATE" if MUT else ""
OUT, RES, FAILS = [], {}, []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, msg):
    ok = bool(ok); RES[name] = {"pass": ok, "msg": msg}
    P(f"[{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    if not ok: FAILS.append(name)


x, y, z, t = sp.symbols("x y z t", real=True)
X = (x, y, z)
g1, g2, g3 = sp.symbols("g1 g2 g3", real=True); Gv = sp.Matrix([g1, g2, g3])
gsq = g1 ** 2 + g2 ** 2 + g3 ** 2
grad = lambda f, V=X: sp.Matrix([sp.diff(f, q) for q in V])
div = lambda F, V=X: sum(sp.diff(F[i], V[i]) for i in range(3))
lap = lambda f, V=X: div(grad(f, V), V)
u1, u2, u3, tp = sp.symbols("u1 u2 u3 tp", real=True); U = (u1, u2, u3)


def genpoly(name, deg=3):
    """generic polynomial in (u1, u2, u3, tp) with symbolic coefficients: stands for an arbitrary smooth function, since
    the identities below use first and second derivatives and their products only"""
    mons = list(sp.itermonomials([u1, u2, u3, tp], deg))
    cs = sp.symbols(f"{name}0:{len(mons)}")
    return sum(c * m for c, m in zip(cs, mons))


def zero(e):
    return sp.expand(e) == 0


Xv = sp.Matrix(X)
xp = Xv - Gv * t ** 2 / 2                                   # x' = x - g t^2/2 (frame falling at g)
sub = {u1: xp[0], u2: xp[1], u3: xp[2], tp: t}

P("== H-C3. The free-fall map x' = x - g t^2/2, v = v' + g t, phi = phi' - g.x (host uniform part), "
  "sigma = S(x', t) - t g.x + h(t)")
Su = genpoly("cS"); Phu = genpoly("cP")                     # S(x', t), phi'(x', t): the falling-frame fields
Xi_p_u = Phu - sp.diff(Su, tp) + sum(sp.diff(Su, q) ** 2 for q in U) / 2   # Xi' in the falling frame
h = gsq * t ** 3 / 6                                        # the boosted Bernoulli constant: h'(t) = g^2 t^2 / 2
if MUT:  # M1: wrong Bernoulli constant
    h = gsq * t ** 3 / 3
sig_lab = Su.subs(sub) - t * Gv.dot(Xv) + h
phi_lab = Phu.subs(sub) - Gv.dot(Xv)
Xi_lab = phi_lab - sp.diff(sig_lab, t) + grad(sig_lab).dot(grad(sig_lab)) / 2
check("HC3_xi_scalar", zero(Xi_lab - Xi_p_u.subs(sub)),
      "Xi_lab(x, t) = Xi'(x', t) exactly when h'(t) = |g|^2 t^2/2: Xi is a scalar of the free-fall map")
hgen = sp.Function("h")(t)
Xi_lab_h = phi_lab - sp.diff(Su.subs(sub) - t * Gv.dot(Xv) + hgen, t) + grad(Su.subs(sub) - t * Gv.dot(Xv)).dot(
    grad(Su.subs(sub) - t * Gv.dot(Xv))) / 2
resid = sp.simplify(sp.expand(Xi_lab_h - Xi_p_u.subs(sub)))
check("HC3_xi_offset", sp.simplify(resid - (gsq * t ** 2 / 2 - sp.diff(hgen, t))) == 0,
      f"for a general h(t): Xi_lab - Xi' = |g|^2 t^2/2 - h'(t) (uniform in space; a gauge at mu_K = 0, a uniform "
      f"Bernoulli charge mu_K^2 (|g|^2 t^2/2 - h')/(4 pi G) at mu_K > 0, as MBF1's C4)")
v_lab = -grad(sig_lab); v_p = (-grad(Su, U)).subs(sub)
check("HC3_velocity", all(zero(v_lab[i] - v_p[i] - Gv[i] * t) for i in range(3)), "v_tau,lab = v_tau' + g t")
# gradients: d/dx at fixed t equals d/dx' at fixed t (the map is a time-dependent translation)
gXi_lab = grad(Xi_lab); gXi_p = grad(Xi_p_u, U).subs(sub)
check("HC3_grad_xi_invariant", all(zero(gXi_lab[i] - gXi_p[i]) for i in range(3)),
      "grad_x Xi_lab = grad_x' Xi': |grad Xi| (what the hold equation reads) is the same number in both frames")
# continuity with a generic charge density R(x', t)
Ru = genpoly("cR", 2)
rho_lab = Ru.subs(sub)
cont_lab = sp.diff(rho_lab, t) + div(rho_lab * v_lab)
cont_p = (sp.diff(Ru, tp) + div(Ru * (-grad(Su, U)), U)).subs(sub)
check("HC3_continuity", zero(cont_lab - cont_p), "d_t rho + div(rho v_tau) is the same expression in both frames")
# Poisson
check("HC3_poisson", zero(lap(phi_lab) - lap(Phu, U).subs(sub)), "lap phi_lab = lap' phi' (lap(g.x) = 0)")
# charge Euler: D v/Dt + grad phi - grad Xi, in both frames
Dv_lab = sp.Matrix([sp.diff(v_lab[i], t) + sum(v_lab[j] * sp.diff(v_lab[i], X[j]) for j in range(3)) for i in range(3)])
E_lab = Dv_lab + grad(phi_lab) - grad(Xi_lab)
vpu = -grad(Su, U)
Dv_p = sp.Matrix([sp.diff(vpu[i], tp) + sum(vpu[j] * sp.diff(vpu[i], U[j]) for j in range(3)) for i in range(3)])
E_p = (Dv_p + grad(Phu, U) - grad(Xi_p_u, U)).subs(sub)
check("HC3_charge_euler", all(zero(E_lab[i]) and zero(E_p[i]) for i in range(3)),
      "the charge's Euler equation is the gradient of Xi's definition in both frames (identically 0 = 0)")
# baryon Euler with a generic velocity V'(x', t)
Vu = [genpoly(nm, 2) for nm in ("cVa", "cVb", "cVc")]
Vb_lab = sp.Matrix([Vu[i].subs(sub) + Gv[i] * t for i in range(3)])
Db_lab = sp.Matrix([sp.diff(Vb_lab[i], t) + sum(Vb_lab[j] * sp.diff(Vb_lab[i], X[j]) for j in range(3)) for i in range(3)])
Db_p = sp.Matrix([(sp.diff(Vu[i], tp) + sum(Vu[j] * sp.diff(Vu[i], U[j]) for j in range(3))).subs(sub) for i in range(3)])
check("HC3_baryon_euler", all(zero((Db_lab + grad(phi_lab))[i] - (Db_p + grad(Phu, U).subs(sub))[i]) for i in range(3)),
      "D v_b/Dt + grad phi is the same in both frames: the baryons' host pull is removed by the map")
# hold equation with a generic mu (and mu_K): built from Xi and grad Xi only
muf = sp.Function("mu"); muK = sp.symbols("mu_K", positive=True)
mod_lab = sp.sqrt(gXi_lab.dot(gXi_lab)); mod_p = sp.sqrt(gXi_p.dot(gXi_p))
check("HC3_hold_invariant", zero(mod_lab - mod_p) and zero(Xi_lab - Xi_p_u.subs(sub)),
      "div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi takes the same value: its arguments Xi and grad Xi are invariant; "
      "the stiffness is a function of the charge (D.P) only, a scalar density like rho")

P("\n-- the host's held clock, seen from the falling frame")
C = sp.symbols("C", real=True)
Xi_host_lab = -Gv.dot(Xv) + C                                # held host: Xi = phi_host + C with phi_host = -g.x
S_host = (-C * t + t * Gv.dot(Xv) - h)                       # S = sigma_lab + t g.x - h with sigma_host = -C t
S_host_u = S_host.subs({x: u1 + g1 * tp ** 2 / 2, y: u2 + g2 * tp ** 2 / 2, z: u3 + g3 * tp ** 2 / 2, t: tp})
v_host_p = -grad(sp.expand(S_host_u), U)
check("HC3_host_streams", all(zero(v_host_p[i] + Gv[i] * tp) for i in range(3)),
      "the host's charge, at rest in the host, streams at v' = -g t in the falling frame")
Xi_host_p = 0 - sp.diff(S_host_u, tp) + sum(sp.diff(S_host_u, q) ** 2 for q in U) / 2   # phi' has no host part
check("HC3_host_xi", zero(Xi_host_p - Xi_host_lab.subs({x: u1 + g1 * tp ** 2 / 2, y: u2 + g2 * tp ** 2 / 2,
                                                         z: u3 + g3 * tp ** 2 / 2, t: tp})),
      "Xi'_host(x', t) = C - g.x' - |g|^2 t^2/2: grad' Xi' = -g. The map removes g from phi, NOT from Xi: a uniform host "
      "field cannot be removed from |grad Xi|; the EFE in the hold equation survives free fall")
F_host_p = -grad(sp.Integer(0), U) + grad(Xi_host_p, U)
check("HC3_host_force", all(zero(F_host_p[i] + Gv[i]) for i in range(3)),
      "force on the host charge in the falling frame: -grad phi' + grad Xi' = -g (it stays at rest in the host)")

P("\n== H-C2. The static EFE state for a body HELD at rest relative to the host charge")
Phs = sp.Function("Phi")(x, y, z); Cs = sp.symbols("Cs")
Xi_st = Phs + Cs                                             # held: Xi = phi + C everywhere, sigma = -C t, v_tau = 0
sig_st = -Cs * t
check("HC2_held_state", zero(Xi_st - (Phs - sp.diff(sig_st, t) + grad(sig_st).dot(grad(sig_st)) / 2)),
      "Xi = phi + C with v_tau = 0: every charge element is force-free (-grad phi + grad Xi = 0), the hold equation "
      "4 pi G rho_tau = div[(1 - mu) grad(phi)] - mu_K^2 (phi + C) fixes rho_tau, Poisson closes it: the static EFE "
      "solution (grad phi -> -g far away) is an exact held state if the baryons are held by a non-gravitational force "
      "F = M_b g; with F = 0 the baryons accelerate and it is not a solution (that is effect ii)")

P("\n== Effect (ii), multi-stream: the co-falling held state (unit accelerating at a)")
a1, a2, a3 = sp.symbols("a1 a2 a3", real=True); Av = sp.Matrix([a1, a2, a3])
G, rb = sp.symbols("G rho_b", positive=True)
Phg = genpoly("cF", 3).subs({u1: x, u2: y, u3: z, tp: 0})   # generic phi(x) at an instant
Xi_cf = Phg + Av.dot(Xv) + C                                 # Xi - phi = a.x + C on the held charge
F_cf = -grad(Phg) + grad(Xi_cf)
check("CF1_force", all(zero(F_cf[i] - Av[i]) for i in range(3)),
      "on the held charge, -grad phi + grad Xi = a: the charge co-accelerates with the unit iff Xi - phi = a.x + C there")
mu_s = sp.Function("m")(x, y, z)                             # mu(|grad Xi|/a0) as a field
rho_tau = div((1 - mu_s) * grad(Xi_cf)) / (4 * sp.pi * G)    # hold equation at mu_K = 0
if MUT:  # M2: hold equation with mu in place of 1 - mu
    rho_tau = div(mu_s * grad(Xi_cf)) / (4 * sp.pi * G)
lhs = div(mu_s * grad(Xi_cf))
rhs = lap(Phg) - 4 * sp.pi * G * rho_tau                     # = 4 pi G rho_b by Poisson
check("CF2_aqual_inside", zero(lhs - rhs),
      "inside the held region, hold + Poisson give div[mu(|grad Xi|/a0) grad Xi] = 4 pi G rho_b: an AQUAL equation for Xi "
      "with the baryons as the only source; the baryons feel -grad phi = -grad Xi + a, so they move with the unit iff "
      "grad Xi has no uniform (external) part at them: inside the held region the law is the ISOLATED law")
Mb, MD, g, a, F = sp.symbols("M_b M_D g a F", positive=True)
sol = sp.solve([sp.Eq(Mb * a, Mb * g - F), sp.Eq(MD * a, F)], [a, F], dict=True)[0]
afall = sp.simplify(sol[a])
if MUT:  # M3: the unit falls at g (host pull on the charge counted)
    afall = g
check("CF3_fall_rate", sp.simplify(afall - g * Mb / (Mb + MD)) == 0,
      "momentum (host pull on the baryons only; host Newton + hold cancel on held charge, U1 T3): a = g M_b/(M_b + M_D); "
      "a = g only if M_D = 0, so no charge can be held co-falling at g (T3's 'cannot keep its EFE phantom' as an identity)")
xx, yy = sp.symbols("x_e y_t", positive=True)
mu_e = xx / (1 + xx)
yt = sp.solve(sp.Eq(xx ** 2, yy * (1 + xx)), yy)[0]           # law S at the edge where g_iso = g_ext = x_e a0
ratio = sp.simplify(xx / yt)                                  # (M_b + M_D)/M_b = g_iso/g_N there
check("CF4_dielectric_consistency", sp.simplify(1 / ratio - mu_e) == 0,
      "law S at r_t,law (internal isolated law field = g_ext): (M_b + M_D)/M_b = 1/mu(x_e), so the momentum fall rate "
      "a = g M_b/(M_b + M_D) equals mu(x_e) g, the fall rate of a hold-screened sphere in a medium of permittivity "
      "(1 - mu_e) (induced surface charge -3 (1 - mu_e) g cos(theta)/(4 pi G), interior Newtonian pull -(1 - mu_e) g)")
# the sphere: outside Xi_1 = (-g r + B/r^2) cos, inside no uniform part; continuity at R gives B = g R^3
R_, r_ = sp.symbols("R r", positive=True)
B = sp.solve(sp.Eq(-g * R_ + sp.Symbol("B") / R_ ** 2, 0), sp.Symbol("B"))[0]
sig1 = (1 - mu_e) * sp.diff(-g * r_ + B / r_ ** 2, r_).subs(r_, R_) / (4 * sp.pi * G)
pull_in = 4 * sp.pi * G * sig1 / 3                            # uniform Newtonian field inside a sphere with sigma1 cos
check("CF5_sphere", sp.simplify(sig1 + 3 * (1 - mu_e) * g / (4 * sp.pi * G)) == 0 and
      sp.simplify(g + pull_in - mu_e * g) == 0,
      "linear-medium sphere: B = g R^3, sigma_1 = -3 (1 - mu_e) g/(4 pi G), baryons pulled at g - (1 - mu_e) g = mu_e g")
p_dip = sp.Rational(4, 3) * sp.pi * R_ ** 3 * sig1            # dipole moment of the induced layer
lag = sp.simplify(-p_dip / (Mb * (1 / mu_e - 1)))             # lag = |p| / M_D with M_D = M_b (1/mu_e - 1)
GMb = yt * 1 * R_ ** 2 / G                                    # G M_b / R^2 = y_t a0 (units a0 = 1, g = x_e)
check("CF6_lag_equals_R", sp.simplify((lag / R_).subs({g: xx, Mb: GMb})) == 1,
      "the lag of the held charge |p|/M_D equals R exactly at r_t,law: the held region ends there (marginal); the "
      "record's r_t = sqrt(G M_b/g_ext) (Newtonian baryons, U1 T3) is the inner bracket")

P("\n== Effect (i), single-stream: capture (KSD1)")
w = sp.symbols("w", positive=True)
LamN = 2 * G * Mb / (r_ * w ** 2)
RA = 2 * G * Mb / w ** 2
check("SS1_capture", sp.simplify(LamN - RA / r_) == 0,
      "Lambda_N(r) = 2 G M_b/(r w^2) = R_A/r: own clock only inside R_A = 2 G M_b/w^2 (c_K << w)")
chi_front = sp.symbols("chi_h", real=True)
vf = (chi_front + w ** 2 / 2) / w
check("SS2_front", sp.simplify(vf.subs(chi_front, 0) - w / 2) == 0 and sp.simplify(vf.subs(chi_front, w ** 2) - 3 * w / 2) == 0,
      "front speed (chi_h + w^2/2)/w (lead RESULT section 2): w/2 without pile-up, 1.5 w at chi_h = w^2")
dM, rr, me = sp.symbols("dM rr mu_e", positive=True)
dchi = G * dM / ((1 - me) * rr) - G * dM / rr
check("SS3_pileup", sp.simplify(dchi - G * dM * me / ((1 - me) * rr)) == 0,
      "a piled-up charge dM at scale r shifts Xi - phi by G dM mu_e/((1 - mu_e) r) (hold vs Poisson, linear medium)")

P(f"\n{len(RES) - len(FAILS)}/{len(RES)} checks pass" + (" (MUTATE run: failures are required)" if MUT else ""))
json.dump({"mutate": MUT, "checks": RES, "fails": FAILS}, open(os.path.join(HERE, f"mbf4_equations{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"mbf4_equations{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
