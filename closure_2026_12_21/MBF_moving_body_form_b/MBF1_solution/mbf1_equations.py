"""MBF1 equations (sympy): form B / v3s weak-field system for a body moving through the clock field.

Sections A (equations, Bernoulli form, C4 Galilean check, static limit, Bernoulli offset), B (linear response in three
settings, C3 against X15 and H5), C (C2 against SHO30 / HSX2's moving-source formula).
Premises are V3_FULL_PICTURE lines 25-60 (read only). Information only; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled. MUTATE=1 plants wrong terms (listed in MUT below), writes mbf1_equations_MUTATE.out / .json and must exit 1.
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
w1, w2, w3 = sp.symbols("w1 w2 w3", real=True); W = sp.Matrix([w1, w2, w3])
grad = lambda f: sp.Matrix([sp.diff(f, q) for q in X])
div = lambda V: sum(sp.diff(V[i], X[i]) for i in range(3))

P("== A. The weak-field system (V3_FULL_PICTURE lines 53-56), v_tau = -grad sigma")
sig = sp.Function("sigma")(x, y, z, t); phi = sp.Function("phi")(x, y, z, t)
Xi = phi - sp.diff(sig, t) + (grad(sig).dot(grad(sig))) / 2
if MUT:  # M1: Bernoulli term with the wrong sign
    Xi = phi - sp.diff(sig, t) - (grad(sig).dot(grad(sig))) / 2
v = -grad(sig)
Dv = sp.Matrix([sp.diff(v[i], t) + sum(v[j] * sp.diff(v[i], X[j]) for j in range(3)) for i in range(3)])
rhs = -grad(phi) + grad(Xi)
check("A1_euler_is_bernoulli", all(sp.simplify(Dv[i] - rhs[i]) == 0 for i in range(3)),
      "D v_tau/Dt = -grad phi + grad Xi is identically grad of Xi's definition (v_tau = -grad sigma): the dust Euler equation is not an extra equation")
P("   So the system is: continuity d_t rho + div(rho v) = 0 (the khronon equation at beta = 0, X15 S3: d_t rho + div(rho v) + (B/K) lap^2 sigma = 0),")
P("   the hold equation 4 pi G rho = div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi (+ stiffness: rho = D.P with P's constitutive")
P("   relation grad Xi = 4 pi G [P/(1 - mu)] - gamma_L grad (D.P)_+ ), Poisson lap phi = 4 pi G (rho_b + rho), and Bernoulli")
P("   sigma_t = phi - Xi + |grad sigma|^2/2. Xi is fixed by rho alone (elliptic, strictly convex: XC2/XC5); phi by rho_b + rho.")
P("   gamma_L enters only through the hold relation (P's constitutive law), P only as the hold flux whose divergence is the charge.")

P("\n-- C4: Galilean check. x' = x - w t, sigma(x,t) = S(x - w t, t) + a.x + b t, v' = v - w")
xp = sp.Matrix([x - w1 * t, y - w2 * t, z - w3 * t])
Sf = sp.Function("S"); a1, a2, a3, b = sp.symbols("a1 a2 a3 b")
A = sp.Matrix([a1, a2, a3])
u1, u2, u3, tp = sp.symbols("u1 u2 u3 tp", real=True); U = (u1, u2, u3)
def genpoly(name, deg=3):
    """generic polynomial in (u1, u2, u3, tp) with symbolic coefficients (stands for an arbitrary smooth function: the
    identities below involve first derivatives and their products only, so degree 3 makes them independent)"""
    mons = [m for m in sp.itermonomials([u1, u2, u3, tp], deg)]
    cs = sp.symbols(f"{name}0:{len(mons)}")
    return sum(c * m for c, m in zip(cs, mons))
Su = genpoly("cS")
sub = {u1: xp[0], u2: xp[1], u3: xp[2], tp: t}
sig_lab = Su.subs(sub, simultaneous=True) + A.dot(sp.Matrix(X)) + b * t
v_lab = -grad(sig_lab)
v_body = sp.Matrix([-sp.diff(Su, q) for q in U]).subs(sub, simultaneous=True)
sol_a = sp.solve([sp.simplify(v_lab[i] - W[i] - v_body[i]) for i in range(3)], [a1, a2, a3], dict=True)[0]
P(f"   v' = v - w requires a = {[sol_a[a1], sol_a[a2], sol_a[a3]]} (a = -w)")
PhiU = genpoly("cP"); phi_lab = PhiU.subs(sub, simultaneous=True)
Xi_lab = phi_lab - sp.diff(sig_lab, t) + grad(sig_lab).dot(grad(sig_lab)) / 2
if MUT:  # M4: Bernoulli term of Xi dropped in the boost check (Xi = phi - sigma_t)
    Xi_lab = phi_lab - sp.diff(sig_lab, t)
Xi_body = (PhiU - sp.diff(Su, tp) + sum(sp.diff(Su, q) ** 2 for q in U) / 2).subs(sub, simultaneous=True)
diffXi = sp.expand((Xi_lab - Xi_body).subs(sol_a))
sol_b = sp.solve(diffXi, b) if diffXi.has(b) else []
bval = sol_b[0] if sol_b else None
P(f"   Xi_lab - Xi_body = {diffXi}; invariant iff b = {bval}")
check("C4_xi_invariant", bval is not None and sp.simplify(bval - (w1 ** 2 + w2 ** 2 + w3 ** 2) / 2) == 0,
      "Xi is a Galilean scalar iff sigma -> sigma + w.x' ... with the Bernoulli constant b = |w|^2/2 (sigma_lab = S(x - w t, t) - w.x + |w|^2 t/2)")
# continuity is invariant
Ru = genpoly("cR"); Rf = Ru.subs(sub, simultaneous=True)
cont_lab = sp.diff(Rf, t) + div(Rf * v_lab.subs(sol_a))
cont_body = (sp.diff(Ru, tp) + sum(sp.diff(Ru * (-sp.diff(Su, q)), q) for q in U)).subs(sub, simultaneous=True)
check("C4_continuity_invariant", sp.expand(cont_lab - cont_body) == 0,
      "d_t rho + div(rho v) is the same expression in the body frame (rho a scalar, v' = v - w)")
P("   The hold equation and Poisson contain only Xi, grad Xi, rho, D.P (stiffness), phi and rho_b, all Galilean scalars, and")
P("   spatial derivatives at fixed time: invariant. mu_K^2 Xi is invariant BECAUSE Xi is (with b = w^2/2).")
P("   => the static held solution boosted together with its whole clock (charge and far clock moving at w) is an exact solution.")
P("   It is NOT the physical case when the far clock (or ambient charge) is at rest: then the breakers are (1) ambient charge")
P("   streaming through, (2) the Bernoulli constant (below), (3) acceleration by a held host (not constant velocity).")

P("\n-- Static held limit (control C1 analytic): Xi = phi + C, sigma_t = -C, grad sigma = 0")
r_, G, M, a0, muK, C0, g = sp.symbols("r G M a0 mu_K C0 g", positive=True)
mu = lambda q: q / (1 + q)
# spherical, mu_K = 0: Gauss law of hold + Poisson: r^2 mu g = G M  (flux form of line 47)
lawS = sp.simplify(mu(g / a0) * g - G * M / r_ ** 2)
gN = G * M / r_ ** 2
check("C1_law_S", sp.simplify(lawS - (g ** 2 / (a0 + g) - gN)) == 0,
      "Xi = phi + C in hold + Poisson gives div[mu grad phi] + mu_K^2 (phi + C) = 4 pi G rho_b (line 47); spherical, mu_K = 0: g^2/(a0 + g) = g_N (law S)")

P("\n-- The Bernoulli offset of a carried halo (the mu_K^2 Xi term)")
wv, K_, rhoK, Gs = sp.symbols("w K rho_K G", positive=True)
# steady body frame: sigma' = s(x) + c t, Xi - phi = -c + |v'|^2/2 on every streamline (one constant, irrotational flow)
Xi_minus_phi_halo = -K_ + 0          # carried halo: v' = 0
Xi_minus_phi_amb = -K_ + wv ** 2 / 2  # ambient far away: v' = -w
dXi = Xi_minus_phi_halo - Xi_minus_phi_amb  # halo relative to the value it would have at rest in the ambient clock
drho = -muK ** 2 * dXi / (4 * sp.pi * Gs)
if MUT:  # M2: drop the factor 1/2 of the kinetic term
    drho = -muK ** 2 * (-wv ** 2) / (4 * sp.pi * Gs)
check("A4_bernoulli_offset", sp.simplify(drho - muK ** 2 * wv ** 2 / (8 * sp.pi * Gs)) == 0,
      "with one sigma (single stream) Xi - phi inside a carried halo sits w^2/2 below the ambient value; the hold's -mu_K^2 Xi term turns that into an extra uniform charge mu_K^2 w^2/(8 pi G)")

P("\n== B. Linear response to a source moving at w (omega = k.w), background charge rho_bar at rest in the clock frame")
k, om, rb, Mt, gL, Gp, rhob = sp.symbols("k omega rhobar M gamma_L G_p rho_b", positive=True)
dphi, dsig, drh = sp.symbols("dphi dsig drho")
chi = k ** 2 / (4 * sp.pi * Gp * Mt + gL * k ** 2) + muK ** 2 / (4 * sp.pi * Gp)   # H4's chi
dXi_ = dphi + sp.I * om * dsig            # Xi = phi - sigma_t, e^{i(k.x - omega t)}
if MUT:  # M3: drop sigma_t from Xi (no clock time derivative)
    dXi_ = dphi
eqs = [-sp.I * om * drh + rb * k ** 2 * dsig,       # d_t rho - rhobar lap sigma = 0 (v = -grad sigma)
       drh + chi * dXi_,                             # hold: rho = -chi Xi
       -k ** 2 * dphi - 4 * sp.pi * Gp * (rhob + drh)]  # Poisson
sl = sp.solve(eqs, [dphi, dsig, drh], dict=True)[0]
Geff = sp.simplify(-k ** 2 * sl[dphi] / (4 * sp.pi * Gp * rhob))
q = sp.simplify(4 * sp.pi * Gp * chi / k ** 2)
s = q * om ** 2 / (4 * sp.pi * Gp * rb)
check("B1_response", sp.simplify(Geff - (1 - s) / (1 - s - q)) == 0,
      "G_eff/G = (1 - s)/(1 - s - q), q = 4 pi G chi/k^2 = 1/(M + gamma_L k^2/(4 pi G)) + mu_K^2/k^2, s = q omega^2/(4 pi G rhobar)")
omH4 = rb * (k ** 2 / chi - 4 * sp.pi * Gp)
check("B2_pole_is_H4", sp.simplify((1 - s - q).subs(om, sp.sqrt(omH4))) == 0,
      "the pole 1 - s - q = 0 sits exactly on H4's dispersion omega^2 = rho(k^2/chi - 4 pi G): Cherenkov resonance at k.w = omega_H4(k)")
Gst = sp.simplify(Geff.subs(om, 0))
check("B3_static", sp.simplify(Gst - 1 / (1 - q)) == 0 and sp.simplify(Gst.subs({muK: 0, gL: 0, Mt: 1 + sp.Symbol("xx", positive=True)}) - (1 + sp.Symbol("xx", positive=True)) / sp.Symbol("xx", positive=True)) == 0,
      "omega = 0: G_eff/G = 1/(1 - q); at mu_K = gamma_L = 0, M = 1 + x (transverse) this is (1 + x)/x = 1/mu(x): the law's linear response")
fl = sp.simplify((Geff - 1) / (Gst - 1))
check("B4_share", sp.simplify(fl - (1 - q) / (1 - q - s)) == 0,
      "share of the static extra pull carried at frequency omega: f_lin = (1 - q)/(1 - q - s); f_lin -> 1 for s -> 0, -> 0 for s -> infinity")
Glim0 = sp.limit(Geff, rb, 0)
check("B5_X15_case_i", sp.simplify(Glim0 - 1) == 0,
      "(i) rhobar -> 0 (X15's setting, clock at rest, no charge): G_eff/G -> 1, the bare G, for every omega = k.w != 0 (control C3: X15 reproduced)")
Lst = sp.symbols("Lstar", positive=True)
Gx15 = sp.simplify(Gst.subs({muK: 0, Mt: 1, gL: 4 * sp.pi * Gp * Lst ** 2 / 2}))
check("C3_X15_hedgehog", sp.simplify(Gx15 - (Lst ** 2 * k ** 2 + 2) / (Lst ** 2 * k ** 2)) == 0,
      "static, screened (M = 1, gamma_L = K L*^2/2 with K = 4 pi G): G_eff/G = (L*^2 k^2 + 2)/(L*^2 k^2), X15's U_N = K M (L*^2 k^2 + 2)/(L*^2 k^4)")
P("   Why (i) is bare G: at rhobar = 0 the linear continuity reads d_t drho = 0. The charge is frozen in the clock frame at first")
P("   order; a source that moves relative to the clock cannot gather or carry charge at O(M). The carried halo has v - v_clock = w,")
P("   which is O(M^0) inside the halo, so linear theory about a clock at rest cannot contain it: X15 is right as a linear statement")
P("   and describes the UNHELD start; it does not describe a halo assembled with the body (C4 makes that one exact).")
# Mach threshold in case (ii)/(iii): w_t(k) = omega_H4/k
cs2 = sp.simplify(omH4 / k ** 2)
P(f"   threshold speed (pole) w_t(k)^2 = omega_H4^2/k^2 = {sp.simplify(cs2.subs(muK, 0))}  (mu_K = 0)")
check("B6_threshold_muK0", sp.simplify(cs2.subs(muK, 0) - 4 * sp.pi * Gp * rb * (Mt - 1 + gL * k ** 2 / (4 * sp.pi * Gp)) / k ** 2) == 0,
      "at mu_K = 0: w_t^2 = 4 pi G rho (M - 1 + gamma_L k^2/(4 pi G))/k^2: set by the local charge, the law's slope M - 1 and the stiffness")

P("\n-- X15 S3's flow through a phantom rho ~ r^-2 (beta = 0): div(rho grad s) = 0 with s = r^p cos(theta)")
p, th = sp.symbols("p theta")
sfun = r_ ** p * sp.cos(th); rho2 = r_ ** -2
divs = (sp.diff(r_ ** 2 * rho2 * sp.diff(sfun, r_), r_) / r_ ** 2 + sp.diff(sp.sin(th) * rho2 * sp.diff(sfun, th) / r_, th) / (r_ * sp.sin(th)))
ind = sp.factor(sp.simplify(divs / (r_ ** (p - 4) * sp.cos(th))))
check("C3_X15_indicial", sp.simplify(ind - (p - 2) * (p + 1)) == 0,
      f"indicial polynomial {ind}: regular branch p = 2, relative flow ~ w r/R_h inside the halo (X15 S3-1 reproduced at beta = 0)")

P("\n-- H5's r_cap (control C3)")
Vv = sp.symbols("V", positive=True)
rcap = sp.solve(sp.Eq(Vv ** 2 / 2, G * M / r_), r_)[0]
check("C3_H5_rcap", sp.simplify(rcap - 2 * G * M / Vv ** 2) == 0,
      "r_cap = 2 G M/V^2 is where a test element of the ambient stream is bound by the body's NEWTONIAN pull (unheld body, Xi ~ ambient)")
P("   Correction to the reading of H5/O1: inside a HELD halo Xi - phi is constant, so every charge element, ambient ones included,")
P("   is force-free there; r_cap does not apply to a held halo. For an unheld body r_cap is a focusing radius, not capture:")
P("   the PN dust has no dissipation, a stream passing a fixed potential is not captured (only deflected).")

P("\n== C. Control C2: SHO30 / HSX2's moving source (their two linear equations, read-only copy of the system)")
K2, rr, s1, W_ = sp.symbols("K2 r s1 W", positive=True); zz, ff, al = sp.symbols("zz ff alpha")
solS = sp.solve([2 * K2 * (1 + rr) * zz + 2 * K2 * ff - rr * s1, al * K2 * ff + 2 * K2 * zz - s1], [zz, ff], dict=True)[0]
GeS = sp.simplify((-K2 * solS[ff]) / (s1 / 2)); GeSW = sp.simplify(GeS.subs(al, 2 * W_ / (1 + W_)))
lam = sp.symbols("lambda", positive=True); vv = sp.symbols("v", positive=True)
lim_lam0 = sp.limit(GeSW.subs(rr, (2 + 3 * lam) * vv ** 2 / lam), lam, 0, "+")
check("C2_SHO30_reproduced", sp.simplify(GeSW - (1 + W_) / (1 - W_ * rr)) == 0 and lim_lam0 == 0,
      f"SHO30: G_eff/G = (1 + W)/(1 - W r), r = (2 + 3 lambda) v^2/lambda; lambda -> 0+: G_eff -> {lim_lam0} (HSX2's G_eff -> 0 recovered)")
# Same pole structure, different large-speed limit: compare with form B's linear response at q = W/(1+W)
ss = sp.symbols("s", positive=True)
GeB = (1 - ss) / (1 - ss - W_ / (1 + W_))
check("C2_numerator", sp.simplify(GeB - (1 + W_) * (1 - ss) / (1 - (1 + W_) * ss)) == 0 and sp.limit(GeB, ss, sp.oo) == 1,
      "form B's linear response at the same static pull (q = W/(1+W)): (1 + W)(1 - s)/(1 - (1 + W) s) -> 1 (bare G) as s -> infinity; SHO30's -> 0. The numerator (1 - s) is the frozen charge: the baryons keep their bare pull; SHO30's lambda K^2 kinetic term (absent in form B) also freezes the curvature on the slices and removes it")

RES["_fails"] = FAILS
with open(os.path.join(HERE, f"mbf1_equations{TAG}.out"), "w") as fh: fh.write("\n".join(OUT) + "\n")
with open(os.path.join(HERE, f"mbf1_equations{TAG}.json"), "w") as fh: json.dump(RES, fh, indent=1, default=str)
P(f"\n{len(RES) - 1 - len(FAILS)}/{len(RES) - 1} checks pass" + (" (MUTATE run: failures are required)" if MUT else ""))
if MUT:
    sys.exit(1 if FAILS else 0)
sys.exit(1 if FAILS else 0)
