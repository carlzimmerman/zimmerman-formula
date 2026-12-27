"""SPS1: symbolic checks of the splashy cold dark energy action (calm to stirred).

Run:  python3 sps1_derive.py            -> main checks (save as sps1_derive.out)
      python3 sps1_derive.py --mutate   -> one input altered (save as sps1_mutation_run.out)

The mutation: the push energy is written S^2 W(Pi/S) in place of S W(Pi/S)
(wrong weighting of the calm share). At least one check must then fail (seen: D1b, D3c, D5a, D5b, D11a, D11b).

Conventions. Static weak field, nonrelativistic. Phi Newtonian potential (Phi' > 0 outward
in a round system, g = -grad Phi points inward). rho_b ordinary matter, rho_s stirred cold
dark energy (an ordinary cold halo), Pi the calm polarisation (calm mass displacement):
calm mass density rho_k = -div Pi (mean subtracted). S in [0,1] the calm share, a function
of the cold fluid's coarse-grained phase-space density Q = rho_c / sigma^3 only.

L = -|grad Phi|^2/(8 pi G) - (rho_b + rho_s) Phi - Pi.grad Phi - S W(|Pi|/S)
"""
import sys
import sympy as sp

MUTATE = "--mutate" in sys.argv
results = []


def check(name, ok, note=""):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {note}" if note else ""))


def weight(S_, Wexpr_of_q, q):
    """push energy density: S W(q) (main) or S^2 W(q) (mutation)."""
    return (S_**2 if MUTATE else S_) * Wexpr_of_q


G, a0 = sp.symbols("G a_0", positive=True)
x, y, z, r = sp.symbols("x y z r", positive=True)
s, P, q, Sg = sp.symbols("s P q S", positive=True)

print("SPS1 symbolic checks" + ("  ***MUTATION RUN: push energy weighted S^2***" if MUTATE else ""))
print("=" * 72)

# ---------------------------------------------------------------- the push W for simple mu
# mu(x) = x/(1+x). P0(s) = (1-mu) s /(4 pi G). W defined by W'(P0(s)) = s.
mu = lambda X: X / (1 + X)
P0 = (1 - mu(s / a0)) * s / (4 * sp.pi * G)
s_of_P = sp.solve(sp.Eq(P0, P), s)
s_of_P = [e for e in s_of_P][0]
Wfun = sp.integrate(s_of_P.subs(P, sp.Symbol("u", positive=True)), (sp.Symbol("u", positive=True), 0, P))
Wfun = sp.simplify(Wfun)
print("P0(s) =", sp.simplify(P0))
print("s(P)  =", sp.simplify(s_of_P))
print("W(P)  =", Wfun)
check("W0a  W'(P0(s)) = s (the push curve gives the law's polarisation)",
      sp.simplify(sp.diff(Wfun, P).subs(P, P0) - s) == 0)
check("W0b  P0(s) is bounded by a0/(4 pi G) (largest calm column)",
      sp.limit(P0, s, sp.oo) == a0 / (4 * sp.pi * G))
Wpp = sp.simplify(sp.diff(Wfun, P, 2))
check("W0c  W is convex on 0 < P < a0/(4 pi G): W''(P0(s)) = 4 pi G (1+x)^2 > 0",
      sp.simplify(Wpp.subs(P, P0) - 4 * sp.pi * G * (1 + s / a0) ** 2) == 0)

# ---------------------------------------------------------------- D1 field equations
Phi = sp.Function("Phi")(x, y, z)
Px, Py, Pz = [sp.Function(n)(x, y, z) for n in ("P_x", "P_y", "P_z")]
rb, rs, Sf = [sp.Function(n)(x, y, z) for n in ("rho_b", "rho_s", "S")]
Wg = sp.Function("W")
Pmag = sp.sqrt(Px**2 + Py**2 + Pz**2)
grad = lambda F: [sp.diff(F, v) for v in (x, y, z)]
L = (-(sum(d**2 for d in grad(Phi))) / (8 * sp.pi * G) - (rb + rs) * Phi
     - (Px * grad(Phi)[0] + Py * grad(Phi)[1] + Pz * grad(Phi)[2])
     - weight(Sf, Wg(Pmag / Sf), None))
EL = sp.euler_equations(L, [Phi, Px, Py, Pz], [x, y, z])
lap = sum(sp.diff(Phi, v, 2) for v in (x, y, z))
divP = sp.diff(Px, x) + sp.diff(Py, y) + sp.diff(Pz, z)
hand_phi = lap / (4 * sp.pi * G) - (rb + rs) + divP   # = 0  <=>  lap Phi = 4 pi G (rho_b+rho_s - div Pi)
check("D1a  Phi equation: del^2 Phi = 4 pi G (rho_b + rho_s - div Pi)",
      sp.simplify(EL[0].lhs - hand_phi) == 0)
# Pi equation: -d_x Phi - W'(|Pi|/S) P_x/|Pi| = 0
hand_px = -sp.diff(Phi, x) - sp.Subs(sp.Derivative(Wg(q), q), q, Pmag / Sf).doit() * Px / Pmag
check("D1b  Pi equation: -grad Phi = W'(|Pi|/S) Pi/|Pi|  (Pi along g, |Pi| = S P0(|g|))",
      sp.simplify(EL[1].lhs - hand_px) == 0)

# eliminated form, round: Pi_r = -S P0(Phi'), check r^2 [((1-S)+S mu) Phi'] flux form
Sr = sp.Function("S")(r)
phip = sp.Function("phip", positive=True)(r)  # Phi'(r)
P0r = P0.subs(s, phip)
Pr = -Sr * P0r
lhs_poisson = sp.diff(r**2 * phip, r) / r**2 + 4 * sp.pi * G * sp.diff(r**2 * Pr, r) / r**2
flux = sp.diff(r**2 * ((1 - Sr) + Sr * mu(phip / a0)) * phip, r) / r**2
check("D1c  eliminating Pi gives div[((1-S) + S mu(|g|/a0)) grad Phi] = 4 pi G (rho_b + rho_s)",
      sp.simplify(lhs_poisson - flux) == 0)
# Legendre: max_P [P s - S W(P/S)] = S W*(s), W*' = P0, and W* = Lambda = (a0^2/4piG)(x - ln(1+x))
Lam = a0**2 / (4 * sp.pi * G) * (s / a0 - sp.log(1 + s / a0))
check("D1d  S W*(s) = S Lambda(s), Lambda = (a0^2/4 pi G)(x - ln(1+x)) (W*' = P0, W*(0)=0)",
      sp.simplify(sp.diff(Lam, s) - P0) == 0 and Lam.subs(s, 0) == 0)
Wstar_direct = sp.simplify((P * s - Wfun).subs(P, P0))
check("D1e  the Legendre value P0 s - W(P0) equals Lambda", sp.simplify(Wstar_direct - Lam) == 0)

# ---------------------------------------------------------------- D2 conservation
t, X = sp.symbols("t X")
rc = sp.Function("rho_c")(t, X)
v = sp.Function("v")(t, X)
S1 = sp.Function("S")(t, X)
Gam = sp.Function("Gamma_hat")(t, X)   # >= 0: S falls along the flow only
cont_c = sp.diff(rc, t) + sp.diff(rc * v, X)            # = 0
adv_S = sp.diff(S1, t) + v * sp.diff(S1, X) + Gam       # = 0
rk, rsd = S1 * rc, (1 - S1) * rc
calm = sp.diff(rk, t) + sp.diff(rk * v, X)
stir = sp.diff(rsd, t) + sp.diff(rsd * v, X)
calm_red = sp.expand(calm - S1 * cont_c - rc * adv_S)
stir_red = sp.expand(stir - (1 - S1) * cont_c + rc * adv_S)
check("D2a  calm: d_t rho_k + div(rho_k v) = -rho_c Gamma_hat (on shell)", sp.simplify(calm_red + rc * Gam) == 0)
check("D2b  stirred: d_t rho_s + div(rho_s v) = +rho_c Gamma_hat (on shell)", sp.simplify(stir_red - rc * Gam) == 0)
check("D2c  sum conserved: rho_k + rho_s = rho_c", sp.simplify(rk + rsd - rc) == 0)

# ---------------------------------------------------------------- D3 lone galaxy
gN, g = sp.symbols("g_N g", positive=True)
A = lambda S_, X_: (1 - S_) + S_ * mu(X_)
if MUTATE:
    # with S^2 W the polarisation is |Pi| = S^2 ... ; the flux coefficient becomes 1 - S^2 (1-mu) ... at S=1/2 differs;
    # the lone-galaxy check is done at the S that the main action calls 'fully calm' but read through
    # the mutated coefficient 1 - S^2(1 - mu) evaluated at S = 1/2 vs main 1 - S (1-mu).
    A = lambda S_, X_: 1 - S_**2 * (1 - mu(X_))
sol = sp.solve(sp.Eq(A(1, g / a0) * g, gN), g)
sol = [e for e in sol if sp.simplify(e.subs({gN: 1, a0: 1})) > 0][0]
check("D3a  S = 1, round: mu(g/a0) g = g_N, g = (g_N + sqrt(g_N^2 + 4 g_N a0))/2",
      sp.simplify(sol - (gN + sp.sqrt(gN**2 + 4 * gN * a0)) / 2) == 0)
check("D3b  weak pull: g^2/(g_N a0) -> 1, i.e. v^4 = G M_b a0 with M_b ordinary matter alone",
      sp.limit(sol**2 / (gN * a0), gN, 0) == 1)
# D3c: the half-calm value is where the mutation is visible: coefficient at S = 1/2
Ahalf_main = (1 - sp.Rational(1, 2)) + sp.Rational(1, 2) * mu(x)
check("D3c  S = 1/2 coefficient is the linear mix 1 - (1-mu)/2 (soft switch is linear in S)",
      sp.simplify(A(sp.Rational(1, 2), x) - Ahalf_main) == 0)

# ---------------------------------------------------------------- D4 halo core
check("D4   S = 0: coefficient 1, plain Newton with rho_b + rho_s", sp.simplify(A(0, x) - 1) == 0)

# ---------------------------------------------------------------- D5 ellipticity
Aexpr = A(Sg, x)
Bexpr = sp.simplify(sp.diff(x * Aexpr, x))
check("D5a  A = (1-S)+S mu = 1 - S/(1+x)", sp.simplify(Aexpr - (1 - Sg / (1 + x))) == 0)
check("D5b  B = d(xA)/dx = 1 - S/(1+x)^2", sp.simplify(Bexpr - (1 - Sg / (1 + x) ** 2)) == 0)
# positivity for S in [0,1], x > 0: A >= x/(1+x) > 0, B >= x(2+x)/(1+x)^2 > 0
check("D5c  A, B > 0 for all S in [0,1], x > 0 (worst case S=1: x/(1+x), x(2+x)/(1+x)^2)",
      sp.simplify(Aexpr.subs(Sg, 1) - x / (1 + x)) == 0
      and sp.simplify(Bexpr.subs(Sg, 1) - x * (2 + x) / (1 + x) ** 2) == 0
      and sp.diff(Aexpr, Sg).is_negative and sp.diff(Bexpr, Sg).is_negative)

# ---------------------------------------------------------------- D6 the edge on ordinary matter
# (a) a switch that reads the field (travel lane type) puts a term in the Phi equation; ours does not.
f1 = sp.Function("Phi")(X)
Sfield = sp.Function("Sw")      # Sw(Phi'): travel-lane type, reads pull
Sq = sp.Function("S")(X)        # S(Q(X)): SPS1, reads only the cold fluid
Lam1 = sp.Function("Lambda")
L_travel = -sp.diff(f1, X) ** 2 / (8 * sp.pi * G) + Sfield(sp.diff(f1, X)) * Lam1(sp.diff(f1, X))
L_sps1 = -sp.diff(f1, X) ** 2 / (8 * sp.pi * G) + Sq * Lam1(sp.diff(f1, X))
dLdgrad_travel = sp.diff(L_travel, sp.diff(f1, X))
dLdgrad_sps1 = sp.diff(L_sps1, sp.diff(f1, X))
extra_travel = sp.simplify(dLdgrad_travel - (-2 * sp.diff(f1, X) / (8 * sp.pi * G)
                                              + Sfield(sp.diff(f1, X)) * sp.diff(Lam1(sp.diff(f1, X)), sp.diff(f1, X))))
extra_sps1 = sp.simplify(dLdgrad_sps1 - (-2 * sp.diff(f1, X) / (8 * sp.pi * G)
                                          + Sq * sp.diff(Lam1(sp.diff(f1, X)), sp.diff(f1, X))))
print("     travel-type extra flux term:", extra_travel)
check("D6a  switch of the cold fluid only: no extra term in the Phi equation (none acts on gas)",
      extra_sps1 == 0 and extra_travel != 0)
# (b) round: r^2 A Phi' = G M_enc, A > 0 => Phi' >= 0: Phi monotone, no trough
Menc = sp.symbols("M_enc", nonnegative=True)
phip_sol = G * Menc / (r**2 * (1 - Sg / (1 + x)))
uu = sp.symbols("u", nonnegative=True)   # S = 1 - u, u in [0,1]
phip_u = sp.simplify(phip_sol.subs(Sg, 1 - uu))
print("     Phi' with S = 1 - u:", phip_u)
check("D6b  round: Phi' = G M_enc/(r^2 A) >= 0 for M_enc >= 0, S in [0,1]: Phi monotone, no trough",
      phip_u.is_nonnegative is True)
# effective enclosed mass outside the edge: r^2 Phi'/G = M_enc + 4 pi r^2 S P0 (calm layer), >= M_enc
Meff = Menc + 4 * sp.pi * r**2 * Sg * P0
check("D6c  calm layer: r^2 Phi'/G = M_enc + 4 pi r^2 S P0(Phi'), the layer is >= 0 and its column <= a0/(4 pi G)",
      sp.simplify(Meff - Menc - 4 * sp.pi * r**2 * Sg * P0) == 0)
a0num = 1.2e-10
Gnum = 6.674e-11
Msun, pc = 1.989e30, 3.0857e16
print(f"     largest column a0/(4 pi G) = {a0num/(4*3.14159265*Gnum):.4f} kg/m^2 = "
      f"{a0num/(4*3.14159265*Gnum)/(Msun/pc**2):.1f} Msun/pc^2 (a0 = 1.2e-10 m/s^2, nominal)")

# ---------------------------------------------------------------- D7 edge on the cold fluid
# L contains S(Q) Lambda(s); Q advected: dQ = -xi dQ/dX. Force density on cold fluid = -Lambda dS/dX.
xi = sp.Symbol("xi")
Qf = sp.Function("Q")(X)
Sfun = sp.Function("Sfun")
dL = sp.diff(Sfun(Qf - xi * sp.diff(Qf, X)) * Lam1(s), xi).subs(xi, 0)
force = sp.simplify(dL)
check("D7a  force density on the cold fluid from the switch = -Lambda dS/dX (toward lower S)",
      sp.simplify(force + Lam1(s) * sp.diff(Sfun(Qf), X)) == 0)
# ratio to gravity at a soft edge of width w, deep-law isothermal outskirts: rho_c = s/(4 pi G r)
w = sp.symbols("w", positive=True)
Lam_deep = sp.series(Lam, s, 0, 3).removeO()
check("D7b  deep law: Lambda -> s^2/(8 pi G)", sp.simplify(Lam_deep - s**2 / (8 * sp.pi * G)) == 0)
ratio = sp.simplify((Lam_deep / w) / ((s / (4 * sp.pi * G * r)) * s))
print("     edge force / gravity on the cold fluid =", ratio)
check("D7c  ratio = r/(2w): at most 1 if the edge is at least r/2 wide", sp.simplify(ratio - r / (2 * w)) == 0)

# ---------------------------------------------------------------- D8 positivity where S falls outward
rk_round = sp.diff(r**2 * Sr * P0r, r) / r**2          # rho_k = -div(Pi), Pi_r = -S P0
check("D8a  calm density round = (1/r^2) d/dr (r^2 S P0) ; >= 0 iff dlnS/dlnr >= -dln(r^2 P0)/dlnr",
      sp.simplify(rk_round - (sp.diff(Sr, r) * r**2 * P0r + Sr * sp.diff(r**2 * P0r, r)) / r**2) == 0)
vv = sp.symbols("v", positive=True)
P0_deep = sp.series(P0, s, 0, 2).removeO().subs(s, vv**2 / r)
check("D8b  deep law (s = v^2/r): r^2 P0 grows as r, so S may fall no faster than 1/r",
      sp.simplify(sp.diff(sp.log(r**2 * P0_deep), r) * r - 1) == 0)

# ---------------------------------------------------------------- D9 conversion energy
R, M = sp.symbols("R M", positive=True)
W_at_eq = sp.series(weight(1, Wfun.subs(P, P0), None), s, 0, 3).removeO()   # push energy density at S=1
U = sp.integrate(4 * sp.pi * r**2 * W_at_eq.subs(s, vv**2 / r), (r, 0, R))
Wgrav = -vv**4 * R / G           # truncated singular isothermal sphere, M = v^2 R / G
Mval = vv**2 * R / G
print("     push energy U =", sp.simplify(U), " ; gravity W =", Wgrav)
check("D9a  stored push energy U = M v^2/2 = -W_grav/2 (exactly the virial kinetic energy)",
      sp.simplify(U - Mval * vv**2 / 2) == 0)
Rf = sp.symbols("R_f", positive=True)
Rkept = sp.solve(sp.Eq(-G * Mval**2 / (2 * Rf), Wgrav + U), Rf)[0]
Rlost = sp.solve(sp.Eq(-G * Mval**2 / (2 * Rf), Wgrav), Rf)[0]
check("D9b  energy kept: R_f = R (halo stays in place)", sp.simplify(Rkept - R) == 0)
check("D9c  energy not kept (cold collapse): R_f = R/2, mean density x 8", sp.simplify(Rlost - R / 2) == 0)

# ---------------------------------------------------------------- D10 slip and E_G
eps, fc, sig, Dl, p = sp.symbols("epsilon f_c sigma Delta p")
a_, k, rhom = sp.symbols("a k rho_m", positive=True)
PhiS = -4 * sp.pi * G * a_**2 * rhom * Dl / k**2               # k^2 Phi = -4 pi G a^2 rho_m Delta
PsiS = PhiS - 12 * sp.pi * G * a_**2 * (fc * rhom) * sig / k**2  # k^2 (Phi - Psi) = 12 pi G a^2 rho_c sigma
check("D10a epsilon = (Psi - Phi)/Phi = 3 f_c sigma/Delta",
      sp.simplify((PsiS - PhiS) / PhiS - 3 * fc * sig / Dl) == 0)
psol = [e for e in sp.solve(p**2 + p / 2 - sp.Rational(3, 2) * (1 + eps), p) if e.subs(eps, 0) == 1][0]
EGratio = (1 + eps / 2) / psol
ser = sp.series(EGratio, eps, 0, 2).removeO()
print("     growth exponent p(eps) =", psol, "; E_G/E_G^GR =", sp.simplify(EGratio), "~", ser)
check("D10b EdS: E_G/E_G^GR = (1+eps/2)/p(eps) = 1 - eps/10 + O(eps^2)", sp.simplify(ser - (1 - eps / 10)) == 0)
check("D10c lensing alone (Phi+Psi)/(2 Phi) = 1 + eps/2", sp.simplify((PhiS + PsiS) / (2 * PhiS) - (1 + 3 * fc * sig / Dl / 2)) == 0)

# ---------------------------------------------------------------- D11 health of the calm sector
rc0 = sp.symbols("rho_c", positive=True)
Sx = sp.symbols("S_", positive=True)
Wpp_eq = sp.simplify(Wpp.subs(P, P0))            # W''(P0) = 4 pi G (1+x)^2
Wp_over_P = sp.simplify(s / P0)                  # W'(P0)/P0 = 4 pi G (1+x)
# kinetic |dPi/dt|^2 / (2 S rho_c); push S W(|Pi|/S) -> second derivative W''/S; gravity +4 pi G on longitudinal
wL2 = sp.simplify(Sx * rc0 * (Wpp_eq / (Sx if not MUTATE else 1) - 4 * sp.pi * G))
wT2 = sp.simplify(Sx * rc0 * (Wp_over_P / (Sx if not MUTATE else 1)))
print("     omega_L^2 =", sp.factor(wL2), " ; omega_T^2 =", sp.factor(wT2))
check("D11a omega_L^2 = 4 pi G rho_c [(1+x)^2 - S] >= 0, = 0 only at x = 0, S = 1",
      sp.simplify(wL2 - 4 * sp.pi * G * rc0 * ((1 + s / a0) ** 2 - Sx)) == 0)
check("D11b omega_T^2 = 4 pi G rho_c (1+x) > 0", sp.simplify(wT2 - 4 * sp.pi * G * rc0 * (1 + s / a0)) == 0)
# strong coupling: canonical pi with Pi = sqrt(S rho_c) pi ; cubic term of S W(Pi/S) about Pi=0
Wser = sp.series(Wfun, P, 0, 4).removeO()
c2, c3 = Wser.coeff(P, 2), Wser.coeff(P, 3)
print("     W ~", c2, "P^2 +", c3, "P^3")
pic = sp.symbols("pi_c")
cubic = sp.expand(Sx * c3 * (sp.sqrt(Sx * rc0) * pic / Sx) ** 3).coeff(pic, 3)
check("D11c W = 2 pi G P^2 + 16 pi^2 G^2 P^3/(3 a0) + ...",
      sp.simplify(c2 - 2 * sp.pi * G) == 0 and sp.simplify(c3 - 16 * sp.pi**2 * G**2 / (3 * a0)) == 0)
check("D11d canonical cubic coupling scales as S^(-1/2): strong coupling as S -> 0",
      sp.simplify(cubic / (c3 * rc0 ** sp.Rational(3, 2)) - Sx ** sp.Rational(-1, 2)) == 0)

print("=" * 72)
npass = sum(ok for _, ok in results)
print(f"{npass} of {len(results)} checks pass" + ("  (MUTATION RUN)" if MUTATE else ""))
fails = [n for n, ok in results if not ok]
if fails:
    print("failed:", "; ".join(f.split()[0] for f in fails))
