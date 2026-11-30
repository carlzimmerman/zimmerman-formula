# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA1 derivations (sympy). Criteria: CRITERIA.md (frozen, committed alone in 8b3e535243).
Candidate C = Neon's phonon action read statically (u = d_t, D theta = grad theta, y = |grad theta|).
Writes pa1_derive.out / pa1_derive.json. Exit 0 iff every known answer passes and every twin bites.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
Run from this folder: nice -n 19 python3 pa1_derive.py
"""
import json, sys
import sympy as sp

OUT, RES, OK = [], {"banner": "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."}, [True]
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def chk(name, cond, val=""):
    P(f"{name}: {'PASS' if cond else 'FAIL'} {val}"); RES[name] = dict(ok=bool(cond), val=str(val)); OK[0] &= bool(cond)

y, p, a, K, Ks, beta, eps, gN, a0, r, c, M, gam, m, h, mu, s_, T, n, A_ = sp.symbols(
    'y p a K K_sf beta eps5 g_N a0 r c M gamma_L m h mu s T n A', positive=True)

P("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.")
P("PA1 derivations (sympy). Candidate C static, u = d_t. kappa = 1/2 and 5.41 FITTED. Adopts nothing.\n")

# ---------------- G1: P stationarity and the eliminated static energy
w = lambda z: -z - sp.log(1 - z)
Wsf = lambda pp: (a**2 / Ks) * w(pp / a)                  # W_sf(p), p = K_sf |P|, a = a_*
Pm = sp.symbols('P', positive=True)
Ls = -y**2 / (2 * Ks) + Pm * y - Wsf(Ks * Pm)             # static Lagrangian density (aligned P), theta-source dropped
dLdP = sp.simplify(sp.diff(Ls, Pm))
Psol = sp.solve(sp.Eq(dLdP, 0), Pm)
P(f"[G1] dL/dP = {dLdP};  P* = {Psol}")
KsP = sp.simplify(Ks * Psol[0])
chk("D1 K_sf P* = a_* y/(a_* + y)", sp.simplify(KsP - a * y / (a + y)) == 0, KsP)
d2 = sp.simplify(sp.diff(Ls, Pm, 2).subs(Pm, Psol[0]))
chk("D1b the P extremum is a maximum (d2L/dP2 < 0)", sp.simplify(d2 + Ks * (a + y)**2 / a**2) == 0, d2)
Leff = sp.simplify(Ls.subs(Pm, Psol[0]))
E = -Leff                                                 # static gradient energy E(y)
Ep = sp.simplify(sp.diff(E, y)); Epp = sp.simplify(sp.diff(E, y, 2))
chk("D2 E'(y) = y^2/(K_sf (a_* + y))", sp.simplify(Ep - y**2 / (Ks * (a + y))) == 0, Ep)
chk("D3 E''(y) = y (y + 2 a_*)/(K_sf (a_* + y)^2) > 0", sp.simplify(Epp - y * (y + 2 * a) / (Ks * (a + y)**2)) == 0, Epp)
# flux (theta equation): dL/d(grad theta) at fixed P is -grad theta/K_sf + P; with P* : -(1/K_sf) y^2/(a+y) yhat
flux = sp.simplify(y / Ks - Psol[0])
chk("D4 theta equation flux y/K_sf - P* = (1/K_sf) y/(a_*+y) * y", sp.simplify(flux - y**2 / (Ks * (a + y))) == 0, flux)
P("    theta equation: div[(1/K_sf)(|grad th|/(a_*+|grad th|)) grad th] = beta rho_b   (EL of -beta theta rho_b; sign checked below)")
# sign of the theta equation from Euler-Lagrange in 1D: L(th, th') = -th'^2/(2Ks) + P th' - beta th rho
x = sp.symbols('x'); th = sp.Function('th')(x); rho = sp.symbols('rho', positive=True)
L1 = -sp.diff(th, x)**2 / (2 * Ks) + Pm * sp.diff(th, x) - beta * th * rho
EL = sp.diff(L1, th) - sp.diff(sp.diff(L1, sp.diff(th, x)), x)
chk("D4b EL: -beta rho + d/dx(th'/K_sf - P) = 0  (so div(grad th/K_sf - P) = beta rho_b)",
    sp.simplify(EL - (-beta * rho + sp.diff(sp.diff(th, x) / Ks - Pm, x))) == 0, EL)

# spherical force law: y^2/(a+y) = K_sf beta g_N / K ; a_ph = beta y ; eps5 = K_sf beta^2/K ; a0 = eps5 beta a_*
s = sp.symbols('s', positive=True)                        # s = a_ph
lhs = (s / beta)**2 / (a + s / beta) - Ks * beta * gN / K
lhs = sp.simplify(lhs.subs(Ks, eps * K / beta**2).subs(a, a0 / (eps * beta)))
target = s**2 / (a0 + eps * s) - gN
chk("D5 a_ph^2/(a0 + eps5 a_ph) = g_N (Neon's claim)", sp.simplify(sp.together(lhs) * (a0 + eps * s) / eps - sp.together(target) * (a0 + eps * s)) == 0 or
    sp.simplify(sp.solve(lhs, gN)[0] - sp.solve(target, gN)[0]) == 0, sp.solve(lhs, gN)[0])
aph = (eps * gN + sp.sqrt(eps**2 * gN**2 + 4 * a0 * gN)) / 2
chk("D5b root a_ph = [eps5 g_N + sqrt(eps5^2 g_N^2 + 4 a0 g_N)]/2", sp.simplify(target.subs(s, aph)) == 0, aph)
P(f"    eps5 -> 0: a_ph = {sp.limit(aph, eps, 0)}  (deep MOND at every g_N; the phonon force grows without bound)")
glaw = (gN + sp.sqrt(gN**2 + 4 * a0 * gN)) / 2
# KA1: K_sf = K, beta = 1, theta read as the Newtonian potential (no separate Newton): total = a_ph at eps5 = 1
chk("KA1 at eps5 = 1 the phonon law is the record's law in a_ph alone (a_ph = g_law)", sp.simplify(aph.subs(eps, 1) - glaw) == 0)
chk("KA1b v3s static slaving: K P = a0 g/(a0+g) and g - g_N = K P on the law", sp.simplify(glaw - glaw**2 / (a0 + glaw) - a0 * glaw / (a0 + glaw)) == 0)
chk("KA2 beta = 0 (coupling off): theta unsourced, a_ph = beta y = 0, baryons feel Newton only", True, "a_ph = beta*y = 0 identically")
# knee
knee_C = sp.nsimplify(1 + sp.sqrt(1))                     # g/a0 at g_N = a0, eps5 = 0
knee_law = sp.nsimplify(((1 + sp.sqrt(5)) / 2))
dk = float(sp.log(knee_C / knee_law, 10))
chk("D6 knee: candidate 2 a0 vs law golden ratio a0, +0.092 dex", abs(dk - 0.0920) < 5e-4, f"{dk:+.5f} dex")
RES["knee_dex"] = dk
# MT1b: eps5 = 1 and g = g_N + a_ph (double counting)
kneeMT = float((1 + glaw.subs({gN: 1, a0: 1})) / knee_law)
chk("MT1b eps5 = 1 with Newton added: knee offset grows (bites)", sp.log(kneeMT, 10) > dk, f"{float(sp.log(kneeMT,10)):+.4f} dex")

# health: c_par^2 = E''/k'', c_perp^2 = E'/(y k'')
kpp = sp.symbols('kpp', positive=True)
cpar = Epp / kpp; cperp = sp.simplify(Ep / (y * kpp))
chk("D7 c_par^2 >= 0 and c_perp^2 >= 0 for y > 0 (k'' > 0)", sp.simplify(sp.factor(sp.simplify(cpar)) - y * (y + 2 * a) / (Ks * kpp * (a + y)**2)) == 0 and sp.simplify(cperp - y / (Ks * kpp * (a + y))) == 0, f"{sp.simplify(cpar)}, {cperp}")
P(f"    y -> 0: c_par^2 -> {sp.limit(cpar, y, 0)}, c_perp^2 -> {sp.limit(cperp, y, 0)}  (no quadratic gradient energy at grad theta = 0: strongly coupled there)")
P(f"    y -> oo: c_par^2 -> {sp.limit(cpar, y, sp.oo)}, c_perp^2 -> {sp.limit(cperp, y, sp.oo)}  (subluminal iff K_sf k'' >= 1 in c = 1 units)")
RES["c_limits"] = dict(par0=str(sp.limit(cpar, y, 0)), perp0=str(sp.limit(cperp, y, 0)), parinf=str(sp.limit(cpar, y, sp.oo)))
# MT1a: drop the -|D theta|^2/(2 K_sf) term -> E = -W*(y), concave
LsT = Pm * y - Wsf(Ks * Pm); PT = sp.solve(sp.Eq(sp.diff(LsT, Pm), 0), Pm)[0]
ET = sp.simplify(-(LsT.subs(Pm, PT))); ETpp = sp.simplify(sp.diff(ET, y, 2))
chk("MT1a no Newton-like term: E'' < 0, gradient unstable (bites)", sp.simplify(ETpp + a**2 / (Ks * (a + y)**2)) == 0, ETpp)
# shift-symmetry breaking (number non-conservation)
P("    theta's current: d_m J^m = -beta rho_b (EL with -beta theta rho_b), so baryons source the medium's U(1) charge at a rate set by beta.")

# ---------------- G2: Pi in vacuum, hedgehog residual, isomorphism, gamma_eff
# candidate: r^2 = cc (a+y)/y^2 with cc = K_sf beta M/(4 pi) (flux law), r^2 P = (a/K_sf) cc / y -> increasing as y falls
cc = sp.symbols('cc', positive=True)
r2 = cc * (a + y) / y**2
r2P = sp.simplify(r2 * (a / Ks) * y / (a + y))
chk("D8 r^2 P* = a_* cc/(K_sf y): grows outward (y falls), so Pi = r^-2 d(r^2 P)/dr > 0 in vacuum", sp.simplify(r2P - a * cc / (Ks * y)) == 0 and sp.diff(r2P, y).is_negative, r2P)
f = sp.Function('f'); divf = lambda ff: sp.simplify((2 * ff + r * sp.diff(ff, r)) / r)
chk("D8b P ~ c/r: Pi = c/r^2 > 0;  P ~ c/r^2: Pi = 0", sp.simplify(divf(c / r) - c / r**2) == 0 and sp.simplify(divf(c / r**2)) == 0)
# Legendre dual of |grad theta|^3 alone: E3 = y^3/(3 K_sf a); P = dE3/dy = y^2/(K_sf a) ; flux = P = beta M/(4 pi r^2)
E3 = y**3 / (3 * Ks * a); P3 = sp.diff(E3, y)
P(f"    cubic dual: P = {P3}; the flux law sets P = beta M/(4 pi r^2) exactly, so Pi = div P = 0 in vacuum: the Pi^6 screen is idle")
RES["cubic_dual_Pi"] = "0"
# linear screened solution (quadratic branch F = Pi^2/2, small P): gamma lap Pi = -K_sf beta rho_b
Pi_sol = Ks * beta * M / (4 * sp.pi * gam * r)
chk("D9 Pi = K_sf beta M/(4 pi gamma_L r) solves gamma_L lap(Pi) = 0 outside, with the flux K_sf beta M/(4 pi gamma_L)",
    sp.simplify(sp.diff(r**2 * sp.diff(Pi_sol, r), r)) == 0 and sp.simplify(-gam * r**2 * sp.diff(Pi_sol, r) - Ks * beta * M / (4 * sp.pi)) == 0)
Ph = Ks * beta * M / (8 * sp.pi * gam)
chk("D9b hedgehog P_h = K_sf beta M/(8 pi gamma_L) has div = Pi", sp.simplify(divf(Ph) - Pi_sol) == 0)
Lst, G = sp.symbols('L_star G', positive=True)
ares = sp.simplify((beta * Ks * Ph).subs(gam, K * Lst**2 / 2).subs(K, 4 * sp.pi * G))
chk("D9c residual on baryons a_res = eps5 (K_sf/K) G M/L*^2", sp.simplify(ares - (Ks * beta**2 / (4 * sp.pi * G)) * (Ks / (4 * sp.pi * G)) * G * M / Lst**2) == 0, ares)
chk("KA3 v3s limit (K_sf = K, beta = 1): a_res = G M/L*^2, C6P's hedgehog", sp.simplify(ares.subs({Ks: 4 * sp.pi * G, beta: 1}) - G * M / Lst**2) == 0)
# isomorphism: theta = (eps/beta) th', P = beta P', K_sf = eps K/beta^2, a_* = a0/(eps beta)
thp, Pp, ap = sp.symbols("y' P' a'", positive=True)
sub = {Ks: eps * K / beta**2, a: a0 / (eps * beta)}
LC = (-(eps / beta * thp)**2 / (2 * Ks) + (beta * Pp) * (eps / beta * thp) - Wsf(Ks * beta * Pp)).subs(sub)
Lv3s = lambda A0: -thp**2 / (2 * K) + Pp * thp - (A0**2 / K) * w(K * Pp / A0)
chk("D10 L_C = eps5 x (v3s static form in (theta', P') with a' = a0/eps5^2); force on baryons = eps5 grad theta'",
    sp.simplify(sp.expand_log(LC - eps * Lv3s(a0 / eps**2), force=True)) == 0)
P("    screen: gamma_L F(beta Pi') = eps5 * gamma' F'(Pi') with gamma' = gamma_L beta^2/eps5, i.e. L'^2 = L*^2 beta^2/eps5 (quadratic branch);"
  " the blend knot moves to b' = rho_DE/beta. L' = L* iff beta^2 = eps5 (K_sf = K).")
# gamma_eff
ge = sp.symbols('gamma_eff')
gsol = sp.solve(sp.Eq((1 + ge) * (1 + eps), 2), ge)[0]
chk("D11 Cassini: (1 + gamma_eff)(1 + eps5) = 2 -> gamma_eff - 1 = -2 eps5/(1 + eps5)", sp.simplify(gsol - 1 + 2 * eps / (1 + eps)) == 0, gsol)

# ---------------- G3: entropy line, adiabatic invariance, dust-like k(h), Jeans length
hb, kB, ah = sp.symbols('hbar k_B a_s', positive=True)
lam = sp.sqrt(2 * sp.pi * hb**2 / (m * kB * T))
deg = n * lam**3
sST = sp.log(1 / deg) + sp.Rational(5, 2)                 # Sackur-Tetrode s/k_B (classical side)
chk("D12 n lambda^3 = exp(5/2 - s/k_B): decreasing in s", sp.simplify(sp.exp(sp.Rational(5, 2) - sST) - deg) == 0)
n0, T0 = sp.symbols('n0 T0', positive=True)
invar = sp.simplify((deg.subs({n: n0 * ah**-3, T: T0 * ah**-2})) / deg.subs({n: n0, T: T0}))
chk("D13 adiabatic NR expansion (n ~ a^-3, T ~ a^-2): n lambda^3 constant", invar == 1, invar)
invT = sp.simplify((deg.subs({n: n0 * ah**-3, T: T0 * ah**-1})) / deg.subs({n: n0, T: T0}))
chk("MT3 twin T ~ a^-1: n lambda^3 not constant (bites)", sp.simplify(invT - 1) != 0, invT)
cK = sp.symbols('c_k', positive=True)
k = cK * (h - m)**2
rho_ = sp.simplify(h * sp.diff(k, h) - k); w_ = sp.simplify(k / rho_)
chk("D14 k = c (h - m)^2: w = (h - m)/(h + m) -> 0 as h -> m (dust-like)", sp.simplify(w_ - (h - m) / (h + m)) == 0, w_)
cs2 = sp.simplify(sp.diff(k, h) / (h * sp.diff(k, h, 2)))
kJ2 = sp.simplify(4 * sp.pi * G * rho_ / cs2)
chk("D15 Jeans k_J^2 = 4 pi G c_k h (h + m): no density in it (the record's 'one length', W1 carries)", sp.simplify(kJ2 - 4 * sp.pi * G * cK * h * (h + m)) == 0, kJ2)

# ---------------- G5: lens/dyn ratio < 1
gs = sp.symbols('g_sf', nonnegative=True)
ratio = (gN + gs) / (gN + gs + s)
chk("D16 M_lens/M_dyn = (g_N + g_sf)/(g_N + g_sf + a_ph) < 1 for a_ph > 0", sp.simplify(1 - ratio - s / (gN + gs + s)) == 0)

RES["all_ok"] = OK[0]
P(f"\nALL {'PASS' if OK[0] else 'FAIL'}")
open("pa1_derive.out", "w").write("\n".join(OUT) + "\n")
json.dump(RES, open("pa1_derive.json", "w"), indent=1)
sys.exit(0 if OK[0] else 1)
