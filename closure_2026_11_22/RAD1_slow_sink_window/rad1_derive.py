"""RAD1 P1 derivation (FROZEN_CRITERIA.md section 4, D1-D9; MUTATE MT2, MT3, MT5; constraint C1), sympy.
Every identity prints its residual (0 required) or the stated value.
Usage: python3 -I -B rad1_derive.py OUT.json [MUTATE]   (MUTATE flips the psi kinetic sign: MT2 ghost; MT3 is always run)
Cold dark energy is a gravitating field component, never a particle; psi is a field, never a particle.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json, time
import sympy as sp

T0 = time.time(); LOG = []; RES = {"lane": "RAD1", "part": "P1 derivation", "checks": {}}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def chk(name, expr, want=0):
    r = sp.simplify(expr - want); ok = (r == 0); RES["checks"][name] = dict(residual=str(r), ok=bool(ok)); P(f"{name}: residual {r} -> {'OK' if ok else 'FAIL'}"); return ok
OUT = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
sgn = -1 if MUT else 1                                     # MT2: ghost psi (overall kinetic sign flipped)

t, x, y, z, r = sp.symbols("t x y z r", real=True)
G, c, cp, beta, A0, Kc = sp.symbols("G c c_psi beta a0 K", positive=True)
A = c**4 / (16 * sp.pi * G)
psi = sp.Function("psi")(t, x, y, z); sig = sp.Function("sigma")(t, x, y, z)

# D1 field equation from L = sgn*A (psi_t^2/cp^2 - |grad psi|^2) - beta psi sigma
L = sgn * A * (sp.diff(psi, t)**2 / cp**2 - sp.diff(psi, x)**2 - sp.diff(psi, y)**2 - sp.diff(psi, z)**2) - beta * psi * sig
EL = sp.diff(L, psi) - sp.diff(sp.diff(L, sp.diff(psi, t)), t) - sum(sp.diff(sp.diff(L, sp.diff(psi, q)), q) for q in (x, y, z))
lap = sum(sp.diff(psi, q, 2) for q in (x, y, z))
field = sgn * (c**4 / (8 * sp.pi * G)) * (lap - sp.diff(psi, t, 2) / cp**2) - beta * sig      # = 0 on shell
chk("D1 EL - [(c^4/8piG)(lap - psi_tt/cp^2) - beta sigma]", EL - field)

# D2 outgoing spherical wave
f = sp.Function("f")
u_ = f(t - r / cp) / r
radlap = sp.diff(r**2 * sp.diff(u_, r), r) / r**2
chk("D2 outgoing f(t - r/cp)/r solves lap - d_tt/cp^2 (r > 0)", radlap - sp.diff(u_, t, 2) / cp**2)

# D3 energy density, flux, continuity on shell
e = sgn * A * (sp.diff(psi, t)**2 / cp**2 + sum(sp.diff(psi, q)**2 for q in (x, y, z)))
Sv = [-sgn * 2 * A * sp.diff(psi, t) * sp.diff(psi, q) for q in (x, y, z)]
cont = sp.diff(e, t) + sum(sp.diff(Sv[i], q) for i, q in enumerate((x, y, z)))
psitt = sp.solve(sp.Eq(field, 0), sp.diff(psi, t, 2))[0]
chk("D3 d_t e + div S + beta sigma psi_t = 0 on shell", (cont + beta * sig * sp.diff(psi, t)).subs(sp.diff(psi, t, 2), psitt))
P(f"D3 energy density coefficient of psi_t^2: {sp.simplify(sgn * A / cp**2)} (must be > 0 for health)")

# D4 compact monopole power
Sf = sp.Function("S"); tau = sp.symbols("tau", real=True)
fx = -sgn * beta * Sf(tau) / (8 * sp.pi * A)                # near-zone matching psi -> -beta S/(8 pi A r) (sgn for MT2)
psi_out = fx.subs(tau, t - r / cp) / r
Sr = -sgn * 2 * A * sp.diff(psi_out, t) * sp.diff(psi_out, r)
Pw = sp.limit(sp.simplify(4 * sp.pi * r**2 * Sr), r, sp.oo) if False else None
Pw = sp.simplify((4 * sp.pi * r**2 * Sr).subs(Sf(t - r / cp), 0))   # drop the 1/r^2 near-zone part of psi_r; keep the 1/r wave part
Pw = sp.simplify(sp.expand(Pw))
Sd = sp.symbols("Sdot")
Pw_s = sp.simplify(Pw.subs(sp.Subs(sp.Derivative(Sf(tau), tau), tau, t - r / cp), Sd).subs(sp.Derivative(Sf(t - r / cp), t), Sd))
Pw_s = sp.simplify(Pw_s.replace(lambda q: isinstance(q, sp.Subs), lambda q: Sd).replace(lambda q: isinstance(q, sp.Derivative), lambda q: Sd))
P(f"D4 far-zone power P = {Pw_s}")
want = sgn * 2 * G * beta**2 * Sd**2 / (c**4 * cp)
chk("D4 P - sgn 2 G beta^2 Sdot^2/(c^4 c_psi)", Pw_s - want)
chk("D4 at c_psi = c: P - 2 G beta^2 Sdot^2/c^5 (STP1; MT1 reduction)", (Pw_s - sgn * 2 * G * beta**2 * Sd**2 / c**5).subs(cp, c))
n_exp = sp.simplify(-sp.diff(sp.log(sgn * Pw_s), cp) * cp)
chk("D4 exponent n = -dlnP/dln c_psi", n_exp, 1)
RES["n_compact"] = int(n_exp)

# D5 extended source: spherical average and boxcar / j0
kap, mu, w, rr = sp.symbols("kappa mu omega rprime", positive=True)
avg = sp.integrate(sp.exp(sp.I * kap * mu), (mu, -1, 1)) / 2
chk("D5 (1/2) Int_{-1}^{1} e^{i kappa mu} dmu = sin(kappa)/kappa", sp.simplify(avg.rewrite(sp.sin)) - sp.sin(kap) / kap)
s_ = sp.symbols("s_", real=True)
box = sp.integrate(sp.exp(sp.I * w * s_), (s_, -rr / cp, rr / cp)) * cp / (2 * rr)
chk("D5 boxcar average over t +- r'/c_psi in Fourier = j0(omega r'/c_psi)", sp.simplify(box.rewrite(sp.sin)) - sp.sin(w * rr / cp) / (w * rr / cp))
# energy: E = (8 pi A/cp) Int f'^2 dtau, f = -beta S_eff/(8 pi A)  ->  (beta^2/(8 pi A cp)) Int Sdot_eff^2 = 2 G beta^2/(c^4 cp) Int ...
I_ = sp.symbols("I_Seff_dot2", positive=True)
chk("D5 E_rad prefactor: (8 pi A/cp)(beta/(8 pi A))^2 = 2 G beta^2/(c^4 c_psi)", (8 * sp.pi * A / cp) * (beta / (8 * sp.pi * A))**2 - 2 * G * beta**2 / (c**4 * cp))

# D6 static equation has no c_psi
stat = field.subs(sp.diff(psi, t, 2), 0)
chk("D6 static field equation independent of c_psi (d/dc_psi)", sp.diff(stat, cp))

# D7 homogeneous mode: (2A/cp^2)(psi'' + 3 H psi') = -beta sigma_bar  -> psi = cp^2 phi with phi free of cp
H, sb = sp.symbols("H sigma_bar", positive=True)
ph = sp.Function("phi")(t)
eq7 = (2 * A / cp**2) * (sp.diff(cp**2 * ph, t, 2) + 3 * H * sp.diff(cp**2 * ph, t)) + beta * sb
chk("D7 cosmic drift: substituting psi = c_psi^2 phi leaves an equation free of c_psi", sp.diff(sp.expand(eq7), cp))
# D8 roll: 1 + w = 2 rho_kin / rho_DE, rho_kin = A psidot^2 / cp^2  ->  psidot = cp sqrt((1+w) rho_DE/(2A))
onepw, rDE = sp.symbols("onepw rho_DE", positive=True)
pd = sp.sqrt(onepw * rDE / (2 * A)) * cp
chk("D8 roll at fixed (1+w): A psidot^2/cp^2 = (1+w) rho_DE / 2 with psidot propto c_psi", A * pd**2 / cp**2 - onepw * rDE / 2)

# D9 Cherenkov: pole of k^2 - (k.v)^2/cp^2 has real k_perp only if v > cp; drag of a compact source |k| <= km
kpar, kperp, v, km, q = sp.symbols("k_par k_perp v k_m q", positive=True)
sol = sp.solve(sp.Eq(kperp**2 + kpar**2 - (kpar * v)**2 / cp**2, 0), kperp)
P(f"D9 pole k_perp = {sol} (real only for v > c_psi)")
Mach = v / cp
Ipar = 2 * sp.integrate(kpar, (kpar, 0, km / Mach))
F = -(beta**2 * q**2 / (16 * sp.pi * A)) * Ipar
P(f"D9 drag on a compact scalar charge q moving at v > c_psi (|k| <= k_m): F = {sp.simplify(F)}; power F v = {sp.simplify(-F * v)}")
RES["D9_drag"] = str(sp.simplify(F)); RES["D9_power"] = str(sp.simplify(-F * v))

# Health (T): kinetic coefficient, gradient coefficient, dispersion; MT3 c_psi^2 -> -c_psi^2
om, k = sp.symbols("omega k", real=True)
disp = sp.solve(sp.Eq(-om**2 / cp**2 + k**2, 0), om)
cp2 = sp.symbols("cp2", real=True)
disp_m3 = sp.solve(sp.Eq(-om**2 / cp2 + k**2, 0), om)
mt3 = [sp.simplify(d.subs(cp2, -cp**2)) for d in disp_m3]
P(f"health: dispersion omega = {disp} (real); MT3 (c_psi^2 -> -c_psi^2): omega = {mt3} (imaginary: growth rate c_psi |k|, unbounded in k)")
kin = sp.simplify(sgn * A / cp**2); grad = sp.simplify(sgn * A)
RES["health"] = dict(kinetic_coeff=str(kin), gradient_coeff=str(grad), kinetic_positive=bool(sp.ask(sp.Q.positive(kin))),
                     gradient_positive=bool(sp.ask(sp.Q.positive(grad))), MT3_omega=[str(m) for m in mt3],
                     MT3_ill_posed=bool(all(sp.simplify(sp.im(m)) != 0 for m in mt3)))
P(f"health: kinetic coefficient {kin} positive={RES['health']['kinetic_positive']}; gradient coefficient {grad} positive={RES['health']['gradient_positive']}")
if MUT:
    P("MT2 ghost: energy density e = -A(...) is negative definite; the radiated flux reverses (P < 0: the source GAINS energy): health FAILS")
    RES["MT2_health_fails"] = bool(not RES["health"]["kinetic_positive"])

# MT5 beta -> -beta: power and static distortion are even in beta
bb = sp.symbols("bb", real=True)
chk("MT5 P(beta) - P(-beta)", want.subs(beta, bb) - want.subs(beta, -bb))
chk("MT5 static distortion beta*psi_static: (beta)(-beta Phi) even in beta", (bb * (-bb)) - ((-bb) * (bb)))

# C1 does ordinary matter source psi? Source of the psi equation for (i) and (ii)
rho_b, s_h, p_c = sp.symbols("rho_b s_held p_c", real=True)
w_ = -s_h - sp.log(1 - s_h); u_s = 2 * w_ - s_h**2 / (1 - s_h)
src = beta * (A0**2 / Kc) * u_s + sp.symbols("beta2") * 3 * p_c
chk("C1 d(psi source)/d rho_b = 0 (no direct coupling to ordinary matter)", sp.diff(src, rho_b))
chk("C1 u(s) = w - wstar series: u + s^3/3 + s^4/2 = O(s^5)", sp.series(u_s, s_h, 0, 5).removeO() + s_h**3 / 3 + s_h**4 / 2)
P("C1 indirect: inside a held region the held field near a star saturates (s -> 1, u ~ -1/(1 - s) ~ -g_N/a0), so a moving star carries a")
P("   scalar charge S_* ~ -a0 M_* r_M* = -M_* sqrt(G M_* a0); it is sized in rad1_numbers (constraints).")

RES["log"] = LOG; RES["seconds"] = round(time.time() - T0, 2); RES["mutate"] = MUT
RES["all_ok"] = bool(all(v["ok"] for v in RES["checks"].values()))
json.dump(RES, open(OUT, "w"), indent=1)
P(f"all identity checks OK: {RES['all_ok']} ({RES['seconds']} s). Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
