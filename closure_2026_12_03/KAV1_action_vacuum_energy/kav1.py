#!/usr/bin/env python3
"""KAV1: can form B's own action supply the vacuum-energy rule that fixes kappa?  (criteria 2c3b856f0e)

Readings R0-R4 and kernels Kx, Kr, Ke, KB exactly as frozen. Units c = 1, K = 4 pi G unless restored.
KAV1_MUTATE=1 replaces the Einstein coupling 8 pi G by 4 pi G and writes kav1_MUTATE.{out,json}; the scorer exits
non-zero when a control bites. kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys
import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("KAV1_MUTATE", "0") == "1"
TAG = "_MUTATE" if MUT else ""
EINSTEIN = sp.Integer(4) * sp.pi if MUT else sp.Integer(8) * sp.pi        # the coupling in Lambda = EINSTEIN G rho / c^2
LAW_KAPPA = sp.Rational(1, 2)                                              # the law's kappa: used only in the I4 rename test
mp.mp.dps = 30
OUT, CHK = [], {}
def P(s=""): print(s, flush=True); OUT.append(s)
def check(name, ok, info=""):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({info})" if info else ""))

W_DATA = {"rho_DE": (0.227, 0.607), "rho_crit": (0.189, 0.501)}           # KAPPA_CAMPAIGN_RULES section 7
OMEGA_L = 0.685                                                            # measured; used only at the very end (rho_crit report)

P("=" * 110)
P(f"KAV1 action-internal vacuum-energy rule for kappa {'(MUTATE: Einstein coupling 8 pi G -> 4 pi G)' if MUT else ''}")
P("=" * 110)

# ---------------------------------------------------------------- I1: forbidden constants (stored reversed so they never appear literally)
FORB_REV = ["11-e63.9", "11-e3063.9", "01-e31.1", "01-e2131.1", "01-e2.1", "714.0", "564.0", "155.0", "35.0", "55.0",
            "8887.5", "7271.0", "463.5"]
src = open(os.path.abspath(__file__)).read()
hits = [s[::-1] for s in FORB_REV if s[::-1] in src]
check("I1 the script contains none of the section-2 forbidden constants", not hits, f"hits {hits}")

# ---------------------------------------------------------------- KA2: Legendre identity (QX17 K0)
a0, K, Am, p, Lam, G, c, rho, kap = sp.symbols("a0 K A p Lambda G c rho kappa", positive=True)
W = (a0**2 / K) * (-p / a0 - sp.log(1 - p / a0))
stat = sp.solve(sp.Eq(sp.diff(p * Am - K * 0 + 0, p), sp.diff(W.subs(p, K * p), p)), p)   # d/dp [p A - W(K p)] = 0
pstar = [s for s in stat if s.is_positive is not False][0]
u = Am / a0
Lelim = sp.simplify((pstar * Am - W.subs(p, K * pstar)) - (a0**2 / K) * (u - sp.log(1 + u)))
check("KA2 Legendre: max_P [P.A - W(K|P|)] = (a0^2/K)[u - ln(1+u)], u = |A|/a0", sp.simplify(Lelim) == 0,
      f"K|P|* = {sp.simplify(K * pstar)}; residual {sp.simplify(Lelim)}")
Y = sp.symbols("Y", positive=True)
Jx = Lam - 2 * a0**2 * (sp.sqrt(Y) / a0 - sp.log(1 + sp.sqrt(Y) / a0))
rel = sp.simplify((a0**2 / K) * (u - sp.log(1 + u)) - (-(Jx.subs(Y, Am**2) - Lam) / (2 * K)))
check("KA2b the eliminated term equals -(J(Y) - Lambda)/(2K): printed and operative forms agree", rel == 0, f"residual {rel}")
muY = sp.simplify(1 + sp.diff(Jx, Y))
check("KA2c 1 + J_Y = mu(u) = u/(1+u)", sp.simplify(muY - (sp.sqrt(Y) / a0) / (1 + sp.sqrt(Y) / a0)) == 0, f"1 + J_Y = {muY}")

# ---------------------------------------------------------------- R0: the sector's own vacuum energy on the attractor and in the static vacuum
P("\nR0 (as adopted: Lambda is a separate term). Values at the attractor (A = 0, P = 0, Pi = 0, Q = Q-bar) and Minkowski (Q = 1):")
W0 = sp.limit(W, p, 0); Wp0 = sp.limit(sp.diff(W, p), p, 0)
qq, Ac, gam, bb, Pi = sp.symbols("q A_c gamma b Pi", positive=True)
Ac_val = sp.Rational(734183424, 8922115)
f_low = sp.integrate(sp.integrate(Ac * qq**4, (qq, 0, qq)), (qq, 0, qq))   # f(0) = f'(0) = 0
F_low = gam * bb**2 * f_low.subs(qq, Pi / bb)
check("KA3 the blend below q = 1/2 is f = A q^6/30, so F(0) = F'(0) = ... = F^(5)(0) = 0",
      sp.simplify(f_low - Ac * qq**6 / 30) == 0 and all(sp.diff(F_low, Pi, n).subs(Pi, 0) == 0 for n in range(6)),
      f"f = {f_low}; F = {sp.simplify(F_low)}")
P(f"    W(0) = {W0} (W is convex with its minimum at p = 0, W'(0) = {Wp0}); gamma F(0) = 0; dust term at Q = 1: 0")
P("    The sector's own vacuum energy in the static vacuum: 0.  On the attractor: 0 plus the dust's stiff term (below), which")
P("    scales as a^-6 (w = +1): it is not a vacuum energy.  What gravitates as vacuum: the separate Lambda alone.")
R0_word = "CLOSURE (the sector's own vacuum energy is 0; the dark energy is the separate constant Lambda)"

# dust's stiff term, information only: L_dust = mu_K^2 (Q-1)^2 / (2K) with (mu_K^2/K)(Q-1) = rho_d  ->  K rho_d^2/(2 mu_K^2)
H0c = 67.4 / 299792.458                                       # per Mpc
Gr_crit = 3 * H0c**2 / (8 * math.pi)                          # G rho_crit / c^2 per Mpc^2
Om_b, f_cold = 0.0493, 5.41                                   # FITTED 5.41; information only
Om_d = f_cold * Om_b
stiff = {}
for lbl, muK in (("P9 mu_K = 1e9 / Mpc", 1e9), ("P0 mu_K = 0.1 / Mpc", 0.1)):
    r = 2 * math.pi * Gr_crit * Om_d**2 / OMEGA_L / muK**2   # (K rho_d^2 / 2 mu_K^2) / rho_DE with K -> 4 pi G / c^2
    stiff[lbl] = r
    P(f"    dust stiff term / rho_DE today, {lbl}: {r:.2e}   (grows as (1+z)^6 relative to a constant rho_DE)")

# ---------------------------------------------------------------- R1: J(0) = Lambda is a zero mode
P("\nR1 (printed J-form: the dark energy is J(0) = Lambda).")
phi = sp.Function("phi"); x = sp.symbols("x", real=True); Cc = sp.symbols("C")
Jg = sp.Function("J")
L1 = -(Jg(sp.diff(phi(x), x)**2)) / (2 * K); L2 = -(Jg(sp.diff(phi(x), x)**2) + Cc) / (2 * K)
e1 = sp.euler_equations(L1, phi(x), x)[0].lhs; e2 = sp.euler_equations(L2, phi(x), x)[0].lhs
check("R1 the khronon/static equations are unchanged by J -> J + C; only the metric equation sees C, as Lambda",
      sp.simplify(e1 - e2) == 0, "J enters the matter-side field equations only through J_Y")
R1_word = "CLOSURE (J(0) is a free zero mode: S6 not met; no symmetry, quantisation or dynamics of the action fixes it)"

# ---------------------------------------------------------------- R2: Lambda-free, Newtonian-end normalisation
P("\nR2 (Lambda-free; J -> 0 at the Newtonian end, mu -> 1).  Lambda_eff = J(0) = a^2 Delta_mu,  Delta_mu = 2 Int x(1 - mu) dx.")
# sign and bookkeeping, symbolic: J(Y) = J(inf) - Int_Y^inf J_Y dY' with J(inf) = 0 and J_Y = mu - 1  ->  J(0) = Int_0^inf (1 - mu) dY > 0
D = sp.symbols("Delta", positive=True)
a2 = EINSTEIN * G * rho / (c**2 * D) * c**0                    # a^2 (per length^2) from Lambda_eff = a^2 Delta = EINSTEIN G rho / c^2
a0SI2 = a2 * c**4                                              # a0 = a c^2
kap2 = sp.simplify(a0SI2 / (c**2 * G * rho))                   # kappa^2 = a0^2 / (c^2 G rho)
check("I2 kappa^2 = EINSTEIN/Delta_mu carries no G, c or rho", all(sp.diff(kap2, s) == 0 for s in (G, c, rho)),
      f"kappa^2 = {kap2}")
lam_, mu_, nu_ = sp.symbols("lambda mu nu", positive=True)
check("I3 scaling G -> lambda G, rho -> mu rho, c -> nu c leaves kappa invariant",
      sp.simplify(kap2.subs({G: lam_ * G, rho: mu_ * rho, c: nu_ * c}, simultaneous=True) - kap2) == 0)
check("I5 no Friedmann identity is used (H never enters the kappa line)", "H" not in str(kap2))

def Delta_partial(mu_fn, X):
    return 2 * mp.quad(lambda t: t * (1 - mu_fn(t)), [0, 1, X]) if X > 1 else 2 * mp.quad(lambda t: t * (1 - mu_fn(t)), [0, X])
mu_x = lambda t: t / (1 + t)
mu_e = lambda t: 1 - mp.e**(-t)
def mu_B(t):
    y = (mp.sqrt(1 + 4 * t**2) - 1) / 2
    return y / t
# Kr in the s-parametrisation (s = sqrt y): x = s^2/(1 - e^-s), 1 - mu = e^-s;  Delta = Int (1 - mu) d(x^2)
xr = lambda s: s**2 / (1 - mp.e**(-s))
Delta_r_num = mp.quad(lambda s: mp.e**(-s) * mp.diff(lambda t: xr(t)**2, s), [0, 1, 10, mp.inf])
Delta_r_closed = sp.Rational(4, 15) * sp.pi**4
mono_r = all(mp.diff(xr, s) > 0 for s in [mp.mpf(k) / 10 for k in range(1, 400)])
Delta_e_num = 2 * mp.quad(lambda t: t * mp.e**(-t), [0, mp.inf]); Delta_e_closed = sp.Integer(2)
check("KA1 Kr: Delta = 4 pi^4/15 (k01's constant) to 1e-6, and x(s) is monotone (the full AQUAL branch is admissible)",
      abs(Delta_r_num - mp.mpf(str(sp.N(Delta_r_closed, 30)))) < 1e-6 and mono_r, f"numeric {mp.nstr(Delta_r_num, 12)}")
check("KA1 Ke: Delta = 2 (k01's constant) to 1e-6", abs(Delta_e_num - 2) < 1e-6, f"numeric {mp.nstr(Delta_e_num, 12)}")
grow = {}
for kid, fn, slope in (("Kx", mu_x, 2), ("KB", mu_B, 1)):
    vals = [(X, Delta_partial(fn, mp.mpf(X))) for X in (1e2, 1e4, 1e6)]
    rat = [float(v / X) for X, v in vals]
    grow[kid] = dict(partial=[(X, float(v)) for X, v in vals], ratio_to_X=rat)
    check(f"R2 {kid}: Delta_mu diverges linearly in x (Delta(X)/X -> {slope})", abs(rat[-1] - slope) < 1e-2 * slope,
          f"Delta(X)/X at X = 1e2, 1e4, 1e6: {', '.join(f'{r:.5f}' for r in rat)}")
check("R2 sign: Lambda_eff = a^2 Delta_mu > 0 for every finite kernel (J falls from J(0) to 0 because J_Y = mu - 1 < 0)",
      Delta_r_num > 0 and Delta_e_num > 0)

R2 = {}
for kid, Dcl in (("Kr", Delta_r_closed), ("Ke", Delta_e_closed)):
    k2 = sp.nsimplify(kap2.subs(D, Dcl)); kv = float(sp.sqrt(k2)); kcrit = kv * math.sqrt(OMEGA_L)
    w_pi = sum(e for b_, e in sp.factor(k2).as_powers_dict().items() if b_ == sp.pi)
    ins = {f: W_DATA[f][0] <= v <= W_DATA[f][1] for f, v in (("rho_DE", kv), ("rho_crit", kcrit))}
    word = {f: ("EXACT CANDIDATE" if (f == "rho_DE" and sp.simplify(k2 - sp.Rational(1, 4)) == 0) else
                ("CONSISTENT" if ins[f] else "MISS")) for f in ins}
    R2[kid] = dict(Delta=str(Dcl), kappa2=str(k2), kappa_rho_DE=kv, kappa_rho_crit=kcrit, pi_weight=int(w_pi), word=word)
    P(f"    {kid}: Delta = {Dcl} = {float(Dcl):.6f};  kappa^2 = {k2}  ->  kappa = {kv:.5f} (rho_DE, {word['rho_DE']}),"
      f" kappa_crit = {kcrit:.5f} (rho_crit, {word['rho_crit']});  pi-weight of kappa^2: {w_pi}")
for kid in ("Kx", "KB"):
    R2[kid] = dict(Delta="diverges (linear in x)", kappa_rho_DE=None, word={"rho_DE": "CLOSURE", "rho_crit": "CLOSURE"})
    P(f"    {kid}: Delta_mu diverges -> no finite Lambda-free vacuum; under this normalisation the vacuum energy is +infinity: CLOSURE")
ref = {"Kr": math.sqrt(30 / math.pi**3), "Ke": math.sqrt(4 * math.pi)}
check("KM the R2 kappa equals sqrt(8 pi / Delta_mu) (the declared Einstein coupling); fails under the mutation",
      all(abs(R2[k]["kappa_rho_DE"] - ref[k]) < 1e-9 for k in ref),
      f"Kr {R2['Kr']['kappa_rho_DE']:.6f} vs {ref['Kr']:.6f}; Ke {R2['Ke']['kappa_rho_DE']:.6f} vs {ref['Ke']:.6f}")
# I4 rename: the law's kappa does not enter R2
k_alt = [float(sp.sqrt(kap2.subs(D, Dcl))) for Dcl in (Delta_r_closed, Delta_e_closed)]
LAW_KAPPA = sp.Rational(2, 5)
k_ren = [float(sp.sqrt(kap2.subs(D, Dcl))) for Dcl in (Delta_r_closed, Delta_e_closed)]
check("I4 rename: setting the law's kappa to 0.4 leaves R2's outputs unchanged (they are not consistency relations)",
      k_alt == k_ren and all(abs(v - 0.4) > 0.05 for v in k_ren))
LAW_KAPPA = sp.Rational(1, 2)

# ---------------------------------------------------------------- R3: attractor blindness (order at which a0 and b first appear)
P("\nR3 (any self-consistency condition imposed on the attractor or the static vacuum).")
Wser = sp.series(W, p, 0, 5).removeO()
Lser = sp.series((a0**2 / K) * (Am / a0 - sp.log(1 + Am / a0)), Am, 0, 5).removeO()
coeffW = [sp.simplify(Wser.coeff(p, n)) for n in range(5)]
coeffL = [sp.simplify(Lser.coeff(Am, n)) for n in range(5)]
first_a0_W = min(n for n in range(5) if coeffW[n] != 0 and coeffW[n].has(a0))
first_a0_L = min(n for n in range(5) if coeffL[n] != 0 and coeffL[n].has(a0))
P(f"    W(p) = {' + '.join(f'({coeffW[n]}) p^{n}' for n in range(5) if coeffW[n] != 0)} + O(p^5)")
P(f"    eliminated term = {' + '.join(f'({coeffL[n]}) A^{n}' for n in range(5) if coeffL[n] != 0)} + O(A^5)")
P(f"    blend: F(Pi) = {sp.simplify(F_low)} for Pi <= b/2  (A_c = {Ac_val} = {float(Ac_val):.4f})")
check("R3 a0 first appears at third order (cubic in P or A): the background and the quadratic action about A = 0 are a0-free",
      first_a0_W == 3 and first_a0_L == 3, f"W: order {first_a0_W}, coefficient {coeffW[3]}; eliminated: order {first_a0_L}, coefficient {coeffL[3]}")
check("R3 b first appears at sixth order in Pi (coefficient gamma A_c/(30 b^4)); the stiffness has no quadratic term about Pi = 0",
      sp.diff(F_low, Pi, 6).subs(Pi, 0) != 0 and sp.diff(F_low, Pi, 2).subs(Pi, 0) == 0)
R3_word = "CLOSURE (background and linear order about the attractor and the static vacuum see neither a0 nor b)"

# ---------------------------------------------------------------- R4: the clock is the dark energy (AC2q / QX19: b = X)
P("\nR4 (the clock scalar is the dark energy; blend scale b = X, AC2q / QX19).")
Xs, Vs, w = sp.symbols("X V w", real=True)
rho_s, p_s = Xs + Vs, Xs - Vs
Xsol = sp.solve(sp.Eq(p_s / rho_s, w), Vs)[0]
X_of_w = sp.simplify(Xs.subs(Vs, Xsol))
Xw = sp.simplify(sp.solve(sp.Eq(rho, rho_s.subs(Vs, Xsol)), Xs)[0])
check("R4 X = (1 + w) rho / 2 for a canonical scalar", sp.simplify(Xw - (1 + w) * rho / 2) == 0, f"X = {Xw}")
wsol = sp.solve(sp.Eq(Xw, rho), w)
check("R4 b = X equals rho only at w = +1 (stiff kination); for any accelerating dark energy (w < -1/3) b < rho/3",
      wsol == [1] and sp.simplify(Xw.subs(w, -sp.Rational(1, 3)) - rho / 3) == 0, f"b = rho at w = {wsol}")
R4_word = dict(b="ADOPTED IDENTIFICATION (b = X gives b = rho_DE only at w = +1)",
               a0="FREE (W's scale a0 is a separate constant of the action; the clock does not set it)")

# ---------------------------------------------------------------- premise A in the action's terms
P("\nPremise A in the P9 action's terms (statement, not graded).")
a0law2 = kap**2 * c**2 * G * rho
Lam_of_rho = sp.Integer(8) * sp.pi * G * rho / c**2
a0_of_Lam = sp.simplify(a0law2.subs(rho, sp.solve(sp.Eq(Lam, Lam_of_rho), rho)[0]))
Wscale = sp.simplify(a0law2 / (4 * sp.pi * G / c**2) / c**4)                 # a0^2 / K with K = 4 pi G / c^2, as an energy density / c^2
P(f"    The law in the action's constants: a0^2 = {a0_of_Lam}  ->  at kappa = 1/2: a0^2 = {sp.simplify(a0_of_Lam.subs(kap, sp.Rational(1, 2)))}")
P(f"    W's energy scale a0^2/K = {Wscale} c^2  ->  at kappa = 1/2: {sp.simplify(Wscale.subs(kap, sp.Rational(1, 2)))} c^2")
P("    a0 is the saturation of the khronon force K|P| (W diverges as K|P| -> a0); Lambda is the coefficient of a separate term.")
P("    Premise A is the hand identity between these two constants: the saturation force squared, a0^2, equals G rho_DE c^2 / 4")
P("    (rho_DE through Newton's G), while rho_DE enters the metric through 8 pi G. No equation of (A) relates them (R1-R3).")
P("    P9 vs P0: mu_K enters only the dust term (mu_K^2/2K)(Q^2 - 1) and the dispersion; neither contains a0, Lambda or b.")
P(f"    The only change is the dust's stiff term: {stiff['P9 mu_K = 1e9 / Mpc']:.1e} of rho_DE today at P9 against {stiff['P0 mu_K = 0.1 / Mpc']:.1e} at P0,")
P("    and it is w = +1, never a vacuum term.  Premise A is unchanged by P9.")
P("    S8 consequence: a0 is a constant of (A), so the action cannot make a0 follow an evolving rho_DE(z) under any reading.")

# ---------------------------------------------------------------- lane word
Kx_det = any(R2["Kx"].get("kappa_rho_DE") for _ in [0])
lane = ("ACTION SUPPLIES NO RULE" if not Kx_det else "see R2 Kx")
P("\nWORDS")
for k_, v in (("R0", R0_word), ("R1", R1_word), ("R2 Kx (adopted)", "CLOSURE (Delta diverges)"), ("R2 KB", "CLOSURE (Delta diverges)"),
              ("R2 Kr", f"MISS both footings, kappa {R2['Kr']['kappa_rho_DE']:.4f} / {R2['Kr']['kappa_rho_crit']:.4f} (duplicate of K205's K5: no new trial)"),
              ("R2 Ke", f"MISS both footings, kappa {R2['Ke']['kappa_rho_DE']:.4f} / {R2['Ke']['kappa_rho_crit']:.4f} (duplicate of K205's K5: no new trial)"),
              ("R3", R3_word), ("R4 b", R4_word["b"]), ("R4 a0", R4_word["a0"])):
    P(f"  {k_}: {v}")
P(f"  LANE WORD: {lane}.  kappa = 1/2 FITTED.")
nfail = sum(not v for v in CHK.values())
P(f"\nchecks: {len(CHK) - nfail} of {len(CHK)} pass")
json.dump(dict(lane="KAV1", mutate=MUT, checks=CHK, R0=R0_word, R1=R1_word, R2=R2, R2_divergence=grow, R3=R3_word,
               R3_coeffs=dict(W=[str(cf) for cf in coeffW], L=[str(cf) for cf in coeffL], F=str(sp.simplify(F_low))),
               R4=R4_word, stiff_dust_over_rhoDE=stiff, lane_word=lane),
          open(os.path.join(HERE, f"kav1{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"kav1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if nfail else 0)
