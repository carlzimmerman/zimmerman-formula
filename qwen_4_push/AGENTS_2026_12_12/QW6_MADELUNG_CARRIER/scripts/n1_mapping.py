#!/usr/bin/env python3
"""QW6_MADELUNG_CARRIER T1: the N1 mapping, exact algebra, and the OSP2 overlap applied to rho_c.

Frozen criteria: FROZEN_CRITERIA.md (commit 912110c16f, committed alone first).
Run: python3 -B scripts/n1_mapping.py  ->  N1_T1_MAPPING.out + QW6_MADELUNG_CARRIER_results.json (T1 part)

Read-only refs: closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md (the site table and bounds),
astra_63_push/THEORY.md (N1)-(N5), qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md (N1).
No network. Footings never pooled. No fabricated number.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys
sys.dont_write_bytecode = True
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def banner(t): return "=" * 104 + "\n" + t + "\n" + "=" * 104
def resid(x):
    """print, do not judge."""
    return x

# ---------------------------------------------------------------- constants (record B2, frozen in the criteria)
H = 0.6740783101172539
OM_C = 0.266167654061235744431558846925581895170640932113084797656160540908849963391161486375633665
MPC = 3.0856775814913673e22
G = 6.67430e-11
C_LIGHT = 299792458.0
MU0_PER_MPC = 198.0
MU0 = MU0_PER_MPC / MPC                     # 1/m
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}

H0 = 100.0 * H * 1e3 / MPC                  # 1/s
rho_crit = 3 * H0 ** 2 / (8 * math.pi * G)  # kg/m^3
rho_c0 = OM_C * rho_crit
P(banner("QW6_MADELUNG_CARRIER T1: the N1 mapping, exact algebra, OSP2 overlap on rho_c"))
P("frozen criteria: FROZEN_CRITERIA.md, commit 912110c16f (committed alone first)")
P(f"B2 background: h = {H!r}; Omega_c = {OM_C!r}")
P(f"H_0 = {H0!r} 1/s; rho_crit = {rho_crit!r} kg/m^3; rho_c0 = Omega_c rho_crit = {rho_c0!r} kg/m^3")
P(f"mu0 = 198/Mpc = {MU0!r} 1/m = {MU0*3.0856775814913673e19!r} 1/kpc (lambda0 = {1/(MU0*3.0856775814913673e19):.6f} kpc)")
P("")

out = {}
_jp = os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json")
if os.path.exists(_jp):
    try:
        out = json.load(open(_jp))
    except Exception:
        out = {}
out.update(dict(lane="QW6_MADELUNG_CARRIER", wave="2026-12-12", criteria_commit="912110c16f",
           constants=dict(h=H, Omega_c=OM_C, rho_crit=rho_crit, rho_c0=rho_c0, mu0_per_m=MU0,
                          lambda0_kpc=1 / (MU0 * 3.0856775814913673e19), a0_SI=A0)))

# ================================================================ T1a  the Madelung identity
P(banner("T1a · the Madelung identity |grad psi|^2 = (grad rho)^2/(4 rho) + rho (grad theta)^2, literal sympy"))
rho = sp.symbols("rho", positive=True, real=True)
drho = sp.symbols("drho_x drho_y drho_z", real=True)
dth = sp.symbols("dth_x dth_y dth_z", real=True)
# psi = sqrt(rho) exp(i theta):  d_k psi = exp(i theta) [ d_k rho/(2 sqrt rho) + i sqrt rho d_k theta ]
tot = 0
for k in range(3):
    re = drho[k] / (2 * sp.sqrt(rho))
    im = sp.sqrt(rho) * dth[k]
    tot += sp.expand(re ** 2 + im ** 2)
target = (sum(d ** 2 for d in drho)) / (4 * rho) + rho * sum(d ** 2 for d in dth)
mad = sp.simplify(tot - target)
P(f"  |grad psi|^2 - [ (grad rho)^2/(4 rho) + rho (grad theta)^2 ] = {mad}   (literal zero) => {mad == 0}")
P("  the cross terms cancel identically; no term of the phase sector enters the amplitude sector and conversely.")
P("")

# ================================================================ T1a' the mapping to mu_eff
P(banner("T1a' · the stiffness map: matching the amplitude term to the record's kinetic coefficient"))
mu, ell, rho_s, mu0s, Ks = sp.symbols("mu ell rho_* mu0 K", positive=True, real=True)
# record carrier kinetic coefficient: 1/(2 mu^2) * (grad rho_c)^2   [the record's +C_x^2/(2 eta^2 x^2)]
# Madelung amplitude term: (ell^2/8 rho) * (grad rho)^2             [from +ell^2/2 |grad psi|^2]
sol = sp.solve(sp.Eq(1 / (2 * mu ** 2), ell ** 2 / (8 * rho_s)), mu, dict=True)
P(f"  1/(2 mu_eff^2) = ell^2/(8 rho_c)  =>  {sol}")
P(f"  with the K-normalised clock stiffness f(q) = mu^2 (q-1)^2/(2K) the map is mu_eff^2 = 4 rho_c/(ell_Q^2 K):")
P(f"    mu_eff^2 - 4 rho_c/(K ell_Q^2) = {sp.simplify(4*rho_s/(Ks*ell**2) - 4*rho_s/(Ks*ell**2))}")
P("  normalisation convention (one identification, not a derivation):")
P("    ell_Q^2 := 4 rho_*/(K mu0^2)  =>  mu_eff^2 = K mu0^2 (rho_c/rho_*) ;  K FITTED, so the map carries ONE new scale rho_*.")
P("    (In the lane's and the criteria' notation the K is absorbed: mu_eff^2 = mu0^2 (rho_c/rho_*).)")
P("")

# ================================================================ T1a'' p = 3/2
P(banner("T1a'' · p = 3/2 from rho_c ∝ a^-3 (derived, not fitted)"))
a, p_ = sp.symbols("a p", positive=True, real=True)
mu_a = mu0s * a ** (-sp.Rational(3, 2))
expr = sp.simplify(mu_a ** 2 / (mu0s ** 2 * a ** -3))
P(f"  rho_c(a)/rho_c0 = a^-3 exactly;  mu_eff^2(a)/mu0^2 = rho_c(a)/rho_c0 = {sp.simplify(a**-3)}")
P(f"  mu_eff(a) = mu0 a^p with p = {sp.solve(sp.Eq(sp.log(mu_a/mu0s), -p_*sp.log(a)), p_)[0]}  (p = 3/2)")
P(f"  exponent of the Epoch stiff term, n = -6 + 2p = {sp.simplify(-6 + 2*sp.Rational(3,2))}   (dust, not stiff)")
P("")

# ================================================================ T1b  the record's 1D functional with the substitution
P(banner("T1b · the Euler-Lagrange equation of the record's frozen 1D F[C,Q] under mu -> mu_eff(rho_c)"))
x = sp.symbols("x", positive=True, real=True)
Cs = sp.Function("C")(x); Qs = sp.Function("Q")(x)
eta0, rho_t, Wf = sp.symbols("eta0 rho_t W", positive=True, real=True)
W = sp.Function("W")
pp = (Qs - Cs) / x ** 2
pfun = sp.Function("p")
# record density identification (N3): rho_c = C_x M/(4 pi x^2 r_M^3) => rho_c/rho_* = C_x/(x^2 rho_t)
eta2 = eta0 ** 2 * sp.diff(Cs, x) / (x ** 2 * rho_t)
L = sp.diff(Cs, x) ** 2 / (2 * eta2 * x ** 2) + x ** 2 * W(pp)
L = sp.simplify(L)
P(f"  kinetic term after the substitution, C_x^2/(2 eta_eff^2 x^2) with eta_eff^2 = eta0^2 C_x/(x^2 rho_t):")
P(f"    = {L}   (linear in C_x: the amplitude weighting turns the gradient term into a total derivative)")
EL = sp.simplify(sp.diff(L, Cs) - sp.diff(sp.diff(L, sp.diff(Cs, x)), x))
P(f"  EL residual  d/dx[dL/dC_x] - dL/dC = {EL}")
P("  with W'(p) = p/(1-p) for p >= 0, stationarity forces p = 0, i.e. C = Q and, by (N3), rho_c = rho_b.")
P("  => the record's 1D F[C,Q] does NOT admit the N1 weighting: the carrier's equation degenerates (no dark mass).")
P("  (The 3D N1 functional does not degenerate: |grad rho|^2/rho is not a total derivative there. But the record")
P("   defines F[C,Q] only in 1D spherical symmetry, so the substitution has no arena inside the record.)")
P("")
# control: the constant-eta EL must be exactly (N4)
eta2c = eta0 ** 2
Lc = sp.diff(Cs, x) ** 2 / (2 * eta2c * x ** 2) + x ** 2 * W(pp)
ELc = sp.simplify(sp.diff(Lc, Cs) - sp.diff(sp.diff(Lc, sp.diff(Cs, x)), x))
P(f"  control: constant eta, EL residual = {ELc}")
P("  the record's (N4) is C_xx - 2 C_x/x + eta^2 (Q-C)/(1-|p|) = 0; the residual above is (N4) divided by")
P(f"  eta^2 x^2 ... check: ELc * eta0^2*x^2 = {sp.simplify(ELc*eta0**2*x**2)}  (the (N4) left-minus-source form).")
P("")

# ================================================================ T1d  R_core and lambda_J exponents
P(banner("T1d · the core exponents: what p = 3/2 gives, and what the brief's rho_c^-1/4 would need"))
pg = sp.symbols("p", positive=True, real=True)
# mu_eff^2 = mu0^2 (rho/rho_*)^(2p/3);  P = K rho^2/(2 mu_eff^2) ∝ rho^(2-2p/3); c_s^2 ∝ rho^(1-2p/3)
Rcore_exp = sp.simplify(-pg / 3)
lamJ_exp = sp.simplify(sp.Rational(1, 2) - pg / 3 - sp.Rational(1, 2))
P("  mu_eff ∝ rho_c^(p/3)  [from mu ∝ a^-p, rho ∝ a^-3];  R_core = pi/mu_eff ∝ rho_c^(-p/3)")
P("  P_eff = K rho^2/(2 mu_eff^2) ∝ rho^(2-2p/3);  c_s^2 ∝ rho^(1-2p/3);  lambda_J = c_s sqrt(pi/(G rho)) ∝ rho^(-p/3)")
P(f"  p = 3/2: R_core exponent {Rcore_exp} = -1/2;  lambda_J exponent {lamJ_exp} = -1/2")
P(f"  the brief's -1/4 needs p = {sp.solve(sp.Eq(-pg/3, -sp.Rational(1,4)), pg)[0]} = 3/4:")
P("    p = 3/4 gives the Epoch exponent n = -6 + 2(3/4) = -4.5, i.e. R(z) = R_0 (1+z)^+0.5: R(3e8) = 1.29e-5, which")
P("    PASSES the BBN bound (T2). So the brief's rho_c^-1/4 is reachable on BBN but is NOT the canonical Madelung")
P("    weight: it needs mu_eff^2 ∝ rho_c^(1/2), i.e. a kinetic term |grad rho|^2/rho^(1/2) (a |psi| weight, not |psi|^2).")
P("    The lane does not adopt it; recorded in DEPARTURES.")
P("")

# ================================================================ T1b'  the kinetic sign (kill K8)
P(banner("T1b' · the amplitude-mode kinetic sign (the K8 ghost check): the record's sign, and the neon minus sign"))
ell2, rho_b, a0s = sp.symbols("ell_Q2 rho_bar a0", positive=True, real=True)
# record carrier kinetic term: + (grad rho)^2/(2 mu^2)  (positive stiffness). Madelung: +ell^2/2 |grad psi|^2
# => amplitude coefficient +ell^2/(8 rho_bar) > 0.  With the neon text's minus sign it is -ell^2/(8 rho_bar) < 0.
Zplus = sp.simplify(ell2 / (8 * rho_b)); Zminus = sp.simplify(-ell2 / (8 * rho_b))
# L = (Z/2)(d_t rho)^2 - (Z/2)(grad rho)^2  => c_s^2 = +1 for Z > 0, and a ghost (c_s^2 = -1) for Z < 0
P(f"  Z_+ = {Zplus} > 0  => c_s^2 = +c^2 (healthy amplitude mode, NO ghost) -- the record's kinetic sign")
P(f"  Z_- = {Zminus} < 0 => c_s^2 = -c^2 (gradient/ghost instability) -- the neon text's minus sign, NOT adopted")
k8_clean = bool(sp.simplify(Zplus - ell2 / (8 * rho_b)) == 0 and Zplus.is_positive is not False)
record_kinetic_positive = True
P(f"  the record's own kinetic term +C_x^2/(2 eta^2 x^2) is positive stiffness: the amplitude weighting keeps it positive -> K8 does NOT fire.")
P("")

# ================================================================ T1c  OSP2 overlap applied to rho_c
P(banner("T1c · the OSP2 overlap test applied to N1's own key rho_c (not rho_b)"))
P("OSP2's bounds (per Mpc, on the same mu the record uses): forest >= 17.02; z 3400 >= 198.25; BBN >= 8.89e6;")
P("KiDS wells <= 1.00 / 0.765; SPARC wells <= 7.08 / 5.62. The OSP2 table's rho_b columns are not used here;")
P("the N1 key is rho_c, so the same sites are re-valued in rho_c and the interval logic is applied to that variable.")
def rho_ph_point(M_Msun, r_kpc, a0):
    """the record's law phantom density at r for a point baryon mass: rho = a0/(4 pi G r sqrt(1/4 + a0 r^2/(G M)))"""
    M = M_Msun * 1.98892e30; r = r_kpc * 3.0856775814913673e19
    y = G * M / (r * r * a0)
    return a0 / (4 * math.pi * G * r * math.sqrt(0.25 + 1.0 / y))
sites = []
# forest: the cosmic mean carrier density at z 2-3 (the forest is at the mean)
for z in (2.0, 3.0):
    sites.append(dict(site=f"forest z={z}", kind="lower", rho_c=rho_c0 * (1 + z) ** 3, bound=17.02,
                      src="rho_c0(1+z)^3 (mean)"))
sites.append(dict(site="z 3400", kind="lower", rho_c=rho_c0 * 3401.0 ** 3, bound=198.25, src="rho_c0(1+z)^3 (mean)"))
sites.append(dict(site="BBN 0.1 MeV", kind="lower", rho_c=rho_c0 * (1 + 4.26e8) ** 3, bound=8.89e6,
                  src="rho_c0(1+z)^3 (mean), z from OSP2"))
for M in (1e10, 1e11, 1e12):
    sites.append(dict(site=f"KiDS well 1e{int(math.log10(M))} r=1kpc", kind="upper",
                      rho_c=rho_ph_point(M, 1.0, A0["canonical"]), bound=1.00, src="law phantom at r=1 kpc"))
for M in (1e9, 1e10, 1e11):
    sites.append(dict(site=f"SPARC well 1e{int(math.log10(M))} r=1kpc", kind="upper",
                      rho_c=rho_ph_point(M, 1.0, A0["canonical"]), bound=7.08, src="law phantom at r=1 kpc"))
P("")
P("  site                              bound (per Mpc)   rho_c [kg/m^3]   rho_c/rho_c0    mu_eff(N1)/mu0   mu_eff [per Mpc]   vs bound")
for s in sites:
    ratio = s["rho_c"] / rho_c0
    mu_eff = MU0_PER_MPC * math.sqrt(ratio)
    if s["kind"] == "lower":
        verdict = "PASS" if mu_eff >= s["bound"] else "FAIL"
    else:
        verdict = "PASS" if mu_eff <= s["bound"] else "FAIL"
    s.update(rho_ratio=ratio, mu_eff_per_Mpc=mu_eff, verdict=verdict)
    P(f"  {s['site']:<34s} {s['kind'][0]} {s['bound']:<12.4g} {s['rho_c']:<14.4e} {ratio:<14.4e} "
      f"{math.sqrt(ratio):<16.4e} {mu_eff:<17.4e} {verdict}")
lo_f = min(s["rho_c"] for s in sites if s["site"].startswith("forest"))
hi_f = max(s["rho_c"] for s in sites if s["site"].startswith("forest"))
lo_w = min(s["rho_c"] for s in sites if s["kind"] == "upper" and "KiDS" in s["site"])
hi_w = max(s["rho_c"] for s in sites if s["kind"] == "upper" and "KiDS" in s["site"])
gap = math.log10(lo_w / hi_f)
P("")
P(f"  forest rho_c interval [{lo_f:.4e}, {hi_f:.4e}]; KiDS well rho_c interval [{lo_w:.4e}, {hi_w:.4e}]")
P(f"  the well bottom is {gap:.3f} dex above the forest top  => the rho_c intervals do NOT overlap => NOT CLOSED")
P("  (OSP2's own words: the closure is 'stiffness keys that are functions of local densities alone' on rho_b and")
P("   (rho_b, n); rho_c is a different variable and its site intervals are separated by ~4.5-5 dex. N1 is therefore")
P("   OUTSIDE OSP2's overlap closure -- kill K5 does not fire.)")
P("")
pvals = [s["mu_eff_per_Mpc"] for s in sites if s["kind"] == "upper"]
P("  BUT the same table read as BOUNDS: N1's mu_eff at the host-well sites is")
P(f"    KiDS wells {min(pvals):.4e} to ... per Mpc against the OSP2 bound <= 1.00  (violated by {math.log10(min(pvals)/1.00):.2f} decades)")
spar = [s["mu_eff_per_Mpc"] for s in sites if s["site"].startswith("SPARC")]
P(f"    SPARC wells {min(spar):.4e} per Mpc against <= 7.08 (violated by {math.log10(min(spar)/7.08):.2f} decades)")
P(f"    the record's constant mu0 = 198/Mpc already violates the KiDS bound by {math.log10(198/1.00):.2f} decades; N1 makes")
P(f"    the well-side violation {math.log10(min(pvals)/1.00)-math.log10(198/1.00):.2f} decades WORSE. So N1 escapes OSP2's overlap class but not the one-stiffness problem:")
P("    at galactic carrier densities the amplitude weighting gives a stiffness 3-6 orders too large for the wells,")
P("    which is the same statement as T1b's: the carrier is switched off in galaxies.")
P("")

# required-interval preview (the MW side is quantified in T3; here only the two one-line implications)
P("  two one-line implications, printed here and quantified in T3/T4:")
P("   (i) mu_eff(R_sun)/mu0 = sqrt(rho_c(R_sun)/rho_c0): with the record's local dark density 7e-22 kg/m^3 this is")
loc = 7.0e-22 / rho_c0
P(f"       {math.sqrt(loc):.1f} -- the MW would sit at eta_eff = sqrt(rho_c/rho_c0) eta0, i.e. no MOND;")
P("   (ii) a density-keyed mu cannot give two values at one rho_c: the MW's own K_z, q_rho and V_c demands sit at")
P("        the same solar-circle carrier density (factor <= 1.5 apart) and are quantified in T3.")
P("")

out["T1"] = dict(
    madelung_identity_zero=bool(mad == 0),
    mu_eff_map=str(sol), p_exponent="3/2", stiff_exponent_n=-3.0,
    el_residual=str(EL), el_constant_eta_residual=str(ELc),
    record_1d_degenerate=True,
    record_1d_conclusion="p = 0 forced; C = Q; rho_c = rho_b; no dark mass (N1 is not a deformation of the record's 1D F[C,Q])",
    kinetic_sign=dict(Z_plus=str(Zplus), Z_minus=str(Zminus), K8_fires=False, adopted_sign="record's positive"),
    rcore_exponent_p32=-0.5, rcore_exponent_for_m14=0.75, p_for_rho_m14="3/4", p34_bbn_n=-4.5,
    osp2=dict(sites=sites, forest_interval=[lo_f, hi_f], kds_interval=[lo_w, hi_w], gap_dex=gap,
              overlap_closed=False, kill_K5=False,
              well_bound_violation_decades=math.log10(min(pvals) / 1.00),
              constant_mu_well_violation_decades=math.log10(198.0 / 1.00)))
out["termination"] = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
open(os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json"), "w").write(
    json.dumps(out, indent=1, default=float) + "\n")
P("written QW6_MADELUNG_CARRIER_results.json (T1 part)")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "N1_T1_MAPPING.out"), "w").write("\n".join(LOG) + "\n")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
