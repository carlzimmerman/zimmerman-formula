"""LSM1 derivations (sympy for algebra, SI numbers both footings). FROZEN_CRITERIA.md sections 3 and 5.
usage: python3 lsm1_derive.py [--mutate]   ->  lsm1_derive.out / lsm1_derive.json  (MUTATE: *_MUTATE.*)
"""
import sys, json, math
import sympy as sp

MUTATE = "--mutate" in sys.argv
OUT = {}; FAILS = []
def P(s=""): print(s, flush=True)
def check(name, ok, msg):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    if not ok: FAILS.append(name)
    OUT.setdefault("checks", {})[name] = dict(ok=bool(ok), msg=msg)

# ---------------------------------------------------------------- constants (SI)
G = 6.674e-11; C = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0857e16; AU = 1.495978707e11; KPC = 1e3 * PC
MPC = 1e6 * PC; RSUN = 6.957e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}        # record per-footing a0 (KMS1 / MUT1)
Z = math.sqrt(32 * math.pi / 3)
H0 = Z * A0["alt"] / C                                   # alt footing: a0 = c H0 / Z (HFX1 K0)
FOOT = ("canonical", "alt")
WIN = {"canonical": (21.8, 270.5), "alt": (22.9, 270.5)}  # HFX1 L* window, pc
L25 = 25.0

# ================================================================ M2 (sympy): kernel, lambda(x), nonlinear switch size
P("== M2 sympy: SKY1 kernel lengths and the stiffness term's nonlinear size")
x, Ls, r, a, c, eps = sp.symbols("x L_star r a0 c epsilon", positive=True)
p = sp.Function("p")
lam_par = Ls / sp.sqrt(2 * x * (x + 2)); lam_perp = Ls / sp.sqrt(2 * x)
P(f"  lambda_par = {lam_par}; lambda_perp = {lam_perp}")
P(f"  d lambda_par / dx = {sp.simplify(sp.diff(lam_par, x))}  (< 0: the cloud shrinks as the local field grows)")
assert sp.simplify(sp.diff(lam_par, x) + Ls * (x + 1) / (sp.sqrt(2) * (x * (x + 2)) ** sp.Rational(3, 2))) == 0
# K P = (a0/c^2) p(r) rhat on a leaf, 0 <= p <= 1 (W3: |K P| < a0 pointwise). Pi = D.P:
KPi = sp.simplify((1 / r ** 2) * sp.diff(r ** 2 * (a / c ** 2) * p(r), r))
gPi = sp.simplify(Ls ** 2 / 2 * KPi)
P(f"  K Pi = {KPi};  gamma_L Pi = (L*^2/2) K Pi = {gPi}")
gPi_cap = sp.simplify(gPi.subs(p(r), 1).doit())
P(f"  at the cap (p = 1, strong field near a mass): gamma_L Pi = {gPi_cap}")
r_nl = sp.solve(sp.Eq(gPi_cap, eps), r)[0]
P(f"  gamma_L Pi = epsilon at r = {r_nl}  (independent of the mass M)")
OUT["M2_sympy"] = dict(KPi=str(KPi), gPi_cap=str(gPi_cap), r_nl=str(r_nl))
m2 = {}
for f in FOOT:
    a0 = A0[f]; L = L25 * PC
    rn = L ** 2 * a0 / C ** 2
    row = dict(r_nl_m=rn, r_nl_AU=rn / AU, r_nl_Rsun=rn / RSUN, gPi_at_Mercury=rn / (0.387 * AU), gPi_at_1AU=rn / AU,
               gPi_at_L=rn / L, Lwin_hi_r_nl_AU=(WIN[f][1] * PC) ** 2 * a0 / C ** 2 / AU)
    m2[f] = row
    P(f"  [{f}] L* = 25 pc: r_nl = L*^2 a0/c^2 = {rn:.3e} m = {rn / AU:.3e} AU = {rn / RSUN:.2f} R_sun; "
      f"gamma_L Pi at Mercury {row['gPi_at_Mercury']:.2e}, 1 AU {row['gPi_at_1AU']:.2e}, r = L* {row['gPi_at_L']:.2e} "
      f"(= L* a0/c^2); window top 270.5 pc: r_nl = {row['Lwin_hi_r_nl_AU']:.3f} AU")
OUT["M2_nonlinear"] = m2

def lam(xx, L, along=True): return L / math.sqrt(2 * xx * (xx + 2)) if along else L / math.sqrt(2 * xx)

P("\n== K1: SKY1's cloud lengths at the Sun (x0 = 2.48 / 2.05)")
for f, x0, ref in (("canonical", 2.48, 0.212), ("alt", 2.05, 0.245)):
    v = lam(x0, 1.0); check(f"K1_{f}", abs(v - ref) < 0.0015, f"lambda_par/L* = {v:.4f} (SKY1 {ref})")

# self-consistent screen radius r = lambda(x(r)), x(r) = sqrt(x0^2 + (r_M/r)^4)
def r_screen(Mb, ge, a0, L, along=True):
    """outer root of r = lambda(x(r)): the largest r inside which the local cloud still covers r (run-1 bug: the bisection
    took the inner crossing r_in = sqrt(2) r_M^2 / L of the along branch; fixed here, departure D2)."""
    rM = math.sqrt(G * Mb * MSUN / a0); x0 = ge / a0
    fn = lambda rr: rr - lam(math.sqrt(x0 ** 2 + (rM / rr) ** 4), L, along)
    grid = [1e-6 * PC * 10 ** (k / 50) for k in range(651)]
    neg = [k for k in range(len(grid)) if fn(grid[k]) < 0]
    if not neg: return 0.0
    lo, hi = grid[neg[-1]], grid[min(neg[-1] + 1, len(grid) - 1)]
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if fn(mid) > 0: hi = mid
        else: lo = mid
    return math.sqrt(lo * hi)

GE_SUN, GE_WB = 2.32e-10, 1.9e-10
P4_X0 = {"canonical": (0.74, 0.014), "alt": (0.65, 0.012)}     # SKY1's Pal 4 host fields (x0 = g_e/a0)
M_MW_B = 6.0e10                                             # MW baryons, Msun (departure D1)
SATS = {"Fornax": (4e7, 0.71, 147.), "Sculptor": (3e6, 0.28, 86.), "Draco": (5e5, 0.22, 76.), "Carina": (5e5, 0.25, 106.),
        "Leo I": (6e6, 0.25, 254.), "Crater II": (4e5, 1.07, 117.)}   # (M_b Msun, r_1/2 kpc [KSD1 / KMS1], D kpc [D1])
LGRID = [21.8, 25.0, 100.0, 270.5]

P("\n== M2: the action's own screen radius r_s(M, g_ext) (self-consistent r = lambda(x(r)); local linearisation)")
m2r = {}
for f in FOOT:
    a0 = A0[f]; rows = {}
    bodies = [("Sun", 1.0, GE_SUN), ("WB 1.5 Msun", 1.5, GE_WB),
              ("Pal 4 high host", 3e4, P4_X0[f][0] * a0), ("Pal 4 low host", 3e4, P4_X0[f][1] * a0)]
    for nm, Mb, ge in bodies:
        rows[nm] = {str(L): [r_screen(Mb, ge, a0, L * PC, True) / PC, r_screen(Mb, ge, a0, L * PC, False) / PC] for L in LGRID}
        P(f"  [{f}] {nm:16s} x0 {ge / a0:6.3f}: r_s along/across (pc) at L* = " +
          ", ".join(f"{L}: {rows[nm][str(L)][0]:.3g}/{rows[nm][str(L)][1]:.3g}" for L in LGRID))
    m2r[f] = rows
OUT["M2_r_screen_pc"] = m2r

P("\n== M2 dwarfs: the action's cloud against r_1/2 (MW dSphs; host g_e = sqrt(G M_MW,b a0)/D; x = local total field)")
m2d = {}
for f in FOOT:
    a0 = A0[f]; rows = {}
    for nm, (Mb, rh, D) in SATS.items():
        ge = math.sqrt(G * M_MW_B * MSUN * a0) / (D * KPC)
        xs = G * Mb * MSUN / (rh * KPC) ** 2 / a0
        xx = math.sqrt((ge / a0) ** 2 + xs ** 2)
        Lmax_perp = rh * 1e3 * math.sqrt(2 * xx); Lmax_par = rh * 1e3 * math.sqrt(2 * xx * (xx + 2))
        rows[nm] = dict(x0=ge / a0, x_self=xs, x=xx, Lmax_perp_pc=Lmax_perp, Lmax_par_pc=Lmax_par,
                        ratio_perp_at_25=lam(xx, 25.0, False) / (rh * 1e3), ratio_perp_at_270=lam(xx, 270.5, False) / (rh * 1e3))
        P(f"  [{f}] {nm:10s} x0 {ge / a0:.3f} x_self {xs:.3f}: lambda_perp/r_1/2 = {rows[nm]['ratio_perp_at_25']:.3f} at 25 pc, "
          f"{rows[nm]['ratio_perp_at_270']:.3f} at 270.5 pc; unscreened needs L* < {Lmax_perp:.0f} pc (across) / {Lmax_par:.0f} (along)")
    worst = min(rows.values(), key=lambda v: v["Lmax_perp_pc"])
    wn = [k for k, v in rows.items() if v is worst][0]
    P(f"  [{f}] tightest dwarf: {wn}: L* < {worst['Lmax_perp_pc']:.0f} pc across ({worst['Lmax_par_pc']:.0f} along) "
      f"against the window top 270.5 pc")
    rows["_tightest"] = dict(name=wn, Lmax_perp_pc=worst["Lmax_perp_pc"], Lmax_par_pc=worst["Lmax_par_pc"])
    m2d[f] = rows
OUT["M2_dwarfs"] = m2d

# ================================================================ M1: L* = c_mu / mu_K
P("\n== M1: khronon mass tie L* = c_mu / mu_K against the record's mu_K bounds (SLR1 W1)")
MU_LO = {"cold z3400": 198.25, "BBN (all-radiation stiff)": 2.30e6, "BBN": 8.89e6}   # lower bounds, /Mpc
MU_HI = {"canonical": {"KiDS host-free": 1.00, "SPARC": 7.08, "Saturn": 6.22e3},
         "alt": {"KiDS host-free": 0.77, "SPARC": 5.62, "Saturn": 6.22e3}}             # upper bounds, /Mpc
check("K2_198", abs(MPC / 198.0 / PC - 5051) < 1, f"1/(198 /Mpc) = {MPC / 198.0 / PC:.1f} pc (SKY1 5051)")
check("K2_BBN", abs(MPC / 8.89e6 / PC - 0.1125) < 0.001, f"1/(8.89e6 /Mpc) = {MPC / 8.89e6 / PC:.4f} pc (SKY1 0.112)")
if MUTATE:
    MU_LO = {"PLANTED forced mu_K": 4.0e4}; MU_HI = {f: {"PLANTED forced mu_K": 4.0e4} for f in FOOT}
m1 = {}
for f in FOOT:
    lo_mu = max(MU_LO.values()); hi_mu = min(MU_HI[f].values())
    Lw = WIN[f]
    need = (MPC / (Lw[1] * PC), MPC / (Lw[0] * PC))          # mu_K needed for L* = 1/mu_K in the window, /Mpc
    consistent = lo_mu <= hi_mu
    inter = (max(lo_mu, need[0]), min(hi_mu, need[1]))
    forced_in_window = consistent and inter[0] <= inter[1]
    cmu_lo = lo_mu * Lw[0] * PC / MPC                        # c_mu = mu_K L*: with mu_K >= lo_mu, L* >= 21.8 -> c_mu >= this
    cmu_hi = hi_mu * Lw[1] * PC / MPC                        # with mu_K <= hi_mu, L* <= 270.5 -> c_mu <= this
    m1[f] = dict(mu_lower=lo_mu, mu_upper=hi_mu, record_consistent=consistent, mu_needed=need,
                 L_from_lower_pc=MPC / lo_mu / PC, L_from_upper_pc=MPC / hi_mu / PC,
                 forced_in_window=forced_in_window, c_mu_needed_by_lower=cmu_lo, c_mu_needed_by_upper=cmu_hi,
                 word="FORCED-PASSES" if forced_in_window else "FORCED-BREAKS")
    P(f"  [{f}] record: mu_K >= {lo_mu:.4g} /Mpc (L* <= {MPC / lo_mu / PC:.4g} pc), mu_K <= {hi_mu:.4g} /Mpc "
      f"(L* >= {MPC / hi_mu / PC:.4g} pc); record bounds mutually consistent: {consistent}")
    P(f"  [{f}] window {Lw} pc needs mu_K in [{need[0]:.4g}, {need[1]:.4g}] /Mpc; inside the record's bounds: {forced_in_window}")
    P(f"  [{f}] a tie mu_K L* = c_mu would need c_mu >= {cmu_lo:.4g} (cosmology side) and c_mu <= {cmu_hi:.4g} (galaxy side)"
      f" -> word {m1[f]['word']}")
OUT["M1"] = m1

# ================================================================ M3: Jeans / relaxation length
P("\n== M3: Jeans length of a medium, L_J = c_s sqrt(pi / (G rho))")
rho_s, cs_s, G_s = sp.symbols("rho c_s G", positive=True)
LJ = cs_s * sp.sqrt(sp.pi / (G_s * rho_s))
dLJ = sp.simplify(sp.diff(LJ, rho_s))
P(f"  L_J = {LJ};  dL_J/drho = {dLJ}  (< 0: lower density -> longer screen)")
g_s, r_s_ = sp.symbols("g r", positive=True)
rhobar = 3 * g_s / (4 * sp.pi * G_s * r_s_)
P(f"  enclosed mean density at fixed acceleration g: rho_bar = {rhobar}; d/dr = {sp.simplify(sp.diff(rhobar, r_s_))} (< 0)")
MSPC3 = MSUN / PC ** 3
rho_crit = 3 * H0 ** 2 / (8 * math.pi * G); rho_b_bar = 0.049 * rho_crit; rho_cold = 5.41 * rho_b_bar
m3 = dict(H0_kms_Mpc=H0 * MPC / 1e3, rho_cold_msun_pc3=rho_cold / MSPC3)
DENS = {"local baryons (Sun, WB)": 0.084, "cold component, cosmic mean": rho_cold / MSPC3, "Pal 4 hot halo at 109 kpc": 3.4e-6}
for nm, rho in DENS.items():
    cs = [Lp * PC * math.sqrt(G * rho * MSPC3 / math.pi) for Lp in (21.8, 25.0, 270.5)]
    m3[nm] = dict(rho=rho, cs_for_window_ms=cs)
    P(f"  c_s needed for L_J = 21.8 / 25 / 270.5 pc at rho = {rho:.3g} Msun/pc^3 ({nm}): "
      + " / ".join(f"{v:.3g} m/s" for v in cs))
P("  record on c_s of the cold component: dust (c_s = 0 -> L_J = 0, no screen); upper bounds only (forest <= 6-13 km/s, "
  "H6 today <= 270-330 km/s). No record equation fixes c_s -> a new fitted constant.")
sign = +0.5 if MUTATE else -0.5
def LJ_env(rho): return L25 * (rho / 0.084) ** sign
m3["Pal4_L_pc"] = LJ_env(3.4e-6)
P(f"  calibrated (c_s fitted so L_J(0.084) = 25 pc): Pal 4 environment L = {m3['Pal4_L_pc']:.4g} pc (LMAX 270.5); "
  f"G12 needs rho >= {0.084 * (25 / 270.5) ** 2:.3g} Msun/pc^3 everywhere a graded length is read")
m3d = {}
for nm, (Mb, rh, D) in SATS.items():
    rho = 0.5 * Mb / (4 / 3 * math.pi * (rh * 1e3) ** 3)
    L = LJ_env(rho); m3d[nm] = dict(rho_own=rho, L_pc=L, L_over_rhalf=L / (rh * 1e3))
    P(f"  dwarf {nm:10s} own rho_bar(<r_1/2) {rho:.3g}: L_J = {L:.4g} pc, L_J/r_1/2 = {L / (rh * 1e3):.3f}")
m3["dwarfs_own"] = m3d
fr = [v["L_over_rhalf"] for v in m3d.values()]
m3["dwarf_side"] = "larger screen for lower density" if (sign < 0) else "smaller screen for lower density"
P(f"  dwarf side: {m3['dwarf_side']}; max L_J/r_1/2 over the six = {max(fr):.3f}")
# the zinger at a0: binary (0.1 pc) vs dwarf (300 pc)
zr = {}
for f in FOOT:
    rb = lambda rr: 3 * A0[f] / (4 * math.pi * G * rr * PC) / MSPC3
    zr[f] = dict(rho_bar_binary_0p1pc=rb(0.1), rho_bar_dwarf_300pc=rb(300.0), rho_bar_at_L25=rb(25.0))
    P(f"  [{f}] at g = a0: rho_bar(0.1 pc) = {rb(0.1):.4g}, rho_bar(25 pc) = {rb(25.0):.4g}, rho_bar(300 pc) = {rb(300.):.4g} Msun/pc^3")
m3["zinger"] = zr
OUT["M3"] = m3

# ================================================================ M4: lengths from a0, c, G, H0, rho_DE
P("\n== M4: the lengths the cosmological constants make, and the pure number each needs for 25 pc")
m4 = {}
for f in FOOT:
    a0 = A0[f]
    rho_de = (2 * a0 / C) ** 2 / G if f == "canonical" else 0.685 * rho_crit
    Ls_ = {"c^2/a0": C ** 2 / a0, "c/H0": C / H0, "c/sqrt(G rho_DE)": C / math.sqrt(G * rho_de)}
    m4[f] = {k: dict(L_pc=v / PC, pure_number_needed=L25 * PC / v) for k, v in Ls_.items()}
    P(f"  [{f}] " + "; ".join(f"{k} = {v / PC:.3e} pc (needs x {L25 * PC / v:.3e})" for k, v in Ls_.items()))
P(f"  the record's pure numbers: kappa = 1/2, Z = {Z:.4f}, 5.41, 2 pi; reaching ~1e-9 needs a high power "
  f"(Z^-12 = {Z ** -12:.3e}; (1/2)^30 = {0.5 ** 30:.3e}) -> NUMEROLOGY (HFX1 alphabet already graded L* NUMEROLOGY-LEVEL)")
OUT["M4"] = m4

# ================================================================ M5: what the action already implies
P("\n== M5")
w = 230e3
RA = 2 * G * MSUN / w ** 2
OUT["M5"] = dict(RA_sun_AU=RA / AU, RA_pal4_pc=RA * 3e4 / PC, R3_MW_kpc=99.5,
                 r_nl_note="see M2: gamma_L Pi = O(1) only inside L*^2 a0/c^2 (about one solar radius), mass-independent")
P(f"  (b) clock accretion radius R_A = 2 G M / w^2 at w = 230 km/s: Sun {RA / AU:.4f} AU (Saturn at 9.58 AU outside it), "
  f"Pal 4 {RA * 3e4 / PC:.4f} pc")
P("  (a) KMS1's motion screen needs a relaxation of the charge; SKY1 M1: action (A) has no dissipation channel -> NOT IN THE ACTION;"
  " KSD1: it makes the MW dSphs Newtonian (1.2 dex low)")
P("  (c) PA4 superfluid breakdown radius: low by 2.0e4 / 1.7e4 and the opposite sense (record)")
P("  (d) rule 6's R_3 = 99.5 kpc (MW): the law holds INSIDE R_3 (the opposite role), and 4000x the window top")

OUT["fails"] = FAILS
json.dump(OUT, open("lsm1_derive_MUTATE.json" if MUTATE else "lsm1_derive.json", "w"), indent=1, default=float)
P(f"\nchecks failed: {FAILS}")
