"""MCM1 derivations: microscopic clock media (C0-C4) matched symbolically onto action (A)'s clock + law sector;
kappa and L* per forced member, both footings. FROZEN_CRITERIA.md sections 3-7.
usage: python3 mcm1_derive.py [--mutate]   ->  mcm1_derive.out / mcm1_derive.json   (MUTATE: *_MUTATE.*)
C4 is the Path A (quarantined) particle reading: its numbers are labelled and are not the framework's.
"""
import sys, json, math
from fractions import Fraction
import sympy as sp

MUTATE = "--mutate" in sys.argv
OUT = {"mutate": MUTATE}; FAILS = []
def P(s=""): print(s, flush=True)
def check(name, ok, msg):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    if not ok: FAILS.append(name)
    OUT.setdefault("checks", {})[name] = dict(ok=bool(ok), msg=msg)

# ---------------------------------------------------------------- frozen numbers (section 4)
G = 6.674e-11; C = 2.99792458e8; HBAR = 1.054571817e-34; EV = 1.602176634e-19; PC = 3.0857e16; MSUN = 1.98847e30
MPC = 1e6 * PC; AU = 1.495978707e11; KPC = 1e3 * PC
H0 = 67400.0 / MPC
RHO_CRIT = 3 * H0 ** 2 / (8 * math.pi * G)
OMEGA = {"canonical": 0.6847, "alt": 1.0}
RHO_DE = {f: OMEGA[f] * RHO_CRIT for f in OMEGA}                     # kg/m^3 (PA4 footing densities)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}                    # grading only
FOOT = ("canonical", "alt")
KWIN = (0.30, 0.70)
LWIN = {"canonical": (21.8, 270.5), "alt": (22.9, 270.5)}             # pc
DSPH_TOP = {"canonical": 106.0, "alt": 101.0}                         # LSM1 diagnostic, beside
BAND = (0.5, 2.0)                                                     # matching-factor band
MPL_RED_KG = math.sqrt(HBAR * C / (8 * math.pi * G))                  # reduced Planck mass, kg
HBARC_EVM = HBAR * C / EV                                             # eV m
RHO_C_COSMIC = 0.2607 * RHO_CRIT                                      # 5.41 x Omega_b 0.04819
MSUNPC3 = MSUN / PC ** 3
DENS = {"cosmic_cold": RHO_C_COSMIC, "sun_baryons": 0.084 * MSUNPC3, "MW_point": 1e7 * MSUN / KPC ** 3,
        "Pal4_env": 3.4e-6 * MSUNPC3}
PA4_M_EV = {"canonical": 0.2076, "alt": 0.2172}
L25 = 25.0

def LH(f): return C / math.sqrt(G * RHO_DE[f])                       # m
def in_win(Lpc, f, band=BAND):
    lo, hi = LWIN[f]; return (Lpc * band[1] >= lo) and (Lpc * band[0] <= hi)   # band overlaps window
def gate_proxy(Lpc, f):
    lo, hi = LWIN[f]
    if Lpc * BAND[1] < 1000 * AU / PC: return "below ~1000 AU: Solar System outside the screen (G1 by citation) and G6 FAILS"
    if Lpc * BAND[1] < lo: return "below window: G6 FAILS (LSM1 M1a/b, 9/6/2/0)"
    if Lpc * BAND[0] > 5000: return "above ~5 kpc: the screen swallows the law (LSM1 M1c)"
    if Lpc * BAND[0] > hi: return "above 270.5 pc: G12/G16 NOT GRADED (LMAX)"
    return "IN WINDOW (grade with MUT1 evaluate)"

# ================================================================ controls
P("== Controls")
for f in FOOT:
    a0k = 0.5 * C * math.sqrt(G * RHO_DE[f])
    check(f"K0_{f}", abs(a0k / A0[f] - 1) < 1e-3, f"kappa=1/2 x c sqrt(G rho_DE) = {a0k:.5e} vs record a0 {A0[f]:.5e}")
for f, ref in (("canonical", 2.2401), ("alt", 2.4626)):
    Lam_meV = (RHO_DE[f] * C ** 2 * HBARC_EVM ** 3 / EV) ** 0.25 * 1e3
    check(f"K1_Lambda_{f}", abs(Lam_meV - ref) < 2e-3, f"Lambda_s = {Lam_meV:.4f} meV (PA4 {ref})")
check("K1_alpha3", abs(0.5 / math.sqrt(8 * math.pi) - 0.099736) < 1e-6, f"kappa/sqrt(8 pi) = {0.5 / math.sqrt(8 * math.pi):.6f}")
k2 = L25 * PC / (C ** 2 / A0["canonical"])
check("K2_M4", abs(k2 - 8.0e-10) / 8.0e-10 < 0.01, f"25 pc / (c^2/a0) canonical = {k2:.3e} (LSM1 8.0e-10)")

# ================================================================ C0: hbar-free media (dimensional theorem)
P("\n== C0 sympy: lengths from {G, c, rho} (no hbar) and the one dimensionless group once hbar enters")
a, b, d, e = sp.symbols("a b d e")
# dims (m, kg, s): G = m^3 kg^-1 s^-2, c = m s^-1, rho = kg m^-3, hbar = m^2 kg s^-1
sol = sp.solve([3 * a + b - 3 * d - 1, -a + d, -2 * a - b], [a, b, d], dict=True)[0]
P(f"  length = G^a c^b rho^d: {sol}  -> unique: L_H = c / sqrt(G rho)")
check("C0_unique_length", sol == {a: -sp.Rational(1, 2), b: 1, d: -sp.Rational(1, 2)}, "no free exponent without hbar")
Mdim = sp.Matrix([[3, 1, -3, 2], [-1, 0, 1, 1], [-2, -1, 0, -1]])   # columns G, c, rho, hbar; rows m, kg, s
ns = Mdim.nullspace()
P(f"  dimensionless groups with hbar: {[list(v.T) for v in ns]}  (exponents of G, c, rho, hbar)")
check("C0_one_group_with_hbar", len(ns) == 1, "exactly one: N = rho / rho_Planck = hbar G^2 rho / c^5")
kap, Ls, LHs, nn = sp.symbols("kappa L_star L_H n", positive=True)
# with a0 = kappa c sqrt(G rho): c^2/a0 = L_H/kappa, a0/(G rho) = kappa L_H (sympy check)
cc, GG, rr = sp.symbols("c G rho", positive=True)
a0s = kap * cc * sp.sqrt(GG * rr); LHsym = cc / sp.sqrt(GG * rr)
check("C0_c2_over_a0", sp.simplify(cc ** 2 / a0s - LHsym / kap) == 0, "c^2/a0 = L_H / kappa")
check("C0_a0_over_Grho", sp.simplify(a0s / (GG * rr) - kap * LHsym) == 0, "a0/(G rho) = kappa L_H")
c0 = {}
for f in FOOT:
    lh = LH(f); need = L25 * PC / lh
    lo, hi = LWIN[f]
    # best reach: kappa^n x prefactor, |n| <= 4, prefactor in [1/(4 pi)^2, (4 pi)^2], kappa in the window
    reach_lo = min(KWIN[0] ** 4, KWIN[1] ** 4) / (4 * math.pi) ** 2
    members = {"C0a c^2/a0": lh / 0.5, "C0b c/sqrt(G rho_DE)": lh, "C0c a0/(G rho_DE)": 0.5 * lh,
               "C2b-lock b = kappa L_H/(2 pi)": 0.5 * lh / (2 * math.pi)}
    if MUTATE:
        members["C2b-lock x 1e-9 (MUTATE b, planted as frozen)"] = 0.5 * lh / (2 * math.pi) * 1e-9
        members["C2b-lock x 2e-8 (MUTATE b, departure D2)"] = 0.5 * lh / (2 * math.pi) * 2e-8
    rows = {}
    for k, v in members.items():
        Lpc = v / PC
        rows[k] = dict(L_m=v, L_pc=Lpc, over_25pc=Lpc / L25, in_window=in_win(Lpc, f), gate=gate_proxy(Lpc, f))
        P(f"  [{f}] {k}: {Lpc:.3e} pc = {Lpc / L25:.2e} x 25 pc -> {rows[k]['gate']}")
    nreq = {kk: math.log(need) / math.log(kk) for kk in KWIN}
    c0[f] = dict(L_H_m=lh, L_H_pc=lh / PC, needed_L_over_LH=need, reach_min_L_over_LH=reach_lo,
                 n_needed_at_window_edges=nreq, members=rows)
    P(f"  [{f}] L_H = {lh:.4e} m = {lh / PC:.4e} pc; 25 pc needs L*/L_H = {need:.3e}; the frozen reach (kappa^4/(4 pi)^2) "
      f"bottoms at {reach_lo:.2e}; a pure power would need n = {nreq[0.3]:.1f} (kappa 0.30) to {nreq[0.7]:.1f} (0.70)")
    check(f"C0_cannot_reach_{f}", need < reach_lo * 1e-3, "hbar-free media cannot reach L* with kappa in its window")
OUT["C0"] = c0

# ================================================================ C1: Gross-Pitaevskii condensate clock
P("\n== C1 sympy: Bogoliubov dispersion and static response of a GP condensate vs action (A)'s k^2 + k^4 clock kernel")
hb, m, g, n0, k, w = sp.symbols("hbar m g n0 k omega", positive=True)
eps_k = hb ** 2 * k ** 2 / (2 * m)
Mb = sp.Matrix([[eps_k + g * n0, g * n0], [-g * n0, -(eps_k + g * n0)]])
ev = [sp.simplify(x) for x in Mb.eigenvals()]
hw2 = sp.simplify(ev[0] ** 2)
P(f"  (hbar omega)^2 = {sp.factor(hw2)}")
cs = sp.sqrt(g * n0 / m)
disp_target = (cs * k) ** 2 * (1 + k ** 2 * hb ** 2 / (4 * m ** 2 * cs ** 2))
check("C1_bogoliubov", sp.simplify(hw2 / hb ** 2 - disp_target) == 0, "omega^2 = c_s^2 k^2 (1 + k^2 hbar^2/(4 m^2 c_s^2))")
# static response: delta n = -n0 V / (g n0 + eps_k) -> 1/(1 + k^2 xi_s^2), xi_s^2 = hbar^2/(2 m g n0) = hbar^2/(2 m^2 c_s^2)
stat = sp.simplify((g * n0 + eps_k) / (g * n0))
xi_s2 = sp.simplify((stat - 1) / k ** 2)
P(f"  static: (g n0 + eps_k)/(g n0) = 1 + k^2 x {xi_s2}")
# action (A) kernel: K k^2 (1 + (gamma_L/K) k^2), gamma_L = K L*^2/2  ->  L*^2/2 = xi^2
Lst_dyn = sp.sqrt(2 * hb ** 2 / (4 * m ** 2 * cs ** 2)); Lst_sta = sp.sqrt(2 * xi_s2)
P(f"  match k^4/k^2 coefficient to L*^2/2: dynamic L* = {sp.simplify(Lst_dyn)}, static L* = {sp.simplify(Lst_sta)}")
check("C1_match", sp.simplify(Lst_sta - hb / (m * cs)) == 0 and sp.simplify(Lst_dyn - hb / (sp.sqrt(2) * m * cs)) == 0,
      "L* = hbar/(m c_s) (static) or hbar/(sqrt2 m c_s) (dynamic): inside the [1/2, 2] band; one combination m c_s")
# does the GP medium produce the law? P(X) = X^p: gradient-dominated static field |grad theta|^(2p-1) ~ 1/r^2
pp, rr_ = sp.symbols("p r", positive=True)
p_mond = sp.solve(sp.Eq(2 / (2 * pp - 1), 1), pp)
P(f"  P(X) = X^p gives |grad theta| ~ r^(-2/(2p-1)); the 1/r (law) branch needs p = {p_mond}; GP has P = X^2/(2g): "
  f"|grad theta| ~ r^{-sp.Rational(2, 3)}")
check("C1_no_law", p_mond == [sp.Rational(3, 2)], "GP (p = 2) does not produce the law: kappa stays beside (NO LAW)")
c1 = {}
for f in FOOT:
    row = {}
    for lab, rho in (("C1a cosmic cold mean (universal reading)", RHO_C_COSMIC), ("C1b rho_DE/c^2", RHO_DE[f])):
        # quantum Jeans length l_J = pi^(3/4) (hbar^2/(G m^2 rho))^(1/4) = 25 pc  ->  m
        mJ = math.pi ** 1.5 * HBAR / ((L25 * PC) ** 2 * math.sqrt(G * rho))
        mlo = math.pi ** 1.5 * HBAR / ((LWIN[f][1] * PC) ** 2 * math.sqrt(G * rho))
        mhi = math.pi ** 1.5 * HBAR / ((LWIN[f][0] * PC) ** 2 * math.sqrt(G * rho))
        cs25 = HBAR / (mJ * L25 * PC)
        row[lab] = dict(m_eV_for_25pc=mJ * C ** 2 / EV, m_eV_window=(mlo * C ** 2 / EV, mhi * C ** 2 / EV),
                        cs_m_s_at_25pc=cs25)
        P(f"  [{f}] {lab}: quantum Jeans length 25 pc needs m = {mJ * C ** 2 / EV:.3e} eV (window {mlo * C ** 2 / EV:.2e}"
          f" - {mhi * C ** 2 / EV:.2e} eV); then hbar/(m L*) = {cs25:.3e} m/s. m is not fixed by any record bound: TRADES")
    # environment reading (local density): l_J ~ rho^(-1/4), calibrated at the Sun
    sc = {k_: (DENS["sun_baryons"] / v) ** 0.25 * L25 for k_, v in DENS.items()}
    row["env_law_calibrated_25pc_at_sun"] = sc
    P(f"  [{f}] environment reading (l_J ~ rho^-1/4, 25 pc at the Sun): " + ", ".join(f"{k_} {v:.1f} pc" for k_, v in sc.items())
      + "  (Pal 4 above LMAX -> G12/G16 NOT GRADED as LSM1 M3env; low density gets the longer screen: wrong sign)")
    c1[f] = row
OUT["C1"] = c1

# ================================================================ C2: elastic aether / wall network
P("\n== C2 sympy: does an acceleration-stiffness (div a)^2 term enter the tensor sector? (c_T)")
t, xx, yy, zz = sp.symbols("t x y z"); hp = sp.Function("h_plus")(t - zz); hx = sp.Function("h_cross")(t - zz)
coords = [t, xx, yy, zz]
gmet = sp.diag(-1, 1, 1, 1) + sp.Matrix([[0, 0, 0, 0], [0, hp, hx, 0], [0, hx, -hp, 0], [0, 0, 0, 0]])
ginv = sp.diag(-1, 1, 1, 1)   # first order: Gamma at O(h) uses the flat inverse
def Gam(i, j, l):
    return sp.Rational(1, 2) * sum(ginv[i, s] * (sp.diff(gmet[s, j], coords[l]) + sp.diff(gmet[s, l], coords[j]) - sp.diff(gmet[j, l], coords[s])) for s in range(4))
acc = [sp.simplify(Gam(i, 0, 0)) for i in range(1, 4)]      # a^i = u^m D_m u^i with u = (1,0,0,0): Gamma^i_00
P(f"  TT wave: aether acceleration a^i = Gamma^i_00 = {acc}")
check("C2_cT_untouched", all(v == 0 for v in acc), "a = 0 at linear order in a TT wave: (div a)^2 and c4 a^2 do not enter c_T; c_T^2 = 1/(1 - c13) needs c13 = 0 (a separate choice)")
c2 = {}
for f in FOOT:
    c2la = C ** 2 / A0[f]
    need = (L25 * PC / c2la) ** 2
    lock = 0.5 * LH(f) / (2 * math.pi)
    c2[f] = dict(stiffness_coupling_needed=need, L_over_c2a0=L25 * PC / c2la, lock_b_pc=lock / PC, lock_gate=gate_proxy(lock / PC, f))
    P(f"  [{f}] C2a: L*^2 = 2 d / c4 with d a micro length^2; in units of c^2/a0 the coupling needed is "
      f"(L*/(c^2/a0))^2 = {need:.2e} (unforced): TRADES. C2b: L* = b (lattice spacing): TRADES. "
      f"C2b-lock (a0 = 2 pi G sigma/c^2, sigma = rho_DE c^2 b): b = {lock / PC:.3e} pc -> {c2[f]['lock_gate']}")
OUT["C2"] = c2

# ================================================================ C3: relativistic GL clock with one dark-energy scale
P("\n== C3 sympy: Mexican hat, amplitude mass, coherence length at fixed condensation energy rho_DE")
lam, v, h, Lam, Mp, s = sp.symbols("lambda v h Lambda M_Pl s", positive=True)
V = lam * ((v + h / sp.sqrt(2)) ** 2 - v ** 2) ** 2          # |Phi|^2 = (v + h/sqrt2)^2, kinetic (1/2)(dh)^2
mr2 = sp.simplify(sp.diff(V, h, 2).subs(h, 0))
P(f"  m_r^2 = V''(0) = {mr2}")
check("C3_mr", sp.simplify(mr2 - 4 * lam * v ** 2) == 0, "m_r = 2 sqrt(lambda) v")
lam_fix = sp.solve(sp.Eq(lam * v ** 4, Lam ** 4), lam)[0]
Lstar_C3 = sp.simplify(1 / sp.sqrt(mr2.subs(lam, lam_fix)))
P(f"  condensation energy lambda v^4 = Lambda^4 -> L* = 1/m_r = {Lstar_C3}  (natural units)")
check("C3_L", sp.simplify(Lstar_C3 - v / (2 * Lam ** 2)) == 0, "L* = v/(2 Lambda^2): one free number (v) left")
LH_nat = sp.sqrt(8 * sp.pi) * Mp / Lam ** 2
check("C3a_vs_LH", sp.simplify(Lstar_C3.subs(v, Mp) / LH_nat - 1 / (2 * sp.sqrt(8 * sp.pi))) == 0, "v = M_Pl: L* = L_H/(2 sqrt(8 pi))")
Ls_s = sp.simplify(Lstar_C3.subs(v, Lam ** (1 - s) * Mp ** s))
P(f"  grammar v = Lambda^(1-s) M_Pl^s: L* = {Ls_s}")
c3 = {}
for f in FOOT:
    Lam_eV = (RHO_DE[f] * C ** 2 * HBARC_EVM ** 3 / EV) ** 0.25
    Mp_eV = MPL_RED_KG * C ** 2 / EV
    def Lpc_of_s(sv): return (Lam_eV ** (1 - sv) * Mp_eV ** sv) / (2 * Lam_eV ** 2) * HBARC_EVM / PC
    La = Lpc_of_s(1.0); Lb = Lpc_of_s(0.0)
    s25 = math.log(2 * Lam_eV ** 2 * L25 * PC / HBARC_EVM / Lam_eV) / math.log(Mp_eV / Lam_eV)
    lo, hi = LWIN[f]
    # window in s with the band carried (band overlaps the window): L*(s) in [lo/2, 2 hi]
    sl = math.log(2 * Lam_eV ** 2 * (lo / BAND[1]) * PC / HBARC_EVM / Lam_eV) / math.log(Mp_eV / Lam_eV)
    sh = math.log(2 * Lam_eV ** 2 * (hi / BAND[0]) * PC / HBARC_EVM / Lam_eV) / math.log(Mp_eV / Lam_eV)
    sdl = math.log(2 * Lam_eV ** 2 * (lo / BAND[1]) * PC / HBARC_EVM / Lam_eV) / math.log(Mp_eV / Lam_eV)
    sdh = math.log(2 * Lam_eV ** 2 * (DSPH_TOP[f] / BAND[0]) * PC / HBARC_EVM / Lam_eV) / math.log(Mp_eV / Lam_eV)
    fr = sorted({Fraction(p_, q_) for q_ in range(1, 13) for p_ in range(1, q_)})
    hits = [str(x) for x in fr if sl <= float(x) <= sh]
    hits_d = [str(x) for x in fr if sdl <= float(x) <= sdh]
    expct = len(fr) * (sh - sl); pval = 1 - math.exp(-expct)
    hit_L = {hh: Lpc_of_s(float(Fraction(hh))) for hh in hits}
    P("    grammar hits' L*: " + ", ".join(f"s = {hh}: {vv:.1f} pc" for hh, vv in hit_L.items()))
    # the same landing in the 'lengths' form L* = l_DE^(1-w) L_H^w (l_DE = hbar c/Lambda, L_H = c/sqrt(G rho_DE))
    lDE = HBARC_EVM / Lam_eV; lh_ = LH(f)
    w25 = math.log(L25 * PC / lDE) / math.log(lh_ / lDE)
    wl = math.log(LWIN[f][0] / BAND[1] * PC / lDE) / math.log(lh_ / lDE); wh = math.log(LWIN[f][1] / BAND[0] * PC / lDE) / math.log(lh_ / lDE)
    hits_w = [str(x) for x in fr if wl <= float(x) <= wh]
    P(f"    same landing, lengths form l_DE^(1-w) L_H^w: 25 pc needs w = {w25:.4f}, window [{wl:.4f}, {wh:.4f}], hits {hits_w}, "
      f"expected {len(fr) * (wh - wl):.2f}")
    if MUTATE:
        hits = hits + ["s25 (MUTATE a, planted forced vev)"]
    c3[f] = dict(Lambda_eV=Lam_eV, Mpl_eV=Mp_eV, C3a_L_pc=La, C3a_gate=gate_proxy(La, f), C3b_L_pc=Lb, C3b_L_m=Lb * PC,
                 C3b_gate=gate_proxy(Lb, f), s_for_25pc=s25, s_window=(sl, sh), s_window_dsph=(sdl, sdh),
                 n_fractions=len(fr), hits=hits, hits_dsph=hits_d, expected=expct, p_at_least_one=pval,
                 lambda_at_s25=(Lam_eV / (Lam_eV ** (1 - s25) * Mp_eV ** s25)) ** 4,
                 hit_L_pc=hit_L, lengths_form=dict(w_for_25pc=w25, w_window=(wl, wh), hits=hits_w, expected=len(fr) * (wh - wl)))
    P(f"  [{f}] Lambda = {Lam_eV * 1e3:.4f} meV, M_Pl = {Mp_eV:.4e} eV")
    P(f"    C3a v = M_Pl: L* = {La:.3e} pc -> {c3[f]['C3a_gate']}")
    P(f"    C3b v = Lambda (lambda = 1): L* = {Lb * PC:.3e} m -> {c3[f]['C3b_gate']}")
    P(f"    C3c: 25 pc needs s = {s25:.4f} (lambda = {c3[f]['lambda_at_s25']:.2e}); window (band carried) s in "
      f"[{sl:.4f}, {sh:.4f}] (width {sh - sl:.4f}); dSph top: [{sdl:.4f}, {sdh:.4f}]")
    P(f"    fractions p/q, q <= 12, in (0,1): {len(fr)}; hits {hits} (dSph-narrowed: {hits_d}); expected by chance "
      f"{expct:.2f}, P(>= 1) = {pval:.2f} -> {'NUMEROLOGY' if pval > 0.05 else 'beats the null'}")
OUT["C3"] = c3

# ================================================================ C4: Path A superfluid (QUARANTINED)
P("\n== C4 (PATH A, QUARANTINED; the 'dark medium' reading): P(X) superfluid, healing length and kappa")
X, rho, al = sp.symbols("X rho alpha", positive=True)
PX = 2 * Lam * (2 * m) ** sp.Rational(3, 2) / 3 * X ** sp.Rational(3, 2)
nX = sp.diff(PX, X)
Xr = sp.solve(sp.Eq(m * nX, rho), X)[0]
# c_s^2 = (n/m) dX/dn  (NR superfluid, X = mu)
Nn = sp.Symbol("N", positive=True)
Xn = sp.solve(sp.Eq(nX, Nn), X)[0]
cs2 = sp.simplify((Nn / m) * sp.diff(Xn, Nn)).subs(Nn, rho / m)
P(f"  n = dP/dX = {sp.simplify(nX)}; X(rho) = {sp.simplify(Xr)}; c_s^2 = (n/m) dX/dn = {sp.simplify(cs2)}")
check("C4_cs2", sp.simplify(cs2 - rho ** 2 / (4 * Lam ** 2 * m ** 6)) == 0, "c_s^2 = rho^2/(4 Lambda^2 m^6) (PA4 step 1)")
xi = sp.simplify(1 / (m * sp.sqrt(cs2)))
check("C4_xi", sp.simplify(xi - 2 * Lam * m ** 2 / rho) == 0, "xi = 1/(m c_s) = 2 Lambda m^2 / rho (natural units)")
kap_C4 = sp.simplify((al ** 3 * Lam ** 2 / Mp) / (Lam ** 2 / (sp.sqrt(8 * sp.pi) * Mp)))
check("C4_kappa", sp.simplify(kap_C4 - sp.sqrt(8 * sp.pi) * al ** 3) == 0, "kappa = sqrt(8 pi) alpha^3 (a0 = alpha^3 Lambda^2/M_Pl, Lambda^4 = rho_DE)")
check("C4_decoupled", sp.diff(kap_C4, m) == 0 and sp.diff(xi, al) == 0, "d kappa/dm = 0 and d xi/d alpha = 0: the pair is not locked by (alpha, m)")
c4 = {}
for f in FOOT:
    Lam_eV = (RHO_DE[f] * C ** 2 * HBARC_EVM ** 3 / EV) ** 0.25
    m_eV = PA4_M_EV[f]
    rows = {}
    for k_, rho_si in DENS.items():
        rho_eV4 = rho_si * C ** 2 / EV * HBARC_EVM ** 3
        xi_m = 2 * Lam_eV * m_eV ** 2 / rho_eV4 * HBARC_EVM
        rows[k_] = dict(xi_m=xi_m, xi_pc=xi_m / PC, log10_xi_over_25pc=math.log10(xi_m / (L25 * PC)))
    kap1 = math.sqrt(8 * math.pi)
    c4[f] = dict(m_eV=m_eV, Lambda_eV=Lam_eV, xi=rows, kappa_alpha1=kap1, kappa_alpha1_in_window=KWIN[0] <= kap1 <= KWIN[1],
                 alpha_for_kappa_half=(0.5 / math.sqrt(8 * math.pi)) ** (1 / 3))
    P(f"  [{f}] PA4 m = {m_eV} eV, Lambda = {Lam_eV * 1e3:.4f} meV: healing length xi = 2 Lambda m^2/rho:")
    for k_, r_ in rows.items():
        P(f"    {k_}: xi = {r_['xi_m']:.3e} m ({r_['log10_xi_over_25pc']:+.1f} dex vs 25 pc)")
    P(f"    C4b alpha = 1 (gravitational strength): kappa = sqrt(8 pi) = {kap1:.4f} -> outside [0.30, 0.70]; kappa = 1/2 "
      f"needs alpha = {c4[f]['alpha_for_kappa_half']:.4f} (a TRADE, PA4)")
OUT["C4_PATH_A_QUARANTINED"] = c4

# ================================================================ counting and words
P("\n== Counting (free micro inputs vs outputs fixed in-window), per class; forced members' landings")
classes = {
    "C0": dict(inputs=[], fixed_in_window=[], note="forced lengths are Hubble-scale; kappa not produced", word="LOCKS-BREAKS"),
    "C1": dict(inputs=["m c_s (one combination; m or c_s)"], fixed_in_window=[], note="L* traded for m c_s; no law (P ~ X^2)", word="TRADES / NO LAW"),
    "C2": dict(inputs=["stiffness length d (C2a) or lattice spacing b (C2b)"], fixed_in_window=[], note="L* traded; lock forces Gpc", word="TRADES / LOCKS-BREAKS"),
    "C3": dict(inputs=["v (or lambda)"], fixed_in_window=[], note="C3a ~ Hubble, C3b ~ 0.1 mm; grammar NUMEROLOGY", word="TRADES / LOCKS-BREAKS / NUMEROLOGY"),
    "C4": dict(inputs=["alpha", "m"], fixed_in_window=[], note="alpha <-> kappa one for one; m fixed by QX28's K_min gives xi ~ micro to km lengths", word="TRADES (kappa) / LOCKS-BREAKS (xi)"),
}
if MUTATE:
    classes["C3"] = dict(inputs=[], fixed_in_window=["kappa (planted forced 1/2)", "L* (planted forced s)"], note="MUTATE (a) planted lock", word="LOCKS-PASSES")
    m1 = all(c0[f]["members"]["C2b-lock x 1e-9 (MUTATE b, planted as frozen)"]["in_window"] for f in FOOT)
    m2 = all(c0[f]["members"]["C2b-lock x 2e-8 (MUTATE b, departure D2)"]["in_window"] for f in FOOT)
    check("MUTATE_b_frozen_1e-9_reads_below", not m1, "the frozen planted 1e-9 lands at ~1.2 pc: below the window (a frozen-number slip, D2)")
    check("MUTATE_b_2e-8_lands", m2, "planted 2e-8 lands in the window: the member would read LOCKS-PASSES")
    if m2:
        classes["C2"]["fixed_in_window"] = ["L* (planted 2e-8)"]
        classes["C2"]["word"] = "LOCKS-PASSES (member C2b-lock x 2e-8, planted)"
for kname, cl in classes.items():
    comp = len(cl["inputs"]) < len(cl["fixed_in_window"])
    cl["compresses"] = comp
    P(f"  {kname}: inputs {len(cl['inputs'])} {cl['inputs']}; fixed in window {len(cl['fixed_in_window'])}; "
      f"compresses: {comp}; word {cl['word']} ({cl['note']})")
locked = [kname for kname, cl in classes.items() if cl["compresses"] and any("kappa" in x for x in cl["fixed_in_window"]) and any("L*" in x for x in cl["fixed_in_window"])]
partial = [kname for kname, cl in classes.items() if cl["compresses"] and kname not in locked]
lane = "LOCKED PAIR" if locked else ("PARTIAL COMPRESSION" if partial else "NO COMPRESSION")
OUT["classes"] = classes; OUT["lane_word"] = lane
P(f"\n  LANE WORD: {lane}  (both footings)")
if MUTATE:
    check("MUTATE_sees_lock", lane == "LOCKED PAIR", "planted forced vev + kappa reads LOCKED PAIR")
else:
    check("lane_word_matches_guess", lane == "NO COMPRESSION", "by-hand guess NO COMPRESSION")
OUT["fails"] = FAILS
P(f"\n  checks failed: {FAILS}")
tag = "_MUTATE" if MUTATE else ""
json.dump(OUT, open(f"mcm1_derive{tag}.json", "w"), indent=1, default=str)
