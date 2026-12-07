#!/usr/bin/env python3
"""RSM1 Part C: is the rigid-span reading a mechanism? C1 Tolman, C1b de Sitter temperatures, C2 Komar / real
redshift of a galaxy's field, C3 de Sitter native lengths. Maths only, no data, no fitted function.

Run from the repository root:  python3 -I -B closure_2026_12_07/RSM1_rigid_span_reading_of_the_law/rsm1_mechanism.py
Writes rsm1_mechanism.out / .json. kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, os, sys
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
LINES, OUT = [], {}
def say(s=""):
    LINES.append(s); print(s)

A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}  # as in udp1.py line 30 (RECORD_CHECK K0)
C = 299792458.0; G = 6.67430e-11; MSUN = 1.98847e30
mp.mp.dps = 30
S83 = mp.sqrt(8 * mp.pi / 3)

def nu_law(y): return mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)
ys = [mp.mpf(10) ** (mp.mpf(k) / 8 - 3) for k in range(41)]

# ---------------- C1: Tolman reading ----------------
g, gd, a0, c, L, hb, kB, H, aM, gN = sp.symbols("g g_d a0 c L hbar k_B H a_M g_N", positive=True)
T = lambda acc: hb * acc / (2 * sp.pi * kB * c)
T0, T2L = T(g), T(g) / (1 + 2 * L * g / c**2)
lhs = sp.simplify((2 * sp.pi * kB * c / hb) * (T0 - T2L))
law = (g**2 / (a0 + g)).subs(a0, c**2 / (2 * L))
c1_same = sp.simplify(lhs - law) == 0
c1_cancel = not lhs.has(hb) and not lhs.has(kB)
say("C1 Tolman: (2 pi k c / hbar) [T_U(g) - T_U(g)/(1 + 2 L g/c^2)] = " + str(lhs))
say(f"   identical to R1 (the law at kappa = 1/2): {c1_same}; Unruh constant cancels: {c1_cancel}")
# Milgrom 1999 / Klinkhamer-Kopp 2011: g_N = sqrt(g^2 + aM^2) - aM. Deep limit: g_N -> g^2/(2 aM), so a0_eff = 2 aM.
gm = sp.sqrt(g**2 + aM**2) - aM
deep = sp.limit(gm / g**2, g, 0)
y = sp.symbols("y", positive=True)
# with a0_eff = 2 aM: g^2 = g_N^2 + a0 g_N  =>  nu = sqrt(1 + 1/y) (exact)
nuM = sp.sqrt(1 + 1 / y)
# (script fault fixed before grading: sympy did not denest sqrt((2y + 1)^2); check the squared form instead,
#  (g_N + a0/2)^2 = g^2 + a0^2/4 <=> g^2 = g_N^2 + a0 g_N, both sides positive)
chk = sp.simplify((nuM * y * a0) ** 2 - (y * a0) ** 2 - a0 * (y * a0))
say(f"   Milgrom rule g_N = sqrt(g^2 + aM^2) - aM: deep limit g_N/g^2 -> {deep}, so a0_eff = 2 aM; "
    f"with a0_eff = a0 it is nu = sqrt(1 + 1/y) exactly (residual {chk})")
kM = 2 * S83  # aM = c H_Lambda = c sqrt(8 pi G rho/3): a0_eff = 2 c H_Lambda = 2 sqrt(8 pi/3) c sqrt(G rho)
dlog = max(abs(mp.log10(mp.sqrt(1 + 1 / yv) / nu_law(yv))) for yv in ys)
say(f"   Milgrom rule kappa (a0_eff = 2 c H_Lambda, H_Lambda^2 = 8 pi G rho/3) = 2 sqrt(8 pi/3) = {float(kM):.4f}; "
    f"max |log10 nu_M / nu_law| on 1e-3..1e2 at matched a0 = {float(dlog):.4f} dex")
OUT["C1"] = {"identical_to_R1": c1_same, "unruh_constant_cancels": c1_cancel, "milgrom_kappa": float(kM),
             "milgrom_nu": "sqrt(1 + 1/y)", "milgrom_max_dex_vs_law": float(dlog)}

# C1b: de Sitter (Deser-Levin) temperatures T ~ sqrt(a^2 + (c H)^2) at both points, canonical footing, kappa = 1/2:
# c H_Lambda = sqrt(8 pi/3) c sqrt(G rho_DE) = sqrt(8 pi/3) * 2 a0
cH_over_a0 = 2 * S83
worst, wy = mp.mpf(0), None
rows = []
for yv in ys:
    nv = nu_law(yv); gg = nv * yv; ggd = gg - yv  # in units of a0
    gN_ds = mp.sqrt(gg**2 + cH_over_a0**2) - mp.sqrt(ggd**2 + cH_over_a0**2)
    dev = abs(gN_ds / yv - 1)
    rows.append((float(yv), float(gN_ds / yv)))
    if dev > worst: worst, wy = dev, yv
say(f"C1b: Deser-Levin temperatures at both points, c H_Lambda = {float(cH_over_a0):.4f} a0 (canonical): "
    f"max |g_N'/g_N - 1| = {float(worst):.4f} at y = {float(wy):.3g}; at y = 1e-3: {rows[0][1]:.4g}, y = 1: {rows[24][1]:.4g}, "
    f"y = 1e2: {rows[-1][1]:.4g} (ratio g_N'/g_N)")
say(f"   > 10 % anywhere: {worst > 0.1}")
OUT["C1b"] = {"cH_over_a0": float(cH_over_a0), "max_frac_dev": float(worst), "y_at_max": float(wy),
              "ratio_at": {"1e-3": rows[0][1], "1": rows[24][1], "1e2": rows[-1][1]}, "over_10pc": bool(worst > 0.1)}

# ---------------- C2: Komar / real redshift of a galaxy's field ----------------
r, s, M, Gs = sp.symbols("r s M G", positive=True)
N = lambda rr: sp.sqrt(1 - 2 * Gs * M / (rr * c**2))
a_stat = Gs * M / (r**2 * N(r))  # proper acceleration of a static observer in Schwarzschild
komar = sp.simplify(4 * sp.pi * r**2 * N(r) * a_stat)
say(f"C2 Komar: 4 pi r^2 N a for a static observer in Schwarzschild = {komar} (independent of r: the flux difference "
    f"between r and r + s is zero in vacuum)")
weak = sp.series(N(r + s) / N(r) - 1, M, 0, 2).removeO()
say(f"   weak-field redshift excess N(r+s)/N(r) - 1 = {sp.simplify(weak)}  (-> G M/(r c^2) as s -> oo)")
OUT["C2"] = {"komar_flux": str(komar), "weak_excess": str(sp.simplify(weak))}
for foot in ["canonical", "alt"]:
    a0v = A0[foot]; Mv = 1e11 * MSUN
    rv = math.sqrt(G * Mv / a0v)                 # radius where g_N = a0
    gv = float(nu_law(mp.mpf(1))) * a0v          # total field there (y = 1)
    span = C**2 / a0v                            # 2 L
    Nf = lambda rr: math.sqrt(1 - 2 * G * Mv / (rr * C**2))
    real = Nf(rv + span) / Nf(rv) - 1
    rule = span * gv / C**2
    say(f"   {foot}: M = 1e11 Msun, r(g_N = a0) = {rv/3.0857e19:.2f} kpc, span 2L = {span:.4e} m = {span/rv:.3e} r; "
        f"real redshift excess {real:.4e}, rule's excess 2 L g/c^2 = {rule:.4f}; ratio {real/rule:.3e} (< 1e-3: {real/rule < 1e-3})")
    OUT["C2"][foot] = {"r_kpc": rv / 3.0857e19, "span_m": span, "real_excess": real, "rule_excess": rule,
                       "ratio": real / rule, "below_1e-3": real / rule < 1e-3}

# ---------------- C3: de Sitter native lengths ----------------
say("C3 de Sitter native lengths (R_dS = c/H_Lambda, H_Lambda^2 = 8 pi G rho_DE/3): span = n R_dS gives kappa = sqrt(8 pi/3)/n")
menu = {"R_dS": 1, "2 R_dS": 2, "pi R_dS": mp.pi, "2 pi R_dS": 2 * mp.pi}
c3 = {}
for k, n in menu.items():
    kv = S83 / n; hit = abs(kv - mp.mpf("0.5")) <= mp.mpf("0.005")
    c3[k] = {"kappa": float(kv), "within_1pc_of_half": bool(hit)}
    say(f"   span = {k:9s}: kappa = {float(kv):.4f}  {'LANDS' if hit else 'MISS'}")
c3["Deser-Levin / Milgrom temperature rule"] = {"kappa": float(kM), "within_1pc_of_half": False}
say(f"   Deser-Levin / Milgrom temperature rule: kappa = {float(kM):.4f}  MISS (and a different function, sqrt(1 + 1/y))")
need_can = S83 / mp.mpf("0.5")
omegaL = (A0["canonical"] / A0["alt"]) ** 2  # = rho_DE / rho_crit, both footings at kappa = 1/2 (record's construction)
need_alt_L = need_can * math.sqrt(omegaL)
say(f"   span needed at kappa = 1/2: canonical {float(need_can):.4f} R_dS; alt {float(need_alt_L):.4f} R_dS(rho_DE) "
    f"[Omega_Lambda = (a0_can/a0_alt)^2 = {omegaL:.5f}], or {float(need_can):.4f} c/H0 (H0 from rho_crit)")
say(f"   the span lies beyond the observer's de Sitter horizon (span / R_dS > 1 on both footings): "
    f"{float(need_can) > 1 and need_alt_L > 1}")
lands = [k for k, v in c3.items() if v["within_1pc_of_half"]]
say(f"   members landing within 1 % of 0.5: {lands if lands else 'none'}")
OUT["C3"] = {"menu": c3, "needed_canonical_RdS": float(need_can), "needed_alt_RdS_rhoDE": need_alt_L,
             "needed_alt_c_over_H0": float(need_can), "OmegaL_from_footings": omegaL, "lands": lands}

say("")
say("kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, "rsm1_mechanism.out"), "w").write("\n".join(LINES) + "\n")
json.dump(OUT, open(os.path.join(HERE, "rsm1_mechanism.json"), "w"), indent=1, default=str)
sys.exit(0 if (c1_same and c1_cancel and chk == 0) else 1)
