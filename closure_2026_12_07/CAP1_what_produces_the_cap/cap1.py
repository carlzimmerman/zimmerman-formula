# CAP1: what class of mechanism produces the law's cap g_d = a0 g / (a0 + g)?
# Usage: python3 -I cap1.py <lane dir> [--mutate]
# Units inside: a0 = 1 (accelerations in a0) unless stated. kappa = 1/2 FITTED. Adopts nothing.
import sys, json, math
import numpy as np
import sympy as sp

HERE = sys.argv[1].rstrip("/") + "/"
MUT = "--mutate" in sys.argv
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
C_LIGHT = 299792458.0
H0 = 67.4e3 / 3.0857e22                     # s^-1
AGE = 13.8e9 * 3.15576e7                    # s
x, p, u, n, b, z = sp.symbols("x p u n b z", positive=True)
out, res = [], {}
P = lambda s="": out.append(s)

nu_law = lambda y: 0.5 + math.sqrt(0.25 + 1.0 / y)
YG = np.logspace(-3, 2, 41)
LAW = x / (1 + x)                            # p(g) of the law, g in a0

# ---------------- response-function classes: p = P_s f(g / a_s) ----------------
def derive_A1():                             # hard rods: P/kT = n / (1 - n b); x = b P/kT; response n b
    sol = sp.solve(sp.Eq(x, n * b / (1 - n * b)), n)
    return sp.simplify(sol[0] * b)
def derive_A2():                             # occupancy theta = z / (1 + z), z = x
    return x / (1 + x)
def derive_A3():                             # series: 1/r = 1/r1 + 1/rmax, x = r1 / rmax, response r / rmax
    return sp.simplify(1 / (1 / x + 1))

FCLASS = [
    ("A1", "hard rods / excluded volume (Tonks, Clausius)", derive_A1(), "state or literal length"),
    ("A2", "two-state occupancy (Langmuir, Michaelis-Menten, fugacity)", derive_A2(), "state space"),
    ("A3", "two processes in series (dead time, velocity saturation)", derive_A3(), "literal time or rate"),
    ("A4", "occupancy driven by the square of the field (optical two-level)", x**2 / (1 + x**2), "state space"),
    ("B1", "classical dipoles (Langevin)", sp.coth(3 * x) - 1 / (3 * x), "state space"),
    ("B2", "two orientations (tanh)", sp.tanh(x), "state space"),
    ("C4", "paralyzable dead time", x * sp.exp(-x), "literal time or rate"),
]
if MUT:
    FCLASS = [("T1", "twin: exponential saturation 1 - exp(-x)", 1 - sp.exp(-x), "twin"),
              ("T2", "twin: x / (1 + x)^2", x / (1 + x) ** 2, "twin")]

def solve_g(pfun, y, pmax):
    lo, hi = y, y + pmax + 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid - pfun(mid) < y: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def grade_f(key, name, f, kind):
    ser = sp.series(f, x, 0, 4).removeO()
    c1 = sp.nsimplify(ser.coeff(x, 1)); c2 = sp.nsimplify(-ser.coeff(x, 2)); c3 = sp.nsimplify(ser.coeff(x, 3))
    finf = sp.limit(f, x, sp.oo)
    r = {"name": name, "f": str(f), "c1": str(c1), "c2": str(c2), "f_inf": str(finf), "kind": kind}
    if c1 == 0 or c2 <= 0:
        if c1 == 0:
            weak = "p starts at order g^2: g_N -> g (Newton) in weak fields"
        else:
            weak = f"slope-matched p = g + ({c3}) g^3 / a_s^2 + ...: g_N proportional to g^3, so g grows as g_N^(1/3), not sqrt(g_N)"
        r.update(M1="MISS (NO DEEP LIMIT)", M2="NOT MOND", M3="-", word="NOT MOND", weak=weak)
        return r
    a_s = c2 / c1; Ps = a_s / c1                       # in units of a0_class = 1
    pg = Ps * f.subs(x, x / a_s)                       # p(g), g in a0
    exact = sp.simplify(pg - LAW) == 0
    cap = sp.simplify(Ps * finf)
    r.update(a_s_over_a0=str(a_s), Ps_over_a0=str(Ps), cap_over_a0=str(cap))
    if exact:
        r.update(M1="EXACT", M1_size=0.0)
    else:
        pfun = sp.lambdify(x, pg, "math")
        pmax = max(pfun(v) for v in np.logspace(-4, 4, 4001))
        g = np.array([solve_g(pfun, y, pmax) for y in YG]); gl = np.array([y * nu_law(y) for y in YG])
        d = np.abs(np.log10(g / gl)); r.update(M1="MISS", M1_size=float(d.max()), M1_at_y=float(YG[int(d.argmax())]))
    r["M3"] = "ONE" if cap == 1 else ("ZERO" if cap == 0 else (f"{cap} (finite, not one)" if cap.is_finite else "NONE"))
    r["word"] = "PRODUCES THE CAP" if (exact and cap == 1) else "DIFFERENT CURVE"
    return r

P("CAP1" + (" MUTATE twins" if MUT else "") + ": which mechanism classes produce the cap g_d = a0 g / (a0 + g)")
P("kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Accelerations in units of the deep-regime constant unless stated.")
P()
P("Response-function classes (p = P_s f(g / a_s); weak-field series f = c1 x - c2 x^2 + ...):")
res["classes"] = {}
for key, name, f, kind in FCLASS:
    r = grade_f(key, name, f, kind); res["classes"][key] = r
    P(f"  {key} {name}")
    P(f"     f(x) = {r['f']};  c1 = {r['c1']}, c2 = {r['c2']}, f(inf) = {r['f_inf']}")
    if r["word"] == "NOT MOND":
        P(f"     M2 NOT MOND: {r['weak']}.  WORD: NOT MOND")
    else:
        size = "" if r["M1"] == "EXACT" else f" (max {r['M1_size']:.4f} dex at y = {r['M1_at_y']:.3g})"
        P(f"     matched scales: a_s = {r['a_s_over_a0']} a0, P_s = {r['Ps_over_a0']} a0;  M1 {r['M1']}{size};  M3 cap = {r['cap_over_a0']} a0 -> {r['M3']}.  WORD: {r['word']}")

if MUT:
    t1, t2 = res["classes"]["T1"], res["classes"]["T2"]
    bite1 = t1["M1"] == "MISS" and t1["M1_size"] > 1e-3 and t1["M3"] != "ONE"
    bite2 = t2["M3"] == "ZERO"
    P(); P(f"MUTATE: twin 1 reads M1 {t1['M1']} ({t1.get('M1_size', 0):.4f} dex), cap {t1['cap_over_a0']}: {'BITES' if bite1 else 'DOES NOT BITE'}; twin 2 reads M3 {t2['M3']}: {'BITES' if bite2 else 'DOES NOT BITE'}")
    res["mutate"] = {"twin1": bool(bite1), "twin2": bool(bite2)}
    open(HERE + "cap1_MUTATE.out", "w").write("\n".join(out) + "\n"); json.dump(res, open(HERE + "cap1_MUTATE.json", "w"), indent=1)
    print("\n".join(out)); sys.exit(0 if (bite1 and bite2) else 1)

# ---------------- published interpolation laws (p = g - g_N) ----------------
def nu_std(y):
    x2 = 0.5 * (y * y + math.sqrt(y ** 4 + 4 * y * y)); return math.sqrt(x2) / y
LAWS = [("C1", "square-root cap (standard mu = x / sqrt(1 + x^2))", nu_std, "decays as a0^2 / (2 g)"),
        ("C2", "horizon temperature difference (g^2 = g_N^2 + a0 g_N)", lambda y: math.sqrt(1 + 1 / y), "tends to a0 / 2"),
        ("C3", "Bose occupation (McGaugh's exponential function)", lambda y: 1 / (1 - math.exp(-math.sqrt(y))), "decays as g exp(-sqrt(g_N / a0))")]
P(); P("Published interpolation laws, p = g - g_N (g_N miss = RSM1's metric, max |g^2 / (a0 + g) / g_N - 1| on the same 41-point grid):")
for key, name, nu, tail in LAWS:
    d = [abs(math.log10(nu(y) / nu_law(y))) for y in YG]; i = int(np.argmax(d))
    gm = [abs((nu(y) * y) ** 2 / (1 + nu(y) * y) / y - 1) for y in YG]; j = int(np.argmax(gm))
    deep = 1.0 / (nu(1e-8) ** 2 * 1e-8)                     # g_N a0 / g^2 -> 1
    caps = [(nu(Y) - 1) * Y for Y in (1e2, 1e4, 1e6)]       # p / a0 at high field
    m3 = "ZERO" if caps[-1] < 1e-3 else f"{caps[-1]:.3f} (finite, not one)"
    res["classes"][key] = {"name": name, "M1": "MISS", "M1_size": max(d), "M1_at_y": float(YG[i]), "gN_miss_pct": 100 * max(gm), "gN_miss_at_y": float(YG[j]),
                           "deep_check": deep, "p_over_a0_at_y_1e2_1e4_1e6": caps, "M3": m3, "word": "DIFFERENT CURVE"}
    P(f"  {key} {name}")
    P(f"     M1 MISS (max {max(d):.4f} dex at y = {YG[i]:.3g}; g_N miss {100*max(gm):.3f} % at y = {YG[j]:.2g});  M2 deep limit g_N a0 / g^2 = {deep:.6f};  p / a0 at y = 1e2, 1e4, 1e6: {caps[0]:.4f}, {caps[1]:.4f}, {caps[2]:.6f} ({tail}) -> M3 {m3}.  WORD: DIFFERENT CURVE")

# ---------------- D1 ring resummation ----------------
k = sp.symbols("k", integer=True, positive=True)
Wring = sp.summation(x ** k / k, (k, 2, sp.oo))
Wring_closed = -x - sp.log(1 - x)
ring_ok = all(abs(float(sum(sp.Rational(1, kk) * sp.Rational(3, 10) ** kk for kk in range(2, 400))) - float(Wring_closed.subs(x, sp.Rational(3, 10)))) < 1e-15 for _ in [0])
drive = sp.diff(Wring_closed, x)                              # = x / (1 - x)
inv = sp.solve(sp.Eq(u, drive), x)
d1_exact = sp.simplify(inv[0] - u / (1 + u)) == 0
res["classes"]["D1"] = {"name": "ring (one-loop, Gaussian) resummation", "W": str(Wring_closed), "series_check": bool(ring_ok), "M1": "EXACT" if d1_exact else "MISS",
                        "M3": "ONE", "word": "PRODUCES THE CAP" if d1_exact else "DIFFERENT CURVE"}
P(); P("  D1 ring (one-loop, Gaussian) resummation: sum_{k>=2} x^k / k = -x - ln(1 - x) (numeric check at x = 0.3: " + ("ok" if ring_ok else "FAIL") + f"); drive dW/dx = {sp.simplify(drive)}; inverted response = {sp.simplify(inv[0])}:  M1 {'EXACT' if d1_exact else 'MISS'}, M3 ONE.  WORD: {res['classes']['D1']['word']}")

# ---------------- K0 ----------------
P(); P("Control K0:")
k0a = max(abs((nu_law(y) * y) - y - (nu_law(y) * y) / (1 + nu_law(y) * y)) / y for y in YG)       # p = g - g_N equals g/(1+g)
ser = sp.series(LAW, x, 0, 3).removeO(); k0b = (ser.coeff(x, 1) == 1 and ser.coeff(x, 2) == -1 and sp.limit(LAW, x, sp.oo) == 1)
c = res["classes"]
k0c = abs(c["C2"]["M1_size"] - 0.062) < 5e-4 and abs(c["C3"]["gN_miss_pct"] - 5.017) < 5e-4 and abs(c["C1"]["gN_miss_pct"] - 29.276) < 5e-4
P(f"  law p(g) = g - g_N equals a0 g / (a0 + g): max relative residual {k0a:.2e} (<= 1e-12); series slope 1, curvature -1, cap 1: {k0b}")
P(f"  RSM1's numbers: C2 {c['C2']['M1_size']:.4f} dex (0.062), C3 g_N miss {c['C3']['gN_miss_pct']:.3f} % (5.017), C1 {c['C1']['gN_miss_pct']:.3f} % (29.276): {'PASS' if k0c else 'FAIL'}")
K0 = bool(k0a <= 1e-12 and k0b and k0c); res["K0"] = K0
P(f"  K0 {'PASS' if K0 else 'FAIL'}")
if not K0:
    P("GRADER FAILED: K0 did not pass; no word."); print("\n".join(out)); sys.exit(2)

# ---------------- M5: the action's W ----------------
P(); P("M5 (the action's W, a0 = K = 1): W(p) = -p - ln(1 - p).")
Wact = -p - sp.log(1 - p)
# W is the integral of the drive g = p / (1 - p) over the response iff W(0) = 0 and dW/dp = p / (1 - p)
m5 = (Wact.subs(p, 0) == 0) and (sp.simplify(sp.diff(Wact, p) - p / (1 - p)) == 0)
fT = n * (sp.log(n / (1 - n)) - 1)                           # Tonks free energy density (b = kT = Lambda = 1)
muT = sp.simplify(sp.diff(fT, n))
fL = n * sp.log(n) + (1 - n) * sp.log(1 - n)                 # lattice-gas (Langmuir) free energy per site (kT = 1)
muL = sp.simplify(sp.diff(fL, n))
strict_T = sp.simplify(muT - n / (1 - n)) == 0; strict_L = sp.simplify(muL - n / (1 - n)) == 0
nn = sp.Rational(3, 10)                                                             # check the split mu = ln(n/(1-n)) + n/(1-n) at n = 0.3
muT_split_ok = abs(float(sp.diff(fT, n).subs(n, nn)) - float(sp.log(nn / (1 - nn)) + nn / (1 - nn))) < 1e-14
P(f"  integral of the drive over the response, int_0^p g dp' with g = p' / (1 - p'): equals W: {m5}  (frozen M5: MATCHES for every M1-EXACT class; it follows from M1 for an isotropic response)")
P(f"  stricter reading (information): is W the class's own free energy, with the field as the thermodynamic conjugate of the density?")
P(f"     hard rods: chemical potential = ln(n / (1 - n)) + n / (1 - n) (numeric check {muT_split_ok}); equals n / (1 - n) alone: {strict_T}")
P(f"     lattice gas: chemical potential = {muL}; equals n / (1 - n): {strict_L}")
P(f"     So the field maps to the PRESSURE of hard rods (or the FUGACITY of a two-state site), not to the conjugate chemical potential: the match is at the level of the equation of state, not of a free energy.")
res["M5"] = {"frozen": bool(m5), "strict_hard_rods": bool(strict_T), "strict_lattice_gas": bool(strict_L)}

# ---------------- M4 literal size ----------------
P(); P("M4 literal size (classes whose scale is a literal length c^2 / a0 or time c / a0):")
res["M4"] = {}
for foot, a0 in A0.items():
    Ls, Ts = C_LIGHT ** 2 / a0, C_LIGHT / a0
    rH, rA = Ls / (C_LIGHT / H0), Ts / AGE
    P(f"  [{foot}] c^2 / a0 = {Ls:.3e} m = {rH:.2f} Hubble radii;  c / a0 = {Ts/3.15576e16:.1f} Gyr = {rA:.2f} ages of the universe:  FAILS LITERAL")
    res["M4"][foot] = {"length_m": Ls, "hubble_radii": rH, "time_gyr": Ts / 3.15576e16, "ages": rA}
P("  State-space classes (occupancy, fugacity): NOT APPLICABLE (only the ratio g / a0 enters).")

# ---------------- M7 beyond the law ----------------
P(); P("M7 beyond the static law (information):")
res["M7"] = {}
for foot, a0 in A0.items():
    gE = 5.93e-3; tail = a0 * gE / (a0 + gE)
    P(f"  [{foot}] strong-field tail of every M1-EXACT class: p -> a0 (1 - a0 / g). At Earth's orbit (g_N = 5.93e-3 m/s^2) p = {tail:.4e} m/s^2 = {tail/3.66e-14:.0f} x the record's inner-planet bound 3.66e-14: unscreened, FAILS; a mechanism for the cap must also switch the cap off there.")
    res["M7"][foot] = {"p_earth": tail, "ratio_to_bound": tail / 3.66e-14}
P("  weak field: every M1-EXACT class responds to the magnitude |g| (p = |g| - g^2 / a0 + ...); alignment classes are odd and analytic in g and have no g^2 term.")
P("  fluctuations (formulae only, no observable identified): two-state occupancy variance per site theta (1 - theta) = a0 g / (a0 + g)^2; hard rods relative density fluctuation (1 - n b)^2 = (a0 / (a0 + g))^2.")
P("  relaxation (two-state kinetics): rate k_off (1 + g / a0), faster in strong fields; k_off is a new constant, no size.")

# ---------------- lane word ----------------
# ---------------- M2 words for the exact classes (a judgement, stated; the series test above is the computed part) ----------------
P(); P("M2 for the M1-EXACT classes. In every one the weak-field slope is P_s / a_s, and a slope s < 1 gives g = g_N / (1 - s) (Newton with a rescaled constant, no deep regime). Slope exactly one is one equality:")
M2 = {"A1": "TUNED-1: density and pressure-over-kT must convert to accelerations with the same constant",
      "A2": "TUNED-1: the cap (sites times strength per site) must equal the half-occupancy field",
      "A3": "TUNED-1: the first stage must pass the field with coefficient exactly one",
      "D1": "TUNED-1: the coefficient of the ring sum must equal the quadratic term p^2 / (2 K)"}
sl = sp.symbols("s", positive=True)
gen = sp.series(x - sl * x / (1 + x), x, 0, 2).removeO()          # g_N = g - s a_s f(g / a_s), in units of a_s
P(f"  general slope s: g_N / a_s = {sp.factor(gen)} + O(x^2), so the deep regime needs s = 1 exactly.")
for k_, v in M2.items():
    P(f"  {k_} {v}"); res["classes"][k_]["M2"] = v
res["M2_general"] = str(gen)
exact = [k_ for k_, v in res["classes"].items() if v.get("word") == "PRODUCES THE CAP"]
P(); P(f"Classes that PRODUCE THE CAP: {', '.join(exact)}.  M6 (a0): INPUT in each (the rod length b, the half-occupancy field, the limiting rate, the loop coupling are free constants).")
word = "SHAPE CLASS FOUND, a0 INPUT" if exact else "NONE"
P(f"LANE WORD: {word}")
res["exact_classes"] = exact; res["word"] = word
open(HERE + "cap1.out", "w").write("\n".join(out) + "\n"); json.dump(res, open(HERE + "cap1.json", "w"), indent=1)
print("\n".join(out))
