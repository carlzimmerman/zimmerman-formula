"""HCK1 grading: P18 (held clock) against the record's bounds B1-B9, per mu_K branch and footing (FROZEN_CRITERIA.md
sections 4-6). Two readings:
  STATIC (as frozen): the static held clock of D3 (Helmholtz, U = G M cos(mu r) / r) applied to the Sun and binaries;
  H (departure D1, information): completion H of hck1_derive.py (holder at rest in the cosmic frame, sigma = -rho_Q),
     whose linear field equations are GR exactly for every source moving relative to the cosmic frame.
MUTATE=1: (S1) the sign of mu^2 flipped (Yukawa) must flip the sign of delta g.
Run from the repository root: /usr/bin/python3 closure_2026_12_10/HCK1_held_clock_p18/hck1_grade.py
"""
import json, math, os
import numpy as np

MUTATE = os.environ.get("MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
P = lambda *a: print(*a, flush=True)
Mpc, AU, GMsun, Msun = 3.0857e22, 1.495978707e11, 1.32712440018e20, 1.98892e30   # m, m, m^3/s^2, kg
kAU = 1e3 * AU
G = GMsun / Msun

# branches (per Mpc): (canonical, alt); the end least damaging to P18 is graded (criteria section 5)
BRANCHES = {"constant (BBN floor)": (8.890e6, 8.889e6), "CTS1 late window (upper end)": (1.00, 0.765)}
BESIDE = {"KD1 B1a / PNX1 lower print": (198.254, 198.245), "v3s own (< 0.1)": (0.1, 0.1)}
PLANETS = {"Mercury": (0.387098, 4.6e-14), "Venus": (0.723332, 8.0e-14), "Earth": (1.000000, 8.7e-15),
           "Mars": (1.523679, 1.4e-15), "Jupiter": (5.2044, 5.6e-13), "Saturn": (9.5826, 7.0e-15)}
R_SAT = 9.58 * AU          # the record's Saturn radius (PNX1, STF1)
RHO_MAX = 1.1e-20 * 1e3    # g/cm^3 -> kg/m^3
MEXTRA_MAX = 7.1e-11       # Msun
B9_R = [2, 5, 10, 20, 30]  # kAU
B9_M = 1.5                 # Msun


def f_exc(x):
    """(cos x + x sin x) - 1 (held, Helmholtz); MUTATE: (1 + x) e^-x - 1 (Yukawa)."""
    if MUTATE:
        return (1 + x) * math.exp(-x) - 1
    if x < 1e-3:   # series, avoids cancellation
        return x * x / 2 - x**4 / 8 + x**6 / 144
    return math.cos(x) + x * math.sin(x) - 1


def dg(mu, GM, r):
    return GM / r**2 * f_exc(mu * r)


def rho_mean(mu, M, R):          # 3 M mu^2 / (8 pi R)
    return 3 * M * mu**2 / (8 * math.pi * R)


def m_extra(mu, R):              # mu^2 R^2 / 2 in units of M
    return mu**2 * R**2 / 2


# ---- second path (K3): SI, numpy only, by direct numerical derivative / integral of the potential
def dg_si(mu, GM, r):
    """complex-step derivative of the potential (exact to rounding); departure D3: the first run used a central
    difference whose O(h^2) error (2.7e-6 relative on delta g) failed the frozen 1e-6 match."""
    U = (lambda rr: GM * np.cos(mu * rr) / rr) if not MUTATE else (lambda rr: GM * np.exp(-mu * rr) / rr)
    h = r * 1e-30
    dU = np.imag(U(complex(r, h))) / h
    if mu * r < 1e-2:
        return None   # -dU - gN cancels below x^2 ~ 1e-4 at double precision; the series path only
    return -dU - GM / r**2


def rho_mean_si(mu, M, R, n=200000):
    rr = np.linspace(R / n, R, n)
    rho = mu**2 * M / (4 * np.pi * rr)
    Mint = np.trapz(4 * np.pi * rr**2 * rho, rr)
    return Mint / (4 / 3 * np.pi * R**3)


def items_static(mu):
    out = {}
    x1 = mu * AU
    out["B1 Cassini |gamma-1| proxy (mu AU)^2"] = (x1**2, 2.3e-5)
    out["B2 |beta-1| proxy (mu AU)^2"] = (x1**2, 1e-4)
    for nm, (a_au, b) in PLANETS.items():
        out[f"B3 delta g {nm} [m/s^2]"] = (abs(dg(mu, GMsun, a_au * AU)), b)
    out["B4 mean extra density inside Saturn [kg/m^3]"] = (rho_mean(mu, Msun, R_SAT), RHO_MAX)
    out["B4 extra mass inside Saturn [Msun]"] = (m_extra(mu, R_SAT), MEXTRA_MAX)
    out["B5 Nordtvedt |eta| proxy (mu AU)^2"] = (x1**2, 2.1e-4)
    out["B9 DR4 max |delta| 2-30 kAU"] = (max(abs(f_exc(mu * r * kAU)) for r in B9_R), None)
    return out


def word(item, val, bound):
    if item.startswith("B9"):
        return "PASSES" if val < 0.01 else ("FAILS" if val > 0.2 else "NOT EVALUABLE")
    return "PASSES" if val < bound else "FAILS"


OUT = {"lane": "HCK1", "mutate": MUTATE}
# ---------------------------------------------------------------- K2 known answers
P("=" * 100); P("K2  known answers"); P("=" * 100)
k2a = rho_mean(1e7 / Mpc, Msun, R_SAT)
k2b = GMsun * (8.9e6 / Mpc)**2 / 2
k2a_ok = abs(k2a / 1.7e-14 - 1) < 0.02; k2b_ok = abs(k2b / 5.52e-12 - 1) < 0.02
ok_k2 = k2a_ok and k2b_ok   # frozen 2 %; STF1 prints 2 s.f. (departure D4)
P(f"    STF1 mean standing-clock density inside Saturn at 1e7/Mpc: {k2a:.4e} kg/m^3 (record 1.7e-14); "
  f"PNX1 G M mu^2/2 at 8.9e6: {k2b:.4e} (record 5.52e-12): STF1 {'PASS' if k2a_ok else 'FAIL as frozen'} ({k2a / 1.7e-14 - 1:+.2%}; {k2a:.2g} rounds to the printed 1.7e-14), PNX1 {'PASS' if k2b_ok else 'FAIL'}")
OUT["K2"] = {"stf1_density": k2a, "pnx1_accel": k2b, "stf1_pass_2pct": k2a_ok, "pnx1_pass": k2b_ok}

# ---------------------------------------------------------------- K3 second path
mism = 0; worst = 0.0
for mu_mpc in [8.890e6, 1e7, 1e8]:
    mu = mu_mpc / Mpc
    a = rho_mean(mu, Msun, R_SAT); b = rho_mean_si(mu, Msun, R_SAT)
    worst = max(worst, abs(a / b - 1)); mism += abs(a / b - 1) > 1e-6
    for r in B9_R:
        rr = r * kAU
        s1 = dg(mu, B9_M * GMsun, rr); s2 = dg_si(mu, B9_M * GMsun, rr)
        if s2 is not None:
            rel = abs(s1 / s2 - 1)
            P(f"      K3 mu {mu_mpc:g}/Mpc r {r} kAU: series/exact {s1:.6e} vs complex step {s2:.6e} (rel {rel:.1e})"); worst = max(worst, rel); mism += rel > 1e-6
P(f"    K3 second path (numpy trapz density, complex-step delta g where x >= 1e-2): mismatches above 1e-6: "
  f"{mism}; worst relative {worst:.2e}")
OUT["K3"] = {"mismatches": int(mism), "worst_rel": worst}

# ---------------------------------------------------------------- grading
P("=" * 100); P("Grades, STATIC reading (as frozen)"); P("=" * 100)
grades = {}
for label, pair in list(BRANCHES.items()) + list(BESIDE.items()):
    for fi, foot in enumerate(("canonical", "alt")):
        mu = pair[fi] / Mpc
        its = items_static(mu)
        row = {}
        for it, (v, b) in its.items():
            row[it] = {"value": v, "bound": b, "word": word(it, v, b)}
        # B6-B8 from D2 (completion H): alpha1 = alpha2 = 0 exactly (hck1_derive.out); x 100 still 0
        for it, b in (("B6 Sun spin |alpha2|", 2.4e-7), ("B7 pulsar |alpha-hat1|", 3.3e-5),
                      ("B7 pulsar |alpha-hat2|", 1.6e-9), ("B8 LLR |alpha1|", 1.1e-4)):
            row[it] = {"value": 0.0, "bound": b, "word": "PASSES", "note": "D2 completion H: exactly 0; literal P18 "
                       "has no moving-source solution (D1)"}
        fails = [it for it, r in row.items() if r["word"] == "FAILS"]
        bw = ("P18 EXCLUDED BY DATA ON THIS BRANCH (" + "; ".join(fails) + ")") if fails else \
             "P18 SURVIVES DATA ON THIS BRANCH"
        grades[f"{label} | {foot}"] = {"mu_K_per_Mpc": pair[fi], "items": row, "branch_word": bw,
                                       "graded": label in BRANCHES}
        P(f"  {label} | {foot} | mu_K = {pair[fi]:g}/Mpc -> {bw}" + ("" if label in BRANCHES else "  [beside]"))
        for it, r in row.items():
            P(f"      {it}: {r['value']:.3e} vs {r['bound'] if r['bound'] is not None else '0.01 / 0.2'} -> {r['word']}")
OUT["grades_static"] = grades


# ---------------------------------------------------------------- ceiling mu_K,max under the static reading
def passes_all(mu):
    its = items_static(mu)
    return all(word(it, v, b) == "PASSES" for it, (v, b) in its.items())


lo, hi = 1e-3 / Mpc, 1e9 / Mpc
for _ in range(200):
    mid = math.sqrt(lo * hi)
    lo, hi = (mid, hi) if passes_all(mid) else (lo, mid)
ceil = lo * Mpc
binding = [it for it, (v, b) in items_static(hi).items() if word(it, v, b) != "PASSES"]
P(f"    ceiling mu_K,max (static reading, every item PASSES) = {ceil:.4e} per Mpc; first to bind: {binding}")
OUT["ceiling_static_per_Mpc"] = ceil
OUT["ceiling_binding"] = binding

# ---------------------------------------------------------------- K4 (added after the first run, departure D5):
# the bisection assumes monotone items; f oscillates once mu r > 1. Dense log scan above the ceiling: does any mu pass
# all six planetary delta g bounds at once (exact f, no series)?
mus = np.logspace(math.log10(ceil * 1.0001), 14, 2_000_001) / Mpc
ok = np.ones_like(mus, dtype=bool)
for nm, (a_au, b) in PLANETS.items():
    xx = mus * a_au * AU
    fx = np.where(xx < 1e-3, xx**2 / 2 - xx**4 / 8, np.cos(xx) + xx * np.sin(xx) - 1)
    ok &= np.abs(GMsun / (a_au * AU)**2 * fx) < b
n_ok = int(ok.sum())
P(f"    K4 dense scan, {mus.size} log points from the ceiling to 1e14 per Mpc: points passing all six planets: {n_ok}"
  + (f" (first {mus[ok][0] * Mpc:.4e} per Mpc)" if n_ok else ""))
OUT["K4_scan_points_passing_all_planets"] = n_ok

# ---------------------------------------------------------------- per-branch and overall words (static, as frozen)
bw = {}
for label in BRANCHES:
    ws = [grades[f"{label} | {f}"]["branch_word"] for f in ("canonical", "alt")]
    bw[label] = ws
live_excl = [all(w.startswith("P18 EXCLUDED") for w in ws) for ws in bw.values()]
overall = "P18 EXCLUDED BY DATA" if all(live_excl) else ("P18 SURVIVES DATA" if not any(
    any(w.startswith("P18 EXCLUDED") for w in ws) for ws in bw.values()) else "NOT DECIDED")
P(f"    OVERALL (static reading, as frozen): {overall}")
OUT["overall_static"] = overall

# ---------------------------------------------------------------- H reading (departure D1, information)
P("=" * 100); P("H reading (departure D1): completion H gives GR at linear order for every moving source"); P("=" * 100)
w_sun = 369.82e3   # m/s, Sun relative to the CMB (record's 369 km/s)
P(f"    the Sun moves at {w_sun/1e3:.0f} km/s relative to the cosmic frame: every mode with k.w != 0 is a moving mode;"
  f" D1: literal P18 INCONSISTENT for each; D2 completion H: G_N/G = 1, gamma = 1, alpha1 = alpha2 = 0 exactly,"
  f" holder density sigma = -rho_Q (cancels the held clock's charge). B1-B9 read GR values: all PASSES, every mu_K.")
P("    the holder's stress-energy is |sigma| = mu_K^2 U / (4 pi G) = the static reading's rho_eff: the same number P18's")
P("    text forbids (no stress-energy at 1PN); its size at each branch is the B4 density row above.")
OUT["H_reading"] = {"all_items": "PASSES (GR at linear order)", "overall": "P18H SURVIVES DATA (both branches)",
                    "holder_density_equals_static_rho_eff": True}

if MUTATE:
    s = dg(1e7 / Mpc, GMsun, 1.5 * AU)
    OUT["mutants_bite"] = {"S1_sign_flips": s < 0}
    P(f"    MUTATE S1 (Yukawa): delta g at Mars = {s:.3e} (negative: bites = {s < 0})")
json.dump(OUT, open(os.path.join(HERE, f"hck1_grade{'_MUTATE' if MUTATE else ''}.json"), "w"), indent=1, default=str)
P("HCK1 grading done")
