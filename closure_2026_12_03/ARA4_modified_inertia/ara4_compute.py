#!/usr/bin/env python3
"""ARA4 -- modified-inertia family: every number of the lane, computed two ways, with twins.

Formulations:
  F1 instantaneous algebraic MI (the record's Route A per-star prescription, Amendment 8):
     mu(|a|/a0) a = g_N (total Newtonian field on the body, external field included), so a = nu(|g_N|/a0) g_N.
  F2 Milgrom 2022 (PRD 106, 064060) time-nonlocal MI: for a dominant single internal frequency the argument is
     a_in + theta * a_ex (his Eq. 34 as quoted in the record, STANDING.md:1153), theta >= 1 of order a few.

Run:  python3 ara4_compute.py            (clean)
      ARA4_TWIN=T1|T2|T3 python3 ara4_compute.py   (planted errors; each must end with a CAUGHT line)
Exit code 0 iff every check passes (clean) or iff the planted error is caught (twin).
"""
import math
import os
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 50
TWIN = os.environ.get("ARA4_TWIN", "")

# ---------------------------------------------------------------- constants (SI)
c = 2.998e8
G = 6.674e-11
H0 = 2.184e-18          # record's H0 (67.4 km/s/Mpc)
OM_L = 0.685
AU = 1.495978707e11
GM_SUN = 1.32712440018e20
GM_JUP = 1.26686534e17
R_JUP = 5.2044 * AU

checks = []


def check(ok, msg):
    checks.append((bool(ok), msg))
    print(("[OK]   " if ok else "[FAIL] ") + msg)


# ---------------------------------------------------------------- a0, two ways
rho_L = OM_L * 3 * H0**2 / (8 * math.pi * G)
a0_can_1 = 0.5 * c * math.sqrt(G * rho_L)
Lam = 8 * math.pi * G * rho_L / c**2
a0_can_2 = c**2 * math.sqrt(Lam / (32 * math.pi))
rho_c = 3 * H0**2 / (8 * math.pi * G)
a0_alt_1 = 0.5 * c * math.sqrt(G * rho_c)
a0_alt_2 = c * H0 / math.sqrt(32 * math.pi / 3)
print(f"a0 canonical {a0_can_1:.5e} / {a0_can_2:.5e};  alt {a0_alt_1:.5e} / {a0_alt_2:.5e} m/s^2")
check(abs(a0_can_1 / a0_can_2 - 1) < 1e-12 and abs(a0_alt_1 / a0_alt_2 - 1) < 1e-12, "SI-a0: two routes agree, both footings")
check(abs(a0_can_1 - 9.36e-11) / 9.36e-11 < 2e-3 and abs(a0_alt_1 - 1.13e-10) / 1.13e-10 < 2e-3,
      "SI-a0: rounds to the frozen 9.36e-11 / 1.13e-10")
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}   # the frozen pipeline values


# ---------------------------------------------------------------- kernel
def log10_nu_minus1(y):
    """log10(nu - 1), nu = 1/(1 - exp(-sqrt y)); exact in log space (mpmath)."""
    s = mp.sqrt(mp.mpf(y))
    return float(mp.log10(mp.exp(-s) / (1 - mp.exp(-s))))


def log10_nu_minus1_asym(y):
    """second way: closed asymptote nu - 1 = e^-s + e^-2s + ... ~ e^-s (1 + e^-s)."""
    s = math.sqrt(y)
    return (-s + math.log1p(math.exp(-s))) / math.log(10)


def log10_nu_minus1_simple(y):
    """T2 twin kernel: the 'simple' nu = 1/2 + sqrt(1/4 + 1/y) (power-law approach to Newton)."""
    return math.log10(0.5 + math.sqrt(0.25 + 1.0 / y) - 1.0)


# ---------------------------------------------------------------- S2 / S3: Solar System under F1 and F2
G_EXT = {"primary": 1.778e-10, "alt_field": 2.078e-10}
BOUND_S2 = {"Mars": 1.4e-15, "Saturn": 7.0e-15}
BOUND_Q2 = 5.2e-27
bodies = {"Earth": 1.0, "Mars": 1.5237, "Saturn": 9.5826}
print("\nS2/S3 -- F1: anomalous acceleration (nu - 1) |g| with |g| the body's total Newtonian field")
worst_s2 = {}
worst_q2 = -1e9
for foot, a0 in A0.items():
    for gname, gext in G_EXT.items():
        rows = {}
        for b, r_au in bodies.items():
            r = r_au * AU
            g_sun = GM_SUN / r**2
            g_tot = g_sun + gext       # upper bound on |g| (aligned); the anomaly is largest at the SMALLEST |g|
            g_min = g_sun - gext
            arg = g_min / a0
            if TWIN == "T1":
                arg = gext / a0        # planted: MI factor of the external field alone
            l1 = (log10_nu_minus1_simple(arg) if TWIN == "T2" else log10_nu_minus1(arg))
            l2 = (log10_nu_minus1_simple(arg) if TWIN == "T2" else log10_nu_minus1_asym(arg))
            log_da = l1 + math.log10(g_tot)
            log_q2 = log_da - math.log10(r)          # tidal gradient of the anomaly ~ da / r (upper estimate)
            rows[b] = (arg, l1, l2, log_da, log_q2)
            print(f"  {foot:9s} {gname:9s} {b:6s} y={arg:.4e}  log10(nu-1)={l1:.2f} (2nd way {l2:.2f})"
                  f"  log10 da={log_da:.2f}  log10 |Q2|<={log_q2:.2f}")
            if abs(l1 - l2) > max(0.01, 1e-6 * abs(l1)):
                check(False, f"SI-two-ways {foot}/{gname}/{b}: log10(nu-1) {l1} vs {l2}")
            worst_q2 = max(worst_q2, log_q2)
            if b in BOUND_S2:
                worst_s2[(foot, gname, b)] = log_da
        # Sun: its own acceleration is dominated by the Jupiter reflex
        g_sun_acc = GM_JUP / R_JUP**2 - gext
        argS = g_sun_acc / a0 if TWIN != "T1" else gext / a0
        lS = log10_nu_minus1_simple(argS) if TWIN == "T2" else log10_nu_minus1(argS)
        print(f"  {foot:9s} {gname:9s} Sun    y={argS:.4e}  log10(nu-1)={lS:.2f}  log10 da={lS + math.log10(g_sun_acc + 2*gext):.2f}")
        worst_s2[(foot, gname, "Sun")] = lS + math.log10(g_sun_acc + 2 * gext)

s2_ok = all(v < math.log10(BOUND_S2.get(k[2], 1.4e-15)) for k, v in worst_s2.items())
q2_ok = worst_q2 < math.log10(BOUND_Q2)
print(f"  worst log10 da (Mars/Saturn/Sun rows) = {max(worst_s2.values()):.2f}; bound log10 1.4e-15 = {math.log10(1.4e-15):.2f}")
print(f"  worst log10 |Q2| upper estimate = {worst_q2:.2f}; bound log10 5.2e-27 = {math.log10(BOUND_Q2):.2f}")
S2_WORD = "PASSES" if s2_ok else "FAILS"
S3_WORD = "PASSES" if q2_ok else "FAILS"
print(f"  S2 (F1) {S2_WORD};  S3 (F1) {S3_WORD}")
# F2: argument a_in + theta a_ex >= a_in - a_ex (the F1 minimum) for theta >= 0, so F2's anomaly <= F1's bound
print("  F2: argument a_in + theta a_ex >= F1's minimum |g| for every theta >= 0 -> anomaly bounded by the F1 rows")

# ---------------------------------------------------------------- W: wide binaries, F1, independent re-derivation
print("\nW -- F1 wide-binary gamma_v on Amendment 8's definitions (independent code)")


def nu_mp(y):
    s = mp.sqrt(y)
    return 1 / (1 - mp.exp(-s))


def y_of_x(x):
    return mp.findroot(lambda y: nu_mp(y) * y - x, (mp.mpf(x) / 3, mp.mpf(x)), solver="anderson")


def dxdy(y):
    return mp.diff(lambda t: nu_mp(t) * t, y)


A0_REC = {"canonical": 9.3614e-11, "alt": 1.13e-10}   # record's a0 used in the banked corners (x_ext 1.89929)
record = {("alt", "alt_field"): (1.16431, 1.16791), ("alt", "primary"): (1.19640, 1.20069),
          ("canonical", "alt_field"): (1.13107, 1.13393), ("canonical", "primary"): (1.15820, 1.16166)}
glx, glw = mp.gauss_quadrature(40, "legendre") if hasattr(mp, "gauss_quadrature") else (None, None)
mine = {}
for foot, a0 in A0_REC.items():
    for gname, gext in G_EXT.items():
        x = mp.mpf(gext) / mp.mpf(a0)
        y = y_of_x(x)
        g2par = dxdy(y)               # linear response along the external field
        g2perp = nu_mp(y)             # transverse response
        rad = mp.sqrt((g2par + 2 * g2perp) / 3)
        # magnitude convention: isotropic average over cos(theta) in [0,1] of |a_rel|/g_N
        mag2 = mp.quad(lambda cth: mp.sqrt(g2perp**2 + (g2par**2 - g2perp**2) * cth**2), [0, 1])
        mag = mp.sqrt(mag2)
        mine[(foot, gname)] = (float(rad), float(mag), float(mp.sqrt(g2par)), float(mp.sqrt(g2perp)))
        rr, rm = record[(foot, gname)]
        print(f"  {foot:9s} {gname:9s} x_ext={float(x):.5f} y_extN={float(y):.5f} gamma_par={float(mp.sqrt(g2par)):.5f}"
              f" gamma_perp={float(mp.sqrt(g2perp)):.5f}  radial {float(rad):.5f} (record {rr})  magnitude {float(mag):.5f} (record {rm})")
        check(abs(float(rad) - rr) < 1e-3 and abs(float(mag) - rm) < 1e-3,
              f"SI-W {foot}/{gname}: independent gamma_v matches the record's committed corner to 1e-3")

# fit lines and distances, two ways
FIT = {"canonical": (Fraction("1.1375"), Fraction("0.0475")), "alt": (Fraction("1.1575"), Fraction("0.0487"))}
print("\nW distances (fit - prediction)/sigma_fit, statistical error only, no verdict word:")
dist = {}
for foot in ("canonical", "alt"):
    f, s = FIT[foot]
    for conv_i, conv in ((0, "radial"), (1, "magnitude")):
        for gname in G_EXT:
            pred = record[(foot, gname)][conv_i]
            pf = Fraction(str(pred))
            if TWIN == "T3":
                pf = Fraction(str(record[("canonical" if foot == "alt" else "alt", gname)][conv_i]))   # planted footing swap
            d_exact = (f - pf) / s
            d_float = (float(FIT[foot][0]) - pred) / float(FIT[foot][1])
            dist[(foot, conv, gname)] = float(d_exact)
            print(f"  {foot:9s} {conv:9s} {gname:9s} pred {pred:.5f}  d = {float(d_exact):+.3f} (float {d_float:+.3f})")
            if abs(float(d_exact) - d_float) > 1e-9:
                check(False, f"SI-dist {foot}/{conv}/{gname}: exact vs float disagree ({float(d_exact):+.4f} vs {d_float:+.4f})")
for foot in ("canonical", "alt"):
    f, s = FIT[foot]
    d = float((f - Fraction("1.1582")) / s)
    print(f"  {foot:9s} against the single point 1.1582 (the canonical/primary corner): d = {d:+.3f}"
          + ("   <- footing-crossed for alt: 1.1582 is the CANONICAL corner" if foot == "alt" else ""))
for foot in ("canonical", "alt"):
    f, s = FIT[foot]
    print(f"  {foot:9s} against the superseded 1.09 point of the 1.05-1.10 band: d = {float((f - Fraction('1.09')) / s):+.3f}")

# ---------------------------------------------------------------- F2 illustration (PROVISIONAL, not a target)
print("\nF2 illustration (Milgrom 2022, theta free): internal boost 1/mu(theta x_ext), gamma = sqrt; PROVISIONAL")
for foot, a0 in A0_REC.items():
    x = mp.mpf(G_EXT["primary"]) / mp.mpf(a0)
    for th in (1, 2, 3):
        xt = th * x
        yt = y_of_x(xt)
        mu = 1 - mp.exp(-mp.sqrt(yt))
        print(f"  {foot:9s} theta={th}  1/mu = {float(1/mu):.4f}  gamma_v ~ {float(mp.sqrt(1/mu)):.4f}")

# ---------------------------------------------------------------- verdict of the checks
print()
if TWIN == "":
    check(S2_WORD == "PASSES" and S3_WORD == "PASSES", "S2 and S3 PASS for F1 on both footings, both fields")
    ok = all(c_ for c_, _ in checks)
    print("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")
    raise SystemExit(0 if ok else 1)
else:
    caught = False
    if TWIN in ("T1", "T2"):
        caught = (S2_WORD == "FAILS") or (S3_WORD == "FAILS")
    if TWIN == "T3":
        caught = any(not ok_ for ok_, m in checks if m.startswith("SI-dist")) or \
            abs(dist[("alt", "radial", "primary")] - (1.1575 - 1.19640) / 0.0487) > 1e-6
    print(f"TWIN {TWIN}: " + ("CAUGHT" if caught else "NOT CAUGHT"))
    raise SystemExit(0 if caught else 1)
