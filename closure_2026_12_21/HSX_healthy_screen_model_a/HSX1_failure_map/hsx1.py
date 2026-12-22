"""HSX1: map of SHO30's four failures of model A's healthy version (lead's lane).

Reads the record (read only), pins every deciding number to the file that prints it, and recomputes from SHO30's own
formulas the numbers that tie the failures to one parameter, the constant lambda of the -lambda K^2 cure.
Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED.
MUTATE=1 replaces the growth bound by a lambda large enough for moving bodies (as if growth allowed it): the
no-common-lambda check must then fail and the script must exit 1.
"""
import os, re, sys
import numpy as np

MUT = os.environ.get("MUTATE") == "1"
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
SHO30 = os.path.join(ROOT, "closure_2026_12_21/SHO_shutoff_swing/SHO30_healthy_model_a/sho30.out")
DCS1_GAL = os.path.join(ROOT, "closure_2026_12_10/DCS1_decoupled_cold_sector/dcs1_gal.out")
DCS1_G11 = os.path.join(ROOT, "closure_2026_12_10/DCS1_decoupled_cold_sector/dcs1_g11a.out")
DCS1_G13 = os.path.join(ROOT, "closure_2026_12_10/DCS1_decoupled_cold_sector/dcs1_g13a.out")
FAILS = []


def P(s=""):
    print(s)


def check(name, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {name}: {msg}")
    if not ok:
        FAILS.append(name)


def grab(path, pattern, group=1, flags=0):
    txt = open(path).read()
    m = re.search(pattern, txt, flags)
    if m is None:
        raise SystemExit(f"pin not found in {os.path.relpath(path, ROOT)}: {pattern}")
    return float(m.group(group))


FOOT = ("canonical", "alt")
C = 2.99792458e8
MPC = 3.0856775814913673e22
H0 = 67.4e3 / MPC  # s^-1, the record's H0
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)  # SHO30 line 21
WT = lambda y: nu(y) - 1                     # SHO30 line 22


def lmin(Wx, v, tol=0.1):
    """SHO30 line 88: smallest lambda for which a source at v km/s keeps the law's extra pull right to tol."""
    b = v * 1e3 / C
    R = tol / (1 + (1 + tol) * Wx)
    return 2 * b * b / (R - 3 * b * b) if R > 3 * b * b else float("inf")


def vmax(Wx, lam, tol=0.1):
    """fastest source (km/s) that keeps the extra pull right to tol at this lambda: inverse of lmin."""
    R = tol / (1 + (1 + tol) * Wx)
    return C * np.sqrt(lam * R / (2 + 3 * lam)) / 1e3


def cs(Wx, lam):
    """clock wave speed (km/s), SHO30 cs2 = lambda / (W (2 + 3 lambda))."""
    return C * np.sqrt(lam / (Wx * (2 + 3 * lam))) / 1e3


P(f"HSX1{' MUTATE (growth bound replaced by 1e-2)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2 FITTED")

# ---------------------------------------------------------------- 1. the four rows, pinned
P("\n== 1. The four rows SHO30's healthy version fails (values pinned to the record's output files)")
rows = {}
for f in FOOT:
    rows[("G10a", f)] = grab(SHO30, rf"\[{f}\] G10a with an ordinary cold halo \(DCS1, record's grader\): rms ([0-9.]+) \(law on both\)")
    rows[("G10a_nodust", f)] = grab(SHO30, rf"\[{f}\] G10a with an ordinary cold halo .*?([0-9.]+) without", flags=0)
LINE_G10 = grab(SHO30, r"\[canonical\] G10a .*? line ([0-9.]+)")
rows[("G11a", "canonical")] = grab(DCS1_G11, r"DL  B2_ISO1  \[canonical\]: KRR chi2\s+([0-9.]+)")
rows[("G11a", "alt")] = grab(DCS1_G11, r"DL  B2_ISO1  \[alt      \]: KRR chi2\s+([0-9.]+)")
rows[("G11a_law", "canonical")] = grab(DCS1_G11, r"LAW B2_ISO1  \[canonical\]: KRR chi2\s+([0-9.]+)")
rows[("G11a_law", "alt")] = grab(DCS1_G11, r"LAW B2_ISO1  \[alt      \]: KRR chi2\s+([0-9.]+)")
LINE_G11 = 73.68  # Carl's erratum of 12-10, as RHOC2 quotes it
rows[("G13a", "canonical")] = grab(DCS1_G13, r"DL canonical: f\* 0.034: h0672 Z ([-0-9.]+)")
rows[("G13a", "alt")] = grab(DCS1_G13, r"DL alt: f\* 0.034: h0672 Z ([-0-9.]+)")
rows[("XCOP", "canonical")] = grab(SHO30, r"\[canonical\]    with the full share the pull at R500 is ([0-9.]+) times")
rows[("XCOP", "alt")] = grab(SHO30, r"\[alt\]    with the full share the pull at R500 is ([0-9.]+) times")
rows[("XCOPwant", "canonical")] = grab(SHO30, r"\[canonical\] M5, X-COP at R500 with the law on: cold mass wanted ([0-9.]+) times")
rows[("XCOPwant", "alt")] = grab(SHO30, r"\[alt\] M5, X-COP at R500 with the law on: cold mass wanted ([0-9.]+) times")
g14 = {}
for f in FOOT:
    line = re.search(rf"\[{f}\] k = 0.05/Mpc, growth over the standard one at z = 2 / today: (.*)", open(SHO30).read()).group(1)
    pairs = dict((float(a), float(b)) for a, b, _ in re.findall(r"([0-9.e-]+): ([0-9.]+)/([0-9.]+)", line))
    g14[f] = (pairs[0.004], pairs[0.04])
LAM_GROW = grab(SHO30, r"PASS M3_canonical: growth at k = 0.05/Mpc, z = 2 within 2 per cent needs lambda <= ([0-9.e-]+)")
LAM_GROW_ALT = grab(SHO30, r"PASS M3_alt: growth at k = 0.05/Mpc, z = 2 within 2 per cent needs lambda <= ([0-9.e-]+)")
LAM_LAWOFF = grab(SHO30, r"the same 2 per cent line on that alone: lambda <= ([0-9.e-]+)")

P(f"{'row':6s} {'line':>22s} {'canonical':>12s} {'alt':>12s}   ratio to line (can / alt)   form B's card word")
P(f"{'G10a':6s} {'rms <= ' + str(LINE_G10) + ' dex':>22s} {rows[('G10a','canonical')]:12.4f} {rows[('G10a','alt')]:12.4f}   "
  f"{rows[('G10a','canonical')]/LINE_G10:.2f} / {rows[('G10a','alt')]/LINE_G10:.2f}               card row G10c FAILS; G10a met by the law alone ({rows[('G10a_nodust','canonical')]:.4f} / {rows[('G10a_nodust','alt')]:.4f})")
P(f"{'G11a':6s} {'chi2 <= ' + str(LINE_G11):>22s} {rows[('G11a','canonical')]:12.1f} {rows[('G11a','alt')]:12.1f}   "
  f"{rows[('G11a','canonical')]/LINE_G11:.1f} / {rows[('G11a','alt')]/LINE_G11:.1f}                 FAILS (199.1 / 195.8); same grader without dust {rows[('G11a_law','canonical')]:.1f} / {rows[('G11a_law','alt')]:.1f}")
P(f"{'G13a':6s} {'|Z| <= 2 both cells':>22s} {rows[('G13a','canonical')]:12.2f} {rows[('G13a','alt')]:12.2f}   "
  f"{abs(rows[('G13a','canonical')])/2:.1f} / {abs(rows[('G13a','alt')])/2:.1f}                 PASS (FRAGILE), worst cell +1.5456 / +1.5450")
P(f"{'':6s} {'X-COP pull at R500':>22s} {rows[('XCOP','canonical')]:12.2f} {rows[('XCOP','alt')]:12.2f}   times the measured pull; clusters want {rows[('XCOPwant','canonical')]:.2f} / {rows[('XCOPwant','alt')]:.2f} x baryons, not 5.41")
P(f"{'G14':6s} {'growth z=2 within 2 %':>22s} {g14['canonical'][0]:5.2f}-{g14['canonical'][1]:<5.2f} {g14['alt'][0]:6.2f}-{g14['alt'][1]:<5.2f}   "
  f"times standard, lambda 4e-3 to 4e-2               PASS (5.41 fitted to the CMB)")

check("pins_consistent", abs(rows[("G10a", "canonical")] - 0.1051) < 1e-4 and abs(rows[("G11a", "alt")] - 2514.45) < 0.01
      and abs(rows[("G13a", "canonical")] + 19.898) < 1e-3 and abs(LAM_GROW - 5.4e-6) < 1e-7,
      "pinned numbers equal those quoted in SHO30's RESULT (0.1051, 2514.45, -19.898, 5.4e-6)")
check("dust_raises_every_row", all(rows[("G10a", f)] > rows[("G10a_nodust", f)] and rows[("G11a", f)] > rows[("G11a_law", f)] for f in FOOT),
      "on one grader, adding the separate cold component raises G10a's scatter and G11a's chi2 on both footings (DCS1's theorem, mechanism D)")

# ---------------------------------------------------------------- 2. one parameter behind mechanism R and the moving-body bound
P("\n== 2. Mechanism R and the moving-body line: both are set by the one constant lambda")
LAMG = {"canonical": LAM_GROW, "alt": LAM_GROW_ALT}
if MUT:
    LAMG = {f: 1e-2 for f in FOOT}
lam_g = max(LAMG.values())
WEB = {"canonical": 0.010, "alt": 0.008}  # the web's Newtonian field in units of a0 (SHO30 M4)
need600 = lmin(WT(0.01), 600)
need3000 = lmin(WT(0.1), 3000)
P(f"   lambda needed (SHO30's formula): 600 km/s in 0.01 a0: {need600:.2e}; 3000 km/s in 0.1 a0: {need3000:.2e}")
check("reproduce_SHO30_bounds", abs(need600 - 9.2e-4) / 9.2e-4 < 0.01 and abs(need3000 - 8.1e-3) / 8.1e-3 < 0.01,
      f"SHO30 prints 9.2e-4 and 8.1e-3; recomputed {need600:.3e} and {need3000:.3e}")
for f in FOOT:
    W_web = WT(WEB[f])
    P(f"   [{f}] at the growth bound lambda = {LAMG[f]:.1e}: clock wave speed in the web's field ({WEB[f]:.3f} a0, W = {W_web:.2f}) "
      f"{cs(W_web, LAMG[f]):.0f} km/s; in 0.01 a0 {cs(WT(0.01), LAMG[f]):.0f} km/s; fastest body keeping the law to 10 per cent "
      f"there {vmax(WT(0.01), LAMG[f]):.0f} km/s (galaxies move at 300-600, cluster members up to 3000)")
check("no_common_lambda", all(LAMG[f] < need600 for f in FOOT),
      f"growth allows lambda <= {LAMG['canonical']:.1e} / {LAMG['alt']:.1e} (law on in the web) and {LAM_LAWOFF:.1e} (lambda alone, law off); moving galaxies need >= {need600:.1e} "
      f"(600 km/s) and {need3000:.1e} (3000 km/s): factors {need600/lam_g:.0f} and {need3000/lam_g:.0f}")
check("slow_clock", cs(WT(0.01), lam_g) < 600,
      f"a clock slow enough to stay free on the web ({cs(WT(0.01), lam_g):.0f} km/s) is slower than the galaxies that move through it")

# ---------------------------------------------------------------- 3. why the cold component had to leave the clock
P("\n== 3. Why the carrier left the clock (mechanism D's origin)")
MU_K = 1e9 / MPC * C  # form B's mu_K = 1e9 per Mpc, as a rate in s^-1 (times c)
lam_static = 1.6e-6   # SHO30's sharp sufficient value for positive static energy in a galaxy (canonical)
rate = MU_K * np.sqrt(lam_static / (2 + 3 * lam_static))
P(f"   clock-borne cold dark energy: long waves grow at mu_K c sqrt(lambda/(2+3 lambda)) = {rate:.2e} /s at lambda = {lam_static:.1e} "
  f"(e-fold time {1/rate/3.15576e7:.1f} yr), {rate/H0:.1e} times H0; the record's bound lambda <= 2 (H/mu_K)^2 = {2*(H0/MU_K)**2:.1e}")
check("clock_borne_dead_for_any_constant_lambda", rate > H0 and 2 * (H0 / MU_K) ** 2 < lam_static,
      "every constant lambda large enough for static energy makes a clock-borne cold component grow far faster than H0")

# ---------------------------------------------------------------- 4. the words
P("\n== 4. Answer to Q1")
P("   Rows: G10a, G11a, G13a fail by mechanism D (double count); G14 fails by mechanism R (the law switches on in the web).")
P("   Both trace to the constant lambda: R directly; D because a constant lambda forbids a clock-borne cold component,")
P("   so the cold dark energy becomes metric-coupled dust that sits inside galaxies and clusters.")
P("   Health (SFR1's H2) asks only that growth be bounded at k ell >= 1. Nothing on record shows it needs a term that acts at")
P("   k -> 0. So the failure is forced by the cure and the carrier it requires, not shown to be forced by health.")
P(f"\nDONE. {len(FAILS)} check(s) failed: {FAILS}")
sys.exit(1 if FAILS else 0)
