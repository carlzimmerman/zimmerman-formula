#!/usr/bin/env python3
"""HNC1 (2026-12-18): four corrections to the halo no-go record, each checked against the record's own files.

  C1  supply wall at turnaround: the Lean skeleton of NOGO1 assumes S <= 59.5 and x >= 60; the alt supply is above 59.5.
  C2  the Jeans wavenumber of the K(Q) dust: "exactly mu_K at any density" against FLH1's own k_J^2 = mu^2 Q (Q + 1)/2.
  C3  route C5 (the stiffness key): what the proof uses beside H10 (the tested ordering of the key).
  C4  the negative-charge door: "5-28 % at 100 kpc" against NDT1's reanalysis with CLA2's supply.

Reads lane outputs read-only; edits nothing outside this folder; no network. Footings are never pooled.
  python3 -I -B hnc1_check.py          -> hnc1_check.out / hnc1_check.json
  python3 -I -B hnc1_check.py MUTATE   -> hnc1_check_MUTATE.out / hnc1_check_MUTATE.json  (four planted errors; must be caught)
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Nothing here says the data favour the framework."""
import os, sys, json, math
from decimal import Decimal, getcontext
from fractions import Fraction
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

getcontext().prec = 60
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MODE = sys.argv[1] if len(sys.argv) > 1 else "main"; assert MODE in ("main", "MUTATE")
MUT = MODE == "MUTATE"
STEM = "hnc1_check_MUTATE" if MUT else "hnc1_check"
FOOTS = ("canonical", "alt")
OUT = []; CHK = []; RES = dict(lane="HNC1", mode=MODE, note="kappa = 1/2 FITTED; not theory closed. Adopts nothing.")

def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def chk(cid, desc, ok, detail=""):
    CHK.append(dict(id=cid, desc=desc, pass_=bool(ok), detail=detail))
    P(f"{'PASS' if ok else 'FAIL'}  {cid}  {desc}" + (f": {detail}" if detail else ""))
def rel(*parts): return os.path.join(REPO, *parts)
def text(*parts): return open(rel(*parts), encoding="utf-8").read()
def jdec(*parts): return json.loads(text(*parts), parse_float=Decimal)
def jflt(*parts): return json.loads(text(*parts))
def has(cid, desc, parts, needles):
    t = " ".join(text(*parts).split()); miss = [n for n in needles if " ".join(n.split()) not in t]
    chk(cid, desc, not miss, f"{len(needles) - len(miss)}/{len(needles)} sentences found in {'/'.join(parts)}")

C21, C22, C24, C28 = "closure_2026_11_21", "closure_2026_11_22", "closure_2026_11_24", "closure_2026_11_28"
NOGO = (C24, "NOGO1_counted_once_halo_no_go"); JCL = (C28, "JCL1_joint_closure_statement")
FLH = (C28, "FLH1_field_law_cold_part_not_gathering"); DEP = (C28, "deposit_nogo1_v1_2")
PAPER = DEP + ("NOGO1_counted_once_halo_no_go_2026.tex",)
P(f"HNC1 halo no-go corrections, mode {MODE}. Footings canonical / alt, never pooled.")
if MUT:
    P("TWIN: four errors are planted (M1 the alt supply read at two decimals, 59.50; M2 the Jeans ratio evaluated at")
    P("Q = 1; M3 the witness key values swapped; M4 the old supply 1.727 M_b in place of CLA2's). Each must be caught.")

# =====================================================================================================================
P("\n== C1. Supply at turnaround ==")
def Xd(x): x = Decimal(x); return ((1 + 4 * x * x).sqrt() - 1) / 2
RR = jdec(C21, "RRG1_rearrangement_budget", "rrg1_budget.json")["rows"]
HRE = jdec(C22, "HRE1_held_region_edge", "hre1_numbers.json")["cells"]
TDK = jdec(C24, "TDK1_tidal_keyed_stiffness", "tdk1_numbers_MAIN_A1.json")["T3"]
ONE = jdec("fable52_push", "ONE1_counted_once", "one1.json")["foot"]
PD1 = jflt("closure_2026_11_09", "PD1_phantom_is_dust", "pd1.json")
CELLS = [(z, k, m) for z in ("0.0", "0.3") for k in (2, 3) for m in ("9.4", "10.45", "11.5")]
S = {}; XTA = {}; c1 = {}
for f in FOOTS:
    rows = {c: RR[f"{f}|z{c[0]}|k{c[1]}|{c[2]}"] for c in CELLS}
    sup = {r["X_s"] for r in rows.values()}; assert len(sup) == 1; S[f] = sup.pop()
    XTA[f] = {c: rows[c]["x_ta"] for c in CELLS}
    hre = {(str(c["z"]), int(c["k"]), str(c["logMb"])): c["x_ta"] for c in HRE if c["footing"] == f}
    tdk = {c: TDK[f][f"z{c[0]}|k{c[1]}|{c[2]}"] for c in CELLS}
    same_x = all(XTA[f][c] == hre[c] == tdk[c]["x_ta"] for c in CELLS)
    same_s = all(tdk[c]["X_s"] == S[f] for c in CELLS) and ONE[f]["X"] == S[f]
    nodes = [r["share_over_Mb"] for r in PD1[f]["share_tables"]["z0.0"]]
    mean_ok = abs(float(np.mean(nodes)) - float(S[f])) <= 1e-12
    chk(f"C1.1[{f}]", "one supply and one set of turnaround radii across RRG1, HRE1, TDK1, ONE1 and PD1's share table",
        same_x and same_s and mean_ok, f"S = {S[f]} M_b (mean of PD1's {len(nodes)} mass nodes at z 0); 12 cells, x_ta identical in the three lanes")
    c1[f] = dict(S=str(S[f]), pd1_nodes_min=min(nodes), pd1_nodes_max=max(nodes), pd1_nodes_n=len(nodes))
S_USE = dict(S)
if MUT: S_USE["alt"] = Decimal("59.50")                       # M1: the alt supply as the record's check reads it (two decimals)
X60 = Xd(60)
P(f"X(60) = (sqrt(14401) - 1)/2 = {X60:.13f} M_b")
EXPECT_LE = {"canonical": True, "alt": False}
for f in FOOTS:
    s = S_USE[f]; fs = Fraction(s); thr = fs * (fs + 1)
    le = s <= Decimal("59.5")
    chk(f"C1.2[{f}]", "NOGO1.lean's H6 as written (S <= 59.5) " + ("holds for the recorded supply" if EXPECT_LE[f] else "does NOT hold for the recorded supply"),
        le == EXPECT_LE[f], f"S - 59.5 = {s - Decimal('59.5'):+.14f} M_b")
    afford = Fraction(60) ** 2 <= thr                           # X(60) <= S  iff  60^2 <= S (S + 1), exact in rationals
    chk(f"C1.3[{f}]", "at x = 60 r_M the supply " + ("is short of the law's demand" if EXPECT_LE[f] else "COVERS the law's demand (the rounded argument does not close this radius)"),
        afford == (not EXPECT_LE[f]), f"S - X(60) = {s - X60:+.13f} M_b; exact test 3600 {'<=' if afford else '>'} S (S + 1) = {float(thr):.6f}")
    xf = (s * (s + 1)).sqrt()
    P(f"      [{f}] funded radius sqrt(S (S + 1)) = {xf:.10f} r_M: the law is affordable out to there and no further")
    c1[f].update(S_used=str(s), S_minus_59p5=str(s - Decimal("59.5")), S_minus_X60=str(s - X60), funded_radius_rM=str(xf), affordable_at_60=bool(afford))
AUDIT_MIN = {"canonical": Decimal("24.097057476739"), "alt": Decimal("32.439998904801")}
for f in FOOTS:
    s = S[f]; fs = Fraction(s); short = {}; ok = True
    for c in CELLS:
        x = XTA[f][c]; ok &= (x >= 61) and (0 <= s <= 60) and (Fraction(x) ** 2 > fs * (fs + 1)); short[c] = Xd(x) - s
    cmin = min(short, key=short.get); xs = sorted(set(XTA[f].values()))
    chk(f"C1.4[{f}]", "all 12 recorded cells meet x_ta >= 61 and S <= 60, and the exact test x_ta^2 > S (S + 1)", ok,
        f"x_ta {float(xs[0]):.4f} to {float(xs[-1]):.4f} r_M; shortfall X(x_ta) - S from {short[cmin]:.4f} to {max(short.values()):.4f} M_b")
    chk(f"C1.5[{f}]", "smallest shortfall at turnaround equals the audit's figure to 1e-12", abs(short[cmin] - AUDIT_MIN[f]) <= Decimal("1e-12"),
        f"{short[cmin]:.12f} M_b at log M_b {cmin[2]}, z {cmin[0]}")
    c1[f].update(x_ta_min=str(xs[0]), x_ta_max=str(xs[-1]), shortfall_min=str(short[cmin]), shortfall_max=str(max(short.values())),
                 cells={f"z{c[0]}|k{c[1]}|{c[2]}": dict(x_ta=str(XTA[f][c]), shortfall=str(short[c])) for c in CELLS})

# the alt excess against the numerical resolution of the supply, and an independent re-integration of the supply
Q15 = jflt("closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")["footings"]
def supply_reintegrated(f, rtol):
    """PD1's rule, own integrator. Shell at comoving xL starts on the Hubble flow at a = 1/1001 around a point mass
    M_b (1 + R) on the footing's background (matter, radiation, Lambda; Newton, a0 off); the shell that turns round at
    a = 1 sets the patch. Share / M_b = R + rho_d0 (4 pi / 3) xL^3 / M_b = R + (omega_d / h^2)(1 + R) xi^3 / 2, with
    xi = xL / (G M_b (1 + R) / H0^2)^(1/3). Units of 1/H0 and that length: no constant of nature enters."""
    th = Q15[f]["main"]["theta"]; h = float(Q15[f]["main"]["h"]); ob, od = th["omega_b"], th["omega_d"]
    Om = (ob + od) / h ** 2; Orr = 4.15e-5 / h ** 2; OL = 1 - Om - Orr; R = od / ob; ai = 1 / 1001.0
    E = lambda a: math.sqrt(Orr / a ** 4 + Om / a ** 3 + OL)
    def rhs(a, y):
        r, u = y; acc = -0.5 * (Om / a ** 3 + 2 * Orr / a ** 4 - 2 * OL) * r - 1 / r ** 2; e = a * E(a); return [u / e, acc / e]
    def turn(a, y): return y[1]
    turn.terminal, turn.direction = True, -1
    def F(xi):
        so = solve_ivp(rhs, (ai, 1.0), [xi * ai, E(ai) * xi * ai], events=turn, rtol=rtol, atol=1e-15, method="DOP853")
        return -(1.0 - so.t_events[0][0]) if so.t_events[0].size else so.y[1, -1]
    xi = brentq(F, 3.0, 5.0, xtol=1e-14, rtol=1e-14, maxiter=200)
    return R + (od / h ** 2) * (1 + R) * xi ** 3 / 2
for f in FOOTS:
    mine = {rt: supply_reintegrated(f, rt) for rt in (1e-10, 1e-12)}; m = mine[1e-12]
    lo, hi = c1[f]["pd1_nodes_min"], c1[f]["pd1_nodes_max"]
    c1[f].update(S_reintegrated=m, S_reintegrated_rtol1e10=mine[1e-10], S_reintegrated_minus_X60=m - float(X60))
    chk(f"C1.6[{f}]", "the supply re-integrated here (own solver, tolerance 1e-12) agrees with the stored value",
        abs(m - float(S[f])) <= 5e-5 and abs(mine[1e-10] - m) <= 1e-7,
        f"{m:.8f} against {float(S[f]):.8f} (difference {m - float(S[f]):+.2e}; PD1's node spread {hi - lo:.2e})")
    if f == "alt":
        chk("C1.7[alt]", "the alt excess over X(60) is resolved: every one of PD1's 33 nodes and the re-integrated value lie above X(60)",
            lo > float(X60) and m - float(X60) > 5e-4, f"smallest node - X(60) = {lo - float(X60):+.6f}; re-integrated - X(60) = {m - float(X60):+.6f} M_b")
    else:
        chk("C1.7[canonical]", "the canonical supply is below X(60) in every node and in the re-integrated value",
            hi < float(X60) and m - float(X60) < -1e-2, f"largest node - X(60) = {hi - float(X60):+.6f}; re-integrated - X(60) = {m - float(X60):+.6f} M_b")
    z3 = [r["share_over_Mb"] for r in PD1[f]["share_tables"]["z0.3"]]
    P(f"      [{f}] for information: PD1's share at z 0.3 is {np.mean(z3):.4f} M_b; the record's cells use the z 0 share at both redshifts")
has("C1.8", "the record's wording: Lean bounds 60 and 59.5; the check reads the supply at two decimals", NOGO + ("NOGO1.lean",),
    ["hReach : 60 ≤ c.x", "hSupply : c.S ≤ 59.5", "theorem supply_wall (x : ℝ) (hx : 60 ≤ x) : (59.5 : ℝ) < X x"])
has("C1.9", "the record's check compares the supply as printed strings", NOGO + ("nogo1_check.py",), ['["59.49", "83.6-231.8", "59.50", "91.9-254.9"]'])
lean = text("closure_2026_12_18", "HNC1_halo_no_go_corrections", "HNC1.lean")
lits = [str(S[f]) for f in FOOTS] + [str(x) for f in FOOTS for x in sorted(set(XTA[f].values()))]
chk("C1.10", "HNC1.lean carries the recorded supplies and the 12 distinct turnaround radii digit for digit", all(l in lean for l in lits), f"{sum(l in lean for l in lits)}/{len(lits)} literals")
RES["C1"] = dict(X60=str(X60), footings=c1)

# =====================================================================================================================
P("\n== C2. The Jeans wavenumber of the K(Q) dust ==")
Q, mu, K = sp.symbols("Q mu K", positive=True)
L = mu ** 2 * (Q - 1) ** 2 / (2 * K); LQ = sp.diff(L, Q); rho = sp.simplify(Q * LQ - L); cs2 = sp.simplify(LQ / (Q * sp.diff(L, Q, 2)))
kJ2 = sp.simplify(K * rho / cs2)
chk("C2.1", "own derivation from L = mu^2 (Q - 1)^2 / (2K): k_J^2 = K rho / c_s^2 = mu^2 Q (Q + 1)/2", sp.simplify(kJ2 - mu ** 2 * Q * (Q + 1) / 2) == 0,
    f"rho = {sp.factor(rho)}; c_s^2 = {cs2}; k_J^2 = {sp.factor(kJ2)}")
exc = sp.factor(sp.simplify(kJ2 / mu ** 2 - 1)); Qr = sp.Symbol("Qr", real=True)
roots = sorted(sp.solve(sp.Eq(Qr * (Qr + 1) / 2, 1), Qr))
chk("C2.2", "k_J^2 / mu^2 - 1 = (Q - 1)(Q + 2)/2: equal to mu only at Q = 1 (zero density), above it at every positive density",
    sp.simplify(exc - (Q - 1) * (Q + 2) / 2) == 0 and roots == [-2, 1], f"excess {exc}; real roots of equality {roots}")
u = sp.symbols("u", positive=True)                           # u = 2 K rho / mu^2, so Q = sqrt(1 + u)
kJ2_u = sp.simplify((kJ2 / mu ** 2).subs(Q, sp.sqrt(1 + u))); slope = sp.limit(sp.diff(kJ2_u, u), u, 0)
chk("C2.3", "the density does not cancel: with u = 2 K rho / mu^2, k_J^2 / mu^2 = (1 + u + sqrt(1 + u))/2", sp.simplify(kJ2_u - (1 + u + sp.sqrt(1 + u)) / 2) == 0 and slope == sp.Rational(3, 4),
    f"d(k_J^2 / mu^2)/du at u = 0 is {slope}, not 0")
ratio = lambda q: math.sqrt(q * (q + 1) / 2)
q_audit = 1.0 if MUT else 1.01                                 # M2: evaluated at the cold limit itself
chk("C2.4", "at Q = 1.01 the ratio k_J / mu_K is 1.007497", abs(ratio(q_audit) - 1.007497) <= 5e-7, f"computed {ratio(q_audit):.6f}")
d6 = ratio(1 + 1e-6) - 1; dex6 = math.log10(ratio(1 + 1e-6)); gaps = [0.78, 0.89, 6.50, 6.60]
chk("C2.5", "at the record's galaxy-well offset Q - 1 ~ 1e-6 the correction is far below every quoted window gap",
    abs(d6 - 0.75e-6) <= 1e-11 and dex6 < 1e-5 * min(gaps), f"k_J / mu_K - 1 = {d6:.3e} = {dex6:.2e} dex, against gaps of +0.78 / +0.89 and +6.50 / +6.60 dex")
has("C2.6", "the deposited paper (v1.2) says exactly, at any density", PAPER, [r"The dust term's Jeans wavenumber is exactly $\mu_K$ at any density (L1)",
    r"The dust's Jeans wavenumber is $\mu_K$ at any density", "Jeans wavenumber (the density cancels)"])
has("C2.7", "the joint closure statement says exactly, at any density", JCL + ("JOINT_CLOSURE_STATEMENT.md",), ["The dust's Jeans wavenumber is exactly mu_K at any density [N39]"])
has("C2.8", "FLH1's result file says exactly, whatever the density", FLH + ("RESULT.md",), ["the Jeans length is exactly 1/mu_K, whatever the density (L1)"])
has("C2.9", "FLH1's own criteria, derivation and Lean give the identity and the limit only", FLH + ("FROZEN_CRITERIA.md",), ["claim k_J -> mu as Q -> 1"])
has("C2.10", "FLH1's derivation output", FLH + ("flh1_derive.out",), ["k_J^2 = K rho / c_s^2 = Q*mu**2*(Q + 1)/2 -> mu**2 at Q = 1"])
has("C2.11", "FLH1.lean L1c", FLH + ("FLH1.lean",), ["= mu ^ 2 * Q * (Q + 1) / 2 ∧", "mu ^ 2 * 1 * (1 + 1) / 2 = mu ^ 2"])
Nn = sp.symbols("N", positive=True)                         # Newtonian order: mass density -> the charge N = mu^2 (Q - 1)/K
pN = sp.simplify(L.subs(Q, 1 + K * Nn / mu ** 2)); kJ2N = sp.simplify(K * Nn / sp.diff(pN, Nn))
chk("C2.12", "at Newtonian order the dust is an n = 1 polytrope, p = K N^2 / (2 mu^2), and there k_J^2 = K N / (dp/dN) = mu^2 at every N: the sentence is exact at that order only",
    sp.simplify(pN - K * Nn ** 2 / (2 * mu ** 2)) == 0 and sp.simplify(kJ2N - mu ** 2) == 0, f"p(N) = {pN}; k_J^2 = {kJ2N}")
has("C2.13", "a later lane (HOLD1, 2026-12-06) already wrote the identity and 'to leading order in Q - 1' in passing",
    ("closure_2026_12_06", "HOLD1_holding_mechanism_tie_a0_to_lambda", "FROZEN_CRITERIA.md"), ['wavenumber is exactly mu_K at any density" (to leading order in Q - 1)'])
has("C2.14", "HOLD1's ledger", ("closure_2026_12_06", "HOLD1_holding_mechanism_tie_a0_to_lambda", "LEDGER.md"),
    ["k_J^2 = K rho / c_s^2 = mu_K^2 Q (Q + 1)/2 -> mu_K^2 at Q -> 1 (JCL1 [N39])"])
RES["C2"] = dict(kJ2=str(sp.factor(kJ2)), excess=str(exc), ratio_at_Q_1p01=ratio(1.01), ratio_minus_1_at_1e6_offset=d6, dex_at_1e6_offset=dex6, slope_in_u_at_0=str(slope))

# =====================================================================================================================
P("\n== C3. Route C5: what the proof uses beside H10 ==")
has("C3.1", "NOGO1.lean: the C5 theorem takes the tested key's two numbers as premises beside the nonincreasing stiffness", NOGO + ("NOGO1.lean",),
    ["theorem no_tested_key (f : ℝ → ℝ) (hf : Antitone f) (qE qG A B : ℝ) (hAB : B < A)", "(hE : 180071 ≤ qE) (hG : qG ≤ 3115) : ¬ (A ≤ f qE ∧ f qG ≤ B)",
     "forces qE < qG"])
has("C3.2", "THEOREM.md: H10 as written carries no ordering; C5 states it and is limited to tested keys", NOGO + ("THEOREM.md",),
    ["The stiffness mu_K is a nonincreasing function of one key q", "can both hold only if the early key value is below the galaxy one",
     "C5 (no tested key reconciles the constant, W1)", "C5's key list are the record's, not every conceivable one"])
has("C3.3", "JCL1.lean: the four-exits certificate takes 'C5 does not apply' to be 'not H10'", JCL + ("JCL1.lean",),
    ["(_noC4 : ¬ (H1 ∧ H3 ∧ H9 ∧ H10)) (noC5 : ¬ H10) :", "(¬ H5 ∨ ¬ H12) ∧ (¬ H4 ∨ ¬ H6) ∧ ¬ H8 ∧ ¬ H10"])
has("C3.4", "the closure statement and the paper: C5 uses H10; four exits ... and H10", JCL + ("JOINT_CLOSURE_STATEMENT.md",),
    ["C5 (the key) H10", "needs four exits at once: H12 or H5, H4 or H6, H8 and H10"])
has("C3.5", "the deposited paper (v1.2), Combinations paragraph", PAPER, ["C5 uses H10", "therefore needs four exits at once: H5 or H12, H4 or H6, H8, and H10"])
T2 = jflt(C24, "TDK1_tidal_keyed_stiffness", "tdk1_numbers_MAIN_A1.json")["T2"]; c3 = {}
for f in FOOTS:
    w = T2[f"{f}_window"]["z3400"]; qe, qg = w["q01_lower_bound"], w["qlaw_max"]
    chk(f"C3.6[{f}]", "the tested (tidal) key has its early value above its largest galaxy value, inside the Lean bounds", qe > qg and qe >= 180071 and qg <= 3115,
        f"early q >= {qe:.1f} at z 3400, galaxy q <= {qg:.1f}")
    c3[f] = dict(q_early_lower=qe, q_galaxy_max=qg)
# witness: a nonincreasing stiffness of one key that meets both W1 lines when the early key value is BELOW the galaxy one
W1_EARLY = (Fraction(198), Fraction(8890000)); W1_GAL = {"canonical": Fraction(100, 100), "alt": Fraction(77, 100)}
fw = lambda q: Fraction(10 ** 7) / (1 + 2 * 10 ** 7 * max(Fraction(q), Fraction(0)))        # per Mpc
grid = [Fraction(n, d) for n in range(-40, 400) for d in (1, 3, 7, 1000, 10 ** 7)]; grid.sort()
anti = all(fw(a) >= fw(b) for a, b in zip(grid, grid[1:]))
qE, qG = (Fraction(1), Fraction(0)) if MUT else (Fraction(0), Fraction(1))                   # M3: key values swapped
for f in FOOTS:
    ok = anti and qE < qG and all(fw(qE) >= a for a in W1_EARLY) and fw(qG) <= W1_GAL[f]
    chk(f"C3.7[{f}]", "witness f(q) = 1e7 / (1 + 2e7 q) per Mpc on q >= 0: nonincreasing, stiff early at q = 0, soft in galaxies at q = 1",
        ok, f"f({qE}) = {float(fw(qE)):.8g} against >= 198 and >= 8.89e6; f({qG}) = {float(fw(qG)):.8g} against <= {float(W1_GAL[f]):.2f}; nonincreasing on {len(grid)} exact points")
has("C3.8", "W1's lines as the record states them", NOGO + ("THEOREM.md",), ["W1 needs mu_K >= 198 per Mpc by z 3400 and >= 8.89e6 per Mpc at BBN, but <= 1.00 / 0.77 per Mpc in KiDS host-free wells"])
RES["C3"] = dict(tested_key=c3, witness="f(q) = 1e7 / (1 + 2e7 max(q, 0)) per Mpc", f_at_0=float(fw(0)), f_at_1=float(fw(1)))

# =====================================================================================================================
P("\n== C4. The negative-charge door: the 100 kpc amount ==")
NDT = jflt(C22, "NDT1_negative_dust_tail", "ndt1_numbers.json")
RRf = jflt(C21, "RRG1_rearrangement_budget", "rrg1_budget.json")["rows"]
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}                    # PD1's footing constants, m/s^2
G_, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19                                              # ONE1 / SRH1 constants
Xf = lambda x: (math.sqrt(1 + 4 * x * x) - 1) / 2
MASSES = ("9.4", "10.45", "10.7", "10.9"); ZK = [(z, k) for z in ("0.0", "0.3") for k in (2, 3)]
OLD_REF = {"9.4": 0.052, "10.45": 0.171, "10.7": 0.226, "10.9": 0.281}; c4 = {}
for f in FOOTS:
    old = {}; new = {}; cross = 0.0; dmax = 0.0
    for m in MASSES:
        for z, k in ZK:
            r = RRf[f"{f}|z{z}|k{k}|{m}"]; rM = r["R_k_kpc"] / r["x_k"]                      # kpc, from the row itself
            cross = max(cross, abs(rM / (math.sqrt(G_ * 10 ** float(m) * MSUN / A0[f]) / KPC) - 1))
            h9 = NDT["H9"][f"{f}|{m}|z{z}|k{k}|S1"]; D = h9["D"]                              # CLA2's supply, as NDT1 read it
            Ssup = 1.727 if MUT else D * Xf(r["x_k"])                                        # M4: the old supply
            for rk in (100.0, 300.0):
                x = min(rk / rM, r["x_ta"]); val = (1 + min(Xf(x), Ssup)) / (1 + Xf(x)); new[(m, z, k, rk)] = val
                dmax = max(dmax, abs(val - h9["ratios"][str(rk)]["T0"]))
            old[m] = 2.727 / (1 + Xf(100.0 / rM))
    kids100 = [new[(m, z, k, 100.0)] for m in ("10.7", "10.9") for z, k in ZK]; kids300 = [new[(m, z, k, 300.0)] for m in ("10.7", "10.9") for z, k in ZK]
    low100 = [new[("9.4", z, k, 100.0)] for z, k in ZK]; all100 = [new[(m, z, k, 100.0)] for m in MASSES for z, k in ZK]
    chk(f"C4.1[{f}]", "the old amount, (1 + 1.727) / (1 + X(100 kpc)), is what the record's 5-28 % quotes",
        (all(abs(old[m] - OLD_REF[m]) <= 1e-3 for m in MASSES) if f == "canonical" else (abs(min(old.values()) - 0.048) <= 1e-3 and abs(max(old.values()) - 0.257) <= 1e-3)),
        "log M_b 9.4 / 10.45 / 10.7 / 10.9: " + " / ".join(f"{old[m]:.3f}" for m in MASSES))
    exp = {"canonical": (0.759, 0.260), "alt": (0.693, 0.237)}[f]
    chk(f"C4.2[{f}]", "with CLA2's supply the exterior at 100 kpc in the two KiDS mass cells is " + ("0.76-1.00" if f == "canonical" else "0.69-1.00") + " of the law",
        abs(min(kids100) - exp[0]) <= 1e-3 and abs(max(kids100) - 1.0) <= 1e-12 and abs(min(kids300) - exp[1]) <= 1e-3,
        f"100 kpc: {min(kids100):.3f} to {max(kids100):.3f} ({sum(v >= 0.794 for v in kids100)} of 8 cells at or above the 0.794 line); 300 kpc: {min(kids300):.3f} to {max(kids300):.3f}")
    chk(f"C4.3[{f}]", "own recomputation reproduces NDT1's stored ratios", dmax <= 1e-9 and cross <= 1e-3, f"max |difference| {dmax:.1e} over 32 ratios; r_M from the row against sqrt(G M_b / a0): {cross:.1e}")
    P(f"      [{f}] the 8 KiDS cells at 100 kpc (log M_b 10.7 then 10.9; z 0 k 2, z 0 k 3, z 0.3 k 2, z 0.3 k 3): " + ", ".join(f"{v:.3f}" for v in kids100))
    P(f"      [{f}] same supply at log M_b 9.4, 100 kpc: {min(low100):.3f} to {max(low100):.3f}; over all four masses of the 5-28 % quote: {min(all100):.3f} to {max(all100):.3f}")
    c4[f] = dict(old_100kpc={m: old[m] for m in MASSES}, kids_100kpc=[min(kids100), max(kids100)], kids_300kpc=[min(kids300), max(kids300)], logMb9p4_100kpc=[min(low100), max(low100)],
                 four_masses_100kpc=[min(all100), max(all100)], kids_cells_at_or_above_0p794=int(sum(v >= 0.794 for v in kids100)), max_diff_vs_NDT1=dmax)
hs = NDT["H9_summary"]
chk("C4.4", "NDT1's own words on the amount under the graded supply S1: STANDS at 100 and 300 kpc, both footings",
    all(hs[f"{f}|S1"]["amount_100"] == "STANDS" and hs[f"{f}|S1"]["amount_300"] == "STANDS" for f in FOOTS),
    "minimum against the 0.794 line: " + " / ".join(f"{hs[f + '|S1']['min100_T0']:.3f}" for f in FOOTS) + "; the reference supply S3 lifts it at 100 kpc: " + " / ".join(f"{hs[f + '|S3']['min100_T0']:.3f}" for f in FOOTS))
has("C4.5", "the closure statement quotes the old amount alone", JCL + ("JOINT_CLOSURE_STATEMENT.md",), ["| H5: negative charge | earlier | CLOSED | The exterior is 5-28 % of the law at 100 kpc [E17] |"])
has("C4.6", "THEOREM.md quotes it, and names NDT1's not-static result in section 4", NOGO + ("THEOREM.md",),
    ["(D2: exterior 5-28 % of the law at 100 kpc, H9)", "fails H9: the exterior is 5-28 % of the law at 100 kpc (CPF1 A2, SWT1 T1). NDT1: the negative-dust tail is not static"])
has("C4.7", "the deposited paper (v1.2) quotes it beside NDT1's not-static result", PAPER, [r"CLOSED: exterior 5-28 \% of the law at 100 kpc (MBS1 D2); the tail is not static (NDT1)"])
has("C4.8", "NDT1's result file, section 5", (C22, "NDT1_negative_dust_tail", "RESULT.md"),
    ["the exterior at 100 kpc rises from CPF1's 0.226-0.281 to 0.76-1.00 of the law (canonical) and 0.69-1.00 (alt) in the KiDS cells",
     "So D2 is closed by physics", "The amount reason is weaker than CPF1 stated, but it is not lifted under the graded supply."])
RES["C4"] = c4

# =====================================================================================================================
n = len(CHK); bad = [c["id"] for c in CHK if not c["pass_"]]
P(f"\n{n - len(bad)} / {n} checks pass.")
if MUT:
    # M1 -> C1.2, C1.3 (alt only); M2 -> C2.4; M3 -> C3.7; M4 -> C4.2, C4.3 (C4.1 is the old amount itself and does not use the supply table)
    want = ["C1.2[alt]", "C1.3[alt]", "C2.4", "C3.7[canonical]", "C3.7[alt]", "C4.2[canonical]", "C4.2[alt]", "C4.3[canonical]", "C4.3[alt]"]
    det = sorted(bad) == sorted(want)
    P(f"TWIN failing checks: {', '.join(bad)}")
    P(f"TWIN verdict: {'DETECTED (the four planted errors fail exactly the declared checks; every other check passes)' if det else 'NOT AS DECLARED'}")
    RES["twin"] = dict(failed=bad, declared=want, detected=bool(det))
else:
    P("Verdicts: C1 HOLDS, C2 HOLDS, C3 HOLDS, C4 HOLDS" if not bad else "Verdicts withheld: a check failed (" + ", ".join(bad) + ")")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing. Footings never pooled. No label or scorecard word moves.")
RES["checks"] = CHK; RES["n_pass"] = n - len(bad); RES["n"] = n
json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=str)
open(os.path.join(HERE, STEM + ".out"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
sys.exit(0 if (not bad or (MUT and RES["twin"]["detected"])) else 1)
