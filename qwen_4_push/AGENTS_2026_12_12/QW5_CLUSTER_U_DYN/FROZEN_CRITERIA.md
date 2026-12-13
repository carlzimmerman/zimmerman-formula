# QW5_CLUSTER_U_DYN FROZEN CRITERIA — the G13a U-shape's dynamical realization, its four cluster keys, or a scoped no-go

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN`, wave 2026-12-12. Committed ALONE, before any
script, number, JSON, twin or build output exists in this folder, per `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, judged separately at every step.

## 0. The row (frozen)

G13a is ZN4's cluster outer-shear line, read in four cells (f* 0.034 / 0.0615 x h 0.672 / 0.686). The gate:
**G-OUT-M3 passes at an f\* iff |Z| <= 2 in both h cells at that f\***; the row FAILS iff |Z| > 2 on all four
cells (GTL1 `LEDGER.md` line 80; OTA1 criteria line 27; ZN4 README). Primary cell set: f* 0.034; secondary:
f* 0.0615. Footings graded side by side, never pooled; in ZN1's "fs" mode the KiDS prediction does not take the
footing (canonical and alt agree in Z to 0.004, OTA1).

Record base (A3 `fxg13a3.json`; ZN4 `zn4_results.json`): G-OUT-M3 **+4.408 / +4.074** canonical, **+4.407 /
+4.070** alt at f* 0.034; +4.130 / +3.809 and +4.129 / +3.805 at f* 0.0615. The row FAILS in the record. The
U-shape as frozen in FXG13 A3 moves it to **+0.551 / +0.328** canonical and **-0.299 / -0.447** alt at
f* 0.034, and +0.278 / +0.057, -0.629 / -0.775 at f* 0.0615. This lane writes no gate word for the record.

## 1. What the U-shape requires (frozen definition and the dynamical content)

**Definition (A3, `A3/FROZEN_CRITERIA.md` section 1; unchanged).** With Mph(x) = sqrt(1/4 + x^2) - 1/2,
r_M = sqrt(G M_b,t / a0), x = r/r_M, x_ta = r_ta/r_M, and C_rec = the record's own counted-once cold total at
r_ta (the chain's `M_c,rec(r_ta)`):

    U(r) = min( M_b,t Mph(min(r, r_ta)/r_M), C_rec ).

Let r_s be the switch radius where M_b,t Mph(r_s/r_M) = C_rec (A3: x_s = sqrt((c + 0.5)^2 - 0.25) with
c = C_rec/M_b,t, r_s = min(x_s, x_ta) r_M). Record anchors (A3 RESULT): x_s 4.26, r_s 1.25 Mpc =
0.215 r_ta canonical and 1.14 Mpc = 0.195 r_ta alt; the record's own cold inside R2 = 0.90 Mpc (median) is
0.261 of C_rec, and inside r_ta it is 0.717 of X M_b(<r_ta) (OTA1; X = 5.41). The profile has three pieces:
the law's own phantom cusp inside r_s (C ∝ r^2 near the centre, ∝ r beyond r_M), a **zero-density annulus**
(r_s, r_ta), and a flat total C_rec at r_ta.

**The five profile conditions (frozen).**

- **R1.** C(r_s) = C_rec: the whole counted-once charge is inside the switch.
- **R2.** dC/dr = 0 on (r_s, r_ta): no cold between the switch and turnaround.
- **R3.** C(r) = the law's own M_b,t Mph(r/r_M) on (0, r_s): the inner branch is the law's phantom.
- **R4.** C(r_ta) = C_rec: the budget is the record's, counted once, no new charge.
- **R5.** dC/dr >= 0 everywhere: no negative charge density.

**The dynamical content (frozen).** R1-R2 are a *transport* requirement, not a shape preference. At z = 0 the
charge that the record's layout has between r_s and r_ta (a fraction 1 - C_rec(<r_s)/C_rec, of order 0.7) must
be inside r_s, at fixed total. Under the record's own lock (FDP1 A1: with the lock rho = -(m/K) S and
S_x = W'(p), the cold's acceleration relative to the baryons is exactly

    a_c - g_b = S_x = -(K/m) rho_x                                                (D1)

for any W, m uniform in space at each instant), an INWARD relative displacement over a region requires
**rho_x > 0** there (cold density rising outward). The record's own layouts and every infall profile run in
A4/A5 have rho_x < 0 outside a core. This sign is the exact obstruction tested below; it is not a fitted
statement.

**Not required (stated so no false requirement is imposed).** No negative density is needed: U's density is
positive inside r_s and zero outside. No two-population mixture is forced by the shape; a single population
with the right transport would do. A mixture is allowed as a candidate (A5's phi split; FDP1 A2's carrier) but
must be named and is judged by the same criterion.

## 2. The realization criterion (frozen thresholds)

A named mechanism of the record's own closed machinery REALIZES the U-shape iff, per cluster and per footing
separately (never pooled), its z = 0 charge profile C_mech(r) satisfies:

- **(a)** C_mech(r_ta) = C_rec to 1e-9 relative (budget counted once);
- **(b)** C_mech(r_s) >= 0.95 C_rec (at least 95% of the charge inside the switch);
- **(c)** C_mech(r_ta) - C_mech(r_s) <= 0.05 C_rec (the annulus holds at most 5%);
- **(d)** |C_mech(r)/U(r) - 1| <= 0.10 at r = 0.4 r_s and r = 0.8 r_s (the inner branch is the law's own to 10%);
- **(e)** C_mech non-decreasing at every measured node (non-negative density);
- **(f)** the row passes (|Z| <= 2 in both h cells at f* 0.034, and reported at f* 0.0615) and all four keys of
  section 3 hold, on that footing.

Only mechanisms in the record's own machinery count: the FDP1 lock/transport class; the A4/A5 accretion
family (Lagrangian cold shells + Gamma = 2 carrier fluid, the record's EdS point-seed history, gas held, no
Lambda); the caustic/formation transport (charge-label map, QW5_CAUSTIC_TRANSPORT, QW5_FORMATION_CONT,
QW5_FORMATION_NORM); the carrier profile (QW5_CARRIER_DYN, QW5_CARRIER_NONHELD, QW5_INNER_MATCH); or a stated
composition of these. A mechanism that inserts a new gate, a new keyed constant or a new parameter is a NEW
ASSUMPTION, is reported as such, and cannot carry the DYNAMICS FOUND word.

**Attainability measure (frozen, for the numeric side).** For a profile C_mech and R in {1.42, 3.0} Mpc,

    alpha(R) = ( C_mech(<R) - C_rec(<R) ) / ( C_U(<R) - C_rec(<R) ).

U-shape needs alpha(1.42) = alpha(3.0) = 1. The record's own runs give measured alphas; a mechanism reaches the
row only if its alpha is at least the alpha_req of section 3.

## 3. The four cluster keys (frozen thresholds, record numbers, and the frontier test)

The four keys U-shape breaks (A3; QW5_GATE_PATHS P_CLUSTER_U row):

| key | threshold (frozen) | base canonical h0672 / h0686 | base alt | U-shape canonical | U-shape alt |
|---|---|---|---|---|---|
| G-MID-b | \|Z\| <= 2 both h | +1.070 / +1.239 | +1.074 / +1.244 | +2.642 / +2.721 | +2.459 / +2.558 |
| G-OUT-all | \|Z\| <= 2 both h | +0.825 / +0.808 | +0.824 / +0.808 | -2.035 / -2.083 | -2.311 / -2.340 |
| X-COP | \|mean\| <= 0.05, rms <= 0.10 | +0.0129 / 0.0750 | +0.0129 / 0.0750 | +0.1918 / 0.2090 | +0.1342 / 0.1561 |
| G-MID-T1 | \|Z\| <= 2 both h | +0.388 / +0.594 | +0.388 / +0.594 | -1.787 / -1.524 | -2.219 / -1.964 |

(Values from A3 `fxg13a3.json`, BASE and S at f* 0.034; thresholds are OTA1/ZN4's: keys pass at an f\* iff
|Z| <= 2 in both h cells; X-COP's line is |mean| <= 0.05 and rms <= 0.10.) A key HOLDS on a footing iff it
passes at f* 0.034 in both h cells on that footing; the key word is FOUR KEYS HOLD or FOUR KEYS BROKEN [list].

**The frontier test (frozen).** The one-parameter transfer family

    C_alpha(r) = (1 - alpha) C_rec(r) + alpha U(r),   alpha in [0, 1]

(C_rec(r) = the chain's own profile; both endpoints are equal at r_ta, so the budget is exact at every alpha)
is graded on the same chain, same cells, both footings. **alpha_req** = the smallest alpha at which G13a's
line passes in both h cells at f* 0.034 (both footings if they differ; report each). **alpha_hold** = the
largest alpha at which all four keys hold on that footing. The frozen key word:

- **FOUR KEYS CANNOT HOLD WITH THE ROW** iff, on at least one footing, alpha_req > alpha_hold (no alpha passes
  both), the frontier numbers printed;
- **FOUR KEYS CAN HOLD AT alpha IN [alpha_req, alpha_hold]** iff alpha_req <= alpha_hold on both footings
  (the keys are then not an obstruction inside this family, and the question moves to whether a mechanism
  reaches that window).

Structural checks to be reported beside the frontier (no thresholds): the annulus (r_s, r_ta) holds zero
density under U, so a key reading the mid band is starved; U's Mph(x) ∝ x envelope lifts lower-mass clusters
more than the M3 tercile (A2's reading); X-COP's graded radii lie inside r_s, so its reading is U's inner
profile (A3's reading).

## 4. Words (frozen, one per sub-question; the lane word is the mechanism word)

- **W-req.** STATEMENT (fixed by section 1), not a verdict.
- **W-mech (the lane word).**
  - **DYNAMICS FOUND** — a named mechanism of the record's own machinery meets (a)-(f) on both footings: row
    passes, four keys hold, profile conditions met, numbers printed.
  - **NO-GO (scoped)** — a named family F is excluded for EVERY member by an exact obstruction, stated as an
    inequality with its hypotheses, and the numeric scans agree (the 144-run scan FALLS SHORT and the
    alpha-frontier excludes the window). The scope must name: the transport class, the lock, m uniform, the
    comoving start, the record's accretion history / held gas, one budget at r_ta, and what is NOT claimed.
  - **OPEN (exact missing ingredient)** — the search finds a mechanism that would produce the layout but one
    named datum or step is missing; the step is stated exactly (no "more work needed").
- **W-keys.** FOUR KEYS CANNOT HOLD WITH THE ROW / FOUR KEYS CAN HOLD AT alpha IN [...] / NOT DECIDED, per
  section 3.
- **W-scan.** FALLS SHORT reproduced (control) or NOT REPRODUCED. No mechanism word may be issued if the
  frozen scan is not reproduced.
- Lane words accepted by the brief: DYNAMICS FOUND (numbers, keys pass) / NO-GO (scoped) / OPEN (exact missing
  ingredient). Claim closure only for the scope actually established.

## 5. Controls (frozen; all must pass before any word)

- **K0.** The chain base reproduces ZN4: G-OUT-M3 +4.408134 / +4.073681 canonical (1e-6) and X-COP
  +0.0129 / 0.0750 (1e-4); alt likewise.
- **K1.** IDENT mode reproduces the base cells exactly (max |dZ| <= 1e-9).
- **K2 (the frozen 144-run scan reproduction).** Recompute A5's frozen verdict from A5's stored run parts
  (2 footings x (5 KiDS + 7 X-COP) x mu in {3, 1, 0.3}/Mpc x phi in {1, 0.5} = 144 runs): the word must be
  **FALLS SHORT** on both footings, the best median lifts +0.096 / -0.065 canonical and +0.090 / -0.068 alt
  to 1e-3, and 0 of 5 KiDS reach in every (mu, phi) cell of every footing. Any stored value must match the
  recomputation.
- **K2b.** Independent rerun of the median KiDS cluster at mu = 3/Mpc, phi = 1, both footings, through A5's
  own `run5` machinery: the lift must reproduce the stored value to 1e-6 relative.
- **K3.** The U-shape chain run reproduces A3's four cells (+0.551 / +0.328; -0.299 / -0.447 at f* 0.034) and
  X-COP (+0.1918 / 0.2090; +0.1342 / 0.1561) to 1e-3.
- **K4.** Total counted once: max over reached clusters |C(r_ta)/C_rec - 1| <= 1e-9; the identity mode
  reproduces the base exactly.
- **K5.** The alpha-family endpoints (alpha = 0, 1) reproduce K0 and K3; the profile is non-decreasing at every
  node for every alpha.
- **K6.** Machinery identity, sympy: with the lock and linear response, S_x = W'(p) = -(K/m) rho_x as a literal
  zero; and the measured sign of the record's own rho_x on (r_s, r_ta): the fraction of nodes with rho_x > 0 is
  reported (an obstruction statement that needs rho_x <= 0 is qualified by this number).
- **K7.** Peak RSS <= 6 GB; no network; one thread per job.

## 6. Twins (each must FAIL on content) and twin-controls (each must pass)

- **T1 — invert U.** The mirrored profile C_twin = 2 C_rec - U has negative density (violates R5/e) and moves
  every key the wrong way. The checker must reject the twin on (e) and its word must differ from the primary.
- **T2 — drop a key.** A key table with G-OUT-all removed must be rejected by the checker (table incomplete:
  four keys required).
- **T3 — force the scan.** A results file that claims TRANSIENT REACHES U-SHAPE while the stored 144 runs give
  0 of 5 reach must be rejected by the checker.
- **Controls (must pass):** C1 the unmutated results pass the same checker; C2 the alpha-frontier recomputed
  from the results matches the printed table; C3 the base/U endpoint reproduction passes.

## 7. By-hand guess written before any number of this lane (disclosure only; used in no word)

**NO-GO (scoped).** U-shape needs f(inner) > 1 (C_rec against the comoving share inside r_s) and an inward
relative acceleration where every record profile falls outward; the 144-run scan delivers at most about +0.10
of the needed +0.44 at 1.42 Mpc; the alpha-frontier is expected disjoint, with alpha_req near 0.6 (G13a's
Z falls about 3.9 per unit alpha) and alpha_hold near 0.2 (X-COP's mean crosses 0.05 first). The four keys
are expected to break exactly as A3 measured. If any of this is wrong, the REPORT says so.

## 8. Files and termination

Deliverables: this file, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, scripts + captured `.out` files,
`QW5_CLUSTER_U_DYN_results.json`, `twins/` (mutants that must fail) and `twins/controls/` (must pass). Scratch
in `_scratch/`, not committed. No absolute repo paths in committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
