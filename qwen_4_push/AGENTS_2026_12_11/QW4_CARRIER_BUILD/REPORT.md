# QW4_CARRIER_BUILD · REPORT

Lane QW4_CARRIER_BUILD, qwen_4_push wave 2026-12-11. Frozen criteria: FROZEN_CRITERIA.md, commit
`fc09dd2e05` (committed alone, before this lane's script existed). Result commit on top of it; pathspec only.
Branch main. Script `scripts/qw4_build.py` (run 0.90 s, peak RSS 63.78 MB, numpy 1.26.4, no network).
Machine-readable numbers: `QW4_CARRIER_BUILD_results.json`; console capture `QW4_CARRIER_BUILD.out`;
machinery control `QW4_MACHINERY_CHECK.out`.

**Question (CLOSURE.md section 1 steps 1–2 + Claude A2).** Build ONE dynamically admissible profile:
choose a carrier-first enclosed profile (zero central mass, nonnegative density, nondecreasing enclosed mass on
the whole radial grid), invert the held split `T = (Y + sqrt(Y^2 + 4 Y u^2))/2` to the apparent profile, test the
endpoint inequality `y = max(1, A^2/(A + 0.64 x^2))`, `B >= (y + sqrt(y^2 + 4 y x^2))/2` against the six static
records at log10 M_b = 10.75, every mass bin and variant, both footings separately, rejecting on any negative shell
including between knots; then test the held equation `rho = rho_0 - (m/K)(Phi - Phi_0)` with its boundary data and
stop the branch with numbers if incompatible.

## 1 · Verdict

**REJECTED** — for dynamical admissibility. **First killer: K7**, at the held-equation flat zone (zero-density
shell, u 33.637 .. 448.499 = 0.30 .. 4.00 x_ta) of the representative cell (canonical c at log10 M_b = 10.75),
with normalised residual **7.1063e-02 against 1e-06**. The kinematically admissible repair exists
(K5 PASS, K6 PASS); the held equation refuses it:

| quantity | measured | threshold | result |
|---|---|---|---|
| normalised held residual, c\|canonical | **7.1063e-02** | <= 1e-06 | FAIL (7.1e4 x over) |
| structural kill width (zero density, phi strictly increasing) | **414.8615 in u** (u 33.637 .. 448.499) | none permitted | kill present |
| grid-convergence guard (drift at 2x nodes) | 3.22e-03 (worst cell 4.309e-03) | <= 1e-06 | FAIL 0/30 |
| checks passed | **8 / 9** | 9/9 for CANDIDATE BUILT | word REJECTED |

The same held test restricted to the fitted support `u <= x` is **1.3588e-01**, i.e. *worse* than on the full grid:
the rejection is a property of the inner profile, not of the outer vacuum (source: results JSON, `K7.cells`).
All 30 cells (six frozen + 24 extension, both footings) are INCOMPATIBLE; the smallest normalised residual of the
30 is 3.4131e-05 (p|alt@bin0, still 34 x over threshold). The fitted slope is positive everywhere
(lambda* in [4.601e-17, 2.342e-06]), so the kill is the residual and the structural flat zone, not a sign.

The kinematic artifact is delivered in full: see section 5. It is **not** a dynamically admissible profile.

## 2 · The six stored static records (K1–K3): all PASS

Source `C = astra_63_push/compensated_results.json` (`rows[key]["static"]`, commit `74fbabafbb`); deficit
recomputation by `deficit(A,B,x)` of scripts/qw4_build.py. Hypothesis set: point-baryon split, the six records at
log10 M_b = 10.75, z = 0.3, snapped to the RGK1 LMG node of 10.75 (exact: LMG[75] = 10.75).

| record | x_ta | original A, B | T A, B (fit) | stored carrier at 0.8x, at x | computed deficit | stored | \|diff\| |
|---|---|---|---|---|---|---|---|
| c\|canonical | 112.124742 | 54.965830, 60.486124 | 114.451953, 119.972247 | +0.605201, +0.134054 | 22.890769 | 22.891 | 2.3e-04 |
| c\|alt | 123.272717 | 55.069229, 60.502850 | 114.572079, 120.005700 | +0.334005, **-0.059728** | 23.041769 | 23.042 | 2.3e-04 |
| m\|canonical | 112.124742 | 55.020274, 60.486124 | 114.506398, 119.972247 | +0.606718, +0.134054 | 22.958633 | 22.959 | 3.7e-04 |
| m\|alt | 123.272717 | 55.108639, 60.502850 | 114.611489, 120.005700 | +0.334917, -0.059728 | 23.090917 | 23.091 | 8.3e-05 |
| p\|canonical | 112.124742 | 54.908485, 60.486124 | 114.394609, 119.972247 | +0.603604, +0.134054 | 22.819290 | 22.819 | 2.9e-04 |
| p\|alt | 123.272717 | 55.030506, 60.502850 | 114.533356, 120.005700 | +0.333108, -0.059728 | 22.993479 | 22.993 | 4.8e-04 |

- **K1 PASS.** Worst |computed − stored deficit| = **4.79e-04**, threshold 1e-3 (stored values are 3-decimal
  quotes). All six footings kept separate; no pooling.
- **K2 PASS.** Split identity `T^2/(T+u^2) - 1` vs stored carrier, both nodes of all six records: worst node
  error **0.00e+00** (bit-identical), threshold 1e-12.
- **K3 PASS.** Supply.lean box hypotheses on all six records: `original[0] >= 48` (54.908485 min),
  `0 <= original[1]-original[0] <= 6` (5.466294 max), `x_ta >= 112` (112.124742 min), `114 <= T[0] <= 121`
  (114.394609 .. 114.572079), `0 <= T[1] <= 121` (119.972247 .. 120.005700).

**The obstruction reproduces exactly.** The stored implied carriers decrease between 0.8 and 1 turnaround:
canonical c **+0.605201 → +0.134054**, alt c **+0.334005 → −0.059728**, and the other four also decrease
(m: +0.606718 → +0.134054, +0.334917 → −0.059728; p: +0.603604 → +0.134054, +0.333108 → −0.059728). These are
the numbers of `astra_63_push/ONE_SHOT.md` ("0.605 to 0.134", "0.334 to −0.060") and the antecedent of
`Astra63.all_inner_amplitudes` (`astra_63_push/Supply.lean`, commit `74fbabafbb`). This lane measures them; it
does not re-derive the theorem (K9a is the numerical bite of it).

## 3 · Checks K1–K9

Every row states the measured value and the threshold separately. Sources: `R = QW4_CARRIER_BUILD_results.json`.

| check | verdict | measured | threshold | note |
|---|---|---|---|---|
| K1 deficit reproduction | **PASS** | 4.79e-04 | 1e-03 | six records, section 2 |
| K2 split identity | **PASS** | 0.00e+00 | 1e-12 | six records, both nodes |
| K3 Supply box hypotheses | **PASS** | 6/6 records true | all true | section 2 |
| K4 extension table | **PASS** | 24/24 cells evaluated | 0 unevaluable | descriptive only; 9/24 outside `x>=112` (D7) |
| K5 admissibility of repair, 30 cells | **PASS** | C(first) 2.220e-16; rho_min 0.0; reint err 1.39e-17 | 1e-12; -1e-15; 1e-12 | dense scan, between knots included |
| K6 endpoint inequality of repair, 30 cells | **PASS** | min margin −2.842e-14 | >= −1e-9 | 10/30 exactly saturated (margin 0) |
| K7 held test, 30 cells | **FAIL** | 7.1063e-02 (representative) | <= 1e-06 | structural kill + grid guard (section 6) |
| K8 planted negative shell | **PASS** (caught) | rho_min −1.087e-05 at cell 513 | < −1e-15 | planted at cell 513, detected at 513 |
| K9a common amplitude (24 plantings) | **PASS** | min deficit 23.552283 | > 0 | all 24 stay strictly positive |
| K9b outer-only cure (6 records) | **PASS** | cure resid <= 2.84e-14 | <= 1e-9 | cure = deficit; sign sensitivity confirmed |
| twin (positive control) | **PASS** | 2.4859e-12 | <= 1e-09 | lambda* 1.0000000000 vs 1 (section 8) |

Lane word rule (frozen): CANDIDATE BUILT iff K1–K6, K8, K9 pass AND K7 is COMPATIBLE on the representative cell.
K7 is INCOMPATIBLE ⇒ **REJECTED**. `n_pass = 8`, `n_total = 9`.

## 4 · K4 extension table (24 cells, descriptive)

4 mass bins × 3 variants × 2 footings. Requested bin midpoint log10 M_b → snapped LMG node (printed in the JSON:
10.2386→10.25, 10.6619→10.65, 10.9542→10.95, 11.1808→11.20). Footings never pooled.

| bin | footing | x_ta (c, m, p) | X | A (c, m, p) | B | unrepaired deficit (c, m, p) |
|---|---|---|---|---|---|---|
| 0 (10.25) | canonical | 135.842, 135.842, 135.842 | 59.486124 | 114.7160, 114.7445, 114.6920 | 119.9722 | 23.2842, 23.3197, 23.2543 |
| 0 (10.25) | alt | 149.348, 149.348, 149.348 | 59.502850 | 114.8531, 114.8636, 114.8515 | 120.0057 | 29.8434, 29.8434, 29.8434 |
| 1 (10.65) | canonical | 116.511 | 59.486124 | 114.5028, 114.5525, 114.4515 | 119.9722 | 22.9689, 23.0309, 22.9051 |
| 1 (10.65) | alt | 128.095 | 59.502850 | 114.6260, 114.6602, 114.5941 | 120.0057 | 23.1214, 23.1640, 23.0816 |
| 2 (10.95) | canonical | 103.841 | 59.486124 | 114.3530, 114.4163, 114.2842 | 119.9722 | 22.7343, 22.8132, 22.6485 |
| 2 (10.95) | alt | 114.165 | 59.502850 | 114.4671, 114.5165, 114.4156 | 120.0057 | 22.8833, 22.9448, 22.8191 |
| 3 (11.20) | canonical | 94.341 | 59.486124 | 102.3366, 102.4100, 102.2546 | 108.0750 | 19.6182, 19.7095, 19.5161 |
| 3 (11.20) | alt | 103.721 | 59.502850 | 102.4406, 102.5011, 102.3745 | 108.1051 | 19.7566, 19.8320, 19.6743 |

Measured on the grid: `mode = 1` at every snapped node, and `X` is constant along the mass axis
(59.486124 canonical, 59.502850 alt) — so the bins differ only through `x_ta` and the weight row.
`y`, `R` and the per-cell box truth values are in the JSON. **9 of 24 cells violate `x_ta >= 112`**
(canonical bin 2: 103.841; all six bin-3 cells: 94.341 / 103.721) and therefore lie outside the Supply.lean
hypothesis set; K4's frozen rule fails only if a cell cannot be evaluated, and none failed (D7).

## 5 · The candidate profile (kinematic artifact, delivered in full)

Frozen construction: `C_fit(u) = T_fit^2/(T_fit+u^2) - 1` with
`T_fit(u) = 1 + M3(node,u) + (per-shell compensation)` (the record's five shells, DEPARTURES D2);
`C_rep(u) = running maximum of max(C_fit, 0)` on the dense grid
(4001 uniform nodes + feature radii {0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.0}·x + endpoints);
cell density `rho_i = 3(C_{i+1}-C_i)/(4 pi (u_{i+1}^3-u_i^3))`, uniform per cell.

Representative cell **c|canonical**, x_ta = 112.1247 (units M_b and r_M; source R `profiles.c|canonical`):

| u/x | u | T_fit | C_fit | C_rep | rho in cell below u |
|---|---|---|---|---|---|
| 1e-06 | 0.000112 | 1.0000 | +0.000000 | +0.000000 | 0.0 |
| 0.12 | 13.455 | 15.3801 | +0.204323 | +0.204323 | +3.791e-06 |
| 0.20 | 22.425 | 36.1054 | +1.418623 | +1.418623 | +2.711e-05 |
| 0.30 | 33.637 | 56.1567 | +1.655347 | +1.655347 | +3.292e-06 |
| 0.42 | 47.092 | 75.4273 | +1.481018 | +1.655347 | 0.0 |
| 0.60 | 67.275 | 83.7083 | +0.520103 | +1.655347 | 0.0 |
| 0.80 | 89.700 | 114.4520 | +0.605201 | +1.655347 | 0.0 |
| 1.00 | 112.125 | 119.9722 | +0.134054 | +1.655347 | 0.0 |
| 4.00 | 448.387 | 119.9722 | −0.928452 | +1.655347 | 0.0 |

Shape: the implied fitted carrier rises from 0 (regular core, C(first node) = 2.22e-16) to its maximum
**C_rep = 1.655347** at u ≈ 0.30 x_ta and is flat thereafter — the running maximum freezes it. Consequences
measured on this cell: `rho_max = 9.322e-05` M_b/r_M^3, **3798 of 4007 cell densities are exactly zero**,
carrier support `u <= 0.3000 x_ta`. All 30 cells are the same kind of object (C_rep max 0.0 .. 1.681016,
rho_max 2.27e-15 .. 4.216e-04, support 0.026x .. 0.80x; p|alt@bin0 collapses to C_rep ≡ 0).

**K5, all 30 cells: PASS.** C(first node) max 2.220e-16 vs 1e-12; rho_min 0.0 vs −1e-15 (the running maximum
makes every dC >= 0, so no negative shell anywhere in the 4007-cell dense scan, between knots included);
nodal reintegration error max 1.39e-17 vs 1e-12. The first-ten-cells density rule holds in 30/30 (descriptive).

**K6, all 30 cells: PASS.** The repaired apparent mass at x exceeds the required `R(y,x)` with the UNREPAIRED
inner node A held fixed. Min margin −2.842e-14 (vs −1e-9), max +44.4795; 10/30 exactly saturated (margin 0).
Frozen six: margins +41.1794, +43.0309, +42.0054, +43.6323, +40.3092, +42.4398 — large overshoot, not minimal:
the running maximum is attained at u ≈ 0.30x, where the same enclosed C buys far more apparent T than at x.
`dT(x)` = +64.0701, +66.0726, +64.9641, +66.7233, +63.1284, +65.4333; `max_u dT` = +612.1962, +620.9183,
+615.7331, +623.4972, +608.4701, +618.3841. Target fidelity is **not** gated here (regrade is a named open step).

## 6 · K7 — the held equation refuses the repair (the kill)

Test (frozen): with `Y = 1 + C_rep` solve `phi(u) = -int_u^U Y/v^2 dv` per cell (exact cubic-in-v^3
antiderivative, gauge phi(U) = 0), fit `rho = rho_0 - lambda phi` by least squares over all cells, zeros included;
normalised residual = RMS(resid)/(max rho − min rho); COMPATIBLE iff residual <= 1e-6 and lambda > 0.
Representative cell: **canonical c at log10 M_b = 10.75**.

| quantity | measured | threshold |
|---|---|---|
| normalised residual, representative | **7.1063e-02** | <= 1e-06 |
| lambda* (fitted) | +1.353e-06 | > 0 |
| phi strictly increasing | true (Y = 1+C_rep >= 1) | required |
| widest structural kill | **width 414.8615 in u**, u 33.637 .. 448.499 (0.30x .. 4.00x) | none permitted |
| phi rise over the kill span | 0.0730 | — |
| rho_max on the kill span | 0.0 | — |
| residual RMS on the kill span | 1.095e-06 | — |
| same test restricted to u <= x | **1.3588e-01** (lambda* 4.419e-07) | <= 1e-06 |
| grid-convergence guard at 2x nodes | drift 3.22e-03 (0/30 pass; worst 4.309e-03) | <= 1e-06 |

All 30 cells fail: normalised residual 3.4131e-05 .. 1.0534e-01; inner restriction 6.8116e-05 .. 2.0112e-01;
structural kills in 30/30 (widest span 301.892 .. 597.393 in u). K7 verdict: **INCOMPATIBLE** on the
representative cell and on every other cell ⇒ the held branch is **STOPPED** with these numbers. This is a
permitted frozen outcome, not a lane failure; it fixes the lane word at REJECTED for dynamical admissibility.

Why it is structural, not numerical. In the held class with lambda > 0 and phi < 0 (phi(U) = 0), the relation
`rho = rho_0 + lambda|phi|` makes rho a strictly increasing function of radius measured inward: **rho > 0 at every
radius**, with rho = 0 possible only at phi = 0. Any profile with a vacuum stretch therefore fails, and the
running-max repair is vacuum over 3798/4007 cells. This is the same obstruction as FDP1 A2's `flat_zone_negative`
(`closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md`, commit `35a2a6c817`): a flat cold zone (dC/dr = 0)
forces a negative carrier density in the held class for any baryon profile and any a0. Here the flat zone is not a
data accident — it is produced by the nonnegativity/monotonicity repair itself.

**Structural note (lane derivation, reported, not gated).** For a regular held solution with a unit point baryon,
`(u^2 phi')' = 1 + C` and `phi = (rho_0 - rho)/lambda` give `C = -(2u rho' + u^2 rho'')/lambda - 1`; the held ODE
`2u rho' + u^2 rho'' = -4 pi lambda u^2 rho` then gives `C(u) = 4 pi u^2 rho(u) - 1`, so **C(0+) = −1 M_b**.
Numerical demo on the exact twin family (k = sqrt(4 pi), alpha = 0.3): C = −0.999623 (u = 1e-2), −0.999996
(u = 1e-3), −1.000000 (u = 1e-4). A regular core, a nonnegative carrier and the held equation with a point baryon
are mutually exclusive; this is the class-level reason the six-record fit cannot be realized as a held carrier
with zero central mass, independent of the running-max repair.

## 7 · Mutants (K8, K9)

**K8 planted negative shell — must be caught, caught.** One interior increment `−0.05` (carrier-mass units) is
planted in the cell between 0.42x and 0.60x of the canonical-c repair; the K5 scan must name the exact cell.
The planted cell index is **513**; the scan reports `rho_min = −1.087e-05` at **cell 513** vs the floor −1e-15.
Detection is exact; a missed plant would have failed the lane.

**K9a common amplitude (numerical bite of `Astra63.all_inner_amplitudes`) — must stay > 0, all 24 do.**
Amplitude m added to BOTH stored nodes, m ∈ {X/20, X/10, X/4, X}, X = 59.486124 (canonical) / 59.502850 (alt):

| record | X/20 | X/10 | X/4 | X |
|---|---|---|---|---|
| c\|canonical | 23.623757 | 24.356476 | 26.553027 | 37.499723 |
| c\|alt | 23.776765 | 24.511539 | 26.714521 | 37.699440 |
| m\|canonical | 23.691616 | 24.424330 | 26.620866 | 37.567489 |
| m\|alt | 23.825910 | 24.560680 | 26.763654 | 37.748529 |
| p\|canonical | 23.552283 | 24.285008 | 26.481574 | 37.428347 |
| p\|alt | 23.728478 | 24.463254 | 26.666245 | 37.651207 |

Every deficit stays strictly positive (min 23.552283). No common inner addition cures the endpoint inequality.

**K9b outer-only cure (sign sensitivity) — must cross zero, it does.** Adding mass at the outer node only is
equivalent to raising C(x); bisection in [0, 2X] finds the cure amplitude with final residual <= 1e-9 in all six
records: cure = 22.890768898 / 23.041769244 / 22.958632702 / 23.090916946 / 22.819290060 / 22.993478636,
final |residual| <= 2.84e-14. The cure amplitude equals the deficit at zero (22.819290 .. 23.091) to 1e-6 — the
test is not vacuously always-FAIL; a positive outer-only deposit does satisfy the two-radius inequality while a
common one cannot.

## 8 · Positive-control twin (must pass, passes)

Frozen numbers used where they are consistent: lambda = 1, A = −0.3, U = 0.8, k = sqrt(4 pi lambda) = 3.544908
(kU = 2.8359 < pi, rho >= 0); exact regular family `rho = 0.3 sin(k u)/(k u)` sampled at cell midnodes, baryon
dropped, machinery identical to K7; the inner grid node carries its exact enclosed mass (D4). Frozen "rho0 = 1"
is not a solution of the coupled system with this gauge (D1); the exact offset is measured instead.

| quantity | measured | requirement |
|---|---|---|
| normalised residual | **2.4859e-12** | <= 1e-09 |
| residual at half resolution | 9.9332e-12 | — |
| convergence ratio (expected 4 for du^2) | 3.9958 | >= 3 |
| lambda* fitted vs exact | 1.0000000000489 vs 1.0 (rel 4.9e-11) | <= 1e-06 rel |
| rho_0 fitted vs exact | 0.031833921916 vs 0.031833921918 | <= 3e-07 abs |
| phi machinery vs analytic at midpoints | 1.1840e-11 | — |
| phi strictly increasing / structural kill | true / none | required |

The control passes, so the K7 machinery is valid; the K7 failures are content, not method.
Machinery control `QW4_MACHINERY_CHECK.out`: exact cubic field 2.220e-16; cubic-in-v^3 field vs per-cell Simpson
5.329e-14 (threshold 1e-12); the two pre-fix defects are caught as mutants (lambda* 0.565 / 1.045, residuals
1.492e-02 / 2.143e-01) — see DEPARTURES D3.

## 9 · S1 — literal reading of the frozen compensation formula (documented, D2)

If `T_fit(u) = 1 + M3 + w_bin_sum*X` is read with `w_bin_sum` as a u-independent addend, then
`C_fit(0+) = w_bin_sum*X` exactly and K5's regular-core test fails in **30/30** cells:
C(first node) = **59.486124** (canonical, rows with sum 1.0) / **59.502850** (alt), and **47.588899** /
**47.602280** for the 0.8-sum row, against the frozen floor 1e-12. Under that reading the word is
REJECTED at **K5** with those numbers: the fit's additive compensation is a central point mass, not a regular
core. The primary run uses the record's actual five-shell layout (`astra_63_push/ONE_SHOT.md` line 25:
increments in tenths of X, uniform in volume between 0.12/0.20/0.30/0.42/0.60/0.80·x_ta, totals 1, 1, 1, 0.8),
which reproduces the frozen node formula at 0.8x and x exactly. Both readings give REJECTED; only the killer
differs (K7 primary, K5 literal). No threshold and no failure rule was changed.

## 10 · Hypothesis set, scope, and what is not claimed

Hypotheses actually used: the point-baryon split of FDP1 A2 with a unit baryon at the centre; apparent total
masses at 0.8 and 1.0 x_ta from the six stored records and the RGK1 grid nodes; compensation per the record's
shell table with the record's donor debit **excluded** (frozen hypothesis set, `certify.py static`: "The debit
starts at 1" — the debit lies in [1, 3.5]x_ta and would only add a negative-density shell, D9); running-maximum
repair as frozen; a uniform cell density between knots on a 4007-node grid; both footings reported separately
(canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2), never pooled.

Not claimed: any adoption or gate word; any change to the six W1 CENTRAL scores (regrade is a named open step);
G0b flux balance; spatial donor allocation; any Lean certificate (none is warranted here beyond what Supply.lean
and FDP1A2.lean already certify); any statement about extended-source baryon profiles (no committed profile
exists at these nodes, D6). **Other radial shapes and any nonstatic theory are not excluded** by this lane — the
no-go is for the held static class under the tested split and the frozen repair rule.

## 11 · Open steps (named for the next wave)

1. **G0b moving-R3 flux balance** (CLOSURE.md step 3): `dQ/dt = 4 pi R3^2 (N dR3/dt − J_r)` plus derived sources,
   corrected flux sign, phantom counted once, every gain matched to a donor debit. Untouched here.
2. **Spatial donor allocation and overlap budgets** (CLOSURE.md step 4), including the 91–93 % summed-volume warning.
3. **Regrade the six W1 CENTRAL scores** for any candidate — not for this artifact, which fails K7; a different
   carrier construction is needed first.
4. **Extended-source baryon profile** at these nodes: the CLOSURE prescription ("use the actual baryon profile for
   extended sources") is not evaluable from the committed record.
5. **A non-held or non-point-baryon carrier class**: the held class is excluded here twice (structural note
   C(0+) = −1; FDP1 A2 flat zones forced negative). A dynamical alternative must specify velocity, stress, charge
   current and boundary conditions (CLOSURE step 2 second clause), with FDP1 A1's free-fall restriction.
6. **Smooth repair class**: the frozen running-maximum repair is discontinuous and its held residual does not
   converge (guard 0/30). A smoothness-restricted, still-monotone majorant is the natural next object; the frozen
   criteria did not permit substituting one here.
7. **Boundary data**: the held test used phi(U) = 0 at U = 4 x_ta with rho_0 fitted. A physical outer boundary
   condition (matching to the cosmic mean) is not in this lane and would change the affine fit.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
