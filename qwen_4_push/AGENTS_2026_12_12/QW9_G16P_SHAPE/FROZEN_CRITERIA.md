# QW9_G16P_SHAPE · FROZEN CRITERIA (committed alone, before any script, number, result JSON or output exists in this folder)

Lane QW9_G16P_SHAPE, qwen_4_push wave 2026-12-12. Committed alone first. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.360324825027975e-11 m/s^2, alt a0 = 1.1312035414413022e-10 m/s^2, reported separately everywhere.
No network. No fabricated numbers; an honest negative is a deliverable.

## 1. The question

PRX1 §7 (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`, c80879dc2c) leaves the G16 row
NOT DECIDED and names option **G16-P**: "allow PASSES only once **an equation of the record fixes the round shape**
and that one shape is graded blind on D16."

QW7D_G16_SHAPE (`qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/REPORT.md`, d53cca508a) returned **G16-OPEN**: the
carrier's own sector fixes no unique round shape, and it named the free structures (section 2 below). It also printed
the G16-P one-equation statement and showed it is not an equation of the record.

QW6_G16_AXI2D (`qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/REPORT.md`, 49108971f7) built the record's only
**zero-new-parameter 2D prediction** of the dark component on the Milky Way — its model **M1**, the record carrier's
linearized response to the exact AQUAL phantom at MKV1's `mu = 198/Mpc` — and graded it: **FAIL** (q_rho 0.6682 /
0.6640 against the kill `q_rho < 0.70`; G12 regresses, V_c(R0) 196.5 / 199.1 against the LFL1 bands; A* 1.1904 /
1.0974, canonical 3.8 sigma). M1's construction is QW6's modelling step (QW6 DEPARTURES D1).

This lane asks the question G16-P's clause turns on, and nothing else:

> Does **one stated theory condition** collapse the four free structures left by QW7D, so that a unique shape exists?
> If it does, does that one shape **pass the frozen G16-P row on both footings**? If it does not, what is the exact
> obstruction, with its numbers?

Not in scope: D16's data (absent from the repository; the DPS1 values remain outside it), the pulsar rows, any
re-grade of G16/PSR1/DPS1/RKZ2/RKZ3, any change to `F[C,Q]`, `THEORY.md`, the sheet or the tally, any gate word.

## 2. The four free structures, frozen as found (read-only)

- **F1 — the enclosed clock charge `Q(x)`.** THEORY.md's `F[C,Q]` is minimised **at fixed Q**
  (`astra_63_push/THEORY.md`, fbb4b0d5be); QW5_CARRIER_STATIONARY's scope (`29de2a82b8`) states the `Q` slot is "a
  data input the record does not supply"; QW7D U2 exhibits two profiles at `T = 2, 3`, both `q_rho = 1`, different
  normalisation. The carrier profile is Q's.
- **F2 — the 3D extension (off-plane continuation).** QW7D U3: `(N5)` is the `s`-derivative of a radial flux, not a
  3D divergence; the volumetric lift differs from it by exactly `2 C_s/(eta^2 s^3)`, and the exact 3D flux whose
  spherical reduction is `(N5)` is the nonlocal radial integral `F_s = -(1/s^2) int_0^s s'^2 W'(p) ds'`. The off-plane
  continuation is therefore a choice.
- **F3 — the direction of `g` (the completion).** QW7D U4: both law forms are algebraic **magnitude** relations; the
  law fixes `|g|` and says nothing about its direction. Each form implies exactly one AQUAL interpolation in spherical
  symmetry (`LC -> mu = x/(1+x)`, `LQ -> mu = (sqrt(1+4x^2)-1)/(2x)`), and `nu(|g_N|) g_N` is not a gradient for a
  disc potential (`curl_z = -1.325e-2 (km/s)^2/kpc^2` at the Sun's radius and `z = 1.1 kpc`).
- **F4 — the law form itself (`LC` vs `LQ`).** Both forms are on the record and QW7D grades them separately, never
  mixed: **LC** (the card/canonical form, the one PSR1's solver evaluates) `g^2/(a0+g) = g_N`; **LQ** (the brief's
  line) `g^2 - g_N^2 = a0 g_N` (QW7D FROZEN §2a). The two imply different `mu(x)` and different shapes; the fork is
  named as break K4 in the record's synthesis (`QW8_SYNTHESIS/SYNTHESIS.md`, K4). QW7D's REPORT §1 names F1-F3 as its
  three free functions; F4 is the separate two-branch fork its FROZEN §2a grades and this lane counts as the fourth
  structure, because a shape cannot be called unique while the form that produces it is undecided. DEPARTURES D1
  records this reading.

The two footings are **not** a free structure: they are the record's two a0 readings, and every number below is
computed and read per footing, never pooled.

## 3. The registered conditions (frozen; the only ones this lane grades)

A "condition" here is one stated sentence that fixes the construction of the dark component's density. This lane
registers exactly three. No further condition is graded; a fourth is a new wave, not this one.

**R1 = C-M1 — the record's zero-new-parameter 2D prediction.** The dark component is the linear response of the
record carrier's mass term to the exact AQUAL phantom:

    (-lap + mu^2) rho_c = mu^2 rho_ph,       mu = 198/Mpc = 0.198 kpc^-1   (MKV1, 4db2d43d33)
    rho_ph = lap(Phi_AQUAL - Phi_N) / (4 pi G),   mu_law(x) = x/(1+x)    (LC's interpolation, PSR1's solver)
    total field = baryon Newton field + Newton field of rho_c

on PSR1's frozen finite-volume `(R, z >= 0)` grid at level f = 2.0 (`closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py`,
ee61cf9023), with Neumann symmetry at `R = 0` and `z = 0`, Dirichlet outer faces at about 3000 kpc, and the census
`mcm` (McMillan 2017). Zero new parameters: `mu` is MKV1's benchmark, `mu_law` is LC's own interpolation.

**R2 = C-SPH-LC — the round continuation, LC.** The dark component is a function of `s = sqrt(R^2 + z^2)` alone with
enclosed mass

    M_c(s) = (nu_LC(G M_b(s)/s^2) - 1) * M_b(s),     rho_c = M_c(s) / (4 pi s^2)

where `M_b(s)` is the census's spherical enclosed baryon mass and `nu_LC = g/g_N` from LC. Total field = baryon
Newton field + Newton field of the spherical `rho_c`.

**R3 = C-SPH-LQ — the round continuation, LQ.** R2 with `nu_LQ` from `g^2 - g_N^2 = a0 g_N`.

R2 and R3 are the record's own round reading (the "spherical continuation"; QW7D §3 S3, RKZ2's round construction),
each with the law form named. They are separate conditions because the law form is F4: naming one branch is exactly
what a condition must do to collapse F4, and the two branches are then both graded.

## 4. The frozen row and its thresholds (from QW6/QW7D; comparators, not adopted)

Per footing, each shape reported separately, never pooled:

- **q_rho** (QW6's frozen proxy): `rho_c(R=0, z=R_sun)/rho_c(R=R_sun, z=0)`, `R_sun = 8.122 kpc`, evaluated at the
  first unmasked grid cells (R = 0.15, z = 0.018 kpc). **PASS band [0.80, 1.00]; kill `q_rho < 0.70`.** Comparators:
  exact field 0.0762 / 0.0741; round halo 1.0000 (QW6 C4).
- **K_z** at `(R0, 1.1 kpc)/(2 pi G)` in Msun/pc^2 against `66.4 +- 2.2` (Bovy & Rix 2013 Table 3,
  `real_research/data/mw_kz11_bovyrix2013_table3.tsv`, f33d4e86a9); 43-row chi2 with E1 and E2 printed beside.
  **PASS iff |d| <= 2.0 errors.**
- **V_c** at R0 / 20 / 30 / 40 / 50 / 60 kpc, `V_c^2 = R |g_R(R,0)|`, against the LFL1 form-B bands of that footing
  (canonical 217.6-234.7 / 193.9-204.8 / 184.7-193.8 / 179.4-188.0 / 176.1-184.5 / 173.9-182.1; alt 222.9-240.0 /
  200.9-212.0 / 192.1-201.5 / 187.0-195.9 / 183.8-192.4 / 181.6-190.1 km/s; `closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md`,
  8085f60556). **G12 fires iff `V_c(R0)` leaves the band by more than 5 km/s.**
- **A\\*** from the DESI DR2 III one-amplitude fit (`closure_2026_11_11/DW1_desi_dr2_mw_mass/dw1_results.json`,
  21748e1d74) against `1.325 +- 0.035` (canonical) / `1.145 +- 0.033` (alt); **fires iff outside 2 sigma.** Beside:
  `M(<80 kpc)` against `6.36 +- 0.50 e11` (2 sigma line) and the one-amplitude profile chi2/dof against 2x the
  record's `0.258 / 0.217`.
- Six gates in total per shape per footing: **G1** q_rho, **G2** K_z, **G3** V_c(R0), **G4** A*, **G5** M(<80),
  **G6** chi2/dof. A shape PASSES only if all six pass.

The row is the record's G16-P comparator row (QW6 FROZEN §3; QW7D FROZEN §4), not a gate word: G16's own word stays
NOT DECIDED for want of D16.

## 5. The collapse bookkeeping and the exact derivations to be certified

**Collapse, defined:** a condition C **collapses** `Fi` iff C fixes `Fi` with **no residual branch inside C's own
construction**. Two statuses are recorded beside each collapse:

- **RECORD-ANCHORED** — the fixture is a named object of the record (an equation, a theorem, a counted number).
- **READING** — the fixture replaces a record object with a model (QW6's DEPARTURES D1 linearization; the algebraic
  enclosed excess that bypasses the carrier EL).

The provenance is not a formality: G16-P's clause is "**an equation of the record** fixes the round shape". A
condition that collapses all four by a READING satisfies the uniqueness clause but not G16-P's provenance clause,
and the lane must say so.

**Exact derivations (sympy literal zeros; `scripts/qw9_sym.py`):**

- **U1 — R1's operator is a positive low-pass with a unique solution.** In Fourier space its gain is
  `mu^2/(k^2+mu^2)`, in `(0, 1]` for every real k: it preserves the sign and never amplifies a mode. Its Green's
  function is `mu^2 e^{-mu r}/(4 pi r)`, whose total integral over R^3 is exactly **1** (mass-preserving in infinite
  space). On the frozen Dirichlet/Neumann class the bilinear form is `int |grad u|^2 + mu^2 int u^2 > 0` for every
  nonzero admissible u, so the discrete operator `mu^2 V - A` is symmetric positive definite and the shape is unique.
- **U2 — R2/R3 are round by construction, not by tuning.** The frozen proxy samples `(0, R_sun)` and `(R_sun, 0)`;
  both points have `s = R_sun` exactly, and an `s`-only density takes the same value at both, so `q_rho = 1`
  identically for every `M_c(s)`, every law form and every footing.
- **U3 — the two law forms are different completions (F4 is a real fork).** `LC` implies `mu = x/(1+x)` and `LQ`
  implies `mu = (sqrt(1+4x^2)-1)/(2x)` exactly; AQUAL with `mu = x/(1+x)` against the LQ law leaves the residual
  `x^3/(1+x)^2`, nonzero for every `x > 0`.
- **U4 — the law form changes the round shape at every s.** `M_c^{LC}(s)` and `M_c^{LQ}(s)` differ identically
  (their difference is `M_b(s) (nu_LC - nu_LQ)`), so the unique round shape is not fixed until the form is chosen.

## 6. Decision rule and the words (frozen)

- **SHAPE-PASS** iff at least one registered condition R (i) collapses **all four** of F1-F4 with no residual branch,
  (ii) has a **unique** shape on the frozen grid (U1's certificate for R1; U2's for R2/R3), and (iii) that shape
  passes **all six gates on both footings**. Then the condition, the shape, its numbers and the provenance of each
  collapse are printed, and the word is SHAPE-PASS (a comparator-row pass; D16 remains the row's own decider).
- **G16-OPEN** otherwise, with the exact obstruction: per condition, (a) which `Fi` is not collapsed, or is collapsed
  only by a READING (named), and (b) which gate fires and by how much, per footing.
- Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED /
  STATEMENT FALSE, plus the two lane words SHAPE-PASS / G16-OPEN. A negative result is a deliverable.
- **Pre-registered expectation, stated before any computation:** from QW6's committed M1 numbers (q_rho 0.6682 /
  0.6640 against the kill 0.70), R1 is expected to be a unique shape that fires G1; the lane therefore expects
  **G16-OPEN**. A SHAPE-PASS requires the recomputation to overturn those committed numbers, which this lane does not
  expect. This expectation is recorded here so that the word cannot be moved after the numbers appear.

## 7. Controls (all must PASS before any word) and twins (all must FAIL on content)

**Controls.**

- **K1** law off (`a0 -> 0`): R1's phantom density and its response vanish; max `|rho_ph|` and max `|rho_c|` must be
  `<= 1e-6` of the live scales.
- **K2** the R1 solve's own residual: `||D rho_c - mu^2 V rho_ph|| / ||mu^2 V rho_ph|| <= 1e-10`.
- **K3** R1 reproduces QW6's committed M1 numbers (`q_rho` 0.6682 / 0.6640; `K_z` 68.68 / 69.63) within 2 %.
- **K4** the direct AQUAL solve (S1, the record's exact field) reproduces the record's printed CFG514 `K_z` 90.0 /
  94.8 (`campaign_fresh_gravity/CFG514_directional_milky_way`, 68494b0bf4) and QW6's recomputation 92.39 / 96.98
  within 2 %.
- **K5** grid ladder f = 1.5 vs 2.0 for R1: `q_rho`, `K_z(R0,1.1)`, `V_c(R0)` change <= 2 %.
- **K6** footing tag: the canonical and alt R1 runs differ (`|dq_rho| > 1e-6`) and the a0 tags print separately.
- **K7** the round construction: R2/R3's analytic `q_rho = 1` and quadrupole 0; grid-sampled values printed beside.
- **K8** R2/R3 reproduce QW7D's S3-SPH numbers within 2 % (LC: `K_z` 71.06 / 72.39; LQ: 67.99 / 69.05; `V_c(R0)`
  203.2 / 207.4; `A*` 1.2611 / 1.1555).

**Twins (each must fail its frozen check; each has a control that runs the same code with the mutation undone and
PASSES).**

- **T1 — drop the mass term** (`mu -> 0`): R1 degenerates to the exact phantom. Must fail the content check
  `q_rho(R1) > 0.30` (the carrier's smoothing must be present).
- **T2 — swap footings**: R1 with the alt a0 labelled canonical. Must fail the a0-tag check.
- **T3 — flatten to spherical**: R1's phantom replaced by its spherical average before smoothing. Must fail the
  source-quadrupole content check (base >= 0.5, twin <= 0.10).
- **T4 — law-form blind**: R3's (LQ) shape labelled LC. Must fail the shape-identity check (the shape labelled LC must
  lie within 2 % of the LC target `K_z` 71.06; the LQ shape gives 67.99, 4.3 % away).

## 8. Scope, non-claims, files

**IN:** the collapse bookkeeping F1-F4; the three registered conditions R1/R2/R3; the exact derivations U1-U4; the
frozen row (q_rho, K_z, V_c, A*, M(<80), chi2/dof); the controls K1-K8; the twins T1-T4; both footings separately.

**OUT:** D16 data; the pulsar rows; any change to `F[C,Q]` / `THEORY.md` / the sheet / the tally; any gate word;
non-axisymmetric effects; dark-matter particles; pooled footings; any claim that R1/R2/R3 is an equation of the
record rather than a stated condition; any claim that `A*` here is DW1's own `A*(profile)` quantity.

**Files:** this file; `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`; `scripts/qw9_common.py`, `scripts/qw9_sym.py`,
`scripts/qw9_run.py`, `scripts/qw9_twins.py`; `QW9_G16P_SHAPE_RUN.out`; `QW9_G16P_SHAPE_results.json`;
`QW9_G16P_SHAPE_TWINS.out`; `QW9_G16P_SHAPE_twins.json`; `twins/` and `controls/`. `_scratch/` untracked, not
committed. No absolute repo paths in committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
