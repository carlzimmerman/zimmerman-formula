# QW7D_G16_SHAPE · FROZEN CRITERIA (committed alone, before any script, number, result JSON or output exists in this folder)

Lane QW7D_G16_SHAPE, qwen_4_push wave 2026-12-12. Committed alone first. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.360324825027975e-11 m/s^2, alt a0 = 1.1312035414413022e-10 m/s^2, reported separately everywhere. No network.
No fabricated numbers; an honest negative is a deliverable.

## 1. The question

Decision 12-07n (a65f045012) reads G16 **NOT DECIDED** and states, always printed beside the word: **"no equation of
the record produces a round reading"**. PRX1 §7 names the open option **G16-P**: allow PASSES only once **an equation of
the record fixes the round shape** and that one shape is graded blind on D16.

This lane asks the question behind G16-P, not G16 itself:

> Do the carrier's own field equations — the record's law read at a point, and the record's carrier Euler–Lagrange
> equation (N4)/(N5) of `F[C,Q]` — fix a **unique** axisymmetric density field for the dark component, with **no free
> function**? If yes, is that one shape **round** (q_rho in the frozen pass band), and does it pass the frozen row
> (q_rho, V_c, A*, K_z) blind? If a free function survives, exactly where?

Not in scope: the D16 data (absent from the repository; the DPS1 values remain outside it), the pulsar rows, any
re-grade of G16/PSR1/DPS1/RKZ2/RKZ3, any change to `F[C,Q]`, `THEORY.md`, the sheet or the tally.

## 2. The record's carrier sector, frozen (read-only)

**2a. The law.** Two forms are on the record; both are graded separately, never mixed:

- **LC (card/canonical, the form PSR1's solver evaluates):** `g^2/(a0 + g) = g_N`, i.e.
  `g = (g_N + sqrt(g_N^2 + 4 a0 g_N))/2`. Its AQUAL interpolation is exactly `mu(x) = x/(1+x)`
  (`psr1_field.py:205-212`), the interpolation of the record's exact field.
- **LQ (the brief's line, the "n = 2 half-capacity" a0-line):** `g^2 - g_N^2 = a0 g_N`, i.e.
  `g = sqrt(g_N^2 + a0 g_N)`. Its AQUAL interpolation is `mu(x) = (sqrt(1+4x^2) - 1)/(2x)`.

Both are algebraic magnitude relations. Neither, by itself, is a vector equation. **This is the first frozen fact the
lane tests: a magnitude law fixes `|g|` pointwise and leaves the direction of `g` open.** The two readings the record
itself uses are:

- **S1 (the record's exact field, AQUAL):** `div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho_b`,
  `mu = x/(1+x)` (LC's interpolation), PSR1's solver read-only. This is the reading behind the G16 row's printed
  exact-field FAILS and behind QW6's `q_rho = 0.0762 / 0.0741`, `K_z = 92.39 / 96.98`, `V_c(R0) = 215.3 / 220.5`.
- **S2 (the law read at a point, direction-preserving / quasi-linear completion):**
  `g_tot = nu(|g_b,N|) g_b,N` with `nu = g/g_N` from the law form in use (LC or LQ). Then the dark density is
  `rho_c = -(1/4 pi G) div[nu-1) g_b,N]`, a local functional of the baryon Newtonian field with **no free
  function**. This is the reading the record uses pointwise in the RAR and in the round reading RM-v's plane step
  (`RKZ2_CRITERIA.md:43-49`). S2 is computed here for both LC and LQ.

**2b. The carrier's own Euler–Lagrange equation.** `astra_63_push/THEORY.md`, `F[C,Q]`:
`p = (Q-C)/x^2`, `|p| < 1`, `C_rr - 2C_r/r = -mu^2 (Q-C)/(1-|p|)`, `rho = C_r/(4 pi r^2/M)`, and the EL
`(C_r/(mu^2 r^2))_r = -W'(p)`, `W(p) = -|p| - log(1-|p|)`, `W'' = 1/(1-|p|)^2`. In this sector `Q` is an input:
THEORY.md minimises **at fixed Q**, and QW5_CARRIER_STATIONARY's scope says the `Q` slot is a data input **the record
does not supply**. The lane freezes the record's Dirichlet class (matching boundary values on a finite annulus).

**2c. The 3D lifts on the record (frozen as lifts, not as derivations).** (i) QW6's M1:
`(-lap + mu^2) rho_c = mu^2 rho_ph`, `mu = 198/Mpc`; (ii) QW6's M2: the strict 2D EL whose spherical reduction is (N4).
The lane adds no third lift beyond the two natural ones it derives and compares exactly (§5, U3).

## 3. The shapes to be computed (frozen)

Every shape is a carrier density field on PSR1's `mcm` (McMillan 2017) baryons, PSR1's finite-volume `(R,z)`
half-plane grid read-only, both footings separate. Total field = baryon Newton field + Newton field of `rho_c`.

| id | definition | free function? |
|---|---|---|
| **S1** | the record's exact AQUAL field's phantom: `rho_ph = lap(Phi_AQUAL - Phi_N)/(4 pi G)` (QW6's C1 construction, `mu = x/(1+x)`) | none within AQUAL once `mu` is the record's |
| **S2-LC** | pointwise law LC: `rho_c = -(1/4 pi G) div[(nu_LC-1) g_b,N]` | none |
| **S2-LQ** | pointwise law LQ: `rho_c = -(1/4 pi G) div[(nu_LQ-1) g_b,N]` | none |
| **S3** | the carrier's own EL in the spherical reduction, `Q` fixed by the law on the spherical baryon mass, density continued off the plane as a function of `s = sqrt(R^2+z^2)` (the "round continuation" of (N4)/(N5)) | `Q(x)` — an input; graded as a one-parameter family, not as a prediction |

S3 is the *only* round object in the list, and it is round by construction (a function of `s` alone gives
`q_rho = 1` identically for every `Q`). The lane therefore grades S3 in two pieces: (a) its **shape** (q_rho, which is
1 and is independent of `Q`), and (b) its **row** (K_z, V_c, A*), which is `Q`-dependent; the `Q`-dependence is
reported as the free function's span, never averaged and never tuned to a gate.

## 4. The frozen row and its thresholds (from the record; comparators, not adopted)

Per footing, each shape reported separately, never pooled:

- **q_rho** (QW6's frozen proxy, `FROZEN_CRITERIA.md` §3): `rho_c(R=0, z=R_sun)/rho_c(R=R_sun, z=0)`,
  `R_sun = 8.122 kpc`, evaluated at the first unmasked grid cells (R = 0.15, z = 0.018 kpc). **PASS band
  [0.80, 1.00]; kill `q_rho < 0.70`.** Comparators: exact field 0.0762 / 0.0741; round halo 1.0000 (QW6 C4).
- **K_z** at `(R0, 1.1 kpc) / (2 pi G)` in Msun/pc^2 against the published `66.4 +- 2.2` (Bovy & Rix 2013 Table 3,
  `real_research/data/mw_kz11_bovyrix2013_table3.tsv`); the 43-row chi2 with the table's E1 errors and with E2
  (5 % of K added in quadrature) printed beside. **PASS iff within 2.0 errors (|d| <= 2.0).**
- **V_c** at R0 / 20 / 30 / 40 / 50 / 60 kpc, `V_c^2 = R |g_R(R,0)|`, against the LFL1 form-B bands of that footing
  (canonical 217.6-234.7 / 193.9-204.8 / 184.7-193.8 / 179.4-188.0 / 176.1-184.5 / 173.9-182.1; alt
  222.9-240.0 / 200.9-212.0 / 192.1-201.5 / 187.0-195.9 / 183.8-192.4 / 181.6-190.1 km/s).
  **G12 regression fires iff `V_c(R0)` leaves the band by more than 5 km/s.**
- **A\*** from the DESI DR2 III one-amplitude fit (`dw1_results.json`) against `1.325 +- 0.035` (canonical) /
  `1.145 +- 0.033` (alt); **regression fires iff outside 2 sigma.** Beside: `M(<80 kpc)` against `6.36 +- 0.50 e11`
  (2 sigma line) and the one-amplitude profile chi2/dof against 2x the record's `0.258 / 0.217`.
- The comparators of QW6's M1 (`q_rho 0.6682 / 0.6640`, `K_z 68.68 / 69.63 = 1.04 / 1.47 errors`,
  `V_c(R0) 196.5 / 199.1`, `A* 1.1904 / 1.0974`) are printed beside every table as information, not targeted.

## 5. The derivation to be certified (exact; sympy literal zeros, plus a numerical witness)

- **U1 (uniqueness in C at fixed Q).** The second variation of `F[C,Q]` in a carrier perturbation k is
  `int[(d_x k)^2/eta^2 + W'' k^2] dx/x^2` with `W'' = 1/(1-|p|)^2 > 0`; it is strictly positive for every nonzero
  admissible k. Hence at most one smooth interior stationary split exists at fixed Q. Certified: the exact symbol
  `W'' - 1/(1-|p|)^2 = 0`, the positivity of both terms on `|p| < 1`, and two distinct numerical initial guesses
  converging to the same C on the record's annulus.
- **U2 (Q is not fixed by the carrier sector).** The EL contains `Q` only as data; `F` is minimised at fixed Q; the
  record states the `Q` slot is not supplied. Certified by the record text (quoted with path:line) and by exhibiting
  two admissible `Q` profiles giving two different carrier densities `rho = C_r/(4 pi r^2/M)` on the same annulus,
  with the same q_rho = 1 and different `M_c(<1.1 kpc)`.
- **U3 (the 3D lift is not unique).** Two natural 3D lifts of (N4)/(N5) — (i) the volumetric lift
  `div(grad C/(eta^2 r^2)) = -W'(p)` and (ii) the enclosed/flux lift whose radial reduction is exactly (N5) —
  both reduce to (N4)/(N5) in spherical symmetry and differ identically in the axisymmetric sector. The exact
  residual is printed. Consequence: the record defines no 3D carrier equation, so S3's off-plane continuation is a
  choice, not a derivation.
- **U4 (the magnitude law leaves the direction free).** For the law in either form, `|g|` is fixed pointwise and the
  direction is not; the two on-record completions S1 (AQUAL) and S2 (pointwise nu) give different vector fields and
  different `rho_c` for the same baryons. Certified numerically: the S1/S2 densities differ by more than the frozen
  q_rho tolerance and both are computed.

## 6. Decision rule and the words (frozen)

Per footing, then reported separately:

- **SHAPE-FIXED** iff there is a shape S among {S1, S2-LC, S2-LQ} that (i) is fixed with **no free function** (U1-U2
  hold and S's own equation has one solution), (ii) the shapes do **not** disagree on q_rho by more than 0.05
  (`max q_rho - min q_rho <= 0.05` across the unique shapes), and (iii) S passes q_rho `[0.80,1.00]`, K_z within 2.0
  errors, and no G12/A* regression, **on both footings**. Then the one-equation statement is printed as the G16-P
  candidate.
- **FAIL** iff every unique shape fails at least one of q_rho / K_z / G12 / A\*, **with the numbers printed** — i.e.
  the carrier's own equations do fix a shape but it is not the frozen row's shape, and no free function can be
  removed to make it so.
- **G16-OPEN** iff the shape is not unique — a free function survives (U2 or U3 or U4 fails the uniqueness clause),
  or the unique shapes disagree on q_rho by more than 0.05. Then the free function is **named exactly** (which
  equation, which slot, what class) and the family's span is printed.
- A SHAPE-FIXED word additionally requires that the winning shape's G16-P statement be **one equation** whose
  solution is unique and round; if the winning shape is round only because it is a function of `s` (S3), the word is
  not SHAPE-FIXED but **G16-OPEN (the round continuation is a choice, not an equation of the record)**.
- Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED /
  STATEMENT FALSE. Claim closure only for the scope actually established.

## 7. Controls (all must PASS before any word) and twins (all must FAIL on content)

**Controls.** C1 `nu = 1` (law off) gives `rho_c = 0` identically on the grid (max |rho_c| <= 1e-30 of the scale).
C2 the pointwise-law spherical identity: for a spherical Gaussian baryon blob (3 kpc, 1e10 Msun) the integrated
`rho_c` inside r equals `M_b(<r) (nu-1)` to <= 2 % at r = 3 / 5 / 8.122 / 12 / 20 kpc, both law forms, both footings.
C3 the pipeline reproduces the record's exact field: S1's `q_rho` and `K_z` reproduce QW6's `0.0762 / 0.0741` and
`92.39 / 96.98` (2.0 / 3.9 errors) to 2 %. C4 the round model: S3's q_rho is exactly 1.0000 and its `K_z` lies within
3 % of RKZ3's stored RM-v band on the same census row (RKZ3 C4's tolerance). C5 grid ladder f = 1.5 vs f = 2.0:
q_rho, K_z(R0,1.1), V_c(R0) change < 2 % for S2-LC. C6 footing tag: the canonical run's `a0` tag differs from the
alt's, and S2-LC canonical is not reproducible by the alt a0.

**Twins (each must fail its frozen check; each has a control that runs the same code with the mutation undone and
PASSES).**
- **T1 drop-the-gradient-term:** `rho_c = (nu-1) rho_b` (omit `div`'s `grad nu` term). Must fail C2 (the spherical mass
  identity) by more than the 2 % line.
- **T2 swap-footings:** run S2-LC with the alt a0 and label it canonical. Must fail C6 (the a0 tag and the
  footing's own anchors).
- **T3 flatten-to-spherical:** replace S2-LC's `rho_c` by its spherical average before the field solve. Must fail the
  content check: the source quadrupole at R_sun must differ from the base by >= 0.10 (the disc's shape must enter),
  even if its q_rho would pass.

## 8. Scope, non-claims, files

**IN:** the derivation U1-U4; S1, S2-LC, S2-LQ, S3 on PSR1's `mcm` grid, both footings; the frozen row
(q_rho, K_z, V_c, A*, M(<80), chi2/dof); the controls and twins.

**OUT:** D16 data (absent), pulsar rows, any change to `F[C,Q]`/`THEORY.md`/the sheet/tally, any gate word,
non-axisymmetric effects, dark-matter particles, pooled footings, any claim that S3's round continuation is derived.

**Files:** this file; `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`; `scripts/qw7d_sym.py`, `scripts/qw7d_shape.py`,
`scripts/qw7d_twins.py`; `QW7D_G16_SHAPE_RUN.out`; `QW7D_G16_SHAPE_results.json`; `QW7D_G16_SHAPE_TWINS.out`;
`twins/` and `twins/controls/`. `_scratch/` untracked, not committed. No absolute repo paths in committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
