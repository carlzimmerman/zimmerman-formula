# QW7D_G16_SHAPE · REPORT

Lane QW7D_G16_SHAPE, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit `c1865ea1a7`,
committed alone before any script, number or output existed in this folder. Run: `scripts/qw7d_shape.py`,
32.8 s, `QW7D_G16_SHAPE_RUN.out` + `QW7D_G16_SHAPE_results.json`; derivation `scripts/qw7d_sym.py`
(`qw7d_sym.out`); twins `scripts/qw7d_twins.py` (`QW7D_G16_SHAPE_TWINS.out` + `_twins.json`).
Branch main; pathspec-only commits. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## 1 · Verdict

**G16-OPEN.** The carrier's own field equations do **not** fix a unique round (axisymmetric) shape with no free
function. Three free functions survive, each at a named slot:

1. **`Q(x)`** — the enclosed clock charge. The record's carrier equation is the Euler–Lagrange equation of
   `F[C,Q]` **at fixed `Q`** (`astra_63_push/THEORY.md`, commit `fbb4b0d5be`), and QW5_CARRIER_STATIONARY's own
   scope (`29de2a82b8`) states `Q` is a data input **the record does not supply**. At fixed `Q` the equation is
   strictly convex in `C` (U1, exact), so `C` is unique; `Q` is not.
2. **The 3D extension of `(N4)/(N5)`** — there is none. `(N5)` is the `s`-derivative of a radial flux, not a 3D
   divergence: the volumetric lift `div(grad C/(eta^2 s^2))` differs from it by exactly `2 C_s/(eta^2 s^3)`, and
   the exact 3D flux whose spherical reduction is `(N5)` is the radial integral
   `F_s = -(1/s^2) int_0^s s'^2 W'(p) ds'` — nonlocal (U3, exact). The off-plane continuation is therefore a
   choice; the three natural continuations graded here span `V_c(R0) = 203.2 .. 234.2 km/s` (31 km/s, six times
   the frozen 5 km/s allowance) and `A* = 1.028 .. 1.261`.
3. **The direction of `g`** — the law fixes `|g|` given `|g_N|` and says nothing about direction. Each law form
   implies exactly one AQUAL interpolation in spherical symmetry (`LC -> mu = x/(1+x)`, `LQ ->
   mu = (sqrt(1+4x^2)-1)/(2x)`), the two forms are different completions (the LC interpolation violates the LQ
   law by `a0^2 x^3/(1+x)^2`), and `nu(|g_N|) g_N` is not a gradient for a disc potential (`curl_z =
   -1.325e-2 (km/s)^2/kpc^2` at the Sun's radius and `z = 1.1 kpc`) (U4, exact).

Beside the word, the numbers: **no candidate shape — flattened or round — passes the frozen row.** The 3D
completions are disc-hugging (`q_rho` **0.0741 .. 0.0933**, the frozen kill is `< 0.70` by a factor 7.5–9.5) and
their `K_z(R0, 1.1)` is **81.7 .. 97.1 Msun/pc^2** against `66.4 +- 2.2` (6.9–14.0 errors). The round
continuations pass `q_rho` trivially (`= 1` by construction) and land near the row — `K_z` **68.0 .. 76.2**,
`V_c(R0)` **203.2 .. 234.2**, `A*` **1.028 .. 1.261** — but no single continuation passes all four gates. Four
shapes miss exactly one gate: `S3-SPH-LQ` (canonical and alt) and `S3-CLOSE-LQ` (alt) miss `V_c(R0)` by
**−14.4 / −15.5 / −14.7 km/s** (three times the frozen 5 km/s line), and `S3-RMv-LQ` (alt) misses `K_z` at
**2.78 errors** (the line is 2.0).

That is the derivation behind decision 12-07n's sentence "no equation of the record produces a round reading"
(`a65f045012`): a round shape exists only as the **spherical continuation**, and the continuation is not fixed;
in the 3D sector every completion the record itself uses is flattened.

## 2 · The question, and the record's carrier sector (read-only)

PRX1 §7 (`c80879dc2c`) leaves open whether a blind pass of a round reading may ever give PASSES, option
**G16-P**: "allow PASSES only once **an equation of the record fixes the round shape** and that one shape is
graded blind on D16." This lane asks the equation question; D16's data are absent from the repository and are not
touched.

The record's carrier sector contains, frozen as found:

- **The law**, two forms: **LC** (the card/canonical form, the one PSR1's solver evaluates)
  `g^2/(a0+g) = g_N`; **LQ** (the brief's line, the "n = 2 half-capacity" a0-line) `g^2 - g_N^2 = a0 g_N`. Both are
  algebraic **magnitude** relations.
- **`F[C,Q]`** and its EL: `p = (Q-C)/x^2`, `|p| < 1`, `(C_r/(mu^2 r^2))_r = -W'(p)`, `W(p) = -|p| - log(1-|p|)`,
  `rho = C_r/(4 pi r^2/M)`, minimised **over `C` at fixed `Q`** with matching boundary values (THEORY.md).
- **The exact static density of action (A)** in spherical isotropic gauge (SRA1, `1897c6f44e`): the P sector is
  eliminated at the Legendre value `p* = (B/K) a0 y/(a0+|y|)`, `y = N'/(N B)` — no free function in `P` at that
  level, but only in spherical symmetry.
- **The 3D objects the record uses for the MW:** the AQUAL exact field `div[mu grad Phi] = 4 pi G rho_b`,
  `mu = x/(1+x)` (PSR1's solver, `61b3371eaf`), and the algebraic law applied pointwise in the plane (the RAR, and
  RM-v's plane step). Both are *completions*; neither is derived from a 3D carrier action, because the record has
  none (U3).

## 3 · The derivation (exact; `qw7d_sym.out`, every residual a literal zero)

**U1 — uniqueness in `C` at fixed `Q`: PROVED (scope).** `W'' - 1/(1-p)^2 = 0` exactly. The second variation in a
carrier perturbation `k` is `int[(k_x)^2/eta^2 + W'' k^2] dx/x^2`, whose `x^2`-weighted integrand is
`x^6 k^2/(x^2+C-Q)^2 + x^2 (k_x)^2/eta^2 >= 0`, vanishing only for `k = 0` on the record's Dirichlet class. `F` is
therefore strictly convex in `C`, and two distinct stationary `C` at the same `Q` would each be the unique
minimiser — a contradiction. The EL itself is exactly `(C_x/(eta^2 x^2))_x = -p/(1-p)`, i.e. `(N5)`; the sympy
residual against the printed target is `0`.

**U2 — `Q` is data: PROVED (scope, by the record's own words).** THEORY.md minimises at fixed `Q`;
QW5_CARRIER_STATIONARY's scope (`29de2a82b8`) says the `Q` slot is "a data input the record does not supply". The
witness: in the record's own held closed form `C = T^2/(T+x^2) - 1`, `T = 1+Q`, the held condition
`p/(1-p) - T/x^2 = 0` holds identically for every `T`; `T = 2` and `T = 3` give `C_x(1) = -0.888889` vs `-1.125000`
and `C_x(8.122) = -0.014066` vs `-0.030736` — two different carrier densities, both functions of `s` alone, hence
both `q_rho = 1` and both with different normalisations. The shape *class* is round for every `Q`; the profile is
`Q`'s.

**U3 — no local 3D carrier equation: PROVED (scope).** `(N5)` expanded is
`C_ss/(eta^2 s^2) - 2 C_s/(eta^2 s^3) = -W'(p)`; the volumetric 3D lift `(1/s^2)(s^2 C_s/(eta^2 s^2))_s` is
`C_ss/(eta^2 s^2)`. The exact difference is `-2 C_s/(eta^2 s^3)`. A local 3D divergence with `(1/s^2)(s^2 F_s)_s =
-W'(p)` needs `F_s = -(1/s^2) int_0^s s'^2 W'(p) ds'`, a radial integral: nonlocal. So the record's carrier
equation cannot be the spherical reduction of any local 3D equation, and the off-plane continuation is a choice,
not a derivation.

**U4 — the law leaves the direction free: PROVED (scope).** Each law form fixes exactly one AQUAL interpolation
in spherical symmetry, and the residuals of those statements are `0`:
`mu_LC - x/(1+x) = 0`, `mu_LQ - (sqrt(1+4x^2)-1)/(2x) = 0`. The two forms are different completions: AQUAL with
`mu = x/(1+x)` against the LQ law gives `(g^2 - g_N^2 - a0 g_N)/a0^2 = x^3/(1+x)^2`, nonzero for every `x > 0`.
And the direction: for a two-centre (disc-like) axisymmetric potential, `|nu g_N| = law_g(|g_N|)` at every point by
construction while `curl_z[nu g_N] = -1.325e-2 (km/s)^2/kpc^2` at `(R, z) = (8.122, 1.1) kpc`, `M = 1e10 Msun`,
`a0 = 2888 (km/s)^2/kpc` — the pointwise completion is not a gradient, and the gradient completion is a different
field. The two gradient completions used here (AQUAL and the Poisson reconstruction of the pointwise density) both
miss the law pointwise: residuals `|g|/law_g(|g_N|) - 1` of `0.82–0.92 %` rms and `3.6–4.1 %` max on
`3 < R < 20 kpc, z < 3 kpc` (S1), and `0.66–0.92 %` rms / `2.5–4.1 %` max (S2-grad). So no completion satisfies the
record's law exactly in 3D; the law is an algebraic *magnitude* relation, not a field equation.

## 4 · The shapes, and the blind grade (`QW7D_G16_SHAPE_RUN.out`, `_results.json`)

All on PSR1's `mcm` (McMillan 2017) grid, `380 x 332` cells, both footings separate, total field = baryon Newton
field + Newton field of the carrier density, `q_rho` = the frozen density axis ratio at `R_sun`, `K_z` = the
43-row Bovy & Rix table with E1/E2 errors, `V_c² = R |g_R(R,0)|`, `A*`/`M(<80)`/`chi2/dof` from DW1's anchors.
`M_b = 6.6461e10 Msun`, `M_b(<8.122) = 4.909e10 Msun`.

| shape | footing | q_rho | K_z(1.1) | d (2.2) | 43-row chi2 | A* | chi2/dof | M(<80)/1e11 | V_c(R0) | fires |
|---|---|---|---|---|---|---|---|---|---|---|
| S1 AQUAL | canonical | **0.0762** | 90.67 | 11.03 | 187.6 | 1.1363 (-5.39 s) | 0.433 | 5.71 (-1.29 s) | 214.2 | q_rho, K_z, A* |
| S2 pointwise LC | canonical | **0.0762** | 92.51 | 11.87 | 217.3 | 1.1264 (-5.67 s) | 0.471 | 5.74 (-1.24 s) | 215.3 | q_rho, K_z, A* |
| S2 pointwise LQ | canonical | **0.0933** | 81.66 | 6.94 | 84.6 | 1.2377 (-2.50 s) | 0.226 | 5.43 (-1.85 s) | 202.5 | q_rho, K_z, V_c, A* |
| S3 RM-v | canonical | **1.0000** | 74.79 | 3.82 | 52.8 | 1.1148 (-6.01 s) | 0.724 | 5.74 (-1.25 s) | 229.1 | K_z, A*, chi2 |
| S3 SPH | canonical | **1.0000** | 71.06 | 2.12 | 53.7 | 1.1518 (-4.95 s) | 0.358 | 5.70 (-1.33 s) | 215.2 | K_z, A* |
| S3 CLOSE | canonical | **1.0000** | 71.52 | 2.33 | 53.3 | 1.1321 (-5.51 s) | 0.462 | 5.73 (-1.27 s) | 217.0 | K_z, A* |
| S1 AQUAL | alt | **0.0741** | 94.99 | 13.00 | 263.5 | 1.0467 (-2.98 s) | 0.359 | 6.25 (-0.23 s) | 219.3 | q_rho, K_z, A* |
| S2 pointwise LC | alt | **0.0742** | 97.12 | 13.96 | 306.6 | 1.0372 (-3.27 s) | 0.394 | 6.27 (-0.17 s) | 220.5 | q_rho, K_z, A* |
| S2 pointwise LQ | alt | **0.0910** | 85.19 | 8.54 | 114.9 | 1.1329 (-0.37 s) | 0.218 | 5.97 (-0.79 s) | 206.7 | q_rho, K_z, V_c |
| S3 RM-v | alt | **1.0000** | 76.23 | 4.47 | 56.1 | 1.0279 (-3.55 s) | 0.592 | 6.27 (-0.18 s) | 234.2 | K_z, A*, chi2 |
| S3 SPH | alt | **1.0000** | 72.39 | 2.72 | 51.7 | 1.0613 (-2.54 s) | 0.296 | 6.23 (-0.27 s) | 220.3 | K_z, A* |
| S3 CLOSE | alt | **1.0000** | 72.95 | 2.98 | 51.8 | 1.0425 (-3.11 s) | 0.386 | 6.26 (-0.20 s) | 222.3 | K_z, A* |

The LQ readings of each round continuation are printed in the `.out` and the JSON, and they are the ones that come
closest to the row: `S3-SPH-LQ` (K_z 67.99/69.05, A* 1.2611/1.1555, `V_c(R0)` 203.2/207.4) and `S3-RMv-LQ`
(K_z 71.42/72.53, A* 1.2242/1.1223, `V_c(R0)` 216.7/220.8). The full `V_c(R0/20/30/40/50/60)` rows, the E2 chi2
and the per-shape gate dictionaries are in `QW7D_G16_SHAPE_results.json`.

**Reading the table.**
- The three 3D completions agree on the *shape*: `q_rho` spans **0.0192** (0.0741–0.0933), i.e. they are all
  disc-hugging. The law's own 3D shapes are flattening, not rounding.
- The round continuations are round by construction (`q_rho = 1` analytically at equal `s`; the grid-sampled
  values are 0.99–1.00 because the frozen sample cells sit at `s = 8.13` and `8.15 kpc`), and their **rows are not
  one row**: `V_c(R0)` spans 203.2–234.2 km/s, `A*` 1.028–1.261, `K_z` 68.0–76.2.
- Including the spherical continuation, `q_rho` spans **0.926** (0.074 → 1.000). The "one shape" clause of the
  frozen rule fails by a factor 18 over its 0.05 line.
- Four shapes miss exactly one gate (listed in §1): the round shape is *close* on this row, but no single
  continuation clears it, and which one is closest is decided by the continuation choice, not by an equation.

**Consistency checks that anchor the lane to the record.**
- S1's `q_rho` reproduces QW6's 0.0762 / 0.0741 to 0.02 % / 0.06 %.
- S1's `K_z(R0,1.1) = 90.67 / 94.99` reproduces the record's own printed exact-field values `90.0 / 94.8` (CFG514)
  to **+0.75 % / +0.20 %**; QW6's own recomputation (92.39 / 96.98) is 2.6 % / 2.3 % above CFG514's print.
- S1's `M(<80 kpc) = 5.715e11` reproduces DW1's absolute A = 1 prediction `5.691e11` to +0.4 %.
- S1's `V_c(R0) = 214.2 / 219.3` is 3.4 / 3.6 km/s below the LFL1 form-B band floor — inside the frozen 5 km/s
  allowance — and inside the band at 20–60 kpc on both footings (177.6 / 185.5 at 60 kpc against 173.9–182.1 /
  181.6–190.1). So S1 *is* the record's exact field, not a new model.
- S3-RMv's `K_z = 74.79 / 76.23` reproduces KZD1's **sealed** RM-v values on the same census (`B1_s1 = mcm`,
  `74.074 / 75.550`) to **+0.97 % / +0.90 %**, inside RKZ2's measured law-vs-kernel window of +1.0…+1.5 %. The
  round continuation is therefore the record's own round reading, implemented correctly.

## 5 · The one-equation statement that would be G16-P (printed; not adopted)

    (G16-P-eq)   rho_c(R,z) = rho_c(s),   s = sqrt(R^2 + z^2),
                 where rho_c(s) = C_s(s)/(4 pi s^2/M) and C solves the record's spherical carrier EL
                 (C_s/(mu^2 s^2))_s = -W'(p),  p = (Q-C)/(s^2/r_M^2),  |p| < 1,
                 at Q(x) = the law's enclosed charge; equivalently q_rho = 1.

This is the equation PRX1's G16-P asks for, in its exact form. **It is not an equation of the record**, for three
separately proved reasons: (i) the record has no 3D carrier equation (U3 — no local 3D divergence reduces to
(N5)); (ii) the off-plane continuation is a choice — the three natural continuations of the same spherical
solution span `V_c(R0) = 203.2–234.2 km/s` and `A* = 1.028–1.261`; (iii) `Q` is data the record does not supply
(U2). Graded blind anyway: `q_rho = 1` passes G1 for every round continuation, `K_z` is 68.0–76.2 (within 2 errors
for S3-SPH-LQ and S3-CLOSE-LQ), `V_c(R0)` passes the 5 km/s line for nine of the twelve round variants, `A*`
passes 2 sigma for S3-SPH-LQ (alt, +0.32 s) and S3-RMv-LQ (alt, −0.69 s) — but no single continuation passes all
four. So even the statement, if adopted, would not give G16-P a blind PASS on this row.

## 6 · Controls and twins

**Controls.** C1 PASS — law off (`nu = 1`) gives `max |rho_c| = 0` against a live scale `3.996e9`. C2 PASS — the
spherical mass identity `int rho_c inside r = M_b(<r)(nu-1)` holds to `1.7e-3` at the five frozen radii, both law
forms (line 0.02). C3 — S1 vs QW6's recomputation: `q_rho` PASS (0.02 % / 0.06 %), `K_z` **MISS** (1.86 % / 2.05 %
against the 2 % line); S1 vs the record's own printed CFG514 values: **PASS** (`+0.75 % / +0.20 %`). C4 PASS —
S3 is a function of `s`, so its analytic `q_rho` is exactly 1 and its quadrupole exactly 0; the grid-sampled values
are printed beside. **C4b PASS** — S3-RMv reproduces KZD1's sealed RM-v `K_z` on `mcm` to +0.97 % / +0.90 %
(window +0.0…+3.0 %). C5 — grid ladder f = 1.5 vs 2.0 for S2-LC: `K_z` and `V_c(R0)` change by `0.001 %` and
`0.004 %` PASS; `q_rho` changes by **2.23 %**, a **MISS** of the 2 % line caused by the frozen proxy's own sample
cells (the first unmasked cells sit at `R = 0.35 / 0.47 kpc` on the two grids, so the axis sample is a different
physical point). C6 PASS — the canonical and alt runs differ (`q_rho` 0.07624 vs 0.07418) and the a0 tags print
separately.

The two misses are recorded, not repaired (DEPARTURES D2, D4). Neither can manufacture a false positive: the lane's
word is G16-OPEN, which claims no working shape, and every number that carries it is printed per footing and per
shape and reproduces the record's own comparators where those exist.

**Twins** (`QW7D_G16_SHAPE_TWINS.out`, all three DETECTED, all three controls PASS). T1 drop-the-gradient-term
(`rho_c = (nu-1) rho_b`): C2 identity deviates by **69.7 %** (line 2 %). T2 swap-footings: a0 tag mismatch
**20.85 %** (line `1e-6`). T3 flatten-to-spherical: the source quadrupole at `R_sun` falls from **+0.85832** to
**+0.00332** (|diff| 0.855, line 0.10) while `q_rho` rises to **0.99339** — the twin would pass the frozen `q_rho`
gate, so the content check is what rejects it (the same D15-style trap QW6 recorded).

## 7 · Words

- **Lane word: G16-OPEN.** The free functions are named in section 1: `Q(x)` (U2), the 3D extension (U3), the
  direction/completion (U4). No shape is fixed with no free function; the shape family spans `q_rho` 0.074–1.000.
- U1 (uniqueness in `C` at fixed `Q`): **PROVED (scope)**.
- "The carrier's own field equations fix a unique round shape with no free function": **STATEMENT FALSE** (U2, U3,
  U4; the two on-record completions are flattened, `q_rho` 0.074–0.093).
- "A round shape is a solution of the record's own 3D field equations": **REFUTED** on the on-record completions
  (every one is disc-hugging); roundness is the spherical ansatz, and the record has no local 3D carrier equation
  to make it a result.
- Decision 12-07n's "no equation of the record produces a round reading": **not edited, supported** by U3/U4 and
  by the q_rho span.
- G16-P itself: **NOT EVALUATED** (D16's data are absent); its equation statement is printed in section 5 and is
  not an equation of the record.

## 8 · Scope and non-claims

IN: the U1–U4 derivation; S1 (AQUAL), S2-LC/S2-LQ (pointwise law), S3-RMv/SPH/CLOSE (round continuations) on
PSR1's `mcm` grid, both footings; the frozen row; the controls and twins. OUT: D16 data; the pulsar rows; any
change to `F[C,Q]`, THEORY.md, the sheet or the tally; any gate word; non-axisymmetric effects; dark-matter
particles; pooled footings; any claim that S3's continuation is derived; any claim that `A*` here is DW1's own
`A*(profile)` quantity (DEPARTURES D6).

## 9 · Open steps (named for the next wave)

1. **A 3D carrier action whose spherical reduction is exactly (N4)/(N5).** U3 shows no *local* divergence does it;
   the exact 3D flux is the nonlocal radial integral `F_s = -(1/s^2) int_0^s s'^2 W'(p) ds'`. A nonlocal action
   of that form is the one construct that could turn the round continuation into a derivation — it is not on the
   record and is not proposed here.
2. **The `Q` slot.** Derive `Q` from the action's own clock flow (the record's CLOSURE step 4 / moving bridge),
   or from the formation-set normalisation; until then the carrier profile is data.
3. **The completion.** A principle that fixes the direction of `g` (equivalently `mu(x)` or `nu(y)`) in 3D. The
   record's two forms fix it only in spherical symmetry, and neither completion satisfies its law pointwise in
   the disc (residuals 0.25–4.1 %).
4. **The `A*` clause as the record defines it.** DW1's `A*` is a profile amplitude; the clause used here (QW6's
   G3c) is a one-amplitude fit of `R V_c^2/G` to the 13 `M_all` points. Re-run the frozen row with DW1's own
   definition before any word is read off `A*`.
5. **The `q_rho` proxy's grid sensitivity** (2.23 % between f = 1.5 and 2.0, from the sample cells' own radii).
   A force-based or volume-averaged proxy would remove the sensitivity that limits every `q_rho` verdict here
   and in QW6.
6. **The near miss.** The round shape misses the row by one gate on four variants (`V_c(R0)` by 14–16 km/s, or
   `K_z` by 0.3–0.8 errors). A future lane can ask whether that miss is the continuation's error or the frozen
   bands' own census: `S3-RMv` reproduces KZD1's sealed round reading to 1 %, so the construction is not the
   problem; the LFL1 band and the 5 km/s line are.

## 10 · Compute and files

Run 32.8 s wall, single thread, `380 x 332` production grid, `286 x 250` ladder grid, four AQUAL Picard solves
(14 iterations, change `<= 8.5e-10`), ~20 sparse Poisson solves. Peak RSS not instrumented. Files:
`FROZEN_CRITERIA.md`, this `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `scripts/qw7d_common.py`,
`scripts/qw7d_sym.py`, `scripts/qw7d_shape.py`, `scripts/qw7d_twins.py`, `qw7d_sym.out`,
`QW7D_G16_SHAPE_RUN.out`, `QW7D_G16_SHAPE_results.json`, `QW7D_G16_SHAPE_TWINS.out`,
`QW7D_G16_SHAPE_twins.json`, `twins/MUTATE.md`, `twins/controls/README.md`. `_scratch/` untracked, not committed.
No absolute paths in committed outputs.

Hypotheses actually used: THEORY.md's `F[C,Q]` and its held limit (`fbb4b0d5be`); QW5_CARRIER_STATIONARY's
`Q`-slot scope (`29de2a82b8`); SRA1's spherical static density (`1897c6f44e`); PSR1's McMillan census and AQUAL
solver (`61b3371eaf`); the LFL1 form-B bands (`8085f60556`); DW1's anchors (`21748e1d74`); the Bovy & Rix table
(`f33d4e86a9`); QW6's frozen `q_rho`/row definitions (`c942a20497`, `52cb7d0293`); RKZ2's RM-v construction and
its law-vs-kernel window (`4b7deb60d9`); RKZ3's round-reading bands (`12813284cd`); KZD1's sealed RM-v values
(`7ff0de6305`). Both footings reported separately; nothing pooled; nothing adopted; no gate word changed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
