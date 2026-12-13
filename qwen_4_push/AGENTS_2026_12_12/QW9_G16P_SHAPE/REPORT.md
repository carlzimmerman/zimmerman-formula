# QW9_G16P_SHAPE · REPORT

Lane QW9_G16P_SHAPE, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit `5498a0cd31`,
committed alone before any script, number or output existed in this folder. Run: `scripts/qw9_run.py`, 142.5 s,
`QW9_G16P_SHAPE_RUN.out` + `QW9_G16P_SHAPE_results.json`; derivations `scripts/qw9_sym.py` (`qw9_sym.out`,
12/12 exact checks); twins `scripts/qw9_twins.py` (`QW9_G16P_SHAPE_TWINS.out` + `_twins.json`, 4/4 detected); checker
`scripts/qw9_check.py` (`QW9_G16P_SHAPE_CHECK.out`, 38/38 PASS, `--mutate` exits 1).
Branch main; pathspec-only commits. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## 1 · Verdict

**G16-OPEN.** Every single condition this lane registered **does collapse** the four free structures F1-F4 and
fixes a **unique** shape — but **every one of those conditions is a READING, not an equation of the record**, and
**every unique shape fires the frozen row on both footings**. The closest registered shape misses by exactly one
gate.

The record's own zero-new-parameter 2D prediction (R1 = QW6's M1, `(-lap + mu^2) rho_c = mu^2 rho_ph`,
`mu = 198/Mpc`) is the headline number:

- **q_rho = 0.668248 canonical / 0.664038 alt** against the frozen kill `q_rho < 0.70` — it fires by
  **0.031752 / 0.035962**, and sits 0.132 / 0.136 below the pass band's floor 0.80.
- **K_z(R0, 1.1) = 68.68 / 69.63 Msun/pc^2** against `66.4 +- 2.2`: |d| = **1.04 / 1.47 errors**, PASS.
- **V_c(R0) = 196.5 / 199.1 km/s** against the LFL1 floors 217.6 / 222.9: **-21.1 / -23.8 km/s**, i.e.
  **4.2x / 4.8x** the frozen 5 km/s allowance — G12 fires on both footings.
- **A\\* = 1.1904 / 1.0974** against `1.325 +- 0.035 / 1.145 +- 0.033`: **-3.85 sigma** canonical (fires),
  -1.44 sigma alt (passes). `M(<80) = 5.668 / 6.195 e11` (-1.38 / -0.33 sigma), `chi2/dof = 0.217 / 0.258`
  against the record's 0.258 / 0.217 — both inside.

The round conditions, with the law form named (R2 = LC, R3 = LQ, q_rho = 1 identically):

- **R2 (LC):** K_z = **71.06 / 72.39** (**+2.12 / +2.72 errors** — G2 fires) and A\\* = **1.1518 / 1.0613**
  (**-4.95 / -2.54 sigma** — G4 fires); V_c(R0) = 215.2 / 220.3 passes (2.4 / 2.6 km/s inside the allowance).
- **R3 (LQ):** K_z = **67.99 / 69.05** (+0.72 / +1.20 errors, passes), A\\* = **1.2611 / 1.1555**
  (-1.83 sigma / +0.32 sigma, passes), and **V_c(R0) = 203.2 / 207.4 km/s** — **-14.4 / -15.5 km/s** below the
  floors, **2.9x / 3.1x** the 5 km/s allowance. **One gate, and it is the same one on both footings.**

So: no SHAPE-PASS. The exact obstruction is stated in section 7 with its three parts: (i) the provenance, (ii) the
numbers, (iii) the law-form fork.

## 2 · The question, and the four free structures (read-only)

PRX1 §7 (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`, `c80879dc2c`) leaves G16 NOT
DECIDED and names option **G16-P**: "allow PASSES only once **an equation of the record fixes the round shape** and
that one shape is graded blind on D16." QW7D_G16_SHAPE (`d53cca508a`) returned G16-OPEN and named the free
functions; QW6_G16_AXI2D (`49108971f7`) built the record's only zero-new-parameter 2D prediction and graded it FAIL.

This lane asks whether **one stated theory condition** collapses the four structures and whether the unique shape
then passes. The four, frozen as found:

- **F1 — the enclosed clock charge `Q(x)`.** THEORY.md's `F[C,Q]` (`fbb4b0d5be`) is minimised **at fixed Q**;
  QW5_CARRIER_STATIONARY (`29de2a82b8`) states the `Q` slot is data the record does not supply; QW7D U2 exhibits
  two profiles (T = 2, 3), both q_rho = 1, different normalisation.
- **F2 — the 3D extension.** QW7D U3: no local 3D divergence reduces to (N5); the volumetric lift differs by
  exactly `-2 C_s/(eta^2 s^3)`; the exact 3D flux is the nonlocal radial integral. The off-plane continuation is a
  choice.
- **F3 — the direction of `g` (the completion).** QW7D U4: the law fixes `|g|`, not its direction; AQUAL and the
  pointwise `nu` completion give different vector fields and different `rho_c`; `curl_z[nu g_N] = -1.325e-2` at
  `(8.122, 1.1) kpc`.
- **F4 — the law form (`LC` vs `LQ`).** QW7D's FROZEN §2a grades both and never mixes them; the two imply different
  `mu(x)` and different shapes; the fork is break K4 in `QW8_SYNTHESIS/SYNTHESIS.md` (`e10fcc1406`).

QW7D's REPORT §1 names F1-F3 as its three free functions; this lane counts F4 as the fourth because a shape cannot
be called unique while the form that produces it is undecided (DEPARTURES D1). The two footings are not a free
structure: they are the record's two a0 readings, computed separately everywhere.

## 3 · The three registered conditions and the collapse table

| id | condition | what it fixes |
|---|---|---|
| **R1 = C-M1** | the record's zero-new-parameter 2D carrier: `(-lap+mu^2) rho_c = mu^2 rho_ph`, `mu = 198/Mpc` (MKV1, `4db2d43d33`), `rho_ph = lap(Phi_AQUAL-Phi_N)/(4 pi G)`, LC's `mu(x) = x/(1+x)`, PSR1's frozen grid, Neumann at R=0,z=0, Dirichlet at ~3000 kpc | the carrier profile; no Q, no new constant |
| **R2 = C-SPH-LC** | the round continuation, LC: `M_c(s) = (nu_LC(G M_b(s)/s^2)-1) M_b(s)`, `rho_c = M_c(s)/(4 pi s^2)`, `s = sqrt(R^2+z^2)` | the round profile at the named form |
| **R3 = C-SPH-LQ** | R2 with `nu_LQ` from `g^2 - g_N^2 = a0 g_N` | the round profile at the other form |

Collapse table (FIXED = no residual branch inside the condition; ABSENT = the slot does not occur in the
condition; provenance as frozen in §5 of the criteria):

| | F1 Q(x) | F2 3D extension | F3 direction | F4 law form | 4/4? | provenance |
|---|---|---|---|---|---|---|
| **R1** | ABSENT (the linearized carrier has no Q-slot; the source is the exact phantom) | FIXED (a 3D elliptic PDE; unique, U1c) | FIXED (AQUAL gradient, `mu = x/(1+x)`) | FIXED (LC) | **yes** | **READING** on all four (linearization: QW6 D1; lift/completion: modelling steps; branch chosen) |
| **R2** | ABSENT (the profile is the law's algebraic enclosed excess, not the EL at Q) | FIXED (s-only) | FIXED (Newton of the round density) | FIXED (LC) | **yes** | **READING** (bypasses the carrier EL; round continuation is a choice) |
| **R3** | ABSENT (as R2) | FIXED (s-only) | FIXED (Newton of the round density) | FIXED (LQ) | **yes** | **READING** (as R2) |

**What this table means.** The collapse is real as a construction statement — a single sentence can fix all four
slots and yield a unique shape — but **none of the three conditions is an equation of the record**. R1 replaces
the fixed-Q carrier EL with the linearized response (QW6's own DEPARTURES D1); R2/R3 replace the EL with the
algebraic enclosed excess and *choose* one branch of F4. G16-P's clause is "*an equation of the record fixes the
round shape*": the uniqueness half is satisfiable by these conditions, the provenance half is not. U3/U4 and the
record's own K1/K2/K4 breaks (SYNTHESIS) are what stand in the way, and this lane confirms them numerically at the
row.

## 4 · The exact derivations (sympy; 12/12 in `qw9_sym.out`, numerically re-checked in the run)

- **U1a** `int_R3 mu^2 e^{-mu r}/(4 pi r) d^3r = 1` exactly (kernel mass-preserving; quadrature 0.999999999992).
- **U1b** the Fourier gain `mu^2/(k^2+mu^2) ∈ (0,1]`, strictly decreasing in k (gain 1.000000 / 1.000000 / 0.977558 / 0.500000 / 0.037725 / 0.000392 /
  3.9e-8 at k = 0 / 1e-6 / 0.03 / 0.198 / 1 / 10 / 1e3 kpc^-1): sign-preserving, never amplifying.
- **U1c** the frozen finite-volume operator's quadratic form is exactly the sum of the mass term `mu^2 V u^2` plus
  positive face terms `(AR/dRf)(Delta u)^2`, `(AZ/dzf)(Delta u)^2`, `bR u^2`, `bZ u^2` (symbolic identity on a 2x2
  grid using PSR1's own `matrix()` formulas, residual 0): symmetric positive definite, unique solution.
- **U2** the frozen proxy samples `(0, R_sun)` and `(R_sun, 0)`, both at `s = R_sun` (8.122 = 8.122), so any
  s-only density gives `q_rho = 1` identically — roundness is a construction, not a tuned number.
- **U3** LC ⇔ `mu = x/(1+x)` and LQ ⇔ `mu = (sqrt(1+4x^2)-1)/(2x)` identically (residuals 0); their difference is
  nonvanishing: `-0.008110` at x = 0.1, `-0.118034` at x = 1, `-0.042158` at x = 10.
- **U4** `nu_LC - nu_LQ = +0.384937 / +0.203820 / +0.042799` at `gN/a0 = 0.1 / 1 / 10`, so
  `M_c^LC(s) - M_c^LQ(s) = M_b(s)(nu_LC - nu_LQ) != 0` at every s: the round shape is not fixed until the form is
  chosen.
- **X1** QW7D's printed AQUAL-vs-LQ residual `x^3/(1+x)^2` is reproduced exactly under its own convention
  `x = g/a0` (residual 0); under `y = g_N/a0` the same statement reads `-(y*sqrt(y+4) - y... )` differently, as it
  must. No erratum; no departure.

## 5 · The grade (`QW9_G16P_SHAPE_RUN.out`, `_results.json`; both footings, never pooled)

PSR1's `mcm` grid: 380 x 332 cells, `dR = 0.100 kpc`, `dz` first 0.0050 kpc, box to ~3044 kpc;
`M_b = 6.646114e10 Msun`, `M_b(s < 8.122) = 4.909014e10`. Total field = baryon Newton + Newton of `rho_c`
(R1), or baryon Newton + the spherical enclosed-mass force (R2/R3). Comparator S1 = PSR1's exact AQUAL solve.

| shape | footing | q_rho | K_z(1.1) | d (2.2) | 43-row chi2 E1/E2 | V_c(R0) | dV_c | A\* | sigma | chi2/dof | M80/1e11 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **S1-EXACT** | canonical | 0.076188 | 92.394 | 11.82 | 215.5 / 179.7 | 215.32 | — | 1.1268 | -5.66 | 0.466 | 5.74 |
| | alt | 0.074147 | 96.977 | 13.90 | 303.9 / 252.5 | 220.53 | — | 1.0375 | -3.26 | 0.389 | 6.28 |
| **R1-M1** | canonical | **0.668248** | **68.677** | **1.035** | 67.43 / 54.65 | **196.51** | **-21.09** | **1.1904** | **-3.85** | 0.217 | 5.668 |
| | alt | **0.664038** | **69.627** | **1.467** | 64.04 / 52.08 | **199.07** | **-23.83** | 1.0974 | -1.44 | 0.258 | 6.195 |
| **R2-SPH-LC** | canonical | **1.000000** | **71.056** | **+2.116** | 53.7 / 44.0 | 215.22 | -2.38 | **1.1518** | **-4.95** | 0.358 | 5.697 |
| | alt | **1.000000** | **72.389** | **+2.722** | 51.7 / 42.6 | 220.26 | -2.64 | **1.0613** | **-2.54** | 0.296 | 6.227 |
| **R3-SPH-LQ** | canonical | **1.000000** | **67.991** | **+0.723** | 65.7 / 53.1 | **203.16** | **-14.45** | 1.2611 | -1.83 | 0.231 | 5.395 |
| | alt | **1.000000** | **69.046** | **+1.203** | 61.0 / 49.5 | **207.37** | **-15.53** | 1.1555 | +0.32 | 0.238 | 5.923 |

Full V_c rows (R0/20/30/40/50/60): R1 196.5/183.3/180.8/179.0/177.5/176.2 (can) and 199.1/189.4/187.9/186.5/185.2/184.1
(alt); R2 215.2/193.2/185.3/181.2/178.7/177.0 and 220.3/200.1/192.7/188.9/186.4/184.9; R3
203.2/181.2/175.5/173.0/171.7/171.0 and 207.4/188.0/183.0/180.8/179.7/179.1. The K_z(2 kpc) values are
79.28/80.90 (R1) — the M1 carrier fixes z = 1.1 kpc but not z = 2 kpc (5.8/6.6 errors, not a gated line here).

**Gates fired** (six gates per shape per footing; PASS only if all six pass):

| shape | canonical | alt |
|---|---|---|
| R1 | G1 q_rho, G3 V_c(R0), G4 A\\* | G1 q_rho, G3 V_c(R0) |
| R2 | G2 K_z, G4 A\\* | G2 K_z, G4 A\\* |
| R3 | G3 V_c(R0) **only** | G3 V_c(R0) **only** |

**Anchors that tie the lane to the record.** R1 reproduces QW6's committed M1 numbers to **0.000 %** on both
footings (q_rho and K_z): the 2D prediction is the same instrument. S1 reproduces QW6's exact field to 0.005 %
(92.394/96.977 vs 92.39/96.98) and its V_c(R0) 215.32/220.53 to 0.01 %. R2/R3 reproduce QW7D's S3-SPH numbers to
<= 0.022 % (K_z, V_c, A\\*). S1's q_rho 0.076188/0.074147 matches QW6's 0.0762/0.0741.

## 6 · Controls and twins

**Controls K1-K8** (`QW9_G16P_SHAPE_RUN.out`):

| control | result |
|---|---|
| K1 law off (`a0 x 1e-8`) | phantom and response at 1.07e-8 / 1.49e-8 (can), 1.08e-8 / 1.56e-8 (alt) of the live scales; line 1e-6 — **PASS** |
| K2 R1 solve residual | 6.80e-14 / 6.70e-14; line 1e-10 — **PASS** |
| K3 R1 vs QW6's committed M1 | q_rho and K_z both **0.000 %**; line 2 % — **PASS** |
| K4 S1 vs the record's CFG514 print and QW6's recomputation | QW6 leg **+0.005 % / -0.003 %** (PASS); CFG514 leg **+2.66 % / +2.30 %** (MISS) — see below |
| K5 grid ladder f = 1.5 vs 2.0 (R1) | dq +0.772 %/+0.782 %, dK_z -0.129 %/-0.148 %, dV_c -0.086 %/-0.099 %; max 0.78 %, line 2 % — **PASS** |
| K6 footing tag | |dq_rho| = 0.004210 > 1e-6; a0 tags printed separately — **PASS** |
| K7 round construction | analytic q_rho = 1.000000; grid-sampled 0.99688 / 0.99668 / 0.99839 / 0.99819; grid quadrupole <= 0.00166 — **PASS** |
| K8 R2/R3 vs QW7D's S3-SPH | max |dev| 0.022 %; line 2 % — **PASS** |

**K4 is unsatisfiable as frozen.** Its two targets — CFG514's printed `K_z = 90.0 / 94.8` and QW6's recomputation
`92.39 / 96.98` — differ by 2.66 % / 2.30 %, which is more than the 2 % line: no number can lie within 2 % of both.
The lane records this as a frozen-criteria defect (DEPARTURES D3), reads K4 in its coherent split form, and states
that the word does not rest on it: **K4a** (reproduce the instrument in use = QW6's exact field) **PASSES at
0.005 %**; **K4b** (the CFG514 print) **MISSES at 2.66 % / 2.30 %**, which is exactly the record's own documented
instrument gap (QW7D §4: "QW6's own recomputation is 2.6 % / 2.3 % above CFG514's print"). The control tally is
therefore **7/8 as frozen**, with the one miss being a criterion that cannot be met by any number. The word is a
negative (G16-OPEN); no claimed pass anywhere rests on a control.

**Twins T1-T4** (`QW9_G16P_SHAPE_TWINS.out`; each fails its frozen check on content, each control passes):

| twin | mutation | base | twin | verdict |
|---|---|---|---|---|
| T1 carrier length removed | `mu -> 100x` (lambda = 50 pc): the response degenerates to the phantom | q_rho 0.668248 / 0.664038 (check > 0.30 PASS) | **0.100348 / 0.097702** (check fails) | **DETECTED** |
| T2 swap footings | R1 with the alt a0, labelled canonical | tag dev 0 | **20.8509 %** (line 1e-6) | **DETECTED** |
| T3 flatten to spherical | the phantom replaced by its spherical average before smoothing | source quadrupole 0.85841 / 0.86194 (>= 0.50 PASS) | **0.00000** (content > 0.10 fails) | **DETECTED** |
| T4 law-form blind | the LQ round shape labelled LC | LC within 0.00 % of its target | **-4.31 % / -4.62 %** (line 2 %) | **DETECTED** |

T3's smoothed twin has q_rho 0.991577 / 0.991436 — it would pass G1 numerically, and only the content check (the
disc source's quadrupole) rejects it; that is the same trap QW6's D15 recorded, and the frozen check is what
catches it. T1's twin is the carrier length removed, not a literal "drop the mass term": the `mu -> 0` limit of
`mu^2(-lap+mu^2)^{-1}` is zero, not the phantom, so the honest content twin is the large-`mu` degeneration
(DEPARTURES D6).

## 7 · The exact obstruction (G16-P's clause, in three parts)

**(i) Provenance.** All three registered conditions collapse F1-F4 and give a unique shape, but every one is a
**READING**: R1 replaces the record's fixed-Q carrier EL with the linearized response (QW6's modelling step), and
R2/R3 replace it with the law's algebraic enclosed excess and *choose* a branch of F4. No condition in this lane is
**RECORD-ANCHORED** on all four slots, so G16-P's clause — "*an equation of the record* fixes the round shape" —
is not met even before the numbers. The record's own breaks stand as QW7D and the synthesis named them: K1 (the
one-sided Q-slot), K2 (no local 3D carrier equation, U3), K4 (the law-form fork, U4).

**(ii) The numbers.** Every collapsed, unique shape fires the row on both footings:
R1 fails **G1** (q_rho 0.668248/0.664038 < 0.70, by 0.031752/0.035962), **G3** (V_c(R0) -21.09/-23.83 km/s,
4.2x/4.8x the allowance) and **G4** on canonical (-3.85 sigma); R2 fails **G2** (+2.116/+2.722 errors) and **G4**
(-4.95/-2.54 sigma); **R3 fails G3 only** — V_c(R0) 203.16/207.37, **-14.45/-15.53 km/s**, 2.9x/3.1x the 5 km/s
line — the closest single miss in the whole registered set.

**(iii) The law-form fork is not collapsed by the record.** R2 and R3 are the same construction at the two forms
and they differ materially: K_z 71.06 vs 67.99 (4.3 %), V_c(R0) 215.2 vs 203.2 (12.1 km/s), A\\* 1.1518 vs 1.2611
(0.109). They fail **different** gates. F4 is therefore closed only *inside* a condition, by a choice; the record
does not fix it (SYNTHESIS K4). A future derivation that selects the form (or a Q-slot that supplies the fixed-Q
carrier) is the named opening.

**What would move the word.** A condition that (a) is record-anchored on F1 (supplies `Q` from the record's own
clock flow / moving bridge rather than replacing the EL) and (b) lands q_rho in [0.80, 1.00] with V_c(R0) inside
the 5 km/s allowance, K_z within 2 errors and A\\* within 2 sigma **on both footings**. On the record's numbers the
binding pair is (K_z, V_c(R0)): R1 fixes K_z at the cost of V_c; the round shapes pay K_z or V_c. D16's blind
grade remains the row's own decider in every case.

## 8 · Words

- **Lane word: G16-OPEN** — no registered condition's unique shape passes the frozen row on both footings; the
  obstruction is printed in section 7.
- "One stated theory condition collapses F1-F4 and fixes a unique shape": **PROVED (scope)** for R1, R2 and R3 —
  three single conditions, each with a unique shape (U1c for R1; U2 for R2/R3). The word is scoped to *these three
  conditions*; it is not a claim that no condition exists.
- "The collapse is an equation of the record": **STATEMENT FALSE** — every collapse is a READING (section 3);
  G16-P's provenance clause is not met.
- "The record's zero-new-parameter 2D prediction passes the G16-P row": **STATEMENT FALSE** — q_rho
  0.668248/0.664038 against the kill 0.70, V_c(R0) -21.09/-23.83 km/s, A\\* -3.85 sigma canonical; the K_z row
  (1.04/1.47 errors) and the mass row (5.668/6.195 e11, -1.38/-0.33 sigma) pass.
- "A round shape exists with no free function in the record": **REFUTED** — the round shapes are unique only under
  R2/R3, which are readings and a choice of law form; and they fire G2/G4 (LC) or G3 (LQ).
- G16-P itself: **NOT EVALUATED** (D16's data are absent); its equation clause is not met by any registered
  condition (section 7(i)).
- The closest miss: **OPEN (one gate)** — R3's V_c(R0) -14.45/-15.53 km/s, 2.9x/3.1x the frozen allowance.

## 9 · Scope and non-claims

IN: the collapse bookkeeping F1-F4; R1/R2/R3 on PSR1's `mcm` grid, both footings; U1-U4 exact; the frozen row;
K1-K8; T1-T4. OUT: D16 data; the pulsar rows; any change to `F[C,Q]`/`THEORY.md`/the sheet/tally; any gate word;
non-axisymmetric effects; dark-matter particles; pooled footings; any claim that R1/R2/R3 is an equation of the
record rather than a stated condition; any claim that A\\* here is DW1's own A\\*(profile) quantity; any K4b
agreement claim (it misses by the record's own instrument gap).

## 10 · Open steps (named for the next wave)

1. **The Q-slot from the record's own clock flow** (QW10_CLOCKFLOW / the moving bridge): the only route that would
   make R1's replacement a derivation rather than a reading. Until it lands, the carrier profile is data.
2. **A 3D carrier action whose spherical reduction is exactly (N4)/(N5)** (QW7D's open step 1): the nonlocal radial
   flux `F_s = -(1/s^2) int_0^s s'^2 W'(p) ds'` is the one construct that could turn the round continuation into a
   derivation.
3. **A derivation that selects the law form** (SYNTHESIS K4): R2 and R3 fail different gates; the fork is a
   criterion decision until derived.
4. **The (K_z, V_c) binding pair**: a carrier with a shorter effective length (N1's `mu_eff`) or a source that
   preserves the inner monopole is the named construction; it is a NEW model with a length, not a zero-parameter
   condition, and this lane does not grade it.
5. **D16** — the row's own decider, absent from the repository; the lane's SHAPE-PASS branch stays frozen for it.

## 11 · Compute and files

Run 142.5 s wall, single thread, 380 x 332 production grid, 286 x 250 ladder grid, 2 AQUAL Picard solves per
footing (14 iterations), the M1 sparse solves and the Poisson solves. Twins 59.0 s. Peak RSS not instrumented.
Files: `FROZEN_CRITERIA.md`, this `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `scripts/qw9_common.py`,
`scripts/qw9_sym.py`, `scripts/qw9_run.py`, `scripts/qw9_twins.py`, `scripts/qw9_check.py`, `qw9_sym.out`,
`QW9_G16P_SHAPE_RUN.out`, `QW9_G16P_SHAPE_results.json`, `QW9_G16P_SHAPE_TWINS.out`,
`QW9_G16P_SHAPE_twins.json`, `QW9_G16P_SHAPE_CHECK.out`, `twins/MUTATE.md`, `twins/controls/README.md`. `_scratch/` untracked, not committed. No absolute paths in committed outputs.

The checker recomputes the word and every gate from the committed JSON (38/38 PASS) and its `--mutate` arm flips
one expectation and exits 1.

Hypotheses actually used: PRX1 §7 (`c80879dc2c`); QW7D_G16_SHAPE (`c1865ea1a7` criteria, `d53cca508a` report);
QW6_G16_AXI2D (`c942a20497` criteria, `49108971f7` report); `astra_63_push/THEORY.md` `F[C,Q]` (`fbb4b0d5be`);
QW5_CARRIER_STATIONARY's Q-slot scope (`29de2a82b8`); PSR1's grid, census and solver (`ee61cf9023`); MKV1's
`mu = 198/Mpc` (`4db2d43d33`); CFG514's printed exact field (`68494b0bf4`); LFL1's bands (`8085f60556`); DW1's
DESI DR2 III anchors (`21748e1d74`); the Bovy & Rix table (`f33d4e86a9`); QW8_SYNTHESIS's K1-K4 (`e10fcc1406`).
Both footings reported separately; nothing pooled; nothing adopted; no gate word changed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
