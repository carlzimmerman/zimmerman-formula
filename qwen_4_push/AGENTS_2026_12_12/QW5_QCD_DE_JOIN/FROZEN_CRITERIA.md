# QW5_QCD_DE_JOIN — FROZEN CRITERIA

Committed alone, before any script, number, capture or build output exists in this folder.
Information only: adopts nothing, changes no gate word. kappa = 1/2 and the share 5.41 and L*
are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2),
never pooled, never averaged, never mixed. A negative result is a deliverable.

## 0. The frozen question

The framework's one beyond-standard-MOND prediction is a declining acceleration scale that
tracks the dark-energy density: `a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0))`. That prediction is
HOSTAGE to a background: it needs a rho_DE(z) that actually evolves. The record's published
numbers (1.01 / 0.87 / 0.74 at z = 1 / 2 / 3) were computed on a CPL (DESI DR2, w0 = -0.752,
wa = -0.86) background, which is a FIT, not a physical mechanism.

The candidate carrier tested here is the QCD-vacuum dark energy of Lee, van de Bruck,
Di Valentino, Van Waerbeke & Zhitnitsky (arXiv:2606.20036, ApJ 1012 172): "Evolving Dark Energy
Is Vacuum Energy After All". It is a **background-only** effect with no new propagating field
(paper Sec. II.3 last paragraph: "this model ... is purely a background effect"), which is
exactly the kind of object a coefficient a0(z) can sit on.

Q1  From the paper's OWN equations, compute rho_DE(z) and w_DE(z) at z = 0, 0.5, 1, 2, 3 on
    the paper's best fit (z_q = 0.68, Delta z_q = 0.82), at both ends of the paper's own Hbar
    range and at the Hbar values its own closure 1 = sum Omega_i implies.
Q2  Compute `a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0))` on THAT rho_DE(z); compare with the
    record's table (1.01 / 0.87 / 0.74), with the rival rising branch (a0 ~ cH: 1.79 / 3.03 /
    4.56) and with LambdaCDM (1.00); print the z = 3 number exactly.
Q3  Consistency: (a) do the record's own DESI DR2 rows (gamma(20-80), DW1, P-A) constrain this
    background at all, and is anything in them moved? (b) does QCD-DE supply the rho_DE that
    the record's a0(0) uses, i.e. the meV^4 scale?
Q4  The falsifiers: which observation separates QCD-DE from LambdaCDM from the framework's
    declining a0; and what the phantom-crossing signature does and does not leave in a0(z).
Q5  Twins must FAIL on content (drop beta; set w = -1; swap the footing); controls must pass.

## 1. Source equations used, quoted exactly (paper text, `_external_data/qcd_de_2026/lee_et_al_2606.20036.md`)

- Eq. (16): `H^2(z) = (8 pi G / 3) rho_t(z) + Hbar H(z) beta(z)`
- Eq. (17): `H(z) = (Hbar beta / 2) + sqrt[(Hbar beta / 2)^2 + (8 pi G / 3) rho_t(z)]`
- Eq. (19): `rho_DE = (3 Hbar H beta) / (8 pi G)`
- Eq. (20): `Hdot = H^2 / (2 H^2 - Hbar H beta) * [ Hbar H (d beta / d ln a) - 8 pi G (rho_t + P_t) ]`
- Eq. (22): `beta(z) = A_q / (1 + exp((z - z_q)/Delta z_q))`, `A_q` fixed by `beta(z = -1) = 1`
- Eq. (23): `a (d beta / d ln a) = beta (A_q - beta) / (A_q Delta z_q)`
- Eq. (8)/(9): `rho_DE_bar = c_H Hbar Lambda_QCD^3`; `Hbar = c_H (8 pi G Lambda_QCD^3)/3`,
  `rho_DE_bar = c_H^2 (8 pi G Lambda_QCD^6)/3`
- Eq. (10): `Lambda_QCD ~ 100 MeV`, `c_H ~ m_q/Lambda_QCD ~ (0.01 - 0.02)`, giving
  `Hbar ~ (0.56 - 1.12)e-33 eV = (26 - 53) km/s/Mpc`, `rho_DE_bar^(1/4) ~ (1.5 - 2.2)e-3 eV`
- Eq. (18): `2 Hdot + 3 H^2 = -8 pi G (P_t + P_DE)`

Everything below is derived from those equations and from the paper's own quoted parameters.
No equation is added, none is repaired, none is replaced. Where a printed equation is
ambiguous it is implemented in the reading that makes Eq. (16) and Eq. (18) agree, and the
discrepancy is reported (this is the C3 control).

## 2. Parameter arms (frozen before any number)

Central fit: `z_q = 0.68`, `Delta z_q = 0.82`, `H_0 = 67.74 km/s/Mpc` (paper's own full-combination
value), `Omega_r h^2 = 4.177e-5` (photons + 3.044 massless neutrinos; massive neutrinos folded
into matter; a sub-0.2 % convention choice at z <= 3). The closure is the paper's own:
`1 = Omega_m + Omega_r + Hbar beta(0)/H_0`, i.e. `Hbar = Omega_DE H_0 / beta(0)` with
`Omega_DE = 1 - Omega_m - Omega_r`. `Omega_m` is therefore the single shape parameter.

Word-bearing arms (the paper's own bracket for the QCD-DE model):
- **A1** `Omega_m = 0.306` (paper: late-time data, `-0.015/+0.019`) -> Hbar derived.
- **A2** `Omega_m = 0.373` (paper: CMB data, `-0.016/+0.040`) -> Hbar derived.

Info arms (the two ends of the paper's Eq. (10) scale bracket, each with Omega_m implied by
the same closure; these are NOT fit-consistent cosmologies and carry no word):
- **A3** `Hbar = 53 km/s/Mpc` (top of Eq. 10), **A4** `Hbar = 26 km/s/Mpc` (bottom of Eq. 10).

Robustness box (paper's 68 % interval, central +/- the quoted errors; INFO only, no word):
`z_q in {0.54, 0.68 +0.31 -> 0.99}` x `Delta z_q in {0.82 -0.18 = 0.64, 0.82, 0.82 +0.13 = 0.95}`.
The 3 x 3 grid is computed at z = 3 and its range of `a0(3)/a0(0)` printed.

Footings: the shape `R(z) = a0(z)/a0(0)` is footing-independent under the shared
`a0 = kappa c sqrt(G rho_DE(z))` law (the record's own reading, `A0ZB5_CRITERIA.md` sec. 0:
"the per-object a0 ... and its z-shape do not depend on which footing's a0 is used for the
level"). Each footing's ABSOLUTE column `a0_f * R(z)` is printed separately, at its own level.
No column is ever averaged with, substituted for, or rescaled into the other.

## 3. The checks and their frozen thresholds

**S1 SCALE (per footing, both reported).** The framework's a0(0) inverts to
`rho_req = 4 a0(0)^2 / (G c^2)`. The QCD-DE scale at c_H = 1 and Lambda_QCD = 100 MeV is
`Hbar(c_H=1) = 8 pi G Lambda_QCD^3 / 3`; the model's density at its own de Sitter fixed point is
`rho_dS(c_H) = c_H^2 8 pi G Lambda_QCD^6 / 3 = 3 Hbar(c_H)^2/(8 pi G)`. Report
`c_H_req = sqrt(rho_req / rho_dS(c_H=1))` per footing.
- PASS per footing iff `c_H_req` lies inside `[2/3, 3/2] x [0.01, 0.02]` = `[0.006667, 0.030]`.
  (The paper's footnote 3: "all numerical coefficients of order one ... can be absorbed by
  redefinition of a single dimensional parameter"; a factor 3/2 is NARROWER than the 1.47x
  spread the paper's own quoted `rho_DE^(1/4)` band already spans. One rule, both footings.)
- Printed beside it, no threshold: the tautological closure value (`Omega_DE^(1/4) rho_crit^(1/4)`),
  which is what any closing DE model supplies and carries no QCD information.

**S2 SHAPE (the comparison that matters).** `R(z) = sqrt(rho_DE(z)/rho_DE(0))` on arm A1 (primary)
and A2, versus the record's CPL DES5 template `R_rec(z)`, with `T = log10 R`:
- S2a PASS iff `|T_QCD - T_rec| <= 0.020 dex` at z = 1 AND at z = 2.
- S2b PASS iff `|T_QCD - T_rec| <= 0.050 dex` at z = 3.
  Thresholds are the record's OWN registered design ceilings (`A0ZB5_CRITERIA.md` sec. 5:
  tolerable drift 0.022 dex to z_max = 1.5 and 0.049 dex to 2.5, at 0.20 dex per-object
  scatter). A difference below them is not resolvable by the record's own registered survey
  design; a difference above them is a distinct prediction.
- S2c PASS iff `R(3) < 0.90` (the prediction DECLINES; this is the clause that separates the
  framework from LambdaCDM at 1.00 and from the rival rising branch).
- z = 0.5 is an INFO row at the same 0.020 dex, word-bearing nowhere (the record's table has
  no z = 0.5 entry; its template text does: +0.025 dex near z 0.5).
- The word-bearing word is the WORSE of A1 and A2 (no cherry-picking between arms).

**S3 W-CONSISTENCY (paper-internal).**
- S3a PASS iff the two independent routes agree: route A `w = -1 - (1/3) d ln rho_DE / d ln a`
  and route B `w = P_DE/rho_DE` from Eq. (18) with `Hdot` from Eq. (20), at every z on the
  grid, `|w_A - w_B| <= 1e-6 max(1,|w|)`. A disagreement means the paper's printed equations
  are not mutually consistent as implemented, and is reported as such.
- S3b PASS iff `w(0) > -1`, `w(3) < -1`, and exactly one crossing `w = -1` exists in `0 < z < 3`;
  the crossing redshift is printed and compared with the paper's own `z ~ 0.67`.
- INFO, no threshold: the paper's adiabatic condition Eq. (14), `(3/2)(H/Hbar)|1 + w_tot|`,
  evaluated on the same arms.

**S4 FOOTING SEPARATION.** PASS iff, at every z, `a0_alt(z)/a0_can(z) = 1.1312/9.3603` to
relative 1e-12 and each column's z = 0 value equals that footing's own a0(0). This is the
clause that a pooled or swapped footing fails.

**S5 THE RECORD'S OWN DESI DR2 ROWS.** Quoted, not rerun (they are z ~ 0 local tests):
`gamma(20-80 kpc) = -2.097 +- 0.147` (DESI DR2 III Table 4, 13 radii, 10,036 RRL+BHB halo
stars), framework kernel `-2.100`, paper's NFW `-2.002`, P-A constant `-2.000 +- 0.02`;
G157's kill (steeper than -2.05 at r >= 3 r_M = 30.63 kpc) does not fire; DW1 one-amplitude
fit 2.9 % / 2.7 % rms, `M(<80 kpc) = 6.36 (+0.53/-0.48)e11 Msun`,
`M200c = 1.19 (+0.14/-0.12)e12 Msun`, plateau `5.26e11 / 5.27e11 Msun` at A = 1 (G239).
- The frozen statement is a LOGICAL one, not a pass: these three rows are 20-80 kpc, z ~ 0
  tests of the kernel and the baryon amplitude. They contain no z-evolution information, so
  no DE background can pass or fail them. The word for this row is **NOT EVALUATED (no
  z-evolution content)**, and QCD-DE neither earns nor loses anything on it.
- One CHEAP quantitative check IS frozen (C5 below): how far a 3.5 % shift in a0(0) (the
  largest shift any A1/A2 arm implies) moves `gamma` at fixed radius through the record's own
  kernel formula `gamma(r) = -(2 + r_M/(2r))`, `r_M = sqrt(G M_b/a0)`. Threshold: `|Delta gamma| <= 0.01`,
  i.e. <= 7 % of the 0.147 measurement error, so the rows cannot see it.

## 4. The words, mechanically

- **SUPPLIES THE FRAMEWORK'S rho_DE(z)**: S1 PASS on BOTH footings AND S2a AND S2b AND S2c AND
  S3a AND S3b AND S4 PASS.
- **PARTIAL (where)**: not SUPPLIES and not INCOMPATIBLE; the failing clauses are named with
  their numbers, and each passing clause is named with its number.
- **INCOMPATIBLE (numbers)**: S1 FAILS on BOTH footings, OR S2a fails at BOTH z = 1 and z = 2 by
  more than 2x its threshold, OR S2c fails (R(3) >= 0.90, i.e. no decline).
- Nothing else is a word. Sub-clause labels (S1/S2a/S2b/...) are reported verbatim so the
  parent can re-read any single clause.

## 5. Controls (all must pass before any word; a failure stops the lane at NOT EVALUABLE)

- **C1** CPL reproduction: the pipeline's rho_DE(z) on the record's own CPL (w0 = -0.752,
  wa = -0.86) must give `R = 1.0088 / 0.8622 / 0.7373` at z = 1 / 2 / 3 to `5e-4`, i.e. the
  record's published 1.01 / 0.87 / 0.74.
- **C2** LambdaCDM: `w = -1` gives `R(z) = 1` exactly (1e-12) at every z, on the same machinery.
- **C3** the two w routes agree at every grid point (S3a's own condition, run as a control too).
- **C4** paper-internal closure: Eq. (9)/(10) at `c_H = 0.01 / 0.02`, `Lambda_QCD = 100 MeV`
  reproduces `Hbar = 26 / 53 km/s/Mpc` and `rho_dS^(1/4) = 1.5 / 2.2e-3 eV` to 5 %.
- **C5** z ~ 0 insensitivity of the record's DESI rows to a 3.5 % a0(0) shift (S5's cheap check).
- **C6** Eq. (17) residual: `|H^2 - (8 pi G/3) rho_t - Hbar H beta| / H^2 <= 1e-12` at every z.
- **C7** law round-trip: `a0 = (c/2) sqrt(G rho_req)` reproduces each footing's a0 from its own
  `rho_req = 4 a0^2/(G c^2)` to 1e-14, and `c H_Lambda / Z` with `Z = 2 sqrt(8 pi/3)` agrees with
  `(c/2) sqrt(G rho_DE)` for `rho_DE = 3 H_Lambda^2/(8 pi G)` to 1e-12.
- **C8** the record's rival column: `a0 ~ cH(z)` on the record's CPL background with
  `Omega_m = 0.32` (the value the record's own table implies) reproduces 1.79 / 3.03 / 4.56 to 2 %.
- **C9** Eq. (23) as printed equals the numerical `a d beta/d ln a` to 1e-10 at every z.

## 6. Twins (each MUST fail on content; a twin that passes means these criteria are wrong)

- **T1 DROP beta**: `beta(z) := 1` (the unsuppressed `rho_DE = 3 Hbar H/(8 pi G)`). Must FAIL
  S2c and S2a/S2b — the model then rises with H like the rival branch.
- **T2 W = -1**: force `w_DE := -1` everywhere (LambdaCDM's equation of state) while keeping the
  QCD density. Must FAIL S3b (no crossing, `w(3) = -1` is not `< -1`).
- **T3 SWAP THE FOOTING**: score the canonical column with the alt level. Must FAIL S4.

## 7. Witnesses (non-vacuity)

- **W1** a non-vacuous realising model exists: the C1 CPL row and the QCD central fit are both
  computed, printed and shown to satisfy the clauses they are claimed to satisfy.
- **W2** the decline clause S2c is not vacuous: T1's `beta = 1` model is an explicit member of
  the equation class that FAILS it (a witness that the clause can fail).
- **W3** the z = 3 miss (if any) is not a property of the whole 68 % box: the box's extreme
  corner is printed beside the central value, so the parent can see whether the paper's own
  uncertainty contains a passing background.

## 8. Failure rules

- Any control C1-C9 fails -> **NOT EVALUABLE**, run printed, no word.
- Any twin passes -> the criteria are wrong: recorded as a D-item in `DEPARTURES.md`, and the word
  is withheld until the criteria are re-frozen.
- Any number that cannot be computed from the paper's own equations (as opposed to fitted, or
  invented) is printed as NOT COMPUTED, never as a guess.

## 9. Files (this lane)

`FROZEN_CRITERIA.md` (this), `qcd_de_join.py`, `qcd_de_join.out`, `qcd_de_join_results.json`,
`twins/` (T1-T3 captures), `controls/` (independent checker + capture), `REPORT.md`,
`DEPARTURES.md`, `SOURCES.md`. Scratch stays in `_scratch/`, untracked.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
