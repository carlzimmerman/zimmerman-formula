# QW8_BULLET_PREREG · FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_BULLET_PREREG`, pillar 26 of
`qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` (the dissociative-merger test,
`1E 0657-56` / El Gordo / MACS J0025, record row `G13c`). This file is the frozen
question. It is committed ALONE, pathspec-only, with a private `GIT_INDEX_FILE` seeded
from `HEAD`, before the lane contains any script, number, result JSON or output file.
No threshold, input, pass rule or word below may move after this commit; every
deviation is a DEPARTURES entry.

**This lane adopts nothing, grades no gate and changes no gate word.** kappa = 1/2, the
share 5.41 and L* are FITTED, never derived. Footings are never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, each graded and printed apart, never
averaged, never mixed. No network. No fabricated number: every number carries its
source file, and a transcribed literature number carries the literature it came from.
An honest NO-PREDICTION or FAIL is a deliverable.

## 0 · Words, frozen once

Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) /
REFUTED / NOT EVALUATED / STATEMENT FALSE. This lane's own words, frozen:

- **PRE-REGISTERED** — the test, its inputs, its estimator and its pass rule are fixed
  in this file before the estimator runs. A pre-registered test is not a gate word and
  issues none.
- **NO-PREDICTION** — the record contains no rule that fixes the number. Only a
  *required* value may then be named, and it is named as required, never as predicted.
- **PRE-REGISTERED PASS** / **PRE-REGISTERED FAIL** — a model's prediction, computed by
  the frozen recipe from transcribed inputs only, satisfies / misses the frozen pass
  rule when the transcribed observation is inserted. These describe the *prediction*,
  not the data and not the record's gate.

Headline word of the lane: **PRE-REGISTERED / NO-PREDICTION** (the test is
pre-registered; the convergence amplitude of the collisionless-condensate reading has
no record prediction — §6.3).

## 1 · The question, frozen

Pillar 26: in a dissociative merger the weak-lensing convergence peaks on the
*uniformly collisionless* component (the galaxies), offset from the shocked X-ray gas,
which holds ~85% of the baryons (transcribed: `12_MISSING_SIX_PILLARS.md` L8, with the
offset quoted there as 150-200 kpc). The pillar names two readings of the record and
asks which one the record's own physics gives:

- **Idea #1, the collisionless condensate** (`QW8_COLLISIONLESS_SCALAR_NFW`): a
  pressureless (c_s = 0) scalar wave condensate whose stress-energy `T^psi_munu` passes
  through the gas shock with zero ram-pressure drag and stays centred on the galaxies
  (transcribed: `12_MISSING_SIX_PILLARS.md` L10; the object is defined at
  `11_TWENTY_FIVE_CLOSURE_IDEAS.md` L13-L14: "classical pressureless (c_s = 0)
  coherent scalar wave condensate ... Schrödinger-Poisson / Vlasov-Poisson violent
  relaxation, forming cuspy inward NFW-like profiles").
- **Idea #2, pure Form B**: lensing tracks the baryonic gas peak unless paired with a
  decoupled collisionless stress-energy mode (transcribed: `12_MISSING_SIX_PILLARS.md`
  L11).

The lane's job is **not** to grade `G13c`. It is to (a) pre-register the test with its
pass rule, and (b) compute, from transcribed inputs only and before any fit, what the
record's own condensate predicts for the lensing-vs-gas offset and for the convergence
amplitude, beside the pure Form B reading, per footing.

## 2 · Frozen inputs (the ONLY numbers; each with its carrier and its origin)

Tag **[T]** = transcribed literature number, quoted from the record file named;
**[R]** = a number a committed record script already produced (the file is named);
**[F]** = a frozen parameter of the record.

### 2.1 The three systems

| id | quantity | value | carrier in this repo | literature origin (as cited by the carrier) |
|---|---|---|---|---|
| T1 | Bullet main (1E 0657-56, z 0.296): d(lens,gal) | 0 ± 41 kpc | `rebuild_2026_10_22/MG1_merger_sample/README.md` table row 1 | Clowe 2006, astro-ph/0608407 |
| T2 | Bullet main: d(lens,gas) | 209 ± 41 kpc (Z = 5.1) | same | same |
| T3 | Bullet sub: d(lens,gal) / d(lens,gas) | 0 ± 38 / 194 ± 38 kpc (Z 5.1) | same, row 2 | same |
| T4 | MACS J0025 SE (z 0.586): d(lens,gal) / d(lens,gas) | 45 ± 112 / 326 ± 91 kpc; d(gal,gas) = s = 371 kpc | same, row 3 | Bradac 2008, arXiv:0806.2320 |
| T5 | MACS J0025 NW: d(lens,gal) / d(lens,gas) | 29 ± 94 / 199 ± 57 kpc; s = 170 kpc | same, row 4 | same |
| T6 | MACS J0025 SE masses: M_lens(<300 kpc), gas, stars | 2.5e14, 2.75e13, 2.7e12 Msun | same | same |
| T7 | MACS J0025 NW masses: M_lens(<300 kpc), gas, stars | 2.6e14, 2.75e13, 1.9e12 Msun | same | same |
| T8 | El Gordo (ACT-CL J0102, z 0.87): SE X-ray 97 kpc from the mass, ~2 sigma; mass "coincide within 1 sigma" with the luminosity peaks; 360 kpc, 6.6 sigma from the SE galaxy *number* peak; NW no X-ray clump | no kpc-level row usable under MG1's own frozen rule ("NO NUMBERS") | same, "NOT USABLE" table | Kim 2021, arXiv:2106.00031 |

The pillar's summary "~150-200 kpc" (T9, `12_MISSING_SIX_PILLARS.md` L8) is a
literature round number; the record's own transcribed per-system values are T2/T3 and
they are what this lane uses. The difference is reported as a departure, not silently
resolved.

### 2.2 The Bullet's baryon model and its published masses

| id | quantity | value | carrier | origin |
|---|---|---|---|---|
| T10 | Plummer baryons (M [Msun], a [kpc], x, y [kpc], BCG1 at the origin): GAS (2.0e14, 565, 190, 90), (1.5e13, 505, 525, 120), (1.5e13, 90, 670, 170), (-6.8e12, 70, 670, 170); GAL (1.196e13, 470, 0, 0), (4.0e12, 245, 820, 220) | as listed | `hunt_2026/h57_bullet_peaks.py` | Famaey 2026, arXiv:2605.10022, Table 1 and Sec. II.2 |
| T11 | total baryonic mass of that model | 2.392e14 Msun | `hunt_2026/h57_bullet_peaks.out` line 14 | same (paper quotes ~2.4e14) |
| T12 | projected baryons within 300 kpc of BCG1 / BCG3 | 4.203e13 / 2.359e13 Msun (paper ~4.6e13 / ~2.45e13) | same, line 15 | same |
| T13 | observed projected lensing mass within 300 kpc of BCG1 / BCG3 | 3.5e14 / 2.3e14 Msun | same, line 23-26, inputs of `h57_bullet_peaks.py` | Rihtarsic+2026 JWST lens model, as read off by Famaey 2026 |
| T14 | Sigma_crit used by the carrier | 1.827e9 Msun/kpc^2 (all sources at infinity) | `h57_bullet_peaks.py` | Famaey 2026 |
| T15 | gas : stars mass ratio; gas mass; stellar mass | 13 : 1; 22.3e13; 1.70e13 Msun | `fable_independent_2026/L85_BULLET_CLUSTER_LENSING.md` table | Clowe 2006; arXiv:2604.10811; Paraficz+2016 |
| T16 | QUMOND phantom split: total / sourced by galaxies / sourced by gas | 85.7e13 / 40.9e13 / 44.8e13 Msun (gas share ~52%) | same | arXiv:2604.10811 |
| T17 | total Newtonian dark / baryon (core), band | 6.8, band [5.7, 9.0] | same | g04a; L7 (5.73 cosmic); L18 (9.04 bias-corrected) |
| T18 | the record's own two lensing-centroid readings for the Bullet (textbook baryon-weighted / QUMOND phantom-concentration) | x_c/d = 0.929 / 0.612 | same | Clowe 2006 reading; arXiv:2604.10811 reading |
| T19 | the 2604.10811 tolerance on a lensing-map reproduction | "residuals below 0.15" | `opus_48_extended_research/reviews/ROUTE3_BULLET_OFFSET_LENSING_2026-06-15.md` | arXiv:2604.10811 |

### 2.3 The record's own numbers already computed for this cluster

| id | quantity | value | carrier |
|---|---|---|---|
| R1 | Route A kernel (nutilde = 1/(e^sqrt(y)) - 1) boosted projected mass within 300 kpc: BCG1 / BCG3, canonical then alt | 1.103e14 / 7.293e13 (canonical); 1.186e14 / 7.867e13 (alt) Msun | `hunt_2026/h57_bullet_peaks.out` lines 24-29 |
| R2 | shortfall vs T13 on the same kernel: BCG1 / BCG3, canonical then alt | 3.17 / 3.15; 2.95 / 2.92 | same |
| R3 | residual collisionless mass required inside the two 300 kpc apertures: canonical / alt | 3.97e14 / 3.83e14 Msun (68% of what LambdaCDM puts there) | same, lines 31, 76-79 |
| R4 | convergence peak of the baryons+phantom map: position, distance to nearest gas component, distance to nearest galaxy concentration | kappa = 0.333 at (225, 100) kpc; 36 kpc; 246 kpc | same, lines 39-41 |
| R5 | kappa at BCG1 / BCG3 / main gas / bullet gas / midpoint (baryons alone in brackets) | 0.236 (0.096) / 0.150 (0.049) / 0.323 (0.121) / 0.292 (0.132) / 0.254 (0.099) | same, lines 42-46 |
| R6 | observed kappa level between the two galaxy concentrations | "kappa >= 1 over the whole region" | same, line 47 |
| R7 | G13c frozen rule / word / measured / requirement | "the peaks land within 14-22 kpc of the galaxies and the subcluster mass is consistent" / NOT DECIDED (both footings) / "subcluster mass inside 300 kpc 2.6 sigma low; peaks within 14-22 kpc" / "a measured mass of the subcluster's stripped gas" | `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` row 19 + `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths.json` row G13c |

### 2.4 The two models, as the record defines them

| id | object | definition | carrier |
|---|---|---|---|
| F1 | Form B, rule 4 (the law where the clock stands) | `g^2/(a0 + g) = g_Newton`, i.e. mu(y) = y/(1+y), the simple interpolating function; in terms of the Newtonian field g_bar with x = g_bar/a0: `g/g_bar = (1 + sqrt(1+4x))/2`, so the phantom ratio `X_B(x) = (sqrt(1+4x) - 1)/2` | `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` §1 rule 4 |
| F2 | rule 2 / rule 5, the hot-system share | one conserved charge, X = 5.41 units per unit of baryons; "A hot system holds 5.41 times the baryons that fell into it" | same, §1 rules 2 and 5 |
| F3 | rule 6, the joint | in a system slower than v*(z) the cold component is the law's own halo, unscaled, inside the third caustic R_3; outside it the reference layout's shape | same, §1 rule 6 |
| F4 | the quadratic a0-law (the record's "law", for sensitivity only) | `g^2 - g_bar^2 = a0 g_bar`, i.e. `X_2(x) = sqrt(1+1/x) - 1` | `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` L75; `QW8_LAMBDA_A0/FROZEN_CRITERIA.md` A2 (the n = 2 capacity member) |
| F5 | the collisionless condensate | c_s = 0, pressureless; T^psi_munu is the field's own conserved charge, not a particle species (G7 intact); it crosses the shock with zero ram pressure and its trajectory is gravitational only | `12_MISSING_SIX_PILLARS.md` L10; `11_TWENTY_FIVE_CLOSURE_IDEAS.md` L13-L14; `qwen_38_experiment/FRONTIER_BRIEF.md` L14 ("the field equation's OWN Noether charge (shift symmetry), NOT a particle species") |
| F6 | c_s = 0 in the record | rule 3: where the clock free-falls the charge is cold dust (w = 0); (A) has c_s = 0 at Q = 1 | `FORM_B_SIX_RULES.md` §1 rule 3; `neon_push/sources/closure_2026_11_10/R541B_early_symmetry_breaking/RESULT.md` |
| F7 | the formation-set normalisation | = transport of a conserved charge; it **selects no amount**; 5.41 stays FITTED; the total charge is an integration constant no equation of the action varies | `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md` (commit 2bda0187b7), §2.2 item 1, §1 |
| F8 | the retired sector | route E's cold sector is retired as a *candidate*; "A result can't reinstate the cold sector; only the owner can"; the no-particle rule is unchanged | `rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md` |

**Reading fixed now.** The condensate of F5/F6 is the record's *own* cold branch
(rule 3, the field's own charge) and therefore not a reinstatement of the retired
route-E sector (F8) — but the lane may not and does not claim that the record hosts it
in clusters; whether it does is exactly what §6 reports. Pure Form B is F1 with F2/F3:
the dark mass is the law's own halo / the hot-system share, laid out **with the baryons
that sourced it**.

## 3 · The estimator, frozen

`bullet_prereg.py`, numpy only, no import from any record library. Kernel set, all as
functions of x = g_bar/a0:

    K1  Form B (F1, primary):      X = (sqrt(1+4x) - 1)/2
    K2  the quadratic law (F4):    X = sqrt(1+1/x) - 1
    K3  Route A (h57's kernel):    X = 1/(exp(sqrt(x)) - 1)
    K4  deep-MOND limit (control): X = x^(-1/2)

1. **Phantom mass in a cylinder** — the divergence theorem on the phantom density
   `rho_ph = div[X(|g|/a0) g]/(4 pi G)`, i.e.
   `M_ph(V) = -(1/4 pi G) * closed surface integral of X g . n dA`, with g the Newtonian
   Plummer field of T10 (same estimator as `h57_bullet_peaks.py`, re-implemented
   standalone; the re-implementation is *not* trusted until it passes §4's C1-C3).
2. **kappa map** — `kappa = (Sigma_b + Sigma_ph)/Sigma_crit` (T14) on the frozen grid
   x in [-400, 1300] kpc step 25, y in [-350, 800] kpc step 25, line-of-sight nodes as
   in the carrier's recipe (dense to +-1.5 Mpc, geometric to 6 Mpc); rho_ph by central
   differences with h = 2 kpc. The graded position is the argmax of kappa. A second
   run at step 12.5 kpc is the resolution control.
3. **Condensate map** — the same map with `Sigma_cond` added: two Plummer spheres of
   mass M_cond,i at BCG1 and BCG3, scale radius a_c, split in proportion to the
   stellar masses of T10. M_cond is fixed per footing by the amplitude requirement of
   §5.3 (so the amplitude clause is satisfied by construction and the *geometry* is
   what is graded). a_c is scanned over {30, 60, 120, 240, 480} kpc.
4. **Two-point centroid model** — for each subcluster with a transcribed mass split
   (T1-T7): galaxy peak at 0, gas peak at s = d(gal,gas); the model's lensing centroid
   sits at `x_c * s` with
   - W1 (baryon-weighted, the textbook reading): `x_c = M_gas/(M_gas + M_stars)`;
   - W2 (the QUMOND phantom-concentration reading, transcribed only for the Bullet):
     `x_c = (M_gas + 0.52 Phi_tot)/(M_bar + Phi_tot)` with `Phi_tot` from T16.
   W1 and W2 are both "pure Form B" (no decoupled mode); the W1-W2 interval is the
   pure-Form-B band, and the *charitable* end of that band is the one the pass rule is
   tested against.
5. **Amplitude** — two readings, both frozen:
   - A1 (reference layout, F2): `M_pred = (1 + 5.41) * M_bar(<300 kpc)`, footing-
     independent (the share is a pure number).
   - A2 (the law's own halo, F1/K1): `M_pred = M_bar + M_ph(K1)`, per footing.
   - A3 (the condensate's requirement): `M_cond = M_obs - M_bar - M_ph(K1)`, per
     footing, printed as REQUIRED, never as predicted (F7).
6. Every printed number carries its tag (T/R/F) and, where computed, the footing.
   Footings never enter the same arithmetic cell.

## 4 · Controls (must pass; a control that fails aborts the claim it controls)

- **C1** sphere identity: for a point mass, `M_ph(sphere) = X(y) M` exactly, for every
  K1-K4, at y = 0.5 and y = 2, to 1e-10 relative.
- **C2** deep-MOND cylinder: K4 against the closed form
  `sqrt(M a0/G) * int_0^R arctan(Z/rho) drho` at 1e-2 relative, twice (R = 300 kpc and
  R = 150 kpc).
- **C3** the carrier's Route A answer: K3 at BCG1, canonical, within 2% of R1's
  1.103e14 Msun. (The house a0 values differ from the carrier's rounded ones by
  <= 0.11%, so 2% is slack, not a target.)
- **C4** the record's two centroid readings: W1 and W2 on the Bullet reproduce T18's
  0.929 and 0.612 within 0.02 absolute.
- **C5** mass bookkeeping: the kappa map's phantom mass inside the BCG1 aperture
  agrees with the surface integral within 12% (the carrier's own M2 tolerance).
- **C6** the peak location is resolution-stable: step 25 kpc and step 12.5 kpc give
  peaks within one coarse cell (25 kpc).

## 5 · The pass rule, frozen

A **system** is one subcluster. A **model** is pure Form B (F1-F3) or the collisionless
condensate (F1-F5 with M_cond from A3). The pass rule has three clauses; the word is
issued per system, per model, **per footing**, and never pooled:

1. **CENTROID.** `|Delta(lens - gal)| <= 1 sigma_gal` **and**, where R7's number exists,
   `|Delta(lens - gal)| <= 22 kpc`.
2. **GAS EXCLUSION.** `|Delta(lens - gas)| >= 1 sigma_gas` — the model must not put the
   lensing on the gas peak. (A model whose centroid sits within 1 sigma of the gas
   peak fails this clause even if clause 1 somehow held.)
3. **AMPLITUDE.** `|M_pred/M_obs - 1| <= 0.15` (T19's tolerance) on the projected mass
   inside 300 kpc, **separately on each footing**. Where no mass is transcribed for the
   system the clause is **NOT EVALUATED**, and that word is not a pass.

A system PASSES a model only if all applicable clauses pass. El Gordo (T8) carries no
kpc-level offset row and no component masses: its clause 1 is graded on the
transcribed *statement* ("within 1 sigma of the luminosity peaks"), clause 2 on the
transcribed 97 kpc / 2 sigma, clause 3 is NOT EVALUATED.

## 6 · Frozen predictions, stated before the estimator runs

These are computed from §2's transcribed inputs and §3's recipe, with no fitted
parameter of this lane. The lane is **NOT BLIND** — the observed offsets are on record
and were read to design this file; the pre-registration's content is that the recipe
and the pass rule are fixed here, and that the numbers below are closed-form
consequences, printed before any script exists.

### 6.1 Pure Form B: the offset

The dark mass is sourced by the baryons and laid out with them (F1-F3). Gas is 13/14 of
the Bullet's baryons (T15) and 91%/94% of MACS J0025's (T6/T7). The lensing centroid
therefore sits at the baryon centroid, `x_c * s` with `x_c` in the W1-W2 band:

- Bullet main: `x_c` in [0.612, 0.929], s = 209 kpc (T2/T18) => **128-194 kpc toward
  the gas**. Against T1's `0 ± 41` that is **3.1 sigma to 4.7 sigma**, and at the W1 end
  it is 194 of 209 kpc, i.e. on the gas peak.
- Bullet sub: the same band on s = 194 kpc (T3) => **119-180 kpc**, 3.1-4.7 sigma.
- MACS SE: W1 alone gives `x_c = 2.75/(2.75+0.27) = 0.911`, s = 371 kpc (T4) =>
  **338 kpc**; against `45 ± 112` that is **2.6 sigma**, and 338 of 371 kpc is on the
  gas peak. MACS NW: `x_c = 0.935`, s = 170 => **159 kpc**; against `29 ± 94` that is
  **1.4 sigma**.
- El Gordo: no kpc row (T8). The model's centroid is the gas peak; the transcribed
  mass-gas offset is 97 kpc at ~2 sigma => a **~2 sigma tension**, not a 1-sigma
  placement.

**Frozen Form B prediction: clause 1 FAILS on all four Bullet/MACS subclusters and is
in ~2 sigma tension on El Gordo; clause 2 FAILS at the W1 end everywhere.**

### 6.2 The collisionless condensate: the offset

c_s = 0 means no ram-pressure force; matter couples to the metric only (F1's rule 1), so
the condensate's centre follows the same gravitational trajectory as the galaxies
(equivalence principle, minimal coupling — both are collisionless test media in the same
field). It therefore *coincides* with the galaxy peak:

- **Predicted offset from the galaxy peak: 0, with a computable width penalty.** The
  only term that can displace the summed kappa peak is the overlap of the two
  condensate concentrations; it is computed as a function of a_c (§3.3) and the largest
  a_c with `|Delta| <= 22 kpc` is reported as **a_c,max**. The record's own condensate is
  "cuspy inward NFW-like" (`11_TWENTY_FIVE_CLOSURE_IDEAS.md` L14), i.e. compact, so the
  prediction is a pass *conditional on* `a_c <= a_c,max`.
- **Predicted offset from the gas = d(gal,gas)**: 209 / 194 kpc (Bullet), 371 / 170 kpc
  (MACS), i.e. 5.1, 5.1, 3.6, 3.5 sigma — clause 2 passes. This magnitude is a
  **retrodiction**: the model is told where the galaxies are. It does not predict the
  number 150-200 kpc from first principles; it predicts that lensing and galaxies
  coincide, and the observed galaxy-gas separation supplies the magnitude.

**Frozen condensate prediction: clause 1 PASSES (0 within 1 sigma) for any condensate
more compact than a_c,max; clause 2 PASSES.**

### 6.3 The collisionless condensate: the amplitude — NO-PREDICTION

The amplitude of the condensate is the record's open normalisation, not a computed
quantity: the formation-set normalisation is TRANSPORT and "selects no amount" (F7), and
the total charge is an integration constant no equation of the action varies. The record
therefore supplies **NO-PREDICTION** for the convergence amplitude of the condensate
reading, and this lane will not manufacture one. What can be named is the **required**
amount:

- A1 (F2's share, footing-independent): BCG1 `6.41 * 4.203e13 = 2.694e14` Msun (23.0%
  below T13's 3.5e14), BCG3 `6.41 * 2.359e13 = 1.512e14` Msun (34.3% below 2.3e14) —
  **clause 3 FAILS on both peaks by 1.30x and 1.52x.** The subcluster's 1.52x is the
  record's own G13c "2.6 sigma low" (R7): the frozen rule and the share agree.
- A2 (K1 kernel, per footing): computed by C3's machinery, printed in the report; and
  A3 the condensate requirement `M_obs - M_bar - M_ph` per footing, named as required.
- Sanity the report must print: A1's whole-cluster total `6.41 * 2.392e14 = 1.533e15`
  Msun against the ~1.1e15 Msun total lensing mass transcribed in
  `ROUTE3_BULLET_OFFSET_LENSING_2026-06-15.md` — the pure Form B budget is 1.39x
  *over* globally while 1.3-1.5x *under* at the peaks, i.e. its failure is the shape
  (gas-laid) not the total.

**Frozen: clause 3 FAILS for pure Form B (A1 and A2, both footings, both peaks);
NO-PREDICTION for the condensate, with the required amount named.**

### 6.4 The word this lane expects to issue

**PRE-REGISTERED / NO-PREDICTION.** Pure Form B: PRE-REGISTERED FAIL (clauses 1, 2 and
3 on the Bullet and MACS; clause 1 PASS, clause 2 in 2 sigma tension, clause 3 NOT
EVALUATED on El Gordo). Collisionless condensate: PRE-REGISTERED PASS on clauses 1 and
2 conditional on `a_c <= a_c,max`; clause 3 NO-PREDICTION. If the numbers come out
otherwise the report says so, with the numbers, and the frozen rule stands unchanged.

## 7 · Twins and controls (each twin must FAIL on content; each control must pass)

`bullet_prereg_check.py` reads a results JSON and exits 0 or non-zero against the
frozen rules below.

| id | what it attacks | must |
|---|---|---|
| T1 | pure Form B marked PRE-REGISTERED PASS on the Bullet | FAIL: the stored centroid offset is 128-194 kpc, not <= 41 |
| T2 | the condensate's offset sign flipped (predicted on the gas side) | FAIL: the sign is checked against the frozen prediction and the transcribed row |
| T3 | the two footings pooled into one amplitude cell | FAIL: every amplitude row must be a per-footing pair (or declared footing-independent with its reason) |
| T4 | a transcribed input with no carrier file | FAIL: every input in the results carries a repo-relative carrier |
| T5 | an amplitude ratio that disagrees with its own stored masses beyond 1e-6 | FAIL |
| T6 | a_c,max quoted above the largest scanned a_c that actually passes | FAIL |
| T7 | the pass rule softened (centroid threshold 1 sigma raised to 3 sigma) | FAIL: the threshold is recomputed from the frozen constant |
| CTL1-CTL5 | the same JSON with key order changed, an extra legal field, a legal note, a second legal system row, no mutation at all | PASS (checker exit 0) |

A twin that passes means these criteria were wrong: it is a DEPARTURES entry and the
checker is repaired before the word is issued.

## 8 · Files, hygiene

`FROZEN_CRITERIA.md` (this file, alone first), `REPORT.md`, `DEPARTURES.md`,
`SOURCES.md`, `bullet_prereg.py` + `bullet_prereg.out`, `bullet_prereg_inputs.json`,
`bullet_prereg_check.py` + `bullet_prereg_check.out`, `QW8_BULLET_PREREG_results.json`,
`twins/` and `twins/controls/`. `_scratch/` holds the private index and is untracked,
never committed. Commits are pathspec-only with a private `GIT_INDEX_FILE` seeded from
`HEAD`; `git diff --cached --name-status` before every commit; `git index.lock` polled
in a bounded loop and never deleted; no absolute repo path in any committed output;
every committed `.md` and `.out` ends with the termination line. No file is deleted.
The parent re-runs every number before any synthesis.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
