# Where the work went wrong since 2 December 2026 — an audit

30 December 2026. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and
L\* are FITTED; the two footings (canonical / alt) are never pooled. Cold dark energy, never a
particle.

**Scope.** I read the record from the Gaia DR4 scoring of 2 December to the CAE1 errata of 30
December: the top of `README.md`, `STANDING.md`, `RETRACTIONS.md`, the `ALL_LANES` pages, the lane
folders cited below, the hand-off of 28 December, and `reviews/framework_audit_2026_12_30/`. I
re-derived or re-ran every arithmetic item that can be checked quickly; the scripts are in
`scripts/` and the outputs in `outputs/`. A finding is a place where a careful reader is entitled
to hesitate, not a verdict on the programme. Where the record already says it, I say so.

---

## 0. The short version

Three different kinds of thing have been called "wrong" in this record, and they should be kept
apart:

1. **Admitted errata** — a claim was made, later withdrawn by the record itself. These are already
   in `RETRACTIONS.md` or in a lane's page. I list them so that no summary keeps quoting the old
   versions (Section 1).
2. **Audit catches** — a result's printed word is stronger than its own rules, code or saved runs.
   The 26 December audit (`WRD1`) found 24 such lanes; the 30 December review found more. I
   re-verified the two arithmetic ones and the seven-cell comparison (Section 2).
3. **Structural problems** — no one lane erred, but the programme's summaries, conventions or
   search space are built so that a wrong result would look right. These are the expensive ones
   (Section 3). The findings are:

   | | finding | one line |
   |---|---|---|
   | **F-01** | EVP1 graded seven cells without matching runs | the T8-vs-form-B count advantage disappears (12 vs 12 ok, 5 vs 5 failed, 3 vs 1 never run) |
   | **F-02** | the LTS3/LTF1 shape code differs from its rules; `hold` stops at 60 passes | guard trips per term not on the sum; the 61-body test returns a positive-energy bit |
   | **F-03** | the LTS3/LTF1 pass is a fifth-asking pass | four rule versions, two sets, eight chances, K3 re-asked, C1e excluded, decision rule changed after LTS3 |
   | **F-04** | two different interpolation laws are called "the law" | the a0-line is not the calm-charge law; SPARC prefers the latter; the summaries must pick one |
   | **F-05** | the eps regularisation changes the convention for G | a 0.30% renormalisation of Newton's constant and two inequivalent eps rules in the code |
   | **F-06** | the push's linear sound speed is superluminal | c_s^2/c^2 = 1/(1-D) >= 1; w_b = 750 km/s cannot be a sound speed or a shock |
   | **F-07** | the "wall" is not a wall | b S(D) is local in D, has no gradient and scales as volume (r^3), not area; it dominates the push force by ~38x |
   | **F-08** | 5.41 is the dark-matter/baryon ratio, not a dark-energy number | the medium is a cold-matter-density component; a0 is tied to rho_Lambda separately and only by postulate |
   | **F-09** | the two footings are an unprincipled binary parameter | alt is the same form with kappa_eff = 0.604 on rho_Lambda; nothing chooses |
   | **F-10** | four "cards" and one stale README | the 17-row form-B card, the calm-charge card, EVP1's 23 rows and GRH6 are four bookkeeping objects; a summary that quotes one for another is wrong |
   | **F-11** | post-hoc model versions are not counted | pre-registration is enforced on numbers, not on rule versions; eight chances are not priced |
   | **F-12** | "blind second program" is often not blind | LTF1's author had LTS1/LTS2 outcomes in context; SPS6's two codes shared random numbers; HIS1R's commit subjects were in context |

### 0.1 December in one page

| date | what happened | what it cost / taught |
|---|---|---|
| 2 Dec | Gaia DR4 arrives; the frozen DR4 rows are scored over the following days | the wide-pair and Milky Way rows begin |
| 12 Dec | QW8 kernel audit: the field equations give K-AQUAL (simple mu); the DR4 pipeline uses K-ROUTEA (McGaugh); the a0-line's kernel is excluded at Delta chi2 158/75.3; QW8 calls the cross-kernel comparison not like-for-like | the record has two kernels in use at once (F-04) |
| 16 Dec | G13a first reads PASS | later withdrawn |
| 21 Dec | G13a -> NOT DECIDED (gas correction 0.13 dex; addendum signed 46.9 h late); G12 -> NOT DECIDED (self-built MW curve 3% common error, too low beyond 12 kpc) | two passes withdrawn; card 11/4/2 -> 9/4/4 |
| 24 Dec | calm-charge form put on record in the morning as "the theory", restricted the same afternoon to "the law of a lone galaxy at rest"; three failures found the same day (satellites, MW disc, clusters) | a theory on record for hours |
| 25-26 Dec | action changed twice (redshifted push; even clock); G8 fails, then is NOT DECIDED; G12 takes a post-hoc density row and fails | card 9/5/3 both |
| 26 Dec | WRD1: 24 lanes' words exceed their rules; GRH3 page omitted a rule; SDR1 recount | the audit culture starts to bite |
| 27 Dec | RGV7 and CMI9 errata (Zenodo); GRH6's law on record; SPS1-6 (splash actions) excluded by shear | papers withdrawn |
| 28 Dec | EVP1: no set passes; CLO1: calm-charge breaks, 18 sets; LTS1, LTS2 both HANG on galaxies in clusters; NCC1N published; closing page addendum 11 announced the end of the search and was withdrawn 3 min 38 s later | a closure announced and reversed the same minute |
| 29 Dec | LTS3 HANG; LTF1 (2nd program, finer detail, decision rule changed) CLEAN PASS on alt for part 16; WPD2-6: widest wide pairs favour Newton, fragile | one part passes on the 5th asking |
| 30 Dec | CAE1 errata (anisotropy); `framework_audit_2026_12_30`: seven EVP1 cells, LTS3 guard/cap, LTF1 changes | this audit |

### 0.2 The strategic diagnosis in four sentences

1. The one distinctive claim (a0 set by the vacuum) is a numerical coincidence fitted by kappa = 1/2,
   and the two numbers that make the medium (5.41) and the push scale (16 pi) are separate fits.
2. The last week ran a rule-patch cascade: the "law" is now 15+ hand rules and 11-12 hand numbers,
   each added after a failure; the latest pass (LTF1) is a fifth-asking pass, not a prediction.
3. The two complaints that actually stop every theory — the printed far light and slow gas-rich
   discs — are data-side; ordinary gravity with halos fails them too; no rule-building closes them.
4. Real progress can only come from collapsing the rule list into one derived object (D-01, D-02,
   D-06, D-07), or from a decisive new dataset. Everything else is bookkeeping.

---

## 1. What the record itself has already withdrawn since 2 December

These are here for completeness; do not re-quote the withdrawn versions.

| date | what was withdrawn | direction | pointer |
|---|---|---|---|
| 20 Dec | "a bounded K(Q) reverses / dissolves Blanchet & Skordis's 455x no-go"; "published 455x"; "boundedness is necessary"; "226x margin". The function is Blanchet & Skordis's plus a constant; four claims are theirs not ours. | too favourable | `RETRACTIONS.md` 2026-12-20; THE COMPLETION v11 (zenodo 25451343) |
| 21 Dec | G13a pass of 16 Dec -> NOT DECIDED. The addendum was signed 46.9 h after the number; the raw-photon gas reads 0.130 +- 0.014 dex above Chandra/XMM on 11 clusters; with the survey's own calibration the cell is +1.89 / +2.03 against 2; with measured stars and gas +2.41 / +2.42. | too favourable | `README.md` "G13a is NOT DECIDED"; JCF1, GDC1, LSC1, CLD |
| 21 Dec | G12 pass -> NOT DECIDED. The self-built Milky Way curve carried a common error of 3% and was too low beyond 12 kpc; repaired, the gap is -6.11 / +2.02; Cepheids and giants -4.6 / -1.0; speeds step up ~11 km/s near 12 kpc and form B misses it, as does every allowed halo. | too favourable | `README.md` "G12 is NOT DECIDED"; MGR1 |
| 26 Dec | G12 takes a post-hoc row (density of dark matter near the Sun, registered in November): canonical becomes FAILS; the cards become 9/5/3 both. Decision says itself it was taken with the result known. | against us | `closure_2026_12_21/MGR1.../CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md` |
| 26 Dec | `WRD1`: in 24 lanes the printed word (or a title, or a page quoting it) says more than the lane's own rules give by the letter. 11 too hard on the record's theories, 6 too kind, 2 too kind to ordinary halos, 5 neither. WFI17's word changed to THE LIGHT STANDS, FRAGILE. | both ways | `closure_2026_12_26/WRD1.../RESULT.md` |
| 26 Dec | GRH3's page omitted a rule the program had (a sixth line); a check that missed was changed after the reading in G8; SDR1's satellite count was recounted 4/5 of 26 -> 3/4 of 22. | mixed | `WRD1`, GRH3, CRD1 A3, SDR1 |
| 27 Dec | RGV7 (rapidity gap) version 7: "perturbatively stable", "Ostrogradsky-free", "memory time <= 3.2e4 yr", "unique / forced" withdrawn; credit to Milgrom 1994. | too favourable | `RETRACTIONS.md` 2026-12-27 |
| 27 Dec | CMI9 (covariant modified inertia) version 9: "ghost-free", "healthy" for matter, the memory time, "exactly zero" in an outside field withdrawn. | too favourable | `RETRACTIONS.md` 2026-12-27 |
| 30 Dec | CAE1 (cluster anisotropy note) version 2: the fixed sign, the "floor", and the size 2.8 to 3.0 withdrawn (H. Lee's kernel dependence); the July evaluation gave +10%. | too favourable | `closure_2026_12_30/CAE1...`, `RETRACTIONS.md` 2026-12-30 |
| 30 Dec | `framework_audit_2026_12_30`: seven EVP1 cells graded without matching runs; the T8-vs-form-B advantage disappears (12 vs 12 ok, 5 vs 5 failed, 3 vs 1 never run); LTS3 shape guard and iteration cap; LTF1 decision-rule change; C1e excluded; TOE0 string matching; the number-field theorem generalized too far. | mixed | `reviews/framework_audit_2026_12_30/README.md` |

**Reading.** The direction of the admitted errata is not random: the largest ones since 2 December
were too favourable to the programme (the two gate passes, the two Zenodo papers, the
anisotropy note). The 26 and 30 December audits found errors in both directions. Any summary
written before 27 December should be treated as stale.

---

## 2. Audit catches re-verified here

### F-01. The all-theory comparison had seven cells without matching runs

EVP1's rules (lines 51-57) say a missing run is NEVER RUN. The 30 December review found seven
cells graded otherwise, and the reviewer's recount is:

| model | OK recorded -> reviewed | failed | never run | strained | open |
|---|---:|---:|---:|---:|---:|
| Form B | 12 -> 12 | 6 -> 5 | 0 -> 1 | 1 | 4 |
| T7 counted halos | 13 -> 10 | 7 -> 7 | 0 -> 3 | 0 | 3 |
| T8 tightened halos | 15 -> 12 | 5 -> 5 | 0 -> 3 | 0 | 3 |

The apparent three-pass advantage of T8 over Form B disappears. For Form B the cell used DFB1,
which compares measured radii with a halo edge and runs no formation; for T7/T8 the formation
number is HEQ1's static comparison (0.0615 for bare, 0.0650 for tightened), not a formation run;
the merger and satellite passes point at "standard simulations" with no matching run or source.
**Consequence:** the sentence "our best version is level with ordinary gravity with cold halos"
(EVP1's plain words) is one cell-count comparison among several now; it cannot be quoted as a
like-for-like count. The EVP1 conclusion "no set was found" is a search result and is not touched.
Script: none needed; the reviewer's `check_evidence.py` reproduces it.

### F-02. The LTS3/LTF1 shape code disagrees with its written rule; `hold` stops at a cap

Two arithmetic faults, both reproduced in `scripts/s03_lts3_audit.py` (`outputs/s03_lts3_audit.out`):

* **Guard.** The written rule (LTS2 FROZEN_CRITERIA M2) resets a bit whose shape energy
  `S^2` passes 100. `S^2` is a sum of two terms, `Q/(8 dt_) + qq/(2 s_)`. The code guards each
  term separately: `Q > 800 dt_` or `qq > 200 s_`. For the positive-definite matrix
  `[[122,0,11],[0,400,0],[11,0,1]]` the terms are 49.7503125 and 60.5, sum 110.25: the written
  rule resets, the code keeps. Effect on the graded trajectories: unknown from the saved runs.
* **Cap.** `hold()` in `lts3.py` runs at most 60 passes. With 61 equal masses at r=1, G=1, H=0
  and e = 0.5 u^2 = 1.25,...,61.25, the potential with n retained is -n, so one bit leaves per
  pass; the true fixed point has 0 retained. The capped function returns **1 bit with net energy
  +0.25**. A 60-mass control returns 0, which hides the cap in that test. LTF1's second program
  uses 500; its caller discards the iteration count.

Both are in the second program as well (the reviewer checked). Neither is shown to have changed a
graded word; both should be reported in any future run.

### F-03. The LTS3 -> LTF1 pass is a pass on the fifth asking

This is the most consequential item for the present strategy. The sequence in five days is:

* **CLO1 (28 Dec)** found 18 changed sets of the record's rules, none left on canonical, two (P
  and J) left on alt; both "hang on half words".
* **LTS1** (28 Dec): both sets HANG on galaxies inside clusters; a cluster strips the galaxy's
  cold part within ~2 Gyr.
* **LTS2** (28 Dec): a speed limit on joining ("a repair made after the failure was seen") cannot
  pass; on the deepest orbit the galaxy slows until the limit stops protecting it, and it meets
  its own torn-off outer halo again.
* **LTS3** (29 Dec): "a bit belongs to the halo that holds it" (H1/H2) — the fourth version, each
  on two sets, eight chances; both sets HANG (set P two of 12 shifts just outside; set J all
  inside but >400 shape resets on one orbit, marked undecided). LTS3's own page says this is a
  version made after the failures were seen.
* **LTF1** (29 Dec, 19:54): a second program with the decision rule changed (orbit means; the
  400-reset energy criterion dropped). K3 of the known answers fails at the first asking
  (two programs up to 0.09 apart, line 0.05) and is re-asked with finer angular detail; the
  whole vote is re-run. A failed extra check C1e is excluded by changing the parser to the checks
  the frozen page names (the departures say so). Result: **both sets CLEAN PASS**, alt only.

What survives is real and should not be dismissed: 56 voting runs, all between -0.039 and +0.006
dex (allowed -0.095 to +0.105), for two galaxy masses, three orbits, one static cluster, no gas,
on alt, with the inner cold mass 96-101% of the lone galaxy's and the outer halo broken (57-84%)
or gone over (<=18%). The 30 December reviewer independently reduced the saved time series
against the isolated galaxy and agrees.

What does not survive is the wording "CLEAN PASS" without a count of the askings. A rule that was
chosen after three failed versions, with K3 re-asked at finer resolution (and K1's line re-read as
the mean of six draws), one failed check excluded, and a second program whose author had
LTS1/LTS2 outcomes in context (the
lane says so), is a hypothesis that has survived one test, not a prediction. The record's own
words are the right ones: "the fourth version, made after failures were seen." The next tests on
record (small satellites, then mergers with H3) have not been run for this version; older merger
results rest on the old joining rule and do not carry over.

Two more details worth keeping: (i) `LTF1 RESULT.md` says "the second program's author had notes
on how LTS1 and LTS2 ended in its context"; (ii) the first program's LTS3 misses on set P
(-0.053, +0.061) came from coarse angular detail at a close pass and became -0.009, -0.002 with
finer detail; the K3 line 0.05 was met at 0.044766 maximum. The PASS therefore depends on a
resolution setting that was not fixed in the frozen criteria.

### F-04. Two different interpolation laws are called "the law"

The record contains three functions of y = g_bar/a0, with different shapes at the knee:

| name | relation | nu = g_obs/g_bar |
|---|---|---|
| **a0-line** | g_obs^2 - g_bar^2 = a0 g_bar | sqrt(1 + 1/y) |
| **calm-charge / simple-mu** | g_bar = g_obs^2/(a0 + g_obs) | (1 + sqrt(1 + 4/y))/2 |
| **empirical RAR** (McGaugh) | g_bar = g_obs/(1 - exp(-sqrt(g_obs/a0))) | 1/(1 - exp(-sqrt(y))) |

`scripts/s01_kernel_sparc.py` (`outputs/s01_kernel_sparc.out`) on the record's own 153 SPARC discs
(CLO1 cut, 2696 points, a0 fixed at the record's values):

| footing | kernel | mean dex | rms dex | chi2 (uncalibrated) |
|---|---|---:|---:|---:|
| canonical | a0-line | +0.0742 | 0.1350 | 275,393 |
| canonical | simple-mu | +0.0275 | 0.1332 | 177,519 |
| canonical | RAR | +0.0339 | 0.1327 | 183,981 |
| alt | a0-line | +0.0458 | 0.1342 | 218,269 |
| alt | simple-mu | -0.0005 | 0.1327 | 159,403 |
| alt | RAR | +0.0054 | 0.1326 | 161,040 |

(chi2 uses the per-point errV, which is ~1 km/s against a 0.13 dex scatter; only the relative
numbers are meaningful. CLO1 printed +0.025 / -0.003 with its eps version of simple-mu; our
simple-mu without eps gives +0.0275 / -0.0005, consistent.)

* The a0-line is **4.6% to 15% below** the other two near the knee (y = 0.03 to 3).
* The empirical RAR and simple-mu agree to 0.0-4.3% over y = 0.01-100.
* The record's own kernel audit (QW8_KERNEL_ATTR, 12 Dec) reports the a0-line's Q kernel
  excluded at Delta chi2 = 158.0 / 75.3, and simple-mu tied with the RAR to 0.010 dex. The
  DR4 wide-binary pipeline, by contrast, used the RAR kernel (K-ROUTEA); so G2/G15's band is a
  cross-kernel comparison, not the theory's own forecast. QW8 says so.
* The phrase "a0-line" and the law "g²/(g+a0)" appear together in older notes and standing
  summaries; they are not the same function.

**Consequence.** A sentence like "the law is unchanged" across the form-B/calm-charge switch is
false at the knee. Rewrite the summaries so that one named kernel is the law, and state which
gate bands were computed with which. The good news for the calm-charge form: its kernel is the
one the data prefer.

**An exact fact about the a0-line** (in `s01`): with g_obs = (a0/2) sinh u and
g_bar = (a0/2)(cosh u - 1), the relation is exact for every u. The a0-line is the 1+1D
special-relativistic mass shell of a particle of rest energy a0/2, with g_obs its momentum and
g_bar its kinetic energy. (The whole family of such curves is a hyperbola; the "rapidity" u is
the natural coordinate. The same hyperbola is the DC current-voltage curve of a resistively
shunted Josephson junction.) This is a geometry the record has not used.

### F-05. eps = 0.003: two conventions for one parameter, and a 0.30% shift of G

`scripts/s02_eps_audit.py` (`outputs/s02_eps_audit.out`):

* the balance `D = E/(1+E) + eps E` gives exactly `g_N = g^2/(a0+g) - eps g`; CLO1's `law(y)` is
  its exact inverse (max relative difference 4e-16);
* the AQUAL-type regularisation used elsewhere, `g_N = (1-eps) g^2/(a0+g)` (MBF10's core says
  "Spherical simple-mu law with the eps regularisation: (1-eps) g^2/(1+g) = gN"), is a
  **different function**: it differs by up to 3.85% at the edge g = 0.08 a0 and by 0.30% at
  g = a0;
* large-g limit: `g_N = (1-eps) g - 1 + O(1/g)`, so the observed pull is larger than the Poisson
  pull by `G_eff = G/(1-eps) = 1.003009 G`. G is measured to ~1e-5 relative, so this is a
  convention that must be stated. If the Poisson G is the measured one, the bare coupling is
  `G(1-eps)`, a0 shifts by sqrt(1-eps) - 1 = -0.150%, and a fitted kappa quoted against measured
  G moves 0.5 -> 0.50075. If instead G is the parameter, all masses inferred with the standard G
  are 0.3% off;
* `D0 = 0.08/1.08 = 2/27` exactly, and `E(D0) = 0.08`. The wall coefficient b = 0.0752 is 1.5%
  above D0.

Not an error if the conventions are stated; an error if a page says "the law" and means either.

### F-06. The push's linear sound speed is superluminal, so w_b cannot be a sound speed

From W(D) = -D - ln(1-D), with energy density C W, C = a0^2/(4 pi G), the pressure is
p = C[D W' - W] and

    c_s^2 / c^2 = dp/deps = D W''/W' = 1/(1-D) = 1 + g/a0 >= 1.

`scripts/s07_medium_numbers.py` (`outputs/s07_medium_numbers.out`). NCC1 already records that
every smooth Q giving the law lets ripples outrun light ("with one clock for all that is no
contradiction"). But it has a consequence the rule-set never faces: `w_b = 750 km/s` is
2.5e-3 c and 2.4e-3 of c_s at the edge. Breaking is therefore not a hydrodynamic shock or a Mach
threshold of the medium. It is a separate microscopic scale in a speed, exactly like K, q, the
line of rest (1/6) and w_b/2 = 375. If the medium is to explain them, it needs a gapped/roton
or vortex critical velocity (Door D-07); if it is not, they stay free parameters.

### F-07. The "wall" is a bulk potential, not a surface energy

`scripts/s06_wall_vs_interface.py` (`outputs/s06_wall_vs_interface.out`):

* `b S'(D)` peaks at 3.05 (at D = 3D0/4), while the push's own E(D0) = 0.08: **the wall force is
  38 times the push at the edge**. It is the leading term in the outer halo, not a correction.
* For a halo profile D(r) = D0 (r_edge/r) the integrals of U(D) and of b S(D) both scale as
  r_edge^3 (wall/push = 8.7 at every r_edge): a volume term. There is no gradient of D anywhere in
  S, so the term carries no interface energy and no length. A real Ginzburg-Landau interface
  (gradient term plus double well, solved in the script) has a tension sigma = sqrt(kappa lambda)/
  (6 sqrt 2) and a width ~ sqrt(kappa/lambda); matching b needs sqrt(kappa lambda) = 0.634 (with
  b identified with b times the push energy scale).
* **Consequence:** "wall" is a name, not a mechanism. Any argument that treats b as a surface
  tension, a bubble wall or a phase interface is using a picture the term does not support.
  Deriving b and D0 from a free energy is Door D-06.

### F-08. 5.41 is the dark-matter/baryon ratio; the medium is not dark energy in the cosmic sense

`scripts/s07_medium_numbers.out`: Omega_c/Omega_b = 5.36 (Planck-like values) to 5.38; the record's
5.41 is 0.9-1.6% above. It was fitted to the CMB and is a free initial condition by Carl's
decision of 10 December (G0b FAILS, POSTULATED). Meanwhile a0 is tied to rho_Lambda by
`a0 = kappa c sqrt(G rho)` with kappa = 1/2 fitted to galaxies. So the framework contains two
dark components after all: a cold medium with the abundance of dark matter (5.41 rho_b) and a
vacuum energy rho_Lambda that sets a0. The name "cold dark energy" hides this; a referee will not be fooled by it.
The two numbers are independent: Omega_Lambda/(5.41 Omega_b) = 2.57 today. A single field giving
both would have to explain rho_Lambda c^2 / (a0^2/(4 pi G)) = 4 pi/kappa^2 = **16 pi = 50.27**
(the "size" test of kappa_1000). That is a clear target for Door D-02/D-05, and nothing in the record
currently aims at it.

### F-09. The two footings are an unprincipled binary parameter

`a0` canonical = 9.3603e-11, alt = 1.1312e-10, ratio 1.2085. Because
`a0 = c H_Lambda / Z` (Z = 2 sqrt(8 pi/3)) for canonical and `a0 = c H_0 / Z` for alt, the "two
footings" are simply **which H goes in**: the dark-energy expansion rate H_Lambda or today's
total H_0. Equivalently alt is the same theory with **kappa_eff = 0.5/sqrt(Omega_Lambda) = 0.604**
acting on rho_Lambda. Every result is reported on both, and every claim that survives is reported
on whichever passes. That doubles the look-elsewhere space without costing anything in the record's
arithmetic. No principle chooses. The record is careful never to pool the two, which is right; it
should also state that the choice is a hidden parameter unless a mechanism (e.g. the finite-N
two-scale model, Door D-01) fixes it.

A curiosity, not a claim: in the two-block mixing model of D-01 the ratio of the two scales is
`1/(1 - 1/(3N))`; N = 2 gives 1.2000 against the footing ratio 1.2085 (0.70% apart; the implied
N is 1.932). See `scripts/s05_two_channel_mixing.py`.

### F-10. Bookkeeping: four different "cards" and a stale README

At least four objects are quoted as "the card":

1. the 17-row form-B gate card (README top: 9 PASS / 4 FAIL / 4 NOT DECIDED, frozen at the
   21 December snapshot; the 26 December G12 decision makes it 9 / 5 / 3 on both footings, and
   the decision itself says README was not edited);
2. the calm-charge form card (`CRD1`: 8 met / 5 fail / 4 open; 10 / 1 / 4 / 2 with team errors;
   G8 NOT DECIDED after 26 Dec);
3. EVP1's 23-row all-theory comparison (with the seven-cell caveat of F-01);
4. GRH6's law, which is not a card at all and has its own words (THE LAW HOLDS on alt, IT DOES
   NOT on canonical; 4th version P/J).

The README says "The law is unchanged" and then describes form B (v3s), while the 24-30 December
runs use the calm-charge action and a different kernel (F-04) and a different card. This is not a
sin — the record deliberately keeps dated snapshots — but any new reader (or AI) who takes the
README top as current will mix F-04, F-05 and the card counts. One obvious repair: a single
`STATE.md` that names the current law, kernel, card and footings and is edited when a decision
lands.

### F-11. Method: "expected" is not "predicted", and post-hoc repair is now the norm

The record is unusually honest about its own failures, and that is why this list is possible. But
the mechanism that produced four joining-rule versions in five days is still running:

* every version is introduced on the same page as the failure it answers (LTS2's "a repair made
  after the failure was seen"; LTS3's "one more version made after the failures were seen"; LTF1's
  decision rule changed after LTS3);
* the page always includes a calibration of "expected" words (e.g. GIC3 expected DOES NOT 0.65;
  EVP1 expected...), and the record notes when an expectation was wrong;
* pre-registration is enforced against numerical choices but not against *model* choices: a new
  rule version is a new model, and eight chances are not counted.

A referee will read "CLEAN PASS" in a commit title before they read the paragraph that says
"fourth version". The remedy is cheap: put the number of askings in the title ("PASS at the 5th
asking"), and count model versions the way the record counts parameter fits.

### F-12. "Blind second program" is often not blind, and same-random-number agreement is not a second test

The record leans on two programs per claim, which is the right habit, but the word "blind" has
been used loosely:

* **LTF1** (29 Dec): "the second program's author had notes on how LTS1 and LTS2 ended in its
  context, and says that it did not use them" (RESULT; departures H4). Its author also had some
  commit titles. It is a second program, not a blind one.
* **SPS6**: the blind second program "agrees in every cell (both drew the same random numbers, so
  this checks the programs and not the noise)" (ALL_LANES, 27 Dec). Two codes with the same
  random draw test the code, not the statistical claim.
* **HIS1R** (audit 30 Dec, section 4): the blind regrade was not clean-blind, because HIS1's commit
  subjects were in session context from the start.
* The hand-off says 20,000 made-up sets etc.; that is fine, but the same issue applies to human
  readers (titles carry results).

None of this makes a wrong result; it changes what a "second program" buys. The remedy is a
line in each page: "blind (no result in the author's context)" or "same author, result known".

---

## 3. What still stands (so the audit is not read as a demolition)

* **The algebra of the law from the push** (FTC2 section 4; NCC1 G11, Lean): exact, and the exact
  two-way theorem `Equal` iff law, with the bound.
* **NCC1, LCC23 and the Lean spine**: 18+ files accepted, zero sorry; exact static halos;
  the law at rest. These are real results, independent of whether the medium is nature's.
* **SPARC at rest**: the calm-charge kernel fits 153 discs with nothing fitted at +0.027 / -0.001
  dex and 0.133 scatter (s01). The law is not the problem at rest.
* **The failure map**: small satellites, the Milky Way's cold part, and galaxies inside clusters
  were each established by two programs; the cluster/galaxy part moved on 29 December only for
  alt and only under a fourth-version rule. That map is the most valuable thing in the record.
* **The negative results**: 1,000 kappa routes, the 18 changed sets, EVP1's 20,000-set search.
  They are worth as much as positives and should be cited as such.

---

## 4. Ledger of findings

| id | finding | type | where computed / cited | severity for a referee |
|---|---|---|---|---|
| F-01 | EVP1 seven cells lack matching runs; T8 advantage gone | audit catch | `reviews/framework_audit_2026_12_30` | high for any "level with halos" sentence |
| F-02 | LTS3 guard sum-vs-term; `hold` 60-pass cap | code vs rule | `s03_lts3_audit.py` | medium (unknown effect) |
| F-03 | LTF1 pass is 5th asking; rule/decision/check changes | method | LTS1-3, LTF1, audit | high for "CLEAN PASS" |
| F-04 | a0-line != calm-charge kernel; summaries conflict | convention | `s01_kernel_sparc.py`; QW8 | high for all "the law" sentences |
| F-05 | eps: two conventions, G renormalised 0.30% | convention | `s02_eps_audit.py` | medium (must state) |
| F-06 | c_s > c; w_b not a sound speed | structural | `s07_medium_numbers.py`; NCC1 | medium (needs a new scale) |
| F-07 | "wall" is a bulk term, dominant (38x) | structural | `s06_wall_vs_interface.py` | medium-high |
| F-08 | 5.41 = DM/baryon; two dark components; 16 pi | structural | `s07_medium_numbers.py` | medium-high |
| F-09 | footings = hidden binary kappa (0.5 vs 0.604) | method | `s05_two_channel_mixing.py` | medium |
| F-10 | four cards, stale README | bookkeeping | README, CRD1, EVP1, GRH6 | medium (for readers) |
| F-11 | post-hoc model versions not counted | method | LTS1-3, LTF1 | high |
| F-12 | "blind" second programs often not blind | method | LTF1 H4, SPS6, HIS1R | medium |

Termination line: deepseek_41_flash_1214_push audit; information only; adopts nothing; moves no
gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
