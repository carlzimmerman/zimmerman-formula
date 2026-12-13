# QW5_G2_PATH — the G2/G15 path: what a healthy carrier meeting R and G1/G3/G6/G8 requires, whether a Newton-side verdict retires G2, and which path moves the row

Lane QW5_G2_PATH, wave 2026-12-12. Criteria `FROZEN_CRITERIA.md` (committed alone first, 200 lines, no script
in the folder at that commit). Information only: **adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and
L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. No network. No new fitting.
Every number below is printed by `scripts/qw5g2_audit.py` into `QW5G2_AUDIT.out` and `QW5_G2_PATH_results.json`,
or is a committed record number quoted with its file (SOURCES.md).

## Words

| item | word | the number that carries it |
|---|---|---|
| **G2's requirement** | **STATED (frozen)** — Arm A's band, a predicted width, not a measurement | band 1.1614-1.1814 canonical / 1.1917-1.2267 alt; form B Newtonian at 20 kAU, gamma_v - 1 = 8.1e-6 |
| **G2's adopted word** | **FAILS / FAILS (unchanged, reconfirmed by arithmetic)** | form B S4 0.99250 / 1.01312, EXT 0.99641 / 0.99859, all below the floor; floor - 1 = 0.1614 / 0.1917 |
| **G2's evidence as frozen** | **RIGHT IN DIRECTION, MIS-CALIBRATED IN WIDTH** (no word changes) | canonical band half-width 0.0100 < the 0.0124-0.0144 spread between two committed readings of the same bare law |
| **DATA-SIDE** | **CANNOT MOVE G2 TO A PASS** — no dataset grades G2's frozen line; the only data-facing route is RETIREMENT | the G2 row's grader is the band; RAW2's label is information beside it (FXG2 §1) |
| **DYNAMICS** | **NO WITNESS** (5 mechanisms enumerated, 0 hold the joint condition) | M1-M5 table below; 0 witnesses |
| **RETIREMENT** | **LIVE, NOT TRIGGERED TODAY** | G2-R is adopted (Carl 12-09b, item 2); the registered label is UNDECIDED at 2.19σ / 2.75σ from Newton and 0.38σ / 0.60σ from the anchor |
| **IMPOSSIBLE** | **PROVED for class C_M on the canonical S4 statistic** | reachable pooled set [1, 1.1470] does not intersect the band [1.1614, 1.1814]; gap +0.0144 |
| **Composite G2 PATH** | **RETIREMENT (LIVE, NOT TRIGGERED) + IMPOSSIBLE (class C_M, canonical) + NO DYNAMICS WITNESS; DATA-SIDE is calibration only** | section 4 |

No gate word is issued or changed here. G2 reads FAILS / FAILS on the record, G15 reads NOT DECIDED, and the adopted
tally stays 10 / 4 / 2 / 1 on each footing.

## 1. What G2 requires, exactly

### 1.1 The observable

The completion's predicted **pooled wide-binary velocity-boost parameter gamma_v**, through the registered pipeline,
for pairs at 2-30 kAU (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` §2(a); ARA7's frozen
criteria §2 gate 5). It is not a per-pair residual and not a rotation-curve quantity; it is the one number the whole
binary sector reduces to in this record.

### 1.2 The frozen line: Arm A's band — a forecast, not a measurement

**Arm A's band is the bare law's own forecast** through the registered estimator: canonical **1.1614-1.1814**, alt
**1.1917-1.2267** (`FRZ1_record_freeze/FREEZE.md` row G2; `FXG2_g2_fix/RESULT.md` §1; reproduced as e4's V1 anchors
1.1614 / 1.1814 / 1.1917 / 1.2267 in ARA7's tool check T6). Form B's screen (L* = 25 pc adopted; the G2 row quotes
C6's 24 pc) suppresses the phantom at 2-30 kAU, so form B predicts **Newton**: gamma_v - 1 = 8.1e-6 at 20 kAU
(CQ2 95303af61c, C6 ae428dc252, quoted in the G2 row). G2 therefore **FAILS by theory against band, and no DR4 number
enters that comparison** (FXG2 §1 says so in terms; RAW2's ASSUMPTIONS_LEDGER section 0 is the source).

Two consequences follow mechanically, and they are the spine of this lane:

1. **G2 is a theory-vs-theory row.** Its grader is a predicted width. A dataset cannot make it PASS; a dataset can
   only make the *completion* right or wrong, and the record's only registered data-facing consequence is
   retirement (§1.4).
2. **G2's direction is fixed at 0.16-0.19.** Whatever the band's calibration, form B's gamma_v sits
   **0.1614 (canonical) / 0.1917 (alt) below the band floor**. No re-calibration of the band by less than that
   quantity can flip the word; section 2.4 shows the plausible re-calibrations move it by 0.014-0.017.

### 1.3 The operational grader (reading R) and what it adds

Every member search since 2026-12-09 (MUT1, KMS1, FXG2) grades G2 through **registered reading R**: per pair
gamma = 1 + S (gamma_PQ - 1) at the pair's r3d and Mt; **DR4's seven bins chi2 <= 14.067** (716,117 pair draws,
ARA6's population); and the pooled gamma on **S4** (CW1's four 30,000-pair PQ populations) **and EXT** (TWR1's 16
populations) inside the band. G2 (B) PASSES iff all three hold (`FXG2_g2_fix/FROZEN_CRITERIA.md` §0). Reading R is
therefore a **conjunction**, of which only the bins leg faces data.

The record's own card under reading R (recomputed here, all three legs):

| footing | bins chi2 (<= 14.067) | S4 in band | EXT in band | G2 (B) |
|---|---|---|---|---|
| canonical | 27.672 FAILS | 0.99250 < 1.1614 FAILS | 0.99641 < 1.1614 FAILS | **FAILS** |
| alt | 27.672 FAILS | 1.01312 < 1.1917 FAILS | 0.99859 < 1.1917 FAILS | **FAILS** |

`astra_63_push/AUDIT.md` (G2 bullet) prints the same card, and adds the one line that matters for §1.4: **"The
Newton-side G2_N label does pass."**

### 1.4 The Newton-side route and why it *retires* G2

G15 and G2 are decided by the same registered sample **D15** — a wide-binary catalogue whose selection is frozen
before its astrometry is read (frozen builder and cuts: 2-30 kAU, |b| > 15 deg, G < 17, the registered cut list),
applied to a Gaia release **after DR4** (DR5), produced by ESA and our frozen builder. Any sample built from DR4 data
in hand is post hoc (`PREREG_OPEN_ROWS.md` §2(a)). The registered DR4 label is **UNDECIDED** on both footings.

Carl's adopted answer G2-R (decision 2026-12-09b item 2; stated in `PRX1_ADDENDUM_A2.lean` line 43 and
`PREREG_OPEN_ROWS.md` §3(c)): if D15 lands on the **Newton side** — `anchor - gamma_hat >= 3 sigma_b`, the label
LAW_FIRST_EXCLUDED — then G2 **is retired as data-contradicted**: "the row leaves the tally, recorded as RETIRED,
with the reason 'the law's own band is excluded at 3 sigma by a registered sample'". The alternative G2-K keeps G2
FAILS. There is no third option.

**Why retirement rather than a pass.** G2 demands that the completion reproduce a band. If the registered sample
excludes that band at 3 sigma, the gate is asking for something the data exclude; it stops testing the completion,
and the data verdict is carried by G15 instead. Form B, being Newtonian at binaries, is on the data's side of that
verdict — so the same label **PASSES G15** for form B (`PREREG_OPEN_ROWS.md` §2(c): LAW_FIRST_EXCLUDED → G15 PASSES,
like-for-like BOTH PASS). This is coherent only because form B's prediction *is* Newton: the G2_N label passes, the
G2_B label fails, and the data would choose which label the completion is graded on.

**Retirement is not evidence for the completion.** It removes a row from the denominator and flips G15. Nothing in it
supports the screen, the carrier or the action; it records that the record's own forecast band is excluded. A reader
who sees "11 passes" after a retirement should read "one row left, one row flipped by the data" (§4.3).

### 1.5 The boost-or-both failure mode

The same table (`PREREG_OPEN_ROWS.md` §3(c)) fixes the other three cells:

| D15 label | G15, form B | G2, form B | reading |
|---|---|---|---|
| LAW_FIRST_EXCLUDED (Newton side) | **PASSES** | G2-R **RETIRED** (or G2-K FAILS) | the only favourable cell |
| SCREENED_EXCLUDED (boost side, `gamma_hat - 1 >= 3 sigma_b`) | **FAILS** | **FAILS** (unchanged) | the law's own size is excluded: **fails adopted Form B** |
| BOTH_EXCLUDED | **FAILS** | **FAILS** | fails both |
| UNDECIDED / gate / robustness / guard / sub-Newton | CANNOT BE DECIDED WITH DATA IN HAND | **FAILS** | **disagreement withholds a verdict** |

So "boost or both excluded fails adopted Form B" is exact: a boost-side or both-side label fails G15 *and* leaves G2
FAILS, i.e. the completion is worse off than today on one row and no better on the other. "Disagreement withholds a
verdict" is the guard-zone and robustness clause: gamma_hat > 1.23, or the three robustness definitions disagreeing,
or sigma_sys(b) at or above the gate (0.048 / 0.058), or gamma_hat <= 1 - 3 sigma_b, all read NOT DECIDED.

### 1.6 The "healthy carrier meeting R and G1/G3/G6/G8 simultaneously"

This is a **joint** condition on one carrier, and it is worth stating exactly because the record's sentence is
compact. R = the rotation-curve row (G10a; ARA7 prints R as the record's SPARC comparison, and the record's
mu_10/every Cassini-safe mu_n losing to nu_RAR at >= 99.8 % is its decision content). The joint condition is:

    (a) G2's band through reading R   AND   (b) R   AND   (c) G1   AND   (d) G3   AND   (e) G6 (central)
    AND (f) G8 healthy at an admissible (eps, alpha) point

Form B itself holds (b)-(f): G10a PASSES (rms 0.0563 dex against the 0.0660 line), G1 PASSES, G3 PASSES,
G6 PASSES, G8 PASSES (criterion B; criterion A's light-cone failure printed beside). What form B does not hold is
(a) — and the requirement exists so that a proposed G2-passer may not buy the band by breaking any of the others.
Section 3 tests the intersection.

## 2. Evidence reaudit: is the G2 evidence right as frozen?

### 2.1 The ARA7 grammar draw died at G2 — the death record, rederived

`closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_draws.csv` holds all 3,712 draws. Recomputed
here (G2A4, exact):

| first failing gate | draws | share |
|---|---|---|
| H0 clock inertia | 2,142 | 57.7 % |
| G6 outer globulars | 714 | 19.2 % |
| **G2 wide binaries** | **550** | **14.8 %** |
| G3 planets | 184 | 5.0 % |
| G1 Solar-System quadrupole | 122 | 3.3 % |
| total | 3,712 | |

The 550 G2 deaths decompose exactly as `RESULT_FULL_RUN.md` says: **232** quoted Newtonian (family N: "moving
binaries keep <= 1.4e-4 of the static boost"), **6** quoted ISO nu_RAR (family A), **312** computed. The 312 computed
values lie in gamma_v 0.9989-1.0839 canonical and 0.9967-1.1192 alt, median 1.0014 / 1.0017 — i.e. **the typical G2
death is Newtonian to three decimals**, and **no G2 death lies in either band** (G2A4-max; 0 in band on both
footings).

**The record's own draw** (simple mu, v3s stiffness at L* 22.9 pc, cold dark energy) is in the table twice and both
rows reproduce: clock off reads gamma_v [0.9989, 1.0014] / [1.0017, 1.0017] and dies at G2 after passing
H0, G1, G3, G6; clock on is the quoted family N and dies at G2 as well. That is `RESULT_FULL_RUN.md`'s sentence
"passes H0, G1, G3 and G6, and dies at G2", reproduced from the committed rows.

**One number in the record's prose is the alt maximum, not the canonical one.** `RESULT_FULL_RUN.md` says the 312
computed draws "give gamma_v - 1 between -0.001 and +0.119". The maximum +0.1192 is the **alt** value; canonical tops
out at **+0.0839**. Both are below their floors, so nothing follows for any word — but the range as printed mixes the
two footings (D5).

**The ceiling is a grammar ceiling, not a G2-death artefact.** The largest gamma_v anywhere in the 3,712 rows
(information rows after a first failure included) is **1.0839 canonical / 1.1192 alt**, from the same row in both
cases: simple kernel, QUMOND, a source-tied length L0 = 2 r_M with p = 0.45, clock off, which dies at G2. So the
entire frozen grammar tops out **0.0775 (canonical) / 0.0725 (alt) below the band floor**. This is stronger than
"the 550 died": no draw of the grammar reaches the band at all.

### 2.2 The band's calibration, measured against the record's own numbers

Two committed readings of the *same bare law* exist:

| reading | canonical | alt | source |
|---|---|---|---|
| bare law, S4 (CW1's four PQ populations) | 1.147 | 1.207 | FXG2 RESULT §1 |
| bare law, CW1 (as DR4BR1 quotes it) | 1.149 | 1.208 | DR4BR1 FROZEN_CRITERIA §3 C-L2 |
| **Arm A's band anchor** | **1.1614** | **1.1917** | FREEZE.md row G2 |

The two pipelines agree with each other to 0.002 and disagree with the anchor by **+0.0144 / +0.0153 canonical** (the
anchor is above the law's pooled value) and by **-0.0153 / -0.0163 alt** (the anchor is below). The band's half-width
is 0.0100 canonical / 0.0175 alt, so on **canonical the frozen band is narrower than the disagreement between two
committed readings of the law it is meant to forecast** (G2A2: BAND NARROWER THAN THE PIPELINE SPREAD); on alt the
band is at least as wide (BAND AT LEAST AS WIDE). The direction differs by footing: on canonical the band does not
contain the law's own pooled value; on alt it does.

That is a real calibration finding about G2's evidence, and it is exactly the class the missed-pass audit asks for.
It changes **no word**: form B is 0.16 below the floor, not 0.014.

### 2.3 The gate's data assumptions: timing, contamination, selection

- **Timing.** G2's frozen word uses no data, so no timing enters it. The data-facing legs are reading R's seven bins
  (DR4, ARA6's population, 716,117 pair draws) and D15. **No D15 exists**: it must come from a release after DR4
  (DR5), whose date is UNKNOWN WITHOUT A FETCH, and no network was used. Any DR4 sample in hand is post hoc and reads
  as information only.
- **Contamination.** The band's width is **0.318 sigma_b canonical / 0.612 sigma_b alt**, and **0.485 / 1.167
  sigma_sys(b)** (sigma_b 0.0629 / 0.0572; sigma_sys(b) 0.0412 / 0.0300). The canonical band is *half* the size of the
  registered systematic floor, and its half-width is 0.243 sigma_sys(b). So no sample at today's contamination floor
  can locate a value to better than about twice the band's width: G2's band is, on canonical, finer than the
  measurement's own systematics. This is the quantitative form of the record's own note that "on canonical no sample
  size alone closes the band: the systematic floor must come down" (PREREG §2(b)).
- **Selection.** The selection is frozen before the data (2-30 kAU, |b| > 15 deg, G < 17, the registered cuts). Two
  selection facts are on record and both read *beside* G2: DLC1 has Devine's Tier 1 pairs reading 1.1700 / 1.1625
  through our estimator (his estimator carries the difference), and 62 % of his pairs lie outside 2-30 kAU; EBM1's
  non-orbital tail lifts our estimator by about +0.03. Neither is a G2 grader.
- **The one data-facing number that exists now**: the registered DR4 label. Recomputed (G2A5):
  (gamma - 1)/sigma_b = **2.186 / 2.753** and (anchor - gamma)/sigma_b = **0.380 / 0.598**, both < 3 → **UNDECIDED**
  on both footings, matching RAW2 A1's +2.19 / +0.38 and +2.75 / +0.60. Note the asymmetry: the data sit **0.38σ /
  0.60σ from the band** and **2.19σ / 2.75σ from Newton**. Form B's Newton prediction is therefore the *disfavoured*
  end of the current data at 2.2σ / 2.8σ, while the band is nearly on top of the data — and neither reaches the 3σ_b
  line that would decide anything.

### 2.4 What a reaudit would change, and what it cannot

**Would change (calibration only, no word):**

1. **The band's width and anchor.** Replace the e4 anchor by the law's own pooled value (CW1 1.149 / 1.208, or S4
   1.147 / 1.207) and the band becomes approximately [1.147, 1.1814] canonical / [1.1917, 1.2267] alt. Form B stays
   outside (1.000 < 1.147): the word holds. On canonical the widening is +0.0144, an order of magnitude below the
   0.1614 gap.
2. **The screen length printed in the row.** The G2 row says "L* 24 pc" (C6's Cassini length), while the adopted
   completion uses L* = 25 pc. At 25 pc the suppression is stronger, so gamma_v - 1 is *smaller* than 8.1e-6 and the
   distance to the band is *larger*. The row's label should read 25 pc; the owner's to apply (D4).
3. **The ARA7 prose range.** Canonical max +0.0839, alt max +0.1192 (D5). Cosmetic.
4. **The band's width in sigma.** 0.318 sigma_b and 0.485 sigma_sys(b) canonical: the canonical band cannot be
   resolved at the registered contamination floor. This belongs beside G2's word as a stated limitation of the line,
   not as a change to it.
5. **The estimator mismatch inside reading R.** S4 (CW1 populations) is compared against a band computed from e4's V1
   anchors; the same law reads 0.0144 lower on canonical through S4 than through the anchor. Reading R's S4 leg
   therefore carries a pipeline offset of the same size as the band's half-width. No source this lane read quantifies
   it; it is named here as the one place where a reaudit could move a *member's* G2 (B) card (never the frozen word).

**Cannot change:**

1. **The direction.** 0.1614 / 0.1917 of gap; form B's Newton prediction is not a calibration accident.
2. **That no dataset can turn G2 into a PASS.** The row has no data grader; only retirement (§1.4).
3. **That the DR4 label is UNDECIDED** at 2.19σ / 2.75σ from Newton and 0.38σ / 0.60σ from the anchor; the 3σ_b
   thresholds are 0.1887 / 0.1716 in gamma units, and the required sigma_b (<= 0.0269 / 0.0320 for any label) sits
   below the canonical systematic floor 0.0412, so **no sample size alone closes the canonical band** (PRX1 §2(b),
   recomputed here).
4. **That a retirement, if it came, would be a removal, not a pass** — and would need a *registered post-DR4* sample,
   not any DR4 re-cut.

## 3. Dynamics: does any (A)-grammar mechanism supply a healthy carrier meeting R and G1/G3/G6/G8?

Five mechanisms are enumerated in the frozen criteria (M1-M5). Each is asked one question: does it hold the joint
condition (a)-(f) of §1.6 with frozen inputs and no new fitting? Result: **0 witnesses**.

### M1 — the carrier member (QW5_INNER_MATCH; QW5_MEMBER_VS_LENS)

The wave-5 carrier question now has a complete candidate: one FULL member 0 → 3.5 x_ta per cell, passing every frozen
carrier test (two-radius 0.950490-0.952029, positivity worst +4.419e-07, endpoints, matched donors, non-held median
4.48e-2-5.42e-2 |a_c|/a0, six W1 CENTRAL controls, certificate branch). But it cannot be a G2 witness, for three
independent reasons, all with frozen numbers:

- **It is the record's own charge above u_m.** |DeltaSigma_member/DeltaSigma_record - 1| <= 5.7e-10 (six cells), so
  the member inherits the record's own wide-binary prediction wherever the record's screen operates — Newton.
- **It is a galactic halo, not an AU-scale field.** u_m = 0.20 x_ta = **205,232.7-205,251.9 pc** across the six
  cells (x_ta 112.12-123.27, r_M 8.33-9.15 kpc). A 20 kAU binary sits at **0.09696 pc** — **2.1e6 times** below the
  member's inner boundary. There is no record solution at that scale and this lane fits none.
- **Its central charge is a hole** (q2 = 0 exactly; QW5_MEMBER_VS_LENS: f_DM(<R_E) 1.10 % canonical / 1.14 % alt
  against the field's 60.5 % / 31.0 %), i.e. the one direction in which it departs from the record is *less* enclosed
  charge at small radii, never more boost.

Word: **NOT EVALUABLE AT AU SCALES**, and *inherits* the record's Newton prediction where the record's screen is the
operative object. No witness.

### M2 — the formed history (QW5_G0B_PHASE, QW5_FORMATION_CONT/ENERGY, QW5_G0B_POST)

The formed surface is a **kpc-scale** object: the fold radius runs R_fold 0.88-25.76 kpc over z = 0.20-0.55
(QW5_G0B_SURFACE), and the phase-average surface statistic is D_bar = **0.025495 canonical / 0.023443 alt** against
1 — short by **39.2x / 42.7x**. A carrier whose formation history delivers 2.5 % of the rule-6 target at kpc radii
supplies no AU-scale screen at all. Word: **NO WITNESS**.

### M3 — a data-side population choice

G2's line is the completion's *predicted* gamma against a *predicted* band. A population choice moves the measured
gamma (G15's statistic) and can never move the predicted one; and the populations of reading R are frozen (S4's four
30,000-pair PQ populations, EXT's 16). The band itself is already a population spread (its width is the anchor's own
range). Word: **NOT A MECHANISM**.

### M4 — a new screen inside the record's grammar (FXG2; MUT1 the test vector; ALT1)

- **FXG2**: twelve zero-new-constant members (switch at g* = a0; hi branch at r_M or r_e; step/gk/din shapes) all
  **FAIL G2 and BREAK G8** on both footings; their S4/EXT lie *above* the band (nearest: N-RM-din canonical S4 1.1856
  vs the top 1.1814), and screening out to a natural length raises the pooled value past the band.
- **MUT1 is the record's only G2-passing member and it is a fit**: chi2 10.111, S4 1.171875, EXT 1.173906, G1 0.4248x
  Park, at a hi-branch length **0.0583 pc** with a fitted exponent; none of its family survives a +-10 % change of
  that length; all twelve FXG2 members stop at MUT1's own health rule (G8).
- **P18H is neutral** (holder cancels the held clock's charge; Lean `p18h_neutral`), and **no mu_K route exists**:
  the static Helmholtz excess is < 2.3e-4 at <= 30 kAU under Mars's mu_K ceiling, against the floor's 0.1614/0.1917.
- **ALT1**: under G6's central reading (Pal 4 Newton) no one-switch, one-variable screen passes G2 and G6 together;
  Pal 4 sits between binaries and galaxies in size, density and T and overlaps them in g_int and g_int/g_ext.

Word: **NO NATURAL ROUTE** (quoted; FXG2's words unchanged). No witness.

### M5 — the record's own health point (QW5_HEALTH_SCREEN)

The record's own reduced scalar sits at **(eps, alpha) = (0, 0), on the degenerate line eps = 0**: A = (8+12 eps)/eps
and cs2 are undefined there, the determinant vanishes identically for every r, k, omega, and there is a zero mode.
The healthy domain is exactly two open components, H = {(eps, alpha): 0 < alpha < 2 and (eps > 0 or eps < -2/3)}, and
**neither P14 nor P16 selects a component or a point** (14/14 exact-rational checks). So the phrase "healthy carrier"
cannot be satisfied by the record's own parameter point: a witness would have to carry an *additional* choice the
record does not make. Word: **THE RECORD'S POINT IS ON THE DEGENERATE LINE**. No witness.

### The intersection

| mechanism | G2 band | R | G1 | G3 | G6 central | G8 healthy | witness? |
|---|---|---|---|---|---|---|---|
| M1 carrier member | not evaluable at AU; inherits Newton above u_m | at galactic radii it *is* the record's charge (5.7e-10) | same solution as the record at galactic radii; no Solar-System reading | idem | idem (globulars sit far inside its inner boundary) | PASSES above u_m (carrier tests C4-C9) | no |
| M2 formed history | kpc-scale, 39x/43x short | not evaluable | — | — | — | — | no |
| M3 population choice | moves the measurement, not the prediction | — | — | — | — | — | no |
| M4 new screen | 12 natural members FAIL; MUT1 passes only at a **fitted** length | PASSES | 0.111-2.74x Park: PASSES for N-RM-*, FAILS for N-RE-* | 0-0.0588 of bound: PASSES | FAILS for the G2-passing class (ALT1); the twelve keep the lo branch | **BREAKS** (all twelve and MUT1) | no |
| M5 record's own point | — | — | — | — | — | **degenerate** | no |

**No member on record holds {in-band, R, G1, G3, G6, G8} simultaneously.** The record's best G2-passer breaks G8; the
G2-passing screen class fails G6-central; the carrier member is a galactic solution that cannot be asked the
question. This is the honest reading of the astra sentence: the requirement is not yet met by anything, and the
three named legs of the obstruction are **health (G8)**, **Pal 4 / G6-central**, and **the band's width**.

## 4. Verdict and the path table

### 4.1 The path table

| path | what it needs | what it moves | today's status | what it cannot do |
|---|---|---|---|---|
| **DATA-SIDE** | a registered dataset as the grader of G2's line | nothing: G2 is theory-vs-band | **CANNOT MOVE G2 TO A PASS**; calibration findings only (§2.4) | turn G2 into a PASS; substitute for the frozen line |
| **DYNAMICS** | one mechanism holding (a)-(f) with no new fitting | G2 → PASSES (nothing else) | **NO WITNESS** (0 of 5) | supply a witness from the record's own objects; pass G2 without breaking G8 or G6-central |
| **RETIREMENT** | a registered **post-DR4** D15 sample landing LAW_FIRST_EXCLUDED at 3 sigma_b, graded by the frozen pipeline | G2 → RETIRED; G15 → PASSES | **LIVE, NOT TRIGGERED** (no D15; label UNDECIDED) | be a pass; be reached by a DR4 re-cut; be reached at 2.19σ/2.75σ |
| **IMPOSSIBLE** | a named class and a frozen statistic | no word; a statement about the class | **PROVED for class C_M on canonical S4** | speak for screened solutions of a filtered Poisson equation (MUT1's class), or for alt |

### 4.2 The IMPOSSIBLE statement, exactly scoped

**Class C_M**: pooled gamma = 1 + S (gamma_PQ - 1), 0 <= S <= 1, gamma_PQ fixed at the frozen bare-law pooled value;
this is the record's own construction (`e4_wb_gamma` / `mut1_core.evaluate`) in the case where the completion keeps
the law's two-body kernel and only suppresses it.

On the canonical S4 statistic the bare law reads **1.147**, the band floor is **1.1614**, and the reachable set is
[1, 1.147]: **empty intersection, gap 0.0144**. So *no member of class C_M can pass G2's canonical S4 leg*, whatever
the screen. On the alt S4 statistic the bare law reads 1.207, which lies inside [1.1917, 1.2267]: C_M is **reachable
there** — but the same S = 1 endpoint fails the bins chi2 (84.5 against 14.067), so reachability of one leg does not
make G2 (B) passable on alt either. Both statements are per-statistic and are reported as such; neither is a statement
about filtered solutions, whose charge redistribution can raise the pooled value above the bare law's (MUT1 does:
1.171875 with a fitted length).

### 4.3 What each path does to the adopted tally, every other word fixed

Base (astra reading, 17 rows G0-G16; G0 counted as the scoped no-go): **10 PASSES / 4 FAILS / 2 NOT DECIDED /
1 scoped no-go** = 17. FRZ1's literal reading counts G0 as a fifth fail (10 / 5 / 2); both are printed, neither is
pooled with the other.

| path | PASSES | FAILS | NOT DECIDED | no-go | RETIRED | rows moved |
|---|---|---|---|---|---|---|
| base | 10 | 4 | 2 | 1 | 0 | — |
| **G2-R (retirement)** | **11** | **3** | **1** | 1 | **1** | G2, G15 only |
| G2-K (kept as FAILS) | 11 | 4 | 1 | 1 | 0 | G15 only |
| a dynamics witness | 11 | 3 | 2 | 1 | 0 | G2 only |
| IMPOSSIBLE (class C_M) | 10 | 4 | 2 | 1 | 0 | none |

Under G2-R the two rows move together and only those two: G2 leaves the fails as RETIRED, G15 becomes PASSES. No
other word — G1, G3, G4, G5, G6, G7, G8, G9, G10, G11, G12, G13, G14, G16 — moves. G2 never becomes a PASS on any
path.

### 4.4 The composite answer, and the honest bottom line

**G2 PATH = RETIREMENT (LIVE, NOT TRIGGERED) + IMPOSSIBLE for class C_M on canonical + NO DYNAMICS WITNESS; DATA-SIDE
cannot produce a pass and is a calibration path only.**

Three sentences carry it:

1. **G2 is not a data row.** Its grader is a predicted band; a dataset cannot make it PASS, only retire it, and the
   retirement is already an adopted decision waiting on a registered post-DR4 sample that does not exist yet.
2. **The frozen evidence is right in direction and over-narrow in calibration.** The grammar's ceiling (1.0839 /
   1.1192) is below the floor; the record's own draw is Newtonian to three decimals; and on canonical the band is
   narrower than the disagreement between two committed readings of the law it forecasts. None of this moves a word.
3. **No (A)-grammar mechanism supplies the healthy carrier.** The one complete carrier member is a galactic solution
   (205 kpc inner boundary against a 0.097 pc binary) that inherits the record's charge; the formation history is
   kpc-scale and 39x/43x short; a new screen passes G2 only at a fitted length and breaks G8; the G2-passing class
   fails G6-central; and the record's own health point is on the degenerate line. The requirement is not met, and the
   three legs of the obstruction are named.

## 5. Checks, twins, controls, files

- **Checks: 40/40 PASS** (`QW5G2_AUDIT.out`, `QW5_G2_PATH_results.json`), covering the claims-vs-record cross-check
  (12), gate anatomy (2), band calibration (2), class C_M reachability (2), the ARA7 reaudit (counts + split + 2
  maxima + the record's own draw + 2 grammar ceilings = 7), the D15 label (2 + 2 threshold sets), the tally
  arithmetic (5), and the five mechanisms plus the joint condition (6).
- **Twins: 5/5 caught** (`QW5G2_TWINS.out`): T1 widened band, T2 retirement-as-pass, T3 ARA7 in-band relabel,
  T4 record point declared healthy, T5 tally total wrong. Each exits 1 on content.
- **Controls: 4/4 pass**: C1 the genuine claims (40/40), C2 an independent parse of FREEZE.md's G2 row (band and
  gamma_v agree; form B not in band), C3 determinism (identical sha256 over the count vector across two passes),
  C4 the empty claim set is rejected (KeyError — no vacuous pass).
- **No Lean.** This lane states no theorem; its "PROVED" is the arithmetic of §4.2, printed by a rerunnable script.
- **Files**: `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`; `scripts/qw5g2_common.py`,
  `scripts/qw5g2_audit.py`, `scripts/qw5g2_twins.py`; `QW5G2_AUDIT.out`, `QW5G2_TWINS.out`,
  `QW5_G2_PATH_results.json`; `twins/T1-T5`, `twins/controls/C1-C4`; `_scratch/` (untracked).

## 6. Remaining open steps, named

1. **D15** — a registered post-DR4 (DR5) wide-binary sample through the frozen builder and cuts. Nothing here can
   substitute; the DR4 label is post hoc. Until it exists, G2 stays FAILS and G15 stays NOT DECIDED.
2. **A registered re-calibration of G2's band, if the owner wants one** — either (i) widen the band to contain the
   law's own pooled values (CW1 1.149 / 1.208, S4 1.147 / 1.207), or (ii) recompute the anchors on S4's population.
   Either is a criteria change and the owner's decision; it cannot flip G2's word at 0.16 of gap, and it would change
   every member's G2 (B) card.
3. **The 24 pc vs 25 pc label on the G2 row** (D4) and the ARA7 range's footing mix (D5): record-text corrections,
   owner's to apply or decline.
4. **A 1 Msun / AU-scale carrier solution** — the only object that could put M1 in the witness column. The record has
   none; the smallest solved cell is a galactic halo.
5. **The healthy point** — a component of H with an admissible (eps, alpha), selected by something (P14/P16 do not
   select it). Without it no carrier can be called healthy in the sense G8 requires.
6. **The Pal 4 datum** (D6 of PRX1) — multi-epoch Pal 4 velocities or a direct low-mass star count. It decides
   whether G6-central's reading (which makes G2 and G6 exclusive for one-variable screens) is the right one.
7. **Reading R's S4/EXT pipeline offset** (0.0144 canonical between S4 and the e4 anchor on the same law) —
   quantified here from committed numbers, not repaired; it belongs to whichever lane next grades a G2 member.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
