# SIV1 FROZEN CRITERIA: the scale-invariant vacuum (SIV) run through the record's gates

> **Information only. A test of a published theory, not a proposal to replace the adopted one.** This lane changes no
> row or gate word, relabels nothing and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical
> rho = rho_DE, a0 = 9.3603e-11 m/s^2; alt rho = rho_crit, a0 = 1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. The
> record's cold dark energy is a gravitating field component, never a particle. The registered Gaia DR4 wide-binary
> label is UNDECIDED on both footings; nothing here reads it as a pass or fail of any theory.

Committed alone, before any graded number, before any web page is read for this lane, and before any script exists.
Already seen before freezing: everything listed in `INVENTORY.md` (uncommitted beside this file), including the older
ungraded notes that quote an SIV a0(z) formula; no number from them is used. From memory, not yet read at source: SIV's
weak-field equation has an extra term proportional to the velocity with coefficient -lambda_dot/lambda = 1/t (SIV time),
which expands bound orbits; this expectation is written here so that it cannot be tuned later.

## 0. Sources (fixed rules)

- SIV equations come only from published papers, read as arXiv abstract and HTML full-text pages (no PDF, no download,
  no log-in, no terms accepted). PROVISIONAL: a summariser may sit between the lane and the page. Every equation used is
  read twice (two separate fetches or two separate questions), with the paper id and section recorded in `SOURCES.md`
  and every fetch in `FETCH_LOG.md`. Paraphrase only; at most one quotation under 15 words per paper.
- Each used equation is re-derived or checked in sympy (`siv1_derive.py`) where possible; where a step cannot be
  re-derived the lane says so and tags the dependent cell FROM THE LITERATURE (PROVISIONAL).
- Published criticisms and tests of SIV (Solar System and lunar ranging, wide binaries, rotation curves, growth of
  structure, CMB) are searched for, for and against, with equal effort; each found item is listed with its claim.
- Generic wording only in every web request (paper ids, published authors' names, standard terms).

## 1. Item 1: the acceleration scale (informational for the overall word)

- Derive from SIV's weak-field equation of motion its low-acceleration (MOND-like) limit and its a0 in terms of H0 and
  the density parameters, and check it against the record's tabulated form a0 = ((1 - Om)^2 / 4) n c H0.
- kappa per footing: kappa_can = a0_SIV / (c sqrt(G rho_DE)), kappa_alt = a0_SIV / (c sqrt(G rho_crit)), with
  rho_DE = Omega_L rho_crit, flat, at Om = 0.315 (central), bracket Om 0.25 and 0.35 (AZ2's grid). n as the source
  defines it (closed form if given; else n = 1, flagged).
- Pull per footing: P1 = |kappa_SIV - kappa_meas| / sigma, kappa_meas = 0.417 +- 0.095 (canonical), 0.345 +- 0.078
  (alt), as KHS1 quotes them. Word per footing: **AGREES** if P1 <= 2 at every Om of the bracket; **DISAGREES** if
  P1 > 2 at every Om of the bracket; **NOT DECIDED** otherwise. Also printed: kappa_SIV - 1/2.
- Form word (one of): **THE RECORD'S LAW** (SIV's static weak field reduces to g^2/(a0 + g) = g_N), **ANOTHER ALGEBRAIC
  LAW** (a closed form g(g_N) other than the record's), **NOT AN ALGEBRAIC LAW** (the extra acceleration depends on
  velocity, time or density, not on g_N alone). What a rotation curve and the RAR look like in SIV is stated from the
  source.
- Known answers (grading of item 1 stops on a fail -> NOT DECIDED): KA1 lambda = constant gives Newton's equation
  exactly (sympy, zero residual); KA2 the a0 formula at Omega_L = 0.685, n = 1 gives kappa_can = 0.410 +- 0.001.

## 2. Item 2: a0 against time

- SIV's a0(z)/a0(0) from its own cosmology as the source gives it, re-derived in sympy where possible; Om as in item 1.
- Row 2a (graded; MUSE-DARK, the record's only kinematic a0(z) row): the MDZ1 machinery, unchanged, run by import from
  `closure_2026_11_14/MDZ1_muse_dark_a0_of_z/mdz1.py` (read-only; its frozen inputs CSV and sha check), with its f(z)
  replaced by SIV's ratio; footing enters only through C_IF, as in MDZ1. The row's word is MDZ1's own word function on
  the shape pull P_S as published (P0) and its min / max over MDZ1's frozen 648-configuration bracket grid: AGREES /
  EXCLUDES / EXCLUDES, FRAGILE / NO VERDICT. The level pull P_L is printed, not graded (SIV's absolute a0 is read
  through the simple interpolation, which SIV does not use). The same assumption is printed: SIV's a0 is read in the
  record's simple-interpolation convention via C_IF.
- Row 2b (AZ2 / AZ2R, z 2.33): AZ2's statistic is rho_DE(2.33)/rho_DE(0) under the tracking law, not a kinematic a0.
  Word **NOT EVALUATED** (the row does not measure SIV's quantity); SIV's a0(2.33)/a0(0) is printed beside the band
  [0.90, 1.10].
- Row 2c (L189Z1, a prediction-only row): Delta_SIV = log10 a0_SIV(z)/a0_SIV(0) at the four targets and at z = 2.5,
  deep-MOND reading (Delta equals the dex shift of M_b at fixed V); L189Z1's own words against LCDM's +0.23 lower edge
  and against a0 ~ H(z) with its thresholds (0.26, 0.20). Information; no data.
- Item-2 word per footing: **DEAD** if row 2a reads EXCLUDES; **SURVIVES** if row 2a reads AGREES; **NOT DECIDED**
  otherwise (NO VERDICT or EXCLUDES, FRAGILE), the same rule that gave the record's law NO VERDICT.
- Twin T2 (planted constant a0, f = 1): must change the row-2a word relative to SIV's. If it does not, the item-2 word
  is NOT DECIDED with the flag TWIN DID NOT BITE (the row cannot tell SIV from a constant a0).

## 3. Item 3: the Solar System (SI, own arithmetic)

- From SIV's equation of motion: the secular drift of a bound orbit today, ratedot = (da/dt)/a and (dn/dt)/n, converted
  from SIV time to years with the source's own time conversion, at Om 0.315 (bracket 0.25, 0.35), tau0 = 13.8 Gyr.
  Planetary and lunar numbers in SI: da/dt for the Moon (3.844e8 m), Earth (1 AU), Mars (1.524 AU), Saturn (9.54 AU),
  and the size of the extra acceleration (velocity term) at each.
- Row 3a (graded, primary): the record's only secular-drift line, |Gdot/G| <= 2e-13 per yr
  (`campaign_fresh_gravity/CFG507_cold_energy_origin/FROZEN_CRITERIA.md:63`). Equivalent Gdot/G under two mappings
  (M-a: constant angular momentum, a ~ 1/G, so Gdot/G = -adot/a; M-n: mean motion, n ~ G^2 at fixed L, so
  Gdot/G = (ndot/n)/2). **FAILS** if both mappings exceed 2e-13 per yr in magnitude; **PASSES** if both are within;
  **NOT DECIDED** if they straddle. The bound is two-sided, so the sign of the drift does not enter this row.
- Screening: if SIV's own published literature states a condition that removes the drift inside bound systems, the row
  is graded both with and without it; if the condition is derived from the theory's equations, its graded word is the
  screened one; if stated but not derived, and the two words differ, the row reads NOT DECIDED.
- Row 3b (S2's letter): SIV's static anomalous radial acceleration at Mars and Saturn against 1.4e-15 and 7.0e-15 m/s^2.
  The along-track size of the velocity term is printed beside; it is not graded by S2, whose bounds come from a static
  radial perturbation.
- Row 3c (lunar budget, sign-aware, information, FROM THE LITERATURE (PROVISIONAL)): SIV's extra lunar recession in
  cm/yr against the published measured recession and the published tidal estimates the SIV papers and their critics use.
  Word FILLS THE GAP (measured - tidal estimate - SIV term within the quoted errors) / WIDENS THE GAP / NOT EVALUATED.
- Item-3 word: the row-3a word (FAILS -> DEAD AT item 3).
- Twin T1 (planted wrong sign of the extra term, -lambda_dot/lambda -> +lambda_dot/lambda): stated in advance, row 3a is
  two-sided and is expected NOT to change (same magnitude); the twin must change the sign-aware row 3c's word and must
  reverse the sign of adot. If row 3c is NOT EVALUATED, the twin is reported as biting only on the sign of adot.

## 4. Item 4: wide binaries

- SIV's prediction for pairs at 2 to 30 kAU in the Sun's neighbourhood, in the registered variable gamma_v (velocity
  ratio; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:57`), from SIV's own equations and its own condition for the
  MOND-like regime, or from a published SIV wide-binary paper (tagged). Printed beside the registered reading 1.1375
  (sigma 0.0629) canonical and 1.1575 (sigma 0.0572) alt, with (gamma_SIV - gamma_hat)/sigma.
- Word: **NOT DECIDED** by rule (the registered label is UNDECIDED on both footings; no word but this one is allowed).
  If SIV gives no prediction for the pairs, the print says NOT DERIVABLE beside it.

## 5. Item 5: the sixteen gates (ARA3 FROZEN_CRITERIA section 3), words and tags as LCG1

Words: PASSES / FAILS / NOT DECIDED / NOT EVALUATED / NOT IN THE RECORD. Tags: PREDICTION, FIT, BY DEFINITION, FROM THE
LITERATURE (PROVISIONAL). A cell resting on a summarised web page carries the last tag. Per gate:

- G0: PASSES iff a covariant action is written in the source and SIV's static weak-field limit (its equation of motion
  and its MOND-like limit) follows from it with no condition added by hand; FAILS if lambda(t) is fixed by a condition
  imposed outside the action's field equations or the MOND-like limit needs an added assumption; NOT DECIDED if the pages
  read do not settle it.
- G1: Q2 from SIV's own weak-field equations at g_ext = 1.778e-10 m/s^2: PASSES iff SIV's static field near the Sun has
  no non-Newtonian part (Q2 = 0) or |Q2| <= 5.2e-27 s^-2 is computed; NOT EVALUATED if a static MOND-like field is
  present near the Sun and Q2 is not computed.
- G2: Arm A's band (1.1614-1.1814 canonical, 1.1917-1.2267 alt), by the item-4 number: PASSES iff inside, FAILS iff a
  number exists and is outside, NOT EVALUATED iff no number.
- G3: S1 and S2 by their letter (row 3b for S2; S1 from the source's PPN or a derivation). Item 3's drift is NOT in G3's
  letter and is graded in item 3 only.
- G4: c_T = c derived (principal part of the tensor equation, here or in the source): PASSES; NOT EVALUATED otherwise.
- G5: PASSES iff light and slow matter feel the same effective acceleration, derived; FAILS iff derived that light
  follows only the Newtonian (GR) potential while matter gets the extra SIV term; NOT DECIDED otherwise.
- G6, G10, G11, G12, G13: the record's graders take a static law g(g_N) (and, for G13, a content); a light one-process
  lane does not port them. **NOT EVALUATED** unless item 1's form word is THE RECORD'S LAW, in which case the record's
  committed words for the law are copied. Published SIV claims on these are printed beside, tagged.
- G7: PASSES BY DEFINITION iff SIV has no particle species; FAILS if its published fits use one.
- G8: if lambda is not a varied field (no new propagating field), PASSES BY DEFINITION (nothing to be unhealthy), with
  that note; if lambda (or a scalar) is a dynamical field, NOT EVALUATED unless its quadratic action is checked.
- G9: alpha1, alpha2 computed from SIV's action: PASSES / FAILS; otherwise NOT EVALUATED.
- G14: NOT EVALUATED unless the record's CMB rows can be run for SIV's content (they cannot in this lane); what SIV's
  own literature claims about the CMB and whether it needs a dark component there is printed beside, tagged.
- G15: the registered label: NOT DECIDED (UNDECIDED on both footings), as for both columns of LCG1.

Form B's words are copied from `closure_2026_12_05/LCG1_lcdm_on_the_same_gates/TABLE.md` (G8 as decided 2026-12-04):
PASSES G1, G3, G4, G5, G6, G7, G8, G9, G12, G14; FAILS G0, G2, G10, G11, G13; NOT DECIDED G15.

## 6. Overall word (one of)

- **CANDIDATE**: items 2, 3 and 4 not DEAD / FAILS, and no gate reads FAILS where form B reads PASSES.
- **DEAD AT X**: X is the first in the order item 2, item 3, item 4, G0 ... G15 that reads DEAD / FAILS where (for a
  gate) form B reads PASSES; its deciding number is given. A gate that FAILS where form B also FAILS does not kill.
- **NOT DECIDED**: otherwise, with what is missing listed.
- Item 1 does not enter the overall word; it is the kappa comparison the owner asked for.

## 7. Outputs and order

`siv1_derive.py` (sympy: equations, KA1, KA2, a0 formula, a0(z), drift), `siv1_grade.py` (items 1-4, gate inputs) ->
`.out` / `.json`; twins `--twin T1`, `--twin T2` -> `_T1`, `_T2` outputs; `GATES.md`; `RESULT.md`. Commits: this file
alone; then SOURCES.md + FETCH_LOG.md + derivation; then graded outputs and twins; then RESULT.md. Any change after this
commit goes first into an append-only `DEPARTURES.md`, each entry committed alone before it is used.

Wording: never "confirms", "supports", "rules out", "proves", "closes", "favours" about any theory; neither standard
MOND nor LCDM machinery is a yardstick in any word.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
