# SOC1 RESULT — the law's boost sourced by stars, not gas (2026-12-09)

**Carl's words (2026-12-09, typed in chat): "Yes, start it".** Criteria `FROZEN_CRITERIA.md`, committed and pushed
alone before any code or number (local e65c94d597, origin c66cc99e30). Departures D1 (K0's reference number; changes
no word) and D2 in `DEPARTURES.md`. Information only: **adopts nothing, changes no gate word.** kappa = 1/2 and 5.41
FITTED. Footings never pooled. No network.

## 1. Verdict

**MOVES / MOVES** (canonical / alt). All controls pass (K0 after D1, planted truth, MUTATE, units red team, Lean).

Weighting gas less in the boost's source helps the HUDs a lot, and SPARC's grader does not stop it. But it **does not
close G10c**, it **fails the hold-out on the tidal dwarfs**, and SPARC accepts it only because the stellar
mass-to-light ratio of SPARC's gas-rich dwarfs rises to absorb it.

- **Best member: f_g* = 0, stars-only**, on both footings. It is the fit rule's choice because G10a passes at all 21
  grid values.
- **HUD median: -0.507 -> -0.168 canonical; -0.545 -> -0.197 alt.** That is a lift of +0.34 / +0.35 dex. The 95 %
  intervals are [-0.216, -0.085] and [-0.238, -0.112]. The canonical upper end passes -0.10, but the frozen rule
  needs AGC 114905 too.
- **AGC 114905: -0.996 -> -0.722 / -1.033 -> -0.752.** On RAW_CUBE's own baryons that is about -0.56 / -0.60
  (approximation). Far from -0.10. **G10c does not close.**
- **G10a (SPARC) PASSES at every f_g, f_g = 0 included.**
  - Algebraic mode, f_g = 0 / 1: rms 0.0596 / 0.0541 canonical, 0.0545 / 0.0537 alt, against a line of 0.0660.
  - Exact field (form B's T): 0.0603 / 0.0560 canonical, 0.0552 / 0.0558 alt.
  - Alt's minimum is at f_g = 0.40 (0.0499).
- **The cost the grader does not show:**
  - SPARC's 1.33 MHI > 0.5 L36 dwarfs pass (pooled mean +0.036 / +0.025 at f_g = 0) only because their profiled
    mass-to-light ratio rises from 0.53 to 0.91 (canonical median; alt 0.41 to 0.79).
  - At the population-synthesis value U = 0.50 held fixed (post hoc), the same dwarfs sit **+0.165 / +0.133 dex above
    the law at f_g = 0**, against +0.014 / -0.023 for form B.
  - Like for like at LAW2's fixed M/L, SPARC's last-3 rows go from -0.003 to +0.090 (canonical). So the HUD - SPARC gap
    shrinks from -0.50 to -0.26 dex. It does not vanish.
- **Hold-out (no refit, HLD1's rule):**
  - FRIDA passes: -0.346 -> -0.073 / -0.384 -> -0.102.
  - Coma is untouched and passes: gas-free, +0.315 / +0.275.
  - McQuinn passes canonically (-0.238 -> -0.106). On alt it misses the half-the-need rule by 0.0005 dex
    (-0.273 -> -0.137).
  - **The tidal dwarfs fail:** -0.629 -> -0.336 / -0.666 -> -0.363, less than half their need.
  - Word: FAILS HOLD-OUT on both footings.

**Compared with the record:**
- The member's card equals form B's 10 / 5 / 2 on every row it can grade:
  - G10a passes;
  - G10c stays open, so G10 FAILS;
  - G1, G3-G6, G9 and G16 carry over exactly, because stars and vacuum have no gas.
- It adds a fitted constant (f_g) and leaves G7, G8, G12 and G14 NOT GRADED (section 4).
- **It does not beat form B and stays below MUT1/MUT2's 11 / 4 / 2.**

By-hand guess (TIES / TIES; G10a fails before f_g = 0; the baryonic TF tightest): **wrong on the word**. G10a never
fails, and stars-only moves the HUDs 0.34 dex. Right that G10c does not close.

## 2. Numbers (soc1.out, soc1_post.out)

| f_g | G10a rms (alg) c / a | gas-dom mean (profiled U) c / a | HUD median c / a | AGC 114905 c / a | FRIDA c | TDG c | MCQ c | Coma c |
|---|---|---|---|---|---|---|---|---|
| 0.00 | 0.0596 / 0.0545 | +0.036 / +0.025 | -0.168 / -0.197 | -0.722 / -0.752 | -0.073 | -0.336 | -0.106 | +0.315 |
| 0.25 | 0.0551 / 0.0505 | +0.023 / +0.011 | -0.333 / -0.365 | -0.839 / -0.873 | -0.191 | -0.482 | -0.154 | +0.315 |
| 0.50 | 0.0533 / 0.0500 | +0.007 / -0.006 | -0.411 / -0.448 | -0.908 / -0.944 | -0.260 | -0.547 | -0.188 | +0.315 |
| 0.75 | 0.0532 / 0.0514 | -0.007 / -0.021 | -0.465 / -0.503 | -0.958 / -0.994 | -0.309 | -0.593 | -0.215 | +0.315 |
| 1.00 (form B) | 0.0541 / 0.0537 | -0.020 / -0.037 | -0.507 / -0.545 | -0.996 / -1.033 | -0.346 | -0.629 | -0.238 | +0.315 |

The SPARC gas-dominated subset is 1.33 MHI > 0.5 L36, 81 of SPARC's 175 rotmod galaxies.
At fixed U = 0.50 (post hoc) its pooled mean is:

| f_g | canonical | alt |
|---|---|---|
| 0 | +0.165 | +0.133 |
| 0.25 | +0.105 | +0.071 |
| 0.5 | +0.067 | +0.032 |
| 0.75 | +0.037 | +0.002 |
| 1 | +0.014 | -0.023 |

**Stellar vs baryonic Tully-Fisher** (SPARC, Vflat > 0, Q <= 2, i >= 30 deg, n = 123; M* = 0.5 L36; information only):

| fit | stellar (f = 0) | baryonic (f = 1) | f with the least scatter |
|---|---|---|---|
| slope free | 0.282 dex | 0.2255 dex | f = 0.95 (0.2255) |
| slope fixed at 4 | 0.303 dex | 0.256 dex | f = 0.40 (0.233) |

The baryonic relation is clearly tighter than the stellar one. Stars alone is the worst member on both fits. With the
law's own slope of 4 imposed, a partial gas weight of about 0.4 is tightest. That mildly echoes alt's G10a minimum at
f_g = 0.40, but at 0.02 dex it is not a strong signal.

**Post hoc (soc1_post.out, sets no word):**
- The HUD stellar mass at f_g = 0 is the lever. RAW10's M* x 0.5 / x 1 / x 2 gives medians of:
  - canonical: -0.071 / -0.168 / -0.266;
  - alt: -0.097 / -0.197 / -0.300.
- With the HUD gas counted only inside R (section 5's enclosed-HI model), stars-only reaches -0.095 canonical and
  -0.129 alt. Form B with the same gas gives -0.352 / -0.390.
- So "stars-only boost + gas beyond R" could reach the line on HUDs at central inputs. AGC 114905 is resolved and
  still sits far below, and the tidal dwarfs still fail.

## 3. The alternative explanations (form B, f_g = 1)

| alternative | HUD median after (c / a) | what it would need | reading |
|---|---|---|---|
| no helium (M_gas = M_HI) | -0.449 / -0.486 | — | +0.06 dex at most; helium is fixed by nucleosynthesis, so not an escape |
| HI beyond the measured radius (exponential disc, Wang+2016 R_HI, enclosed fraction median 0.46) | -0.352 / -0.390 | — | +0.15 dex; real and like for like (SPARC's Vgas already encloses), but not enough alone |
| distance | — | D x 0.39 / x 0.36 | HUDs are at 30-110 Mpc in the Hubble flow; a factor 2.5-2.8 error is not credible |
| gas mass scale | — | M_gas x 0.063 / x 0.028 | gas overcounted 16-36 fold; not credible |
| non-equilibrium (TDGs) | TDG -0.629 / -0.666 (form B), -0.336 / -0.363 (stars-only) | — | the most-deficient set is the young one; consistent with disequilibrium, not decidable here |

Measurement escapes, one at a time, give at most +0.15 dex: the enclosed-gas correction. The new-physics reading gives
+0.34 dex. Neither closes G10c alone. Only their combination reaches the line on HUD medians, post hoc, and it does
not reach the resolved AGC 114905 or the tidal dwarfs.

## 4. Action and the equivalence principle

No microscopic charge separates a hydrogen atom in a star from one in an HI cloud. A stars-weighted source is therefore
a **state-dependent** coupling (bound, dense matter vs diffuse gas), not a composition-dependent one. In a local action
the term that sources a field is the same term through which matter feels it. So the member has two readings, and
both carry a cost:

- **(a) Lagrangian.** Gas couples with weight f_g, so gas also *feels* the boost with weight f_g.
  - HI tracers would then fall more slowly than stars in the same potential: a weak-equivalence-principle violation
    between phases.
  - SPARC's and the HUDs' rotation curves are HI, so this reading would lower SPARC's HI rotation curves too. It is a
    different member from the one graded here, and it is **not graded**.
- **(b) The member graded here.** Every body feels the full field, but the source is stars-weighted.
  - This is not the variation of any one local action. Action and reaction fail between a gas cloud and a star
    cluster: their mutual forces are unequal, and a gas-plus-stars pair would accelerate itself.
  - **It is phenomenology only. No action-level form is known or proposed.** G8 (health) is NOT GRADED for it.

What the record's G-rows constrain:
- **G3, G9, G16** test stars and vacuum only: the Sun, binaries, pulsars. So does G2.
- **G4** tests gravitational waves.
- **None of the 17 rows compares gas with stars in one potential.** Reading (a)'s WEP violation and reading (b)'s
  self-acceleration are both unconstrained by the record. Laboratory Eotvos limits test composition, not phase.
- The direct test is in a galaxy with both tracers: the HI rotation curve against stellar kinematics, corrected for
  asymmetric drift. Reading (a) predicts HI below the stars once the boost dominates.

**Gates not regraded here** (direction by hand only):
- **G13 (clusters)** and **G11 (lensing):** the intracluster and circumgalactic gas dominates the baryons there, so
  f_g < 1 removes most of their boost. That deepens form B's existing cluster and outer-lensing shortfalls.
- **G7, G12, G14 (cosmology):** before star formation every baryon is gas. A stars-sourced boost is off at
  recombination. Whether that matters depends on whether the cold sector (5.41 x baryons) is sourced through the same
  coupling. Not decidable here.

## 5. Controls

| control | canonical | alt | pass |
|---|---|---|---|
| K0 G10a algebraic (record 0.054087 / 0.053718, D1) | 0.054087 | 0.053718 | yes |
| K0 G10a exact field (record 0.0563 / 0.0558) | 0.05605 | 0.05583 | yes |
| K0 HUD / FRIDA / AGC 114905 (record -0.507 / -0.346 / -0.996; alt -0.545 / -0.384 / -1.033) | -0.507 / -0.346 / -0.996 | -0.545 / -0.384 / -1.033 | yes |
| K0 TDG, MCQ, Coma, FRIDA rows equal HLD1's F = 0 rows | max dev 1.1e-16 | 1.1e-16 | yes |
| K1 planted f_g = 0.40: SPARC-only / HUD-only estimates | 0.40 / 0.40 | 0.40 / 0.40 | yes |
| MUTATE a0 x 10 at f_g = 1: G10a must FAIL | FAILS (rms 0.263) | FAILS (rms 0.295) | yes |
| R1 units red team (mass unit +0.5 dex): max HUD dDelta, f_g* unchanged | 2.5e-16 | 3.3e-16 | yes |
| Lean SOC1.lean (grid 21, G10a passing 21, word MOVES), 0 sorry | exit 0 | | yes |
| Lean SOC1_MUTATE.lean (passing count altered to 20) | exit 1 | | yes (fails as it must) |

The member is a ratio of masses, so it has no mass-unit zero point. HLD1's sample-label trap cannot occur. Its lift
follows each galaxy's own gas fraction, and it leaves the gas-free Coma UDGs exactly where they were.

## 6. What this means

The data's "gas below, gas-free above" pattern is partly reproduced by a stars-weighted boost:
- FRIDA and McQuinn rise to near the line, Coma stays put, and SPARC's grader is satisfied;
- but the HUD median still sits 0.07-0.10 dex short of the line, AGC 114905 0.6 dex short and the tidal dwarfs 0.3 dex
  short;
- and SPARC is kept only by letting the gas-rich dwarfs' stellar mass-to-light ratio nearly double.

The member has no action, and every reading of it costs either the weak equivalence principle between phases or action
and reaction. On this evidence a stars-only coupling is **a strong lead on the pattern, not a closure**. The cheaper
explanation remains open in parallel: the HUDs' gas counted beyond the measured radius (+0.15 dex), plus
disequilibrium for the tidal dwarfs. Two observations would separate them:
- the HUDs' resolved HI extents (enclosed gas);
- HI against stellar kinematics in a gas-rich dwarf (reading (a)'s phase-dependent fall).

## 6b. Files

| file | what it is |
|---|---|
| FROZEN_CRITERIA.md | the frozen criteria |
| DEPARTURES.md | D1 and D2 |
| soc1.py → soc1.json, soc1.out | main grid, controls, alternatives, BTF |
| soc1_post.py → soc1_post.json, soc1_post.out | D1's K0, exact field, post hoc diagnostics |
| soc1_lean.py → SOC1.lean, SOC1_MUTATE.lean, SOC1_lean.out, SOC1_MUTATE_lean.out | Lean certificate and its mutant |

The record's files are imported read-only: LAW2 law2_core, HLD1 hld1_core, QX8 qx8, RAW10 raw10_table.csv. No raw
data is copied and there was no network use.

kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
