# 06 · 25 lanes toward final closure, certified in Lean (Claude, 2026-12-13)

Read after `04_CLOSURE_PLAN_CLAUDE_2026_12_13.md` and `05_MONKEY_V2_FOR_17.md`. Nothing here repeats those two files.

**Standing rules:**
- freeze the criteria and commit them alone;
- adopt nothing and change no gate word;
- never pool the footings;
- kappa = 1/2, 5.41 and L* are FITTED;
- standard axioms, 0 sorry;
- a non-zero witness for every hypothesis class;
- twins that fail on content;
- commit with explicit paths only.

Literature numbers marked [lit, check] are from memory: verify them before freezing a line on them.

## What today taught

Three central-mass lanes ran today, each with criteria frozen first.
- **QW7_TWOFLUID_BOGOLIUBOV** (6f4c6493e8): a fixed-budget split moves mass OUTWARD. FAIL, structural.
- **QW7_HYDROSTATIC_FLUID** (cb1deeb65d): an isothermal minority fluid gathered by depth.
  - Its fit needs eps = 1 (3.4 Om), so Ly-alpha fails.
  - It overfills the massive clusters: G13a 8-9/15, G-OUT-all -3.9 to -4.9.
  - SLACS is untouched.
- **QW7_POLYTROPE_FLUID** (this wave): a power-law depth response, index n = 1 to 30, at the Ly-alpha cap.
  - X-COP fails at every n (+0.47 at n = 1 to +0.22 at n = 30 canonical).
  - The supply line is violated 50-128x: the fluid would need far more than its share of the collapsed region.
  - Slower growth makes the shortfall WORSE.

**Lessons:**
1. A minority component that is smooth on forest scales cannot supply X-COP: mass conservation plus Ly-alpha
   forbid it.
2. A component that clusters like dust gets into galaxies: the one-stiffness problem.
3. Any amplitude monotone in depth overfills the top clusters before it fills X-COP or SLACS.
4. SLACS at Salpeter already MATCHES with the law alone.

**The card:** 12/17 reachable today. G2, G10c and G13a FAIL; G15 and G16 are NOT DECIDED; G0b and G11a pass only
through Carl's reading decisions.

Each item below names the row it moves, whether its basis is **FP** (first principles), **EMP** (empirical) or
both, its first kill test, and its Lean deliverable.

## A. Proofs that close whole classes (turn FAIL into FAIL-PROVED, or open a door)

1. **QW8_SUPPLY_NOGO (FP; G13a, G10c).** Prove in Lean that a component holding at most a fraction eps/Ob of the
   baryons' Lagrangian volume cannot supply the X-COP deficit.
   - Hypotheses: mass conservation inside r_ta, and the Ly-alpha line eps <= 0.01 Om.
   - Inputs: the record's numbers (median M_b(<r_ta)/M_b(<R500) = 4.09, the needed 0.64 M_b(<R500)) as rational
     hypotheses.
   - Conclusion: needed / supply >= 2.4.
   - Kill test: find one X-COP cluster where the needed mass fits the supply. If none, the theorem stands, and it
     closes every minority-fluid lane at once.
2. **QW8_DEPTH_MONOTONE_NOGO (FP + EMP; G13a).** Formalise "any amplitude A(depth) that is monotone and
   non-decreasing cannot satisfy G-OUT-M3 and G-OUT-all together".
   - Inputs: the tercile table (M1/M2/M3 R = 0.60/0.91/1.56) and the outer-stack weights as hypotheses.
   - Lean: an order argument over the three terciles.
   - Kill test: the CCC1, HSF and PF captures must all be instances. If one is not, the theorem is false; report
     which.
3. **QW8_BULLET_GATE (FP + EMP; G13a).** Add the Bullet subcluster split (DB1's numbers) as a battery row for every
   cluster mechanism. The cold dark energy is collisionless; gas-tracking and pressure-supported components are
   not.
   - Lean: a component whose flux follows the gas puts the lens peak on the gas, so it is excluded.
   - This turns DB1's numerical fail into a class theorem.
4. **QW8_SYMMETRISER_REAL (FP; certificate).** QW7_CERT_V2_AUDIT found the master certificate's
   `SymmetriserExists` true at k1 = k2 = 1, H = I: the premise is vacuous.
   - Restate it with k1 and k2 pinned to the record's magnitudes, 2a + e eta^2/(H_l Q0^2) and sigma_E/(8K), as
     rational intervals. Prove it or refute it.
   - Either way the certificate drops a vacuous premise.
5. **QW8_STATIONARY_TRUE_MEMBER (FP + numerics; certificate).** The record's member violates MemberBalance, with
   residual -1.0 to -34.7.
   - Find a stationary member by Newton iteration on the slab equations.
   - Certify its existence in Lean with an interval Newton–Kantorovich bound: a contraction on a rational box
     (`ContractingWith.fixedPoint`).
   - This discharges hStationary with a real, non-zero witness, or proves no member exists in the box.
6. **QW8_NONVACUITY_LINTER (FP; all certificates).** NVA1 found 25 defects, and QW7_SYM_PREMISE_AUDIT one more.
   - Write a Lean meta-program, or a script driving `lake env lean`, that for every `def ... : Prop` used as a
     premise in a closure module demands a `theorem <name>_witness` with a non-trivial instance. It rejects
     witnesses that are `rfl` on the identity, zero or `True`.
   - Run it over all 151 closure modules.

## B. Empirical evidence certified in Lean (the gate number itself, not just the theory)

7. **QW8_DATA_HASH_LEDGER (EMP; all gates).** A Lean file that holds the SHA-256 of every input data file a gate
   reads, together with a checker script that recomputes the hashes. Every gate word then binds to exact bytes.
8. **QW8_CERT_XCOP_ROWS (EMP + FP; X-COP / G13a).** Certify the 35-row X-COP line in Lean.
   - Give the rows as rationals (from the frozen capture) and bound log10 by rational intervals.
   - Prove abs(mean) and rms against the 0.05 / 0.10 line for the law alone (FAIL, +0.467).
   - This is the first gate whose verdict is a theorem, not a printout.
9. **QW8_CERT_BBN_LYA (EMP + FP; G-early rows).** Certify the two one-line gates: Delta N_eff = 0 for w < 1e-4
   non-relativistic components, and the Ly-alpha fraction line. Both are rational arithmetic and cheap.
10. **QW8_CERT_SPARC_RMS (EMP; G10a).** Certify G10a's pooled rms <= 0.0660 for the law, as an interval bound over
    the frozen per-galaxy best-Upsilon residual sums. This needs exported rationals of the 175 x 91 sums, about
    4 MB, under git LFS if over limit.
11. **QW8_GATE_CARD_THEOREM (EMP + FP; the card).** Encode the 17 rows as a Lean `Fin 17 → Word` with each word
    proved from items 8-10 or cited by hash. The theorem `card_count : passes = 12 ∧ fails = 3 ∧ ...` makes the
    closure statement checkable in one build.

## C. Red-team the data behind the failing rows (red-team rule; a corrected reading is a data decision, never a theory fix)

12. **QW8_G16_KZ_DATUM (EMP; G16).** The MW row uses K_z(1.1 kpc) = 66.4 ± 2.2 against a base of 92 / 97.
    - Published values scatter: Holmberg & Flynn 2004 about 74 ± 6; Bovy & Rix 2013 Sigma_1.1 about 68 ± 4
      [lit, check].
    - Grade the row on each published datum with its own error, and check the baryon disc model (ISM surface
      density, McKee+2015 [lit, check]).
    - Kill test: if every published datum is below 80, G16 stays FAIL on evidence.
13. **QW8_XCOP_NONTHERMAL (EMP; G13a, X-COP).** X-COP itself published non-thermal pressure fractions (Eckert+2019,
    about 6 % median [lit, check]).
    - Apply the per-cluster published correction to M_HSE, extending XCV1 to the G13a inner band.
    - Kill test: if the corrected shortfall still exceeds 1.4 at R500, the row stands.
14. **QW8_G13A_LENSING_MASSES (EMP; G13a).** Re-grade G13a's inner band with weak-lensing masses in place of
    hydrostatic ones, where public stacks exist (CLASH, LoCuSS, eRASS1 shear [lit, check]). This tests whether the
    2.47 inner shortfall is an HSE artefact.
15. **QW8_BCG_IMF (EMP; G13a inner, SLACS).** BCGs dominate the inner 50 kpc.
    - Apply the sigma-dependent IMF (Posacki+2015, already used by QX26) to the BCG stellar mass in the chain's
      inner band.
    - QX26 did ellipticals and X-COP globally but not the BCG term inside the G13a inner band.
16. **QW8_SLACS_SALPETER_ROW (EMP; SLACS row).** The law alone MATCHES SLACS at Salpeter (z -0.95 / -0.73).
    - Pre-register the reading "IMF per lens from its own measured sigma" with Posacki's relation and grade it.
    - This is a data decision, not a fix. It needs Carl's word before the card moves; prepare the evidence only.
17. **QW8_ERASS1_INDEPENDENT (EMP; G13a).** Rebuild the G13a statistic on eROSITA eRASS1 public clusters
    [lit, check], an independent sample. If the U-shape does not reappear, G13a's datum is sample-specific; if it
    does, the FAIL is robust.

## D. Data rows: make them flip mechanically on release

18. **QW8_DR5_PREREG_LEAN (EMP; G2, G15).** Write the Gaia DR5 wide-binary query, cuts and decision rule now, with
    the rule as a Lean predicate over the future table's summary statistics. On release, one script fills the
    numbers and the row's word is a theorem.
19. **QW8_HUD_SURVEY_PREREG (EMP; G10c).** Pre-register the HUD test on the next public HI catalogues
    (WALLABY / Apertif DR [lit, check]). The row's predictor stays the frozen one; no join of disjoint catalogues
    (Codex hint).
20. **QW8_G11A_LEGACY (EMP; G11a).** KiDS-Legacy and DES Y6 group lensing [lit, check]. Pre-register the table
    supply reading against the universal reading on the new product, so Carl's G11a decision is made on two
    surveys.

## E. The three FITTED numbers: kill tests for a derivation

21. **QW8_KAPPA_HORIZON_TEMP (FP; kappa).** Test whether kappa = 1/2 is the ratio of the de Sitter
    (Gibbons–Hawking) temperature to the Unruh temperature at a0, in the record's own a0 = kappa c sqrt(G rho)
    convention. Use exact symbolic algebra, then Lean.
    - Kill test: the ratio must come out exactly 1/2 with no new constant. k01-k05 closed the action class only,
      not this thermodynamic reading. Check k05's horizon file first.
22. **QW8_SHARE_LYNDEN_BELL (FP; 5.41).** FORMATION_NORM proved that transport selects no amount.
    - Test whether a maximum-entropy (Lynden-Bell) coarse-grained state of the cold field inside turnaround
      selects a share.
    - Kill test: the selected share must land in [5.0, 5.8] at both footings, or the idea dies.
23. **QW8_LSTAR_RECOMB (FP; L*).** Test whether L* = 25 pc equals a recombination-era length of the cold field
    carried to today: the comoving Jeans length at z 1100 under the forest-cap stiffness, divided by the growth
    factor.
    - Kill test: the length within 25 % of 25 pc with no fitted number. TWO_LENGTH's 641x pair must be read
      first.

## F. A mechanism class the record has not closed

24. **QW8_COLLISIONLESS_MASS_FOLLOWING_GALAXIES (FP + EMP; G13a, Bullet).** The lessons above leave one door: a
    collisionless component (Bullet-safe) whose amount follows the member galaxies, not depth or gas.
    - Candidate: the cold dark energy each member galaxy retained at its own formation (RCM1's Newton reading,
      F_c 1.25-1.57) and lost to the cluster by tidal stripping, so that field galaxies, which KiDS sees, keep
      little. The amount then scales with richness, about M^1 [lit, check], which is slower than depth keys.
    - Kill test: KiDS field hosts must stay at F_c <= 0.1 while cluster members donate. Check TDK1 (tidal key,
      +3.9 dex) first and say why this is a different class (history, not a local tidal key), or stop.
25. **QW8_SECOND_ORDER_QUMOND_SUPERPOSITION (FP; G13a outer).** In the law, the phantom density of a cluster plus
    its filaments is not the sum of the parts.
    - Compute the exact phantom density of a cluster embedded in its own measured large-scale environment (the
      X-COP outer profiles to 2 R500) on a 3-D grid, and compare it with the record's spherical, isolated
      phantom density at G13a's outer radii.
    - Kill test: the non-linear term must change G-OUT-M3 by at least 1 sigma in the right sign. If it is smaller,
      the spherical grader is vindicated and the row stays.

## Order of value (my recommendation)

1. Items 1, 2 and 7-11 first. They are cheap, they convert today's string of numerical fails into theorems, and
   they make the card itself certified.
2. Then 12-15. Data red-teams are where a FAIL is most likely to be a datum problem.
3. 4-5 clean the master certificate.
4. 21-25 are long shots. Run them as kill tests only.

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
