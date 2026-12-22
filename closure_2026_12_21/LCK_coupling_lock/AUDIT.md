# LCK AUDIT (independent, Opus)

2026-12-21. Independent reread of `FROZEN_CRITERIA.md` (local 23f5b0d6da), the four lanes, `SYNTHESIS.md` and the Lean files. Nothing in the lane was edited. This file is the only write. kappa = 1/2 FITTED; footings never pooled.

## 1. Words against the frozen rules

**LCK2, EXISTING DATA DO NOT SEPARATE (both footings): OK.** Largest Lambda-vs-evolving pair is 0.301 sigma_tot canonical, 0.117 alt (`lck2.out` 37-60). Rule 2.4 gives the word.
- PROBLEM, small. Rule 2.1 asks for the least-squares slope of log10 a0 against z per datum. The lane uses each sample's own estimator S instead (`LCK2_a0z/RESULT.md` 23). Rule 2.2 names A0ZB5's S, and S is the only quantity in the units of sigma_tot, so the reading is sound. But it is not declared as a reading, and the slopes of 2.1 are never printed.
- On alt, "Lambda" in rule 2.4 is read as A0 (alt lock with Lambda). Read instead as the fixed-Lambda law (flat), the largest pair is C0 vs A0, 1.41 sigma_tot (`lck2.out` 66). Same word. Say so.

**LCK3, CONSISTENT (both footings): OK.** Representatives follow rule 3.3. T-A follows 3.4. Cluster line follows 3.4. Information rows follow 3.5.
- DEPARTURES item 1 (lensing in kappa units): fair and needed. The rule was ambiguous. T-A runs in kappa, where W4-06's facing error (0.252) is smaller than KGD1 L1's (0.340). KGD1 L1 in its place gives p 0.12, same word.
- DEPARTURES item 2 (MIGHTEE and WALLABY enter): required by rule 3.3 ("any other independent data set ... enters"). It is the stricter choice: WALLABY drives the chi2. Without WALLABY, p would be 0.96.
- Wide binaries and dwarfs excluded: a fair reading, declared. My check: adding KGD1 W1 and D5 gives p 0.47 (canonical) and 0.47 (alt); adding KGD1 W2 gives p 0.11. All stay CONSISTENT.
- PROBLEM (presentation). `LCK3_kappa_consistency/RESULT.md` 41 and `DEPARTURES.md` 8 name only W1 and D5, which lie in the band. `SWEEP.md` also holds rows that do not:
  - WBY1 0.695 (+0.057 / -0.027; delta chi2 = 1 only; fit chi2 96/15);
  - KGD1 W2 0.311 [0.270, 0.357];
  - Z08 ATLAS3D 1.010 [0.962, 1.061] and Z08 all-542 0.907 +- 0.060 (stat only);
  - A81 strong lensing 1.183 +- 0.377 (conv; the file calls the lensing kappa-blind).
  
  With WBY1 or ATLAS3D at their stated errors, T-A reads INCONSISTENT (p 0.001 and below 1e-4). Both errors are statistical only, so the frozen words "with a total error" keep them out. The word stands. The RESULT should still name them and say why they stay out.

**LCK1, THEOREM-IN-CLASS: OK, with a reading to declare.** L1 compiles. Its premise is argued in words for the T2 class (n = 0) and for E6 and G2.
- D8, E8 and G1 are covered only after rewriting the switch as theta/(beta a) with beta free (`LCK1_lock/RESULT.md` 51). That matches SHO33's own kill reason for D8, "coefficient of the stop".
- As SHO33 wrote them (beta = 1, freedom in B0/(g f) and p), L1's premise does not hold exactly. The RESULT says so (line 55).
- So the word rests on reading "escape that carries a free coefficient" as "escape whose second use of s carries one". SYNTHESIS line 5 uses that wording, but no departure names it.
- G1 at fixed beta is missing from the not-covered list (`LCK1_lock/RESULT.md` 55). The fixed-beta D8/E8 entry is missing from `SYNTHESIS.md` 18.

**Synthesis, LOCK-ADDS-NOTHING: OK.** See section 7.

## 2. Reruns

OK. I copied every `.out` and `.json` to scratch first.
- `lck2.py`: exit 0, 5/5. `MUTATE=1`: exit 1 (K1 and K4 fail).
- `lck3.py`: exit 0, 4/4. `MUTATE=1`: exit 1 (K2 and K3 fail).
- `lck1.py`: exit 0, 6/6. `MUTATE=1`: exit 1.
- All 10 output files are byte-identical to the originals (sha1). Only file times changed, so nothing had to be restored.
- LCK2 executes the start of `a0zb5.py`, `a0zb3.py` and `rcr1.py` (import only). I checked first that none of that code writes files. `git status` of those folders is clean after the runs.
- Minor. `lck1.py` 31-35: the "slow lock rate" check tests a hard-coded root, not the solved one, so it still passes under MUTATE. It is valid only because check 1 ties that root to the solved ones.

## 3. Independent recomputation in SI (own script, scratch)

OK on every number.
- DES5 sqrt(rho_DE(z)/rho_DE(0)): 1.0087 / 0.8620 / 0.7370 at z 1 / 2 / 3. E(z): 1.7908 / 3.0328 / 4.5677. All six log10 values match A0ZB5 to 4e-5 dex.
- Footings: rho_crit 8.5329e-27; a0 9.3603e-11 and 1.1312e-10.
- T-A canonical: mean 0.4563 +- 0.0530, chi2 4.723 / 4, p 0.3169. Largest pair SPARC vs WALLABY, 1.956. Alt: 0.3773 +- 0.0442, p 0.3171, pair 1.952.
- Stat only: chi2 14.42, p 0.0061, pair 3.57.
- MIGHTEE stat = 0.444 ln10 x 0.0330 dex = 0.0337, sys 0.1503. WALLABY stat = 0.266 ln10 x 0.1043 = 0.0639, sys 0.0833. These match `cfg493_kappa_combined.out` 33-36. The totals rebuilt from dex (0.1545, 0.1050) match the printed 0.154 and 0.105.
- L2 lag: 0.0667 dex at 10 % memory, 0.0334 at 1 %. A0ZB3 pull of a0 ~ H: 2.27 on the symmetric interval. On the upper side alone it is 2.20; the point is outside 95 % either way.

## 4. Sources (more than 8 rows opened)

OK. The value and error are the source's, on the right footing, in every row I opened:
- SHO15 0.533 +- 0.039 +- 0.078 / 0.441 +- 0.032 +- 0.065 (line 1). The 21.5 % row (line 19) and K558-A (line 36, canonical, H0 67.4) also match.
- SHO23: full field (line 1); gas route 11.7 % / 27.4 % (line 15); splits (lines 44, 82).
- SHO36 L2: 0.545, 68 % 0.462-0.639, five-row envelope 0.430-0.701; alt 0.453, 0.356-0.581 (lines 20, 23). The 12 kpc splits match lines 31-34.
- W4-06: register row K636 reads "kappa_Lambda 0.520 +-0.091 stat +-0.235 ... kappa_crit 0.430 +-0.075 +-0.195". The README (line 52) and `w4_06.out` (46-47) agree. The 0.235 is half of the lens-mass envelope 0.406-0.877. W4-06 uses Omega_L 0.685, not 0.6847, a 0.02 % effect.
- CFG493 P2 and P3: lines 33-36.
- SHO32 ceiling 1.41 / 1.17: line 41.
- KGD1 L1, W1 and D5: lines 17, 20 and 37.

Caveat on kernels: SHO15 and W4-06 use the simple law; CFG493 P2 and P3 use nu_mono. RESULT lists this, and in the deep regime the two differ little.

## 5. Lean

OK.
- `LCK1.lean`: exit 0. All 9 theorems use only propext, Classical.choice and Quot.sound.
- `LCK_WORDS.lean`: exit 0. It has no `#print axioms`. On a scratch copy, all 5 theorems depend on no axioms.
- `LCK1_MUTATE.lean`: exit 1. It has 9 twins, each with its own error (lines 45, 139, 152-153, 163, 168, 174, 179, 197, 209). The correct copies in the file raise no error. My log matches `compile_MUTATE.txt` apart from blank lines.
- `LCK_WORDS_MUTATE.lean`: exit 1, 5 `decide` refutations. My log is identical to `compile_words_MUTATE.txt`.
- Every twin is a false statement, not just a broken proof. For example, twin 4 fails when R = 0, and twin 3 fails for n >= 1.

Do the statements say what RESULT claims? Yes.
- `no_pure_number` is a true corollary of `orbit_scales_ratio`. It is meaningful but thin: all the substance is in the premise (s seen only through c_i s^p_i with c_i free).
- `fixed_coefficient_can_lock` is a fair necessity example: with c held fixed, r = K for every s. But K is itself a free number of R, so it shows that a pure number is possible, not which one.
- L1's premise is stated honestly as not in Lean: `LCK1.lean` 9-14, RESULT 34 and 61.
- Minor: `LCK_WORDS.lean` 31-35, `no_separable_lock_prediction`, covers only the within-footing pairs. The alt lock against the flat law (at most 1.41) is not in Lean. The conclusion still holds.

## 6. Claims

Mostly OK. Every number in SYNTHESIS and the four RESULTs matches an `.out` file or its source. Places where the text claims the record already has something, checked at source:
- README 487 (rev. 8) has the quoted words "an empirical boundary condition this class of actions cannot derive".
- README 377 has a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0)).
- A0ZB5 RESULT 9-20 and 44-51 match.
- A0ZB3 RESULT 30-31 and 39 (E rows: EXCLUDED in the primary, NOT EXCLUDED in five rows) match.
- The LCK1 case table matches SHO33 RESULT 39-62 and `sho33.out`.
- The LCK4 lines spot-checked at source (README 11, 113, 511, 539, 717; STANDING 112-113; flagship 20-22, 31-35) match.

No statement says kappa = 1/2 is derived, and none pools the footings. No home path or e-mail appears. "Carl" appears in LCK4. One surname appears once, inside a quoted deposit title (`PLACES.md` 60); it is the title of a record item, not a personal reference.

PROBLEMS (wording, none moves a word):
- (a) The window. `LCK1_lock/RESULT.md` 4 and 54 use "r 50 to 114", "0.47 to 0.71". `SYNTHESIS.md` 14 calls it "the measured window". This is the old 0.59 +- 0.12 window, which SHO15 (lines 46, 104) says no file derives. Use SHO15's window instead: canonical 68 % 0.452-0.628 (r 64-123), 95 % 0.386-0.735 (r 47-169). The misses (5.01, 8.68, 4.34, 2.89) are unchanged.
- (b) `LCK1_lock/RESULT.md` 30 and `SYNTHESIS.md` 12 call F6 and G2 "identities, not attractors". They are delayed relaxations toward H, which is L2's setting. Only D2, D3 and E3 are identities.
- (c) `SYNTHESIS.md` 5 says the distance split "explains" SPARC vs WALLABY. `LCK3_kappa_consistency/RESULT.md` 23 says flow samples "sit near 0.3 to 0.37". Both are selective:
  - SHO15 route B splits only 0.569 / 0.524;
  - SHO23 (b) splits 0.535 / 0.447, with a 35 % chance by relabelling;
  - SHO23 (a) itself is at 5.1 %;
  - MIGHTEE also uses flow distances and sits at 0.444.
  
  Write "is consistent with" and cite both routes.
- (d) The Milky Way row's own caveats are missing (SHO36 RESULT 27-38, 47):
  - both halves of the curve ask for a larger kappa (0.803, 0.615);
  - the full-range L2 without the shared 3 % level term gives 0.733;
  - halo-free star counts push it higher.
  
  My check: MW at 0.733 gives p 0.12, still CONSISTENT. But "SPARC, the Milky Way and lensing agree to 0.1 sigma" (`SYNTHESIS.md` 51) needs that caveat.
- (e) LCK4 draft (`LCK4_wording/RESULT.md` 7, `SYNTHESIS.md` 60). "1/2 ... lies inside what the law's own fits measure ... agree within their errors" can be read as each set agreeing with 1/2. On alt, the LCK3 mean is 0.377 +- 0.044, 2.8 sigma below 1/2. WALLABY is 2.2 sigma (canonical) and 3.2 sigma (alt) below 1/2. Say "agree with each other" and give these pulls.
- (f) `SYNTHESIS.md` 5, on a0 ~ H: add "row-dependent; 1.48 sigma with A0ZB5's systematic" (as line 31 does). The 1.60 stat-only maximum (line 30) omits A0ZB5's other reading (S2 bars as 95 %: 2.76).
- (g) "Written before T-A was computed" (`DEPARTURES.md` 3) cannot be checked. The files are untracked, and DEPARTURES.md has the same time stamp as `lck3.py`.

## 7. Is LOCK-ADDS-NOTHING right?

Yes, by the frozen rule.

Strongest case for LOCK-PREDICTS-NEW:
- The lock turns the footing choice into an a0(z) prediction: flat on canonical, a0 ~ H on alt. A0ZB3's primary row puts a0 ~ H outside its 95 % interval, so the lock seems to pick the canonical footing.
- For a named future datum the alt lock differs hugely from flat: about +0.58 dex at z 2.5.

It fails both clauses:
- On data in hand the lock-vs-flat gap is at most 1.41 sigma_tot (1.19 stat only on A0ZB3's own sample), below 2.
- Every lock prediction is already in the record: a0 ~ H is A0ZB1 C and A0ZB3 E; sqrt(rho_DE) is README 377 and A0ZB5's registration; the z ~ 2.5 test is pre-registered in README rev. 8.
- The lag of L2 adds a free rate, not a prediction. SHO33 section 4 already has forgetting against drift.
- D2's monotone quintessence drift is SHO33's own and at most 0.05 dex/z.

Strongest case for NOT EVALUABLE:
- No healthy action in the record carries an evolving-a0 lock except D2, which ties a0 to rho_DE by construction (A0ZB5 line 17, AZT1). So the "lock" is not a consequence of the adopted theory.

It fails:
- The criteria define the lock kinematically (r fixed), and D2 is a record class.
- Every needed number was reproduced: K1, K4 and K5 pass, and all LCK3 inputs match their sources.

The verdict could cite more record than it does. README rev. 8's k04 (four-form flux) already makes a0 proportional to sqrt(G rho_Lambda) "structural" with kappa a free coupling ratio. That is the coupling reading, on record since 2026-09-06.

Recommended addition: SYNTHESIS should name the future datum (A0ZB5 registration; README rev. 8 z ~ 2.5 pre-registration) and say it is already in the record. That makes clause (b) explicit.

Audit word: CONFIRMED WITH CORRECTIONS. All corrections are wording or presentation; no word moves:
1. Use SHO15's measured window in place of the old 0.47-0.71 window (LCK1 RESULT 4, 54; SYNTHESIS 14).
2. Declare the LCK1 reading: free coefficient on the second use of s, with D8/E8/G1 covered via beta. Add G1 at fixed beta to the not-covered list, and the fixed-beta D8/E8 entry to SYNTHESIS 18.
3. F6 and G2 are lagging attractors, not identities.
4. Name the excluded off-band rows (WBY1, KGD1 W2, Z08 ATLAS3D and all-542, A81) and why they stay out.
5. Soften "explains" and the flow range; cite route B and SHO23 (b).
6. Add SHO36's Milky Way caveats.
7. LCK4 draft: "agree with each other"; give the pull of 1/2 from the alt mean (2.8 sigma) and from WALLABY.
8. LCK2: declare S in place of the slope, and the alt "Lambda" reading.
9. Note the narrower scope of `no_separable_lock_prediction`; add `#print axioms` to LCK_WORDS.
10. Add "row-dependent, 1.48 sigma with systematics" to SYNTHESIS 5, and name the future datum as already in the record.
