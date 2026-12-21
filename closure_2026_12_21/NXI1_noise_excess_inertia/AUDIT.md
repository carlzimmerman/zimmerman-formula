**CONFIRMED WITH CORRECTIONS: kappa = lambda/2 does follow exactly from the premises, but one premise is missing from the list (which kind of mean P1 uses), and on the only density the premises cover the route fails its own SPARC line.**

kappa = 1/2 stays FITTED. The lane does not predict 1/2. It is what the free choice lambda = 1 gives, and the lane's own theorem `half_iff_unit_coupling` says so.
Wording I would sign: "CONDITIONAL: kappa = lambda/2 follows exactly from P1 to P5, with P1 read as a mean over imagined copies of the universe, in an empty universe with only dark energy, flat vacuum subtracted, three fields. 1/2 is the choice lambda = 1. On that footing the SPARC word is FAILS."

Audited 2026-12-21 by an agent that did not write the lane. Versions (sha256, first 8): criteria 13136e0e, NXI1.lean 74336224, NXI1_MUTATE.lean 62f6b4c6, nxi1.py 1122253e, nxi1.out 03b44705, nxi1_sparc.py 8616cfc5, nxi1_sparc.out abcae180. Later versions are not covered.

## Errors, worst first

1. **A premise is missing: the kind of mean in P1** (`FROZEN_CRITERIA.md` l.11; no test in l.70-78). The left-over noise barely changes in time: its correlation falls to half only after 73 Gyr (4.16/H). So a body never samples the mean. It sees one fixed noise vector. I simulated a time average over 13.8 Gyr, with the left-over two-point function as the noise's correlation. At g = 0.05 a0 the pull differs between bodies by 11 times the law's value, and 45 % of bodies get the wrong sign. At 0.3 a0 it is 1.8 times and 28 %. The law exists only as a mean over imagined copies of the universe. That is one more postulate. The older three-component note states this need openly (`closure_2026_12_16/TVP1_kappa_half_note/TVP1_kappa_half_2026.tex` l.85).
2. **D1 is not "AG6B A5, unchanged"** (criteria l.61). A5 needs both footings to pass (`argon_push/AG6B_saturating_vacuum_microphysics/FROZEN_CRITERIA.md` l.28, `ag6b_sparc.py` l.148). `nxi1_sparc.py` l.75 and l.116 score each footing alone. By the record's rule this curve FAILS, exactly as F-2 did: canonical misses, alt passes. The miss is small: 0.1102 against 0.110, and kappa = 0.503 would pass.
3. **The "PASSES" is on a footing the premises do not reach.** P3 needs an exactly de Sitter universe, so rho in P5 is the vacuum energy alone (`NXI1.lean` l.790 says this; criteria l.15 does not). That is canonical only, and canonical FAILS. The first-line rule (criteria l.50) asks for FAILS on both footings, so it never fires. RESULT.md should still say at the top that the route fails its own second prediction where it applies.
4. **P4 is worse than "open"** (criteria l.14). T^2/12 comes from subtracting the flat vacuum. The usual covariant subtraction of curved-space theory gives -H^2/(24 pi^2), which is -2 times the lane's +H^2/(48 pi^2). No Gaussian noise has a negative variance, so there the law does not exist. For a variance alpha R, kappa = 12 pi sqrt(alpha), and 1/2 needs alpha = 1/(576 pi^2). That is a second free number beside lambda.
5. **Rule S3 is quoted but its consequence is changed** (criteria l.48-49). The rule says a route that is 1/2 only because three dimensions were built in is **void** (`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md` l.72-73). The criteria say "reported as a limit". The lane's own list has 0.333, 0.424, 0.566, 0.625 for 1, 2, 4, 5 components. The register row must say S3 is not passed.
6. **The prior-work lines are wrong twice** (criteria l.39-41).
   - TVP-1 is not "the same three fields". Its noise is 2.17 times larger. TVP's noise in P1 gives kappa 1.085; this lane's noise in TVP's rule gives 0.230. So the two routes to exactly 1/2 contradict each other on the size of the same noise. RESULT.md must say so.
   - MOND-DYN2 is not "excluded". Only its fixed-noise floors are. Its own model passes its SPARC curve check (A = 1.018).
7. **"NOT DISTINGUISHED" must not be read as "the data cannot tell".** The word tests D against 0, but a true curve would give D near -160 (`nxi1_sparc.out` l.7). Against my mocks the data lie +4.4 and +3.7 sigma from "this curve is true" on canonical (centres 0.5, 0.6) and +3.3 and +2.4 on alt. They lie only +0.6, -0.3, -0.6, -1.7 from "the adopted law is true". The word also rests on the kinder centre: canonical at 0.5 alone is +2.3 sigma, LEANS AGAINST. Limit: if the true mass-to-light centre is 0.8, alt drops to about 1 sigma; canonical stays at 2.6 or more.
8. **D3 prints only the kinder error** (`nxi1_sparc.py` l.107-109; criteria l.66 asks for both). The fitted kappa is 0.659 canonical and 0.546 alt. With the lane's own 9.6 % error, 1/2 is off by +2.9 sigma on canonical (+0.9 alt). The output shows only +1.7 and +0.5, from the 16.4 % error.
9. **4 % is not the chance rate** (`nxi1.py` l.79-93). The 48-option grid was fixed after the values were known, and 32 options lie above 0.9 because three of its four couplings were already known to miss. Quote the criteria's own trial list: 9 of 40 in the band (22 %), 2 of 40 exactly 1/2. The band 0.59 +- 0.12 has no source on file (SHO15 RESULT l.46). In SHO15's window, 0.452 to 0.628, it is 11 of 40 (28 %).
10. **Small.**
    - Lean: `gauss_isNoise` has no wrong twin, though criteria l.91 promises one for each main theorem.
    - Four twins fail for weak reasons: `rms_not_half` (a rewrite does not match), `floor_not_half` (its bound could not prove a true 5.5 < either), `gN_bounds` (shape mismatch), `premises_exist` (false only because the coupling was made negative).
    - `Premises` (l.777) does not list the Gaussian shape or the three components; they sit in `gauss` and `E`.
    - `nxi1.py` l.55 and `nxi1_sparc.py` l.21: the series term is y^4/280, not y^4/840. Effect below 2e-8.
    - `nxi1.py` l.126: "no noise at all beyond z = 0.028" is wrong. The variance is negative there, so P4 has no meaning. l.3 names a section 6 that does not exist.
    - The perihelion shifts are backward; the output does not say so. Criteria l.36: the gap to the usual relation is 0.070 dex, not 0.076.

## Departures from the criteria

- Three of the four mutations are only checks inside `nxi1.out`; only 4 pi G has a `_MUTATE` file (l.97). One twin is missing (l.91). D3 prints one error of two (l.66).
- Not in the criteria: centres 0.4, 0.7, 0.8 (marked "beside", they decide nothing); a SPARC mutation run; the mock settings (canonical, centre 0.5 only although 0.6 decides, 5 % floor, correlated noise).
- From the campaign rules, not the criteria: the identity checks I1 to I8 are not printed. No DEPARTURES.md existed when I finished.
- Order of work: kept. Criteria committed 17:37:58, script 17:39, Lean 17:52:09, SPARC 17:52:30, then audit. A revised Lean file and an extra covariant-subtraction script were being prepared outside the lane from 17:58, after the SPARC numbers. They need an entry.

## Hidden inputs

- 1/2, 32 pi, 5.7888 and measured values of a0 or kappa are not used before the result, in Python or in Lean.
- The 1/2 is lambda times the root of (8 pi/3)(1/4 pi^2)(1/12)(9 pi/2) = 1/4. Given the other premises, lambda = 1 is equivalent to kappa = 1/2. Unit coupling is a free choice: in Gaussian field units the same words give 1.77.

## What I checked (own code; the derivation before reading the lane's scripts, the direct floor and all SPARC numbers after)

| quantity | mine | lane |
|---|---|---|
| a0/sigma; thermal variance/T^2 | 3.759942; 0.0833333 | 3 sqrt(pi/2); 1/12 |
| de Sitter less flat; kappa | H^2/(48 pi^2); lambda/2 | same |
| pull left over; accelerated path; direct floor kept | 0.424413 a0; 0.4969; 5.8192 | 4/(3 pi); 0.4969; 5.8192 |
| with matter: variance; kappa canonical, alt; zero at | (2a''/a - H^2)/(48 pi^2); 0.1405, 0.1163; z = 0.028 | same; 0.141, 0.116; 0.028 |
| curvature term that removes matter | 3/2 | 3/2 |
| friction, proton and electron (per s) | 1.134e23, 6.18e19 | 1.13e23, 6.18e19 |
| perihelion Earth, Mars, Saturn (mas/century) | 868, 1067, 2683; alt 1048, 1288, 3239 | 868, 1067, 2666; alt 1049, 1289, 3221 |
| density 3 a0^3/(pi A (a0+A)^5) | returns g^2/(a0+g) at 5 points, 15 digits | returns it at 3 points, 1e-8 |
| D1 canonical, alt | 0.11017 at 0.72, 0.10489 at 0.67 | 0.1102, 0.1049 |
| D2 (canonical 0.5, 0.6; alt 0.5, 0.6) | 174.4, 111.2, 78.8, 6.3 (+- 74, 75, 68, 69) | 174.3, 111.1, 78.7, 6.3 (+- 75, 76, 70, 70) |
| D3 log10 a0, this curve | -9.908 +- 0.032 | -9.909 +- 0.032 |
| mocks: this curve true, adopted true | -158, +127 | -160, +121 |

- Lean recompiled: exit 0, 23 theorems, only the three standard axioms, no `sorry`. Statements say what the docstrings and criteria claim. No hypothesis is contradictory, empty or the conclusion in disguise. The integrals are real ones. All 22 twins fail, and I proved in Lean that all 22 twin statements are false.
- SPARC script: signs, galaxy bootstrap, fitted floor, mock control and word logic are as frozen. I found no sign of a choice made after seeing numbers.
- Prior work: the F-2 description is right; F-2 is P1 with one component. I found no earlier lane with this law in three components or with this derivation. Parts were on record and should be cited: T^2/12 for a canonical field at the de Sitter temperature (`fable_independent_2026/kappa_slot_2026`, KS02: 1.447 and 2.047 under another rule) and the exact mean of |g + A| (HTE-DYN1 section 3, used as the observed pull).

## What I could not check

- Whether P1 or P2 is true. Only the curve shape tests them.
- Published sources: nothing was downloaded. Milgrom 1999 was not opened, planetary limits were compared only with SHO12, and the covariant value rests on my own series and the textbook result from memory.
- The SPARC tables, the mass-to-light priors and the origin of the 0.110 line: taken as given.
- Whether anyone saw a SPARC number before the criteria. File times fit the stated order; they cannot prove it.
- Prior work under other names: I searched tracked text only.

## Second pass

**Verdict unchanged: CONFIRMED WITH CORRECTIONS.** Every number in RESULT.md that I could check matches an output or this audit. The changes below are to sentences.
Versions (sha256, first 8): RESULT.md 4214da0d, DEPARTURES.md 78811678, NXI1.lean 2b4ff037, NXI1_MUTATE.lean 8fbe009d, compile.sh c1bb52f2, check_lean.py c68720b5, check_lean.out 8108d03e, compile.txt fd84ca61, compile_MUTATE.txt eae189f4, nxi1.py a1101f8e, nxi1.out 96516850, nxi1_MUTATE.out 14663061, nxi1_covariant.py c28f5f56, nxi1_covariant.out 7d765d51, nxi1_sparc.py e898792c, nxi1_sparc.out ec286c09, nxi1_sparc.json 9b577f21, nxi1_sparc_MUTATE.out fd4ff6c2, nxi1_sparc_MUTATE.json 4bb44505. The criteria are unchanged (13136e0e).

Required changes, worst first:
1. **RESULT l.1, l.3-5 and l.27 hide the second free number.** Given the premises, 1/2 is lambda = 1. But P4 is itself a free choice that sets the number: kappa = 12 pi lambda sqrt(alpha), so 1/2 fixes only lambda^2 alpha = 1/(576 pi^2). l.27 says "nothing else"; l.28 says the opposite. First line I would sign: "CONDITIONAL, and it fails its own test where it applies. kappa = lambda/2 follows exactly from the premises (Lean), but 1/2 needs two free choices, lambda = 1 and the flat subtraction. Not a derivation." Add to the bold paragraph: "The usual covariant subtraction gives a negative variance and no law. The mean in P1 is over imagined universes; no body samples it."
2. **RESULT l.15 drops "conformally coupled"** (criteria l.12 has it). It is needed. At four other couplings to curvature (0.01, 0.10, 0.15, 0.18 in place of 1/6) the resting reading less the flat vacuum grows without end as the two times approach, so there is no T^2/12. The value in l.30 needs it too. The header of `NXI1.lean` (l.10) has the same gap.
3. **DEPARTURES l.22 and RESULT l.76 read as if the weak wrong copies were repaired.** The first pass found them in the repaired file, and they have not changed: `rms_not_half`, `floor_not_half`, `gN_bounds` and `premises_exist` still fail for weak reasons. Name all four. What closes the gap: all 26 wrong statements are now proved false in Lean, so l.80 can say 26. That proof is not in the lane folder; add it or say so.
4. **RESULT l.37 is too broad.** It holds for the vacuum variance of a free scalar field, not for "any route". A difference between two states of the same space carries no alpha.
5. **RESULT l.3: the bold FAILS rests on a miss of 0.0002 dex, and the primary test D2 says NOT DISTINGUISHED on the same footing.** Section 3 says so, the top does not. Say it there, and point to the +4.4 / +3.7 sigma of l.48, which is the stronger evidence against the curve.
6. **RESULT l.61-62: right conclusion, wrong reason.** 0.133 only shows that the coupling would not be 1; 3.76 would give 1/2. The adopted law's noise is not free-field noise because it is not Gaussian: its mean size over its rms is 0.577, a Gaussian has 0.921. `nxi1.out` l.29 has the same slip.
7. **RESULT leaves out three stress results** that the criteria (l.70) promise in full; they are only in `nxi1.out` (l.43, 51, 53). Noise read along the body's own path gives 0.497, not 1/2. The direct floor kept gives 5.82. The curvature-term reading gives 3/2.
8. **RESULT l.54 quotes only the kinder footing.** If the true mass-to-light centre is 0.8, canonical, the only footing covered, is still 2.6 to 2.9 sigma from "this curve is true". Alt drops to about 1.
9. **RESULT l.85 is wrong for one script.** `nxi1_covariant.py` has no control mode. With `NXI1_MUTATE=1` it prints the same output and exits 0.
10. Small. RESULT l.31: the noise takes 73 Gyr to fall to half (97 % is left after 13.8 Gyr); it does not keep its value that long. l.4: write "campaign rule S3", since the lane has its own test S3. l.60: "escapes the screen" can be read the wrong way round; write "every isotropic noise needs a screen". l.71: the searches have no log. l.75: not all 26 theorems are about integrals; the two de Sitter limits start from functions put in by hand. l.80: I recompiled the Lean file, I did not rebuild it. l.31-32, l.54 and l.80 quote audit numbers that have no script in the lane. DEPARTURES l.7: add that the frozen mock control ran on canonical, centre 0.5, only. `nxi1.out` l.73-74: I4 to I7 are sentences, not tests. The register row is not written yet; it must say that S3 is not passed.

Went in properly: the kind of mean, the rule for both footings, canonical only, P4 as a choice, S3 void, the size conflict with TVP-1, MOND-DYN2, the mock distances, both D3 errors, the chance rate, the copy for `gauss_isNoise`, the series term, the negative variance, the backward shifts, 0.070 dex. No frozen word moved.
Lean: recompiled from copies, because `compile.sh` writes into the lane. Exit 0, 26 theorems, three standard axioms, no `sorry`, output identical; 26 of 26 wrong copies fail. The three new theorems say what RESULT l.28-30 claims, with no hidden or contradictory hypothesis. `kappa_curvature_coefficient` has lambda = 1 built in. The four new wrong copies are false statements.
Covariant value: -H^2/(24 pi^2) confirmed by four routes of my own (zeta function on the 4-sphere, mode sum on a static closed universe, spacelike separation, limit of a small mass). alpha = 1/(576 pi^2) confirmed.
Mock distances, own generator, likelihood and optimiser, 24 mocks each: +4.5, +3.7, +3.4, +2.5 from "this curve is true"; +0.8, -0.2, -0.4, -1.6 from "the adopted law is true". They agree with the lane's to about 0.1. All scripts rerun from copies: outputs identical.
Not checked: Jordan 2004 and the four searches (nothing was downloaded). Milgrom 1999 was not opened; l.66 agrees with HZN1 (H3a, H3b), which read it. Hollands and Wald 2001 agrees with my memory only.
