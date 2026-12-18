# HNC1: four corrections to the halo no-go (NOGO1) and the joint closure statement (JCL1)

2026-12-18. Record files only: no new data, no network, no frozen file and no deposited file edited. kappa = 1/2
FITTED; footings canonical / alt, never pooled. Nothing here is a measurement, nothing here says the data favour the
framework, and no label or scorecard word moves. Every number below is printed by `hnc1_check.py` (52 of 52 checks,
`hnc1_check.out`); the logic is in `HNC1.lean` (16 theorems, exit 0, `compile.txt`).

The four items were first listed in a review of 2026-11-29 that was kept local and never committed, so they have no
public date before today. Each was re-derived here from the record's own files before being filed. The review's own
script and Lean file were run once for comparison and agree with this lane. On 2026-12-18 `origin/main` held no
correction lane for any of the four; item 2 had been noted in passing by a later lane (see there).

| item | verdict | deciding numbers (canonical / alt) | effect on the no-go |
|---|---|---|---|
| 1 supply bounds in the Lean skeleton | **HOLDS** | supply 59.48612 / 59.50285 M_b against the assumed 59.5; at x = 60 the supply minus the demand is -0.01596 / +0.00077 M_b | route C2 stands in all 24 cells, by at least 24.10 / 32.44 M_b, now with bounds the inputs meet (61 r_M, 60 M_b) |
| 2 "Jeans wavenumber exactly mu_K at any density" | **HOLDS** (wording) | k_J^2 = mu_K^2 Q (Q + 1)/2; k_J / mu_K = 1.007497 at Q = 1.01; 1 + 7.5e-7 at the record's galaxy offset | none: the smallest window gap is +0.78 dex, the correction 3.3e-7 dex |
| 3 "four exits ... and H10" | **HOLDS** | route C5 uses H10 and the tested key's ordering (early q >= 180071 / 180084 above galaxy q <= 2844 / 3114) | the fourth exit is weaker than stated; no key with the other ordering is on the record |
| 4 "5-28 % at 100 kpc" for the negative-charge door | **HOLDS** | old supply: 0.052-0.281 / 0.048-0.257; with the later supply, KiDS cells: 0.759-1.000 / 0.693-1.000 | the door stays CLOSED, on NDT1's grounds (not static; an edge again), not on this amount |

## 1. The supply wall: the Lean bounds do not cover the alt supply

**What the record says today.**
- `closure_2026_11_24/NOGO1_counted_once_halo_no_go/NOGO1.lean`, lines 168-171: the hypothesis bundle has
  `hReach : 60 ≤ c.x` and `hSupply : c.S ≤ 59.5`; lemma `supply_wall` (line 70) proves X(x) > 59.5 for x >= 60, and
  the tail case of `no_go` joins the two.
- `THEOREM.md` of the same lane: H4 "In the Lean skeleton this is x >= 60"; H6 "at most X_s = 59.49 (canonical) /
  59.50 (alt) M_b"; H7 "X(x) > 59.5 for x >= 60".
- `nogo1_check.py` item N12 compares the supply as the printed strings "59.49" and "59.50".
- The deposit (version 1.2, DOI 10.5281/zenodo.24651726) carries `NOGO1.lean` and `THEOREM.md` in its supplement.

**What is wrong.** The alt supply on the record is 59.50285020948403 M_b, above 59.5 by 0.00285. The Lean hypothesis
`S ≤ 59.5` is therefore not met by the alt input, and the certificate as compiled does not cover that footing. The
gap cannot be closed by keeping the reach bound: X(60) = 59.5020832972, so at exactly 60 r_M the alt supply covers the
law's demand, by 0.00076691 M_b. Read at two decimals (59.50 against X(60.00) = 59.5021) the sign is the other way.
The canonical supply, 59.486123673272104, meets the hypothesis.

**The check** (`hnc1_check.py` C1.1-C1.10; `HNC1.lean`).
- One supply per footing, identical in RRG1, TDK1 and ONE1, equal to the mean of PD1's 33 mass nodes at z 0; one set
  of turnaround radii, identical in RRG1, HRE1 and TDK1.
- Exact test in rationals: X(x) <= S if and only if x^2 <= S (S + 1) (Lean `affordable_iff`).

| | canonical | alt |
|---|---|---|
| supply S (M_b) | 59.486123673272104 | 59.50285020948403 |
| S - 59.5 | -0.01387633 | +0.00285021 |
| S - X(60) | -0.01595962 | +0.00076691 |
| radius the supply funds, sqrt(S (S + 1)) (r_M) | 59.98403982 | 60.00076694 |
| turnaround radii of the 12 cells (r_M) | 84.0817 to 232.2808 | 92.4415 to 255.3753 |
| shortfall X(x_ta) - S over the 12 cells (M_b) | 24.0971 to 172.2952 | 32.4400 to 195.3729 |

- Is +0.00077 resolved? PD1's 33 nodes spread by 1.2e-5 M_b, and the smallest alt node is still 0.000761 above X(60).
  The supply was also re-integrated here with a separate solver (tolerance 1e-12): 59.48611736 / 59.50284428, within
  6.3e-6 / 5.9e-6 of the stored values.
- Lean: `supply_wall_61` (x >= 61 and S <= 60 give S < X(x)), `alt_affords_sixty`, `alt_supply_above_59p5`,
  `canonical_short_at_sixty`, and `cells_canonical`, `cells_alt` for the six distinct turnaround radii of each footing.

**What follows, in both directions.**
- Against the record as certified: `no_go` and `nogo1` did not establish route C2 on the alt footing, because their
  hypothesis H6 fails for the recorded alt supply. The sentence "X(x) > 59.5 for x >= 60" is true and does not bound
  that supply.
- For the no-go: with the bounds 61 r_M and 60 M_b the hypotheses are met by all 24 recorded cells and the tail route
  is closed on both footings. The smallest margins are 24.0971 (canonical) and 32.4400 (alt) M_b, at log M_b 11.5,
  z 0.3. Route C2's conclusion in `THEOREM.md` is unchanged.

**What it does not say.** The supply itself is not re-examined: it still rests on the retention of 0.0909 of the
patch's baryons (`THEOREM.md` H6), which is assumed. The 0.003 M_b is a property of the stored model numbers, not a
measured quantity. The cells at z 0.3 use the z 0 share; PD1's share at z 0.3 is 58.57 / 58.59 M_b (for information).
Routes C1, C3, C4 and C5 are not touched by this item.

**Still owed.** A corrected skeleton in the next version of the deposit (bounds 61 and 60, or a pointer to
`HNC1.lean`); `THEOREM.md` H4, H6 and H7 worded to match; item N12 of `nogo1_check.py` testing the inequality on the
stored numbers, not on printed strings. `closure_2026_12_08/SWE1_supply_wall_external_field/swe1.py` also carries the
supply as 59.49 / 59.50; it was not re-run here.

## 2. The Jeans wavenumber is mu_K in the cold limit, not at every density

**What the record says today.**
- Deposit v1.2, `closure_2026_11_28/deposit_nogo1_v1_2/NOGO1_counted_once_halo_no_go_2026.tex`: line 264 "The dust
  term's Jeans wavenumber is exactly mu_K at any density (L1)"; line 273 "Jeans wavenumber (the density cancels)";
  line 384 "The dust's Jeans wavenumber is mu_K at any density".
- `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md`, section 5, result 2: "exactly mu_K at
  any density [N39]".
- `closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/RESULT.md`, line 35: "exactly 1/mu_K, whatever the
  density (L1)".

**What is wrong.** The lemma those sentences cite does not say that. FLH1's criteria claim "k_J -> mu as Q -> 1", its
derivation prints k_J^2 = mu^2 Q (Q + 1)/2 "-> mu^2 at Q = 1", and `FLH1.lean` L1c proves that identity and the value
of the polynomial at Q = 1. With the density rho = mu^2 (Q^2 - 1)/(2K), Q depends on the density, so k_J does too:
k_J^2 / mu_K^2 = (1 + u + sqrt(1 + u))/2 with u = 2 K rho / mu_K^2. In k_J^2 = K rho / c_s^2 a factor (Q - 1)
cancels, not the density.

**The check** (C2.1-C2.14; Lean `jeans_excess`, `jeans_above_stiffness`, `jeans_equal_iff`).
- Own derivation from L = mu^2 (Q - 1)^2 / (2K): k_J^2 = mu^2 Q (Q + 1)/2 = mu^2 [1 + (Q - 1)(Q + 2)/2]. Equality
  with mu^2 holds only at Q = 1, which is zero density; at every positive density k_J is above mu_K.
- At Q = 1.01, k_J / mu_K = 1.007497.
- At Newtonian order the dust is an n = 1 polytrope, p = K N^2 / (2 mu^2) in the charge density N, and there
  k_J^2 = K N / (dp/dN) = mu^2 at every N. So the sentence is exact at Newtonian order, which is the no-go's stated
  order (H12), and not for the relativistic density and sound speed that L1 and the Lean use.
- A later lane had the identity right in passing: `closure_2026_12_06/HOLD1_holding_mechanism_tie_a0_to_lambda`
  quotes the sentence with "(to leading order in Q - 1)" and writes k_J^2 = mu_K^2 Q (Q + 1)/2 in its ledger. It
  filed no correction.

**What follows, in both directions.**
- Corrected sentence: the dust's Jeans wavenumber is mu_K at Newtonian order (equivalently in the cold limit Q -> 1);
  in full, k_J = mu_K sqrt(Q (Q + 1)/2), which is above mu_K and depends on the density.
- For FLH1's result: nothing moves. At the offset the record itself gives for galaxy wells, Q - 1 about 1e-6
  (SLR1 REQUIREMENTS.md, row W1), the correction is 7.5e-7 in k_J, or 3.3e-7 dex, against window gaps of
  +0.78 / +0.89 dex at the forest and +6.50 / +6.60 dex at BBN. The word EMPTY stands as graded.

**What it does not say.** It gives no evidence that any gap closes. Q at the early lines (z 3400, BBN) was not
recomputed here; those lines are themselves the conditions for the component to be cold, which is the limit in which
the sentence holds.

**Still owed.** The three sentences of the paper in the next version of the deposit. Lanes of 2 to 5 December that
repeat the sentence (RPS1, ARA3, STF1, FBR1, JDB1, X14B) were not edited and not re-run here.

## 3. Route C5 uses the ordering of the tested key, not H10 alone

**What the record says today.**
- `JOINT_CLOSURE_STATEMENT.md`, section 6: "C5 (the key) H10" and "Keeping the halo as counted-once charge needs four
  exits at once: H12 or H5, H4 or H6, H8 and H10".
- `closure_2026_11_28/JCL1_joint_closure_statement/JCL1.lean`, line 21: `J1_four_exits` takes `noC5 : ¬ H10` and
  concludes `¬ H10`; J3 and J6 read route C5 the same way.
- Deposit v1.2, paragraph "Combinations" (lines 390-392): "C5 uses H10 ... therefore needs four exits at once: H5 or
  H12, H4 or H6, H8, and H10".
- H10 in `THEOREM.md`: "The stiffness mu_K is a nonincreasing function of one key q. Keys closed on the record may
  not be used".

**What is wrong.** The proof of C5 uses more than H10. `NOGO1.lean` line 209, `no_tested_key`, takes the tested key's
two numbers as separate premises: early q at least 180071 and galaxy q at most 3115. Its lemma `window` says a
nonincreasing stiffness is stiff early and soft in galaxies only if the early key value is BELOW the galaxy one. So C5
excludes a key under H10 only when that key's early value is at least its galaxy value. Read as written, "the exit is
not H10" says that every nonincreasing stiffness of one open key fails, which is not proved. `THEOREM.md` itself is
careful here (C5 is titled "no tested key", and "C5's key list [is] the record's, not every conceivable one"); the
overstatement is in the four-exits certificate, in section 6 of the closure statement and in the paper's paragraph.

**The check** (C3.1-C3.8; Lean `window`, `ordering_premise_needed`, `four_exits_with_ordering`, `H10_can_be_kept`).
- The tested (tidal) key has the excluded ordering on both footings: early q >= 180071.4 / 180084.1 at z 3400,
  galaxy q <= 2844.4 / 3114.1.
- The ordering premise cannot be dropped. Witness: f(q) = 1e7 / (1 + 2e7 q) per Mpc on q >= 0 is nonincreasing, has
  f(0) = 1e7, above W1's 198 and 8.89e6 per Mpc, and f(1) = 0.49999998, below W1's 1.00 / 0.77 per Mpc. Early key
  value 0, galaxy key value 1.
- With C5's full premise set (H10 and the ordering O), and C4 as the record lists it (H1, H3, H9, H10), the fourth
  exit of J1 becomes: not H10, or else both not H9 and not O. A model exists in which H1, H3, H7 and H10 all hold and
  no route applies.

**What follows, in both directions.**
- Against the closure statement: the no-go does not exclude nonincreasing one-key stiffnesses as a class. It excludes
  the keys that were tested. Corrected sentence: keeping the halo as counted-once charge needs H12 or H5, H4 or H6,
  H8, and either H10, or H9 together with a key whose early value lies below its galaxy value.
- For the closure: the witness is a function of an abstract number. It supplies no physical variable that is smaller
  early than in galaxies, no source for the energy of the switch and no halo. No such key is on the record. CKC1's
  results on this door are separate and untouched: NO CARRIER IN THE CLASS, and its lemma U1 that the switch costs the
  same energy whatever carries it. The words CLOSED "in the member sense" and NO CARRIER IN THE CLASS do not change,
  because the member sense speaks only of members that were written down.

**What it does not say.** It does not say that a key with the other ordering exists, is healthy or would pass any
row. It does not reopen any key on the closed list, and it does not touch C1 to C4.

**Still owed.** `JCL1.lean` and the paper's "Combinations" paragraph are in the deposit; the corrected statement is
`four_exits_with_ordering` in this lane.

## 4. The negative-charge door: 5-28 % is the old supply's amount

**What the record says today.**
- `JOINT_CLOSURE_STATEMENT.md`, section 2, row H5: "The exterior is 5-28 % of the law at 100 kpc [E17]", as the whole
  reason for CLOSED.
- `THEOREM.md`, H5 and section 4: the same figure, with NDT1's not-static result beside it in section 4.
- Deposit v1.2, table "What a working theory must drop": "exterior 5-28 % of the law at 100 kpc (MBS1 D2); the tail
  is not static (NDT1)".

**What is wrong.** 5-28 % is CPF1's amount for a supply of at most 1.727 M_b, over log M_b 9.4 to 10.9. Six days
before the closure statement, `closure_2026_11_22/NDT1_negative_dust_tail/RESULT.md` (section 5) redid it with CLA2's
supply, 0.77 to 1.02 of the law's demand at R_k, and found 0.76-1.00 (canonical) and 0.69-1.00 (alt) of the law at
100 kpc in the two KiDS mass cells. NDT1 says the amount reason "is weaker than CPF1 stated" and that the door is
closed by physics whatever the amount. The closure statement's row quotes the old amount without its supply, its mass
range or NDT1.

**The check** (C4.1-C4.8). The exterior ratio is (1 + min(X(x), S)) / (1 + X(x)) at x = r / r_M, recomputed here from
RRG1's rows and the supply fractions NDT1 read from CLA2; it reproduces NDT1's 32 stored ratios to 3e-16.

| exterior over the law | canonical | alt |
|---|---|---|
| old supply (1.727 M_b), 100 kpc, log M_b 9.4 / 10.45 / 10.7 / 10.9 | 0.052 / 0.171 / 0.226 / 0.281 | 0.048 / 0.156 / 0.206 / 0.257 |
| CLA2's supply, 100 kpc, the 8 KiDS cells (log M_b 10.7, 10.9) | 0.759 to 1.000 | 0.693 to 1.000 |
| the same, cell by cell | 1.000, 0.898, 0.924, 0.759, 1.000, 1.000, 1.000, 0.879 | 1.000, 0.820, 0.843, 0.693, 1.000, 0.950, 0.978, 0.804 |
| cells at or above NDT1's 0.794 line | 7 of 8 | 7 of 8 |
| CLA2's supply, 300 kpc, KiDS cells | 0.260 to 0.444 | 0.237 to 0.405 |
| CLA2's supply, 100 kpc, log M_b 9.4 | 0.249 to 0.365 | 0.227 to 0.332 |
| CLA2's supply, 100 kpc, all four masses of the old quote | 0.249 to 1.000 | 0.227 to 1.000 |

**What follows, in both directions.**
- Against the row as written: under the supply the record graded later, the negative-layer alternative shows most of
  the law's mass at 100 kpc in the KiDS cells, not 5-28 %. The figure needs its supply (at most 1.727 M_b) and its
  mass range stated wherever it is quoted.
- For the closure: the door stays CLOSED, on NDT1's grounds. The negative tail is not static and its outer end is an
  edge again. NDT1's own word for the amount under its graded supply is STANDS at 100 kpc (minimum 0.759 / 0.693
  against 0.794) and at 300 kpc (0.260 / 0.237); its reference supply lifts the amount at 100 kpc (0.970 / 0.886)
  and not at 300 kpc.

**What it does not say.** It does not make a negative-charge layer viable, and it grades no data row. The supply
fractions at log M_b 10.7 and 10.9 are NDT1's choice (CLA2's value at 10.45 carried upward); that choice was not
re-examined.

**Still owed.** The H5 row of the paper's table in the next version of the deposit, with the supply and mass range.

## Twins (both must fail, and do)

- `hnc1_check.py MUTATE` -> `hnc1_check_MUTATE.out`: four planted errors (the alt supply read at two decimals; the
  Jeans ratio evaluated at Q = 1; the witness's key values swapped; the old supply in place of CLA2's). 43 of 52
  checks pass; the nine that fail are exactly the declared ones (C1.2 and C1.3 on alt, C2.4, C3.7 and C4.2, C4.3 on
  both footings). DETECTED.
- `HNC1_MUTATE.lean` -> `compile_MUTATE.txt`: the four corrected sentences stated as theorems (the old bounds on the
  alt supply; the Jeans wavenumber equal to mu at every Q; the window without the ordering; the fourth exit as "not
  H10"). 4 errors, exit 1.

## Still owed, and whose decision

1. **A new version of the NOGO1 deposit** (DOI 10.5281/zenodo.24651726, version 1.2). All four items touch its PDF or
   its supplement. That needs Carl's dated decision; this lane deposits nothing.
2. **Dated notes inside the corrected lanes** (JCL1 already carries one of 2026-11-29). This lane edits none of them.
3. **The handoff briefs** that repeat the "four exits" and Jeans sentences (`neon_push`, `neon_round2_2026_11_29`,
   `neon_round3_2026_11_30`, `deepseek_push/CLOSURE_BRIEF_2026-12-09_OPEN_PROBLEMS.md`) were not edited.
4. `README.md` and `STANDING.md` do not carry any of the four sentences (checked by search) and were not edited.

## Files

`CORRECTION.md` (this file); `hnc1_check.py`, `hnc1_check.out`, `hnc1_check.json`; `hnc1_check_MUTATE.out`,
`hnc1_check_MUTATE.json`; `HNC1.lean`, `compile.txt`; `HNC1_MUTATE.lean`, `compile_MUTATE.txt`; `run_commands.txt`.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
