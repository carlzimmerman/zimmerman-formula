# BRC1 RESULT: is the energy of "balls round the centre" sound?

**Canonical: FAILS AT R1a by the letter of the plan. Alt: FAILS AT R1a by the letter of the plan.** The miss is one clause: I also asked that the solved function H rise with the mass, and it does not. The law itself comes back to 1 part in 80,000, and no other
row uses that clause. **Without it, both footings: HEALTHY EXCEPT** R1b (the far law leaves a small pull inside), R4c (a peak being born pulls without limit for an instant), R5b (small galaxies are held weakly in their halos), R5e (cold matter pushed outward between
bare galaxies), R6c (perfectly even matter). By the rule I wrote before any number the word is FAILS AT R1a; the second reading is information, and I set the clause aside only after seeing it missed. A favourable word counts only after a blind review. Not blind, unreviewed.

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled. Five numbers by hand (power 1/2, blur r^2/3, X = 100 and 1, sigma = 0.05, cut L), besides those three.

Known beforehand: (1) with counted halos and no law at all SPARC already passes (0.0589), so a pass there is no evidence for T1. (2) T1 letting go at X = 1 gives good lenses and is ruled out by straight discs (7.0 / 7.9 errors); at X = 100 the discs have no power and the
lenses are those of halos alone; T2 is there because of this. (3) sigma = 0.05 was picked on Li et al. and KRR, so a pass there is a fit. This lane tests none of those data.

## In plain words

- **Merging peaks, the biggest worry, are harmless.** Two galaxies feel a finite, smooth pull all the way through. The root in D is summed over ball sizes, and the sum is smooth. No kick.
- **The sharp case is a peak being born**: a faint companion on a thin bridge of matter stops being part of its big neighbour. The force is infinite for an instant, but its push is finite and small.
- **Forces balance and energy holds**, also through close passes. That needs the push that comes from moving the peak: without it 9 to 17 per cent of T1's forces are left over.
- **A galaxy off centre in its halo is always pulled back, but more weakly than by Newton**: 0.64 to 0.98 of it near the centre, 0.12 for the smallest galaxy far out.
- **Nothing runs away.** The energy has a floor (measured, not proved), so speeds are bounded.
- **Discs hold, but only because they slope.** The slope hides small clumps from the law. Where it is half as steep, as along a spiral arm, clumps at the Sun's distance would grow.

## Rows (canonical / alt; one number where the footing drops out)

| row | outcome |
|---|---|
| R1a T1 round a lone point | law held to 1.2e-5 of the total pull, 3e-4 on lumps. **Clause missed:** H tops at 0.65 a0 (g_N = 4.7 a0), dips to 0.41 a0 (306 a0), then rings toward 0.48 |
| **R1b** T2 round a lone point | **missed:** 13.4 per cent too much total pull at g_N = 0.053 a0, 2.7 at 0.3 a0, 0.6 at a0 (line 5). Exact below 0.039 a0 |
| R2a, R2b variation, balance | slope of the energy to 6e-5; forces and torques cancel to 6e-15 |
| R2c energy in motion | drift 6e-6 / 1.3e-5 of the kinetic energy, through 6 changes in the peaks and a pass at 2 kpc |
| R3 two bodies at low pulls | within 1.1 per cent, for T1 and T2, masses 1, 0.1, 0.01 |
| R4a through the merger | finite and continuous at every distance, 300 to 0.5 kpc |
| R4b powers | peak being born: force as distance^-0.25. Balanced pair: as imbalance^+0.72, to zero. Both can be integrated |
| **R4c** no infinite force | **missed** at a birth: 3.5 times Newton's pull between the two at 10 pc past the place, 35 times at 0.001 pc |
| R5a off centre | pulled back at every offset; exact for any halo that thins outward |
| **R5b** strength, line 0.2 | **missed:** weakest 0.126 / 0.118 (1e8 Msun, 0.3 R200); 1e9 there 0.165 / 0.150; 1e10 and up at least 0.25 |
| R5c floor | overlapping balls count the mass at most 1.03 times, and not more with more bodies |
| R5d cold matter, one galaxy | never pushed outward (exact) |
| **R5e** two or more galaxies | **missed when bare:** push up to 1.7 / 1.7 times the pull of their ordinary matter in pairs, 2.2 / 1.7 in groups (other random draws), at up to 8 per cent of places. With halos at most 0.93 / 0.93, and the whole pull is never outward |
| R6a small ripples in discs | speed needed at most 0.94 of the algebraic law's (line 1.25; PKW4's law needed 2.0) |
| R6b crests to 30 per cent, real speeds | load 0.25, 0.41, 0.62 / 0.27, 0.41, 0.62 for the faint disc, the Sun's place, the bright one; above 1 grows |
| **R6c** even states | **missed:** T1 starts as e^1 in a sheet, e^0.5 along a thread, e^1.5 in an even medium; Newton's part is e^2 |

## 1. The variations

Written out in `CANDIDATES.md` section 1; all three parts (ball, centre factor, moving peak) are in the programs and agree with the slope of the energy. On lumpy matter the parts are of one size (0.6 to 1.0, 0.4 to 1.3 and 0.5 to 1.0 of the rms force of T1).

- **The moving peak** pushes everything inside the blur nearly alike. It carries the reaction: what the cold matter in a ball gives back lands on the ordinary matter that holds the peak. T2 has no such cold part and leaves only 2 to 5 per cent without it.
- **The two terms add.** Round a bare ordinary body the extra pull far out is 1.22 times the law's, 1.13 times at 0.01 a0.
- `quick_look/var2.py` forces H to rise. That puts the lone body's total pull off by at most 0.3 per cent, its extra pull by 18 per cent at 100 a0. Lanes that copied it carry this.
- "The larger of the two pulls" is not an energy as written, so it has no health to test.

## 2. Two bodies and the merger

- At low pulls the energy can only be a logarithm of the distance (Lean `scaling`). So the pull is right at every distance, the merger of the peaks at 0.87 d included.
- Bare galaxies: T1 is up to 6 to 12 times Newton at 180 kpc and falls smoothly to 0.3 to 0.6 of it when they overlap. **With halos T1 pushes the two apart** between about 10 and 40 kpc, by up to 0.11 / 0.12 (equal) and 0.18 / 0.20 (10 to 1) of Newton, because the
  other halo enters the ball and switches the law off. The whole pull stays inward.
- **An exactly balanced pair gives no step**, against my hand claim. The term that would make one is zero for the power 1/2 (computed to 6 digits, not proved); for 1/4 the force would be infinite there.
- A birth needs three pieces, not two. In the example it happens at 50.8 kpc in balls of 10.5 kpc. Such bridges are not rare: many of the ones tried had a peak that lives only between two blur sizes.

## 3. Off centre, floor, cold matter

Pull back over Newton's, at 0.003, 0.03 and 0.3 of R200, canonical (alt is up to 0.13 lower): 1e8 Msun 0.68, 0.48, 0.13; 1e10 0.74, 0.58, 0.29; 6e10 0.85, 0.69, 0.44; 1e11 0.98, 0.77, 0.56. Two routes agree to 5 digits. T2 adds about 0.03.
The reason is action and reaction: where the law wins, cold matter does not feel the galaxy, so the galaxy does not feel that part of the halo. If the law won everywhere the pull back would be exactly zero (Lean `off_centre_zero`).

## 4. Discs: what the row does not show

| part of the disc's own slope | 1 | 0.7 | 0.5 | 0.35 | 0.2 |
|---|---|---|---|---|---|
| faint disc | 0.25 / 0.27 | 0.48 / 0.53 | 0.99 / 1.08 | 1.8 / 2.0 | 3.3 / 3.7 |
| the Sun's place | 0.41 | 0.73 / 0.79 | **1.07 / 1.18** | 1.6 / 1.7 | 2.3 / 2.6 |
| bright inner disc | 0.62 | 0.62 | 0.66 / 0.69 | 0.79 / 0.86 | 1.01 / 1.11 |

Load for crests up to 30 per cent; above 1 they grow. Added after the numbers, so it does not enter the word. Along a spiral arm wound at 12 degrees the slope is 0.2 of the disc's. On a flat sheet with the Sun's column ripples of height e in both directions pull 1.7/e times as hard as Newton's.
In the early universe the odd start of R6c is small only because X = 100: for waves of 1 Mpc 0.001 per cent of Newton's at z 1000, 0.04 at z 100, 0.8 at z 30, 7 at z 10 (growth line 2; BRC5 decides that). It goes as e^3 if ordinary matter too is counted less the mean, as BRC5 reads it.

## 5. Proposal, not tested

The power 1 in place of 1/2 would by the same scaling turn the infinite force at a birth into a step and give a sheet the ordinary e^2. It would not cure threads, arms or the weak hold on small galaxies, and the quick look's one try of it, with a narrower blur as well (r^2/5), scored slightly worse on discs (0.0638 / 0.0632 against 0.0624 / 0.0614). It is one of
the five hand-set numbers, so it is not tried here. No obvious repair for the clumps on arms.

## Doubts and what is not done

- **Biggest doubt: discs with arms, rings and flat cores** (section 4). It needs a disc run in time. The test here takes even ripples at rest on a plane slope.
- The floor rests on a measured count. The search for a worse arrangement tends to fall into a single lump, so it is weak evidence.
- Matter was Gaussian lumps, halos were rigid and unanswered. No run of a halo with its galaxy in time; no relativity; the cosmic mean in D changes with time, so energy is only kept over times short against that.
- A ring of equal maxima (SYN20's fault) is worse here: the force on a speck in it has no limit.

## Checks

All programs exit 0 with no failed check. MUTATE (H without the centre factor's push): law off by 3.7 per cent, exit 1. MUTATE2 (peak held still): slope wrong and a fifth of the force left over, exit 1. Two programs for the energy agree to 7e-5.
`BRC1.lean`: 11 theorems, exit 0, no sorry, standard axioms; twin: 3 altered statements fail and each is proved false, exit 1. Lean proves the logic from its premises, not the premises.
Expected beforehand: HEALTHY EXCEPT 0.48, FAILS AT 0.50, with R6b as the danger. Files: `CANDIDATES.md` (c20194083d, alone), `DEPARTURES.md`, `brc1_*.py`, `ball.c`, `brc1_*.out`, `BRC1.lean`, `BRC1_MUTATE.lean`, `compile.sh`, `compile*.txt`.

Termination line: BRC1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
