# CLF1 result: a falling clock passes on no outside pull, and the discs say the clock falls; the action alone cannot do that and hold up the halos

> **Second correction, 2026-12-22 (RGS1, `../RGS1_right_disc_sizes/RESULT.md`).** This page took the discs 1.4 to 1.8 times too large and allowed for no chance errors in masses and sizes. Both are put right in lane RGS1. Even for a galaxy held in place the disc words change (canonical / alt, right sizes and chance errors):
> - B: NOT DECIDED / STRAINED (3.0 / 3.1 errors), not THE CLOCK FALLS. C: no limit on a neighbour's halo, not k_max = 2. D: only a clock that cancels none of the pull is ruled out, and only with no reach limit (this page: up to 0.9 / 0.95).
> - The theorem (part A) uses no disc and stands.

> **Correction, 2026-12-22 (CLF4, `../CLF4_moving_galaxy/RESULT.md`).** Parts B, C and D compare the discs with a forecast that holds each galaxy in place. A galaxy that falls together with its halo stays nearly flat under the same equation, so straight discs do not show that the clock falls.
> - **Withdrawn for free galaxies:** B, THE CLOCK FALLS; C, k_max = 2; D, the ruled-out family.
> - **Stands:** the theorem (part A), and the measurement itself: the discs show no bend of either sign.
>
> The text below is unchanged. Where it says "the discs agree" or "the discs rule out", read it with this note.

2026-12-22. Criteria: `FROZEN_CRITERIA.md`, committed alone before any script (a326f0f294). Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## In plain words

Form B's rules say that a galaxy's law feels no pull from its neighbours. Its equation, solved with every galaxy's clock held still out to megaparsecs, says the opposite: discs should be bowed. 3,968 real discs rule that out (SYN15).

**What holds.** The equation reads the acceleration of the clock itself, the way an accelerometer does. A clock that falls along with the galaxies reads zero, however hard the neighbours pull. This is exact. The discs agree: on the discs that no neighbour's halo covers, the clock holds up **-0.01 +- 0.04** of the outside pull (0 = it falls, 1 = it stands). And a neighbour's halo cannot stand further out than about **twice** the edge that rule 6 gives it.

**What does not hold.** This lane's criteria expected more: that form B's own equation then gives straight discs with nothing added. A blind reader broke that. Whether the clock really falls beside a neighbour depends on the action's stiffness number mu_K:
- **Small mu_K**, the only case in which the action itself makes the halo law: the neighbour's own cold dark energy props up the clock around it, and about nine tenths of the pull gets through.
- **Large mu_K**, the adopted value (P9): the clock falls and discs stay straight. But there the action no longer holds up the halos, and the law inside them is put in by hand.

**So form B with its adopted rules passes the discs, and its action alone does not do both jobs with one number.** That gap was already on the record from the early universe and lensing (RPS1, ACTION_ONLY: EMPTY). It is the same missing piece, seen from another side.

None of this is evidence for form B: standard cosmology forecasts straight discs too.

| Part | Canonical | Alt |
|---|---|---|
| A. Theorem | **A FALLING CLOCK PASSES ON NO PULL** | same (no a0 in it) |
| B. Share of the outside pull the clock holds up | **THE CLOCK FALLS** | **THE CLOCK FALLS** |
| C. Largest edge a neighbour's halo may have | **k_max = 2** (in units of R_3) | **k_max = 2** |
| D. If every clock stood: family ruled out up to | lam 0.9 (0.8 with a reach limit) | lam 0.95 (0.9) |

By the frozen wording the word of part A stands, because the reader did not break the theorem. What the reader broke is section 7's reading of it ("form B's own equation gives straight discs ... No new action is needed there"). **That sentence is withdrawn.**

## A. The theorem, and what the blind reader found

Form B's weak-field system (`../../covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 53 to 56) is written on the clock's own acceleration grad Xi, with Xi = phi - sigma-dot + |grad sigma|^2/2.
1. Go to a frame moving in any way, x = y + b(t). Then phi gains b''.y, sigma gains b'.y, and Xi is unchanged at every event (the function of time left over is the clock's own freedom). So grad Xi, the law, the clock's charge and Poisson's equation keep their form, for every law and every mu_K. An isolated galaxy with its halo and a falling clock round it is also a solution in an even outside pull: all of it falls together.
2. If the clock round the galaxy resists a share s of the pull g, grad Xi = -s g there, and the galaxy answers as in SYN15 with s g in place of g. **SYN15's fitted number is s.** SYN15 tested s = 1.
3. The record's theorem that a law of the pull at one point cannot ignore outside pulls unless it is linear (`noEFE_continuousLinear`, CFG179) is not touched: that law reads the sum of all pulls, this one reads the clock's acceleration.

MBF11 and MBF12 already had the core at mu_K = 0: the outside field in the law is exactly grad Xi_ext, and with no grad Xi_ext there is no outside-field effect. New here: it holds in any moving frame and for every mu_K, and the discs measure it.

**The blind reader** (`blind/REPORT.md`; given the equations, not this page) finds the theorem exact, and attacks the premise that the clock falls:

| Neighbour like the Milky Way, its mass ending at 70 kpc | 100 kpc | 200 | 500 | 1,000 |
|---|---|---|---|---|
| Share s let through, mu_K 0 to 0.1 per Mpc | 0.89 | 0.89 | 0.89 | 0.89 |
| Share s, mu_K = 10 per Mpc | 0.65 | 0.36 | 0.04 | 0.0004 |
| Share s, mu_K = 1e9 per Mpc (P9) | 0 | 0 | 0 | 0 |
| Tide at the own halo's edge, over the own pull there | 0.69 | 0.09 | 0.006 | 0.0007 |

The reason is short. Between galaxies the hold equation reads lap Xi - mu_K^2 Xi = 4 pi G rho_tau, so a neighbour with clock charge M_tau gives s = (M_tau/M)(1 + mu_K d) exp(-mu_K d). At mu_K = 0 that is Gauss's law: the pull of the neighbour's cold dark energy is held up everywhere, and only the pull of its ordinary matter is not. MBF12 has the same limit. This lane had listed that result before the freeze and did not draw the consequence.
The reader's other conditions: galaxy and far clock must move together to well below 50 km/s, and halos that overlap (100 kpc in the table) are outside the theorem.

What is left when the clock falls (`clf1_sizes.out`, equal neighbour at k R_3): the pull is uneven over the median disc by 2.6 per cent at k = 2 and 1.2 per cent at k = 3, where a standing clock passes on all of it. The tide at the galaxy's own halo edge is 1/k^2 of its own pull there, a quarter at k = 2: small over the disc, not small at the edge.

## B. The measurement

Discs that lie in no neighbour's standing halo, in any of SYN16's 24 draws and any of its three readings: 3,540 of 3,968. SYN15's pulls, bends, cut and fit, unchanged. s, at thickness 0.1:

| Reach of the pulls | Canonical s | below (95 per cent) | Alt s | below |
|---|---|---|---|---|
| no limit | -0.011 +- 0.036 | 0.047 | -0.011 +- 0.034 | 0.046 |
| n = 8 | +0.022 +- 0.050 | 0.105 | +0.018 +- 0.049 | 0.098 |
| n = 10 | +0.019 +- 0.051 | 0.103 | +0.018 +- 0.050 | 0.100 |

With SYN14's allowance for masses and distances (a factor 1.8) the limits are 0.09, 0.19 and 0.19. So the clock between galaxies gives way to at least four fifths of the pull, and to nine tenths if the pulls reach as far as Newton's do. Lone discs, pairs and groups agree (each within about one error of zero). This measures s for whatever makes the law inside discs; it does not say why the clock falls.

## C. How far out a neighbour's clock can stand

A neighbour's halo stands to k R_3 (R_3 = 52.7 kpc for 1e10 Msun). Fitted strength (0 = no bend, 1 = form B's bend) for the cut that is kindest to the bend, thickness 0.1:

| k | Discs covered in any draw | Canonical | Word | Alt | Word |
|---|---|---|---|---|---|
| 1 | 209 | not opened | NO POWER | not opened | NO POWER |
| 1.5 | 418 | -0.23 +- 0.16 | STRAINED | -0.23 +- 0.16 | STRAINED |
| 2 | 614 | -0.09 +- 0.13 | RULED OUT | -0.09 +- 0.12 | RULED OUT |
| 3 | 976 | -0.06 +- 0.09 | RULED OUT | -0.08 +- 0.08 | RULED OUT |
| 4 | 1,275 | -0.00 +- 0.07 | RULED OUT | -0.04 +- 0.07 | RULED OUT |
| 6 | 1,801 | -0.04 +- 0.07 | RULED OUT | -0.04 +- 0.07 | RULED OUT |
| 10 | 2,493 | -0.02 +- 0.06 | RULED OUT | -0.02 +- 0.06 | RULED OUT |

k = 2 passes the line narrowly on canonical (5.0 against 5). It holds up in both tests of it: with 0.55 planted, none of 100 mocks comes back as low as the real discs (5.5 scatters or more), and the second program, by another author, gives the same word with pulls equal to 0.1 per cent at the median (`second/compare.out`). That program also rules out k = 1.5.
**Rule 6's own edge, k = 1, is not tested:** too few discs are that close to a neighbour. About five times as many discs would do it. There form B's equation does forecast a bend, so this is a real test to come.

## D. If the clock did stand everywhere

A one-number family with the same law for round bodies runs from form B's action (lam = 0) to the record's khronon-QUMOND without its screen (lam = 1). The static family is Milgrom's (arXiv:0911.5464). With every clock standing, the discs rule out every member tried up to lam 0.9 on canonical and 0.95 on alt (0.8 and 0.9 with a reach limit); lam = 1 has NO POWER. So the equation could also be saved from the discs without a falling clock, but only within about a tenth of that far end. Below lam = 1 empty space is stable, at 1 it is marginal, above 1 it is unstable, and for lam from 0 to 1 the clock's kinetic coefficient is never below form B's (Lean). The blind reader adds a caution: this takes phi_N as tied to matter; as a free field of its own its term would have the wrong sign. This is a fallback, nothing in it is adopted.

## What this changes in the record

- **EFR1R** says that "no external field effect" is "not a consequence of the action" (`../../closure_2026_11_19/EFR1R_blind_external_field_rules/RESULT_BLIND.md`). At mu_K = 0 that stays true. At the adopted mu_K (P9) it does follow, wherever the clock round a galaxy falls.
- **SYN15** stands as it is: the field with every clock standing is ruled out. That is not the state of the adopted form B between galaxies.
- **SYN16** called "no pull beyond R_3" "a reading, not a rule". At P9 it follows from rule 3 and the edge of rule 6.
- **SYN17** said that an action containing the rule is missing. That stays true: at one mu_K the action either holds up the halos or lets the clock fall between them.

## What is not shown

- **Rules 4 and 6 at the adopted mu_K are put in by hand:** why a halo stands at all, and why it ends at R_3.
- **Whether the discs also rule out small mu_K when halos end at rule 6's edge.** SYN15's pulls run out to megaparsecs; a neighbour whose charge ends at R_3 pulls less. Not computed here.
- **Bodies inside a host's halo**, where the clock stands: there "no outside pull" is still only a rule (EFR1R, the MBF lanes).
- **A galaxy that moves through the falling clock.** An even pull gives both the same fall, so it makes no such motion, but tides and past motion do; that is the MBF lanes' question.
- **Places where flows of the clock cross.** One clock cannot fall freely in two streams at once, so it resists there. The discs allow at most the shares in part B.
- **The lean toward round halos** (SHO41) concerns the field where the clock stands and is untouched.
- **A hint the other way:** a published study of 114 rotation curves reports that an outside field is seen, in the form with a standing field (arXiv:2209.07357, abstract read). If it is right, a falling clock is in trouble. The record's own test of that on SPARC is UNDECIDED (EFT2).

## Checks

- `clf1_proof.py`: 8 of 8 identities; with the clock left untransformed 3 fail, as they must.
- A blind reader derived the theorem alone and broke the wider claim (`blind/`). Its bend table agrees with this lane's at all 16 points (lam 0, 0.5, 0.9, 1; q 0.3, 1, 3, 10) to a quarter of a per cent (`clf1_blind_compare.out`).
- Lean, `CLF1.lean`: 17 theorems, standard axioms only; all 17 false versions fail (`check_lean.out`).
- Part C at k = 1 returns SYN16's pulls exactly. Part D returns SYN15's ring table to 0.6 per cent and its QUMOND table to 8; nine cases with a finite outside pull solved to all orders agree within 10 per cent (`clf1_check.out`).
- Mocks passed before every fit that was opened. Forecasts turned by 90 degrees or handed to the wrong disc give nothing. With a full signal planted, the words of B and C change on both footings.

Odds written before: A 0.93 (came out), B falls 0.92 (came out), k_max = 2 0.25 (came out), largest lam ruled out 0.7 to 0.9 0.75 (canonical yes, alt 0.95 without a reach limit).

CLF1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
