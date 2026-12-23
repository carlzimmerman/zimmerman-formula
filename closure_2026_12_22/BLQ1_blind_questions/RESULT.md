# BLQ1 result: four of the hardest questions put to 16 solvers as plain mathematics. No answer to the big ones. One new piece for the halo equation, and it is not enough alone

2026-12-22, on Carl's request. Criteria: `FROZEN_CRITERIA.md` (f027e96d59), committed alone with the questions before any solver was asked. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle.

| question | word | in one line |
|---|---|---|
| **q1. What fixes the energy of empty space (kappa)?** | **NOTHING FIXES IT** (part B: KNOWN) | 4 of 4 say the number is free |
| **q2. An equation that makes and holds the cold halos** | **NEW PIECE** (all four systems fail) | a push that costs a fixed energy lets go at the same weak pull round every galaxy |
| **q3. Why light, speeds and companion numbers disagree** | **KNOWN** | 3 of 3 name what WFI5, WFI10 and BRK1 already have |
| **q4. Is there a better disc law in SPARC?** | **NOTHING BETTER** | planted rule found by 2 of 2, no better rule found by 3 of 3 |

## q1. kappa

Asked without a hint of the wanted value. Every solver says s = 4 pi/kappa^2 is free; rules without a choice give only s = 0 or s at least 0.
- **All values given:** 0, 0.0118, 0.038, 0.103, 3/8, 1/2, 3/4, 27/32, 3/2, 3.93, 6, 10.1, 14.8, 46.1, 59.2, 95.4, 194.4, 194.7, 993, and a negative one. Window: 40 to 103 on both footings.
- **Three fall inside, none counts.** 59.2 is a0 = cH/2 pi (kappa 0.461). All four solvers gave it, and all four graded it MANY CHOICES: the same list also gives 3/8, 3/2 and 6. It is known. 46.1 and 95.4 are two settings of one free knob, the pull at which the law ends (50 or 100 a0). The 100 came from my own wording ("known up to about 100"); form B is tested to about 20 or 30 a0. With about 20 values and luck of 1 in 10 each, two hits are what chance gives.
- **Part B.** Three solvers found the same rule for removing an added constant (the zero of the energy set by the integral of u - F'). It is on the record (K247, K249, K493, K901, TIE1).

## q2. The halo equation

Wanted: P1 the law at rest, P2 pairs fall at the ordinary rate, P3 collisions pass, P4 ordinary early growth, P5 no labels, P6 no loss by decree. SYN25's equation has two parts put in by hand: labels (only one's own halo pushes) and friction that lines streams up.

| system | word | what it is | where it breaks (my own check) |
|---|---|---|---|
| **B2** | **FAILS AT P4, NEW PIECE** | one push for all, which costs a fixed energy per volume wherever it acts; slow encounters lose energy, fast ones hardly | the push is also on in the early universe; no answer where two halo centres overlap |
| B1 | FAILS AT P1 | no push; random motion holds the halo, an energy store steers it to the law | 18 per cent too little halo inside r = 5; needs a store filled beforehand |
| B4 | FAILS AT P6 | the same with a stress law | needs a filled store; its energy books do not close; pull 12 to 16 per cent low at r = 5 |
| B3 | FAILS AT P1 | a push switched on by the state of the flow | its own edge pressure crushes the rim from 5.9 to 2.5 (conceded). Repaired: pairs fall right only beyond about 10 rims, and the starting energy is unexplained |

r in units of sqrt(GM/a0); the rim is at 5.88.

**The new piece (B2, second answer).** Every clock on the record fades over a fixed length. Small and large galaxies then want different lengths, and light and pairs pull against each other (OPR5, OPR9, KWH1). B2 drops the length and charges a constant beta a0^2/(4 pi G) for every place where the push is not zero. `blq1_step.out`:
- The push ends at **2.0000 times the rim for masses 1e-4, 1 and 1e4** alike, for beta = 7.8e-4. The end radius is the lowest energy of the round halo, below no push at all.
- Inside, the law is exact. Beyond, the push is **exactly zero**. Two galaxies of 1e11 Msun fall at the ordinary rate from **287 / 261 kpc** (canonical / alt).
- That does by equation what SYN25's labels do by hand, for galaxies far apart. A word search of this record's result and criteria pages since October found no such term.
- **Price.** The push lets go below 0.041 a0. The typical pull of the early unevenness passes that above redshift 2 to 3 (4 times over at 10, 30 to 40 times at 100; 6 Mpc/h of displacement assumed, not computed). So it is on when it must be off, and early growth fails. A switch in time is needed, as for every clock (OPR5). B2's own cure, halo matter that starts to push only after streams first cross, is not shown to work.
- **Not shown:** that the two zones stay apart just beyond touching; health (ghosts); satellites inside a halo; clusters. Two centres on top of each other ask for 1.13 a0, and this push has no answer from 1 a0 on.

**B2's friction** is also an equation: its strength falls with speed to the fourth power, the energy goes into a field of its own. On real scales the Bullet passes (0.001 to 0.007 encounters), the Magellanic Clouds are in trouble (0.4 to 2.2), and one encounter in 13.8 Gyr falls at 349 to 481 km/s (canonical) and 376 to 519 (alt), against rule 6's 668.5 / 807.9 by hand. It reads like colliding particles, which this theory does not have.

**B1 and B4 steer to the law because the law is written into their target.** With a full store, three starts end within 5 per cent of each other for B4 (repaired); for B1 two agree and the widest is still behind. With an empty store a compact start stays far off (`blq1_heat.out`, `blq1_stress.out`). By the letter they remove the labels too. I do not count that: they put in more by hand than they take out. Near row: CFG643.

**A shared proof, checked.** One push made by the cold halo alone cannot do it: free, pairs keep 0.288 of their pull and early growth is t^0.406 in place of t^0.667; fading over one length, it is right for some masses only; ended by a fixed cost, it fails early. **CLASS CLOSED for these three forms.** The first two were known (OPR5).

## q3. Light 0.65, speeds 0.93, companions

All three favour lighter real halos together with wrong survival of companions in the simulation, or doubtful companions (odds 45 to 60 per cent). Both are on WFI5's and WFI10's pages. Three readings they ask for that I did not find done: Simba's own speeds and numbers read by the same rule as its light; light split by companion number; light round the companions themselves. My page did not say that "2.5 to 3.5 times too few" is for the case without orphans.

## q4. The disc law

- **Twin:** both solvers found the planted dependence on the gas share (one gave power 1.5 and constant 3.1 against 1.5 and 3.0 planted), at 4.5 to 6.6 errors.
- **Real:** three of three chose the usual law with one constant. Best extra rule: 1.6 errors on both sets together (line 3).
- One extra looked good on SPARC's held-back half ("gas counts 0.7 times", 3.1 errors) and vanished on 178 fresh discs (0.2). It does not touch GSH1, whose effect is too small for this test.

## How blind, and against what I expected

- The solvers knew no result, no number and no page of this record. They did see the folder's name and a copy of the request, and **all 16 recognised the field.** So: blind to the answer, not to the subject.
- Tool calls read afterwards: no solver opened another file or searched. Three were flagged for looking at or stopping their own running program. B3 and D5 each ran one calculation past the one-minute limit.
- Expected beforehand: q1 NOTHING FIXES IT 0.8, q2 NEW PIECE 0.35, q3 LEAD 0.3 (it did not come), q4 BETTER RULE 0.05, twin found 0.85, recognised 0.95.
- One round of objections went to all four q2 solvers. No system became CANDIDATE, so no referee was needed.
- I know the record, so my grading is not blind. The solvers are the same kind of model as I am: agreement among them is not four independent opinions.

Files: `questions/`, `answers/` (all 16, and four replies), `blq1_*.py`, `blq1_*.c` and their `.out`.

BLQ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
