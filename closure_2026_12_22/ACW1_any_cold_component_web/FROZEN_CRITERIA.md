# ACW1 frozen criteria: can ANY cold component save the web's lensing when the law reads ordinary matter only?

2026-12-22, on Carl's request (closure). Committed alone, before any program or number of this lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded apart, never pooled. No download.

**Not blind.** TTG1 found this law with a cold component that falls the Newtonian way excluded by raw cosmic shear (+458 / +502 in chi^2, light's power 9.4 / 10.9 times Newton's at k 1, z 0.25). `../TTG1N_written_theory_note/CLASS_MAP.md` says without a calculation that no other cold component would help. SLQ1 is running beside this lane; I have seen the first page of its counts. What is not known: the least power any cold component can leave.

## 1. The question

Ordinary matter and light feel Newton's pull of everything plus the law P read from ordinary matter alone. The cold component may be anything: any stiffness, any history, kicks, more fields, made late or lost late. Two things are true of all of them: **its density is never below zero, and its total is at most the fair share** (5.41 times ordinary matter, fixed by the oldest light; a smaller total is contained, since a constant adds no contrast).
Light then sees l = fb b + p + C, with b the contrast of ordinary matter, p = that of the law's extra pull, C >= 0 with mean fc = 1 - fb = 0.844. What is the smallest power of l that any such C can leave, and does raw shear allow it?

## 2. The calculation

1. Boxes of `../TTG1_three_theory_gates/ttg1_box.py` (committed, functions used unedited): 250 and 50 Mpc, 128^3 + 128^3 particles, 256^3 mesh, two sets of random numbers, at z 1, 0.5, 0.25. Two webs of ordinary matter: Newton's (law off) and TTG1's own.
2. p from TTG1's own solver on that ordinary matter, with its range term (n = 8) and the pull of waves longer than the box.
3. R_b = power of l over power of Newton's web (law off, same random numbers), in bins of ln k, up to 0.45 of the particle limit. C is found by minimising **J = sum over bins s_b max(R_b - 1, 0)**, a convex problem: one minimum, no start value matters. Three choices of s_b: flat in ln k, k^-1/2, k^+1/2.
4. *Certificate.* For the gradient g of J at the C found, every other allowed C' has J(C') >= J(C) - [g.C - min(g) x sum C]. This gap must be below 10 per cent of J (or J below 0.02), else the case is NOT USABLE.
5. Every box, redshift and web is minimised on its own, as if the cold component could be laid out afresh each time. That is kinder than any theory.
6. R(k, z) for the shear fit = max(R_b, 1) (the cold is granted the power to set a bin that can go below Newton's to exactly Newton's), joined over boxes and beyond them as `ttg1_web.py` and `ttg1_shear.py` do. Then OVL1's reviewed fit of KiDS-Legacy (357 points) through `ttg1_shear.py`'s call, with its robust variants tied, free, wide, noIA, large.

## 3. Words, per footing

d = chi^2 beyond the best with Newton's web, OVL1's lines: EXCLUDED (d >= 9 and every variant >= 9), TENSION (4 to 9), CONSISTENT (below 4, all variants below 9), else NOT DIAGNOSTIC. **The kindest of the three s_b and the two webs counts.**

- **Word A: the law fed by all ordinary matter.** EXCLUDED reads: *no cold component of any kind saves it on the web*. CONSISTENT reads: *the web does not forbid it; the cold would have to sit as shown*, and the share of the cold in cells below the mean density and its correlation with ordinary matter are printed.
- **Word B: the law fed by settled matter only.** Settled = ordinary matter in cells above 200 times the mean of ordinary matter in the 50 Mpc box, scaled to 7.5 per cent of all ordinary matter (stars 6, cold gas 1.7: Fukugita and Peebles 2004); in the 250 Mpc box the same rule with cells above 20. Rough: SLQ1 is the lane that decides this branch for the cold component of its own forms. Word B is a side result.
- If Word A is CONSISTENT or TENSION, a second reading demands of C what groups and clusters are measured to hold: at least 0.3 of the fair share where ordinary matter is above 500 times its mean (`../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share`), 50 Mpc box only.

**FRAGILE** if the word changes with one set of random numbers alone, or with ordinary matter first smoothed over 1 Mpc (gas blown out of galaxies).
Reported, no word: the extra pull halved; twice the fair share of cold.

## 4. Checks that must pass

1. With TTG1's own cold component put in for C, the law's own web gives `ttg1_web.json` back: ln R within 0.15 at k 0.1, 0.3, 1 (z 0.5).
2. Without the law (p = 0), J falls below 0.02: Newton's web can be held at Newton's power.
3. With s flat per wave (not per bin) and no floor at 1, the answer is water filling, l = max(fb b + p, constant); the minimiser must match it to 2 per cent in power.
4. The certificate of section 2.4, every case.
5. `ttg1_shear.py`'s known answer (+169.9 for OVL1's first equation) comes back.
6. MUTATE: C allowed below zero must turn Word A into CONSISTENT, exit 1 (the bound rests on the sign and on nothing else).

## 5. What this cannot show

- Laws that read the cold component too, or are not a sum (form B is one of these), and light on another metric: outside.
- A law with a shorter reach or another range term: only this one is graded.
- Ordinary matter is where these boxes put it: no gas pressure or cooling beyond the smoothing test.
- In a 50 Mpc box the mean of the cold is the cosmic mean; it cannot be moved out over longer distances.
- Shear only. The oldest light, G11a, the Milky Way and clusters are not read.

Termination line: ACW1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
