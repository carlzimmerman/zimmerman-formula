# FGT: **VOID canonical / VOID alt.** Losing count gives a0 = cH/(2 pi) only if lost count means lost resistance, and it does not: a body that forgets still falls, on average, exactly as Newton says

2026-12-22. Not blind (`PLAN.md`). Reviewed: UPHELD WITH CORRECTIONS (`../FGT_REVIEW/REVIEW.md`); all twelve are folded in, and the first version's claims that fell are listed at the end. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled.

## The principle in plain words

A body resists a pull only as far as it can keep count of it. Its two ends drift apart in phase, and that is the count. Empty space is slightly warm and makes each quantum length of the body forget. What is still counted is Newton's share.

## What it gives, if the kept share sets the resistance

| | canonical | alt |
|---|---|---|
| kappa, nothing fitted | 0.461 | 0.381 |
| measured (LCK3) | 0.456 +- 0.053 | 0.377 +- 0.044 |

- Size, mass and Planck's constant drop out (Lean `race`, `wave`). a0 = c k T/hbar = cH/(2 pi) with the vacuum's own horizon. The number is not new (PGL1, HOT; K867) and never exactly 1/2 (Lean `not_half`).
- Version **race** (which tick comes first) is form B (Lean `form_b`). It needs ticks at random moments; a steady phase does not do that. Version **wave** (how much of the signal survives) is b = g^2/sqrt(g^2 + a0^2). Other readings: g^2/(g^2 + a0^2), exp(-a0/g).
- **New: it can be fast.** Both rates grow with the number of quantum lengths in the body, and that number cancels. One quantum length needs 110 Gyr, an atom 0.0002 Gyr. For large bodies the limit is the time light needs to cross them. This takes the phase between the ends of the whole body as real, though no planet is spread out over its size as one wave.
- **The factor is a choice.** One loss per quantum length and per k T/hbar gives 0.461. The two well-founded limits, Bekenstein's on the information in a body (2 pi E L/(hbar c)) and the chaos limit on rates (2 pi k T/hbar), both give a0 = cH, that is kappa 2.89 / 2.40: far outside.

## What breaks it

1. **The mean fall does not change.** Forgetting that is the same everywhere and has no memory is the same thing as random pushes with no preferred side. Under them a body's middle speed is exactly g t at every g. Only the spread is new. So "lost count" is not "lost resistance"; that step is a premise with no support. The same holds whoever keeps the count, as long as the law for the mean is Newton's linear one.
2. **The Sun** (if whole bodies keep the count). Bodies pulled at different strengths then resist one outside pull differently (Lean `own_count`). The Sun is pulled at only 2.1e-7 m/s^2, mostly by Jupiter. In the wave version the Earth-Mars distance is wrong by 6.6 to 8.1 m after refitting (up to 10.8 m with the record's largest fit); 1.5 m is allowed. The race version is worse by thousands (scaled, order of magnitude only).
   If atoms keep the count, in the Sun's own gravity (274 m/s^2), the planets see nothing. But then no star would ever show the law, and dwarf galaxies measured by their stars alone show the largest extra pull of all (https://arxiv.org/abs/0906.0341, summary).
3. **Shaking.** If the loss starts at the quantum length, every body picks up speeds of about a0 x time: 37,600 km/s by now. LISA Pathfinder (https://doi.org/10.1103/PhysRevLett.120.061101, abstract) rules that out by about 4 million times. A smallest length does not repair it: at 1e-8 m or more, hydrogen gas would not show the law; at 1e-10 m the Earth would make about 80 times the heat that flows out of it. Pushes shared by a whole region cannot be seen, but then nothing is forgotten inside the region either.
4. **Light.** If light keeps no count it sees ordinary matter alone, which the record excludes at about 21 errors in clusters. If it keeps count by its energy it could follow. Not worked out, so not a clean kill.

## Could something else keep the count?

| keeper | how it stands |
|---|---|
| one quantum | too slow: 110 Gyr (PGL1, HOT) |
| a whole body | the Sun |
| a body's atoms | stars would not show the law |
| a medium at MGE1's edge | its pieces are at least 570 Mpc long (Lean `piece_length`), or outweigh a galaxy's halo hundreds of times. A strong charge gets round that bound, but pieces held within 10 kpc then carry about a million times the edge's pressure |
| the pull's own field in a region | **not excluded by these tests.** It is fast and light, its size cancels, and all bodies and light could follow alike. It has no mechanism, and point 1 stands against it. It would be form B's own field equation with kappa 0.461 put in, with form B's need of an edge near the Sun |

So these explanations of 0.461 fail as built. Not covered: heat multiplied by a horizon's entropy (Verlinde's kind). It is a close relative: the medium's pieces inside the horizon number exactly that entropy over 6 pi^2.

## Gates

| P0 reason | P1 names all four | P2 constant | P3 number | P4 fast | P5 quiet | P6 data | P7 test |
|---|---|---|---|---|---|---|---|
| pass for the reason, none for the step to the law | pass | pass: a0 follows the total | only with the kept share put in | pass, given that | **FAILS** | **FAILS** | pass |

P7: atoms held 0.54 m apart would lose their pattern at 0.06 per second. They have been held about one second (https://doi.org/10.1038/nature16155, abstract).

## Checks, count, and what fell

- `fgt.py` exits 0; its control (forgetting with the square of the size) exits 1. `FGT.lean`: 9 theorems, standard axioms, compiled again by the reviewer. The link between forgetting and pushes is textbook, not in Lean. No orbit fit was run again.
- Values: 0.461, 0.381, 2.89, 2.40.
- Told in the first version and withdrawn: "forgetting gives the law"; "the explanation is excluded"; "light rules it out"; "a smallest length makes the shaking harmless".
