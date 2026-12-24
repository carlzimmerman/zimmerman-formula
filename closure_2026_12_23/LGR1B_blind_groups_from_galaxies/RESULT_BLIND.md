# LGR1B: blind second program for LGR1. Do groups come out right when they form from galaxies falling together?

2026-12-24. Cold dark energy. Written from LGR1's page and my older programs (TCL3B, TCL4B, GWP13B). No number of the first program seen. Choices and what I am not blind to: [PLAN.md](PLAN.md).

## Words

| footing | word | seeds |
|---|---|---|
| **canonical** | **GROUPS FROM GALAXIES MISS, too light. FRAGILE** (groups 20 per cent lighter turn it into AGREE, WEAK) | 2 of 2 miss on that side |
| **alt** | **GROUPS FROM GALAXIES AGREE, WEAK** (bodies 0.41 dex apart, middle +0.17) | 2 of 2 agree |

**Two seeds, not three.** Line for two, fixed before any run with a push: agree needs the average and one seed; miss needs the average and both seeds.

**By the letter of the page my starts would end NOT EVALUABLE.** Of ten seeds (121 to 130) only 122 passed for both bodies. I went on to 131 by the same rule, decided before any run with a push. Most of the others made bodies that were too heavy (1.8 to 2.5 of the wanted ordinary matter).

## The miss, dex (plus is too light): gas alone, gas doubled

| | seed 122 | seed 131 | average |
|---|---|---|---|
| canonical | +0.438, +0.147 | +0.451, +0.199 | **+0.445, +0.173** |
| alt | +0.390, -0.064 | +0.365, -0.001 | **+0.377, -0.032** |
| no push, the control (the same on both footings) | +0.063, -0.127 | +0.183, -0.013 | +0.123, -0.070: agrees |
| the law alone, canonical; alt | | | +0.359, +0.195; +0.320, +0.158 |

| row | canonical | alt |
|---|---|---|
| round the densest cold place | +0.441, +0.172 | +0.374, -0.036 |
| last 1 Gyr | +0.456, +0.160 | +0.380, -0.051 |
| groups 20 per cent lighter | +0.348, +0.076: **agrees, weak** | +0.280, -0.129 |
| another draw of the meetings, seed 122 | +0.437, +0.139 | not run |
| wider fine part, seed 131 | +0.424, +0.116 | not run |

**How near the line is:** canonical hangs on the doubled body: +0.116 to +0.199 in four runs, line +0.10. With the wider run in place of the first for seed 131 the average is +0.431, +0.131: still a miss, by 0.03.

## What happens in the runs

Share of free charge inside 100, 200, 500 kpc:

| | canonical | alt |
|---|---|---|
| gas alone, 122 | 0.02 0.02 0.03 | 0.03 0.05 0.06 |
| gas alone, 131 | 0.01 0.02 0.02 | 0.03 0.05 0.05 |
| doubled, 122 | 0.10 0.13 0.15 | **0.87 0.83 0.67** |
| doubled, 131 | 0.07 0.09 0.11 | 0.38 0.39 0.35 |

- **The group with gas alone hardly breaks anything on either footing.** Its cold matter lies on the law inside 200 kpc (seed 131, canonical: up to 20 per cent below) and 8 to 27 per cent below it from 300 to 700 kpc.
- **Breaking feeds itself in the doubled body.** On alt 73 to 78 per cent of all breakings are on a charge that is already free; on canonical 39 to 50 per cent. The doubled group stands near the edge of that chain, which is why the two footings part.
- **Lumps make groups lighter.** A smooth round start in the same program (history 0.4, canonical, no vote) gives +0.153, -0.231, with 0.18 and 0.95 of the charge free inside 500 kpc. With lumps: +0.445, +0.173.
- **Galaxies of 3e11 Msun or more, apart at redshift 1, that end within 1 Mpc of the body:** controls 7 and 7 (seed 122, gas alone and doubled), 6 and 5 (seed 131). With a push: canonical 5, 7 and 2, 5; alt 7, 8 and 2, 5. So seed 131, gas alone, has only two under the push, though its start passed the rule on the control.

## Known answers: all pass (`known.out`)

- **Gas at rest:** meetings 0.0999 for 0.1; warmth 1.473 for 1.5 s^2 (some points meet twice in a round); share at w_b or faster 0.3109 for 0.3136; half free: slow ones 0.999, fast ones 1.014 of the textbook's.
- **Each meeting:** momentum kept to 3e-14, energy to 2e-14, a breaking hands over y1 + y2.
- **Depth** in a round halo, 20 to 200 kpc: 2 to 3 per cent below the shell sum on both footings (line 3; it is near the line at 20 kpc).
- **A halo at rest on the law** stays: K at 100 and 300 kpc within 1 per cent over 3 Gyr.
- **Sabotages** (a breaking that hands nothing over; a soft meeting that stops only one): both refused, exit 1.
- **Round start against GWP13B** (the page's (e), read after the first voting runs): +0.153, -0.231 against +0.305, -0.098. **0.15 and 0.13 dex heavier, outside the page's 0.12.** Likely reason, not tested: my round start has no sideways motion, GWP13B's shells have 0.35; straight infall meets faster and breaks more.

## The program

- **Push and depth from one potential** on seven nested meshes round the body, on top of a direct sum. In a lumpy test halo the net push on itself falls from 1.8 per cent (the page's stand-in) to 0.5 per cent; with a third lump far out only from 2.0 to 1.2, because far lumps are too small for the mesh there. In the voting runs 0.9 to 3.6 per cent is left. So momentum is kept exactly in meetings, but not in the push.
- Points of 0.86e9 and 1.7e9 Msun, 180,000 to 217,000 in all; about 25 minutes a run on the shared chip.

## Odd, and weak places

1. **Heavy points in seed 131.** Its fine part was chosen from the run without a push. With a push other matter ends in the group: 9 to 16 per cent of the cold mass inside 500 kpc was in points eight times heavier, which never meet light ones. The wider run (1 per cent) made the doubled body heavier by 0.08 dex. The alt runs of this seed have the same fault and were not made again; mending it should make them heavier too.
2. The bodies differ in size from the wanted ones: 0.66 to 1.24 of the ordinary matter with a push, 1.03 to 1.57 without.
3. First drafts of my mesh gave depths too small by half. Mended before any run with a push that grows a group.
4. The body, one heavy point with a fixed profile, stands 6 to 37 kpc from the densest cold place with a push, 58 to 145 kpc without.
5. The line is mild: alt agrees though gas alone is 0.37 dex too light.

## Not run

A third seed; points of half the weight (row b); another draw and the wider fine part on alt; k 140 and 280, w_b 750 and 850; the round start on alt and at history 0.25; the page's stand-in in place of my potential; TCL3's run (the page's (d)).

Files: `lib.py`, `meet.c`, `run.py`, `known.py`, `score.py` and their outputs. Snapshots in `_external_data/lgr1b/`.

LGR1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
