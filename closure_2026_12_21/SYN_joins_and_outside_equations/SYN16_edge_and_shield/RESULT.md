# SYN16 RESULT: ending the outside pull at rule 6's edge reads RULED OUT INSIDE HALOS TOO, but FRAGILE; a galaxy whose whole standing halo falls with it stays flat

> **Correction, 2026-12-22 (RGS1, `../../../closure_2026_12_22/RGS1_right_disc_sizes/RESULT.md`). Part A's word is now THE EDGE LEAVES ROOM, on both footings.** This page took the discs 1.4 to 1.8 times too large and allowed for no chance errors in masses and sizes. Both are put right in lane RGS1. With the right sizes none of the three readings can be tested any more: *own* fails its own test with planted bends, *either* and *group* have no power.
> - This page's second program, run the same way, still rules out two readings of three (8.9 / 8.7 errors); the weaker word counts.
> - Part B, least size of the falling part with no reach limit: 1.5 with the right sizes, 0.75 with chance errors counted too (this page: 1.5). With a reach limit 0.5 / 0.75 (this page: 2).
>
> The text below is unchanged.

| | canonical | alt |
|---|---|---|
| **A. Outside pull only from halos that cover the disc** (three readings) | **RULED OUT INSIDE HALOS TOO, FRAGILE** | **RULED OUT INSIDE HALOS TOO, FRAGILE** |
| bend found over forecast: own / either / group | -0.079 +- 0.082 / -0.109 +- 0.081 / -0.070 +- 0.091 | -0.077 +- 0.079 / -0.106 +- 0.078 / -0.068 +- 0.087 |
| errors from 0.55 | 7.7 / 8.1 / 6.8 | 7.9 / 8.4 / 7.1 |
| the same with a fair cut on strong pulls (post hoc) | NO POWER / NO POWER / STRAINED | NO POWER / NO POWER / RULED OUT |
| **B. Least size of the falling part**, in sqrt(G M_b/g_out) (no limit / n 8) | 1.5 / 2 | 1.5 / 2 |

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA_SYN16_SYN17.md` (ea00678ea7, alone, first); `DEPARTURES.md` (five). kappa = 1/2, 5.41 and L* FITTED. Footings graded apart, never pooled. Data: SYN14's (Desmond and Ferreira 2026, arXiv:2610.24618, CC BY 4.0).

## In plain words

SYN15 found that form B's action, taken as a static equation, bends discs away from their neighbours, and real discs are not bent. Two repairs were tested here.

**A. The neighbour's pull ends where its halo ends.** Rule 6 gives each galaxy a halo with an edge, 40 to 70 kpc for these discs. If only halos that cover a disc can pull on it through the law, about nine discs in ten feel nothing, and 83 to 174 of 3,968 are covered in at least half of the depth draws. By the frozen lines the discs still say no. **I would not lean on it:** the weight sits on discs so close to a neighbour that its pull is above a fifth of the law's own, where the small-bend forecast cannot be trusted. Cut those fairly and two of the three readings lose their power.
So the edge takes most of the case against the action away. What is left is a hint against it, not a proof.

**B. The galaxy's cold dark energy falls with it.** Then the disc sits in its own field and stays flat, if the falling part is large enough. How large:

| the falling part reaches | in disc lengths (median, no limit) | bend left, share of SYN15's (rms) | the discs say |
|---|---|---|---|
| sqrt(G M_b/g_out); MBF's bodies ended at 0.5 to 1 times this | 7.9 / 7.5 | 0.22 to 0.72 | RULED OUT if the inside falls slowly; STRAINED or NOT DECIDED if it falls with the full outside pull |
| half of rule 6's edge R_3 | 4.6 | 0.22 to 0.62 | RULED OUT if slow; STRAINED or NO POWER if full |
| **the whole halo, R_3** | 9.1 | **0.04 to 0.10** | **allowed** |
| half of r_t,law | 45 | 0.03 to 0.09 | allowed |
| r_t,law (own law field = outside pull; MBF's first choice) | 90 | 0.002 to 0.011 | allowed |

**In one line: the discs are content if a galaxy's whole standing halo falls along with it, and not if only the inner half does.** Whether such a state forms and lasts is not shown here; MBF9 and MBF10 test it. Allowed means the bend is too small for these discs to see. It is no evidence for form B, and standard cosmology forecasts flat discs too.
A small falling part that moves slowly makes things worse: at one to two disc lengths the bend turns over and is 1.6 to 4 times larger.

## The link used in part A is a reading, not a rule

That a neighbour gives no outside pull beyond its R_3 follows if its clock falls freely there and a falling clock leaves no standing gradient (MBF12's unheld source, provisional). It is not in the record as a rule, and nothing here adopts it.

## Checks

- **R_3 fit** against XJ1's stored shells: 0.6 per cent. **Mocks:** 0 and 1 come back on both footings for all three readings. **MUTATE:** a planted bend changes the word in all six cells, exit 1. Forecasts turned by 90 degrees or handed to the wrong disc: nothing.
- **One frozen control FAILED and stays failed:** with the edge set to 6 Mpc the pulls are 0.73 of SYN15's edge-free ones; the line allowed 0.75. Cause: SYN15 looks for neighbours to 22 Mpc. SYN14's own loop cut at 6 Mpc gives this program's pulls exactly (663 draws).
- **Blind second program** (`repeat/`): the same word in all six cells; its pulls are 1.03 / 0.99 / 0.99 of these at the median (line 30 per cent); the shield bends agree within about 3 per cent of the largest. It had its own depth model and found the weakness of the cut.
- **Which discs carry part A:** the ten that count most hold 14 to 24 per cent of the weight; without them the word stands. Without the strongest 39 forecasts every reading is NO POWER.

## What could still be wrong

- Whether a close neighbour covers a disc is a draw from a depth model, not a measurement.
- The shield is a round shell in a linear outside field. A real edge would be squashed and smeared.
- The two brackets for how the inside falls (with the full outside pull, or slowly, g_out/(a0 + g_out)) are not a solution. MBF14 finds the slow one at r_t,law.
- SYN15's limits (masses, distances, settled discs) hold here too.

Expected before any number: A ruled out for *group* 0.6, *either* 0.45, *own* 0.4; least size about 0.75 (0.25 to 1.5). The least size came out at the top of that range or above it.

Files: `syn16_pull.py`, `syn16_radius.py`, `syn16_shield.py`, `syn16_fit.py`, `syn16_attack.py`, `syn16_lawsize.py`, `syn16_halosize.py`, `repeat/`.

Termination line: SYN16; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
