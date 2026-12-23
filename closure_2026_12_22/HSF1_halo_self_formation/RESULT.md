# HSF1: CLF3's term does not make a galaxy's halo by itself. DOES NOT FORM, both footings

2026-12-22. Criteria 2ae40e08f7. **Information only; adopts nothing; changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## In plain words

- **With one stiffness for all time, almost nothing forms:** 3 of 108 runs (canonical), 4 of 108 (alt), all at 1e11 Msun and 10 per Mpc. The cold dark energy round a young galaxy pushes itself apart. A region that starts 25 per cent too dense at redshift 20 is 7 per cent too thin by redshift 6 (6.3 per Mpc, 1e10 Msun).
- **With a clock that was very stiff early, some galaxies do get a halo:** 18 of 72 runs on each footing. The medium first falls in freely, then the clock softens and holds it. At 10 kpc the total pull is then the law's within 10 per cent. No flat start ever does this.
- **The amount hangs on history.** The charge inside runs from 0.3 per cent to 1.6 times what the law needs. A galaxy that gathers late usually gets less, often almost nothing.

So the term can hold a halo, but nothing in it fetches the right amount.

## Words

Runs that form, of 12, at 1e9 / 1e10 / 1e11 Msun; A = charge inside the edge over the law's need, at 1e10.

| Stiffness | Canonical | A, median (range) | Alt | A, median (range) | Word, both |
|---|---|---|---|---|---|
| 4 per Mpc | 0 / 0 / 0 | 0.013 (0.004 to 0.03) | 0 / 0 / 0 | 0.013 (0.004 to 0.03) | DOES NOT FORM |
| 6.3 | 0 / 0 / 0 | 0.018 (0.006 to 0.04) | 0 / 0 / 0 | 0.017 (0.005 to 0.04) | DOES NOT FORM |
| 10 | 0 / 0 / 3 | 0.026 (0.007 to 0.06) | 0 / 0 / 4 | 0.024 (0.007 to 0.06) | DOES NOT FORM |
| STEP: 1000 above redshift 2, then 6.3 | 2 / 3 / 4 | 0.075 (0.007 to 0.72) | 2 / 4 / 4 | 0.071 (0.006 to 1.61) | DOES NOT FORM |
| POWER: 6.3 (1+z)^4 | 2 / 4 / 3 | 0.115 (0.007 to 0.88) | 2 / 4 / 2 | 0.107 (0.006 to 0.83) | DOES NOT FORM |

DOES NOT FORM: fewer than 6 of 12 at two or more masses. FORMS BY ITSELF asked for 10 of 12 at all three. All 360 runs finished. Every run: `hsf1_grade.out`.

**The blind second program agrees.** HSF1B (973d5e616c), written from the criteria alone, has the same word in all ten cases and the same FORMS in 328 of 360 runs. Counting a run as formed when either program says so still gives DOES NOT FORM everywhere, but in STEP, canonical, by one run (4 / 5 / 6).

## What happens on the way

- **Streams always meet, and must lose everything.** In runs that form, the medium loses 0.9 to 2.3 times the energy of its first infall, as it falls and meets more than once. As a speed: about 54 to 74 km/s at 1e9, 150 at 1e10, 170 to 350 at 1e11 (medians, addendum A1). They come to rest 4 to 12 Gyr after the galaxy gathers, some only today.
- **Overfed galaxies do not fill up to the law.** With three times the supply (X = 3) and an early start, a clock that was stiff early mostly leaves a small core, a gap, and 23 to 31 M_b further out. In POWER that lump is at rest (2 to 7 per cent of circular speed; push and pull balance to 2 per cent). In STEP at 1e10 it still swings between 54 and 161 kpc (`hsf1_shell.out`; 1e9 and 1e10 only). HSF1B shows the same at 1e10: a core of 3 to 7 kpc and a lump of 27 to 37 M_b at 38 to 72 kpc, near rest (`hsf1b_after.out`).

## What sets the amount

The charge is conserved, and the static halos of this term come in every size. So supply decides: in STEP and POWER, what plain dust would have brought in by today explains 71 to 81 per cent of the variance of ln(charge), and still misses by a factor of 2 or a little more (`hsf1_after.out`). Supply does not know the need: the need is 27.5, 12.8 and 5.8 M_b at 1e9, 1e10, 1e11 (canonical), the medium's own share is 5.41 for all.

**Smallest extra ingredient, on paper only, not tested.** Two jobs are open:
1. **Let the medium in whenever a galaxy gathers.** The stiffness would have to follow the galaxy's own state, not cosmic time.
2. **Stop at the law's amount.** Something must make or remove charge until the edge sits where the term ends the halo. Charge conservation forbids that today. Asking for one common clock rate does not do it: static halos of every size run slow against far away, by 0.11 to 0.43 of their depth, and none is singled out.

## Choices that matter

- **Ordinary matter that does not gather** (two thirds of it for X = 3) stays at the mean density here. In HSF1B it falls in with the medium. The word is the same with either choice. The amount is not: for X = 3 with STEP or POWER, HSF1B has A up to 2.8, here it is mostly 0.05 to 0.3. **This choice explains most of the difference, not all** (HSF1B's own test, 2c2ed7ba84, `hsf1b_after.out`, added here after this page was first committed). Over the 48 runs the median distance in A between the programs is 0.84 dex with its choice and 0.19 dex with this lane's; within a factor 1.5 of each other are 23 per cent of the runs before and 50 per cent after. No word changes. Reading H, with this lane's choice, still gives 2.1 to 2.7 for the early starts: there it also matters whether the outer lump sits just inside or outside the edge.
- **How streams meet.** Votes: S, they stick (kindest). H, one clock with a jump, at 1e10: 2 of 12 form in STEP, none at 6.3; in POWER the four early overdense starts form or fail as in S. M, they pass through: 0 of 48, but this reading is rough here (its energy drifts by 16 per cent).

## Checks

All six known answers pass, after the repairs in `DEPARTURES.md`; both sabotages are caught (`hsf1_check_*.out`, `hsf1_grade.out`). In STEP at 1e10, bigger supply (X = 10), start at redshift 40, theta 0.5, a body twice as large, a smaller wall and shorter steps move single runs, never to a unique amount.

## Weakest points

1. **The word is the harsher of two that both say no.** If "forms" only asked for an eighth of the edge instead of a quarter, POWER on canonical would read FORMS BUT AMOUNT DEPENDS ON HISTORY (4 / 6 / 8). Alt would not change. If any held piece beyond 2 kpc counted, STEP and POWER would read so on both footings. Under every count the amount stays far from unique (`hsf1_attack.out`).
2. **Early overdense runs at 1e11 are not settled numerically** (POWER on both footings, STEP on alt): repeats change A by up to four times or more. The word does not rest on them; it rests on 1e9 and 1e10. There, too, three of four early X = 3 runs with POWER broke down with finer shells at normal steps, and one then counted as formed; with steps three times shorter all four agree with the vote (departures 21 to 23).
3. **The seven runs that form with one stiffness for all time (1e11, 10 per Mpc) are not repeated by HSF1B,** which forms none there and finds about half the charge. This lane's choice about ordinary matter moves it further away, and finer shells leave its charge the same, though one of three runs tried then counts as formed. Unexplained. The word at 10 per Mpc rests on 1e9 and 1e10, where neither program forms any.
4. Known answer 5 passed on six runs chosen beforehand; none of them is of the kind in point 2.

## Not covered

Turning motion, shapes other than a ball, neighbours, mergers, gas physics. Only two histories of a falling stiffness, both put in by hand. Readings H and M only at 1e10. HSF1, HSF1B and CLF6 all take the term from CLF3's page, so agreement between them does not test the term.

Form B as adopted is untouched: its rules put the halo in by hand, and this page says they are still needed.

HSF1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
