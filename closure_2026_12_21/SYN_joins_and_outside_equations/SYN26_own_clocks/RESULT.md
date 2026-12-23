# SYN26: form B's action does not give each halo a clock of its own: NOT FROM THIS ACTION, both footings

2026-12-22. Rules: `../FROZEN_CRITERIA_SYN26.md` (13f380428a, committed alone before any program). Departures: `DEPARTURES.md`. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Cold dark energy, never a particle.

## In plain words

- **The question.** SYN25's equation holds a halo on the law, but only if each halo has its own clock. That was put in by hand. Can it come from form B's action, or from one rule that treats all streams alike?
- **The answer.** No. Six ways were tried and each fails at least one thing it must do.
- **The reason.** A clock pushes only on its own charge, and the push costs energy. Two clocks always cost less than one. So nothing in the action makes the streams of one halo share a clock, and if they do not share one, the law is lost.
- **The closest way** lets a stream join a halo's clock only where its own fall pays for it. It gives the law only in the inner 5 to 10 kpc of the two larger galaxies. Elsewhere it pulls up to 2.9 times too hard, because the streams that cannot pay stay in the halo.
- **What this means for form B.** It is not ruled out by this. Its rules 5 and 6 are already set by hand. Own clocks are one more rule of that kind, and it would also have to say where the energy comes from.

## The six ways

| way | the law in a halo of many streams | far pairs | the Clouds | energy | word |
|---|---|---|---|---|---|
| **A** one clock as written | yes | **no**: all charge pushes; the record's word (WGH1, MGP1) | **no**: stripped (MBF, `RESULT_HOSTED.md`) | | FAILS |
| **B** clocks never join | **no**: off by 0.47 to 0.69 dex with 2 clocks, up to 1.15 with 10 | yes | yes | yes | FAILS |
| **C** streams that meet share a clock, one rate for all | yes | yes | at the rate a halo needs: **no** on canonical, strained on alt (part 3) | **no**: 1e57 to 1.3e60 erg must be supplied | FAILS |
| **D** clocks set by birthplace, one size of region | **no**: no size works | | | | FAILS |
| **E** a push that ends at the halo's edge | **impossible** in form B's action | | | | FAILS |
| **F** as C, but only where the energy pays | **no**: up to 0.36 to 0.47 dex too strong | yes | not run | yes | FAILS |

"Yes" for far pairs in B, C and F holds because each clock pushes only its own charge.

**Not FRAGILE by the page's rule:** the 0.068 line, both other histories, half the step and half the shells change no word that decides.

**Not judged here: one clock with a changed action.** OPR11's threshold clock (`closure_2026_12_22/OPR11_two_more_clocks`, provisional when this was written) pushes only where the charge's flux is above a limit. There a push does end outside each halo, with one clock for all, and lone galaxies and lone pairs leave it open. That is the way around E, at the price of one number chosen by hand. Whether a companion inside its host's halo keeps its own charge there is not known: one clock still has one velocity at each place. KWH1's soft clock is of the same family and is strained.

## Part 1: on paper (Lean, `lean/`)

22 theorems compile, none with a gap; their 22 false twins fail.

- **One clock** pushes at least as hard as its charge pulls, so of a far galaxy's pull at most the ordinary matter's part is left.
- **A push that ends** at a halo's edge needs zero charge inside, as long as no push means no flux. That is so in form B's action, and way E is out there.
- **Several clocks in one halo:** charge of another clock counts as ordinary matter. For n equal clocks the extra pull goes to (n - 1) a0 where the ordinary pull vanishes, not to 0.
- **Making two clocks one** always costs push energy. In Lean for round halos with one centre; by hand for any shape (the blind repeat), checked there on eight pairs that are not round.
- **The heat of a halo cannot pay.** For the three galaxies the push costs 1.7 to 1.8 times the heat. My page said the heat is half the self-pull energy; with ordinary matter it is 0.56 to 0.65 of it. The conclusion stands for these galaxies, not for every halo: one with little charge for its ordinary matter could pay.

**How little of another clock is allowed.** An otherwise perfect halo may hold foreign charge of about 0.35 times its ordinary matter, 2 to 4 per cent of its own charge, before the pull is off by 0.068 dex.

## Part 2: halos put together from streams

Largest miss of the law over eight radii, dex (canonical / alt). Line 0.10.

| | 1e9 Msun | 2e10 | 1e11 |
|---|---|---|---|
| one clock (check, as SYN25) | 0.04 / 0.04 | 0.04 / 0.01 | 0.04 / 0.01 |
| B, 2 clocks mixed | 0.69 / 0.67 | 0.49 / 0.49 | 0.47 / 0.48 |
| B, 3 clocks | 0.84 / 0.82 | 0.69 / 0.68 | 0.55 / 0.54 |
| B, 10 clocks | 1.15 / 1.12 | 0.92 / 0.96 (blind run and paper) | 0.86 / 0.89 (paper) |
| B by infall | 0.14 / 0.10 | 0.11 / 0.09 | 0.17 / 0.15 |
| C by infall | 0.02 / 0.02 | 0.01 / 0.01 | 0.02 / 0.01 |
| F by infall | 0.47 / 0.43 | 0.41 / 0.36 | 0.41 / 0.38 |
| F, slow history (0.4) | 0.52 / 0.50 | 0.46 / 0.43 | 0.46 / 0.46 |
| F, fast history (1.2) | 0.47 / 0.44 | 0.41 / 0.37 | 0.35 / 0.37 |

- **Mixed clocks end on the rest state worked out on paper** (`syn26_rest.py`), within 0.01 dex in every run with more than one clock.
- **B by infall is an ordinary loose halo.** It lies near the law by chance for one or two galaxies, as others have found (CLF6). It holds no clock worth the name.
- **C needs energy from outside:** 1.2e57, 8.6e58 and 1.3e60 erg net for the three galaxies. That is 1.7 to 3.9 times the heat an unheld halo of the resting size has.
- **F** joins about three quarters of the charge. What is left loose inside the halo is 3.4 to 5.1 times the ordinary matter; 0.35 is allowed.
- **F is robust in failing:** other draw, half the step, half the shells, both other histories, all the same word. Added without a vote: more turning motion moves the good part out to 20 or 30 kpc, half the charge does the same; both still fail (0.23 to 0.39).
- **Nothing keeps F's clock together.** Joined charge would gain energy by leaving again. F forbids that by hand.

## Part 3: do the Clouds keep their halo if all streams line up alike? (way C)

Strength 3 inside each halo as in SYN25, alpha_x between the two halos. Measured drift 32 +- 4 km/s, forecast errors 4.1 / 4.9. Canonical / alt.

| alpha_x | drift, km/s | held charge of the Clouds inside 20 kpc, now over start | comes from, kpc | sideways speed now (measured 313 +- 24) | word |
|---|---|---|---|---|---|
| 0 (check, SYN25: 27.3 / 26.9) | 27.6 / 27.0 | 1.04 / 1.04 | 233 / 211 | fitted | passes |
| 0.01 | 27.8 / 27.1 | 1.05 / 1.04 | 233 / 211 | fitted | passes |
| 0.03 | 27.7 / 27.3 | 1.06 / 1.04 | 235 / 213 | fitted | passes |
| 0.1 | 29.0 / 28.6 | 1.06 / 1.04 | 241 / 216 | fitted | passes |
| 0.3 | 30.1 / 30.3 | 1.07 / 1.06 | 269 / 249 | fitted | passes |
| 1 | 36.3 / 36.6 | 1.14 / 1.14 | 560 | 296 / 299 | passes |
| 3 | 57.0 / 53.2 | 1.03 / 1.06 | 600 | **237 / 246** | drift FAILS / STRAINED |

- **I expected the Clouds to lose their halo at 1 and 3. They do not.** The braking takes the halo's speed, not its charge, and the halo carries its galaxy along.
- **At 3 they are slowed too much.** Falling from 600 kpc over 5.4 billion years they would now move some 70 km/s slower than they do, about 3 errors. Starting further out helps little (from 420 to 600 kpc: 20 to 30 km/s) and takes too long.
- **A halo needs at least about 3** to settle on the law (SYN25: none settles at 1). So the largest rate that passes here, 1, is too small there. Nothing between 1 and 3 was run in either place, so a narrow window is not excluded. Way C fails on energy in any case.

## Part 4: clocks set by birthplace (way D)

A halo's inner charge comes from a ball about 1.7 Mpc in radius for the Milky Way, and the Clouds' birth region touches the Milky Way's. With small regions a halo is cut into many clocks; with large ones the neighbour gets the same clock. Even for one pair at a time the right outcome comes in at most 8 of 100 draws (14 if 90 per cent of the inner charge in one clock is enough); 90 were asked. For all of them together it never came.

## The blind repeat (`repeat/`)

A second program, written from the frozen page alone.
- **B:** same words, pulls within 0.005 dex for 2 clocks. The end state also matches the paper result within 0.004 dex.
- **F:** same word on all four rows. With the page's own wording it misses by 0.21 to 0.34 dex at the outer edge. That wording does not keep momentum; with it kept, 0.36 to 0.42, within 0.05 dex of mine.
- **C:** same word on energy on all four rows. On the law it agrees at the inner radii. At the outermost one, with momentum kept, two of its seven rows miss by a hair (0.101 and 0.115 against 0.10); mine all pass. This does not touch the word: C fails on energy in both.
- **B by infall, canonical 2e10:** it passes there (0.065) and misses here (0.11). It hangs on the draw. B fails at 1e11 and with mixed clocks in both.
- **A failed check there:** with 10 clocks its energy books miss by 30 to 48 per cent (mine by up to 15). No energy from those runs is used.

## What a rule would have to do

1. Put at least 96 per cent of a halo's inner charge in one clock, whatever stream it came in.
2. Keep a companion's charge out of its host's clock, though the two are born side by side.
3. Say where the push energy comes from: 1e57 erg for a dwarf, 1e60 for a large galaxy.
4. Stop a clock from splitting, which always sets energy free.

Not found on the record or outside: a field equation that does all four. The threshold clock (OPR11) goes around the first two for halos that are apart.

## Limits

- The shells are round. The infall is smooth, not a run of mergers.
- Many clocks were taken as the sum of one-clock actions. That is the plainest reading. The action itself says nothing after streams cross.
- Way C was tested with each halo keeping its own push, the kindest case.
- The energy of way C counts streams that arrive without a push of their own. If they arrive as one clock with its push, the energy is there from the start, but then it is way A.

## Files

`syn26_shells.c`, `syn26_shells.py` and `syn26_rest.py` (part 2), `syn26_clouds.py` (part 3), `syn26_labels.py` (part 4), `syn26_books.py`, `syn26_pay.py`, `parts/` (all numbers), `lean/`, `repeat/`.
