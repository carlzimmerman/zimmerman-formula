# HEQ4B: review of HEQ4 by the second reader

2026-12-23. Blind words first (`BLIND_WORDS.md`, sha256 in `BLIND_WORDS.sha256`), then the lane folder. Read: RESULT.md as it stood at 00:18, with gaps still in it for M. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

## Verdict: CONFIRMED WITH CORRECTIONS

The sticking words hold with a method of another kind. The passing-streams part needs its headline changed. One sentence about early discs has the wrong direction.

## Words side by side

| question | lane, canonical / alt | blind, canonical / alt |
|---|---|---|
| A1, S, y0 0.13 | FORMS BY ITSELF / FORMS BY ITSELF (HUBBLE 12 12 12 / 12 12 11; RISING 12 12 10 / 12 12 11) | FORMS BY ITSELF / FORMS BY ITSELF (12 12 12 in all four cells) |
| A1, M, HUBBLE | 7 9 4 / 8 6 6 = SETTLES SOMETIMES / SETTLES SOMETIMES | 6 6 4 / 6 6 6 = SETTLES SOMETIMES / SETTLES SOMETIMES |
| A1, M, RISING | 8 9 4 / 6 7 6 = SOMETIMES / SOMETIMES | 6 5 5 / 6 6 6 = DOES NOT SETTLE / SOMETIMES |
| frozen histories, matter stays out (not blind) | DOES NOT FORM / DOES NOT FORM (4 4 4 / 4 4 4) | DOES NOT FORM / DOES NOT FORM (4 4 2 / 4 3 3) |

The lane's M counts are my reading of its 144 stored runs with 14400 sheets, by its own line (whole swing below 0.10). Its printed output was made when only part of them were done and still said NOT EVALUABLE. My blind M words used half the swing; by the lane's stricter line no word changes.

## Numbers side by side (A1, S, HUBBLE)

| | lane | blind |
|---|---|---|
| pull over the law's, 2 kpc to R/2 | 0.990 to 1.025 | off by at most 0.017 canonical, 0.041 alt |
| energy lost over supernovae, canonical 1e9 / 1e10 / 1e11 | 0.14 to 1.05 / 0.46 to 3.1 / 1.3 to 8.9 | 0.15 to 1.03 / 0.43 to 2.9 / 1.2 to 8.0 |
| charge inside R over the law's | 1.01 to 1.02 | 1.0 to 2.7: the outer layer rings |
| at rest beyond R, over M_b | about 11 (supply 20), 52 at most (supply 60) | supply 20: 0 to 13; supply 60: 8 to 52 |

M run by run: median difference of the mean pull 0.000 to 0.046 dex, largest 0.11 dex, at 1e9; at 1e10 and 1e11 mostly below 0.02. It is one physics; the counts differ because many runs lie on the line of 0.10 dex.

## (a) Is the good word built in?

**Mostly yes, once energy may be lost.** The lane's own theorems say why: each shell has one place to rest and is driven to it. Add any loss, keep the shells in order, give enough charge, and the resting halo on the law is the only end. Any right program says FORMS. The run adds only that there is time enough. So the word is no surprise and no evidence.
- **Sticking:** decides. Without it nothing comes to rest.
- **Straight infall, no lumps, no spin:** decides in M (A2: every count is 0 of 12 at j = 0.35). In S it was not tested, since a round sticking shell has no sideways motion.
- **Supply:** a loose condition. At 1e10 in one history a supply of 6 M_b is on the law out to R/2; at 4 it is off on canonical (0.13) and just on on alt. Real halos have more. 20 and 60 are kind but fair.
- **Limit's history:** matters less than the page suggests. FIXED, not run by the lane on A1's histories, gives FORMS, BUT NOT ALWAYS here (12 8 8 / 12 11 8).
- **The line FORMS is empty by itself:** with limit zero all 72 of my runs pass it and none is on the law. The lane found 5 of 24 and says the same.

## (b) Sticking and the lost energy

Sticking is not in the equation. The equation on the page keeps energy; sticking is a second rule. It keeps momentum and charge, so it does not contradict the first, but it does not follow from it. The energy is a serious objection, not a detail:
- At 1e11 it is about 4e60 erg, 1e43 erg/s over 12 billion years. In X-rays that is excluded by a wide margin.
- Per unit of ordinary matter it is about 1.9e6 (km/s)^2, some 50 times the square of the circular speed. Given to the gas as heat it would blow the gas out.
- Left in the cold dark energy it is about 1.4 times the square of the circular speed: the charge would be hot, would hold itself up, and would lie below the law, as A2 shows for sideways motion.
So it must leave without a trace, and nothing says how. As a mass it is a millionth of the charge, so its own gravity is no problem.

## (c) M

The word SETTLES SOMETIMES is right on both footings, but it is FRAGILE and not converged. At 1e10, HUBBLE, canonical, gathering at 3 Gyr, D at R goes with 4000, 8000, 16000, 32000 sheets:
- supply 20, a = 0.5: -0.095, -0.128, -0.148, -0.162. This run leaves the line as the sheets get finer.
- supply 60, a = 1: +0.059, +0.047, +0.021, +0.015. This one stays well inside.
At 1e10 with 16000 sheets it is 0 of 12 for supply 20 and 12 of 12 for supply 60 on each footing. The extra settled runs of the lane at supply 20 (0 to 3 of 6 per cell) come from coarser sheets. Finer runs therefore point to 6 of 12, the lowest count that still gives SOMETIMES. A2 used 2880 sheets, coarser still; its 0 of 12 lies far from the line and finer sheets lower the pull, so OFF THE LAW is safe.

## (d) Lean

Compiled again, no error, three standard axioms. Statements against comments:
- `rest_unique`, `rest_exists`, `rest_is_law`, `cap_rises`, `surplus_does_not_pull`: as said, for the pure push. The 0.003 E term and the mean density are not in them.
- `one_rest_halo`: true as said, but that c rises (hc) is assumed; `cap_rises` is not joined to it in Lean, and the centre is not covered by it.
- `one_place`: two limits are not in the comment. The ordinary mass inside the shell is held fixed as the shell moves (true outside the galaxy). And for D0 of 1 or more the half "further in it is pushed out" is EMPTY: no place meets its conditions (checked in Lean). HUBBLE has D0 above 1 before about redshift 5.
- `sticking_loses`: the statement is an equation with the loss written out; "never gains" is read off it.

## (e) HUBBLE's hidden cost

Quiet early: confirmed in kind. My hand estimate for today, from a typical speed of 550 km/s, is 0.08 of the limit, the lane's 0.08; toward early times the ratio falls. But this is the typical size. A place three times stronger reaches 0.33 at y0 0.13 and 0.5 at y0 0.08, so "quiet by the line of 1/3" does not hold everywhere at 0.08. The limit itself is still not reached.

**Early discs: the page has the direction wrong.** It says discs there "would show less of the law". Where the push has let go, charge still rests at flux D0(z), and it pulls on stars and gas. The pull is x + D0(z), which is ABOVE the law. S, 1e10, HUBBLE, redshift 2, supply 60, pull over the law's at 8, 12, 16, 20 kpc: 1.05, 1.32, 1.63, 1.96 canonical; 1.11, 1.43, 1.78, 2.14 alt. At redshift 1: 1.01, 1.00, 1.05, 1.23; 1.01, 1.01, 1.12, 1.33. RISING at redshift 2 is milder: 1.01, 1.10, 1.34, 1.59 canonical. With supply 20 the excess stops where the charge ends. So speed curves at redshift 2 should RISE outward beyond about 8 kpc. That can be tested, and it is the real price of this limit. At y0 0.08 it begins farther out; not computed here.

## Numbered corrections

1. **Title and "in plain words":** "if streams pass through each other it does not" is not M's word. M's word is SETTLES SOMETIMES on both footings. Say: nothing comes to rest, yet on perfectly straight orbits the mean pull lies near the law in about half the runs; with the sideways motion of real infall it is OFF THE LAW.
2. Fill M's gaps from the finished runs: HUBBLE 7 9 4 / 8 6 6, RISING 8 9 4 / 6 7 6. Add FRAGILE and "not converged: finer sheets lower the count at supply 20".
3. Early discs: replace "would show less of the law" by "would be pulled more than the law says, up to about twice at 20 kpc at redshift 2".
4. "No number was tuned for it beyond the limit itself" should add: with loss put in, the end is fixed by the one-place theorem, so the word is expected.
5. Lost energy: "not absurd" is too mild. Add that as heat it would unbind the gas or make the cold dark energy hot.
6. Charge inside R of 1.02 in every run is not reproduced: in my gas the outer layer still rings at redshift 0 (1.0 to 2.7). The cause is not found; the lane's merging may damp too much or my viscosity too little. Words stop at R/2 and are not touched. Do not quote 1.02 or the reach as firm.
7. `one_place`: add the two limits to its comment; "draws every shell to its place" holds only where D0 is below 1.
8. A2: "15 to 40 per cent below" is 21 to 41 per cent in the medians from R/8 to R/2.
9. "Quiet early" is for the typical unevenness; say so.

## My own shortcomings

Dust turnaround of my outermost layer is 1.8 per cent early, outside the 1 per cent line. My blind M used a looser swing line. In the frozen histories I did not take the gathered share out of the surroundings, a likely cause of 2 or 3 where the lane has 4. The blind words counted "2.6 times the law's 7.7 M_b" as needed; the scan shows about 6 M_b is enough in the one history tried.

## What may be claimed

For one round, lone galaxy, computed and not measured: if cold dark energy pushes only above a limit, and if what meets sticks and its energy vanishes, then with ordinary supply the halo comes to rest on the law by itself; without the sticking it does not come to rest, and with realistic sideways motion it lies 20 to 40 per cent below the law.

HEQ4B; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
