# GTR1 result: following the Milky Way's gas out

2 January 2027. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* FITTED. Footings never pooled. Cold dark energy, never a particle.

## The word

**NOT EVALUABLE on both pulls.** Read by the letter of the tables, both pulls say IT DOES NOT GO OUT, FRAGILE.

Why NOT EVALUABLE: after addendum 2 every check passes by the program's letter. But check S2 (stronger winds put more gas out) passed on runs at eps = 3 that blew up (not finite). A blown-up run puts everything "outside" by accident. S2 is therefore not a real pass, and the page says every check must pass. I give the words from the tables below because they are what the program printed, not as a grade.

## What the program did

It followed the patch's ordinary matter (145.2e9 Msun at X = 11.9, alt) in one dimension from z = 10 to today, as gas, a galaxy and winds, on two pulls:

- P1: Newton, with the cold charge as mass.
- P2: the law on the ordinary matter inside the virial radius.

The question was whether winds of a share eps of the supernova energy can leave at most SMZ1's census (119.3e9) inside, with a galaxy of 33e9 to 99e9.

## What it found (gtr1.out)

- **Two outcomes and nothing between.** Weak winds (eps up to 0.1 or 0.2) keep 110e9 to 136e9 inside: the gas falls back. Once the winds win (eps 0.3 on the main line), 125e9 goes out to 1,000 kpc and the galaxy is left with 14e9 to 20e9 in stars, no cold gas and no hot gas.
- **Main line.** P1: at eps 0.1, 111.2e9 inside, just over the census; the galaxy is 99.1e9, just over the window. P2 never comes near. So both say IT DOES NOT GO OUT.
- **FRAGILE.** On P1, six of seven rows turn the word to THE GAS GOES OUT AND STAYS OUT or ONLY WITH STRONG WINDS: eta 0.3, eta 3, a constant star-formation rate, the Wechsler history, twice the shells, and cooling twice as strong. On P2, three do (eta 0.3, eta 3, the Wechsler history). One dimension and hand-set winds make the numbers soft, as the page expected.
- **Where the word does turn, the galaxy is not the Milky Way.** For example, eta 0.3 at eps 0.1 on P1 leaves 45.8e9 inside, with 33.6e9 in stars and 4.4e9 of hot gas. The page's window (33e9 to 99e9) lets starved galaxies through, and it asks nothing about the corona (MB15: about 43e9). The Milky Way has a corona and about 50e9 in stars. No run at X = 11.9 gives both.
- **Shown, no vote.** At X = 16 to 23.2, eps 0.3 leaves 60e9 to 73e9 inside with galaxies of 50e9 to 57e9. Canonical at X = 16 says THE GAS GOES OUT AND STAYS OUT at eps 0.3: 62.9e9 inside, 23.9e9 of it hot gas, but only 27.6e9 in stars.
- **28 of 165 runs are not finite**: every run at eps = 1 but three, both S2 runs, and some rows from eps 0.2 up (the constant star-formation rate at 0.2 to 1.0, eta 0.3 at 0.5). Strong early winds in a small halo blow the one-dimensional grid apart. GTR1's page had no rule for them; its word counts them as not passing.

## What this means

A single column of gas cannot carry gas in and gas out at once. In one dimension either the infall wins or the wind does. So this program cannot say whether a real, three-dimensional Milky Way can put the missing gas outside. EJB1 showed that the energy is there; GTR1 does not show that it can be spent the right way. GTR2 (two channels, a wind cone and cold streams, with a four-part test that requires the corona) is the next step and is running.

## What was changed and seen, in order

- Page first (d01f5352c6). Then the program and ten departures (f58d93614a), which list the stand-in smoke runs and two real runs seen before they were written.
- Addendum 1 (91f9a2496b, code c54ccb09c8). The first run was NOT EVALUABLE. The drop-out ate gas that had never been heated, and on P2 the law acted on the Hubble flow. Also disclosed: the first run's one P1 "pass" at eps 0.2 came with a galaxy of 37.8e9 and no hot gas at all.
- Addendum 2 (1f4402e897) with the second full run. K4 failed because the wall swallowed unshocked gas. The wall now takes cold gas only when cooling is on. The rerun (gtr1_addendum2.out) passes K4 on both pulls (0.69 and 1.37 of the virial temperature) and gives one graded run back bit for bit.
- Seen before addendum 2 was written: one graded run (P1, eps 0.1), used in GTR2's check K5; and the scratch test of the wall change.

## Checks

K1 top hat 1.91 per cent, PASS. K2 balance 0.63 per cent, PASS. K3 matter conserved to 6.5e-14, PASS. K4 PASS on both pulls after addendum 2. S1 PASS on both pulls (eps 0 keeps 0.92 and 0.96 inside). S2 passes by the letter on both pulls but on non-finite runs: not counted.

GTR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
