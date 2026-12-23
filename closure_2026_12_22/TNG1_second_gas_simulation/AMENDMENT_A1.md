# TNG1 amendment A1: the first reading compared two kinds of velocity. NOT BLIND

2026-12-23, 07:25 EST. Written **after** the first reading (`tng1_real_first.out`), committed alone before any corrected speed was computed.

## What happened

The first reading gave t = 0.86 +- 0.12 for class P, but check (d) failed: in the outermost bin, where few galaxies are lost, TNG300's satellites moved at 0.82 of UM's speed (error 0.01). By the frozen page the word is **CANNOT TELL**. TNG100 and EAGLE were as slow as TNG300.

**The cause, found on Simba with a known answer.** TNG and EAGLE list as a galaxy's velocity the mean over all matter bound to its halo. For the centre of a group this is the whole halo's motion, not the galaxy's. UM (core of the halo), Simba (the galaxy) and DESI (its stars) give the galaxy's own. Simba's file holds both. Its class P read against the whole halo: speeds over V200 of 0.689 0.611 0.559 0.499 in the four bins, against the galaxy 0.860 0.809 0.718 0.657. The first are what TNG300 shows. A centre moves at about 0.3 V200 against its own halo. (The programs are kept as `tng1_diag.py/.out`.)
My loader is sound otherwise: faint satellites of heavy hosts have 0.66 V200, the textbook value.

## The mend, from TNG300 alone

A galaxy's **place** in these catalogues is the deepest point of its potential, that is, its core. FlatHub holds two neighbouring outputs, z = 0.197 and 0.180 (numbers 84 and 85, 0.19 billion years apart).
1. **The centre's velocity is the way its core goes between the two outputs,** over the time (comoving way over the integral of dt/a).
2. A satellite's velocity is the mean of its listed ones at both outputs: its own bound mass is small and tight. Voting row 13: its core's way instead.
3. Separation, bin and the circular speed at the middle of the interval; star masses, classes, M200 and M500 from the first output.
4. Same galaxy at the second output: the one nearest to where the listed velocity takes it, within 150 comoving kpc and 0.3 dex in star mass. A satellite not found again keeps its values of the first output; a centre not found again is left out with its satellites. Both shares are printed; more than 5 per cent of the centres lost: CANNOT TELL.
5. Voting row 10 (z = 0) cannot be mended, because no neighbour of that output is there. In its place outputs 78 and 79, z = 0.30 and 0.27. TNG100 is mended the same way (84, 85). EAGLE is dropped.
6. t_d uses the mended speeds.

Everything else, the words, the lines, the mark and the other checks stay as frozen, (d) included.

**New check (g), before class P is read:** for satellites of class A beyond 0.35 r200c the core's way and the mean of the listed velocities must agree: median ratio of the speeds against the box within 2 per cent. **(h)** The clean twin: with the listed velocity of the centre put back into this program, the first reading must come back within 0.05 in s in every bin.

## How far to trust it

- **Not blind.** I know from Simba by how much such a change moves the speeds. Dividing TNG's first numbers by Simba's ratios in my head gives about 0.83, 0.74, 0.66, 0.70, hence t near 1. The mend itself takes nothing from Simba.
- The words of a mended reading carry **[AFTER A MEND]**. The first reading stays on the page.
- The blind second program works from the frozen page and will meet the same fault. It then gets this amendment, not my numbers.

Termination line: TNG1 amendment A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
