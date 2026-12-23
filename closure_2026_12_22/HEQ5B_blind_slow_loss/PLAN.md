# HEQ5B: blind second program for HEQ5. Plan, written before any program or number of this folder

2026-12-23. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## Seen
HEQ5's `FROZEN_CRITERIA.md` only. Of HEQ4: criteria, A1, A2, RESULT. HEQ4B (all). CXC2: criteria and RESULT. CXC1's `blind` folder. The file names of the lane's stored runs were not listed; only that its data folder exists and holds about 300 entries. No result of HEQ5 is known to me.

## Side F
Shells of equal charge that cross (HEQ4B's kind M, rewritten: `heq5b.c`), sorted each step, kick-drift-kick, softened by 0.1 kpc, 4000 shells; 8000 as a check. HEQ4B's histories, ordinary matter and law.
**V my own way:** not the plain mean over a zone but a straight line fitted (weighted by charge) to speed against radius, over the shells within 5 per cent in radius, never fewer than 16 on each side. V is that line's value at the shell. A single stream that spreads or shrinks smoothly lies on its own line, so it is not slowed. The lane's plain mean is kept as a switch (`vm=0`).
The loss is taken exactly over a step: v goes to V + (v - V) exp(-dt/tau).
**Sideways motion:** L = j sqrt(G M r) at the first turn, M all matter inside, j = 0.35. It has no common part (directions are random), so L falls as exp(-t/tau) from the first closest passage on. Switches: from the first turn on; never (loss on the radial motion only).
Pull at R/8, R/4, R/2, R averaged over the last 1 Gyr, 100 looks; line 0.10 dex, places inside 2 kpc left out. A run ON THE LAW, tau FORMS and T_F as on the page.
Votes: tau 0.5, 1, 2, 4 at 1e9, 1e10, 1e11, twelve histories, HUBBLE, both footings. No vote: 0.25, 8, 16 at 1e10; no loss.
Fragile checks at T_F and the next tau, 1e10: j = 0.2, RISING, twice the shells, the lane's V, loss on radial motion only.

## Side B
`cxc_run_scene.py` and `sph.py` of CXC1's blind program (gas as particles, pull on a mesh, one clock's bodies crossing) with a loss added, in `scene5b.py`. So gas is in. That program gave 2.7 and 4.7 for bodies without loss where CXC2 gave 1.7 and 3.7.
Local means of each halo's bodies on the mesh (cells near 30 kpc), read back with the same weights, so momentum is kept.
- **Page's rule:** a body of halo A is slowed by (share of B at its place) x (mean speed of A there - mean speed of B there)/tau. No body of a halo loses speed against its own halo.
- **Plain rule:** every body is slowed by (v - V)/tau, V the mean of all bodies at its place. Inner motion dies too. The push that would then hold the halo is NOT in this program, so a halo that sinks together here is an upper bound of what goes wrong, not the theory. Two ways: from the start of the run, and only where both halos are present.
Galaxies are test bodies, as in CXC2's streams. Start speed tuned until 2,700 km/s within 5 per cent at 721 kpc. Halo n = 1, R = 0.5 Mpc, b = 0 and 300 kpc, tau = 0.25, 0.5, 1, 2, 4 Gyr and none. Score and lines as on the page.
Fragile check: finer mesh and more bodies at T_B and the tau below. Fewer bodies than 1,000,000 if time asks for it; said in the words.

## Known answers
1. No loss: side F like HEQ4B's kind M (j = 0) and off the law at j = 0.35 (HEQ4: 0 of 12); side B near 2.7 and 4.7.
2. Two equal streams through each other: exp(-t/tau) within 1 per cent, momentum kept, for both programs' loss.
3. A single stream that spreads turns round when it did without loss, within 0.5 per cent.
4. tau = 0.02 on side B must not pass.

## Word
By the page's section 5. Then `BLIND_WORDS.md` and its sha256; only then the lane folder is opened.

## Changed before the voting runs
The line fit first used 5 per cent in radius. Then the spreading ball turned round up to 2.3 per cent late near its edge, where the speed profile has a kink. With 1 per cent it is right to 0.01 per cent. So 1 per cent votes. (A plain mean over 5 per cent makes the ball turn 5 per cent late.) Two trial runs at 1e10 with tau 1 and 2 were seen before; the choice moves the pull by under 0.005 dex there.
