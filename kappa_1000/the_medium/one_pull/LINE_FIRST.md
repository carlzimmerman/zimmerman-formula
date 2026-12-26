# Written and committed before any program of this folder (25 December 2026)

**Question.** The clock that goes soft while space is stretched ([growth](../growth/README.md)) leaves the growth of structure alone, because cold dark energy gathers as usual. But then a galaxy holds its cold share *and* the law, and spins almost twice too fast. Is there a way to have one pull there and not two?

**From the record.** A galaxy has room for one of the two (NWT28, DCS1). Tried: a cap on the cold part's density (NWT7), a speed above which the law is off (NWT27), a kick that throws the cold part out (NWT34, NWT35), a wall that keeps it out (form C, FMC1 to FMC6), turning it into the law's halo (ICF1, PRF1, CFT1), and "the stronger pull wins" as a rule by hand (NWT31, BRC). SYNTHESIS asks for a theory that gives the law where cold is scarce and never a second lump beside it.

## The way to be tested: the clock counts the cold part's pull as part of its own lean

In a resting galaxy the clock leans until its extra pull X costs as much as it gains: A = W'(X), with A the acceleration it feels and W the law's own energy. Now let the cost be that of the lean **and the cold part's pull g_c together**:

    W(|X|)  becomes  W(|X + q(K) g_c|),   q = 1/(1 + (K/K1)^4)

with K how fast space is stretched and K1 the same number as in the clock's stiffness. g_c is the slope of a second potential, tied to the cold part alone by Poisson's equation on each instant (two constraint fields, nothing new that moves).
- **At rest (q = 1):** X + g_c = the law's extra pull for A. So the *whole* extra pull is the law's on ordinary matter, however much cold dark energy is there. Where there is a lot, the clock leans less, or the other way.
- **On the stretching web (q near 0):** nothing is changed. Cold dark energy pulls and gathers as usual, the clock is soft, the law is off.
- What goes with it, by action and reaction: the cold part feels - (pull) + q A, so in a resting galaxy it feels nothing and drifts. Outside the resting zone the galaxy pulls with all its mass, as usual.

Equations by hand: P = X + q g_c, A = P/(1 - |P|/a0); clock: dv/dt = A - g_b - g_c - X; d(r^2 X)/dt along the flow = (c^2/4) r^2 d/dr [ f'(K) + (4/c^2) q'(K) A g_c ]; ordinary matter feels g_b + g_c + X; cold g_b + g_c + X - q A.

**Known beforehand, by hand:** the switch q bends the wrong way over a band of K, and the clock's own stiffness has to outweigh it: f'' + (4/c^2)[q'' A g_c + q'^2 g_c^2 W''] > 0. With X = 0 that allows a cold pull up to about 0.05 a0 where the patch turns round. A patch of 6e11 Msun has about 0.02, a big cluster about 0.1. So I expect it to hold for galaxies and to break for clusters. Also known: with the law on ordinary matter alone, clusters are too light by about two.

**Settings.** K1 = 0.1 H0, lam0 = 0.03 (three times inside the growth and motion lines of ../growth). This one votes. Beside it: 0.15 with 0.009, and 0.2 with 0.0037. The old top of 0.01 on lam0 is dropped, since a linear term does not touch the expansion.

## Lines (canonical and alt, never pooled)

| | test | passes if |
|---|---|---|
| D1 | known answers | with q = 0 the doubling comes back (pull at 100 kpc at least twice the law's on ordinary matter); the resting state gives the law on ordinary matter to 1 per cent for any cold share |
| D2 | one pull | a round patch from z = 30, 1e10 and 1e11 Msun of ordinary matter, cold share 5.41 times that, and 1e11 with 29 times (the counted lump): whole pull within 10 per cent of the law's on ordinary matter alone at 30, 100 and 300 kpc, averaged from z = 0.5 to 0 |
| D3 | it forms | ordinary matter turns round at most 10 per cent later than with no law; clock shells never cross; the patch does not hang |
| D4 | growth | matter within 2 per cent at z = 2 and today, k = 0.05 and 0.2 per Mpc; gas within 5 per cent at k = 3, z = 2.2, 3, 4.2 |
| D5 | health | the inequality above holds at every place and time of the D2 runs, and for patches up to 1e12 Msun of ordinary matter |
| D6 | motion | 370 km/s: the pull within 10 per cent with the cold part in place, at SPARC's places and 300 kpc |

- **A WAY:** all six for the voting setting. **PARTLY:** D2 passes and at most two others fail. **NO WAY:** otherwise.
- Sabotage: q = 1 always must fail D4.
- No vote: the pull left to a big cluster (1e15 Msun) against what it needs; the largest patch for which D5 holds; the edge of the resting zone.

**Expected:** A WAY 0.25, PARTLY 0.45, NO WAY 0.3.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
