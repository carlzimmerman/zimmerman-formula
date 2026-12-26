# Written and committed before any program of this folder (25 December 2026)

**Question.** A medium that is only a state of rest (a clock) can carry the galaxy law without weighing enough for it ([weight](../weight/README.md)). But then structure grows about five times too much by z = 2. Is there a way around that?

**Why it fails, from the record.**
- A clock with no stiffness falls freely with matter on the cosmic web, so it feels no pull and the law is off there (FMC2). With stiffness lam it comes to rest and the law is on (SHO30, NWT3).
- SHO30 looked for a middle value: growth asks lam of 5.4e-6 or less, galaxies at 600 km/s ask 9.2e-4 or more. No common value, a factor of 170.
- Tried and closed: a switch on the *law* or on the *cold part's stiffness* that reads the expansion (TK1, TKS1, FLK1: ill, or matter hangs at turnaround); a key on the smoothed pull (SHO30, M4). A reach that shrinks into the past (NWT26) can be tuned to pass, with a power of 8 to 10 put in by hand.

## The way to be tested: a clock that goes soft while space is stretched

Not a switch on the law. The clock's own stiffness term lam K^2 (K = how fast its space stretches, 3H on the web) becomes a capped function that is stiff at rest and only *linear* for fast stretching:

    f(K) = 2 lam0 K1^2 [ sqrt(1 + (K/K1)^2) - 1 ]

It has the same character as the law's own energy: square at small, linear at large. **A term linear in K does nothing at all** (it is a total derivative), so on the expanding web the clock falls freely and the law stays off. Where a patch has stopped expanding, K goes to zero, the clock stiffens, comes to rest, and the law switches on. Two chosen numbers: lam0 and K1.

Equations, worked out by hand before this page (weak fields, slow motion; X the extra pull, A the acceleration the clock feels, v its flow): X = A a0/(a0 + A); div X is carried along by the flow, d_t(div X) + div(v div X) = (c^2/4) Lap f'(K); dv/dt = A - whole pull.

By hand, so not blind: small ripples on the web see lam = lam0/(1 + (3H/K1)^2)^1.5. Growth today at k = 0.2 per Mpc asks about 2e-7 or less. A galaxy moving at v needs f' of 4 v X/c^2, below the cap 2 lam0 K1. Both seem possible for K1 near 0.1 H0.

## Tests and lines (both footings)

| | test | passes if |
|---|---|---|
| R1 | known answers | constant lam: the greatest lam for 2 per cent growth at k = 0.05, z = 2 within 40 per cent of SHO30's 5.4e-6, and growth at lam 4e-3 to 0.04 within 15 per cent of its 4.4 to 5.8 / 4.9 to 6.5. Collapse program: lam0 = 0 gives free fall and no law |
| R2 | growth of matter | within 2 per cent of standard at z = 2 and today, k = 0.05 and 0.2 per Mpc (NWT26's line) |
| R3 | gas in the young universe | within 5 per cent at k = 3 per Mpc, z = 2.2, 3, 4.2 (NWT26's line) |
| R4 | a galaxy forms and gets its law: a round patch followed from z = 30, all matter pulling, 1e10 and 1e11 Msun of ordinary matter with 5.41 times that in cold dark energy | matter turns round at most 10 per cent later than with no law; the clock's shells never cross; at z = 0.2 the extra pull is 90 per cent or more of the law's at 30, 100 and 300 kpc (1 Mpc printed; WLS1 finds that the light of lone galaxies falls off beyond 300 kpc) |
| R5 | a galaxy in motion at 370 km/s keeps the law within 10 per cent at the places of SPARC discs and at 300 kpc | as said; 620 km/s printed |
| R6 | health | no growing ripple anywhere on the web or in a galaxy beyond ordinary clumping; the expansion changed by less than 1 per cent; gravity waves at the speed of light |

- **A WAY AROUND:** all six pass for the same lam0 (0.01 or less) and K1, with room of at least 3 in each. **NARROW:** all pass, with less room. **PARTLY:** R2 and R3 pass somewhere, but R4 or R5 fails there. **NO WAY:** otherwise.
- Sabotage: the same f with the cap taken off (constant lam0) must fail R2.
- Beside it, no vote: a cap of the law's own shape, f' = 2 lam0 K/(1 + |K|/K1).

**What a good word would not mean.** It would take away one failure of clock-carried laws, not make a theory. On record beside it: a galaxy has room for the law or for a full lump of cold dark energy, not for both (NWT28, DCS1), and this clock lets the lump gather. Planets are not touched either.

**Expected:** A WAY AROUND 0.35, NARROW 0.2, PARTLY 0.3, NO WAY 0.15.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
