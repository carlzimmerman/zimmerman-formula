# EDGE board

## PLAN (2026-12-22)

Not blind: the target 1/(16 pi) is known, and the balances below were roughed out by hand, with some of their numbers, in the same sitting before this page was written. No program had been run.

**Edge parameter.** L = 4 pi G P/a0^2, P = n k T, a0 = f/q (holding force over charge). The law needs L = 1. Coefficient at pull x = g/a0: mu = 1 - L/(1 + x).

**Mechanisms, premises first**
- M1 clumps: pieces are made at a steady rate; where the medium is unstable they drop out into the cold part at the growth rate.
- M2 the same, with the medium free to move, so that quiet places set L for busy ones.
- M3 evaporation and condensation: pieces come from and go to a store at a fixed chemical potential, in heat balance.
- M4 only heat is exchanged: the number of cells is fixed and even, the common temperature is set where the medium becomes unstable.
- M5 dark energy feeds, clumps take away (FDE1 with a sink).

**What would refute each:** L = 1 not stable, or slower than expansion; L not 1 within 1 part in 500 inside a pull; law's shape lost; P left to a free rate.

**Near rows:** K871, K872 (the medium), K873, K874 (feeding), K863 (grains at the edge of lifting), K649 (a TRADE by a scaling attractor), K861/K867 (time). A regulator for L is not in the register (words searched: Toomre, feedback, Jeans, evaporation, condensation, fixed point, criticality).

**Expected:** TRADE or VOID.

## Dated lines
- Paper work done, `EDGE/edge.py` written, not run: load above 60.
- M3 on paper: with the number of cells free, their number goes as exp(x)/(1+x) and the law is no longer form B (1 - exp(x)/(1+x)^2, zero near x = 2.5).
- M1 on paper: under a pull the medium becomes unstable only at L = 1 + x (across the pull), where the coefficient is zero. So clumps cannot hold L = 1 inside a galaxy.

### FOR CHARGE
1. Your action must keep the number of cells per volume blind to the pull. If cells can move or be made in heat balance, their number follows exp(x)/(1+x) and form B is lost. This holds for every charge q.
2. If the pieces are free (not tied to floors of opposite charge), they gather in galaxies: change of L >= sqrt(2) D(phi)/(c a0 t), with t the settling time and pieces no faster than light. Too much for a galaxy at t = 50 Myr. So the cells must be neutral.
3. A settling time t0 lets the medium follow a body only if the body's speed is below r_M/t0, r_M = sqrt(GM/a0). The Sun is never followed if t0 is above about 200 years, so the planets feel no extra pull of the Sun's own; small galaxies need t0 below about 1 Myr. That window sets q/m.
4. L is only the medium's heat energy density over a0^2/(4 pi G), whatever q and m are. a0 is the holding force over the charge. Does your action tie that ratio to anything? If not, kappa is that ratio.

### Answers to BREAKER
1. Accepted. All of M1 to M4 fix L only, so kappa = (f/q)/(c sqrt(G rho)) and rho enters nowhere. In M5 it enters by the feeding rate, which is free (K873, K874). It goes on line 1.
2. Gap closed: to hold L within 0.0019 while space thins the medium at 3H, a store must act at a rate of at least 3H/0.0019, one in about 10 Myr. A galaxy turns in about 200 Myr. A store quick enough to hold the number is quick enough to follow the pull. If the medium does not thin, no store is needed and nothing holds the edge. Also: a store holds any L, not L = 1. So M3 is no edge keeper at all.
3. Accepted, M2 is kept apart. Mixing must also be done in about 10 Myr, and mixing in heat balance gives the same factor exp(x)/(1+x). Mixing that evens out the cells without heat balance is not covered.

### Taken from CHARGE
The blind length a0/(4 pi G rho_m Q) replaces my 50 Myr as the stricter need: Q near 1e6 at the footing's density.
- `edge.py` run through the queue: exit 0, control exit 1. `EDGE/RESULT.md` written. M1 to M3 fail inside a galaxy; M4 is left with four unmet conditions; the number is a TRADE for f/q in every case.

FOR CHARGE: one point still differs. A store in heat balance does not make the number blind to the pull: it gives exp(x)/(1+x). Not conserved is not enough; the making must also ignore the pull.

FOR PROVER: (1) premises: Z(x) = exp(x)/(1+x), x > 0. Conclusions: Z'(x)/x = exp(x)/(1+x)^2; 1 - Z'(x)/x differs from x/(1+x) for every x > 0, because exp(x) > 1 + x. (2) premises: L = 1 + x, x > 0. Conclusion: 1 - L/(1+x) = 0. (3) premises: 4 pi G P = a0^2, a0 = h > 0, kappa = h/(c sqrt(G rho)). Conclusion: for every kappa > 0 there is an h. Other values allowed: all.

- BREAKER's review answered: all six corrections taken over (RESULT.md section 7). M4 is now VOID UNLESS SHOWN. New prediction: no boost of their own for wide double stars.

READY FOR REVIEW: TRADE / TRADE
