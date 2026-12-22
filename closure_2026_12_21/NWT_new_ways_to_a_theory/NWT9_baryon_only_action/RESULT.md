# NWT9 RESULT: FAILS AT H8 (growth of gas at forest scales), canonical and alt

An action was written that meets all six gates of the frozen list on paper: a law that reads baryons only, a cold component that pulls and
bends light in the ordinary way, one metric for baryons and light. It fails on a check added here: it makes gas clump too fast in the young
universe. **The line that decides the word was added after the listed growth lines had passed (DEPARTURES D2).** Under `CANDIDATES.md` as
written the word would have been ACTION FOUND, unreviewed.

2026-12-21. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled.
Galaxies, lensing stacks and clusters were not graded here (NWT7).

## In plain words

Can gravity's extra pull listen to ordinary matter alone and ignore cold dark energy? Yes, but only at a price that no theory with an action
can avoid: if the cold component does not cause the extra pull, it cannot feel it either. Stars and the cold component then fall
differently, by a factor of about two in the outer Milky Way. We wrote such a theory. It is stable at rest, light bends as it should, and
planets are safe. But the extra pull also acts on the thin gas between young galaxies. That gas would be about 1.5 times as clumpy as in
the standard picture two billion years after the Big Bang. Making the extra pull short-ranged enough to stop this also takes it away
around galaxies.

## 1. The price, proved for any action

If the static energy W[rho_b, rho_c] exists and baryons feel Newton(rho_b + rho_c) + Law(rho_b), then the cold component feels Newton of the
baryons plus something that does not depend on them, never the law (Lean `cold_feels_newton`). If both feel the same potential, there is no law
(`equal_fall_no_law`). This holds for any number of fields, local or not. So **one metric for everything plus a baryon-only law has no
action**, and the baryon-only reading always means unequal fall.

## 2. The action (C2 with one repair)

S = (1/16 pi G) Int sqrt(-g) { R - 2 Lambda - lambda K^2 + 4 A.D eta - 2|D eta|^2 - 4 D eta.D phi + 2 W_Q(|D F phi|) - xi K^2 eta^2 }
+ S[baryons, light, neutrinos; g] + S_cold[g_c], with g_c = g + (1 - exp(-2 eta)) n n

The cold component runs on the clock's lapse times exp(-eta). Static equations (sympy, exact):
- lap phi = 4 pi G rho_b: the law's source is baryons only.
- lap eta = div((nu - 1) grad phi): the law's extra pull.
- Phi = Psi = Newton(everything) + eta: this moves baryons and bends light.
- The cold component feels Phi - eta = Newton(everything).

Without a cold component it is exactly SHO30's action for SHO25's model A.

**New ingredients.** One premise: the cold component sits on its own lapse. One number: xi. Carried from model A: lambda, l_lo, l_hi, X_c and the
chosen 1 kpc. W_Q is solved backwards from the law, so the law is an input. The premise is **not** "the law knows baryon number".

**What "baryons only" means here.** Everything on g feeds the law through its gravitating energy: binding energy, light, neutrinos,
antimatter (same sign as matter). All of these fall alike, exactly. Only the cold component is left out.

## 3. Gates

| gate | canonical | alt | basis |
|---|---|---|---|
| S static | meets | meets | exact; with cold put back on g the source is total mass again (MUTATE) |
| H1 ghost | none | none | Lean `no_ghost`, for lambda k^2 > 8 pi G rho (in units c = 1), static background, linear, uniform field, xi term left out |
| H2 gradient | none at rest | same | clock wave omega^2 = lambda k^2/(W(2 + 3 lambda)); 4000 random cases |
| H3 lensing | Psi = Phi | same | exact in the static weak field |
| H4 planets | 0.902 of the line | 0.988 | carried from SHO25; alt has a 1 per cent margin |
| H5 wave speed | c | c | only the trace K enters |
| H6 preferred frame | alpha1 -3e-11, alpha2 4e-12 | same | carried from SHO30 |
| H7 expanding universe | **none as first written**; repaired by xi | same | below |
| H8 growth, listed lines (k 0.05, 0.2) | 1.8 of 2 per cent | 1.8 | law part 0.4 plus lambda's own 1.4 at lambda 9.2e-4, xi at its galaxy limit |
| H8 growth of gas, k = 3 per Mpc, z = 3 | **1.51 times standard: FAILS** | **1.57: FAILS** | line 1.05, own choice, PROVISIONAL |
| H8 laboratory | 0 | 0 | exact |
| H8 streams | extra pull / cold pull 1.0 to 2.3 at 20 to 100 kpc | 1.1 to 2.5 | OPEN, flagged |

**H7.** A uniform eta only rescales the cold density, so its equation reads rho_c = 0: no universe with cold in it (`no_background`). The
term -xi K^2 eta^2 repairs it, with eta = Omega_c/(3 xi) at first order. Positivity asks xi > 4 Omega_c^2/(9 lambda), about 40 at lambda 8.1e-3
and 340 at 9.2e-4.

**H8, the clash.** xi also limits the law's reach.

| | canonical | alt |
|---|---|---|
| law right to 10 per cent around 1e11 Msun out to 0.3 Mpc | xi <= 1.1e6 | 1.0e6 |
| the same out to 0.1 Mpc | 3.1e7 | 2.8e7 |
| the same out to 1 Mpc | 2.9e4 | 2.7e4 |
| listed growth line, k = 0.2 | xi >= 2.0e5 | 2.0e5 |
| gas at k = 3, z = 3, within 5 per cent | xi >= 2.8e7 | 2.8e7 |
| gas at k = 10, pressure ignored | 3.1e8 | 3.2e8 |

At k = 3 the gap is a factor 26 / 28 if the law must reach 0.3 Mpc. It closes if the law need only reach 0.1 Mpc; then k = 10 still misses by
10 / 11. So the fail depends on how far out the law is needed and on the forest line. It is a fail of this member, not of the class.

## 4. More trouble found by attacking it

- **Fast bodies.** Growth leaves only lambda 9.2e-4 to 1.3e-3. Cluster members at 3000 km/s want 8.1e-3, so they lose the law.
- **Resonance.** Baryons or cold moving at the clock's own wave speed (6700 km/s at W = 1, 2100 at W = 10, lambda 1e-3) make short waves grow
  roughly as k^(1/3) or faster. Health is shown only for slower motion.
- **Streams.** A satellite held together by cold matter would shed its stars unevenly. Whether real satellites conflict depends on how much
  cold they hold; no stream was run.

## 5. The others

| candidate | word | why |
|---|---|---|
| C1, coupling to baryon number | FAILS H3 | light carries no baryon number, so the extra pull bends no light. Unscreened it also misses MICROSCOPE: 1.1e-14 / 1.3e-14 against 7.0e-15 |
| C3, gravity's own term on the cold side | FAILS H5 | light 1.8e7 / 2.0e7 s behind gravitational waves from the Milky Way alone, allowed 1.7 s (DEC1 agrees) |
| C4, BIMOND type | FAILS S | the law reads rho_b - rho_c |

Rescues of C2: (a) the xi term, used above. (b) A floor on eta's stiffness: growth needs at least 3.1, which caps the extra pull at 0.32 of Newton's.
(c) A stiffness raised by K^2: the clock makes K = 3H inside galaxies too (to 1.4 per cent at lambda 8.1e-3), so it cannot tell galaxy from web.

## 6. Not done

CMB peaks (the law's share of the pull at recombination is 1 to 3 per cent without xi and under 0.01 with it); the xi term inside the wave
analysis (only its mixing form was checked); non-linear stability; strong coupling; the screen's key on curved fields (open since SHO30); a stream
simulation; a real forest comparison (linear growth only, no gas pressure). The rows H4 and H6 were not recomputed.

## Checks

`nwt9.py` -> `nwt9.out`, exit 0 (this set of three failed checks is the reported one). `MUTATE`: cold back on g, word becomes FAILS AT S, exit 1.
`NWT9.lean` exit 0, no sorry, standard axioms. `NWT9_MUTATE.lean`: all 5 altered statements fail, exit 1. Growth control 2.397 against 2.397.
Expected before any number: FAILS AT H8 0.65. UNREVIEWED.
