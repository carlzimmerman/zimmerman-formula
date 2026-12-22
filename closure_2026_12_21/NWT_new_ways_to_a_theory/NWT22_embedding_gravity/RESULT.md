# FAILS AT test 2 (its own motion), on both footings, for one bulk time: the added matter can be cold dust on average, but its short ripples grow without limit. With several bulk times: NOT EVALUABLE.

Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10:
no a0 enters, so the words agree). Criteria `CANDIDATES.md` (5d42c8268a, alone, not blind). UNREVIEWED.

## In plain words

Think of our universe as a sheet lying in a larger flat space, like paper in a room. If the sheet's shape is what nature varies, there are more
possible universes than Einstein's, and the extra ones look as if invisible matter had been added. That is what a cold component needs, and
nobody has to invent a particle. If the sheet is as smooth and even as the universe, the added part thins out too slowly to be cold matter. If the sheet is finely crumpled, it
thins out correctly. But then a small ripple in the crumples feeds itself, and the shorter the ripple the faster it grows, with no shortest one. Such a
theory cannot say what happens next. The cure would be a larger space with several directions of time. There we found
crumples that hold still for an instant, but slight motion of the crumples spoils them; we did not follow them in time.

## Words (the same on both footings)

| member | word | what carries it |
|---|---|---|
| E1 symmetric surface, five dimensions | FAILS AT test 1 | density falls as a^-2 (radiation era) and a^-5/2 (matter era), not a^-3 |
| E2 crumpled surface, one bulk time, ten dimensions (rescue of E1) | passes test 1 with a FREE START; **FAILS AT test 2** | growth on 200 of 200 sampled backgrounds |
| E3 several bulk times (rescue of E2) | NOT EVALUABLE | stable for an instant, on chosen crumples |

## Test 1: can it be cold dust?

The field equations are G = K (T + tau), D_m tau^mn = 0, tau^mn b_mn = 0 (b: how the surface bends in the flat space).
- **Exact dust is impossible while the expansion slows down.** With one bulk time, Gauss's equation gives R_mn u^m u^n <= 0 for exact dust,
  but matter attracts (Lean `dust_needs_repulsion`). The even part of tau is then always a tension (Lean `pressure_negative`), with a floor set by the bending
  (`pressure_floor`). For a round crumple of size l in the matter era w = -(H l / 2c)^2.
- So it is nearly dust if the surface is crumpled finely: the record's forest line, 13 km/s (DCS1 R2), needs l below about 84 kpc at z = 3.
- **Amount: FREE START.** The density times a^3 is a free function of place. Nothing in the theory gives 5.41.

## Test 2: how it moves

For a ripple of wave number k along n, with g = (growth rate / k c)^2,
  (g - beta)^2 = eps (g + beta),   eps = (4 pi G rho_tau / c^2) l_n^2 > 0,   beta = -(pressure along n)/(energy).
No positive density gives two waves without growth, whatever beta is (Lean `slow_pair_unstable`). For a round crumple with 84 per cent of the matter in tau the rate is
1.38 k l H: 14 e-folds at k l = 10, and 1,378 at k l = 1000, each time the universe grows by a factor e. Ordinary dust has about one. The squared sound speed is negative and there
is no shortest ripple, so given starts have no lawful future. The formula is the small-l limit with the crumples at rest (b_0i = 0). The twelve
frequencies of the full equations agree with it to 0.1 per cent at H l = 0.002, and grow also with moving crumples and tides (sampled, not proved).
The published claim of stability (arXiv 2009.06950) is that slow matter stays slow; it does not test ripples shorter than the crumples.

## The rescue: more bulk times

- **All six normals time-like, crumples at rest:** no growth needs the embedding part to be at most 1/6 of all matter (Lean `share_at_most_sixth`). The cold share needs 0.844. It fails.
- **Three time-like, three space-like normals** (six space and four time directions): a chosen crumple is stable in all sampled directions at the needed share, if it is at rest.
  With crumples moving at b_0i = 0.1 H one random draw in twelve is stable, from 0.3 H none. The surface's own equations drive b_0i up to roughly 80 H in a Hubble time for this
  crumple. That is an order of magnitude, and real motion is not a random draw, so this points to a fail without proving one.
- **Missing calculation:** the evolution of such a surface, with every point stable at all times.

## Tests 3 to 5: remarks only, not graded

- The action holds no constant besides G and c, so no a0. The only acceleration is c^2/l from the start values; a0 would need l = 31 Gpc (canonical) or 25.7 Gpc (alt), against the 84 kpc above.
- A static halo exists in the literature (arXiv 2210.13272), but its profile is put in through one free function of radius. The law is not derived.
- Nothing found keeps the cold part out of a disc. Planets and lensing were not computed.

## Inputs counted

No free function and no new constant in the action. In the start values: the embedding density and the crumple, both free functions of place. E3 adds the number of bulk times.

## Not done

E3 in time; one bulk time with two to five normals; a proof of test 2 for moving crumples; averaging over crumples; a cutoff on short ripples, which would be a new
ingredient; tests 3 to 5.

## Checks

`nwt22.py` exit 0, all controls pass (two were repaired after the first run, DEPARTURES D1). `nwt22_MUTATE_times.out` exit 1: handed a resting round crumple
with six time-like normals and a share of 0.10, E2's word becomes STABLE (40 of 40), so the test can say yes. The breaker first planned (sign of tau flipped,
`nwt22_MUTATE_tau.out`) exits 1 but leaves E2's word at FAILS (DEPARTURES D2).
`NWT22.lean` exit 0, 8 theorems, standard axioms; `NWT22_TWIN.lean` exit 1, 8 of 8 fail. `compile.sh` repeats both.
Sources: arXiv 1106.5212 (E1's first integral), 2009.06950, 2210.13272.
