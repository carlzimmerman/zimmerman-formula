# VAP: **TRADE canonical / TRADE alt** for the number; the mechanism itself is ruled out as it stands. On paper, drops and their vapour keep a0 constant with no tuning. In the sky such drops would act like gas

2026-12-22. Route added by `../ADDENDUM_A1.md` before its program. Not blind. Reviewed: UPHELD WITH CORRECTIONS (`../ONE_VAP_REVIEW/REVIEW.md`), folded in. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled.

## The idea in plain words

Water in a closed pot: as long as some water is left, the steam above it has one pressure, however large the pot. Let the cold part of the universe be drops, and let their steam fill space. Its pressure sets a0 (a0^2 = 4 pi G P, MGE1's premise, granted here, not shown). Space grows, drops give off steam, and a0 stays put.

The picture hides a premise. Real water cools as it steams, and the pressure falls. The pressure is fixed for good only if the substance has no conserved number of particles, so that both phases meet at one temperature. Its drops are then full of heat.

## What works, on paper

- **It answers FDE1's open question** ("what turns cold matter into heat at just the right rate"), and FDE1's objection about empty regions: massless vapour crosses about a quarter of c/H, so it fills them.
- With P constant, energy plus pressure thins out exactly like cold matter (Lean `thins`). Next to a constant dark energy the expansion shows nothing.

## What breaks it

1. **Evaporation is too slow unless the drops are tiny, and tiny drops collide.**
   - A surface gives off at most a quarter of the vapour's energy density times c. To keep up with growing space, a drop's radius times density must be below (3/16) rho_c c/H = 0.0058 g/cm^2.
   - Two such drops hit each other with at least **16 H/(rho_c c) = 517 cm^2 per gram** (Lean `drops_collide`). The Bullet Cluster allows about 1.25 (68 per cent, https://arxiv.org/abs/0704.0261, abstract). The pressure drops out, so this holds for every kappa and on both footings.
   - It is a floor. At 517 the vapour is only half saturated; 90 per cent takes 4,600. Heavier vapour, threads, sheets and drops that glow from their whole volume do not help.
   - At the Sun's place a drop would be hit every 4.5 million years. Drops would merge or shatter. Either way the cold part would act like gas.
2. **Too much of the cold part has turned.** At kappa 1/2 the vapour is 21 per cent of the original cold part today on canonical, 30 per cent on alt. It does not clump, so the clumped mass that lensing sees is 18 and 26 per cent lower. A published fit to cold matter turning into light pieces allows about a tenth of that (https://arxiv.org/abs/2210.14339, parts read). It was not made for exactly this history; an own fit is needed.
3. **Drops that pass through each other** would be braked by the vapour at about the rate space grows (0.8 and 1.2 H0). That fails or nearly so.
4. **Kappa is not fixed.** Nothing in the premises fixes P (Lean `not_fixed`, trivial). If the dark energy were this substance's own bag constant, the drops would be too thin for halos by a factor of 3 million. To be cold matter back to redshift 100,000 they must be 1e15 times denser than the mean cold part today. So the dark energy has to be something else, and the tie to it, which was the question, is lost.

## The leftover version is excluded too

Larger drops, vapour far from saturated. That is plain decaying cold matter. To give today's pressure it needs a lifetime of 40 to 54 Gyr on canonical and 24 to 39 on alt at kappa 1/2. The first number holds the original cold part at its measured size (review), the second today's (`vap.py`). The published limit is above 246 Gyr (95 per cent, https://arxiv.org/abs/2205.05636, abstract).

## One loophole, named and not worked out

A small part of the cold matter in tiny drops, the rest in large lumps. The collision limit is for the whole, so a tenth may collide. But in a saturated vapour large drops grow at the cost of small ones, so something must keep making small ones, and point 2 still stands.

## Gates

| P0 | P1 | P2 | P3 | P4 | P5 | P6 | P7 |
|---|---|---|---|---|---|---|---|
| pass | **FAILS**: the dark energy is not in it | **FAILS** | **FAILS** | not met without MGE1's strong charge | **FAILS**: collisions | **FAILS** as far as worked out: point 2 | pass: 21 / 30 per cent of the cold part gone smooth |

`vap.py` exits 0; its control (pressure that falls as space grows) exits 1. `VAP.lean`: 3 theorems, standard axioms; it certifies the algebra, not the surface rule. Values of kappa tried: none beyond the fitted 1/2.
Withdrawn from the first version: "the record still allows the leftover version"; "17 and 23 per cent"; "growth up to 4 and 6 per cent"; "drops would run together"; "at least 30 million times the mean".
