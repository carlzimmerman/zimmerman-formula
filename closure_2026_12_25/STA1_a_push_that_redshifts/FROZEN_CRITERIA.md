# STA1 frozen criteria: is the action stable if the push's potential redshifts as energy does?

2026-12-25, on Carl's request to look for a stable action. Committed alone, before any program of this lane. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), never pooled. Cold dark energy, never a particle. No data are read.

## 1. Why

In [RFM3](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/FROZEN_CRITERIA.md)'s action a galaxy at rest does not stay at rest: push and clock together have one extra motion, and it grows ([EWG1](../../closure_2026_12_24/EWG1_extra_wave_around_a_galaxy/RESULT.md)); it does not stop at any size ([RSG1](../RSG1_do_the_ripples_stop/RESULT.md), [LCC7](../LCC7_ripples_of_any_size/RESULT.md)). One known term steadies it at the price of a new number and a wave everywhere, with little room ([CCT1](../../closure_2026_12_24/CCT1_can_one_term_steady_the_action/RESULT.md)).

**Where the illness sits.** The push's own equation there reads div(N P) = N rho: the clock's rate N stands in it. If N changes in a ripple, the flux P must change to make up for it, the field energy N W(P) falls below what it was, and the clock's motion counts negative. In the theory of electricity it is not so: there div P = rho, without N, because the potential itself redshifts.

## 2. The candidate

RFM3's action, all terms, with one change. a_m = n^k D_k n_m is the clock's acceleration, D_m ln N on a slice.

    P^m D_m y    becomes   P^m (D_m y + y a_m)
    Q^m D_m kap  becomes   Q^m (D_m kap + kap a_m)

**No new field and no new number.** On the slices D_m y + y a_m = D_m(N y)/N. It is also n^k (d_k A_m - d_m A_k) for A_m = y n_m: the electric part of a potential that points along the clock. Its magnetic part is zero on the slices. lam stays between 0 and 0.001.

## 3. What I found by hand before writing this page

**Not blind.** With Y = N y:

1. The flux obeys div P = rho_calm - its mean, without N. The push's slope is s = D Y/N. The clock's rate stands in the field energy once, N W(P), and nowhere else.
2. **Any size, charge held still, short ripples:** the energy above rest is Int [W(P) + lam theta^2/(16 pi G)], where P is fixed by div P = rho and curl(N W'(P)) = 0. W is convex, so rest is its strict minimum. The clock's motion counts positive, because the least of Int N W(P) under div P = rho is a concave function of N.
3. **Small ripples:** one extra motion, with (P flux, s slope, K = dP/ds, k_e and k_a the parts of the wave number along and across the flux, k^2 = k_e^2 + k_a^2)

        omega^2 = (k_e^2 + (P/(s K)) k_a^2) (1 + lam k^4/(8 pi G P s k_a^2)),

   and positive energy. Exactly along the flux, and in a round ripple of a round galaxy, there is none.
4. **Plane ripples of any size** (even slope b of Y across, flux Q along, p the flux across): p_t = (k/b)(N^2 theta')', theta_t = N'', k = lam/(8 pi G), N = b/s_a(p). That is RSG1's pair with the sign turned round, its control case.
5. The law at rest, the even universe, small ripples of it and gravity waves do not notice: with y = 0 and P = 0 the new terms are of third order.

## 4. Claims and checks

- **S1, the law.** Static, round, all fields varied: g_N = g^2/(a0 + g) - eps g for f = 1, out to g = 0.08 a0; ordinary cold matter for f = 0. Difference from RFM3 below 1e-5. By computer algebra, and in numbers on galaxies of 1e10, 1e11 and 3e11 Msun.
- **S2, nothing else changes.** By computer algebra: on an even universe at y = kap = 0 the second-order action is RFM3's, term by term, so RFM3's C4, C5, C6, C8 hold as they stand. The count with the push off is that of ordinary gravity.
- **S3, every direction, full action** (all ten parts of the metric, clock, push, calm, free and ordinary matter; EWG1's program with the push's part changed). The gate G8's own 72 patches (pulls 0.0805 to 100 a0, 0, 45, 80 degrees, 10 and 1 kpc, both footings), and beside them angles of 1, 5 and 89 degrees, and 100 kpc; lam = 0.001, 1e-9 and 0. Wanted: no motion grows by e within 13.8 billion years except matter falling together under its own weight, which must agree with the slow limit; the extra motion rings with positive energy; formula 3 to 1 per cent at lam = 0.001.
- **S4, a whole galaxy.** Halos of [cct1_halo.py](../../closure_2026_12_24/CCT1_can_one_term_steady_the_action/cct1_halo.py) (1e10, 1e11, 3e11, 1e12 Msun; z = 0, 2, 5, 10; both footings), ripples l = 0 to 3: signs of the motion form and of the store form of the clock's ripple, and the slowest period for 1e11 Msun today. Wanted: both forms nowhere negative; no motion at l = 0.
- **S5, any size.** Plane ripples on rings of 8, 16, 24 and 48 cells, pulls 0.3, 1, 10 a0, 45 and 80 degrees, both footings: 1 per cent smooth and 200 rough starts of 0.1 per cent per setting run for 20 periods of the slowest ripple. Wanted: none ends, the energy above rest is kept to 1e-6 of itself, no ripple grows beyond the size its energy allows. Printed without a vote: 10, 30 and 60 per cent, and which of them end.
- **S6, slow motions** (matter moving, pull and push answering). The slow equations differ from RFM3's by y a_m against D_m y only: wanted below 1e-5 on the galaxies of S1. Then what holds for RFM3 holds here: nothing grows for l = 0 to 3 ([CCT1B](../../closure_2026_12_24/CCT1B_second_way/REPORT.md), section 3). And the energy of a small ripple of everything together is the sum of the slow one and the clock's one, checked by computer algebra on a patch.
- **S7, sizes.** The weight of the push's energy and its stream against the cold charge's own, and theta's unevenness for bodies moving at 300 to 3000 km/s, at lam = 0.001: below 1e-4 where RFM3's C7 asks for it.
- **S8, the books.** A meeting that keeps the sum of m and of p_m + m (f y + kap) n_m is allowed as in RFM3, and the calm charge need not be kept: shown by hand from the freedom of coordinates, and in numbers as RFM3's C9 (c).

**Known answers, else no word:** the same programs with RFM3's own push give EWG1's numbers: 36 of 36 patches grow on each footing; -1.8113e-10 per s^2 at 0.3 a0, 10 kpc, 45 degrees; the slowest round ripple of 1e11 Msun 1.35 / 1.34 years; l = 1 and 2 at 1.83 and 4.91 per year on canonical; RFM3's plane ripples end.

**Sabotage, each must be seen:** lam = -0.001 (short ripples must grow or have negative energy); the new term at half strength, P^m (D_m y + y a_m/2) (must be ill); the new term with the wrong sign (must be ill).

## 5. A second way

One agent on Opus gets the action of section 2 and the questions, not section 3, 4 or 7, and works by a way of its own. Agreement is asked on: the count; the signs of omega^2 and of the energy at lam = 0.001 and 0; omega^2 at three patches within 1 per cent; signs for l = 0 to 2 on the galaxy of 1e11 Msun; the law. If we disagree, the reason is found before any word is given.

## 6. Words, on each footing

- **A STABLE ACTION, FOR WHAT IS TESTED:** S1 to S8 pass, known answers and sabotages come out, both ways agree.
- **NOT STABLE:** a motion grows by e within 13.8 billion years that is not matter falling together as in the slow limit, or a ringing one has negative energy; or a ripple of S5's voting starts ends.
- **STABLE, BUT IT COSTS SOMETHING:** S3 to S5 pass and one of S1, S2, S6, S7, S8 fails. The claim is named.
- **CANNOT TELL:** a known answer is missed, or the ways disagree and the reason is not found.

**What a good word does not mean.** It is another action than the one on record. Whether it goes on record, and what gate G8 then says, is Carl's decision. **It repairs none of the three failures on record** (small satellites, the Milky Way, galaxies in clusters): those come from the slow equations, and these stay the same. It is no win over ordinary gravity, which is stable with no push at all.

**Not covered either way:** ripples of any size that bend, with matter moving at once; halos that merge; that the full equations always have a solution; where a large ripple brings the flux across to zero, the clock's rate has no bound, so very large ripples may still end; quantum corrections.

## 7. Expected, written now

S1 0.97, S2 0.95, S3 0.85, S4 0.9, S5 0.9, S6 0.9, S7 0.85, S8 0.9. The good word 0.7. Weakest: S3 at angles near zero and at lam = 0, where the extra motion's weight goes to nothing and small terms could decide.

The change makes the push half of an electric theory with a potential along a clock. Such pieces are known; a search of the literature is done before the result page is written.

Termination line: STA1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
