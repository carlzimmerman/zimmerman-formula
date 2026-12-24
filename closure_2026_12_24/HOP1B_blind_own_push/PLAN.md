# HOP1B: blind second program for HOP1. Plan, written before any run

2026-12-24. Written from [HOP1's frozen page](../HOP1_each_halo_its_own_push/FROZEN_CRITERIA.md) (be2582d02c) and the older pages and programs of GWP14, GWP14B's page, plan, result and stored galaxies, and SDR1. **Nothing else of HOP1 was opened.** The page itself prints its author's development numbers and expectations (section 8), so this program is not blind to those. Of GWP14B I read no program that makes galaxies.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

## Part A, galaxies

**Own program.** GWP14's program is five layers of replaced lines, hard to extend safely and slow. I write my own shell program (`hop1b_gal.c`) with GWP14's equations. Taken from the older libraries read-only: the growth histories and constants of `heq4_lib.py` (`delta_of`, edge, law, law's line), nothing else.

1. **Field.** Charge is laid on edges 5 per cent apart in radius with a smooth weight, and both forces are the exact slopes of one energy, so energy is kept as the step goes to zero. Forces use r^2 + (0.2 kpc)^2. The push is a0 E(D), D = G Q / (a0 r^2), Q the charge **with the galaxy's mark** inside r above the mean; threshold 0.08 rising with the expansion, eps 0.003 as in GWP14. Gravity takes all charge.
2. **The mean that is taken off** the marked charge is the share of the mean density that carried the mark at the start (1 - s).
3. **Strangers** are drawn shell by shell with odds s. The rest carries the galaxy's mark from the start; outside the edge the push is zero, so this is the same as taking the mark at the edge. A stranger that crosses the edge does not take the mark for nothing: it comes in inside a lump. It can go over only in a touch, where the push of its partner has a depth above zero.
4. **Meetings** in places 10 per cent wide in radius, borders shifted from pass to pass, every fourth step. Two shells that both still spread and never turned do not meet (GWP14B's choice; the page names its program as the source of part A).
5. **A touch:** first the loss of motion and the warmth (rule 3; equal depths: half each), then going over with the purses as they then are (rule 4). The depth is that before the pass; when the field has moved, half of the change of depth is charged to the purse of the one that went over (or broke), so that the books close.
6. **Unequal shells** (only the outermost): the light one is always changed, the heavy one with odds light/heavy; the partner's purse gives for the light one's charge only. Kept on the mean, exactly for equal shells.
7. **Free charge** (broken at 900 km/s) loses its mark for good and touches nothing slowly. A stranger that breaks has no push and so sets nothing free.
8. **Shells:** 8,000 of equal charge up to X times the ordinary matter, the same size on to 1.5 times that, then 300 heavier ones out to 5 times. "Twice the shells" doubles this.
9. **Reading:** GWP14's 40 radii from 2 kpc to R, and R/2 and R, 26 moments of the last 1 Gyr; line 0.10 dex.

## Part B, satellites

Host, list, orbits, latest arrivals and the body at rest from SDR1's `sdr1_orbits.py` and `sdr1_body.py`, read-only. Own simulation (`hop1b_sat.c`):

1. **Field:** SDR1 took it round. Mine keeps the first three orders about the middle of the satellite's charge (round, one-sided, oval), from the charge as it lies, for gravity (all charge, less the host's mean) and for the flux of the satellite's push (**charge of its own mark only**). The push follows the flux, a0 E(D) along D, with SDR1's eps of 0.05 inside satellites. The net pull of each on itself is taken off.
2. **Host's charge** feels the host's push: it stays at rest in the host. **A charge gone over** feels the host's push and no longer the satellite's. Satellite's own charge and the stars feel no push of the host.
3. **Depth of the host's push** on the orbit: the whole pull summed from there to the edge (in the settled host push equals pull). Depth of the satellite's own: summed outward from the charge, round part.
4. **A touch** of own charge with charge of the host's mark: all warmth goes to the one whose own push is the shallower there. If the own charge is inside its own push it goes over when its purse covers the difference. If it has no push where it is, it goes over at that touch, the host's charge paying what is missing.
5. Purse at the start 1.1 sqrt(G M_stars a0), a0 with body H's gift (body L: the theory's own).
6. 5,000 charges in the vote, 2,000 in rows f, g, i and 1,000 in row h, 1,500 stars.
7. NOT TOUCHED (never inside in 10 Gyr) counts as holding, as in SDR1.

## Known answers

As in section 6 of the page. On (a): the page's line is 0.01 dex at every read radius against GWP14B's galaxy. My program is a different one, so I hold it against GWP14B's stored galaxies at their 11 radii (histories 0 and 1, both footings). Where GWP14 and GWP14B themselves stand more than 0.01 apart, 0.02 is allowed; each such place is named. On (b): the ball holds some marked charge, else nothing can go over: 1e12 Msun of cold charge, half and nine tenths strangers.
