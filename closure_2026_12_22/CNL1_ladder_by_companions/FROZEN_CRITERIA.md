# CNL1 FROZEN CRITERIA: at equal star mass, does the pull of a galaxy grow with its company, and is it paid for by ordinary matter?

2026-12-22. Written and committed alone, before any companion speed or X-ray photon was sorted by number of companions. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10) are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## Question
Form B's adopted rule 6 says: in every system slower than v* (668.5 / 807.9 km/s) the cold component inside the third caustic is the law's own halo. So from a lone galaxy up to a group, the pull may depend on the companions only through the ordinary matter they bring. Ordinary halos say something else: at equal star mass a galaxy with many companions sits in a heavier halo. We hold star mass fixed and climb a ladder of company.

## What is known already (nothing here is claimed as new)
- FLP1 (12-21): rule 6 misses X-ray groups at R2500 by 2.1 to 2.3 times; the flip in the law's speed lies about 250 to 425 km/s. GAP1 (12-21): no flip speed between galaxies and groups; the need climbs steadily; deciding datum: hot gas at 60 to 250 kpc.
- LDR1: need of lone red galaxies by star mass 4.2, 2.6, 3.0, 4.5, 6.7, 8.3 (canonical). LDR3: the loneliest red ones, need flat with size, CANNOT TELL. LGX1: gas 0.52 [0.09, 0.70] star masses for the loneliest, 1.21 [0.63, 1.41] with company.
- WFI4: companions' speeds are 0.915 to 0.957 of UniverseMachine's at equal star mass.
- New here: one sample, one method, equal star mass, sorted by company; gas measured round the same galaxies; the bias of the method known from planted worlds.

## Hosts
`_external_data/cnl1/hosts_all.npz`: DESI DR1 group catalogue (repaired copy), measured redshift, log star mass, no galaxy within 1000 kpc and 1500 km/s heavier than 0.15 dex below it (WFI7's rule). Redshift 0.03 to 0.17. **Class 2: log star mass 11.2 to 11.7 (main). Class 1: 10.9 to 11.2.** Class 0 (10.6 to 10.9) is left out: in the planted-law world fewer than half its companions are bound and the method reads 1.2 to 8 times too much.
**Rungs:** N = catalogue galaxies seen 30 to 300 kpc away, within 1000 km/s, at least 0.15 dex lighter, above the star mass where half the galaxies are brighter than r 19.5. Rungs 0, 1, 2, 3-4, 5-7, 8+.
**Kept promise to LDR3:** its hosts (samples A, B, C, D, E) are not looked at again. They are dropped everywhere, and rung 0 uses only galaxies too far for LDR3's rule (redshift above 0.16, or not seen 1.0 dex below the host), so dropping them does not tilt the colours.

## Speeds
Two arms, no galaxy in both.
- **Fresh (gives the words):** galaxies with a DESI redshift that are not in the group catalogue, fetched for LDR3, never read round hosts with company. The count N never includes them. Pairs, class 2: 165, 726, 577, 612, 316, 147; class 1: 774, 1,553, 814, 582, 192, 43.
- **Catalogue (second arm):** the counted companions themselves; the one whose speed is used is left out of the count. Pairs, class 2: 440, 2,543, 2,171, 2,549, 1,776, 1,044; class 1: 1,912, 4,313, 2,430, 2,012, 759, 241. Partly seen: LDR1 read many of them sorted by star mass, never by company.
Engine (`cnl1_need.py`): one likelihood for all pairs at 30 to 300 kpc within 1500 km/s. The width at each pair's distance is the law's (Jeans step for round orbits in all directions, companions' own number profile), over a flat floor with its own share in four rings. It gives the **need**: baryons in host star masses for which the law gives these speeds. All mass is put at the centre and no pull from outside is taken off, both in the law's favour. Errors from drawing hosts again (60 times), with 0.05 added.

## What a rung holds (host star masses)
- H, best: stars weighed inside galaxies under the law, 2.12 / 2.03 (class 2), 2.17 / 2.08 (class 1) (LDR1); 0.05; companions' stars, background taken off, x 1.3 for faint ones x 1.5 for their weight; 0.2 of light between galaxies; hot gas inside 250 kpc measured on the same hosts.
- G, the most it could hold: 1.25 x weighed stars + 0.05 + 2.56 x companions' stars + 0.6 + the 2-sigma upper end of the gas (hotter, cooler, or poor in metals, whichever allows most), and never less than 4.7, the best stocked real group in GAP1.
- **Hot gas** (`cnl1_gas.py`): eRASS1 tiles on disk, LGX1's programs unchanged, this lane's hosts by rung (class 2: 143, 472, 347, 272, 117, 39 near a tile). Temperature 0.6 m_p s^2 from the measured speed s. Photons at these hosts are read only after the speeds. Fewer than 12 hosts: the rung below is copied with twice its upper end.

## Two worlds, measured the same way (`cnl1_worlds.py`)
- **Ordinary halos:** UniverseMachine as it is, lone hosts and counts by the same rules at the sky's redshifts and depths.
- **The law planted:** same places; every bound companion moves as the law says on the matter its host holds; neighbours keep the box's motions; the host is pushed by its companions. Need found over held, class 2, fresh arm: near 1.1, 0.9, 0.95, 0.9, 0.9, 0.7. This ratio is taken off when it is above 1; below 1 it is not (in the law's favour) for word 1.

## Words, per footing, fresh arm
**Word 1, class 2.** A rung is SHORT if its need, less 2 errors, is above G. HELD if need less 2 errors is below H and need plus 2 errors below 2 G. Else OPEN. OPEN rungs known no better than 0.3 in ln do not count.
- SHORT ON EVERY RUNG; THE LAW STOPS BY k COMPANIONS (every rung from k on is short, at least two); THE LAW HOLDS TO THE GROUPS (no rung short, all but one HELD); else CANNOT TELL.
**Word 2, class 2.** Chi-square of the ladder against the law's (H x planted ratio, level free by 0.1) and against ordinary halos' (level 0.8, free by 0.3 in ln; 0.10 per rung). Difference of 9 or more: LAW'S LADDER or ORDINARY HALOS' LADDER if its own p is above 0.01, else NEITHER. Less: CANNOT TELL.
**Word 3, classes 1 and 2 together.** Slope b of ln need against ln held, in solar masses. The law asks 1, the simulated halos give about 2.0. CLIMBS FASTER THAN THE LAW if b - 1 is above 3 errors (error at least 0.12); KEEPS THE LAW'S SLOPE if within 2; else CANNOT TELL.
**FRAGILE** if the catalogue arm gives another word, or a counted row does.

**Meaning, fixed now.** THE LAW STOPS BY k: rule 6 as worded is wrong for systems at and above that rung. Reported with it: the law's speed there, (G H M a0)^1/4, as an upper end for the joint. Changing rule 6 is Carl's decision alone. THE LAW HOLDS TO THE GROUPS: rule 6 passes where FLP1 saw it miss, and FLP1 must be looked at again. No word here speaks about single lonely galaxies (LDR3) or clusters.

## Checks before reading
Engine against LDR1's own on LDR1's pairs: 6 of 6 bins agree. Counts shuffled between hosts: flat (chi-square 5.5 for 5). Practice skies with the real numbers of pairs: law planted, word 1 right in 19 of 20 fresh skies, word 3 in 18 and never the wrong word; ordinary halos, word 2 and word 3 right in 10 of 10, word 1 in 7 and CANNOT TELL in 3. No practice sky gave the opposite word. Planted gas on empty places came back inside its ends in at least 7 of 8 tries for 7 of 7 rungs, known to about 0.15 star masses (class 2) once there is any.

## Rows (words graded again)
Each host once; pairs 50 to 300 kpc; 30 to 200 kpc; within 1000 km/s; orbits leaning in, out (beta 0.3, -0.3); red hosts; blue hosts; redshift below, above 0.10; count to 90 per cent depth; two halves of the sky; no gas; gas at its upper end; form B's exact halo with the edge at the third caustic and the rest of its share beyond; class 1 alone for word 1. Rows with a rung under 60 pairs drop that rung. Reported without a word: baryons the reference layout would need; pairs moved by 6000 km/s.

## Second program
An agent that sees this page's question, hosts and data files but none of these programs or numbers writes its own, with its own estimator and its own use of the simulation, before either result is shown to it.

## Odds, said beforehand
THE LAW STOPS BY 1, 2 or 3-4 companions, with ORDINARY HALOS' LADDER: 80 per cent. NEITHER or CANNOT TELL: 15. The law to the groups: 5. The useful number is where it stops and how much is missing after the gas is counted.

Termination line: CNL1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
