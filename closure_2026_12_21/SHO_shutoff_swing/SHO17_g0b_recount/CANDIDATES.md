# SHO17 candidates (each round is written before its numbers are computed)

Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. The dark component is cold dark energy, a field component.

## Fixed before round 1: what is compared, and the lines

- **Need**: C_law(R_3)/M_b at z = 0, log M_b 8, 9, 10, 10.7, 11.5, from the law g^2/(a0+g) = g_N and the record's R_3 (CSD1 shell files).
- **Amount**: cold mass inside the same R_3 at z = 0, over M_b. Also at the candidate's own third caustic when it has one.
- D = amount / need. **REACHED**: D >= 1 at all five masses. **TREND MATCHES**: max D / min D <= 1.26 (0.10 dex, CSD1's tolerance).
  **LEVEL MATCHES**: every D within 0.10 dex of 1. One mass alone is never counted as a match.
- Each candidate is one trial, both footings together.

Known by hand before this file (not blind): SHO6's numbers; 5.41/F_b with published F_b of about 0.05 at 1e8 and 0.4 at 11.5 gives
about 107 and 13.5 against needs of 28 and 7.2; for a cold component that feels only the law's pull of the baryons, speed and
time are the only scales, so its amount at a radius that scales as V t goes as M_b^(-1/4).

## Round 1: budget only (no dynamics)

| id | premise | amount |
|---|---|---|
| E1 | the region kept all its baryons | 5.41 |
| E2 | the region kept the published fraction F_b(M_b) (McGaugh et al. 2010, arXiv:0911.2700, Table 2); all its cold component inside R_3 | 5.41/F_b(M_b), an upper limit |
| E3 | one cosmic average: 7 % of baryons in galaxies (Shull, Smith & Danforth 2012, arXiv:1112.2706) for every mass; all inside R_3 | 5.41/0.07, an upper limit |

E2's F_b is not free of a halo assumption: the paper gets M500 from the rotation speed. It is used as a measured input and labelled.

## Round 2: arrival from the expansion, seed = the baryons only

Premise changed: "everything the region brought is inside R_3" is replaced by integrating shells from z = 10 to today.

| id | premise | pull on a cold shell |
|---|---|---|
| E4 | cold component falls as dust, Newton, own gravity counted by sorting shells | g_N(baryons) + own gravity |
| E5 | the clock's own shell equation in the law-dominated limit (the record's device, rebuilt) | g_N + y - a0 y/(a0 - y), y = the shell's own excess field |
| E6 | the cold component feels the law's full pull of the baryons; its own excess is not added (the law's field is counted once) | law field of M_b |

After round 2 (first run; the clock control failed because the reflection did not conserve energy, see DEPARTURES.md): E4 and E5 fall
short by 13 to 80 times. E6 gives D of about 0.69 to 0.83, spread below 1.26, so its trend matches; it does not reach 1. At its own
third passage radius D is about 0.89 to 0.97. This is a hit on the trend line and is attacked, not celebrated: checks V1 to V5 below
are not new candidates.

- V1 resolution, step, softening. V2 start redshift. V3 the same D at z = 0.3 and 2. V4 a0 multiplied by 4 (does D care?).
  V5 cold density halved at the same expansion (what sets the level?).

## Round 3: the seed is the measured spectrum, not only the baryons

Premise that killed E4 and E5: "the only seed is the baryon mass". Changed to: the region is an average one-sigma peak (nu = 1) of the
measured spectrum (A_s, n_s, densities from the record's CMB settings), smoothed on the mass the region needs to hold M_b at the
published F_b. nu = 1 is a choice; nu = 2 is printed beside it and not graded.

| id | premise |
|---|---|
| E7 | E4 (dust, Newton) with the spectrum's peak |
| E8 | E5 (the clock's own equation, law-dominated limit) with the spectrum's peak |
| E9 | E6 with its second premise changed: the law acts on baryons plus the cold excess. This counts the field twice, which the record forbids; run as an upper bracket |

After rounds 2 and 3: E6 at finer resolution keeps its trend on both footings but its level runs with the start redshift (own-radius D
0.94 / 1.18 / 1.35 for starts at z = 10 / 20 / 50), so the start is an input. E7 collects the peak's surroundings too: 516 M_b inside
R_3 at log M_b 8 where the region itself owned 132. E8 stays short by 9 to 20 times: with the clock's own equation the excess pushes
itself outward and only the baryons' Newtonian field binds.

## Round 4: one premise changed in each

| id | dead candidate, premise that killed it | changed to |
|---|---|---|
| E10 | E7, "the peak's surroundings fall in as well" | the region is closed at its own mass 5.41 M_b/F_b: beyond it the excess stays constant (no further fluctuation) |
| E11 | E6, "the baryon lump is there from a chosen start" | the lump appears when the one-sigma peak of its region has collapsed (linear density 1.686); before that the shells expand freely. If the peak has not collapsed by z = 0 the lump never appears; the mass is then listed as 0 |
| E12 | E6, "a chosen start" | the earliest start physics allows, decoupling at z = 1089, with the lump already complete (not realistic: baryons were smooth then) |

Second test for E6 and E12, written before it is computed: the cold mass that has turned round implies a retained fraction
F_b = 5.41 M_b / M_turned, to be compared with the published F_b at the five masses. It is not a new candidate.

Stop rule: after round 4 the lane stops unless a candidate meets REACHED or LEVEL and TREND with no chosen input.
