# ASC1 result: the angular stiffness of the cold field holds up in a second, independent program on both footings (CONFIRMED, CONFIRMED); discs stay on the law (AGREE, KEPT); with the host's centre a small satellite loses its field (THE HOST'S CENTRE BREAKS THEM)

2 January 2027, 10:16 EST. Frozen page: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md) (commit ce76315040, alone, before any program). **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41, L\* and lambda = 1/8 are FITTED; footings never pooled. Not blind: every measurement here is public and seen.

## What was checked

The work in `codex_gravity/fable_jobs` (AMS1, AMS2) mends the Milky Way near the Sun by giving the cold field an energy cost for varying in angle about the body's centre, (lambda/8 pi G) sum_i |grad L_i psi|^2, with a pure number lambda = 1/8 and no length. It had been solved by one family of programs. This lane wrote a second one from the field equation alone ([asc1.py](asc1.py): finite volumes in radius and cos(theta), two fields so that no fourth difference is taken, Newton's method with the full Jacobian, its own sums of the ordinary matter, outer sphere at 3000 kpc against AMS's 4000).

## Words

| part | canonical | alt |
|---|---|---|
| 1. second program at AMS2's own points | **CONFIRMED** | **CONFIRMED** |
| 3 (i). the two programs on six discs | **AGREE** | **AGREE** |
| 3 (ii). six discs against the law | **KEPT** | **KEPT** |
| 4. a satellite with the host's centre | **THE HOST'S CENTRE BREAKS THEM** | not run |

Known answers K1 to K4 all hold; the sabotage bites both ways ([known](asc1_known.out), [finer grid](asc1_fine.out), [sabotage](asc1_sab.out)).

## Part 1: the six numbers ([output](asc1_points.out))

| | second program, canonical (a) | AMS2 | second program, alt (b) | AMS2 |
|---|---|---|---|---|
| speed at 8.122 kpc, km/s | 234.17 | 234.16 | 233.38 | 233.37 |
| at 20 kpc | 204.43 | 204.43 | 206.51 | 206.51 |
| at 50 kpc | 187.58 | 187.57 | 191.67 | 191.66 |
| K_z(1.1 kpc)/(2 pi G), Msun/pc^2 | 70.50 | 70.49 | 70.52 | 70.51 |
| Phi(400 pc) - Phi(0), km^2/s^2 | 291.66 | 291.63 | 290.92 | 290.89 |
| cold density at the Sun, Msun/pc^3 | 0.010444 | 0.010442 | 0.011432 | 0.011430 |

Largest difference 0.018 per cent (lines 0.5, 1, 1 and 3 per cent). The ordinary matter's own pull agrees to 0.004 per cent, so the two programs sum the same matter. On a grid of half the spacing the six numbers move by at most 0.014 per cent; with the outer sphere twice as far, not at all. The inner curve comes back too: 249.3 km/s at 5.27 kpc, where about 227 is measured. That miss is the model's, not the solver's.

**Sabotage.** With lambda = 0 the same program gives the action's own flattened field: Phi(400 pc) 369.9, K_z(1.1) 79.4, cold density 0.0436. With the sign of lambda turned there is no solution.

## Part 2: numbers the fit did not use (information)

At the Sun's radius, canonical point: K_z(0.5 kpc) 48.98 against Li & Widrow 2022's 48.8 +- 0.4 (+0.5 sigma); K_z(1.0) 67.58 against Bienayme 2014's 68.5 +- 1.0 (-0.9) and Guo 2020's 74.7 +- 1.4 (-5.1); K_z(0.35) 40.88 against Bienayme 2014's 44.2; **Phi(0.5 kpc) 417.2 against Li & Widrow 2021's 376.1 +- 4.6 (+8.9 sigma)**. The stiffness length (STF1B, by STC1's table) gives 438 to 458, 54.6 to 57.1 and 76 to 79 for the same three. By height, both points: [profile](asc1_profile.out).

## Part 3: six discs ([output](asc1_discs.out))

The two programs agree within 0.02 per cent at all 30 radii on each footing. Against the law's own pull: largest difference 0.034 dex (canonical) and 0.035 (alt), mean of absolute 0.013 and 0.014. The action's own solve without the term is farther from the law: largest 0.118 and 0.120, mean 0.029. A gas-rich dwarf at 4 to 5 star lengths sits 0.023 to 0.031 dex under the law with the term, so a disc's shape cannot pay what the 143 gas-rich ultra-diffuse galaxies need (0.15 to 0.19 dex or more).

## Part 4: a satellite ([output](asc1_sat.out))

A round body of 1e8 Msun and 2 kpc at 40 kpc on the Milky Way's axis, whole sphere, cells of 0.12 kpc at the body. With the host's centre as the centre of the term, the body's own pull at its scale radius is 1.05 to 1.07 times its ordinary pull; without the term it is 3.1 to 3.4 times. Ratio 0.325 (line 0.75). For the listed satellites the cold response is cut to a millionth to a ten-thousandth. With each body about its own centre a round satellite pays nothing (K1), and is as on record.

## What this lane adds beside the check

**The term is a stiffness length.** For a uniform b = 1 - mu, STF1B's closure gives the cold response b Phi_k/(1 - b + l^2 k^2); the angular term gives b Phi_l/(1 - b + lambda b l(l+1)) (K3 checks this to 0.4 per cent). They are the same function with l(r) = r sqrt(lambda (1 - mu)), acting across the radius only: 1.58 kpc at the Sun on canonical, 1.69 on alt, 0.2 kpc at 2 kpc, 5.4 at 20. At a fixed pull over a0 it goes as the body's MOND radius, so as sqrt(M_b), the scaling STF1B put in by hand and SQR1 could not derive.

## Limits

- lambda = 1/8 was chosen on these Milky Way measurements; the six numbers are inside 2 sigma at a point the search was steered to (four of six between 1.6 and 1.9), with the local stars 1.7 prior errors light. An ordinary halo also finds a joint point.
- At rest, isolated, axisymmetric. The second program takes AMS2's density of ordinary matter as given, so an error in the mass model would be shared.
- The term needs a centre. The host's centre breaks satellites; each body's own centre needs a rule for which body a piece of field belongs to (the one-edge lanes have one). Nothing here says what the term is in motion.
- Part 4 was run on canonical only. The estimate for the listed satellites uses round values of distance and size, not the lane lists.

ASC1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41, L\* and lambda FITTED; footings never pooled.

## Added 2 January 2027, 10:26 EST: a satellite stretched by the tide, about its own centre ([addendum 1](ADDENDUM_1.md), [output](asc1_stretch.out))

The lane that runs the satellites on their orbits pointed out that "zero in a round body" carries over only while a satellite stays round. So a stretched Plummer body of 1e6 Msun was solved about its own centre, with and without the term, alone and inside a host's pull of 0.31 a0 (as at 40 kpc from the Milky Way). W is the mass-weighted mean of x . grad(Phi), which sets the squared velocity dispersion.

| axis ratio | case | change of W with the term | in speed | word |
|---|---|---|---|---|
| 1.5 | alone | +0.0002 dex | +0.03 per cent | **IT KEEPS ITS PULL** |
| 1.5 | inside the host's pull | -0.0021 dex | -0.24 per cent | **IT KEEPS ITS PULL** |
| 3 | alone | +0.0012 dex | +0.14 per cent | **IT KEEPS ITS PULL** |
| 3 | inside the host's pull | -0.0160 dex | -1.82 per cent | **IT KEEPS ITS PULL** |

Line 0.04 dex. The pull at single places moves more (down to 0.82 of its value at twice the long scale on the axis for the ratio 3 body), but the dispersion is set by the whole body, where the round part of the response, which the term leaves alone, carries nearly all of it. Limits: at rest, axisymmetric, canonical; the host enters only as a uniform susceptibility; which centre a satellite's stars and broken pieces of field count about is not settled by this.
