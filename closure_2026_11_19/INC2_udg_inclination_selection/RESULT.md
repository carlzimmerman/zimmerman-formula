# INC2: can an inclination selection bias explain the HI-rich UDG low? CANNOT (FRAGILE toward PARTLY)

TEST lane (red team of HIW1's dismissal of the low-inclination escape). Adopts nothing, relabels nothing, no scorecard
change. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings never pooled. Criteria: FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt, 14:02 EST) before any residual.
Not blind. Run: `python3 inc2.py` (about 25 min, one process, < 1 GB), `python3 inc2.py --mutate`,
`python3 inc2_posthoc.py` (post-hoc, not in the criteria). Law side, HUD rows and the HI forward model are imported
unchanged from hiw1.py. Downloads (arXiv sources, 41 MB): `_external_data/inc2/` (Leisman 1703.05293, FRIDA I
2611.14635, Rong 1907.10079, Van Nest 2108.12985, Kado-Fong 2007.10349).

Geometry: V = W / (2 sin i), so Delta in g moves by -2 log10 sin i (the BTFR mass V^4 moves by -4 log10 sin i).

## Part 1: forward selection model

Triaxial bodies, isotropic views (4e5 per family), exact projected b/a and projected area S; both HUDS-B cuts
(<mu_r>_e >= 24, circularised r_e >= 1.5 kpc; Leisman used circular annuli) scale as S, so the face-on weight is S^beta,
times ALFALFA's W50^-3/4. beta from the HUDs' own selection margins:

| source | beta | selected median i (T35) |
|---|---|---|
| beta_SB: exponential tail of <mu_r>_e above 24, k = 0.44 dex/mag (an upper bound) | 1.11 | 43.3 deg |
| beta_r: r_e tail above 1.5 kpc | 0.70 | 46.9 |
| beta_FRIDA: FRIDA I's own forward model (median 48 deg from the SB cut alone) | 1.04 | 43.9 |
| beta 0 (HIW1) | 0 | 54.0 |

Two independent routes agree on beta of about 1.1. The selected median i of 43 deg equals FRIDA I's forward-model
median and the median of FRIDA's measured HI inclinations (43 deg). The bias is real but moderate.

Corrected HUD class medians (dex in g, 95 %):

| chain | form B can. | form B alt | Newton | MOND 1.2e-10 |
|---|---|---|---|---|
| UDP1 (i 60) / HIW1 central | -0.698 / -0.647 | | +0.107 / +0.190 | / -0.699 |
| **INC2 central** (T35, beta_SB, b/a with sigma 0.15) | **-0.573 [-0.662, -0.422]** | -0.611 | +0.299 | -0.623 |
| population i (b/a ignored) | -0.503 [-0.606, -0.383] | -0.543 | +0.323 | -0.554 |
| thin O20 | -0.535 | -0.574 | +0.338 | -0.586 |
| most favourable corner (O20, beta 1.12, population) | -0.453 [-0.560, **-0.335**] | -0.493 | +0.361 | -0.505 |

**Word: CANNOT.** The central shift is +0.074 dex (< 0.10), and the favourable corner's upper end stays at -0.34.
**FRAGILE:** a thin disc (O20, shift +0.11) or ignoring b/a (+0.14) alone turns it into PARTLY. NO VERDICT and
EXPLAINS are never reached. In plain words, the selection bias recovers 0.07 to 0.19 dex of the 0.65 dex low.

Required beta: the median reaches 0 only at beta 6.5 (population; 5.9 x the measured upper bound; median i 24 deg)
or 12.4 (with b/a; median i 19 deg). That population predicts 78 % of b/a > 0.7 (with sigma_ba 0.15) against Durbala's
36 / 105 (binomial P 3e-21). It survives only if SDSS b/a are noise at the sigma_ba >= 0.5 level (post-hoc). Hu+2023's
re-measured 0.56 fits sigma_ba of about 0.35 (P 3e-5). HIW1's "b/a does not support it" holds, with a caveat: SDSS
b/a sits flatter than every model, even beta_SB (P 0.003), so it is biased, and the decisive argument is the
selection slope, not b/a.

## Part 2: empirical (HUDs, FRIDA)

- E1: the fixed-i residual against b/a has slope -0.23 [-0.61, +0.10] (Spearman -0.13, p 0.18). The required-beta
  hypothesis is not rejected (p 0.054). A b/a-informative beta_SB world predicts a strong slope [-1.70, -0.87] and is
  REJECTED: SDSS b/a carries little inclination information.
- E2: robust scatter 0.39 dex, inside both hypotheses' 99 % ranges (not rejected).
- E3: with per-galaxy b/a inclinations the residual rises with b/a (+0.68 [+0.28, +1.09], p 0.001), where the law
  predicts 0. The round SDSS shapes over-correct, the same message as E1.
- The roundest HUDs are not the worst. Fixed-i medians by b/a: < 0.5: -0.58 (n 23); 0.5-0.7: -0.80; > 0.7: -0.74.
  Post-hoc: the 23 HUDs that SDSS calls flat (b/a < 0.5) stay at -0.64 central (-0.33 even in the favourable corner).
  To close them, their b/a must be wrong.
- FRIDA (n 9): Spearman(Delta, i_HI) +0.50 (p 0.17). The low-i_HI galaxies are the lowest, which is Lelli's direction,
  but it is not significant. SDSS b/a calls AGC 121790 and 189096 face-on (b/a 0.98 and 0.99, i_opt about 10 deg)
  against i_HI of 37 and 43. If those were true their Delta would be +0.5 (HIGH). FRIDA I reports that its GTC optical
  inclinations agree with the HI ones for about half the sample (no numbers yet).

## Part 3: AGC 114905 (UDP1 resolved row, shifted by sin^2)

| i | form B | Newton | MOND |
|---|---|---|---|
| 32 (Mancera Pina+2022, HI) | -0.751 | +0.174 | -0.802 |
| 31 (Mancera Pina+2024, deep optical) | -0.727 | +0.199 | -0.777 |
| 15 (Lelli 2024 fit) | -0.129 | +0.796 | -0.180 |
| 10.8 (the MOND-required value per MP2022) | +0.152 | +1.077 | +0.101 |

For one object the low closes near i = 14 deg, which two independent measurements (HI 32, optical 31) exclude at
about 6 sigma. The 15 deg is a fit output, not a measurement. Sellwood & Sanders 2022 / Banik+2022 (about 12 deg) are
arguments, not inclination measurements (web summaries, PROVISIONAL).

## Reading

The red team of HIW1's dismissal partly lands. SDSS b/a is too noisy and biased to rule anything out on its own, and
an SB-selected sample really is tilted toward face-on (median about 43 deg, not 60). But the size of the tilt is set
by how steeply the HUD counts fall past the cut. Measured on the same 105 HUDs, and independently in FRIDA's forward
model, that gives beta of about 1.1, worth +0.07 to +0.19 dex. Erasing the low needs about 6x that slope (median i of
about 24 deg). Constant-a0 MOND sits about 0.05 below form B throughout. Newton goes HIGH (+0.30 central). The HUD low
stands at about -0.5 to -0.6 for form B after the best physical inclination correction.

## Checks

KC1 HIW1 central reproduced, -0.6461 vs -0.647 (PASS). KC2 the MC gives median i 59.96 deg, mean cos i 0.5000, and
the projected-area identity holds to 3e-14 (PASS). KC3 MUTATE nu = 1: form B = Newton to 1e-16 on the HUD rows (PASS).
numpy/BLAS prints spurious matmul RuntimeWarnings; all posteriors were checked finite.
Caveats: k is fit to the exponential tail on [24, 26.5], while the observed counts rise from 24 to 24.5 (scatter
across the cut), so k is approximate. One shared shape family per run. The stellar short axis is taken as the HI spin
axis. Literature numbers are from arXiv source (FRIDA I, Leisman, Rong) or web summaries (AGC 114905 debate,
Hu+2023), PROVISIONAL. Not blind.
