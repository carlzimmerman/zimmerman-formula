# NPL1 part B: red team of Widmark et al. 2021's phase-spiral potential at 400 pc

2027-01-01. Frozen page 8a15b2a3cc, section 6. Papers read from their arXiv PDFs (text extracted and searched); every
number below was checked in the text at the place given, except where marked "abstract only". Quoted, not re-derived.
Information only; adopts nothing; no gate word moves.

## The target

Widmark, Laporte, de Salas, Monari 2021 (2105.14030, A&A 653, A86), sec. 6, eqs. 29-30: joint fit of the seven samples
with abs(s) <= 3: Phi(400 pc) = 304.8 +- 4.0 (Sun at Z = 0 pc), 295.3 +- 3.7 (10 pc), 305.2 +- 3.9 (20 pc); mean 301.8,
sigma 6.0 = the statistical error combined with the 4.6 spread over the Sun's height. No other systematic is in the 6.0.
The spatial-cut sample (within 300 pc) gives 312.9 +- 11.2 (eq. 31).

Assumptions (their Paper I, sec. 2): (i) the vertical motion is one-dimensional and separable (a cylinder at the Sun);
(ii) the bulk is in a steady state in a fixed potential and the spiral is a first-order perturbation winding up in it;
(iii) no self-gravity of the perturbation; plus the selection function and the Sun's height.

## What later tests found (bias on the inferred vertical potential or column)

| test | paper (arXiv), place | what was tested | bias found |
|---|---|---|---|
| 1D self-gravitating simulations kicked by a satellite-like force | Widmark, Laporte & de Salas 2021, Paper I (2102.08955), abstract; sec. 4; app. C | the method itself, with self-gravity present in the mock but not in the model | Phi at 400-500 pc recovered to "a few percent (strictly less than 5 %)" (sec. 4) when the spiral is clear; 6 to 10 % at late times when the spiral is washed out (sign not given); a slight bias toward a STEEPER potential at larger heights (overestimate) |
| billion-particle 3D N-body host plus a merging satellite, 44 samples | Widmark, Hunt, Laporte & Monari 2022, Paper IV (2201.04637), abstract; sec. 5, 5.1, 5.2 | separability, static potential, a realistic time-varying disc, extinction masks, a shifted midplane | potential errors unbiased, standard deviation 7 % (Phi at 1 kpc, "no indication of any systematic bias"); at 800 pc about 8 % with a +2 % bias (too steep); extinction masks -0.5 +- 4.2 %; midplane shifted 50 pc -0.4 +- 1.7 %, 100 pc -1.1 +- 6.0 %. Caveat: no cold gas, best height there about 1 kpc, not 400 pc |
| breathing mode and phase spiral as biases of a Jeans potential | Widmark & Naik 2024 (2401.04571), app. A.1, A.2 | time-varying structure | breathing mode: "a few percent" on Phi(400) - Phi(0), either sign; the phase spiral: less than one percent |
| the same team on distant cells (no radial velocities) | Widmark, Laporte, Monari 2022, Paper III (2111.13707), abstract; sec. 3.3 | parallax, warp, radial-velocity assignment | "estimated sum of potential systematic biases" of order 10-20 % (distant, proper-motion-only samples; not the local sample with radial velocities) |
| a model-independent phase-snail variant, test-particle mock | Guo, Li, Shen, Mao, Liu 2024 (2310.10225), sec. II.2, V.4 | binning by guiding radius, self-gravity | about -5 % (underestimate) without their radius correction; after it, random error below 5 %; self-gravity: potential traced is "neither" the old nor the current one, no number |
| self-gravity in phase mixing | Asano & Antoja 2025 (2510.11801), abstract only | self-gravity | delays phase mixing by about 0.3 Gyr (bias on the spiral's age); no number on the potential |
| equilibrium Jeans in an N-body disc hit by a dwarf | Haines et al. 2019 (1903.00607), sec. 5, Fig. 4 | disequilibrium (for Jeans, not the spiral) | in underdense regions Jeans overestimates the column by up to a factor 1.5; average regions split north/south around the truth |
| equilibrium Jeans in interacting simulations | Donlon, Chakrabarti & D'Onghia 2026 (2606.31042), sec. V.A | disequilibrium (Jeans) | local dark density overestimated, median +51 % (sd 36 %) in underdense regions; K_z overestimated above 300 pc there |
| breathing modes and Jeans | Banik, Widrow & Dodelson 2017 (1608.03338), abstract only | disequilibrium (Jeans) | K_z at 1.1 kpc wrong by 10 % or more, either sign |
| axisymmetry and flat curve in Jeans | Sivertsson et al. 2022 (2201.01822), abstract; discussion where they compare with Haines | non-axisymmetric wobbling disc (Jeans) | column errors up to a factor about 1.5 near 2 kpc (they compare with Haines's factor 1.5) |

## Plain estimate

- For the phase-spiral potential near 400 pc, the documented SYSTEMATIC bias is 0 to +2 % (toward too steep, i.e. the
  measurement reads HIGH), and the documented per-sample scatter is 5 to 8 % (up to 10 % for a washed-out spiral). No
  test found the method reading LOW by more than about 5 % (Guo's variant before its correction). Self-gravity of the
  spiral and a potential that changes while the spiral winds are flagged by several groups but have not been put in
  numbers for the potential.
- A plausible bias of Widmark+2021's 301.8 is therefore about +-10 % (about +-30 km^2/s^2) at the outside, with the one
  signed result pointing the other way. Widmark+2021 average seven samples, so scatter per sample shrinks in the mean;
  10 % is generous.
- For equilibrium Jeans and distribution-function methods near the plane (Li & Widrow, Bienayme), documented biases are
  larger (factor up to 1.5) but almost all in the direction of OVERestimating the pull in underdense regions, which
  makes those values upper-side suspicious, not lower-side. Bias in the helpful direction documented for this class:
  about 10 % (Banik et al., either sign).
- R2 uses s = 10 % (phase spiral) and s = 50 % (DF/Jeans, the factor 1.5, symmetric as the page says); R2s uses 10 % for
  both (only biases documented in the direction that would help ODF1). Neither can turn the word.

## Would a bias of that size rescue ODF1?

ODF1's smallest Phi(0.4) over the 25 counts is 376.1 (canonical) and 397.7 (alt), 25 % and 32 % above 301.8. For n < 3
with Widmark's own 6.0, the true value would have to be at least 358 (canonical) or 380 (alt): the method would have to
read 16 % or 21 % low, about eight to ten times the largest documented systematic and opposite to its sign. What a
10 % systematic added to the error does to the count-by-count word is printed in RESULT.md (R2, R3).
