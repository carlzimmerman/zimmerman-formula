# PLG1, second program: report

Written from the rules page, the departures page and `PAGE.md`; no number of the first program was seen. Information only; adopts nothing; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled. The conventions of LSP1's after-speed program (another lane) were read, because check (c) asks for that lane's numbers; LSP1's result page was seen on the way.

## Checks: all passed
(a) off by 0.000 dex. (b) line 11.75 + 1.3: -0.003 dex, scatter 0.13; a second line, 11.95 + 1.7: -0.006, scatter 0.09. (c) LSP1's convention +0.059 and +0.032; plain NFW curve +0.073 and +0.048. (d) SPARC 1.16e-10, 60 galaxies, 1,609 points. Sabotage: DOES NOT COME OUT. Lens formula against a direct integral: within 2e-5.

## Part A: CANNOT TELL, FRAGILE
Line: log M200 = 11.687 (+- 0.075) + 0.64 (+- 0.19) (log star mass - 10.4); chi-square 69 for 58.

| line | number | word |
|---|---|---|
| L1 | d = +0.089 +- 0.211 (patches 0.143, squeeze 0.095, stars 0.094, radio/DESI 0.059, concentration 0.051); a0 light 7.52e-11 (bare 6.04, squeezed 9.37), spin 6.13e-11 (radio 5.48, DESI 7.19) | neither: d is within 2 errors, but the error is above the 0.20 allowed |
| L2 | climb: light +0.264, spin -0.089; difference +0.353 +- 0.253 | pass (1.4 errors) |
| L3 | gas slope -0.090 +- 0.030 (+- 0.036 with GSH1's own error); measured -0.062 | pass |
| L4 | ratios 0.411 and 1.130 | pass |

kappa from light: 0.40 canonical, 0.33 alt, each +- 0.21 dex.

**The word hangs on 0.011 dex of error.** With an error of 0.20 or less it would be THE LAW COMES OUT BY ITSELF.

| row | word | d |
|---|---|---|
| KiDS alone | CANNOT TELL | +0.142 +- 0.285 |
| DECADE alone | CANNOT TELL | +0.039 +- 0.229 |
| rings 65 to 300 | CANNOT TELL | +0.038 +- 0.227 |
| rings 45 to 205 | CANNOT TELL | +0.166 +- 0.204 |
| **bare alone** | **IN PART** (second ratio of L4 1.288) | -0.006 +- 0.198 |
| **squeezed alone** | **THE LAW COMES OUT BY ITSELF** | +0.184 +- 0.181 |
| radio alone | CANNOT TELL | +0.011 +- 0.222 |
| DESI alone | CANNOT TELL | +0.179 +- 0.228 |
| DESI's lighter stars | CANNOT TELL (L2 neither, 2.1 errors) | +0.009 +- 0.219 |
| no straight line | CANNOT TELL | +0.063 +- 0.221 |
| concentration 0.1 up | CANNOT TELL | +0.196 +- 0.207 |
| concentration 0.1 down | CANNOT TELL | -0.012 +- 0.217 |

## Part B (spin on the same discs: 6.14e-11)

| universe | a0 | d | word | spread | B1 | a0 with the light's masses | d after | mended |
|---|---|---|---|---|---|---|---|---|
| UniverseMachine | 8.17e-11 | +0.124 | RIGHT HIGH | 0.038 | YES | 4.60e-11 | -0.125 +- 0.154 | no (not nearer, by 0.001) |
| Simba | 7.72e-11 | +0.100 | RIGHT HIGH | 0.038 | YES | 5.50e-11 | -0.048 +- 0.151 | yes |
| TNG100 | 1.52e-10 | +0.395 | NEAR HIGH | 0.043 | YES | 7.98e-11 | +0.114 +- 0.155 | yes |
| TNG300 | 1.39e-10 | +0.356 | NEAR HIGH | 0.042 | YES | 7.10e-11 | +0.063 +- 0.153 | yes |

**B2: ONE CAUSE**, 3 of 4.

Shown (d): stars as they come: UniverseMachine +0.107, Simba +0.210, TNG100 +0.422, TNG300 +0.513 (FAR, B1 NO). Simba all centrals +0.115; 30 kpc comoving +0.303. Larger half: TNG100 +0.338, TNG300 +0.322. TNG100 at z 0.19: +0.433.

## Decided here, before the reading
- Noise constant per survey from the patches' scatter in rings 2 to 6; the noise of the random points is not added.
- Own mass of a lens: middle `mb` of discs within 0.1 dex of the class's star mass, radio and DESI averaged in log.
- Star masses +- 0.1: `lms`, `mb` and the lens's own mass move together; `lmd`, a label, does not.
- Climb: plain least squares through six classes, x the middle `mb`; its radio/DESI error is half the difference of the two measured climbs.
- L3: the law at a0(light); its test error includes GSH1's 0.019. L4: best law by least squares in log pull, no offset.
- "No straight line": a step per class; outside 9.6 to 11.2 the line.
- Rows with bare or squeezed alone, or one kind of disc, drop the error term that no longer exists.
- Star-forming: star formation over star mass above 1e-11 per year. "As they come": simulated star mass = `lmd`, no 0.04.
- B2's error: patches, radio/DESI, star masses. Concentration and squeeze belong to each universe.

## What I think is wrong or unfair on the rules page
1. **L1's cap on the error decides the word, not the physics.** Dropping an error term by choosing one halo shape turns CANNOT TELL into COMES OUT although d gets worse (+0.184). Those two rows should not be read as evidence.
2. **The lines are easy to pass.** L1 allows a factor 2.6 either way. L2 passes with a climb of +0.26 against -0.09. L4's first ratio is low by construction: the forecast has no scatter in halo mass or shape, the measured pulls have that and their own errors.
3. **"The right a0" is not one number.** By the same law these discs read 6.1e-11 and SPARC 1.16e-10, 0.28 dex apart, more than L1's whole error. That gap is in no error. Against SPARC the light's a0 would be 0.19 dex low, and TNG would be RIGHT.
4. **Parts A and B treat the light's halo differently.** A lets all of it act at the disc; B only its dark share (5.41/6.41). With the dark share in A, a0(light) is 6.6e-11 and d +0.03. This is also part of why UniverseMachine falls below the spin in B2.
5. **B2 has little to mend in two universes:** UniverseMachine and Simba were within 2 errors before. "Nearer than before" is a coin's toss there. TNG carries the word.
6. **TNG300's table does not reach 9.26.** By number its lower end lies at 9.50 on DESI's scale; 12 per cent of part B's discs get halos that are too heavy. From 9.50 up: +0.394, after +0.110 +- 0.138, same words.
7. **35 per cent of the discs lie below the light's range** and rest on the line carried on. From 9.6 up: light 9.1e-11, spin 5.9e-11, d +0.18.

Items 4, 6 and 7 are side looks made after the reading (stage `after`); no vote.
