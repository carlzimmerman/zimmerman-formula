# NWT12R blind notes: the mass scale of LIP1's lenses

Written and committed before NWT12's RESULT, DEPARTURES, scripts or outputs were opened. I had been told its headline by
the brief (offset 0.067 dex; ratio 1.12 / 1.11; SEVERAL NEEDED), so I am blind to the method, not to the answer.
Footings never pooled. kappa = 1/2, 5.41 and L* FITTED. Information only; adopts nothing.

## 1. What the masses are
- LIP1 uses `LOGMSTAR` of the DESI DR1 BGS group catalogue. It equals the FastSpecFit value galaxy by galaxy (3,026 matches,
  median difference +0.001). FastSpecFit: Chabrier stars, Legacy Survey photometry plus spectrum, stated for **h = 1**
  (REFCHK1 C3). Nobody in LIP1 converted it; the nominal conversion to h = 0.7 is +0.310 dex.
- The +0.095 dex of CENTRAL is EMR1's measurement of GAMA GKV minus (KiDS LePhare + 0.15). It corrects KiDS masses. It says
  nothing about DESI masses. LIP1 (lines 71, 97) applied it to DESI masses: **a transfer error**.

## 2. Measured offsets (blind_scale.py; medians, 1 arcsec, on LIP1's own 265,669 lenses)
| dex | all | DESI quiescent | star-forming |
|---|---|---|---|
| GAMA GKV minus DESI (4,860; same redshift to 0.003) | **-0.010 +- 0.003** | +0.017 | -0.048 |
| KiDS + 0.15, moved to the spectroscopic distance, minus DESI (18,243) | -0.158 +- 0.002 | -0.112 | -0.206 |

Both depend on mass (GAMA +0.13 at log M* 9.5, -0.02 at 10.9, -0.14 at 11.6) with scatter 0.17 to 0.19 per galaxy. The two
routes disagree by 0.05: through KiDS plus EMR1's 0.095 the shift is -0.063. EMR1's 0.095 was for other galaxies (z > 0.1, KiDS mass
10.2 to 11.2). The direct GAMA match needs no such chain and no photometric redshift, so I prefer it. Scale error I would carry: 0.05 dex.

## 3. Which target scale
- **GAMA scale + 0.15 for early types (preferred).** That is what CENTRAL is by definition, and the scale on which form B is
  graded against KiDS. Shift: **-0.010 +- 0.05, early +0.15**, in place of +0.095.
- SPARC scale: a record note (LENSING_RAR_FIRSTLOOK, line 34) says the SPARC stellar model gives KiDS masses x 1.0 (late) and x 1.4
  (early). Through my KiDS offsets: -0.206 star-forming, +0.034 quiescent. The logically purest target, but second-hand.
- FastSpecFit's own h = 0.7 scale (+0.310): not defensible as a target, it sits 0.3 dex above GAMA. Shown as the outer edge.
- The early-type +0.15 is an assumption about the stars (bracket 0.10 to 0.24), not a catalogue offset, so it may be kept if the base is a
  Chabrier scale. DESI QUIESCENT is stricter than EMR1's u - r > 2 (52 % against 62 % of the same lenses).

## 4. LIP1's own code with only the shift changed (blind_ratio.py): data / form B, 0.5 to 1.1 Mpc
| shift | canonical | word | alt | word |
|---|---|---|---|---|
| as LIP1 ran it (reproduced) | 1.004 +- 0.089 | SPLIT | 0.994 +- 0.088 | SPLIT |
| **GAMA + early 0.15** | **1.206 +- 0.107** | SPLIT | **1.196 +- 0.106** | SPLIT |
| same, by type | 1.185 +- 0.105 | SPLIT | 1.175 +- 0.104 | SPLIT |
| same, by DESI mass | 1.270 +- 0.113 | SPLIT | 1.260 +- 0.112 | SPLIT |
| same, gas held fixed | 1.222 +- 0.109 | SPLIT | 1.212 +- 0.108 | SPLIT |
| through KiDS (-0.063), early 0.15 | 1.324 +- 0.118 | FAILS | 1.314 +- 0.117 | FAILS |
| SPARC scale, second-hand | 1.516 +- 0.135 | FAILS | 1.505 +- 0.134 | SPLIT |
| same, discs at form B's own M/L | 1.458 +- 0.130 | FAILS | 1.467 +- 0.130 | SPLIT |
| GAMA, no early shift | 1.454 +- 0.129 | FAILS | 1.443 +- 0.128 | SPLIT |
| DESI column + 0.310 | 0.830 +- 0.074 | FAILS | 0.821 +- 0.073 | FAILS |

**Blind answer.** 1.21 +- 0.11 canonical, 1.20 +- 0.11 alt, with a mass-scale range of about 1.17 to 1.32. The "1.00" is
not a measurement of agreement; it rests on 0.1 dex of mass that was put in by mistake. LIP1's word stays SPLIT at the preferred scale,
but the reason changes: chi-square of the absolute form now fails (p 1.4e-5 / 7e-4) and 0.15 to 0.25 Mpc is 36 % / 30 % high (+4.5 / +3.9 sigma);
the shape form improves (p 0.18 / 0.54), still failing at 0.28 to 0.45 Mpc.

blind_pop.npz (11 MB) is not committed; blind_scale.py writes it.
