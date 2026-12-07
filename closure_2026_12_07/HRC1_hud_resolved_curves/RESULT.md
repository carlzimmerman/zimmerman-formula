# HRC1 RESULT (2026-12-07): resolved HI rotation speeds of gas-rich ultra-diffuse galaxies. Frozen word NOT EVALUABLE on both footings (tilt-safe n = 2). As information, every resolved row reads below the law, sits between the law and bare Newtonian baryons, and shows no detectable trend with tilt

TEST lane, not blind. Criteria: FROZEN_CRITERIA.md (2231d773e8), committed alone before any newly fetched rotation value
was read; DEPARTURES.md D-pre (131c7e37b5), committed alone before any read. Power statement (e323b2ba97) committed
before the outcome was computed. Run: `python3 -I -B hrc1.py [--power | --mutate]` (about 2 s, one process, < 200 MB).
Law, external-field average, FRIDA median gas shape and ring-code disc force are MIR1's (`mir1.py`, executed read-only
up to its evaluation section, the FRD1 grader pattern). Cold dark energy is a gravitating field component, never a particle.

## FRIDA

No FRIDA rotation-curve paper or table is public: an arXiv API search on 2026-12-07 02:40 UTC ("FRIDA" with
"ultra-diffuse" in the abstract; author search) lists only FRIDA I (2611.14635). FRD1's seal was not opened and not graded.

## Words (frozen lines)

| footing | tilt-safe (i >= 55, HI / kinematic) | word | controls (a) / (b) / (c) | tilt slope b (all 15 rows) | slope word |
|---|---|---|---|---|---|
| canonical | n 2, M -0.550, E 0.231 | **NOT EVALUABLE** (n < 5; controls a and b fail) | 0.000 FAIL / 0.000 FAIL / 0.999 PASS | +0.038 +- 0.718 | **NO TILT SLOPE DETECTED** |
| alt | n 2, M -0.583, E 0.254 | **NOT EVALUABLE** (n < 5; controls a and b fail) | 0.000 FAIL / 0.000 FAIL / 0.999 PASS | +0.038 +- 0.718 | **NO TILT SLOPE DETECTED** |

The 50 and 60 degree lines give the same two galaxies. The power statement (`hrc1_power.out`) predicted this subset word
from the input columns before the read. Mutation (nu = 1, Newton): the tilt-safe mean moves from -0.550 to +0.235, so by
more than 0.10 dex as the frozen rule requires; the run is not VOID.
Control sample (D-pre.1): **NOT EVALUABLE**, n_ctrl = 0. The LITTLE THINGS 3D-Barolo curves (Iorio+2017) were not
reachable in machine-readable form: the paper source has figures only, the programme page it names returned 404, and the
CDS pages were unavailable. SHIELD (McNichols+2016) tabulates PV-slice half-widths with optical tilts, which is not a 3D
fit, so it was not used. The record's matched SPARC control (CDT1: +0.005 / -0.03) stays the only control.

## Information (no word; dex in g; M = weighted mean, E = combined error including the mass-model, field and helium corners)

| set | n | M canonical | M alt | against bare Newtonian baryons |
|---|---|---|---|---|
| tilt-safe (i >= 55) | 2 | -0.550 +- 0.231 | -0.583 +- 0.254 | +0.235 +- 0.162 |
| all resolved rows | 15 | -0.550 +- 0.178 | -0.583 +- 0.206 | +0.231 +- 0.087 |
| without the ROT-ONLY row (AGC 748816) | 14 | -0.559 +- 0.177 | -0.593 +- 0.206 | +0.221 +- 0.086 |
| i >= 35 | 8 | -0.540 +- 0.190 | -0.574 +- 0.217 | +0.240 +- 0.111 |
| i < 35 | 7 | -0.627 +- 0.215 | -0.660 +- 0.240 | +0.160 +- 0.145 |
| without the two rows the paper flags unreliable | 13 | -0.555 +- 0.180 | -0.588 +- 0.209 | +0.226 +- 0.092 |

The lines applied to these information sets would read LOW STANDS, but the frozen word belongs only to the tilt-safe
subset. Tilt slope without the ROT-ONLY row: +0.33 +- 0.75 (NO TILT SLOPE DETECTED). AGC 242019 curve average over its
four outer rings: -0.475 / -0.509. On average the resolved galaxies sit between the law (-0.55) and bare Newtonian baryons
(+0.23), and nearer the baryons.

## Table (canonical / alt; full table in hrc1_table.csv)

| galaxy | source | i (how) | R_out kpc | V km/s | Delta can / alt | Delta_N | s_row | record |
|---|---|---|---|---|---|---|---|---|
| AGC 114905 | MP2020 | 33 (HI morph.) | 8.02 | 19 | -1.141 / -1.175 | -0.399 | 0.259 | galaxy in HIW1; source NEW |
| AGC 122966 | MP2020 | 34 | 10.80 | 37 | -0.599 / -0.631 | +0.209 | 0.174 | galaxy in HIW1; source NEW |
| AGC 219533 | MP2020 | 42 | 9.78 | 37 | -0.624 / -0.658 | +0.135 | 0.156 | galaxy in HIW1; source NEW |
| **AGC 248945** | MP2020 | **66** | 8.55 | 27 | **-0.792 / -0.825** | +0.001 | 0.106 | galaxy in HIW1; source NEW |
| AGC 334315 | MP2020 | 45 | 8.49 | 25 | -0.900 / -0.935 | -0.139 | 0.192 | galaxy in HIW1; source NEW |
| AGC 749290 | MP2020 | 39 | 8.47 | 26 | -0.874 / -0.908 | -0.119 | 0.223 | galaxy in HIW1; source NEW |
| **AGC 242019** | Shi+2021 | **70.2** (HI kin.) | 8.75 | 40.9 | **-0.458 / -0.491** | +0.324 | 0.065 | IN RECORD |
| UGC 8605 | Siljeg+2024 | 33 (-33 / +12) | 9.70 | 43.5 | -0.519 / -0.554 | +0.211 | 1.146 | NEW |
| UGC 8602 | Siljeg+2024 | 32 (-32 / +12) | 9.60 | 69.4 | -0.072 / -0.107 | +0.685 | 1.146 | NEW (paper: V unreliable) |
| AGC 239039 | Siljeg+2024 | 31 (optical) | 8.20 | 51.6 | -0.301 / -0.336 | +0.426 | 1.161 | NEW |
| SDSS J130830.62+543757.4 | Siljeg+2024 | 41 | 17.30 | 70.4 | -0.259 / -0.292 | +0.539 | 0.144 | NEW |
| AHC J220741.6+400853 | Siljeg+2024 | 43 | 17.10 | 87.9 | -0.119 / -0.153 | +0.637 | 0.240 | NEW |
| AHC J223902.0+383211 | Siljeg+2024 | 31 (-31 / +11) | 10.70 | 47.4 | -0.428 / -0.462 | +0.345 | 1.112 | NEW |
| AHC J221640.4+402424 | Siljeg+2024 | 36 | 8.50 | 57.0 | -0.202 / -0.237 | +0.547 | 0.385 | NEW (paper: V unreliable) |
| AGC 748816 | MALS group 2026 | 29 | 9.51 | 68 (ROT-ONLY) | -0.032 / -0.065 | +0.764 | 0.319 | NEW |

New to the record: 14 of the 15 rows come from a source the record had not graded. By galaxy, 8 are new (the seven
Siljeg+2024 UDGs and AGC 748816); AGC 242019 (Shi+2021) is the one row already in the record from the same source. Every
row is new in its Delta, because HIW1 used UDP1's point mass with Leisman masses and this lane uses the papers' masses.

## Two readings, at equal strength

**Law reading.** The class sits on the law and the measured speeds understate the circular speed. Only two galaxies have
a tilt above 55 degrees, so the tilt escape is closed for those two and open for the other thirteen. No galaxy has a
primary distance. The MP2020 speeds are flat-part values from discs a few beams across. Most Siljeg rows rest on two or
three rings with tilt errors down to zero degrees. On this reading, nothing in HRC1 is strong enough to place the class
off the law.

**Data reading.** The speeds are right and the law misses the class. Both tilt-safe galaxies read low, by -0.79 and
-0.46 dex (AGC 242019 is the best-measured row, s_row 0.065, with seven rings and a kinematic tilt of 70 degrees). None of
the 15 resolved rows reads above the law. The slope on tilt is flat (+0.04 +- 0.72), where the face-on artefact model
gives a slope that control (c) detects 99.9 % of the time. On average the galaxies sit nearer bare Newtonian baryons than
the law. On this reading, the low the record found in the 105 single-dish widths reappears in resolved data at about the
same size (-0.55 against -0.61 / -0.65).

The frozen lines do not choose between the readings. The tilt-safe subset is too small for the word, and the error per
row is large where the tilt is low.

## Limits

- n = 2 tilt-safe galaxies on every line (50, 55, 60). The MIR1 channel-map row AGC 191707 (i 73; MIR1: STILL FAILS LOW)
  is not a resolved curve and is not in the sample. Adding it would make n = 3, still below 5.
- Distances: no primary distance exists for any row (TRG1). They are Hubble-flow values (Siljeg: 15 % error; MP2020: +- 5 Mpc).
- Tilts: HI morphology for MP2020, Siljeg and MALS; kinematic for Shi; optical for AGC 239039. The asymmetric tilt
  errors were applied side by side, with a 3 degree floor. Where a paper's speed error already includes the tilt
  (MALS; plausibly MP2020), the tilt term counts twice. That is conservative, and it only lowers power.
- Mass model: the gas follows the FRIDA median shape scaled to an R_HI from the HI mass-size relation (no paper row gave
  R_HI), with M_HI x 1.33. Stars use the paper's R_d, or R_e / 1.678 (Siljeg, MALS), or 0.2 R_HI (Shi). The point-mass
  corner dominates E_s (0.16 / 0.19).
- Speeds: MP2020 V_circ is the paper's flat-part value (MP2022 / MP2024 give AGC 114905 only as text values, about 23
  and about 25 km/s, with no table, so the precedence rule fell back to MP2020's tabulated 19). Siljeg V_circ is the
  maximum over two to four rings. AGC 748816 is an outer-ring V_rot (ROT-ONLY), at 22.5 arcsec, inferred from the
  paper's ring spacing. Who measured what: MP2020 (VLA / WSRT, 3D Barolo), Shi+2021 (VLA, 3D Barolo), Siljeg+2024
  (Apertif, 3D Barolo), MALS 2026 (MeerKAT, 3D Barolo).
- Not used, by the frozen rules: Gault+2021 (velocity maps, no speeds); Kong+2022 (reuses MP / Shi curves);
  Adams+2026 MIGHTEE (speeds come from Ponomareva+2021, whose source has no per-galaxy table); Dudley+2025 KK176 and
  Siljeg+2026 (not labelled UDG); Mirashi+2026 (channel-map widths).

## Disclosures

- Not blind to HIW1's eight and MIR1's six printed values, or to the papers' headlines (listed in the criteria).
- Pre-freeze, I read the abstract of 2611.35656, including its headline about AGC 748816.
- Fetched beyond the criteria's list, inside the owner's scope: 2109.04992 (Ponomareva+2021, to look for the MIGHTEE
  speeds: none tabulated); 1611.03865 and 1609.05376 (D-pre.1 control sources).
- To learn the layouts, I read the tables after the criteria commit. No value was read before it.
- Inputs were transcribed by hand from the LaTeX tables into hrc1_inputs.csv. Siljeg's D error (15 %) and Shi's (5 %)
  come from their table notes.
- The criteria did not freeze how to treat asymmetric or one-sided errors. I used the mean of the two sides, or the one
  side given, and applied tilt errors side by side, before the outcome was computed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
