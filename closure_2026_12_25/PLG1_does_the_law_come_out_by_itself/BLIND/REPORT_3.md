# PLG1, second program: placing SPARC's galaxies into halos

Information only; adopts nothing; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled. Everything not listed here is in `b_plg1_scale.out`.

## Doubts first
- **Section 2 of my REPORT_2 rests on the constant 0.284 and does not survive.** TNG's tie with the law came from the placing.
- I took `lms` to be SPARC's own scale because the task says so. I did not test it on galaxies common to both, nor that the 82 other discs' star masses are on it.
- Radio and optical discs differ by about 0.10 dex at the massive end. That is as large as some differences between halos.
- `lms` in the wide samples has its own scatter. If SPARC's is smaller, the massive ones belong up to about 0.15 dex higher still: worse for TNG, more climb for every simulated set.
- The most massive SPARC galaxies land at 11.37, above the light's range (11.2); there the light's line is carried on.
- Errors are from redrawing galaxies only; they hold no error of the placing, the light's line, tilt or distance.

## 1. One constant is wrong
`lms - lmd`, middle values (scatter 0.12 to 0.21 at given `lms`, 0.09 to 0.16 at given `lmd`):

| star mass | 9.63 | 9.88 | 10.13 | 10.38 | 10.63 | 10.88 | 11.13 |
|---|---|---|---|---|---|---|---|
| radio, at given `lms` | +0.34 | +0.29 | +0.19 | +0.06 | -0.02 | -0.05 | -0.07 |
| optical, at given `lms` | +0.39 | +0.34 | +0.26 | +0.16 | +0.09 | +0.08 | +0.10 |
| radio, at given `lmd` | +0.28 | +0.21 | +0.13 | +0.01 | -0.08 | -0.15 | -0.21 |
| optical, at given `lmd` | +0.34 | +0.27 | +0.20 | +0.12 | +0.07 | 0.00 | -0.08 |

0.284 fits near 10^9.9 to 10^10.1 only. **I use the relation at given `lms`,** the middle of radio and optical: SPARC is known and ordered by its own mass, and the question is the likeliest `lmd` for it. The relation at given `lmd` answers the opposite question; turned round, it ignores the scatter. SPARC's groups move up by 0.18, 0.26 and 0.27 dex.

## 2. SPARC's whole curves (60 galaxies, 1,609 points; law fitted: 1.16e-10, miss 0.1110)
| halos | relation: a0 | miss | less the law | constant: a0 | miss | less the law |
|---|---|---|---|---|---|---|
| light | 1.01e-10 | 0.114 | +0.003 +- 0.003 | 0.80e-10 | 0.125 | +0.014 +- 0.005 |
| **light, three times** | **1.17e-10** | **0.111** | **0.000 +- 0.003** | 0.94e-10 | 0.118 | +0.007 +- 0.003 |
| UniverseMachine | 1.03e-10 | 0.111 | 0.000 +- 0.004 | 0.71e-10 | 0.126 | +0.015 +- 0.006 |
| Simba | 1.06e-10 | 0.112 | +0.001 +- 0.005 | 0.71e-10 | 0.128 | +0.017 +- 0.007 |
| TNG100 | 2.11e-10 | 0.144 | +0.033 +- 0.011 | 1.43e-10 | 0.114 | +0.003 +- 0.005 |
| TNG300 | 2.00e-10 | 0.137 | +0.026 +- 0.010 | 1.32e-10 | 0.109 | -0.002 +- 0.005 |

a0 (1e-11) in three groups of 20 by star mass, with the relation: measured 9.5, 11.9, 13.6 (each +- 0.07 dex); light 9.2, 10.8, 10.5; three times 10.6, 12.4, 12.5; UniverseMachine 7.9, 9.5, 13.6; Simba 7.8, 9.4, 14.9; TNG100 17.4, 20.0, 25.8; TNG300 15.1, 19.4, 25.1. With the constant: light 7.9, 8.5, 7.9; three times 9.0, 9.7, 9.4; UniverseMachine 6.7, 6.7, 7.9; Simba 6.6, 6.6, 8.0; TNG100 12.9, 14.9, 15.1; TNG300 11.4, 13.1, 15.1.
With the radio or the optical relation alone, light (either) stays within 0.006 of the law and TNG stays worse by 0.015 to 0.046.

## 3. Last measured point (climb of log a0 per factor ten in ordinary mass)
| | SPARC, 60 | other discs, 82 | both, 142 | both: measured less this | both, constant: climb |
|---|---|---|---|---|---|
| **measured** | +0.06 +- 0.15 | -0.18 +- 0.18 | **+0.01 +- 0.09** | | |
| light | -0.04 | +0.14 | +0.06 +- 0.04 | -0.06 +- 0.10 | -0.09 |
| light, three times | +0.01 | +0.16 | +0.10 +- 0.03 | -0.09 +- 0.09 | -0.05 |
| UniverseMachine | +0.36 | +0.26 | +0.31 +- 0.03 | -0.30 +- 0.09 | +0.04 |
| Simba | +0.40 | +0.27 | +0.34 +- 0.05 | -0.33 +- 0.09 | +0.02 |
| TNG100 | +0.41 | +0.35 | +0.36 +- 0.05 | -0.35 +- 0.10 | +0.09 |
| TNG300 | +0.45 | +0.42 | +0.43 +- 0.03 | -0.42 +- 0.09 | +0.13 |

Middle a0 in four groups, both samples, 1e-11: measured 8.7, 8.4, 7.9, 8.9; light 7.4, 8.6, 9.5, 8.5; three times 8.6, 10.2, 11.3, 10.6; UniverseMachine 7.1, 8.1, 9.8, 13.2; Simba 7.0, 8.1, 9.6, 14.0; TNG100 12.2, 15.9, 20.2, 25.5; TNG300 10.8, 14.7, 20.2, 25.7.
Simulated halos miss by 3.4 to 4.8 errors with the relation, 2.4 to 4.1 with the optical one, at most 1.4 with the constant. Stars 0.1 dex up or down: 2.4 to 4.0. SPARC alone: 2.0 to 2.5.

## 4. The two sentences
**(a) Not supported.** It was made by the constant. With the relation, halos weighed by light miss by 0.114 and 0.111 against 0.111 for the law with a fitted a0: +0.003 +- 0.003 and 0.000 +- 0.003, with no number fitted to the curves. A tie, not a win.

**(b) Half right: say "simulated halos", not "ordinary halos".** Halos of all four simulations ask for a climb of +0.31 to +0.43 at the last point; measured +0.01 +- 0.09. Halos weighed by light ask for +0.06 to +0.10, within one error of measured. In the wide samples light's gap was larger (-0.35 +- 0.25 with the first light, 1.4 errors; -0.37 +- 0.16 with three times the light, 2.3), so light is not cleared there. And SPARC's whole curves do climb (+0.23 +- 0.15). The size of the simulated climb leans on the placing.
