# MCC1 FROZEN CRITERIA: Monari's Gaia DR4 Cepheid curve on the sealed Milky Way rows

2026-12-21. Committed before any measurement file, score or script of this lane exists. Information only; adopts nothing;
no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt never pooled. Rule 6 stays ADOPTED.
Charter inherited from DR4LIT6 / DR4LIT7 (qualification Q1-Q6, values, caveats, scorer unedited); only the window moves:
arXiv:2612.31334 was submitted 2026-12-18 and announced 2026-12-21, after DR4LIT7's scan.

## 0. Not blind (disclosed)

The paper was read before this file: abstract, Table 1, Table 2, sections 4-6. From those numbers and CFG553's sealed
bands I worked out rough distances by hand for V(20 kpc): with the paper's external priors about 4.7 sigma above form B
(canonical), about 2.1 (alt), about 3.8 above the fitted NFW; with uniform priors about 2.8 / 0.6 / 2.0. No scorer was run.
The rules below are the scorers' own and are not to be revised toward any label.

## 1. Values (read twice: arXiv HTML v1 and the PDF text)

Table 2, "External priors" (the paper's reference fit, R0 = 8.076 +- 0.024 kpc, Table 1) and "Uniform priors" (R0 = 7.859 +- 0.047):

| quantity | external | uniform |
|---|---|---|
| v_c(8) | 230.9 +1.2 -1.0 | 226.0 +1.3 -1.1 |
| v_c(10.5) | 223.0 +1.3 -1.2 | 219.2 +1.5 -1.2 |
| v_c(13) | 231.0 +1.3 -1.1 | 226.9 +1.4 -1.2 |
| v_c(16) | 223.5 +1.5 -1.4 | 218.9 +1.7 -1.5 |
| v_c(19) | 216.5 +2.9 -3.0 | 213.4 +3.7 -3.6 |
| v_c(20) | 217.9 +2.8 -2.8 | 213.9 +3.2 -3.3 |
| v_c(22) | 222.5 +4.8 -5.1 | 215.7 +5.3 -5.6 |
| rise 10.5 to 13 | 8.0 +1.1 -1.1 | 7.7 +1.1 -1.0 |
| decline 13 to 19 | 14.6 +2.8 -2.9 | 13.5 +3.5 -3.4 |
| beta(13,19) | -0.172 +0.036 -0.034 | -0.162 +0.042 -0.043 |

v0 = v_c(R0): 230.8 +1.2 -1.0 (external), 226.1 +1.3 -1.1 (uniform), Table 1. Asymmetric errors are symmetrised by their mean.

Qualification: Q1 yes (1,893 Cepheids with DR4 astrometry and velocities), Q2 yes, Q3 yes, Q4 not needed (in-plane rows).
Q5: tracers reach 22 kpc, but only ten stars have median radii beyond 19 kpc and four beyond 20 kpc; V(20) qualifies with
that sentence printed beside it. The slope to 27.5 kpc does not qualify (no star there). Q6: no P5 row.

## 2. Scoring

`mwb1_score.py --score` and `lfl1_score.py --score`, both unedited, run from their own folders; self-test first.

- **Curve file (MWB1 section 2: "if an analysis gives a rotation curve, the scorer derives" the rows).** The seven Table 2
  radii, R0 as the paper's fit. PRIMARY = external priors. The uniform-prior file is scored separately.
- **Scalar file.** v0 as P2_Vc_R0 and v_c(20) as P2_V20, as DR4LIT7 did for Dillamore et al.
- **A row's label** is the primary label if the curve route and the scalar route give the same label; if they differ the row
  reads NOT DIAGNOSTIC (route dependent). If the uniform-prior label differs, that is said in the same line.
- **Vector and slope rows are INFORMATION here:** the seven values come from one spline posterior and their covariance is not
  published yet ("will be made available electronically at the CDS"); the scorer treats them as independent.
- **Systematic sensitivity (information):** the paper says its bands "do not include the full uncertainty in the streaming"
  fields and that bar and spiral arms change the curve by "less than 3 km/s over 5-19 kpc". sigma_sys = 0 is the primary
  (charter section 3); a second pair of files adds 3 km/s (norm_frac 3/225).

## 3. Shape rows (information, no word)

Form B's sealed RM-v curve (five s values, both footings) and the fitted NFW, at the paper's radii: endpoint slope 13-19,
rise 10.5-13, V(22); each against the paper's number in the paper's sigma. Every smooth curve is expected to miss the rise.

## 4. Mutations (each must bite)

M1 `MWB1_MUTATE=1 --selftest` exits 1. M2 a planted curve equal to form B's canonical RM-v at s = 1 reads d_F = 0 on V(20) and is
not excluded. M3 a planted V(20) 10 sigma above every band reads BOTH EXCLUDED. M4 `LFL1_MUTATE=1 --checks` exits 1.

## 5. Lean and words

Lean: the scalar label rule and the inequalities that decide V(20) and V_c(R0) on each footing, values as hypotheses, standard
axioms; a false twin must fail. Words: **MCC1-SCORED**, or **NOT EVALUABLE** if the scorer cannot run unedited.
