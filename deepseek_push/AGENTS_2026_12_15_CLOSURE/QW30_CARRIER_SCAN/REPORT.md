# QW30_CARRIER_SCAN — REPORT

**Word: NO-ABSORBER / NO-ABSORBER** (canonical / alt), criteria `0f40c908b3`, committed alone first.

Compute-only scan over 18 candidate second arguments built from the DESI DR1 BGS catalogue
columns (same 9,855 kept groups, same pipeline). Question: is the satellite quiescent fraction
s_q the carrier, or a stand-in for another computable group property? **No candidate absorbs
s_q below |z| = 2.** K0 baseline reprint +0.0543 / 0.0037 / z +14.63 / n 9854 PASS; T1
planted-absorber twin bites (z(s_q) -0.93, z(f_sat) +20.36).

## Screen (full sample OLS, sorted by |t(s_q)|; canonical = alt to 4 decimals)

r ~ base + z(s_q) + z(g); base = QW27 Model E minus s_q.

| candidate g | t(s_q) | t(g) |
|---|---|---|
| **grsat** (weight-mean G_R of satellites) | **+7.17** | +13.35 |
| sqw (mass-weighted satellite quiescent fraction) | +11.33 | -0.21 |
| nsatq (quiescent satellite count) | +12.06 | -0.13 |
| fsat (satellite survivor fraction) | +13.89 | -5.47 |
| meansatm | +14.45 | +5.94 |
| c_q (central quiescence) | +14.51 | -4.15 |
| msatfrac | +14.53 | +8.79 |
| maxsatm | +14.85 | +4.02 |
| f12 (\|v_c\|/sigma) | +14.92 | +1.30 |
| z(s_q)^2 | +15.08 | +2.06 |
| 7 interactions z(s_q) x z(F10,F11,zc,lgr,cd,gap,gr) | +14.92 .. +15.24 | -1.95 .. +3.57 |
| f4 (all-survivor quiescent fraction) | +18.06 | -11.97 |

**Confirm (pixel jackknife, both footings identical):** grsat — z(s_q) **+7.19**, z(grsat)
**+13.41**, b(s_q) +0.0290 (was +0.0543), b(grsat) +0.1059 per SD. sqw — z(s_q) +10.62, z(g) -0.18.
nsatq — z(s_q) +11.91, z(g) -0.15.

**Alone** (r ~ base + z(g), no s_q): grsat t +18.85 (jackknife z +17.92), sqw +9.82 (+8.99),
msatfrac +9.59 (+9.52), nsatq +8.91, fsat -7.90, meansatm +7.23, f4 +6.71, c_q -5.71,
maxsatm +4.64. (s_q alone: +14.63.)

## Reading

- **No candidate absorbs s_q** (threshold |z| < 2): the field stays >= 7.2. s_q is not simply a
  relabelling of satellite mass fraction, mass-weighted quiescence, satellite counts, mean
  satellite mass, the central's quiescence, the velocity ratio, or any of the tested
  interactions.
- **The nearest competitor is the satellite mean colour gr_sat**: alone the strongest single
  predictor in the library (z +17.9, above s_q's 14.6); with both in the model s_q halves
  (+0.0543 -> +0.0290, z 7.2) but does not vanish. Colour and quiescence are overlapping but
  distinct carriers of the group state.
- **Interactions are all weak** (|t| <= 3.6): the s_q coefficient does not depend on the group's
  structure or neighbourhood (consistent with QW27).

Information only: adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
