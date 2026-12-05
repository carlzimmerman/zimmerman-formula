# DR4TS3 result: the escape-speed edge with measured eccentricity laws

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.** kappa = 1/2 and
5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says the data confirm,
support, rule out, prove, favour or close anything. DR4TS2's data values had been seen. D_E was read off DR4TS2's files after
the fact. The eccentricity law comes from the same pairs' angles (DR4EC1). The words are about the model readings as built:
TP6 and BL with no companions; DR4TR1's companion populations with Newton.

Criteria alone b017deb89a; code 7748a71aa1 and fix 3b24d44304 (both before any sky was saved); code with checks 142d45bef8;
forecasts 58c05d58cf before the data run against the new skies; the data run, once, ca00f1f1e4. The numbers are in
`ts3_forecast.out` and `ts3_data.out`. No departures. No network.

## DR4EC1's law, and what it is

DR4EC1 fitted f(e) ~ e^alpha from the angle between separation and relative motion, on sample U only:
- close pool: alpha = 1.390 +- 0.058;
- wide pool: alpha = 1.371 +- 0.073.
No dependence on separation is resolved. Its own word is NO WORD (one twin failed, a fluke per its D1). Its errors are
statistical only.

The law is POST HOC and partly circular: it is measured on the same pairs whose excess it is used to read. Applying it to the
250-500 pc sample is an assumption.

Companions can distort it. An added random velocity makes directions more random and pulls the fitted wide-pool alpha toward
flat (its twin TC: -0.08 for 0.1 km/s per axis on half the pairs). Blending and photocentre motion also add noise to the
direction. So with companions present, the outer orbits could be more eccentric than measured. Its RUWE thirds read 1.50
(cleanest) against 1.32 (top RUWE) in the wide pool.

Laws used here:

| law | alpha |
|---|---|
| (a) thermal | 1 |
| (b) central | 1.371 |
| (c) low | 1.298 |
| (d) high | 1.444 |

## Checks

- **K0:** the thermal, central and flat orbit pools equal DR4NZ1's, DR4EC1's and DR4SX1's pools bit for bit (on 200,000 orbits).
- **KA0 (the thermal law reproduces DR4TS2):** passes.
  - All 376 thermal skies equal DR4TS2's saved skies bit for bit.
  - The thermal family means of E and K equal DR4TS2's forecast exactly.
  - The thermal data values E 1.5663 and K +0.0125 are reproduced to 0.
- **Gates (KA1-KA3, with BLc and K10 at 24 skies):** pass for E, K and D_E under the thermal, low and high laws.
  - Under the central law KA1 fails for E: the Newton skies read 1.4095 +- 0.0013 against sqrt 2. So E under the central law
    reads NO WORD (check failed).
  - KA3, which failed in DR4TS2 at 12 skies, passes under every law at 24 skies: BLc's halves agree to within 0.0015.
  - K10 passes KA2 under every law.
- **Twins TW-E and TW-D:** pass under every law (SD ratios 0.96-1.06).

## The table

Columns:
- **E:** combined over U and V with DR4TS2's fixed weights.
- **D_E:** E(U) - E(V).
- **Readings:** boost TP6c / TP6a / BLc / BLa against companions C. The HI and LO words are in `ts3_data.out`.

| law | statistic | data | readings: TP6c / TP6a / BLc / BLa; C | forecast separation vs C | words (TP6c / TP6a / BLc / BLa) |
|---|---|---|---|---|---|
| thermal | E | 1.5663 +- 0.0096 | 1.451 / 1.454 / 1.526 / 1.555; 1.520 | 11.7 / 11.2 / 0.9 / 5.8 | BETWEEN (outside both, beyond the companion side) / same / NO POWER / **AS A BOOST PREDICTS** |
| central | E | 1.5751 +- 0.0096 | 1.449 / 1.453 / 1.522 / 1.550; 1.523 | 10.7 / 10.2 / 0.1 / 3.8 | NO WORD (check failed) x 4 (rule alone: BETWEEN beyond the companion side / same / NO POWER / BETWEEN beyond the boost side) |
| low | E | 1.5779 +- 0.0096 | 1.450 / 1.460 / 1.526 / 1.555; 1.530 | 10.5 / 9.2 / 0.5 / 3.2 | BETWEEN (beyond the companion side) / same / NO POWER / BETWEEN (beyond the boost side) |
| high | E | 1.5812 +- 0.0097 | 1.452 / 1.457 / 1.527 / 1.558; 1.531 | 12.0 / 11.3 / 0.7 / 4.1 | BETWEEN (beyond the companion side) / same / NO POWER / BETWEEN (beyond the boost side) |
| thermal | K | +0.0125 +- 0.0067 | -0.003 / -0.007 / -0.010 / -0.009; -0.018 | 2.9 / 2.2 / 1.6 / 1.7 | BETWEEN (outside both, beyond the boost side) / NO POWER (data error) / NO POWER / NO POWER |
| central | K | -0.0089 +- 0.0066 | -0.003 / -0.003 / -0.008 / -0.009; -0.018 | 2.9 / 2.8 / 1.9 / 1.8 | BETWEEN (within 2 sigma of both) / same / NO POWER / NO POWER |
| low | K | -0.0031 +- 0.0066 | -0.003 / -0.002 / -0.006 / -0.009; -0.015 | 2.6 / 2.9 / 2.0 / 1.3 | NO POWER (data error) / BETWEEN (within 2 sigma of both) / NO POWER (data error) / NO POWER |
| high | K | -0.0122 +- 0.0065 | -0.004 / -0.004 / -0.007 / -0.007; -0.016 | 2.7 / 2.6 / 1.8 / 1.9 | NO POWER (data error) / same / NO POWER / NO POWER |
| thermal | D_E | -0.0617 +- 0.0197 | -0.007 / +0.006 / +0.013 / +0.012; -0.041 | 2.9 / 3.9 / 4.5 / 4.4 | NO POWER (data error) / **AS COMPANIONS PREDICT** x 3 |
| central | D_E | -0.0610 +- 0.0198 | +0.005 / +0.002 / +0.011 / +0.016; -0.050 | 3.7 / 3.5 / 4.1 / 4.5 | **AS COMPANIONS PREDICT** x 4 |
| low | D_E | -0.0573 +- 0.0200 | +0.004 / +0.006 / +0.014 / +0.012; -0.045 | 3.5 / 3.7 / 4.2 / 4.1 | **AS COMPANIONS PREDICT** x 4 |
| high | D_E | -0.0623 +- 0.0199 | -0.005 / -0.007 / +0.006 / +0.002; -0.047 | 2.5 / 2.4 / 3.1 / 2.9 | **AS COMPANIONS PREDICT** x 4 |

**Summary line (fixed in advance):**
- **E:** DEPENDS ON THE ECCENTRICITY LAW. Under the central law every word is NO WORD because a check failed. BLa reads AS A
  BOOST PREDICTS under thermal only, and BETWEEN (beyond the boost side) under the low and high laws.
- **K:** DEPENDS ON THE ECCENTRICITY LAW (TP6c, TP6a and BLc change between BETWEEN and NO POWER).
- **D_E:** DEPENDS ON THE ECCENTRICITY LAW, through TP6c only. TP6c reads NO POWER (data error) under thermal and AS COMPANIONS
  PREDICT under the three measured laws. Every other reading under every law reads AS COMPANIONS PREDICT.
- **Overall:** DEPENDS ON THE ECCENTRICITY LAW.
- 48 graded words in all. About 2 to 3 could cross a 2-sigma line by chance.

## In plain words

**The shape K.** The limit DR4TS2 named was real for K.
- Under thermal orbits the data's edge moved more than the median (K +0.0125), which no reading predicted.
- Under the measured laws the data's K is -0.003 to -0.012, inside the range the readings predict (boosts -0.002 to -0.009,
  companions -0.015 to -0.018).
- K now separates nothing: BETWEEN within 2 sigma of both, or NO POWER.
- So the thermal K mismatch came from the eccentricity assumption, not from either reading.

**The median shift.** It grows from +0.096 (thermal) to +0.122 to +0.134 under the measured laws. A more eccentric Newtonian
reference has a lower median.

**The edge E.** It does not move with the law.
- The data's calibrated edge reads 1.566 to 1.581 under every law.
- The central companion model C predicts 1.520-1.531, so the data sit 4.7 to 5.3 sigma beyond it under every law.
- The bare law on the alt footing (BLa) sits 1.2 sigma from the data under thermal orbits and 2.3 to 2.6 sigma under the
  measured laws. So its word moves from AS A BOOST PREDICTS to BETWEEN, beyond the boost side.
- TP6 (the slight boost) falls 11 to 13 sigma short under every law.
- The canonical bare law cannot be told from C (separation 0.1 to 0.9).

**The near-minus-far edge D_E.** This is the statistic that reads the same way under every law.
- The data's edge is 0.057 to 0.062 (+- 0.020) lower in the near sample than in the far one.
- The central companion model predicts -0.041 to -0.050, because more companions are screened out nearby.
- Every boost reading predicts about zero (-0.007 to +0.016): a law does not know the distance.
- The data sit 0.5 to 1.0 sigma from C and 2.8 to 3.7 sigma from every boost reading.
- Word: AS COMPANIONS PREDICT, for every reading under every measured law, and for three of four under thermal.
- D_E was found post hoc, in files where the data had already been seen. It is a difference of two edges, each with about
  0.012-0.016 error.

## Both readings, at equal strength

**A real boost.**
- For: the far sample's edge and the overall edge E lie well beyond the central companion model under every law (4.7-5.3
  sigma). The alt-footing bare law comes within 1.2-2.6 sigma of E. The HI companion corner overshoots the edge as much as C
  undershoots it.
- Against: D_E reads AS COMPANIONS PREDICT under every measured law. The near pairs' edge is lower than the far pairs' by about
  what screening of nearby companions predicts, while every boost reading predicts no distance difference (2.8-3.7 sigma away).
  TP6, the boost of the size the registered gamma read, misses E by 11-13 sigma. Under the measured laws K no longer points to
  any boost-like shape.

**Hidden companions.**
- For: D_E, with the size and sign the central model predicts under every law. The median shift and E lie between the LO, C
  and HI corners. K is consistent under the measured laws.
- Against: no population on record reproduces everything at once. C falls short of the median shift by 3.3-4.7 sigma under
  the measured laws (0.1 sigma under thermal) and of the edge by 4.7-5.3 sigma. HI overshoots both by 9-14 sigma. The data
  would need a population between C and HI, which the record does not hold. Choosing one would be a fit. DR4TD1 found the
  same companion model explains only 44 % of the matched near-far excess difference.

## The grid (information; a grid is not a fit)

Each cell is one law with one population (none, LO, C, HI) or one boost reading with no companions. A cell reproduces the data
when the median shift, E, K and D_E are all within 2 sigma. **No cell does.**

Closest cells:
- **C under the measured laws:** K and D_E fit (|z| below 1.8), but the median shift misses at z +3.3 to +4.7 and E at +4.9
  to +5.3. Under thermal, C fits the median shift (+0.1) and D_E (-1.0), but misses E (+4.7) and K (+4.5).
- **BLa (no companions):** fits the median shift and E under thermal (z -2.0 / +1.2), but misses K (+3.2). D_E misses at z
  -3.2 to -3.7 under every law.
- **No boost reading fits D_E under any law.** Boost plus companions was not built, so nothing here speaks to a mixture.

## Compute and machine

- Light loader: one sample and one law's pool per process. Measured maximum resident memory per process:
  - sky runs 0.99-1.35 GB;
  - K0 0.32-0.42 GB;
  - forecast 0.37 GB;
  - data run 0.90-0.96 GB.
  All under 2 GB.
- Every run started at 30 % or more free memory (33-44 %). The data run waited once for memory.
- At most 2 processes.
- Free disk 156-158 GB. `work/` holds 150 MB.
- 1,504 skies in 8 runs of 84-124 s, two at a time: about 8 minutes of wall time. Forecast 3 s. Data run 144 s, including a
  2-minute wait for memory.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
