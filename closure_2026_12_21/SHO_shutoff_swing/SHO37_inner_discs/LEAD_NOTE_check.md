# Lead note (2026-12-21): SHO37 checked with a second estimator

`lead_check37.py` reads the raw SPARC files itself and has its own round relation and its own fit. It shares only SHO23's field tables and, for the calibration, the lane's second sealed mock set. Written after the lane's result was known.
A = 1 is the full disc field, A = 0 the round relation. Errors from resampling whole galaxies.

| | lane (a0 free) | lead (a0 free) | lead, canonical a0 | lead, alt a0 |
|---|---|---|---|---|
| whole sample | +0.03 +- 0.18 | +0.03 +- 0.18 | +0.02 +- 0.19 | +0.05 +- 0.18 |
| inside two disc lengths | +0.67 +- 0.21 | +0.55 +- 0.22 | +0.46 +- 0.21 | +0.54 +- 0.20 |
| beyond two disc lengths | -0.97 +- 0.21 | -0.99 +- 0.21 | -0.96 +- 0.20 | -0.91 +- 0.19 |
| quoted error up to 10 % of V | -0.45 | -0.41 +- 0.16 | -0.44 +- 0.17 | -0.39 +- 0.17 |

- **Calibration:** 24 of 24 sealed mocks on the right side; mean A +1.07 (field) and +0.03 (round), as in the lane.
- **The noise limit does not matter.** The lane's fitted correlation (0.98) sits on the limit its code allows. Set free it goes to 0.987, no floor per point is asked for, and A stays +0.03. Held at quite different noise models A is +0.03 to +0.14.
- **Two earlier versions of this check gave -0.29 and -0.18** (errors divided by the observed speed; nuisances treated as linear with catalogue distances). Both are simplifications of the lead's, not faults of the lane. They show how easily 0.2 to 0.3 in A is made.
- **Neither hypothesis fits beyond two disc lengths:** there the data are 4.7 sigma (statistical) from the round relation as well, on the side away from the field.
- **The published test** (arXiv:2207.11069) was read again in full text by a separate reader: its 6.9 and 5 sigma compare inner with outer points; no likelihood or sigma of the field against the round relation is given, and points are treated as
  independent. No discussion of beam smearing, non-circular motion or mass-to-light gradients was found. The lane's reading is right.

The word stays NOT DECIDED.
