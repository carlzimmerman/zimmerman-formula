# SHO38: NEITHER (registered rule of A11, both footings). A10's rule on the same fit: NOT DECIDED

**Question.** Once the real resolution of every SPARC curve is used, do discs follow the true disc field of the adopted action (A = 1) or the round relation (A = 0)?

**Answer.** Neither fits a whole disc. Inside two disc lengths the curves have the shape of the action's field, and the beams are not the reason: they were a wrong guess of SHO37. Beyond two disc lengths the leftover shape has the wrong sign
for the field and is too large for the round relation. No gate word moves. No kappa trial; kappa = 1/2 stays FITTED. What follows for the action is Carl's to decide.

## The numbers (total error in brackets; distances in total errors)

| sample | galaxies, points | A, a0 free | A, canonical a0 | A, alt a0 | from round (0) | from field (1) |
|---|---|---|---|---|---|---|
| whole | 114, 2290 | +0.13 (0.37) | +0.10 (0.38) | +0.13 (0.38) | 0.3 to 0.4 | 2.3 to 2.4 |
| inside two disc lengths | 110, 1135 | +0.75 (0.31) | +0.57 (0.32) | +0.65 (0.31) | 1.8 to 2.5 | 0.8 to 1.3 |
| **beyond two disc lengths** | 106, 1155 | **-1.23 (0.28)** | **-1.23 (0.28)** | **-1.15 (0.28)** | **4.1 to 4.5** | **7.7 to 8.1** |
| sharp and corrected curves only | 108, 1954 | +0.20 (0.41) | +0.15 (0.41) | +0.18 (0.41) | 0.4 to 0.5 | 1.9 to 2.1 |

Second estimator (the lead's): +0.16, +0.75, -1.20, +0.22 with a0 free. The two never differ by more than 0.03. The word needs both. Without the mass-to-light gradient: -0.03, +0.57, -1.22, +0.03; same word.
Largest errors: mass-to-light gradient (0.13 whole, 0.16 inside), curves with no statement put back (0.18 whole), noise model and quasi-linear equation (0.13, 0.12 whole), gas thickness (0.13 outside).

## What the beams did
- 58 source papers read, 38 galaxies twice, no beam in dispute (`FREEZE.txt`, `compare_readers.out`). The real resolution is 0.72 of SHO37's stand-in (median).
- Of the points inside two lengths, 64 per cent come from sharp data (at most a quarter of a disc length), and 65 galaxies were corrected by their own authors. Only 5 per cent need blurring.
- Ignoring the beams altogether changes A inside two lengths from +0.75 to +0.72. **SHO37's shifts of -0.23 to -0.78 for smearing do not apply to these curves.** Sharp curves alone give +0.95 +- 0.36 inside (resampling error).

## Where the misfit sits (after the fact, `s38_after.py`, `s38_after_re.py`)
Mean ln V minus the round relation; the simulated rows carry the same noise and fit:

| radius in disc lengths | 0 to 0.5 | 0.5 to 1 | 1 to 1.5 | 1.5 to 2 | 2 to 3 | 3 to 4 | 4 to 6 |
|---|---|---|---|---|---|---|---|
| data | -0.150 | -0.072 | -0.035 | -0.006 | +0.004 | 0.000 | +0.001 |
| error | 0.035 | 0.022 | 0.020 | 0.015 | 0.013 | 0.011 | 0.014 |
| 15 round samples | -0.053 | -0.019 | -0.015 | -0.013 | -0.011 | -0.012 | -0.012 |
| 9 field samples | -0.150 | -0.084 | -0.066 | -0.037 | -0.020 | -0.003 | -0.001 |

The speeds start as low as the field says, but the shortfall is gone by about 1.5 disc lengths; the field carries it on to about three. Beyond 1.5 lengths the round relation is right to about 2 per cent on average; the misfit there is small but not chance.

- **Not the external field:** switched on, it makes the outer fit worse (by 6 in -2 ln L at 0.0061 a0, by 24 at 0.0125) and leaves A at -1.2.
- **Not the disc masses:** a mass-to-light prior from 0.05 to 0.3 dex gives -1.25 to -1.17. Gas x0.8 to x1.3: -1.08 to -1.42. High and moderate inclination: -1.25 each.
- **Not one survey:** Swaters -1.92 +- 0.29, Ursa Major -1.45 +- 0.34, the other single papers -0.85 +- 0.42, curves left out of the main number -0.87 +- 0.33.
- **Not a few galaxies, though they weigh:** two of 106 (UGC 731, F583-1) give half of the gain in likelihood; without them -0.98 +- 0.20. A mean that lets galaxies scatter gives -1.15 +- 0.23 (canonical) and -1.00 +- 0.20 (alt).
- **Galaxies differ:** inside two lengths that scatter is 1.5 in A, where the simulated samples need almost none. One amplitude for all discs is itself a poor description.

## Limits
- Not blind: SHO37 had already given -0.97 +- 0.21 beyond two lengths, on the same speeds. This lane shows that beams do not change it; it is not a second measurement.
- The outer misfit comes mostly from HI curves corrected by their authors (-1.45 +- 0.24). Sharp curves alone give -0.53 +- 0.58 there and cannot confirm it.
- Not in the budget: warps, streaming motions and bars, dust in edge-on optical curves, and errors shared by a whole reduction method.
- 50 galaxies (766 points) are left out in whole or part: no statement on correction, or no source. For nine of them the data are in two Groningen theses that could not be read; NGC 6503 is used without a known beam.
- "Corrected" is often weak: 27 Ursa Major curves were corrected by eye.

## Checks
Sealed test: 24 of 24 simulated samples named right in the whole sample and both zones, by both estimators, mean A within 0.11 of the truth. Blurring: 9 of 9 checks, 9 failures when broken. The registered mutation did not fail, and a stronger one was added (`DEPARTURES.md`, 3).
Rerun from the frozen inputs: all outputs identical. Commands: `run_sealed.sh`, `run_real.sh`, `run_after.sh`.
