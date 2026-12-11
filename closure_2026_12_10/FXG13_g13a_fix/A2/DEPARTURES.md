# FXG13 A2 departures (append-only)

## D1. Mode B and an added linearity control (disclosed with the first numbers)

- **Mode B.** The frozen text says f_c comes from mode `B` (baryons only). The code writes it as the record cold
  scaled by 1e-6 rather than exactly zero, so that no worker path divides by a zero cold mass. The difference in f_c is
  below 1e-6.
- **An added control (not in the frozen list).** Mode `S2` (cold × 2) checks that the G-OUT-M3 band is linear in the
  cold mass, so that L = 1 + f_c (kappa - 1) holds exactly.
  - The code's threshold was 1e-3. The check **FAILS**: L(×2) - 1 - f_c = +4.8e-3 / +4.5e-3. The chain's band is not
    exactly linear in the cold mass. It carries a mild non-linearity, likely the reduced-shear factor or the
    normalisation of the predicted ratio.
  - Consequence: f_c, kappa_U and lambda_req carry about 0.5% systematics. The words are graded on the chain's direct
    Z values and do not use the decomposition.
- **Peak RSS.** The first run printed 0.18 GB for the parent only; the chain workers are subprocesses. The MUTATE run is
  timed with `/usr/bin/time -l` to report the whole-process maximum (`run_mutate_err.txt`).

## D2. An information plot in absolute units (added after the first plot; in no word)

The frozen plot (`fxg13a2_curve.png`) draws Mph(x_ta) over each host's record charge. Its denominator jumps between the
two record harnesses:
- galaxy regions carry X = 59.5 per baryon;
- ZN4's cluster chain holds 3.79 per baryon at r_ta.

So the frozen curve is discontinuous at the harness boundary even though U's quantity itself is continuous.
`fxg13a2_abs_plot.py` (reading `fxg13a2.json`, no new chain run) draws Mph(x_ta) per baryon in absolute units, with:
- the G11a demand (1 + q) X;
- the G13a demand as lambda_req times the chain's record share (a uniform-factor equivalent).

Outputs: `fxg13a2_curve_abs.png`, `fxg13a2_abs_plot.json`. Information only.
