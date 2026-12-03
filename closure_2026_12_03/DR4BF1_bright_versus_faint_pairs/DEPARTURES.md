# DR4BF1 departures and notes (append-only)

## D-BF1-01 (after the first run of bf1_data.py): harness identity and reference differ slightly from DR4UG1

On the full samples the harness gives 250 pc 1.1375 / 1.1500 and shell 1.0500 / 1.0450 (registered 1.1375 / 1.1575 and
1.0525 / 1.0450). The 0.0025-0.0075 differences are the bootstrap-order jitter DR4UG1 documented as D-UG1-01. This lane's
own 250 pc Newton reference (1.0064 / 1.0049, seeds 20261209000 + k) sits 0.006-0.008 above DR4UG1's (0.998 / 0.999).
Both are well inside every error quoted (>= 0.03). Nothing was changed; the criteria did not freeze an identity check.

## D-BF1-02 (reading rule, no change): the carrier rule is evaluated even though neither slope is significant

Section 4 of the criteria picks the axis whose single line has the lower chi2. It reads ABSOLUTE MAGNITUDE on both
footings, but neither the apparent nor the absolute slope reaches 2 sigma. The carrier word therefore says only that the
two samples line up better against absolute magnitude than against apparent magnitude; it does not say that a mass trend
was detected. Stated here so the result is not read more strongly than that.

## D-BF1-03 (not done)

The 0.3-2 kAU r_b bins from DR4SX1's sample were not run (declared in the criteria, section 2).
