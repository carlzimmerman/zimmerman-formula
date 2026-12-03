# DR4EC1 departures (append-only)

## D1 (after the first full run): extra seeds for twin TA, information only

The frozen run gave NO WORD because twin TA failed once: on the alpha = 0.3 sky the pooled close alpha was 0.226 +- 0.032
(2.3 sigma from 0.3; its per-bin count, 10 of 12, passed). To learn whether that is a bias or a fluke, `ec1_run.py` gained an
optional block (environment variable `EC1_TA_SEEDS`, run with 10) that fits 10 further skies at alpha = 0.3 and at alpha = 1.0
(seeds 20261208500 + 100 x int(10 alpha) + k). Everything else in the run is unchanged and was reproduced bit for bit from the
checkpoints (the printed tables before and after are identical apart from the new lines). **The words are not changed: they
stay NO WORD by the frozen rule.** The extra seeds are information only.

Result: alpha = 0.3: close mean 0.291 (scatter 0.045 against a quoted 0.034), wide 0.300 (0.046 vs 0.045); alpha = 1.0: close
0.966 (0.041 vs 0.048), wide 1.001 (0.042 vs 0.063). So the failing sky was a fluke at the 1.7-sigma level of the real
scatter; at low alpha the quoted close error is about 30 % too small; at alpha = 1 the close pool reads low by 0.034 +- 0.013.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
