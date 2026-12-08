# KLG1 arrival check

Written 2026-12-08 22:58 UTC, before any KiDS-Legacy shear number was read.
Criteria: KLG1_CRITERIA.md (frozen). Script: klg1_arrival.py (committed before the download, unchanged).
Outputs: klg1_arrival.out, klg1_arrival.json.

## The file

Downloaded once under Carl's words "yes GO" (2026-12-08), anonymous, no account, no terms accepted on his behalf.
Download log (kept beside the data, not committed): start 22:18:23 UTC, HTTP 200, transfer exit 0, decompression exit 0, end 22:54:25 UTC.

| item | value | expected (criteria section 4) |
|---|---|---|
| KiDS_Legacy_NS_unblind_final.fits.gz, bytes | 7,179,531,549 | 7,179,531,549 |
| sha256 of the .gz | 37861e171c5da1c7e1b309aebd54c8c82b779746b6703c514a6dfa4f02534f4a | none published that this lane found; recorded here |
| KiDS_Legacy_NS_unblind_final.fits, bytes | 16,398,671,040 | not stated |
| sha256 of the .fits | 954aaad3544017b6e073ed95a76c267bdd6e4394dc2e2b4edce76a10bd54ab40 | recorded here (departure D3) |
| table HDU | 1 (of 2 HDUs) | one table |
| rows | 40,894,394 | 40,894,394 |
| columns | 50 | not stated |

The .gz hash was computed twice (by the download step and by klg1_arrival.py) and agrees.
The .fits hash is from the download step; klg1_arrival.py reports the .fits size only.

## Columns the estimator reads

KSY1's own column picker, run on the header only:

| asked for (first name that exists wins) | picked |
|---|---|
| RAJ2000, ALPHA_J2000, RA | RAJ2000 |
| DECJ2000, DELTA_J2000, DEC | DECJ2000 |
| e1, BIAS_CORRECTED_E1 | e1 |
| e2, BIAS_CORRECTED_E2 | e2 |
| weight, RECAL_WEIGHT, LFWEIGHT | weight |
| Z_B, ZB, Z_B_BPZ | Z_B |

All six are the first name asked for, format 1D. TOMOBIN (1J), THELI_NAME (17A) and PATCH (8A) are present.
The header carries no unit strings for these columns; the survey's readme gives their meaning
(e1, e2: c-corrected and recalibrated ellipticity, no multiplicative correction applied;
weight: final source weight including the shear and gold weights; Z_B: ten-band photometric redshift peak).

## Departures from criteria section 4

None found by klg1_arrival.py ("departures from criteria section 4: none").

## What was not done

No shear value, weight or redshift was read: the check opens the header and counts rows only.
No published checksum was found to compare against; the size and the row count are the checks.
The file is outside data, read with an isolated interpreter, and is not committed.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED.
