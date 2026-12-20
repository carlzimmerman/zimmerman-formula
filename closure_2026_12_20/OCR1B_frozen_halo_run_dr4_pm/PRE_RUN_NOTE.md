# OCR1B: the frozen OCR1 halo run with Gaia DR4 proper motions (pre-run note)

2026-12-20. Committed alone, before the script copy and before any number of this run exists.
Status: INFORMATION; fills no registered row. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
Adopts nothing.

## What this is

OCR1 (`closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/`) froze its halo routes with the anisotropy beta measured
on the DESI DR1 BHB stars using Gaia DR4 proper motions (criteria sections 3 and 5: BHB is the primary halo route, and
the RR Lyrae route takes its beta from it). The DR4 run of 2026-12-02 was made before the BHB DR3-to-DR4 cross-match
existed (DEPARTURES D6) and used the BHB file's DR3 proper motions for beta. D6 says the frozen run is re-run when the
cross-match lands and reported beside the first one. D7 (2026-12-03, 02:15 EST) records that the fetch queue had
exited without the file, so the frozen run was NOT RUN and BHB stayed PENDING.

The cross-match file `ocr1_xm.csv` is on disk beside the other OCR1 query outputs (kept outside the repository, as
criteria section 9 says), modified 2026-12-03 08:49 local time, after D7 was written. No file in the repository refers
to it after D7. This lane does the run D6 and D7 describe. It starts no fetch.

## What is run, unchanged

- Script: a byte-identical copy of OCR1's `ocr1.py` (sha256
  b759392d55f0c990cf1dc40e77797399ece594cd9b099157670bb651a0e7ff79), placed in this folder because the script writes
  its outputs beside itself and OCR1's folder is left untouched. Its paths to RAW1, RRL3R and the two registered
  scorers are relative to the repository root and resolve the same from here.
- Command: `ocr1.py --run dr4 ocr1_cep_dr4.csv ocr1_rrl_dr4.csv MWS_BHB.fits ocr1_xm.csv`.
- Inputs (sha256): `ocr1_cep_dr4.csv` 07dccf8bbb169a73d2588ce012c8be2d769369c0352857af888d23567d50f88a and
  `ocr1_rrl_dr4.csv` c05fb2deae27d0f72ed576b10c50a3587f031a353bcfa5375b5f9b01366bd7f3 and `MWS_BHB.fits`
  5669c8212bf122d20f681ee15d5de1a61d0a4e7d8d2cc8b061211b3317115246 (the three the 2026-12-02 run printed);
  `ocr1_xm.csv` 844bd73c89a1dc26b5c1d1f845160171b78c5e577e06e984062504f86476b144 (new).
- Rules: OCR1's FROZEN_CRITERIA.md with amendments A1, A2 and A3, as written. Nothing is added to them and nothing is
  changed. Headline H1 is the RR Lyrae slope under A1 + A2; the BHB slope is reported beside it. The gates (known
  answer, twins, drawn-truth twins for both routes) are OCR1's and passed there as amended; they are not re-run.

## What I had seen when writing this (not blind)

- Every number of the 2026-12-02 run (`ocr1_dr4_prexm.out`): RR Lyrae s = +0.090 +- 0.063 (LEVEL, FRAGILE, both
  footings); BHB s = -0.157 +- 0.053 with DR3 proper motions; the two routes 0.25 apart; beta 0.671 / 0.685 / 0.441 on
  20-30 / 30-40 / 40-55 kpc and the 55-80 kpc bin NOT USABLE (median tangential error 116 km/s above the line-of-sight
  dispersion 95 km/s), held at 0.441 with the bracket 0.2 to 0.8.
- Of the cross-match file: its header, its row count (5,501) and the counts of the match flag (5,457 true, 44 false).
  No proper motion from it has been read into any statistic.
- The frozen code reads the flag by upper-casing text, so the file's "True" is read as a match. Checked by reading the
  code; not changed.

## What can come out, stated before the run

- A1's reachability stands: with this statistic B PREFERRED cannot be reached on either footing; the expected word is
  LEVEL. This run cannot give a win for form B over LCDM's predicted halo. It can change the BHB word from PENDING to
  a word, change the RR Lyrae numbers through beta, and it can make the 55-80 kpc beta measured for the first time.
- Information row added by this lane (not a word): the route split z = (s_HR,corr - s_HB,corr) / sqrt(sigma_HR^2 +
  sigma_HB^2), the same arithmetic that gave 3.0 on 2026-12-02. Printed beside the frozen output; it changes no label.
- The 2026-12-02 run is not replaced. Both are reported.
