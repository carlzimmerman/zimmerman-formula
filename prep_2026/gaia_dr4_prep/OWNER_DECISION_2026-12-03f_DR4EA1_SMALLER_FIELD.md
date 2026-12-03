# Owner decision, 2026-12-03f (about 19:15 UTC): a smaller field sample for the DR4EA1 epoch screen

Written by the DR4CS1 / DR4EA1 side session on the owner's words in its own chat; committed alone, before any field
star's epoch data is used for anything but the 20-star K0 check. It changes one sample size of the frozen criteria
(`closure_2026_12_03/DR4EA1_epoch_screen/FROZEN_CRITERIA.md` section 0 item 2); everything else stands. kappa = 1/2 FITTED;
footings never pooled; not theory closed. Nothing adopted.

## State when the decision was taken

Phase A fetches anonymously through DataLink (at most 50 ids per request; about 155 stars per hour on 2 connections at
19:05 UTC). Delivered: 1,475 of the 14,832 catalogue components and the 20 K0 field stars. At that rate the frozen phase A
(14,832 catalogue + 20,000 controls + 200,000 field stars) would end in February 2027. The session had offered three faster
routes: the owner's archive login (5,000 ids per request), ESA's bulk delivery on request, or a smaller field sample.

## The owner's words (verbatim)

**"use a smaller field sample for the epoch screen"**

## What is decided (the size is this session's choice, stated for the owner's review)

1. The field sample is the **first 20,000** stars of the frozen permutation (`default_rng(20261206)` over the section 1.3
   field, unchanged), instead of the first 200,000. It is a prefix of the same draw: no new randomness, and the 20 K0
   stars are its first 20.
2. The injection subset is 5,000 of those 20,000, by the same rule scaled: the sorted 20,000 permuted by
   `default_rng(20261207).permutation(20000)`, first 5,000 (one quarter, as 50,000 of 200,000 was).
3. Why 20,000: the null calibration takes a median per cell over at least 500 field stars after merging (draft section
   1.3), so 20,000 stars give about 40 merged cells, enough for the per-cell scale k, and the field fetch drops from about
   54 days to about 5 at the measured rate.
4. Unchanged: the 14,832 catalogue components (A1, the test itself), the 20,000 positive controls (A2), every threshold,
   FAR, pass mark and word. Expected phase A wall time at the measured rate: about 3.6 days for the rest of A1, about 5.4
   days for A2, about 5.4 days for the field, so about two weeks in all. The controls are now the largest remaining item.
