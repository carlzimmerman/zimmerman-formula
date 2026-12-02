# TWV1 Amendment A2: the public analysis's IPD cut, both readings

Written 2026-12-02 at the owner's word ("he said ipd_gof_harmonic_amplitude, or do both"). Committed alone, before the
fetch of section 1 is run and before any A2 code. FROZEN_CRITERIA.md and AMENDMENT_A1.md are unchanged.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. Information only: the
registered result is unchanged; no theory verdict.

## 0. What the author said

Asked which column "IPD < 0.15" uses, the author answered `ipd_gof_harmonic_amplitude`. Both readings are run, as the
owner asked.

## 1. Data

- **Reading (a), `ipd_frac_multi_peak` < 15 (per cent, i.e. 0.15 as a fraction):** from the bulk extract already held
  (`real_research/data/widebinaries/dr4_extract_bulk/chunk_*.fits`). Counted only; no fetch.
- **Reading (b), `ipd_gof_harmonic_amplitude` < 0.15 (the author's):** not held. One fetch from the ESA Gaia TAP
  service, anonymous, synchronous, `SELECT source_id, ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase FROM
  gaiadr4.gaia_source WHERE source_id IN (...)`, at most 1,999 ids per call, for the 14,832 component ids of the base
  catalogue only. On HTTP 429 or a server error: wait 10 minutes, retry, at most 6 tries per call. If ESA refuses all
  day, the ARI Heidelberg mirror may be used, logged as a departure. Output `data/twv1_ipd_gof.fits` with its sha256
  committed (file kept locally if over 5 MB). Not started while any release-chain fetch is alive.

## 2. Rows (VARIANT, information only)

- **I1 (reading a).** Pairs removed when either star has `ipd_frac_multi_peak` >= 15. Expected 0, because the
  registered cut is <= 2; if 0, no fit and the sentence "already stricter in the registered catalogue". If not 0,
  check C6 has failed (below).
- **I2 (reading b, headline).** Remove pairs where either star has `ipd_gof_harmonic_amplitude` >= 0.15. Fit per
  footing (VET1 child-fit path, gated); shift vs the registered fit with VET1's words (line 2.0, N >= 1000).
- **I3.** I2 together with A1's RUWE < 1.15 (both stars).
- **I4.** I3 together with TWV1's V1 union veto: the closest copy of his stack we can build from what we hold.
- **I5.** Pairs I2 removes, alone, fitted if N >= 1000; else N only.
- **I6.** Random-removal null at I4's kept N, 5 draws, seed 20261202 + 200 + k.

## 3. Statements allowed, fixed now

Same three cases as AMENDMENT_A1.md section 4, with "the IPD cut" (I2) or "his stack as far as we can copy it" (I4)
in place of "the RUWE < 1.15 cut". I4's sentence always adds: "gbms_multiples, vari_eclipsing_binary, isolation and
his RV and CMD cuts are not included." I6's spread is quoted beside I4.

## 4. Checks and twin

- **C5.** Every component has a row in the fetched file with a finite `ipd_gof_harmonic_amplitude`; missing or null
  values are counted and printed, and the run stops if any exist (no silent pass or fail).
- **C6.** Every component has `ipd_frac_multi_peak` <= 2 in the bulk extract (the registered cut).
- **T4 (bite).** Set one star's amplitude to 0.20 in 100 pairs (seed 20261202) that I2 keeps; I2 must remove exactly
  100 more. Mutant `TWV1_MUTATE=3` (remove only if both stars fail) must FAIL T4.

## 5. Order

This file alone; the fetch (section 1); code + C5/C6/T4 (no fit), committed with the file's hash; then I1-I6, queued
after A1's fits behind the heavy-job gate; then RESULT.md.
