# Unnamed companion tally — WBC1–WBC9 (2026-12-17)

Running tally of uncatalogued co-moving companions found by the WBC cone sweeps (cut-13 literal +
orbit-aware criteria; framework a0-line columns for interpretation). Statuses reflect the frozen
criteria of each lane; "SIMBAD pending" means the eight-catalogue + NSS + quality checks passed but
the SIMBAD companion-designation pass could not run (CDS/SIMBAD TAP unavailable 2026-12-17).

## Claim-grade clean: 181

| lane | clean | detail |
|---|---|---|
| WBC1–WBC5 | 7 | BD+17 3346 C + 6 clean from the 13-candidate Skydex batch (7 others flagged) |
| WBC7 | 1 | wb7_10-5 = Gaia DR4 6233808717027514624 (decoy-controlled; SIMBAD-checked) |
| WBC8 | 2 | wb8_07-900 = 5083637095296287488; wb8_09-46 = 6736271134195442304 (SIMBAD pending) |
| WBC9 Newtonian-bound | 165 | catalogue-vetted, no NSS; `WBC9_new165.csv` (SIMBAD pending) |
| WBC9 framework-only | 6 | a0-line-bound only (Newtonian ratio 1.01–1.22); `WBC9_framework_only6.csv` (SIMBAD pending) |

- SIMBAD pending: 173 (WBC8 2 + WBC9 171). Already checked: WBC1–WBC5 clean 7 + WBC7 1.
- Already submitted to Skydex: 14 objects (BD+17 3346 C + 13-candidate batch + follow-ups).

## Candidate / flagged uncatalogued: 43

- Earlier batch flagged/downgraded: 7 (c01-637, c09-695, WBC4 uncatalogued 4, 2747).
- WBC7 candidate tier: 7 (including 3 framework-transition y_fw < 3).
- WBC8 framework-only candidate: 1 (wb8_10-373 = 5878933715599775488).
- WBC9 candidate tier: 28 (quality-fail or novelty-incomplete in `WBC9_final_tiered.csv`).

Plus 1 NSS-orbit uncatalogued case (WBC3 c04-644) and 15 WBC9 framework-only rows that fail
quality/catalogue/NSS cuts.

**Total uncatalogued co-movers in hand: 224 claim-grade + candidate (225 with the NSS-orbit case);
claim-grade headline 181.**

## Files

- `closure_2026_12_17/WBC7_framework_transition_companions/` (WBC7: 1 clean, 7 candidates)
- `closure_2026_12_17/WBC8_framework_transition2_companions/` (WBC8: 2 clean, 1 framework-only)
- `closure_2026_12_17/WBC9_nss_resolved_pair_hosts/` (WBC9: 165 + 6 framework-only, `WBC9_uncatalogued171.csv`)
- `closure_2026_12_17/SKYDEX_SUBMISSIONS.md` (WBC1–WBC5 Skydex record)

Information only; adopts nothing; changes no gate word.
