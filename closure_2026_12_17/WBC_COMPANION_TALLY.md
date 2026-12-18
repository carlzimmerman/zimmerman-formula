# Unnamed companion tally — WBC1–WBC9 (2026-12-17)

## CORRECTION (post Claude WBC6 / WBC10 audits + Gaia-id novelty re-check; supersedes numbers below)

- **WBC6 audit (Claude).** Of the six WBC2/WBC3 candidates only **2 survive every check**:
  `6798197072173560320` (c10-994) and `1363126412484710656` (c02-89). ch03-346 is a SIMBAD object
  (GPM 182.275286+69.239826); ch09-80 and ch09-567 lack imaging coverage (candidates); ch09-973
  fails Q. WBC1–WBC5 clean: 7 → **3** (BD+17 3346 C + these two).
- **Gaia-id novelty (our re-check, confirmed by Claude's WBC10 note: 38–47 of first 60).**
  Matching WBC9 third-star Gaia ids against SUPERWIDE (table4/5 `Gaia`), Tian+2020 (`Gaia`, `Gaia2`),
  ER18 (`ID1`, `ID2`), ER21 (`Source1/2`, `dr2Source1/2`), NESSI, Moschella: **173 of 219**
  quality no-NSS thirds are already catalogued (the earlier positional-only pass missed them).
  Clean-pending: 165 → **42** uncatalogued by id; of the six framework-only, 3 are catalogued
  (3345966990317651968 ER18; 3823907897294540800 Tian; 6703363683184978944 Tian) → **3** uncatalogued.
  WBC10 PS1: 3 of the 42 fail (2 INCONSISTENT, 1 NO_DETECTION: 4556430576972235648,
  1195180031432025344, 3024378530889879040) → **39 Newtonian-bound** + **3 framework-only**
  (1018164126852111488, 2021665226774830464, 5586786565496589824) = **42 WBC9**.
- **WBC10 decoys (Claude).** Decoy excess far above 3σ for N-bound and FW-only tiers; the excess
  shows physical co-movers, not which gravity law binds them. 3 of 214 targets have own-cone
  reliable decoy matches (none in the 42 above); 8 WBC9 targets fail PS1 overall.
- **Revised claim-grade tally: 48** = WBC1–5 3 + WBC7 1 + WBC8 2 + WBC9 39 Newtonian-bound +
  WBC9 3 framework-only (45 if framework-only excluded; SIMBAD still pending on WBC8/WBC9).
- **WBC11 (rows 10,001–20,000 of `nss_resolved_pair`, same technique, frozen criteria `db029b9789`).**
  1,093 reliable+bound_fw → cleaned 419 (host parallax consistency removes 674) → quality 249 →
  no NSS 225 → Gaia-id catalogue match excludes 153 → 72 → WDS/GP positional excludes 29 → **43
  novel: 37 clean_pending_simbad + 6 framework_only** (details and funnel in
  `WBC11_nss_resolved_pair_hosts_block2/README.md`). **Tally now 91** = 82 Newtonian-bound + 9
  framework-only (88 if framework-only excluded; SIMBAD pending on these and WBC8/9).
- **WBC12 (rows 20,001–30,000 of `nss_resolved_pair`, same technique, frozen `5b433a3ab1` /
  `3782f4ec1c`).** 911 reliable+bound_fw → cleaned 480 → quality 291 → no NSS 254 → Gaia-id
  catalogue match excludes 130 → 124 → WDS/GP positional excludes 4 → **120 novel: 112
  clean_pending_simbad + 8 framework_only** (`WBC12_nss_resolved_pair_hosts_block3/README.md`).
  **Tally now 211** = 194 Newtonian-bound + 17 framework-only (194 if framework-only excluded;
  SIMBAD pending on WBC8/9/11/12).
- **WBC13+ wave 1 (remaining NSS resolved-pair DB chunks wbc13_001–020; 20,000 pairs; frozen
  `2948b1629c`).** 1,953 reliable+bound_fw → cleaned 891 → quality 445 → no NSS 335 → Gaia-id
  catalogues exclude 178 → 157 → WDS/GP exclude 7 → 1 previous-WBC → **149 pair rows / 148
  unique novel: 133 unique clean_pending_simbad + 15 unique framework_only**
  (`WBC13plus_nss_resolved_pair_remaining/README_WAVE1.md`). **Tally now 359** = 327
  Newtonian-bound + 32 framework-only (327 if framework-only excluded).
- Lane id **WBC10 is taken** (Claude's verification lane); the next sweep is **WBC11**.

---

*(The text below is the original 2026-12-17 tally, kept for the record; it is superseded by the
correction above.)*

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
