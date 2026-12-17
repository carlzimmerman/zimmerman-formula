# WBC10 — verification of every uncatalogued WBC9 companion (and WBC6's five strong candidates) before a Zenodo deposit: FROZEN CRITERIA

Frozen 2026-12-17, before any WBC10 result. Committed alone. Lane id WBC10 (WBC1-WBC9 exist).

## Targets

1. Every WBC9 row (closure_2026_12_17/WBC9_nss_resolved_pair_hosts/WBC9_final_tiered.csv) whose
   tier is `clean_pending_simbad` (165 stars), `framework_only` (21 rows; the 6 of
   `WBC9_framework_only6.csv` among them) or `candidate` (28). Rows in tier `nss` or `catalogued`
   are not re-graded.
2. The five strong candidates of WBC6 and its addenda (c10-994, c02-89, wb7_10-5, wb8_07-900,
   wb8_09-46): SIMBAD only, where not yet done.

## 1. Decoy control on WBC9 (WBC6 section 1 method)

All 10 WBC9 chunks (wb9_01-wb9_10, 10,000 cones, host astrometry stage_A_nss.npz), 8 decoys
(10 and 20 km/s in ±RA, ±Dec on the nearer host component), the WBC9 screen definitions
unchanged, fresh DR4 flags (ESA TAP). For real and each decoy, counted per tier:
- N-bound: Newtonian bound_ratio < 1;
- FW-only: bound_ratio >= 1 and v_rel < v_esc,fw (a0-line, a0 = 9.36e-11 m/s^2, WBC9's formula);
- quality: WBC9's clean cuts (RUWE <= 1.2, AEN <= 0.5, ipd <= 10, matched_transits >= 30) and
  WBC5's Q (R, RUWE <= 1.4, ipd <= 5, parallax_over_error >= 5).
Reported: decoy rate per cone, expected chance count in 10,000 cones, and the real count.
**Framework-only rule:** the FW-only tier is called an excess over chance only if the real
quality-passing FW-only count exceeds the decoy mean by more than 3 Poisson sigma of the decoy
mean. Otherwise it is "consistent with chance" and its stars are listed as candidates only, with no
statement that the a0-line "finds" them.
Per target: own-cone decoy matches (any tier) over the 8 decoys.

## 2. Novelty

`closure_2026_12_17/WBC5_more_companions/WBC5_novelty.py` lookups (WDS, SUPERWIDE, ER21, ER18,
Tian+2020, SIMBAD, DR4 NSS, Skydex). A FAILED lookup is never "no match". Correction for the known
quirk (WBC6 report): a catalogue MATCH that rests only on a DR2 or DR3 id equal to a host
component's id is re-read against the cached table; it counts only if C's own id or C's position
(within the tolerance) is in the catalogue. SIMBAD: any object within tolerance or an ident match
counts as catalogued (WBC5 rule); stars whose SIMBAD entry is a bare survey designation are
reported separately as "SIMBAD single star".
Named-star check for G < 12: Hipparcos (I/239), Tycho-2 (I/259), HD (III/135A) within 5".

## 3. Imaging

Pan-STARRS DR2 (VizieR II/389) for Dec > -30, WBC6 rule (residual vs DR4 motion < 0.2" and, for a
lever > 0.3", smaller than the zero-motion residual). South of -30: Legacy Surveys DR10 if covered,
else "no imaging".

## 4. Tiers for the note

- **Strong candidate:** quality (WBC5 Q), Newtonian bound, 0 own-cone decoy matches, every
  novelty lookup succeeded with no match (SIMBAD bare survey designation allowed and stated),
  imaging consistent or, south of -30 without coverage, stated as missing.
- **Candidate:** any of the above not met but not catalogued, or a lookup FAILED.
- **Catalogued / NSS:** reported as counts.

## 5. Deposit gate

No deposit until SIMBAD has SUCCEEDED for every star the note calls uncatalogued. The deposit kit
follows WBC1's (note PDF + tables + scripts, build gated with &&, Carl's decision committed before
the deposit, metadata description printed in full before publishing). Information only; adopts
nothing; changes no gate word.
