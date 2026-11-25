# OWNER DECISION, 2026-11-24b (pre-data): form B's Milky Way predictions for Gaia DR4 are sealed

**Status: filed.** Before any DR4 byte exists (DR4 due 2026-12-02 per ESA). Asked which Gaia DR4 tests could separate
the framework from LambdaCDM, the lead answered that the wide binaries cannot (form B and LambdaCDM both predict
Newton there) and that the only ground where they differ is the Milky Way's rotation curve and vertical force, for
which nothing was registered for form B (decision 2026-11-15b, Q9 (a): "none scored for form B"). The owner's answer:
**"okay bro so seal it"**. This file reverses Q9 (a) for the rows below and nothing else. It is committed alone and
never edited after commit; any change goes in a new dated file. It edits no frozen file: not PREREGISTRATION_DR4.md or
its 22 amendments, not CFG553's sealed files, not the wide-binary decisions, scorers, wrapper or runbook. kappa = 1/2
FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 1. What is sealed

The numbers are not new. They are CFG553's sealed predictions,
`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json`, sha256
`f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9` (criteria committed alone 43fb646121, sealed
2026-10-10, public since then). This file says which of CFG553's rows are form B's, how they are scored and which DR4
analyses count. No number is recomputed or moved.

## 2. Which rows are form B's

- **In-plane rows: form B = CFG553's RM-v.** In the plane, RM-v's circular speed is the algebraic a0 law applied to the
  in-plane Newtonian field of the census baryons, the same use of the law that passes SPARC under form B (PD1 P2).
  Scored rows: P2 (V_c(R) at R = 5 to 27 kpc as a vector; V_c(R0); V(20 kpc); the slopes over 15-22 and 15-27.5 kpc)
  and P5 (V_c at 30, 40, 50, 60 kpc and the 30-60 kpc mean). Both footings, a0 = 9.36e-11 and 1.13e-10 m/s^2.
- **Vertical rows: form B does not fix them.** Form B's open item 1 (decision 2026-11-09) is that no equation makes the
  cold component take a definite shape around a disc. So P1 (K_z(R, |z|)), P3 (local dark density, columns, the Oort
  limit) and P4 (sigma_z) are scored **kill-only on a bracket**: the bracket is the union, at each footing, of the census
  bands of CFG553's three readings of the law's cold component, RM-v, RM-phi (round) and PD (phantom disc). Form B is
  **EXCLUDED (vertical)** on a row if the measurement sits at d >= 3 from the whole bracket (scalar rows), or if all three
  readings are excluded (p < 0.0027) on a vector row. Otherwise the row reads **NO VERDICT for form B**. A vertical row is
  never read as support for form B.

## 3. How they are scored

- **CFG553's frozen rules, verbatim** (its FROZEN_CRITERIA.md, sections 4 and 5): the scalar band-distance rule, the
  vector chi^2 rule with its model floors (V_c 2 %, K_z 5 %, sigma_z 5 %), the robustness requirements (R0, distance
  scale, tracer) and the systematics propagation. Labels FRAMEWORK-SUPPORTED, FRAMEWORK-EXCLUDED, BOTH EXCLUDED, NOT
  DIAGNOSTIC, per row x footing, never pooled.
- **The LambdaCDM rival is CFG553's NFW**: the same baryons plus an NFW halo fitted to Ou+24 (Gaia DR3), refitted at
  every baryon value. It is one LambdaCDM realisation, not LambdaCDM in general. Wording: "FRAMEWORK-SUPPORTED vs the
  NFW fitted to DR3", never "confirmed" and never "LambdaCDM excluded". PD's in-plane rows are printed as information.
- **External field.** CFG553's numbers carry no external field. Under the actual-field reading adopted 2026-11-12
  (e_N = 0.000160 canonical / 0.000110 alt), e_N is at most 0.6 % of the internal y_N at 60 kpc and 0.12 % at 27.5 kpc
  (order-of-magnitude check on the census baryons). The sealed numbers stand; the scorer lane checks this to its own
  precision and reports it.

## 4. Which DR4 analyses count

- An analysis counts if it (i) uses Gaia DR4 astrometry (and Gaia DR4 radial velocities wherever it uses Gaia radial
  velocities), (ii) publishes a sealed observable with its statistical error and its own stated systematics in a form
  section 4 of CFG553 can read, and (iii) appears on arXiv or in a refereed journal between 2026-12-02 and 2027-12-31.
- Every qualifying analysis is scored separately. A row's overall label is the label common to all qualifying analyses;
  where they differ, the row reads NOT DIAGNOSTIC (analysis dependent), as CFG553's distance-scale rule already says.
- The search is recorded when it is made: arXiv full text for "Gaia DR4" with any of "rotation curve", "circular
  velocity", "vertical force", "K_z", "local dark matter density", "vertical velocity dispersion", read to the end of
  2027; every hit is listed with the reason it counts or does not. No DR3 analysis is ever scored.
- The lead scores; no analysis is chosen or dropped for its result.

## 5. What the record already shows, stated before the data

- **The outer slope is form B's weak row.** On Gaia DR3 (Ou+24 with Jiao+23, the primary shape test of lane S3), RM-v's
  15-27.5 kpc slope reads Z -3.63 / -3.90 (canonical / alt): the measured decline (about -0.32) is far steeper than the
  law's (-0.148 / -0.136 sealed). The Cepheids (Feng+26 alone, CFG532) point the other way, flatter than the law: RM-v
  Z +2.08 (SHAPE TENSION) / +1.87 (SHAPE CONSISTENT). The tracers disagree. Unless DR4 moves the giants' decline, this row is
  expected to read against form B. It is sealed as it stands and will be scored as it lands.
- **Where form B and the NFW are separable at all** (CFG553's sealed precision table, canonical, RM-v vs NFW): V(20 kpc)
  needs a measurement error of about 2.6 km/s; V_c(60 kpc) about 2.5 km/s (RM-v 178.1 vs NFW 166.5); the 15-27.5 kpc
  slope about 0.005. K_z(R0, 1.1), the local dark density, the Oort limit and sigma_z are NOT SEPARABLE between RM-v and
  the NFW at census. The vertical rows can still kill form B through the bracket.

## 6. Not decided here

- The wide binaries: unchanged, scored as frozen.
- The scorer: lane MWB1 is commissioned by this file to build it before the data (frozen criteria committed alone first,
  a DR3 rehearsal that is non-scoring, a mutation twin, a Lean certificate of the label rules). If MWB1 is not finished
  before 2026-12-02, these rows are scored by hand from CFG553's section 4 and its sealed JSON, and the lead says so.
- CFG553's RM-phi and the retired forms' Milky Way seals (M1-M5, M7-M9 of the registry map): not form B's; they stay
  as frozen and are not scored for form B.
- Any deposit: the public time stamp for this file needs its own go.

## 7. Sources

`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/` (FROZEN_CRITERIA.md, cfg553_predictions.json,
PREDICTIONS.md); `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md`;
`closure_2026_11_12/DR4MAP_gaia_dr4_registry_map/DR4_MAP.md` (section 1C);
`campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md`; `rebuild_2026_10_22/S3_v3_mw_seals/README.md`
(finding 1); `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15b_DR4_OPEN_GAPS.md` (Q9).
