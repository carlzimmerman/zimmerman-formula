# WBC14 — verification of the WBC13+ uncatalogued third stars: FROZEN CRITERIA

Frozen 2026-12-18, before any catalogue match, cone or decoy result of this lane was computed.
Committed alone before any script or number. Information only; adopts nothing; changes no gate word.

**Targets.** `WBC14_targets.csv` (sha256 `801ac098c7b920880a6ac02f9c6bbb54ae35b952d08ea216184c8001b3f5f99d`):
the union of the WBC13+ tables `WBC13_wave1_uncatalogued.csv` (sha256 `89a956c2…0c4c`),
`WBC13_wave2partial_uncatalogued.csv` (`0d9b32a8…959b`) and `WBC13_wave3partial_uncatalogued.csv`
(`f1a04663…b0e0`) as they stood at 11:09 on 2026-12-18 (wave 2 without chunk 038; wave 3 = chunks
041–046, 051, 052): 354 unique third stars, 318 tier `clean_pending_simbad`, 36 tier `framework_only`.
Chunks finished later are not in this lane.

WBC13+ already applied novelty by Gaia id (SUPERWIDE, Tian+2020, ER18, ER21, NESSI, Moschella+2022),
a 5″ WDS cone around C and a 3″ González-Payo cone. Those are taken as given. This lane adds what
they cannot catch:

**1. WDS by host and separation.** The full WDS (`B/wds/wds`, VizieR mirror at CfA). For each target,
every WDS entry whose J2000 position lies within 60″ of either host component's position propagated
to J2000 with its DR4 proper motion. The entry matches the target if, for X = A or B (the host
component nearer the entry's primary position), |sep2 − θ_XC| ≤ max(1.0″, 0.15 θ_XC) and the last
position angle pa2 differs from PA(X→C) by ≤ 15°. A matched target is `CATALOGUED_WDS`. The WDS
discoverer code and components are recorded.

**2. Decoy control in the targets' own fields.** For each target host pair, one DR4
`all_source_astrometry` cone by ESA TAP (G from `gaiadr4.gaia_source`) centred on the pair midpoint,
radius 30·ϖ_pair″ + the half host separation; only stars within 30·ϖ_pair″ of the nearer host
component are kept. The screen is WBC10's (cut-13 literal or orbit-aware vs the nearer component,
dpar < 3, G < 22, `mass_of_MG` masses, Newtonian v_esc, a0-line v_esc,fw with a0 = 9.36e-11, WBC9
geometry cleaning), run for the real host proper motion and for 8 decoys (10 / 20 km/s in ±RA,
±Dec). DR4 reliability flags (R) for every bound row. Reported:
- recovered: the target reappears as decoy 0 in the same tier;
- per tier (N-bound, FW-only), the reliable count for the real motion and the mean over the 8 decoys,
  summed over all target fields; the tier's chance fraction is decoy mean / real;
- per target, the number of reliable decoy rows in its own field (any tier).
A target with ≥ 1 reliable decoy row in its own field in its own tier is flagged `BUSY_FIELD`. The
field-sum excess is read with a 3σ Poisson rule, as in WBC10. These fields were chosen because they
hold a real hit, so this measures chance rates in crowded-enough fields, not the population rate
(WBC10 measured that on WBC9).

**3. PS1.** As WBC10: Pan-STARRS DR2 (`II/389`) within 3″ of C's DR4 position propagated to the PS1
mean epoch; CONSISTENT if the residual from the propagated position is < 200 mas and (the proper
motion lever ≤ 300 mas or the residual is smaller than with zero motion); dec < −30° is NO_COVERAGE.

**4. SIMBAD.** A 3″ cone around C at J2000 on the CfA SIMBAD TAP mirror. Recorded: main id, object
type, number of references. An entry whose identifiers include a WDS, CCDM or double-star designation
of C makes it `CATALOGUED_SIMBAD`. If SIMBAD does not answer for a star after retries, that star is
`SIMBAD_PENDING`, never "uncatalogued".

**Final tiers.** `NEW` = not catalogued by 1 or 4, SIMBAD answered, recovered in 2, not `BUSY_FIELD`,
and PS1 CONSISTENT or NO_COVERAGE. Otherwise the first failing reason is recorded. Framework-only
targets keep their label; the decoy test establishes co-motion, not which law binds them.

No deposit follows from this lane without a separate decision from Carl.
