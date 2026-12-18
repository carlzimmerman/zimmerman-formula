# WBC16 — verification of the WBC15 uncatalogued third stars: FROZEN CRITERIA

Frozen 2026-12-18, before any catalogue match, Pan-STARRS, SIMBAD, literature or decoy result of this lane
was computed. Committed alone before any script or number. Information only; adopts nothing; changes no gate word.

**Targets.** `WBC16_targets.csv` (sha256 `11505ccce108203ecba19f60f511d45e54d3b907bf74843c7a412c9a791c49ba`): the 118 third stars that DeepSeek's WBC15 sweep lists as
novel (`wbc15_novel.pkl`, sha256 `59e41cab…807a`, all 61 chunks, finished 2026-12-18 18:43 UTC): 107 tier
`clean_pending_simbad` (Newtonian-bound in projection), 11 `framework_only`. WBC15's hosts are single Gaia DR4
sources with an astrometric acceleration solution (`nss_acceleration_hosts_5_10.csv`, sha256 `46708471…db7e`,
parallax 5–10 mas), so each host is itself an unresolved binary. In the target table sid_A = sid_B = the host.
WBC15 already applied novelty by Gaia id, a 5″ WDS cone around C and a 3″ González-Payo cone.

**What was already seen.** Before this charter, an exploratory parallax check of the 118 was run and its count
seen (115 pass rule 0 below). No other check had been run.

**0. Parallax (WBC14 addendum B, adapted).** Host parallax and error from the host table (the NSS acceleration
solution); companion parallax and error from Gaia DR4 `gaia_source`. Pass if host ϖ/σ ≥ 10, host ϖ ≥ 4.5 mas,
companion ϖ/σ ≥ 5, and |ϖ_C − ϖ_host| / √(σ_C² + σ_host² + 0.05²) < 3. A failure is `PARALLAX`.

**1. WDS by host and separation.** As WBC14 check 1, with the single host as X: every WDS entry within 60″ of
the host's position propagated to J2000; matched if |sep2 − θ_HC| ≤ max(1.0″, 0.15 θ_HC) and |pa2 − PA(H→C)| ≤ 15°.
A matched target is `CATALOGUED_WDS`.

**2. Decoy control in the targets' own fields.** As WBC14 check 2 (same cone radius 30·ϖ_host″ + 2″, same
screen, 8 decoys, same recovery and BUSY_FIELD rules), with one change for single hosts: the host mass enters
once (M_B = 0 when sid_A = sid_B).

**3. PS1.** As WBC14 check 3.

**4. SIMBAD.** As WBC14 check 4 (3″, CfA mirror; double-star designation → `CATALOGUED_SIMBAD`;
no answer → `SIMBAD_PENDING`).

**5. Literature.** As WBC14 addendum A: the Gaia DR4 and DR3 ids searched as exact strings in Zenodo, OpenAlex
and the Skydex findings; a hit is `ALREADY_PUBLISHED`; a lookup error is `LIT_PENDING`.

**Final tiers.** `NEW` = passes 0, not catalogued by 1 or 4, SIMBAD answered, no literature hit or error,
recovered in 2, not `BUSY_FIELD`, and PS1 CONSISTENT or NO_COVERAGE. Otherwise the first failing reason is
recorded in the order 0, 1, 4, 5, 2, 3. Framework-only targets keep their label.

No deposit or submission follows from this lane without a separate decision from Carl.
