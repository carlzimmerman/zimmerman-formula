# WBC5 — widened co-moving companion search in the 8,769 DR4 wide-binary cones (2026-12-17)

Criteria frozen and committed alone before any result: `FROZEN_CRITERIA.md` (commit 63e94d6800).
Lane id is WBC5 because WBC2, WBC3 and WBC4 already exist in `closure_2026_12_16/`.

## Verdict

**No new uncatalogued, physically bound companion survives.** Widening WBC1's search in depth
(G < 22), in reference star (A and B tested separately, including pairs dropped by later cuts)
and in kinematic window (v_rel − 2σ_v < v_esc) adds exactly one reliable, bound third star to
WBC1's seven: the faint WBC1 candidate 1903325477461834624 (pair 2747). It is uncatalogued in
every lookup, but it fails the claim-grade parallax test (ϖ/σ = 2.5) and sits in the regime where
the decoy control produces chance matches at the same rate, so it stays a **low-confidence
candidate, not a claim**. BD+17 3346 C (WBC1, published) is reproduced and not re-claimed.

## Counts (`WBC5_counts_by_decoy.csv`, decoy 0 = real)

| step | T0 (WBC1 twin, G<20) | T1 (G<22) | T2 (A and B refs, physical window, G<22) |
|---|---|---|---|
| cones / neighbour rows | 8,769 / 5,734,681 | same | same |
| kinematic rows (unique stars) | 54 (28 pair-star rows, 26 pairs) | 5,904 (3,336) | 1,315 (743) |
| reliable rows (DR4 flags) | 14 | 31 | 21 |
| reliable + bound: rows / pairs | 14 / **7** | 16 / 8 | 16 / 8 |
| of which claim-grade quality Q | 6 pairs | 6 pairs | 6 pairs |
| marginal (bound only within 2σ_v) | – | – | 5 rows (3 stars) |

* **T0 reproduces WBC1 exactly**: the same 28 (pair, third-star) rows in 26 pairs, and after
  reliability + bound the same 7 pairs (1890, 4121, 5208, 5421, 5762, 6157, 7515) with identical
  source ids. Using the orbit-aware criterion alone at G < 22 gives 744 unique stars (WBC1 quoted 751).
* **DR4 reliability is the bottleneck.** Of the 3,337 unique stars in T1 ∪ T2, ESA TAP
  (`gaiadr4.all_source_astrometry`, all 12,035 ids of real + decoy selections fetched, 2026-12-17)
  returns 3,306 with `unreliable_astrometry = True` and 14 with `in_gaia_source = False`
  (quality_flag 8); only 17 are reliable. Median G of the T1 ∪ T2 set is 21.17.
* The 8 reliable + bound stars are the 7 WBC1 companions plus 1903325477461834624. The 3 marginal
  stars (pairs 6487, 7715, 653) are all G > 20.7 with ϖ/σ < 2.4 and bound ratios 1.6–3.1: not candidates.
* Q fails for 7515 C (RUWE 6.59; catalogued anyway, WDS 14462-3058) and for 2747's star (ϖ/σ 2.5).
* Second-component companions: testing B as its own reference (T2B) finds no reliable bound star
  that the nearer-component tests miss. Pairs dropped by later cuts are inside the 8,769 cones
  (1,353 of them not in `wide_binaries_dr4.csv`); none adds a reliable bound companion.

## Chance-alignment control (`WBC5_control_summary.csv`, `WBC5_decoy_hits.csv`)

The whole selection (kinematics, DR4 flags, bound test) was re-run with the reference proper motion
shifted by 10 and 20 km/s in ±RA, ±Dec (8 decoys per cone = 70,152 decoy cones).

* Reliable + bound decoy matches: 6 stars in 6 decoy sweeps → **8.6 × 10⁻⁵ false positives per cone**
  (0.75 expected per full 8,769-cone sweep). For the WBC1 G<20 twin: 1.4 × 10⁻⁵ per cone
  (0.125 expected); real T0 finds 7, all catalogued or confirmed.
* Five of the six decoy matches are faint stars with ϖ/σ < 1.7; the sixth has RUWE 11.
  **No decoy match passes claim-grade quality** (0 in 70,152 cones; 95% upper limit 4.3 × 10⁻⁵
  per cone, < 0.37 expected per sweep).
* Reliable co-movers with ϖ/σ < 5: 10 in the real cones vs 15.1 mean per decoy sweep — no excess
  of faint co-movers over chance. The pair-2747 star belongs to this population.
* Its own cone has 0 decoy matches (2 kinematic rows in the real cone, 9 across the 8 decoys).

## Faint WBC1 candidate: Gaia DR4 1903325477461834624 (pair 2747)

Host pair: 1903325516118347136 / 1903325516118348160 (G 15.39 / 16.92, ϖ 4.09 / 4.11 mas,
d ≈ 244 pc; in `wide_binaries_dr4.csv`; the A–B pair is listed in El-Badry, Rix & Heintz 2021).

| quantity | value |
|---|---|
| G, BP−RP (DR4) | 20.915, 5.21 (BP 24.67: noise-dominated) |
| ϖ (DR4 5-p) | 3.10 ± 1.23 mas (ϖ/σ 2.5); dpar vs A 0.80σ, vs B 0.82σ |
| μ (DR4) | (3.93 ± 0.41, −10.32 ± 0.39) mas/yr; Δμ vs B 0.23 ± 0.40 mas/yr |
| quality | RUWE 1.015, AEN 0, ipd 0, 44 transits / 25 visibility periods, reliable flags |
| separation | 63.6″ from B = 15,480 AU; 72.0″ from A = 17,610 AU (projected, at 244 pc) |
| bound ratio | v_rel/v_esc = 0.26/0.36 = 0.73 vs B (0.77 with a photometric M_C ≈ 0.12 Msun instead of the clipped 0.23); 1.26 vs A |
| DR2 / DR3 | same source_id; 2-parameter solutions only (no parallax/PM); DR2 position −7.5/+4.7 mas from DR4 back-propagated; DR3 0.1 mas (shares transits, not independent) |
| Pan-STARRS DR2 | objID 150453403018195441, 60 detections, epoch 2012.31: r 22.07, i 20.18, z 19.23, y 18.71 (i−z 0.95 = mid-M); position 9 mas from the DR4 back-propagation |
| catalogues (2026-12-17) | WDS, SUPERWIDE, ER21, ER18, Tian+2020: no entry for this star (ER21 lists A–B only); SIMBAD: nothing within 3.2″; DR4 NSS: no entry for A, B or the star; skydex: no mention |

**Status: uncatalogued, low-confidence candidate (not claimed).** Reasons: parallax is only 2.5σ,
the PM agreement is set by 0.4 mas/yr errors (not a sharp test), the bound test passes against B
only (A gives 1.26), the separation is 15–18 kAU, and the decoy control shows that reliable
faint co-movers occur by chance at the rate observed. The epoch and PS1 checks confirm the star
exists at the expected positions with M-dwarf colours; they cannot test common motion at this PM
precision. Gaia DR5 parallax (~2× better) would decide it.

## Novelty lookups and their verification (`WBC5_novelty_status.csv`)

Run on all 8 reliable + bound stars, 2026-12-17. Each path was checked on a known system:

| lookup | path | positive control |
|---|---|---|
| WDS `B/wds/wds` | VizieR CfA asu-tsv, positions + sep/PA secondaries | 4121 C = WDS 04236-0534; 5208, 5421, 6157, 7515 C also matched |
| SUPERWIDE `J/ApJS/247/66` | VizieR CfA, Gaia-id and position match | 1890 C, 5208 C, 6157 C (id match) |
| Tian+2020 `J/ApJS/246/4` | VizieR CfA | 1890, 4121, 5421, 6157 C (id match) |
| El-Badry & Rix 2018 `J/MNRAS/480/4884` | VizieR CfA | 5762 A–B, 5208, 7515 host pairs listed |
| El-Badry, Rix & Heintz 2021 `J/MNRAS/506/2269` | VizieR CfA | 2747 A–B listed (no WBC1 C is in ER21) |
| SIMBAD | CfA TAP, cone + `Gaia DR2/DR3 <id>` identifiers | 4121 C = BD−05 897; 6157 C = HD 31130; 7515 C = HD 129927B |
| Gaia DR4 NSS | ESA TAP: two_body_orbit, acceleration_astro, multiplicity, resolved_pair, resolved_pair_orbit | 7515: nss_multiplicity links A with C |
| skydex.org | `llms.txt` + 8 wide-multiple finding pages | 5762 C found (the WBC1 entry "BD+17 3346 C") |

All 7 WBC1 companions come out catalogued (5762 C only through its own WBC1 skydex entry), the
expected result. The pair-2747 star has no match in any lookup, with every lookup succeeding.

## What failed (recorded separately from "no match")

* `vizier.cds.unistra.fr` and `simbad.cds.unistra.fr` returned an HTML page instead of data on
  every try this session; all VizieR/SIMBAD results come from the CfA mirrors.
* The CfA VizieR mirror failed transiently for 2 of 8 targets in one run; re-run minutes later
  succeeded. An earlier SIMBAD "FAILED" for 5208 was a parsing bug on empty results (fixed; re-run
  gives NO_MATCH, as in WBC1).
* An ESA TAP `LIKE` scan over `nss_multiplicity.related_sources` timed out; dropped, because each
  group member has its own row and the source_id query covers A, B and C.
* skydex data files (e.g. the 12,758-triple catalogue behind "Gaia DR4 Wide-Triple Orbital
  Coherence") are hosted on GitHub, outside the allowed hosts, and were not fetched. That sample
  is built from DR4 `nss_resolved_pair` + ER21 + WDS, which are checked directly.
* Not checked this lane (WBC1 checked them for its seven): NESSI, Moschella+2022,
  González-Payo+2023, Chae local catalogue, Pittordis & Sutherland 2023.

## Caveats

Projected separations and 2-D velocities only (the bound test is necessary, not sufficient); no
radial velocity for the faint star; masses from `mass_of_MG`, clipped at M_G = 11.1 (≥ 0.23 Msun),
which makes v_esc larger for faint stars, i.e. the bound test lenient for them; the decoy shift
changes the velocity-space density slightly (10–20 km/s off the host), so the false-positive rate is
an estimate, not exact.

## Files

| file | content |
|---|---|
| `FROZEN_CRITERIA.md` | criteria, committed before results |
| `WBC5_search.py` | stages `select` / `flags` (ESA TAP) / `grade`; large work files go to a temp dir |
| `WBC5_novelty.py` | novelty lookups (VizieR, SIMBAD, DR4 NSS, skydex) |
| `WBC5_counts_by_decoy.csv` | counts per track for the real run and the 8 decoys |
| `WBC5_control_summary.csv` | false-positive rates and expected chance counts |
| `WBC5_decoy_hits.csv` | the 6 reliable + bound decoy matches |
| `WBC5_reliable_bound_and_marginal.csv` | the 8 reliable + bound stars and the marginal rows, all metrics |
| `WBC5_novelty_status.csv` | per-star, per-lookup MATCH / NO_MATCH / FAILED with evidence |
| `WBC5_faint2747_epoch_ps1.csv` | DR2/DR3/DR4 positions and PS1 DR2 detection of the faint candidate |

Reproduce from the repository root (needs network for the flags stage):
`python3 closure_2026_12_17/WBC5_more_companions/WBC5_search.py --stage select` then `--stage flags`,
`--stage grade`. Information only; adopts nothing; changes no gate word.
