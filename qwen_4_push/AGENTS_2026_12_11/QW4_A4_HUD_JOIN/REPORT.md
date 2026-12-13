# QW4_A4_HUD_JOIN RESULT: the G10c FRD1/HCR1 join is EMPTY — and it is empty by construction, not by an identifier typo

**Words.**

| question | word |
|---|---|
| the eight sealed FRD1 objects x HCR1's 105 HUDs, at 10.000 arcsec | **JOIN EMPTY** (N = 0 pairs; E = 1.98e-6 expected random pairs; P(0) = 0.999998) |
| what the emptiness is | **a sample partition, not a coordinate or identifier failure**: within Leisman+2017's 115-row parent table, the 105 is exactly the complement of the FRD1 objects (115 = 105 + 9 FRIDA-labelled + AGC 114905), and the parent table holds no duplicate entry that could alias |
| G10c, for the join route | **OPEN (no overlap to grade)** — and, separately, the join could never have decided it: an eight-object join resolves 0.239 dex at 2 sigma against a 0.10 dex line |
| the record's G10c gate word | unchanged by this lane: FXG10's **NO ROUTE / FAILS** verdict and the 10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO tally stand; this lane changes no gate word |

Criteria `FROZEN_CRITERIA.md` committed alone at d7b4da9e38, before any script, hash or number. Code and departures
(D0-D6) committed at 5171ce2761 and 5aab505633, before the final run. Information only: adopts nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED. Footings canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2
are never pooled — this lane touches no velocity, so no footing enters any number here.

## 1. What was asked and what was done

A4 asked for the FRD1/HCR1 join to be reconciled on the sky, with the matches hashed before any velocity is
read and the estimator frozen before the velocity columns are touched. Astra's audit had found **zero exact AGC
identifiers in common** between FRD1's eight graded objects and HCR1's 105 HUDs (`astra_63_push/AUDIT.md`,
section G10c) and named the remedy.

This lane:

1. read both catalogues and their frozen invariants (FRD1's sealed table and PREDICTION.md; HCR1's criteria,
   result and row table; HIW1's chain table);
2. took the eight sealed objects' J2000 positions from FRD1's own committed input transcriptions (Leisman+2017
   Table 1 for seven of them, Janowiecki+2019 Table A for AGC 198477) and the 105 HUDs' positions from the
   Leisman+2017 VizieR table (J/ApJ/842/133 Table 1) by AGC number;
3. matched on the great circle at the frozen radius 10.000 arcsec, with the expected random-match count from a
   frozen local density (kNN, k = 10) and a frozen bounding-box density;
4. hashed the matched set (and the empty set) and only then reached the phase gate;
5. reported the emptiness with its statistics, and reconciled the emptiness structurally against the parent tables.

Only identifiers and sky positions were used. The column allow-list is enforced by the loaders, which parse a named
list of columns and never build a row containing any other column: no W50, cz, V_c, Delta, mass or radius value of
any catalogue was parsed into any object or used in any computation in this lane (control K5, and the phase gate
prints `velocity columns read: NONE`).

## 2. The join table (identifiers hashed)

Radius 10.000 arcsec, frozen in `FROZEN_CRITERIA.md` section 4 before any separation was computed: 10 arcsec is
10x the worst quoted catalogue position error (AGC/SDSS astrometry, about 0.1-1.0 arcsec) and 1/21 of the ALFALFA
beam (3.5' x 3.8' FWHM), so a duplicated object under two identifiers cannot escape it while two distinct HI
sources in the parent catalogue cannot sit that close.

| sealed FRD1 object | sha256("FRD1:AGC<n>") prefix | position source | nearest 105-HUD | separation | pairs within 10" |
|---|---|---|---|---|---|
| AGC 121790 | dbdba689e07519bb | leisman_mrt | AGC 123953 | 6227.590" (1.7299 deg) | 0 |
| AGC 189096 | dded74dce64f0118 | leisman_mrt | AGC 182467 | 33456.479" (9.2935 deg) | 0 |
| AGC 198477 | d114102af89fb686 | janowiecki_A (sexagesimal) | AGC 198452 | 14248.609" (3.9579 deg) | 0 |
| AGC 226721 | dd11649a572b6381 | leisman_mrt | AGC 227878 | 29124.736" (8.0902 deg) | 0 |
| AGC 238961 | 7430dd9361a1d159 | leisman_mrt | AGC 238764 | 21328.753" (5.9247 deg) | 0 |
| AGC 238984 | 6fefdc0758d760b6 | leisman_mrt | AGC 232008 | 16912.223" (4.6978 deg) | 0 |
| AGC 242019 | daa32868facc856e | leisman_mrt | AGC 249428 | 3096.024" (0.8600 deg) | 0 |
| AGC 258576 | cdb352f888674a8f | leisman_mrt | AGC 258600 | 11817.339" (3.2826 deg) | 0 |

- **The frozen matched set.** `sha256("FRD1SET:AGC121790,AGC189096,AGC198477,AGC226721,AGC238961,AGC238984,AGC242019,AGC258576")`
  = `f56e02b827c6dcd06bed96c8fd1afd6092270d14b758233a7cb1e29f080d049` (prefix `f56e02b827c6dcd0`).
- **The frozen matched pair set is the empty set**: `sha256("")` =
  `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`, recomputed by the run and equal to the
  constant written into the criteria before the read. There are no pair hashes to publish.
- Source files: positions from `closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/leisman2017_table1_mrt.txt`
  and `.../inputs/janowiecki2019_tableA_rows.tex`; HUD positions from `real_research/data/alfalfa_huds_leisman2017.tsv`;
  membership from `closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv`. Hypothesis set: J2000 positions as
  transcribed, theta = 10.000 arcsec, all 105 HUDs and all 8 sealed objects carrying a position (K2).
- AGC numbers are printed beside their hashes only because they are already public record content (FRD1's sealed
  table and HCR1's table); the hash is the frozen handle the lane was required to produce, and no personal
  identifier appears anywhere in this lane.

## 3. Match statistics

**S1 observed.** N = 0 pairs, N_obj = 0 distinct sealed objects matched, at theta = 10.000 arcsec.

**Sensitivity grid** (frozen; N(theta) must be non-decreasing — control K6 PASS):

| theta | 1" | 3" | 10" | 30" | 60" | 210" (one ALFALFA beam) |
|---|---|---|---|---|---|---|
| N pairs | 0 | 0 | 0 | 0 | 0 | 0 |

**S3 how far apart they actually are.** The closest of the eight sealed objects to any of the 105 HUDs is AGC
242019 at **3096.024 arcsec = 0.860 deg** — 310x theta_match and 15x the widest radius on the sensitivity grid
(210", one ALFALFA beam). The 105 HUDs' own internal nearest-neighbour distances are min 1207.482", 5th percentile
3114.411", median 12730.395" (3.536 deg): the catalogue's own separation scale is thousands of arcsec, so 10
arcsec is a loose radius for this sample, not a tight one.

**S2 expected random-match count** (frozen, two densities; the primary is the one that maximises E, i.e. the one
that makes the emptiness hardest to claim):

| density | value | E at 10" | P(0) = exp(-E) |
|---|---|---|---|
| kNN k = 10 at each sealed object (primary) | rho_i 0.0031 to 0.0163 deg^-2 (d_10 13.27 to 30.41 deg) | **1.977922e-06** | 0.999998022 |
| k = 5 / k = 20 (sensitivity, no word) | — | 2.224910e-06 / 1.723127e-06 | — |
| bounding box (sensitivity) | A = 10471.03 deg^2, rho = 0.010028 deg^-2 | **1.944620e-06** | 0.999998055 |

So **0 observed against about 2e-6 expected**: the empty result is entirely unremarkable, and it is not a
near-miss that a slightly larger radius would rescue. The two densities agree to 2 per cent even though one is
local and one is global.

**S4 duplicate-entry scan** (the only way a real pair could exist). HUD-HUD pairs within 10 arcsec: **0 of the
105** and **0 of Leisman's 115**. The parent table has no duplicate sky entry, so no alias partner exists for any
sealed object.

## 4. Why the join is empty: the sample partition, in exact arithmetic

The parent catalogue is Leisman+2017 Table 1, **115 AGC rows**. The record's chain table
(`closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv`) has **114 rows = 105 `HUD` + 9 `FRIDA`**, and the
single Leisman row missing from it is **AGC 114905**, which the record carries as a separate resolved row.

| test (frozen) | statement | measured | threshold | result |
|---|---|---|---|---|
| T1 | set sizes | \|L\| = 115, \|H\| = 105, \|F\| = 9 | exactly 115/105/9 | PASS |
| T2 | H and F disjoint | \|H ∩ F\| = 0 | 0 | PASS |
| T3 | H and the FRD1 objects in L disjoint | \|H ∩ D_all\| = 0 | 0 | PASS |
| T4 | what L has beyond H and F | L \ (H ∪ F) = {AGC 114905} | exactly {114905} | PASS |
| T5 | D = F ∪ {114905}, as frozen on the eight graded | \|D\| = 7, F \ D = {103435, 198540} | equality | **FAIL (as frozen)** |
| T5' | the same statement on the twelve FRD1 objects (D1) | \|D_all\| = 10, D_all \ F = {114905}, F \ D_all = ∅ | equality | PASS |

T5 is a defect of the frozen text, not of the data: F is HIW1's nine `FRIDA` rows, which include two FRD1 objects
that the sealed grading excludes by inclination — AGC 103435 (i = 30 deg) and AGC 198540 (i = 27 deg). The
statement holds for FRD1's twelve. It is printed both ways and neither version changes N = 0 (see DEPARTURES D1).

**The arithmetic that closes the question.** 115 = 105 + 9 + 1, and the nine `FRIDA` rows are FRD1 objects. So,
within Leisman's table, the 105-HUD class **is** the complement of the FRD1 sample. Zero exact ID overlap is not a
data gap to be repaired: it is the sample design. No radius can produce a pair except through a duplicate
catalogue entry, and S4 shows there is none.

## 5. Where the eight sealed objects actually live on disk

| sealed object | parent catalogue on disk | position identity | on the record's 105-row chain? |
|---|---|---|---|
| AGC 121790 | Leisman+2017 Table 1 | 0.000" | yes: HIW1/HCR1 `FRIDA` row |
| AGC 189096 | Leisman+2017 Table 1 | 0.000" | yes: `FRIDA` row |
| AGC 198477 | Janowiecki+2019 Table A (HUDs-B) | 0.000" (only source) | **no** — not in the 105, not in the nine |
| AGC 226721 | Leisman+2017 Table 1 | 0.000" | yes: `FRIDA` row |
| AGC 238961 | Leisman+2017 Table 1 | 0.000" | yes: `FRIDA` row |
| AGC 238984 | Leisman+2017 Table 1 | 0.000" | yes: `FRIDA` row |
| AGC 242019 | Leisman+2017 Table 1 | 0.000" | yes: `FRIDA` row |
| AGC 258576 | Leisman+2017 Table 1 | 0.000" | yes: `FRIDA` row |

The "position identity 0.000 arcsec" column is a **provenance identity check, not an independent measurement**:
FRD1 transcribed those rows, so the positions are the same numbers by construction. It does confirm that the AGC
numbers in FRD1's sealed table and in the record chain name the same sky objects, which is what an alias hunt
needs.

**Eight sealed objects resolve as 7 + 1**: seven are already carried on HCR1's chain, under the `FRIDA` class
label, and one (AGC 198477, from Janowiecki's broad HUDs-B sample) is on no row of that chain. AGC 114905 — an
FRD1 object that the sealed grading also excludes, at i = 31 deg — is the tenth member of the partition and is
carried separately (RTG10/UDP1/RAW10).

Record context for the seven carried rows, **quoted and not recomputed here** (HCR1's own frozen chain,
`closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md`, "Reported beside the word"): the nine-FRIDA-row leg reads
canonical J corner −0.220 [−0.473, **−0.074**] and alt −0.258 [−0.512, −0.112] against the same −0.10 line —
canonical upper reaches, alt does not. That leg is reported and is **not** in HCR1's word, and this lane does not
recompute it: recomputing it would re-score record rows without adding a new sample.

## 6. The frozen estimator, and why the join could not have decided G10c even if it were full

`FROZEN_CRITERIA.md` section 6 froze E1a (the joined rows alone) and E1b (pooled with the 105) on HCR1's chain,
line −0.10 dex, with a pre-registered power floor **N_min = 46** derived from the published per-row scale 0.27 dex
(HIW1 `S_INC_HUD`), not from any data read here:

| N rows | sigma_median = 1.25 x 0.27 / sqrt(N) | 2 sigma resolution | against the 0.10 dex line |
|---|---|---|---|
| 8 (the most this join could ever produce) | 0.119 dex | 0.239 dex | cannot resolve it |
| 20 | 0.075 dex | 0.151 dex | cannot resolve it |
| 46 (the floor) | 0.050 dex | 0.100 dex | just resolves it |
| 105 (the record's HUD statistic) | 0.033 dex | 0.066 dex | resolves it |

**An eight-object join has N_max = 8 < N_min = 46: no outcome of it could have scored the G10c row.** This is
stated before the read, and it is the second, independent reason the join was never the instrument that decides
G10c. With N = 0 neither E1a nor E1b is applied; the phase gate prints `velocity columns read: NONE`.

## 7. Controls and MUTATE

Controls (`join_qw4_a4.out`; measured value and threshold stated separately):

| control | measured | threshold | result |
|---|---|---|---|
| K1 matcher identity (FRD1 self-join) | 8 pairs, max separation 0.000000" | exactly 8 pairs, all 0.000" | PASS |
| K2 row resolution | 8/8 sealed and 105/105 HUDs carry a position | 8/8 and 105/105 | PASS |
| K3 hash determinism | hashlib == `shasum -a 256`; sha256("") == the frozen constant | equality | PASS |
| K4 frozen form (50,000 draws at 10") | 0 hits; 0.0972 expected | 4 Poisson sigma | **VACUOUS** (no power at the frozen radius; DEPARTURES D2) |
| K4' powered (1,000,000 draws at 600", theta-padded box A = 10590.31 deg^2) | 821 hits, rate 8.2100e-04 per draw vs analytic 8.6522e-04; ratio 0.9489 ± 0.0331 | \|ratio − 1\| ≤ 0.1325 (4 sigma) | PASS |
| K5 column allow-list | every field read is in {AGC, RAJ2000, DEJ2000, agc, ra, dec, galaxy, footing, graded, name, set, kind} | subset of the frozen allow-list | PASS |
| K6 radius monotonicity | N = 0 at 1/3/10/30/60/210" | non-decreasing | PASS |
| K7 phase order | phase 1 complete and recorded; `velocity columns read: NONE` | no velocity read before the hash | PASS |

K4' also gives the cross-check that matters for S2: the Monte Carlo rate implies a total expectation at 10 arcsec
of **1.824e-06**, against S2's box value 1.945e-06 (about 1.5 sigma apart) — the frozen expectation is right.

MUTATE (`join_qw4_a4_mutate.out`, exit 0 when the three content twins are caught and the 0-radius control reads
as stated in D5):

| twin | planted | measured | must be | result |
|---|---|---|---|---|
| M1 true pair inside the radius | copy of AGC 121790 at +3.000" Dec, fresh AGC 999001 | 1 pair, (121790, 999001, 2.9999999999999356") | caught at 3.000" | **CAUGHT** |
| M2 off-sky decoy | copy at +30.000" Dec, fresh AGC 999002 | 0 pairs at 10", 1 pair at 60" (29.999999999999968") | not matched at 10", matched at 60" | **CAUGHT** |
| M3 duplicate entry (the alias case) | exact 0.000" copy, fresh AGC 999003 | 1 pair at 0.0" | caught at 0.000" | **CAUGHT** |
| M4 zero-radius control (D5: the frozen sentence is ill-posed — `s = 0.0 <= 0` keeps an exact duplicate) | — | 0 pairs on the real catalogues at theta = 0; the exact duplicate, and only it, pairs at theta = 0 | 0 on real; radius inclusive at equality | **CONTROL OK (D5)** |
| baseline | — | N(real) = 0 before and after every injection | unchanged | PASS |

The baseline after mutation is unchanged at N = 0, so the twins confirm the matcher rather than disturbing the
result.

## 8. What this means

1. **The join is empty and there is nothing to grade.** The eight sealed objects and the 105 HUDs are two
   complementary partitions of one parent catalogue. Astra's ID test was right and its remedy is now executed: no
   coordinate alias exists, and the expected random-match count at the frozen radius is 2e-6, so the emptiness is
   not a matter of a radius being too small.
2. **The emptiness is not a loss of signal, and it is not a repairable data gap.** The 105-row statistic is not
   "missing" the eight: it was built as its complement. Appending or substituting the eight would change the
   statistic (Astra's audit says so explicitly), and E1b marks that as reported-only for the same reason.
3. **G10c stays OPEN for the join route**, and the join was never able to decide the row anyway: N_max = 8 against
   a floor of 46 rows for the 0.10 dex line. The row's actual content is carried elsewhere and is unchanged —
   HCR1's 105-HUD corner STANDS on both footings (−0.422 [−0.502, −0.285] canonical, −0.459 [−0.540, −0.323] alt),
   AGC 114905 stays far below the line in HCR1 and reaches it in RAW10 only at the −1 sigma end of an optical axis
   ratio the same lane calls unconstraining, and the nine-row FRIDA leg's 95 % upper ends are −0.074 canonical and
   −0.112 alt. FXG10's NO ROUTE verdict and the tally are untouched by this lane.
4. **One real gap is left and it is named**: AGC 198477 is the one sealed object with no row on the record's chain
   (`FRIDA` has nine rows; the sealed eight include 198477 and exclude 103435 and 198540). It cannot be added from
   disk, because FRD1's Janowiecki transcription carries no W50 for it (FRD1's PREDICTION.md table prints the
   ALFALFA W50 / 2 sin i entry as n/a for that galaxy), and HIW1's chain needs a width to reach V_c.

## 9. Remaining open steps, named

- **O1. A chain row for AGC 198477.** Needs its published ALFALFA W50 (and r_h) transcribed, then the same
  forward model. Data transcription, not a join; without the width the object cannot enter the statistic.
- **O2. The eight as predictions, not as a join.** FRD1's sealed grader runs once, on the first FRIDA paper with
  rotation curves for at least four galaxies at i >= 35 deg. That is the only instrument that scores the eight as
  a sealed prediction, and it is untouched here.
- **O3. E1a/E1b stay prospective.** If a future catalogue release puts a genuine duplicate entry within 10 arcsec
  of a sealed object, the frozen estimator in `FROZEN_CRITERIA.md` section 6 applies — with the power floor stated,
  and with E1b labelled a statistic change that needs an owner decision.
- **O4. Not this lane's business but adjacent**: the 105-row HUD statistic itself (HIW1 -> RAW10's 91-row rebuild)
  and the FRIDA leg's inclusion in or exclusion from HCR1's word are owner decisions.

## 10. Reproduction

```
python3 -I -B join_qw4_a4.py            # 7 s, exit 0, writes join_qw4_a4.out + QW4_A4_HUD_JOIN_results.json
python3 -I -B join_qw4_a4.py --mutate   # 1 s, exit 0, writes join_qw4_a4_mutate.out + ..._mutate.json
```

Outputs committed with this report: `join_qw4_a4.out` (sha256 8b18b4868bb3751d0e8d4d0ed984d241784b1c5f947f56665862a9e2149a0ec4),
`join_qw4_a4_mutate.out` (4c87f22b48c884ce2a8ba09320e0f7d02c0f3a54fa1ad5826c91187c48fa9e12),
`QW4_A4_HUD_JOIN_results.json` (3ca40f135f3f92c828ffe62cc2b047e6e2860260093428fe91f3a9a328c2d946),
`QW4_A4_HUD_JOIN_mutate.json` (9ae6fd0b94aa0a2cda4c26ffc028fc3731c56d722aba2db4e5b8486371fa5b3a).
Single process, `nice -n 15`, one BLAS thread, no large files, no network, data on disk only. The two JSON files
carry the termination line as a `termination` field, since a JSON document cannot end with a free-text line; every
text deliverable (`FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, the `.py`, both `.out` files)
ends with it verbatim.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
