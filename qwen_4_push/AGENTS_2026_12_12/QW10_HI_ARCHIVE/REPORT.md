# QW10_HI_ARCHIVE · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW10_HI_ARCHIVE/`. Criteria `FROZEN_CRITERIA.md` committed **alone** at
`660b4a4af9`, before any script, number or output existed in the folder. Runs of record:
`scripts/qw10_scan.py` → `qw10_scan.out` + `qw10_scan.json` (107 s); `scripts/qw10_reading.py` →
`qw10_reading.out` + `QW10_HI_ARCHIVE_results.json` (288 s); `twins/qw10_twins.py` → `twins/qw10_twins.out` +
`twins/qw10_twins.json` (exit 0). Departures D1-D15 in `DEPARTURES.md`; every input pinned in `SOURCES.md` and
by sha256 in the run output.

Information only: adopts nothing, changes no gate word, edits no record file and no sibling lane. kappa = 1/2,
the share 5.41 and L* are FITTED. Footings never pooled. No network. Every number below is printed by a
committed script.

## 1 · The word

**NO-DATA.** The deep archive search finds no resolved 2-D HI observation of any HUD of the 105 beyond the ten
QW9_G10C_HI_READING already counted, and no measured distance for AGC 114905.

| test | measured | D10c's requirement | verdict |
|---|---|---|---|
| HUDs of the 105 with a resolved 2-D HI inclination **and** a >= 2-node curve (strict) | **10** | >= 12 | SHORT by 2 |
| the same with >= 1 node (permissive) | **11** | >= 12 | SHORT by 1 |
| AGC 114905's measured inclination | **PRESENT** (25 +- 4 to 37.7 +- 4.2 deg; five sources) | present | PASS |
| AGC 114905's **measured** distance | **ABSENT** — 78.7 +- 1.5 Mpc is cz + a 150 km/s peculiar-velocity model; 76 +- 5 is explicitly "Hubble-flow" | measured distance | FAIL |

Both counts and the clause are recomputed every run from the committed tables and the printed inventory
(K3; `QW10_HI_ARCHIVE_results.json` N_strict 10, N_permissive 11, shortfall 2/1). The archive scan contributes
**0** new admissible HUD objects.

G10c's gate word is untouched: FXG10's **NO ROUTE / FAILS** and the 10 PASSES / 4 FAILS / 2 NOT DECIDED /
1 NO-GO tally stand. This lane reads D10c's datum; it does not regrade G10c.

## 2 · What was searched, and what it holds

- **Every FITS in the repository, tracked or untracked: 24,134 files**, all header-parsed, **0 unreadable**.
  **34 carry a spectral axis**; 152 more have NAXIS >= 3 without one (143 Legacy DR10 optical cut-outs,
  STOKES planes, astropy test data). Every spectral cube is printed with path, dimensions, CTYPE3, OBJECT,
  BUNIT, size and tracked/untracked status (`qw10_scan.out` section 1).
- **The 34 spectral cubes are:** the **11 Gault+2021 VLA HUD cubes** (10 of the 105 + AGC 114905), the **3
  LITTLE THINGS SPARC-control cubes** (DDO 154, DDO 168, DDO 87), the **5 further AGC 114905 record
  reductions** (CUBE_CD x2, RAW_CUBE x2, one void-run line-subtracted cube — six AGC 114905 cubes in total),
  **3 NGC 5557** tidal-dwarf products, **4 NGC 5023 / UGC 8286** HALOGAS/WHISP products (two NGC 5023 cubes
  and UGC 8286 in two formats), **7 ALMA VUDS COSMOS** products (6 spectral cubes + 1 continuum), and one
  CASA test cube. Only the ten Gault HUD cubes resolve to rows of the 105; every other cube fails A1 with its
  reason printed.
- **The archive tarball `HIimages.tar.gz` has 12 members and 11 FITS cubes** — exactly the 11 on disk. No
  twelfth cube is inside it.
- **The astra corpora: 10,401 files, 9,428 text files read** (`astra_63_push/` 89; `astra_goal_2026_11_03/` 231;
  `astra_goal_2026_11_05/` 3,359 of which 2,437 text and 922 binary/checkpoint skipped, D8;
  `deepseek_push/astra_spawn_ideas/` 6,722). No corpus holds a resolved 2-D HI product for a HUD of the 105:
  `astra_63_push` mentions AGC 114905 only in G10c context, the 2026-11-03 corpus has no HUD kinematics, and
  the 6,722-file astra-spawn measurement corpus is work orders (AGC 114905 in 330 files, TRGB in 33) with no
  executed result and no number not already on the record (D9).
- **The Gault+2021 paper source and figure set were found on disk** (`raw/2101.01753/VLAHUDs.tex` plus its
  figure set and bibliography, untracked): it names the twelfth target and states why no twelfth cube exists —
  section 3.

## 3 · The exact absence statement, and the twelfth target

> The record does not hold D10c's deciding datum. Its entire archive holds resolved 2-D HI interferometric
> velocity fields with a measured inclination and at least two rotation-curve nodes for exactly **ten** HUDs of
> the 105 — **AGC 122966, 219533, 229110, 238764, 248937, 248945, 334315, 748738, 749251, 749290** — the ten
> rows of the eleven public Gault+2021 VLA cubes that are rows of the 105, fitted twice on record (RHC1 v1 and
> FMX1 v5b), plus one further HUD only as a single outer-ring ROT-ONLY speed (**AGC 748816**, permissive only).
> D10c requires twelve: the shortfall is two on the strict reading and one on the permissive reading. The
> twelfth Gault+2021 target is **AGC 198596**, and it has **no reduced product anywhere**: the paper states
> "we were unable to recover an image of AGC~198596 ... One of the three C configuration observations of this
> source was corrupted and unusable, and the other two observations had extreme RFI, such that over 60 % of the
> data had to be flagged in both observations." The VLA programme 17A-210's ten further HUDs (AGC 198596,
> 229110, 238764, 248937, 248945, 334315, 748738, 749251, 749290, 122966) have a committed frozen criteria file
> and **no measurement**; HIP1's sixteen targets are frozen **before any resolved data exist for them**; and
> every other resolved-HI product in the repository — MALS AGC 748816 (one node), Shi+2021 AGC 242019 (seven
> rings but not a row of the 105), Siljeg+2024's seven, Mirashi+2026's six channel-map widths, FRIDA I's twelve
> Sigma_HI profiles, WALLABY/SPARC, and RAW10's 91 single-dish rows — is not a row of the 105, not a rotation
> curve, or has no velocity at all. AGC 114905's measured inclination is present; its distance is a flow value,
> not a measured one.

**The twelfth target is named, and its absence is the paper's own** (the lane's one substantive archive find;
it closes QW9's open step O2). Gault+2021's observation table has 12 rows: 11 with a measured flux, rms and
beam, and AGC 198596 with `--`, `--`, `--`; the paper's text says "our 11 sources"; its inclination and
HI-properties tables have 11 rows; the public archive has 11 cubes. So no twelfth cube can be recovered from
this programme, and the count cannot reach 12 from the archive.

## 4 · The AGC 114905 clause

Measured inclination, five sources on record: **25 +- 4 deg** (the record's own C+D reduction, RAW_CUBE S1),
**31 +- 2** (MP2024 deep optical + HI), **32 +- 3** (MP2022), **35.7 +- 5.7** (RHC1 v1), **37.7 +- 4.2**
(FMX1 v5b). PRESENT.

Distance, every candidate on disk classified: **78.7 +- 1.5 Mpc** — MP2024 converts cz to a luminosity
distance and adds a 150 km/s peculiar-velocity model (its own text: "We convert this velocity to redshift and
then to luminosity distance ... assuming a potential peculiar velocity of 150 km/s ... results in a distance
of 78.7 +- 1.5 Mpc"); **76 +- 5** — MP2022's "(Hubble-flow) distance"; **76 Mpc for this object** — Gault+2021
Table 3, "Distances calculated from ALFALFA flow model"; **75.7 +- 2.3** — a catalogue flow value; **68 +- 13**
— Lelli 2024's MOND-fit preferred distance; **77.2** — HCR1's grid value. None is primary. TRG1 found no
TRGB/Cepheid/SBF/SN/maser distance for any HUD or FRIDA object in NED-D, CF4 or EDD. ABSENT.

## 5 · The reading on the admissible data (D10c section 5(b), frozen statistic)

Base chain: HCR1's J corner (`hcr1.json`); baseline per-row Delta: HCR1's committed `hcr1_table.csv`; the
substitution replaces, per admissible object, only the measured inclination and only R_t (FMX1 v5b's two
nodes, QW9's two-node estimator); 4000-resample bootstrap seed 11; both footings never pooled.

| reading | footing | 105-row median | 95 % | upper end vs -0.10 |
|---|---|---|---|---|
| **R1 measured i + measured R_t (primary)** | canonical | **-0.3472** | [-0.4666, **-0.2454**] | **STANDS** (0.145 short) |
| | alt | **-0.3861** | [-0.5049, **-0.2836**] | **STANDS** (0.184 short) |
| R1b measured i, R_t held at J | canonical / alt | -0.3517 / -0.3884 | [-0.4638, -0.2429] / [-0.5016, -0.2808] | STANDS / STANDS |
| R1-cube FMX1 i + this lane's cube R_t (information) | canonical / alt | -0.3472 / -0.3861 | [-0.4512, -0.2279] / [-0.4897, -0.2664] | STANDS / STANDS |
| R1-morph this lane's i_morph + cube R_t (information) | canonical / alt | -0.3771 / -0.4150 | [-0.4887, -0.2679] / [-0.5261, -0.3057] | STANDS / STANDS |
| V2 published HI-m i + measured R_t (5 rows) | canonical / alt | -0.4045 / -0.4429 | [-0.4996, -0.2826] / [-0.5380, -0.3204] | STANDS / STANDS |
| V3 RHC1 v1 i + measured R_t | canonical / alt | -0.3771 / -0.4150 | [-0.4925, -0.2740] / [-0.5305, -0.3115] | STANDS / STANDS |
| R2 permissive (+AGC 748816, 1 node) | canonical / alt | -0.4221 / -0.4590 | [-0.5008, -0.2811] / [-0.5383, -0.3197] | STANDS / STANDS |
| **R3 information: the resolved subset alone (n = 10)** | canonical / alt | -0.2527 / -0.2905 | [-0.5311, **+0.1229**] / [-0.5695, **+0.0847**] | REACHES / REACHES |
| **R4 AGC 114905's own interval** | canonical | **-0.7190** (s 0.11904) | **+2 s -0.4810**; i 29/33 -0.6665 / -0.7676 | **STANDS** |
| | alt | **-0.7577** (s 0.11904) | **+2 s -0.5196**; i 29/33 -0.7052 / -0.8063 | **STANDS** |

- **K12 = 0.0**: the lane's R1 reproduces QW9's committed primary reading exactly (median and both interval
  ends, both footings). The baseline is not re-invented; it is re-run.
- **R3** reaches the line only because ten objects cannot exclude -0.10 at 2 sigma — a power statement, not a
  pass; the record's two known biases (width-chain reads ~1.19x high; tilts are the weakest link, TLT1) point
  the same way and are not new here.
- **R5, information only, quoted not recomputed:** FMX1 -0.580 / -0.619 (NOT EVALUABLE); RHC1 -0.788 / -0.827
  (NOT EVALUABLE); HRC1 15 rows -0.550 +- 0.178 / -0.583 +- 0.206 (NOT EVALUABLE).

So even if the datum were present, D10c's PASS branch would be unreachable on this data: the 105-statistic upper
ends (-0.245 / -0.284) and AGC 114905's +2 s ends (-0.481 / -0.520) all stand below -0.10. The word is
nevertheless **NO-DATA**, because the datum is absent; the reading is reported with its numbers and is not a
re-grade.

## 6 · Cube extraction to D10c's definition (the ten HUD cubes and AGC 114905)

Every spectral cube resolving to a HUD of the 105 or to AGC 114905 was loaded with the record's own
`fm.load_cube`, masked at 3 sigma, moment-mapped, morphology-fitted (q0 = 0.15) and ring-fitted on the record's
node grid (`qw10_reading.out` section 4; D5 on the method's limits):

- **All ten HUD cubes** yield a non-empty mask, positive moment-0 flux, >= 3 velocity nodes (3-8), and a
  moment-0 morphology fit; **six of the ten** yield an identifiable R_t from their own first two nodes
  (V2/V1 1.24-1.82); four (AGC 219533, 229110, 749251, 749290) have a non-identifiable two-node ratio
  (0.64-3.43) and hold R_t at J in the R1-cube variant, flagged.
- **The moment-0 inclinations run high** (36.7-90 deg against the committed kinematic 19.4-65.5 deg; AGC
  238764's q = 0.03 gives 90 deg) and two curves contain a mid-curve sign flip — the extraction is a
  first-moment ring fit, not the record's 3-D forward model, and its limits are stated, not tuned (D5).
- **AGC 114905's cubes**: the Gault cube gives 1-9 km/s at 3-16 kpc, the record's C+D cubes 0-4 km/s, and the
  void-run line-subtracted cube 6-29 km/s at 4-22 kpc, with i_morph 20-42 deg — against the record's 3-D fit
  ~23 km/s; a resolution/forward-model limit, not a new measurement.

The extraction's role is a completeness check: it demonstrates that the archive's HUD cubes are exactly the ten
already on record, and that no cube hides a further HUD. It does not replace the record's fits, and the
primary reading uses them.

## 7 · Controls and twins

`qw10_reading.out` section 5: K0 1.4e-14 (line 1e-12); K1 per-row max 5.0e-5 and medians/ends exact to 1e-4;
K2 6.1e-15; K3 105 / 10 / 11 / floor 12 / shortfall 2-1, QW9's baseline reproduced; K4 4.8e-2 (1-dp CSV);
K5 exact (-0.7265 / -0.7652, s 0.11904); K6 26 input files hashed; K7-K8 pass; K9 24,134 FITS parsed
(independent recount 24,134), 0 unreadable, 34 spectral cubes classified; K10 all four corpora visited; K11
every HUD cube >= 2 nodes and positive moment-0 flux; K12 0.0. **All pass.**

`twins/qw10_twins.out`: **T1-T6 all CAUGHT, C1-C6 all pass, exit 0.** The twins are: the eleven Gault cubes as
twelve (A1 fails on AGC 114905); the paper's twelve targets as twelve (AGC 198596 has no image, A2/A4); the
LITTLE THINGS cubes as HUDs (A1); the moment-1 PNGs as curves (A4); the flow distance as measured (clause);
channel-map widths / FRIDA profiles as kinematics (A2/A3/A4). The controls show the same code path reads a
synthetic twelve as twelve, a TRGB as MEASURED, the node rule and the membership rule correctly.

## 8 · What this changes, and what it does not

- **Changes no gate word.** FXG10's NO ROUTE / FAILS and the tally stand. G10c is read here, not regraded.
- **Adds no data.** No fetch, no cube, no paper value that is not already on the record. The Gault paper source
  and the paper's tables are untracked provenance only; no number of theirs enters a graded value.
- **Closes one open step from the previous lane:** QW9's O2 ("identify Gault+2021's twelfth target") — it is
  **AGC 198596**, and it has no reduced product. The archive's 11 cubes are the paper's 11 usable sources.
- **The two missing HUDs do not exist in the archive.** There is no route from this repository to D10c's floor
  of 12 without new observations.

## 9 · Remaining open steps, named

- **O1. Restore the 17A-210 measurement sets and run RAW_CUBE2's frozen pipeline.** Ten HUDs; the union with the
  ten Gault-resolved HUDs would still need one more (AGC 198596 has no Gault image), unless the 17A-210 ten add
  two or more new ones. Needs Carl's NRAO request.
- **O2. CLOSED (this lane).** Gault+2021's twelfth target is AGC 198596; it was observed but never imaged
  (one observation corrupted, > 60 % of the other two RFI-flagged). No twelfth cube exists.
- **O3. AGC 114905's distance.** Needs a TRGB (HST/JWST) or another primary; the flow value 78.7 +- 1.5 Mpc and
  the "Hubble-flow" 76 +- 5 are not measured distances.
- **O4. The owner's decision on counting flow distances as "measured", and on counting 17A-210 data as D10c**
  (flagged by RAW_CUBE2 and HIP1; neither is this lane's call).
- **O5. Tilt measurement at >= 5 beams** remains the systematic that would make any future D10c reading
  decisive (TLT1).
- **O6. Any further resolved-HI route must be new observations**, not archive recovery: FRIDA II's kinematics,
  WALLABY/MIGHTEE high-resolution follow-ups, or a new VLA/MeerKAT programme on the 105.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
