# DATA-ASSUMPTION AUDIT — what the failing rows actually rest on (2026-12-14)

Companion to `COMPLETION_LEDGER_2026_12_14.md`. The question: are the non-PASS words resting on
external numbers (published values, calibrations, selections) that could be wrong? Every claim
below cites a committed lane or a named paper; no gate word moves here.

Convention (RAW13's ledger): **RAW** = instrument-level product; **OURS** = a step the record
wrote and can rerun; **EXTERNAL** = a number/product a data team made with its own model or
calibration inside. Audit the EXTERNAL steps.

## 1 · G13a — the gas normalisation (the biggest crack in the card)

The verdict moves about **27 in Z per dex of gas mass** (ZN4's own cells: gas +0.005 ->
Z +4.408/+4.074; gas +0.111 -> Z +1.532/+1.342; f* 0.034, h 0.672/0.686).

- **What the record uses.** Mgas500 = eRASS1 catalogue MGAS500 (Bulbul et al. 2024, MBProj2D
  forward model) x 10^0.005, where +0.005 +- 0.017 is **GS4's pointed X-ray offset** measured on
  pointed XMM/Chandra samples: 45 clusters, **4 of them in M3**.
- **RAW13 (2026-12-09) rebuilt the same gas from the raw eRASS1 DR1 photons** (110 tiles,
  4.5 GB; own free-free + swept line emissivity; no HSE, no NFW, no catalogue temperature):
  d = lg(raw gas / catalogue MGAS500) = **M1 +0.186 +- 0.022, M2 +0.128 +- 0.009, M3 +0.116
  +- 0.006** at the catalogue's own R500. The same route on X-COP's XMM gas reads +0.010 dex.
  With the raw gas (V1, record outer slope 2.777): **G-OUT-M3 Z = +1.32 / +1.14 (KiDS-1000,
  f* 0.034) — under the line Z <= 2.** Frozen word NOT EVALUABLE (the K1 plant recovers d but
  not the outer slope; the slope is not the lever: V2 record gas + raw slope still reads +4.26).
  One sweep crosses: line emission + free-bound at 45% of free-free (d +0.074 -> Z +2.35/+2.11).
- **KLC1 (2026-12-09)** re-read the shear side on KiDS-Legacy (deeper): **Z +3.663 / +3.379**
  with the record gas (not FRAGILE). The miss shrinks ~0.7 in Z on the deeper release.
- **Unresolved conflict.** GS4's pointed sample says catalogue + 0.005; the raw photons of the
  109 lensing clusters say catalogue + 0.116. The candidate explanation RAW13 names: unresolved
  X-ray emission from faint AGN and member galaxies below eRASS1's detection limit (it would
  raise d more for fainter clusters — M1 > M2 > M3 matches). Also unswept: the emissivity line
  fraction, and the K1 outer-slope failure.
- **What is academic here.** That the pointed X-ray-bright sample's gas scale (4 clusters in
  M3) applies to the 109-cluster lensing stack, and that the forward-modelled catalogue
  MGAS500 is unbiased at 0.1 dex. Both are EXTERNAL. The record's FAILS sits on them.
- **Close path (lane).** Adjudicate the gas scale: APEC emissivity in place of the analytic
  line fraction; forward-model/subtract unresolved AGN + members in the M3 stacks; run the raw
  route on GS4's own pointed clusters. If d_M3 survives near +0.1, G13a reads Z <= 2 on
  KiDS-1000 (and the Legacy shear + raw gas combination, not yet computed, would read lower
  still) -> **PASS**. If d_M3 falls to ~+0.05, the record's gas stands and G13a stays FAILS.

## 2 · G11a — the isolation of the lens sample (a 2026-12-11 paper says the datum is an artefact)

- **What the record grades.** G11a is form B against **B21's raw ESD around photometrically
  isolated galaxies** (KiDS-1000), at 0.5-1.1 and 1.3-2.7 Mpc. FBR1 CENTRAL: 0.5-1.1 Mpc
  short **+0.077 / +0.074 dex (3.3 / 3.2 sigma)**; 1.3-2.7 Mpc over **-0.671 / -0.673 dex
  (15 sigma)**; chi^2 547 / 549 on 48 dof.
- **B21's own mocks (Brouwer et al. 2021):** photo-z errors raise the isolated sample's signal
  by ~30% at R > 0.3 Mpc; they restricted their model tests to R < 0.3 Mpc. The record's two
  graded bins are exactly the flagged regime.
- **Li et al., arXiv:2612.18036 (submitted 2026-12-11):** DESI DR1 BGS spectroscopic isolation
  + DES Y3 / DECADE lensing. Spectroscopically isolated galaxies have **declining** rotation
  curves (slope b = -1.43 +- 0.55 x 10^4 km^2 s^-2, 2.6 sigma); NFW preferred over SIS at
  6.1 sigma (full fit), SIS rejected at 4.5 sigma in 0.3-1 R/Mpc; dense environments flat/rising
  (+0.68 +- 0.44); LOW-HIGH slope difference -2.04 +- 0.64 (3.2 sigma); injecting KiDS-scale
  photo-z errors into the spectroscopic sample flattens the curve (paired slope difference
  3.2 sigma) and **75.5% of the noisy-branch "isolated" lenses fail spectroscopic isolation**.
- **What it does to the numbers (arithmetic from FBR1's committed cells, no re-run).** A 30%
  lower datum at 0.5-1.1 Mpc: logA = +0.077 - 0.114 = -0.037, sigma = 0.0233 -> z = -1.58
  (inside 2 sigma: that group would pass). At 1.3-2.7 Mpc: logA = -0.671 - 0.114 = -0.785,
  sigma = 0.045 -> z = -17.4 (still fails) — but the record's own audit (FBR1 AMENDMENT A2) says
  this group is driven by the measured-neighbour term a1, part of it double-counted under
  rule 5; with the two-halo term in its place the same group reads 0.14 dex short.
- **Cuts both ways.** The paper's SIS rejection is a rejection of the flat outer curve; form B's
  deep-MOND limit is SIS-like. So a selection-corrected datum may kill form B's outer claim
  rather than save G11a. That is exactly why it must be graded by a frozen lane.
- **Close path (lane).** Pre-register a G11a selection-channel re-grade on a spectroscopically
  isolated sample (Li et al. profiles; or D11a when KiDS-Legacy/Euclid land), with the a1 vs
  two-halo treatment fixed in the criteria first. The number to beat: 0.5-1.1 within 2 sigma
  AND 1.3-2.7 within 2 sigma with chi^2 p >= 0.01.

## 3 · G2 / G15 — the wide-binary estimator dispute is already resolved against the academic claim

- **DLC1** ran the record's frozen estimator on Devine's published DR4 Tier 1 catalogue inside
  the record's domain (4,132 pairs, 79% already in the record's sample):
  **gamma-hat = 1.1700 +- 0.0500 (canonical) / 1.1625 +- 0.0525 (alt)** — 0.7 / 0.1 sigma from
  the record's registered 1.1375 / 1.1575, and **3.4 / 3.1 sigma_fit above Newton**.
  So the published Newtonian reading is not from cleaner pairs in this domain: it comes from
  the published estimator, or from its pairs outside 2-30 kAU (62%, untested).
- The block is not an academic datum: it is the record's own systematic floor sigma_sys(b) =
  0.0412 / 0.0300 (a rung spread, ladder-driven; QW10_G15_SIGMA: floor irreducible). Canonical
  needs sigma_sys(b) below 0.0269 for any label. Nothing external to blame.

## 4 · G16 — the pulsar error bars are too small to grade anything

- **DPS1's 24 accelerations** (Donlon+2025) at 1e-13 m/s^2, precision/sigma 0.0075. The record's
  pre-registered grade: chi^2/N 11.94-13.35 (p <= 8.8e-47), with **Newton lowest at 11.79** —
  every model is excluded by the quoted errors; the errors dominate.
- Shape statistic S(R1,EF) = 0.495 against the line 2.0 -> NO SEPARATION.
- **KZD1** (self-built vertical Jeans K_z from Gaia DR4, 825,362 rows): K_z(R0,1.1) = 72.0
  +- 1.6 stat +- 14.1 total; the **parallax-bias term dominates** (12.4 in K_z); no verdict,
  LEVEL against LCDM's predicted halo on every row.
- So the academic inputs that carry the row are the published per-pulsar acceleration errors
  and distances. A sample with honest errors (D16, blind, independent) is the only clean test.

## 5 · G10c — the HUDs are Newtonian in their own resolved cubes; this one is real

- **RHC1** (2026-12-09): 9-11 HUDs with Gault+2021 VLA cubes fitted by a 3-D forward model:
  median Delta **-0.79 / -0.83** (deeper than the single-dish -0.55 / -0.59); paired shift
  -0.28 dex, the wrong direction for an artefact; bare-Newton median +0.14 (the HUDs sit near
  Newtonian gravity from their baryons alone).
- The distance channel: g_obs = V^2/R ~ 1/D while g_N = G M_b/R^2 is distance-independent for
  fixed flux and angular size -> a 2.6x distance error would be needed to close a 0.42 dex gap.
  Not plausible.
- No academic assumption to blame: the HUDs are a genuine empirical anomaly for form B.

## 6 · G0b — theory only

theta-sector has no period (QW15 `no_period_functional`); POSTULATE-P declared (A =
0.01692958116 / 0.01853029632, 2.720%). No datum involved.

## 7 · What to swing, in order

1. **G13a gas adjudication** — the one lane that can flip a gate word with the record's own
   data on disk (raw eRASS1 photons already extracted under RAW13's `raw/`, 4.5 GB). Kill: if
   the raw excess vanishes under APEC emissivity + AGN/member subtraction, the record's gas
   stands and G13a keeps FAILS.
2. **G11a selection-channel lane** — pre-register first; grade on a spectroscopically isolated
   sample; fix the a1/two-halo treatment in the criteria. Expected to cut against the flat
   outer curve; run it because the record's datum is exactly the one the 2026-12-11 paper
   attacks.
3. **G13a on KiDS-Legacy shear + raw gas** — not yet computed anywhere; KLC1's Legacy cells
   with the record gas are +3.663 / +3.379; RAW13's raw gas on KiDS-1000 is +1.32 / +1.14.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
