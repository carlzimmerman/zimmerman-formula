# Gaia DR4 and the relativistic theory: the verdict page (2026-12-03, evening)

Written at the owner's request ("finish my relativistic theory using gaia data"; he chose "Gaia verdict page"). This page
copies words; it computes nothing, freezes nothing and adopts nothing.

**Sources.** Every word below is the lane's own frozen word, taken from:
- the verified lane ledger `DR4LED2_lane_ledger/LEDGER_2026-12-03_v2.md`: 97 rows, every word re-checked against its
  result file at its origin commit, 0 mismatches;
- the closing entry draft `../closure_2026_12_02/DR4CL1_dr4_closing_entry/DR4_CLOSING_ENTRY.md`;
- the result files of lanes that landed after the ledger, named where used.

kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical / alt). Rule 6 and P9 stay ADOPTED. Cold dark energy is a
gravitating field component, never a particle. Nothing here says the data favour form B or LCDM.

## The answer in four sentences

1. **Gaia DR4 cannot finish the relativistic theory.** Form B (the v3s action at P9) stands at 9 PASSES, 6 FAILS and 1
   NOT DECIDED. None of the six fails (G0, G2, G8, G10, G11, G13) is a question DR4 can answer, except G2, which FAILS as
   frozen because it is the bare law's wide-binary band.
2. **DR4 did not break form B, and it did not separate it from LCDM.** Every registered Gaia word is UNDECIDED, LEVEL or
   NOT DIAGNOSTIC. For the Milky Way, that is what the forecasts frozen before the data said.
3. **The wide-binary excess points at the data, not at gravity.** The post hoc lanes find it already below 2 kAU, where
   every model predicts Newton, and find it sitting in the fainter, redder, higher-RUWE stars.
4. **What keeps the relativistic family open is rule 6, an adopted rule, not derived.** "Completing the relativistic
   theory is a derivation problem, not a data problem" (DR4CL1, section 3).

## Registered Gaia words (criteria committed before the DR4 data)

| test | word, canonical / alt | the numbers | where |
|---|---|---|---|
| Wide binaries, 250 pc (gate G15) | **UNDECIDED / UNDECIDED** | gamma-hat 1.1375 (sigma 0.0629) / 1.1575 (sigma 0.0572); form B and LCDM both predict 1.000 | REL-WB; results DOI 10.5281/zenodo.24763220 |
| The once-only R statistic | **UNDECIDED** | R 1.1033 +- 0.1590 on 435 pairs; a kill needs R >= 1.477 | REL-R |
| Wide binaries, 250-500 pc shell (replication) | **UNDECIDED / UNDECIDED** | gamma-hat 1.0525 / 1.0450 on 13,111 new pairs; neither replicates nor refutes the 250 pc size | DR4CS1 |
| Milky Way curve, sealed rows | **every row NOT DIAGNOSTIC** | | REL-MW (MWB1) |
| Milky Way curve, like for like against LCDM's predicted halo | **LEVEL / LEVEL** | vector chi^2 7.72 vs 7.24 (canonical), 7.01 vs 7.24 (alt) | REL-MW (LFL1) |
| Every DR4 prediction in the record, scored as history | wide-binary label read as **UNDECIDED** | | DR4HIS1 |

## Milky Way lanes (form B against LCDM's halo predicted in advance)

| test | word | where |
|---|---|---|
| kappa from the DR4 curve | kappa = 1/2 is **INSIDE** the envelope on both footings (0.4675-0.7350 / 0.3875-0.6075) | KAP1 |
| Vertical force K_z | **NO VERDICT** for form B, **LEVEL** against LCDM's halo, every row | KZD1 |
| Outer halo slope (RR Lyrae, 20-80 kpc) | **LEVEL (FRAGILE)** on both footings; the BHB tracer run is still pending | OCR1 |
| The Sun's acceleration from the quasar glide | **PREDICTED HALO PREFERRED** on both. The red team then found the glide 20-28 % above every direct V_c^2/R0 for every model; read against direct V_c it is **LEVEL** | QAC1 + red team |
| Joint odds over four probes | **LEVEL / LEVEL** | DR4MJ1 |
| Newtonian control on 3,327 resolved pairs | **PRIMARY PASS** | RPC1 |

## The wide-binary excess (post hoc, information only; moves no registered word)

- **Below 2 kAU:** the excess is already present at 0.3-2 kAU, +0.0377 +- 0.0063 (6.0 sigma), where form B, LCDM and the
  bare law all predict Newton (DR4SX1).
- **Star properties:** an ARTEFACT FINGERPRINT at 4.7-11.2 sigma. The excess sits in poorer astrometric fits (excess
  noise z 11.2, IPD harmonic amplitude 7.8). The brightest third sits near Newton, about +0.01 +- 0.009 (ASX1).
- **Rise against contamination level:** UNDECIDED on both footings (DR4ZX1).
- **Chance alignments:** NO WORD (DR4RC1).
- **Synthesis note:** "What carries the DR4 wide-binary excess?", published, DOI 10.5281/zenodo.24798824 (DR4XA1).
- **First-measurements note:** published, DOI 10.5281/zenodo.24808043 (DR4FIRST1).

## The relativistic sector itself

- **Parameter space:** form B's relativistic parameter space reads **OPEN / OPEN** against every data combination
  tried (RPS1).
  - RPS1 found the stiffness then adopted killed by BBN.
  - The owner has since adopted P9 (mu_K = 1e9 per Mpc, decision 2026-12-03d). P9 is the one stiffness that survives BBN
    at freeze-out, post hoc (STF1 / STF2).
  - Without rule 6 the family is **EMPTY**.
- **Completions:** seven families of completions (K, S, B, A, N, E, F) each died at a named gate (ARA3). The bare law's
  own relativistic action fails Cassini at 6.1-6.9 times the bound (ARA2, DOI 10.5281/zenodo.24782161).
- **The one piece of relativistic-theory compute not yet run:** ARA7's calibrated mutation search over concrete actions,
  against both DR4 readings. Its 14 kernel-only draws gave no survivor; **3,712 draws are NOT EVALUATED**, and the driver
  is written but untested.

## Still landing tonight, or waiting

| item | state |
|---|---|
| GFC1 globular-cluster field contrast | DR4 cones being fetched (another session). The forecast frozen before the data is 2.0-2.8 sigma, below the 3-sigma gate, so it cannot decide alone |
| ESC1 Milky Way local escape speed | criteria and script committed (3bdaeeda5f); no result yet |
| DR4EA1 epoch-astrometry companion screen | driver started 12:09 UTC, no result yet; by its own design it cannot decide a 10 % boost |
| DR4PZ1 parallax zero point through the wide-binary samples | first part out; information only |
| OCR1 BHB tracer | pending |
| MWD1 design B fetch | waits for the owner: the frozen COUNT returned 24,615,914 rows, above the frozen 20,000,000 (MWD1 D2) |

## The owner's open decisions that touch Gaia

- **The G2 / G15 wording** (`OWNER_DECISIONS_OPEN_2026-12-03.md`, item 3). Both gates are the bare law's by
  construction, so a screened theory can never pass both. The proposed wording grades G2 by the registered outcome map's
  own lines; form B would then read PASSES, reworded after the data.
- **Whether to add DR4CL1** to the bounded closure statement as a dated note.
- **MWD1's fetch** (above).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
