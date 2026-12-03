# DR4FIRST1 READY: what it takes to publish, what the record holds, what is not ready

Nothing has been published. No outside address was contacted; no token was read. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## What the owner needs to say

One sentence in chat, for example: **"Yes, publish DR4FIRST1 on Zenodo as a new standalone record."** A session then
writes `closure_2026_12_03/OWNER_DECISION_2026-12-03_DR4FIRST1_ZENODO_DEPOSIT.md` quoting those words (it must name
DR4FIRST1 and Zenodo), commits it by itself, and runs from the repository root:

    git push                                   # first: see "Not ready" item 1 (TWV1's A2 change is local only)
    python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_build.py          # BUILD: FINAL; commit the kit (explicit paths)
    python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_audit.py          # AUDIT: PASS (15 of 15); commit DR4FIRST1_audit.out
    python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_audit.py --twin   # 7 of 7 twins bite
    python3 -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_publish.py --owner-permission-recorded <decision file> --check
    python3 -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_publish.py --owner-permission-recorded <decision file> --publish

The publish script refuses without the decision file, refuses unless the build is FINAL, the audit passes and every
deposit file is committed as it is on disk, and writes the receipt `DR4FIRST1_record.json` (DOI, md5 read back).

## What the record would contain

A new standalone Zenodo record (not a new version of any record), title "Gaia DR4: first measurements, registered and
post hoc", creators and licence as DR4XA1's, related to DR4RES1 v2.0 (10.5281/zenodo.24763220), CLS1
(10.5281/zenodo.24764103), DR5PRE1 (10.5281/zenodo.24764094) and DR4XA1 (10.5281/zenodo.24798824). Two files:

- `DR4FIRST1_gaia_dr4_first_measurements_2026.pdf` (14 pages): page one (banner, the two parts, the commit dates, the
  provisional literature scan quoted verbatim with its limits, what is already deposited), then one section per lane with
  the lane's status line, what was measured, sample, method, result numbers, EXACT word, caveats and failed twins (all
  quoted verbatim from its RESULT.md), the result file's sha256, and the commits with dates.
- `DR4FIRST1_archive_2026.zip` (76 files): each covered lane's RESULT / FROZEN_CRITERIA / DEPARTURES / addenda, the scan,
  `INVENTORY.md` with the proof for every lane, the kit, the Lean certificate (109 theorems) and its mutant with logs.

The 17 lanes covered (dates are origin/main commit dates of the result file):

| part | lane | what | result added |
|---|---|---|---|
| I | QAC1 | the Sun's acceleration from the DR4 quasar glide | 2026-12-02 |
| I | KZD1 | the vertical force K_z, self-built Jeans analysis | 2026-12-02 |
| I | OCR1 | outer halo slope (RR Lyrae) and Cepheid disc curve | 2026-12-02 |
| I | BMS1 | DR4 binary mass scale; nss_multiplicity veto | 2026-12-02 |
| I | RPC1 | Newtonian control on resolved close pairs | 2026-12-02 |
| II | DR4UG1 | one combined gamma with an empirical error | 2026-12-03 |
| II | DR4ML1 | mass scale by mass class; within-class rise | 2026-12-03 |
| II | WMC1 | DR4's own mass calibration vs the low-mass excess | 2026-12-03 |
| II | DR4UX2 | far pool 30-100 kAU with the chance-alignment cut | 2026-12-03 |
| II | DR4SC1 | why gamma-hat scatters between sub-samples | 2026-12-03 |
| II | DR4NF1 | the shell's near and far halves | 2026-12-03 |
| II | DR4AN2 | frame-consistent direction split | 2026-12-03 |
| II | DR4EST1 | anatomy of gamma-hat and r_b | 2026-12-03 |
| II | DR4KN1 | acceleration or orbital-speed scaling of the excess | 2026-12-03 |
| II | DR4RV1 | radial-velocity check of the offset | 2026-12-03 |
| II | DR4VAR1 | the registration's reported sample variants | 2026-12-03 |
| II | TWV1 | veto variants: 19 multiple-star tables, RUWE, IPD cut | 2026-12-02 (A2 2026-12-03, local) |

Already deposited and NOT repeated (proof in INVENTORY.md): the registered 250 pc result, R and the registered Milky Way
curve (DR4RES1 v2.0, with DR4AN1, ARA5, AST1, DR4HC1, DR4NZ1); the registered 250-500 pc shell DR4CS1 and DR4SX1, DR4OF1,
DR4EC1, DR4CT1, DR4FR1, DR4BF1, DR4BT1, DR4PMA1, DR4UX1, DR4CP1, DR4SR1, DR4JM1, ASX1 (DR4XA1: each RESULT.md in its archive
at the sha256 of HEAD, and the lane named or its headline printed in its note).

## Not ready, or for the owner to judge

1. **TWV1's A2 (the IPD cut) is LOCAL ONLY.** Its lane committed it (7cb04dc21f) after this kit was first built; it is not
   on origin/main. The note marks the citation LOCAL ONLY. Push, then rebuild, so the cited commit is the public one.
2. **This kit is committed locally, not pushed** (46b40d207a criteria, 34c2e58561, e9456cfe7e, 99163c3bbf, ee4a41f88d,
   def4ad6247, and the commit adding this file).
3. **Drift.** Any later edit to a covered RESULT.md, or a new DR4 measurement lane, makes the audit fail (C7 / C8) until
   the kit is rebuilt; a new lane also needs a spec entry. DR4EA1 and MWD1 have no result yet.
4. **DR4CS1 (the registered 13,111-pair shell replication) is counted as deposited**: DR4XA1's note prints its gamma-hats
   (1.0525 / 1.0450) and UNDECIDED, and its RESULT.md is in DR4XA1's archive at the same sha256. Its registered sigma
   distances are printed in no deposited text. A dedicated registered section for it, with Lean on those distances, would
   need an amendment to FROZEN_CRITERIA.md section 2; it is not built.
5. **Excluded by rule** (FROZEN_CRITERIA.md section 1): KAP1 (fit of the framework's own kappa), DR4HIS2 (re-scoring of
   predictions), DR4MJ1 (combination of other lanes), DR4TR1 (forward model), forecasts and process lanes. Including any
   of them is the owner's call and an amendment.
6. **Read before publishing:** the QAC1 section copies its lane's word verbatim ("Form B is EXCLUDED and LCDM's predicted
   halo is CONSISTENT ... PREDICTED HALO PREFERRED on both footings") beside its own red-team line "The exclusion does not
   survive that reading."; OCR1, KZD1 and DR4UG1 also carry comparison words. The note adds no word of its own.
7. **The literature scan** (DR4LIT2) is provisional (web summariser) and covered only wide binaries, low-acceleration
   gravity and the Milky Way rotation curve; it did not search the quasar glide, the vertical force or the multiple-star
   tables. The note says exactly that and claims nothing about priority beyond the commit dates.
8. Some quoted lines refer to an outside public analysis without naming it (TWV1); they are verbatim and left as they are.
9. Each build rewrites the PDF with a new timestamp (new md5); publish exactly the committed build (the gate checks it).
