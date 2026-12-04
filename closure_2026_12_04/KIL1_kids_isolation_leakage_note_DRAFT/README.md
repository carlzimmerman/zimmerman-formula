# KIL1 deposit kit: isolation leakage in the KiDS isolated-lens sample (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Nothing is deposited. Zenodo has never been contacted from this kit, and no token has been
read. Drafted 2026-12-04 at the coordinating session's request, after the DR4LIT4 literature scan found no outside paper
in the last two weeks that tests an isolation selection with spectroscopic redshifts. That request is not permission to
publish.

**The note.** `KIL1_kids_isolation_leakage_2026.pdf` (5 pages), "How Isolated Are Photometrically Isolated Lenses? A DESI
Spectroscopic Check and an Isolation Ladder for the KiDS Galaxy-Galaxy Lensing Signal at 0.5-1.1 Mpc". It is written to
stand on its own for a weak-lensing reader. It re-states three lanes (all `closure_2026_12_03/`) and computes no new
measurement:
- KSI1, DESI DR1 spectroscopic isolation: frozen word NO VERDICT / NO VERDICT; would-be NO POWER / NO POWER; leads only.
- KSY1, the photometric isolation ladder and the measurement checks: the frozen code reads NO VERDICT (check K2); the
  words are read under its recorded departures D1-D9.
- KSI2, the gap split by sky, brightness and redshift (POST HOC): THE GAP IS THE SAME IN BOTH HALVES, every split, both
  footings.
No registered word and no gate count changes. A NEW standalone record if published, related to FBL1
(10.5281/zenodo.24810483); never a new version of anything.

## What the owner would need to say to publish

A separate, dated owner decision file, committed by itself, named `OWNER_DECISION_YYYY-MM-DD..._KIL1....md`, that names
KIL1 and Zenodo and says to publish this note (for example: "Yes, publish the KIL1 isolation-leakage note on Zenodo").
`KIL1_publish.py` refuses without such a file (it checks the file name is a dated owner decision, that the file is
committed at HEAD unchanged, and that it names KIL1 and Zenodo), refuses unless the build is FINAL and the audit passes,
and refuses unless every deposit file is committed as on disk. The refusal test (`KIL1_publish_refusal_test.out`, 8
cases) shows that without that file Zenodo is not contacted and no token or helper is opened.

## How to rebuild and check (from the repository root, in order: build && verify && publish)

    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_build.py          # ends "BUILD: FINAL"
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py          # ends "AUDIT: PASS (10 of 10 checks pass)"
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py --twin   # ends "6 of 6 twins bite"
    caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_publish_refusal_test.py   # REFUSAL TEST: PASS
    # only after a committed owner decision file exists:
    python3 -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_publish.py --owner-permission-recorded <decision file> --check

The Lean certificate (`KIL1.lean`, 40 theorems) and its mutant (`KIL1_MUTATE.lean`, every theorem negated) are compiled
by the build with `lake env lean` from `fable_independent_2026/lean_2026`, network denied, as FBL1's `compile.txt`
records; no shared Lean project file is edited. `compile.txt` reads `exit 0`; `compile_MUTATE.txt` has an error in every
one of the 40 theorems.

## What a reviewer should check

1. Every number and word in the PDF against the three lanes' RESULT.md / json / out files (the facts file names each
   key and the sha256 of each source). In particular: that KSI1's frozen word (NO VERDICT) and would-be word (NO POWER)
   are stated before any KSI1 number, and that its numbers are called leads; that KSY1's frozen NO VERDICT and the
   departures D1, D2, D6 are stated before the ladder's words.
2. That the two accounts in section 4 are at equal strength, and that the note claims nothing beyond the lanes' words
   (title and abstract included). KSY1's lane word contains CLOSES and KSI1's unreached word contains CLOSES; the
   note's own prose avoids the forbidden verbs (audit A9 checks it with lane words removed).
3. That G11a's frozen word (FAILS / FAILS) and the host-free failure (G100 canonical, chi^2 both footings) are stated.
4. That every footing-dependent number appears for both footings. Footing-free numbers: set sizes, the bite, the
   per-bin data ratios, T0, T1, T2's amplitude, T3's sigma ratio.
5. The framework section (5): the a0 values come from LTP1's PREDICTION.md (DEPARTURES D2); the harness description
   follows FBL1's terms paragraph.
6. The "not blind" statement and the commit table (origin hashes and local twins, read by git).

## Not in the lanes (left out of the note)

- A spectroscopic test with enough lenses to read (KSI1 reads NO POWER: 4,417 against a floor of 5,000).
- A tested difference between KSI1's matched lenses (M) and W10, with an error (KSI1 calls the 0.21 dex drop an
  observation).
- An error on the mean host-free / W10 ratio at 0.5-1.1 Mpc without randoms subtracted (`r_G1M_mean` has none); an error
  on the model's +0.05 dex move for host-free lenses (RESULT.md only).
- Per-bin data ratios at 1.3-2.7 Mpc, and any 1.3-2.7 Mpc reading in the ratio data form (unstable: KSY1 D2, KSI1 D9).
- A leaked-satellite fraction for f20, f30 or HF (only CFG519's 0.223 for W10, as KSI1's criteria quote it).
- A model-side test of the counted-once rule for satellites (KSY1 names it as an example; no lane ran it).
- B21's own isolated lens list (the lanes use the record's rebuild, 181,477 against B21's 259,383).

## Statements in the lanes that looked inconsistent between files

1. KSY1 RESULT.md prints the HF drop as "-0.179 +- 0.026 (6.9 s)"; from `ksy1.json` (Delta_G1M -0.17941, sigma
   0.026247) it is 6.84 sigma (canonical; alt 6.83). The RESULT divides rounded values. The note prints 6.8 and says why.
2. KSI1 RESULT.md: "Delta_C at G1M: -0.112 +- 0.054 dex on both footings"; `ksi1.json` canonical -0.11251 (rounds to
   -0.113), alt -0.11236 (-0.112). The note prints -0.113 / -0.112.
3. KSY1 RESULT.md: "HF: host-free, no photometric host within 230 Mpc". The definition (LTP1 PREDICTION.md; ISO1
   RESULT.md section 2) is no galaxy at least 0.3 dex more massive within R_h = min(3 Mpc, sqrt(G M_b / 1e-15 m/s^2))
   projected and |Delta chi| < 230 Mpc. The note uses the definition.
4. KSY1's T2 "gap_G1M": `ksy1.json` (the frozen randoms' run) 1.2045 / 1.1947 Msun pc^-2; `ksy1_t2_d6.json` 1.1928 /
   1.1816. The same named quantity differs by about 1 %; D6/D7 do not say why. The note uses `ksy1_t2_d6.json` (its 2
   sigma bound / gap, 0.28, matches KSY1 RESULT's "28 % of the gap").
5. A reading hazard rather than an error: KSI1 RESULT.md writes W10's G1M as "+0.185 (7.5 s)" and "+0.185 +- 0.020".
   The bracket is (A - 1) / sigma_A; the +- 0.020 is the error on log A. Both follow from the same grade.

## Files

| file | what it is |
|---|---|
| `FROZEN_CRITERIA.md` | committed alone first |
| `KIL1_sources.py` | reads every number and word from the lanes' files; sha256 of each |
| `KIL1_build.py` | facts, derived arithmetic, note, Lean, metadata, archive; ends BUILD: FINAL |
| `KIL1_note_body.tex` -> `KIL1_kids_isolation_leakage_2026.tex` / `.pdf` | the note (placeholders filled from the facts) |
| `KIL1_facts.json` | values, words, texts, commits, source sha256, derived values, every printed needle |
| `KIL1.lean`, `KIL1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt` | the certificate, its mutant, both compile outputs |
| `KIL1_audit.py` -> `KIL1_audit.out`, `KIL1_audit_MUTATE.out` | audit A1-A10 and the six planted-error twins |
| `KIL1_publish.py`, `KIL1_publish_refusal_test.py` -> `.out` | the publish script (refuses without a dated owner decision) and its refusal test |
| `KIL1.zenodo.json` | metadata for a new standalone record (creators and licence copied from FBL1's) |
| `KIL1_archive_2026.zip`, `KIL1_archive_manifest.json` | every source read, each lane's criteria / result / departures, the kit; sha256 |
| `DEPARTURES.md` | departures from the criteria (append-only) |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. Adopts nothing.
