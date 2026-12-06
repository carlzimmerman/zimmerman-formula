# EQN1: "One Postulate for the Galaxy Acceleration Scale" (kit README; not in the deposited archive)

**Status: PUBLISHED on Zenodo, 2026-12-06 17:46 UTC: DOI 10.5281/zenodo.24900125 (concept DOI 10.5281/zenodo.24900124), version 1.0, a new standalone record.** Published on the owner's recorded decision (`closure_2026_12_06/OWNER_DECISION_2026-12-06_EQN1_ZENODO.md`); receipt `EQN1_record.json`; the public record was read back (status published, both files' md5 and sizes equal). The folder keeps its DRAFT name. A changed text is a new version and needs the owner's own new yes.

## The owner's words (coordinating chat, 2026-12-06, verbatim)

> "how can we derive the chain back using this with the 32pi puzzle? tell me in a sentence"

> "can you please write the equation for me in a zenodo paper? also what does this mean for einstein?"

The first is answered by the chain in section 3 of the note; the note is the second.

## What it is

A 5-page note, `EQN1_one_postulate_and_the_32pi_2026.pdf`: the equation a0 = (1/2) c sqrt(G rho_Lambda) =
c^2 sqrt(Lambda / (32 pi)), boxed; the postulate in plain words (the galaxy acceleration scale is the acceleration whose
horizon, c^2 / a0, lies at twice the vacuum length L = c / sqrt(G rho_Lambda)); the chain back to 32 pi = 2^2 x 8 pi
through Einstein's rho_Lambda = Lambda c^2 / (8 pi G); the numbers on both footings (never pooled); the measured
coefficients on record, with which ranges contain 0.5 and which do not; what it predicts; what it means for general
relativity; what is and is not established; earlier statements and relatives. A postulate and its consequences, not a
derivation; the one half was first found by fitting and stays FITTED; the Gaia DR4 wide-binary label is UNDECIDED.

Title (revised after the independent review): "One Postulate for the Galaxy Acceleration Scale: a0 = (1/2) c sqrt(G
rho_Lambda), and How It Turns Einstein's 8 pi into 32 pi". The file name stem is unchanged.

**Revision.** The independent review (`REVIEW_INDEPENDENT.md`, 233e52e7e6: 3 MUST FIX, 8 SHOULD FIX, 6 NOTE) and the
coordinating session's decisions and items (a)-(f) are answered item by item in `REVIEW_RESPONSE.md`.

**Pinned commit.** Every number and quoted word is read by `EQN1_sources.py` with `git show` at origin/main
`5aec09fa8e97e2021ae64fd979d9bf7ecbd8f64e` (the local branch had diverged from origin by replayed commits; origin was
used so that every pinned line is public). Each fact in `EQN1_facts.json` carries its `path:line`, a verbatim excerpt
and the pin; `EQN1_facts_macros.tex` carries the same beside every macro, and the TeX types no number of its own.

**Inputs, stated.** c = 299792458 m/s, G = 6.67430e-11, H0 = 67400 (m/s)/Mpc, Omega_Lambda = 0.6847 (canonical) and 1.0
(alt), Mpc = 3.0856775814913673e22 m, all from `closure_2026_11_20/VNT1_oort_comets_form_b/vnt1.py` lines 7-10, whose
check K4 reproduces the record's a0 (TCN1 `RESULT.md` line 5). The light-year is c times a Julian year (a definition).

## Files and how to run (from the repository root; light: one process, seconds)

| command | what it does |
|---|---|
| `nice -n 17 python3 -I -B closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_sources.py` | reads 90 facts from git at the pin, derives 32 SI values; writes `EQN1_facts.json` |
| `nice -n 17 python3 -I -B closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_build.py` | macros, the PDF (tectonic, SOURCE_DATE_EPOCH 2026-12-06), `EQN1_archive_2026.zip`, `EQN1_archive_manifest.json`; `EQN1_build.out` ends `BUILD: FINAL`; a second run gives the same bytes |
| `... EQN1_audit.py` / `... EQN1_audit.py --twin` | `EQN1_audit.out` (11 checks; prints the Zenodo description in full) / `EQN1_audit_twins.out` (52 planted errors, each must bite) |
| `python3 closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_reader.py` | the readers' 27-line check: every number of the table and the 32 pi chain from c, G and the two densities (`EQN1_reader.out`) |
| `cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1.lean` | the Lean check: `compile.txt` (exit 0, 3 theorems, no sorry); the same for `EQN1_MUTATE.lean` gives `compile_MUTATE.txt` (exit 1, every theorem fails) |
| `nice -n 17 python3 -I -B closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_publish_refusal_test.py` | `EQN1_publish_refusal_test.out`: with no decision file present, every path refuses; no network, no token |

The archive holds `README_FOR_READERS.md`, the reader script and its output, the sources, facts, macros, TeX, build and
audit scripts, and the two Lean files with their runs (13 members, sha256 in the manifest). The deposit tooling and this
README stay out of it.

## The deposit part (as it stood before publication; published 2026-12-06, see the status line at the top)

`EQN1_zenodo_metadata.json`: title "One Postulate for the Galaxy Acceleration Scale: a0 = (1/2) c sqrt(G rho_Lambda), and
How It Turns Einstein's 8 pi into 32 pi"; creators, upload type (publication, working paper) and licence (cc-by-4.0) copied from KHS1's
metadata; version 1.0, a NEW standalone record; related identifiers ("references"): KHS1 (10.5281/zenodo.24827962),
Premise A Is a Unit (10.5281/zenodo.24752747), the June 2026 record (10.5281/zenodo.20670670). The description's first
sentence says this is a postulate and not a derivation. Two files to deposit: the PDF and the archive.

`EQN1_publish.py` is WBN1's publish script with its gates unchanged in logic (names, decision folder, decision line,
deposit files and related DOIs changed) and one gate added: the decision file's name must end `_EQN1_ZENODO.md`. It reads
the token only where WBN1's does, by the same code, and only inside its publish step. It has never been run with
`--publish`.

## What the owner would write to publish

1. Read the note and the checks (`EQN1_audit.out`, `EQN1_audit_twins.out`, `EQN1_publish_refusal_test.out`).
2. Create `closure_2026_12_06/OWNER_DECISION_YYYY-MM-DD_EQN1_ZENODO.md` (dated on or after the kit's last commit),
   holding exactly this line once, at the left margin, and nothing that negates publishing:

```
DECISION: publish the note EQN1 on Zenodo
```

3. Commit that file by itself, after the kit's last commit.
4. `python3 -B closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_publish.py --owner-permission-recorded <file> --check`,
   then the same with `--publish`.

**The gate cannot tell who wrote a decision file**: every commit in this repository carries the same git identity. The
owner must write the decision file himself, or approve its exact text, before it is committed.

## Choices made in this kit, stated

- "The June 2026 record": the top-level README lists many June 2026 records; the note cites the one its badge labels
  "Falsification Map (June 2026)", the earliest June title carrying the formula a0 = c^2 sqrt(Lambda/32 pi)
  (10.5281/zenodo.20670670, README line 962 at the pin).
- "The fold of its clock field": read as gate G0, the joint (rule 6), where the falling clock field turns into the
  standing halo; after the revision the note names the five failing gates in RTS1's words (lines 338-345).
- The footings' a0 differ by a factor 1.209 (0.082 dex): the alt value is 20.9 % above the canonical one (18.9 % of
  their mean). The note prints the factor and the half gap (0.041 dex, about 10 %), not a single percentage.
- The kernel systematic (CFG493 line 18, 0.06 to 0.09 dex; 0.417 to 0.489 is 0.069 dex) is printed as "comparable to
  the whole footing gap and larger than half of it", not "larger than the gap": its lower end is below 0.082 dex.
- The relatives table's abstract column comes from the coordinating session's reading of the four arXiv abstract pages
  on 2026-12-06; this lane had no web access and did not re-check it.
- The record's own menus already hold a Rindler horizon at L (ISO1 F2, KME1 F4, factor 1); the note says the postulate
  puts it at 2L and that this restates the factor one half rather than giving a reason for it.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
