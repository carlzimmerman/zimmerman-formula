# GLN1 deposit kit: the Gaia DR4 quasar glide against the circular-orbit acceleration at the Sun (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Nothing is deposited. Zenodo has never been contacted from this kit, and no token has been read.
Drafted 2026-12-04 at the coordinating session's request. That request is not permission to publish. Publishing is the
owner's act and needs his separate word, recorded as below. An independent review and a second reference check are still
to come.

**The note.** `GLN1_quasar_glide_2026.pdf` (4 pages): "The Gaia DR4 Quasar Glide and the Circular-Orbit Acceleration at
the Sun: a Quantified Excess". It re-states numbers from QAC1 (the record's DR4 glide), QAC2 (where the excess lives), QAC3
(the Gaia Collaboration's paper, PROVISIONAL), QAC4 (prior art, PROVISIONAL), MWD1 (the record's own DR4 V_c(R0), a
self-built curve), DR4MJ1 and MWR1 (where the record uses the glide). It makes no new measurement; every number is read by
`GLN1_sources.py` at the public commit 38e43279fa (origin/main), each blob equal to the disk bytes. Its own arithmetic
(differences, per cents, quadrature errors, sigma distances, one unit conversion) is recomputed by the audit and
certified in Lean. It compares no theory of gravity; QAC1's model-band labels are deliberately not printed. Frozen word
printed first: QAC2 NO WORD (split and release test; supplementary joint fit NO WORD). A NEW standalone record if
published, related to DR4FIRST1 (10.5281/zenodo.24808043) and DR4XA1 (10.5281/zenodo.24798824), as WBD1 is.

Headline (1e-10 m/s^2; R0 = 8.178 kpc): record glide 2.668 +- 0.049 (stat); record V_c^2/R0 2.093; printed expectation
2.212 (6.98 +- 0.12 km/s/Myr); Collaboration a_X 2.681 +- 0.063 (8.46 +- 0.20 km/s/Myr). Differences +27.5 % (S 11.7,
M 6.9, F 4.3 sigma), +20.6 % (M 6.9, F 3.6), +21.2 % (M 6.3, F 3.6), +28.1 % (M 6.6, F 4.2). Treatments: S statistical
only; M every stated measurement error; F M plus QAC1's 4 % model floor.

## Rebuild and check

From the repository root (Python, tectonic with its cache, and the Lean project `fable_independent_2026/lean_2026`, which
is used unchanged):

    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_build.py            # -> BUILD: FINAL
    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_audit.py            # -> AUDIT: PASS (after commit)
    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_audit.py --twin     # every twin bites
    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish_refusal_test.py

## What the owner would write to publish

1. Read the note and the checks below.
2. Create `closure_2026_12_04/OWNER_DECISION_YYYY-MM-DD_GLN1_ZENODO.md` (in that folder; dated on or after the kit's last
   commit) holding exactly this line and nothing that negates publishing (no "do not", "not yet", "hold off", "wait",
   "withdraw"):

       DECISION: publish the quasar glide note GLN1 on Zenodo

3. Commit that file by itself, after the kit's last commit.
4. `python3 -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish.py --owner-permission-recorded <file> --check`,
   then the same with `--publish`.

**The gate cannot tell who wrote a decision file**: every commit in this repository carries the same git identity, so an
agent could write a file that passes. The owner must write the decision file himself, or approve its exact text, before it
is committed.

## What a person must check before any publication

1. **References.** One PROVISIONAL web look-up (QAC4), read through a summariser; the note prints each entry of QAC4's
   per-entry table with QAC4's own label (READ ON THE PAGE / PARTLY READ / NOT FOUND) and the fields QAC4 records. No
   second reference check has been run for GLN1 yet. The owner's own read of the Gaia DR4 glide paper (arXiv 2612.06165),
   the EDR3 paper's expected value (6.98 +- 0.12 km/s/Myr, Sect. 3), Bovy's V0, and each quoted sentence is needed.
2. **The Gaia acknowledgement** is printed as WBD1 prints it (from the DR4 credit page via WBD1C's REFCHECK.md); the two
   Gaia reference lines are WBD1's. No DR4 data DOI is printed (none was found for WBD1).
3. **The record's V_c(R0)** is from a curve self-built by this project and moves one-for-one with the frame's v_y; say so
   wherever the note is quoted.
4. **The repository's address is not printed** (it contains an account name). Naming it is the owner's choice.
5. **Author block and licence** are copied from WBD1's metadata and note (cc-by-4.0); confirm.

## Choices and what is left out

- QAC1's frozen labels compare model bands (form B and a predicted halo); the brief forbids any statement that favours or
  disfavours a theory, so the note says those labels exist and are not part of it, and prints none of them. DR4MJ1's model
  odds are left out for the same reason; only its frozen reason for leaving the glide out of the carrying joint is quoted.
- QAC1's RED_TEAM.md literature values (Eilers 229.0, GRAVITY + Sgr A* 234.8 / 236.3, the "DR4 self-built 229.2 +- 9.8")
  are from memory and are not used; the record's expectation is MWD1's later V_c(R0) row.
- The vertical and azimuthal glide components are printed as information only; no expectation is compared for them.

## Where the source files read differently (report only)

1. QAC1 RED_TEAM.md quotes the DR4 self-built curve as V_c = 229.2 +- 9.8 km/s at 8.178 kpc; MWD1's later information row
   gives 229.81 +- 0.20 (stat) +- 3.44 (syst). The note uses MWD1's.
2. QAC4 labels the Gaia DR4 astrometric-solution paper (arXiv 2612.03167) "NOT FOUND on the page (search excerpt only)"
   (for the specific 5 uas/yr sentence); QAC3 read its abstract and HTML in parts. The note prints QAC4's label.
3. QAC3: the paper's CRF4 has 2,827,696 sources against QAC1's 2,827,692 rows read; cause not known.
4. QAC4: secondary sources differ on Xu et al. 2012's error (0.32 / 0.4) and Titov & Lambert 2013's amplitude (6.4 / 6.3);
   Akhmetov et al.'s pixelised Galactic amplitude is 5.595 +- 0.105 in its table and 5.594 +- 0.110 in its Sect. 4.2.
5. QAC4 marks the record's bar term (1-2 % of the radial force, RED_TEAM.md) DIFFERS from the page (0.6-1.3 %, azimuthal),
   and Eilers et al.'s systematic DIFFERS (record 2 %; page 2-5 %, under 3 % at the Sun).
6. QAC4's lane arithmetic (+21.2 %, 6.3 sigma for a_X against 6.98) equals the note's third row under M (certified in Lean).

## Files

`FROZEN_CRITERIA.md` (committed alone first), `GLN1_sources.py`, `GLN1_note_body.tex`, `GLN1_build.py` (-> facts, TeX /
PDF, Lean and mutant, compile outputs, metadata, archive, manifest, `GLN1_commit_map.json`), `GLN1_audit.py`,
`GLN1_publish.py` (gates copied from WBD1_publish.py), `GLN1_publish_refusal_test.py`, and their outputs.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
