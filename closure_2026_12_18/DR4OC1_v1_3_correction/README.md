# DR4OC1 version 1.3: a correction to the Gaia DR4 pre-registration, prepared for deposit

2026-12-18, rechecked and extended 2026-12-22. **Status: PREPARED, NOT DEPOSITED.** Nothing here has been sent to Zenodo. A deposit needs Carl's dated
decision file, committed on its own, and the kit refuses without it. kappa = 1/2 FITTED; footings never pooled.
Nothing here is a measurement and nothing here says the data favour the framework.

## What it corrects

Version 1.2 of "Every Way It Can Land" (DOI 10.5281/zenodo.24641587) registered a like-for-like Milky Way test and
said that inside 27 kpc the test cannot come out for form B. That sentence is wrong. The correction has been on the
record since 2 December (`closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/`), and the public `README.md` and
`STANDING.md` carry it since 18 December. The deposit itself is still at version 1.2 with the sentence in it. This
lane prepares the new version that lane DR4LFC1 lists as owed.

## Rechecked on 22 December

The correction itself stands and version 1.2 is still the latest one on Zenodo. The note was out of date in one place: it told the reader
only that the test reads LEVEL. On 21 December the same scorer, run on the first published Gaia DR4 Cepheid curve, preferred the predicted
halo over form B on the canonical footing (LEVEL on alt; lane `closure_2026_12_21/MCC1_monari_cepheid_curve/`). A correction that says "form
B can win this test" has to say that too, so the note has a new section 7 and the record description a new paragraph. Two other published
speeds read LEVEL on both footings. Nothing else changed.

One page still carries the old wrong sentence: section 6 of `closure_2026_12_21/MGR1_milky_way_gate_rescore/RESULT.md` ("cannot come out in
form B's favour"). It was not edited from here. (Put right on 26 December 2026; the same sentence in that lane's frozen criteria stays, with a note on its result page.)

## What version 1.3 would hold

- Version 1.2's fourteen files, byte for byte. They are the pre-data time stamp and are not edited.
- `DR4OC1_v1_3_correction_2026.pdf`: the third addendum (3 pages). It quotes the wrong sentence, says what was wrong
  with the calculation behind it, gives the corrected statement with the band scan's numbers, says what the correction
  does not say, and states the timing plainly: it is made after the data and moves no label.
- `DR4LFC1_lane_2026.zip`: the seven files of the correction lane as committed (`DR4LFC1_lane_manifest.json` lists
  them with their sha256 and commits).
- The decision file, `CARLS_DECISION_<date>_DR4OC1_V1_3_ZENODO.md`, once it exists.

The record description (`DR4OC1_v1_3.zenodo.json`) leads with the correction and says that this version is not a
pre-data time stamp.

## Checks

- `DR4OC1_v1_3_audit.py`: every number of the note and of the description is read again from the output that produced
  it. 33 of 33 entries pass (`DR4OC1_v1_3_audit.out`); with every source number shifted, 33 of 33 fail
  (`DR4OC1_v1_3_audit_MUTATE.out`).
- `python3 -B DR4OC1_v1_3_publish.py --prepare`: every gate but the decision gate. Zenodo is not contacted.
- `python3 -B DR4OC1_v1_3_publish.py --public-check`: reads the public record of version 1.2 without a token and
  compares its file names and md5 with the version 1.2 receipt; also confirms that version 1.2 is the latest version.

## To deposit (only on Carl's explicit go)

1. Write `CARLS_DECISION_<date>_DR4OC1_V1_3_ZENODO.md` in this lane and commit it on its own.
2. `python3 -B DR4OC1_v1_3_publish.py --decision closure_2026_12_18/DR4OC1_v1_3_correction/<that file> --check`
3. The same with `--publish`. The kit keeps version 1.2's files, adds the three new ones, refuses if the draft's file
   list is anything else, and writes `DR4OC1_v1_3_record.json` with the DOI and a read-back of every md5.
