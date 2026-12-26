# DR4OC1 version 1.3: a correction to the Gaia DR4 pre-registration

2026-12-18, rechecked and extended 2026-12-22 and 2026-12-26. **Status: published on 26 December 2026, on Carl's decision: [10.5281/zenodo.25667533](https://doi.org/10.5281/zenodo.25667533).** Read back
without a login the same day: 17 files, every checksum right, version 1.2's fourteen among them; title, version and description as sent. kappa = 1/2 FITTED; footings never pooled.
Nothing here is a measurement and nothing here says the data favour the framework.

## What it corrects

Version 1.2 of "Every Way It Can Land" (DOI 10.5281/zenodo.24641587) registered a like-for-like Milky Way test and
said that inside 27 kpc the test cannot come out for form B. That sentence is wrong. The correction has been on the
record since 2 December (`closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/`), and the public `README.md` and
`STANDING.md` carry it since 18 December. Version 1.2 keeps the sentence, as deposited. This
lane made the new version that lane DR4LFC1 listed as owed.

## Rechecked on 22 December

The correction itself stands and version 1.2 is still the latest one on Zenodo. The note was out of date in one place: it told the reader
only that the test reads LEVEL. On 21 December the same scorer, run on the first published Gaia DR4 Cepheid curve, preferred the predicted
halo over form B on the canonical footing (LEVEL on alt; lane `closure_2026_12_21/MCC1_monari_cepheid_curve/`). A correction that says "form
B can win this test" has to say that too, so the note has a new section 7 and the record description a new paragraph. Two other published
speeds read LEVEL on both footings. Nothing else changed.

One page still carries the old wrong sentence: section 6 of `closure_2026_12_21/MGR1_milky_way_gate_rescore/RESULT.md` ("cannot come out in
form B's favour"). It was not edited from here. (Put right on 26 December 2026; the same sentence in that lane's frozen criteria stays, with a note on its result page.)

## Rechecked on 26 December: the text of 22 December held a false sentence

Section 7, written on 22 December at 07:54, said: "Only the Cepheid curve does not read LEVEL, and it goes against form B on the canonical footing." The
record description said the same. **That was false, and it was kind to form B.** Nine hours before, the registered rule had read the paper of Brooks et al.
(arXiv:2612.27403) as PREDICTED HALO PREFERRED on the alt footing too, and Carl had decided on it at midnight
(`closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/`, `MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md`). The audit let it
through because it read a list made before that paper, and one of its checks even asked for the false sentence. Nothing had been deposited.

What is different now:

- **Section 7 is written anew,** with a table. Four published Gaia DR4 measurements have been scored by the registered rules: none prefers form B, two read
  LEVEL on both footings, two prefer the predicted halo, one on each footing. The older sealed label stands beside each, and how firm each one is, in both
  directions. By the registered rule for several analyses the canonical footing reads LEVEL (analysis dependent); by Carl's rule of 21 December form B fails
  its Milky Way check on alt, and on canonical it is undecided.
- **Three more things that go against form B are named.** The density of dark matter near the Sun (Khoperskov et al., arXiv:2612.26826) reads EXCLUDED (vertical) on
  canonical, 3.61 sigma, and NO VERDICT on alt; it is a row registered before the data that can only count against form B. The Sun's acceleration from Gaia DR4 quasars
  prefers the predicted halo on both footings (lane QAC1, 2 December, its own rules). And with 65 combinations of other published estimates of the stars, the rule prefers
  the halo for the self-built curve in 35 (canonical) and 28 (alt), and never form B (lane MWC1). Each with its reasons for caution.
- **The corrected sentence is wrong for a second, simpler reason.** The test also labels single speeds, and there form B can be preferred at the Sun's radius
  (both footings) and at 20 kpc (canonical): 224 +- 1.5 km/s at the Sun would do it. Found on 26 December, after the data; `dr4oc1_v1_3_rows.py`.
- **Two more sentences of version 1.2 say too much.** "Neither has a parameter fitted to any rotation curve": but kappa = 1/2 was fitted to the rotation of
  other galaxies, and the visible matter both models use was fitted, with a dark halo, to motions in the Milky Way. And "if a predicted halo is the truth the
  test can say so" was worked out at the centre of the band only, the same mistake as in the wrong sentence. There it holds in six of eight cases. Over the
  whole band (`dr4oc1_v1_3_halo_truth.py`) the test can speak for either model: for form B where the visible matter is light, for the halo where it is heavy.

**A hostile second reader** (an AI agent that had not seen how the text came about) went through the new text twice. First it found ten points. Kind to form B: the claim
that neither model has anything fitted to the Milky Way, which was my own first mend; Khoperskov et al.'s mass inside 20 kpc, which would go against canonical and was
not mentioned; the largest errors for a single speed, given without saying that they need a speed below the band; the giants' curve, called LEVEL though it has no
verdict by its own rules. Harsh on form B: the registered rule for several analyses was left out, and so were two reasons for caution about the Sun's acceleration. The
rest were gaps. Then it found five more in the mended text, among them that my "six of eight" had repeated the old mistake, and that the density near the Sun was missing.
All held at their sources and were mended.

**The density near the Sun was nearly left out, and then nearly softened.** The reader's caveat was that the paper takes its halo to be round, while form B's extra field is
flattened. I wrote that into the note, and added that the registration of 15 November had set such rows aside. Both were wrong, and both kind to form B. Lane DR4LIT8 had shown
on 21 December that the round halo does not explain the density away. And the decision of 24 November, before the data, had registered the row after all; version 1.0 itself
says so. `STANDING.md` made the same mistake and is put right the same day (its item 20). One thing stays open and is Carl's: gate G12 of the card counts speeds only, so no
gate counts this row. If G12 did, form B would fail it on canonical too. **Decided the same day: it counts, marked fragile** ([decision](../../closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md)).

Left out on purpose: the joint odds of lane DR4MJ1. They rest on the self-built curve that was later found to run too low beyond 12 kpc.

## What version 1.3 holds

- Version 1.2's fourteen files, byte for byte. They are the pre-data time stamp and are not edited.
- `DR4OC1_v1_3_correction_2026.pdf`: the third addendum (5 pages). It quotes the wrong sentence, says what was wrong
  with the calculation behind it, gives the corrected statement with the band scan's numbers, says what the correction
  does not say, states the timing plainly (it is made after the data and moves no label), and says what the same test has
  read since.
- `DR4LFC1_lane_2026.zip`: the seven files of the correction lane as committed (`DR4LFC1_lane_manifest.json` lists
  them with their sha256 and commits).
- The decision file, [`CARLS_DECISION_2026-12-26_DR4OC1_V1_3_ZENODO.md`](CARLS_DECISION_2026-12-26_DR4OC1_V1_3_ZENODO.md).

The record description (`DR4OC1_v1_3.zenodo.json`) leads with the correction and says that this version is not a
pre-data time stamp.

## Checks

- `DR4OC1_v1_3_audit.py`: every number of the note and of the description is read again from the output that produced
  it. 86 of 86 entries pass (`DR4OC1_v1_3_audit.out`); with every source number shifted, 86 of 86 fail
  (`DR4OC1_v1_3_audit_MUTATE.out`). 43 further checks pass, among them that every paper on the newest list is in the note with its
  label on each footing. Tried on 24 false versions of the texts, it caught all of them (one slipped through at first; the check was tightened).
- `dr4oc1_v1_3_rows.py`: with the registered scorer unedited, at which radii and with what error a single speed can read FORM B PREFERRED; the four published
  measurements, one by one and together; the registered errors at all 201 baryon scales; the density near the Sun. Three broken twins (`ROWS_MUTATE=1`, `2`, `3`; the second
  leaves out one paper, the mistake of 22 December) fail as they must. About a minute.
- `dr4oc1_v1_3_halo_truth.py`: each predicted halo as the truth at all 201 baryon scales. Its broken twin looks at the centre only, as version 1.2 did, and fails. About a minute.
- Lane DR4LFC1's three programs were run again on 26 December in a copy: all three outputs came back byte for byte.
- `python3 -B DR4OC1_v1_3_publish.py --prepare`: every gate but the decision gate. Zenodo is not contacted.
- `python3 -B DR4OC1_v1_3_publish.py --public-check`: reads the public record of version 1.2 without a token and
  compares its file names and md5 with the version 1.2 receipt; also confirms that version 1.2 is the latest version.

## How it was deposited (done; the receipt is `DR4OC1_v1_3_record.json`, and the kit now refuses to run twice)

1. Write `CARLS_DECISION_<date>_DR4OC1_V1_3_ZENODO.md` in this lane and commit it on its own.
2. `python3 -B DR4OC1_v1_3_publish.py --decision closure_2026_12_18/DR4OC1_v1_3_correction/<that file> --check`
3. The same with `--publish`. The kit keeps version 1.2's files, adds the three new ones, refuses if the draft's file
   list is anything else, and writes `DR4OC1_v1_3_record.json` with the DOI and a read-back of every md5.
