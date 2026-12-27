# WIN2: corrected versions of five live Zenodo records

**Published on 22 December 2026**, each as a new version of the live record. Corrections only: no new result, no gate word moves,
nothing is adopted. kappa = 1/2, 5.41 and L* are FITTED. Not peer reviewed.

| record | new version | replaces | what changes | where |
|---|---|---|---|---|
| Companion stars, 262 list | **v1.2**, [10.5281/zenodo.25525206](https://doi.org/10.5281/zenodo.25525206) | v1.1, 25397900 | 134 of the 262 had been listed before; 128 are in none of the 29 lists checked | [WBC14_v1_2](WBC14_v1_2/NOTE.pdf) |
| Companion stars, 98 list | **v1.1**, [10.5281/zenodo.25525251](https://doi.org/10.5281/zenodo.25525251) | v1.0, 25400156 | 56 of the 98 had been listed before; 42 are in none | [WBC16_v1_1](WBC16_v1_1/NOTE.pdf) |
| First measurements with Gaia DR4 | **v1.1**, [10.5281/zenodo.25525269](https://doi.org/10.5281/zenodo.25525269) | v1.0, 24808043 | The Milky Way's speed at the Sun from Cepheids: 240.2 ± 7.2 km/s is withdrawn, 227.4 ± 6.9 is right. No label changes | [DR4FIRST1_v1_1](DR4FIRST1_v1_1/DR4FIRST1_gaia_dr4_first_measurements_2026.pdf) |
| Flagship | **v1.22**, [10.5281/zenodo.25525305](https://doi.org/10.5281/zenodo.25525305); since 26 December **v1.23**, [10.5281/zenodo.25673329](https://doi.org/10.5281/zenodo.25673329); since 27 December **v1.24**, [10.5281/zenodo.25688914](https://doi.org/10.5281/zenodo.25688914) | v1.21, 25466771 | v1.22: gate card 9 / 4 / 4 on canonical and 9 / 5 / 3 on alt, with a maximum of 11/17 on each (decisions of 21 and 22 December). v1.23 has the card of 26 December, 9 / 5 / 3 on each ([decision](../../closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md)), and the measured kappa in force. v1.24 has the same card and [corrections in both directions](../../deepseek_push/another_kappa_attempt/paper/README.md). Also in v1.22: four references; the lower edge of the cutoff range | [paper folder](../../deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.pdf) |
| Gaia DR4 results note (added later the same day) | **v2.1**, [10.5281/zenodo.25536872](https://doi.org/10.5281/zenodo.25536872) | v2.0, 24763220 | Says that the registered wide-binary values use uncorrected parallaxes, and gives them with Gaia's correction: 1.110 / 1.145. Registered values and labels stand | [DR4RES1_v2_1_parallax](../../closure_2026_12_22/DR4RES1_v2_1_parallax/README.md) |

After each deposit the record was read back from Zenodo's public side. Files, version, title, description, author, licence and related
records are as prepared, the permanent DOI is the same as before, and the old version now leads to the new one. Receipts:
`zenodo_record.json` in each record's folder, `FLAGSHIP_record_v1_22.json` in the paper folder.

## The two star lists

The earlier versions called all their companions uncatalogued. That was wrong, for two reasons, both ours. The comparison used Gaia DR4
identifiers against catalogues that carry older ones, which hid 3 and 11 stars. And several lists had not been searched at all, which
hid the other 131 and 45. The largest of these is the resolved triples of Shariat et al. 2025, with 90 and 14 of our stars.

| | 262 list | 98 list |
|---|---|---|
| listed before in a catalogue that vetted the system | 82 | 23 |
| listed before only in unvetted or candidate lists | 52 | 33 |
| **in none of the 29 lists** | **128** | **42** |
| of these, bound under Newton / only on the a0 line | 119 / 9 | 37 / 5 |
| of these, in a listed star cluster or moving group | 3 | 11 |

- **None of the four nicknamed stars is new** (Bandit, Smokey, Crispy Chicken, Fried Okra). Every star keeps its name, as a label only.
- **The group "a0 line only" is no evidence for that law.** The speeds are measured against a host star that itself moves around its
  partner. Against the centre of mass of the host pair, 5 of the 9 are ordinary Newtonian companions and 2 exceed both limits. In
  the 98 list the hosts' own velocities changed by far more than the excess that defines the group.
- The repeats are real companions. The search found them without those lists, so they test it. They are not discoveries.
- **Ten companions are missing from the 262 list by mistake.** It had removed 12 as "not detected" in Pan-STARRS. Asked again at the
  survey's own archive, ten of them are there and fit; the first look-ups had failed. The note now says so. They stay out, because the
  later checks were not made for them (`catalogue_recheck/win2_ps1_recheck.csv`). In the 98 list the one such star is still not detected.

**The full 2020 list.** The complete pair list of Zavada & Píška 2020 (80,560 pairs, from
[their page](https://www.fzu.cz/~piska/Catalogue/)) was read on 22 December. It holds 49 of the 360 stars. Three of them had still
been called new: Zimmerman 162 (3604769865464477824) in the 262 list, 441519137638296576 and 5585278928890699264 in the 98 list.

**What is still read only in part.** Two of the 29 lists are at hand only through the authors' public merged list: 898,877 of 900,842
pairs of their 2021 list, and 9,504 of the 10,358 pairs of Sapozhnikov et al. 2020. The merged list seems to leave a pair out where
another of its sources gives one of the two stars a different partner. Of the 1,749 pairs of 2020 that it leaves out, 1,141 have such a
partner in the lists at hand, and the other 608 all lie in the range of the two unread lists, against 59 % of the pairs it keeps
(`win2_merged_gap.out`, counted again by another route in `win2_merged_gap_recount.out`). Of the stars still called new, 25 and 2 lie
within reach of the 2021 list. No rival partner is known for them or their hosts, so none is expected among the unread pairs. The other
list ends at 100 pc, and all of them are farther away; the three nearest to that limit have no rival partner either. This is an
inference, not a look-up. Both notes say so.

## Files

- `catalogue_recheck/`: the search itself. `win2_status.csv` has one row per star, `win2_listings.csv` one row per star and list. Each
  search has a control with shifted positions (`*_SHIFT60.out`) that must find nothing. `win2_host_motion.py` is the centre-of-mass test.
- `win2_star_notes.py`: builds both star notes, their lists and archives. Set `WIN2_TMP` to a scratch folder first.
- `win2_star_audit.py`: recounts every number from the raw matching rows with separate code. Run by the small audit script in each
  record's folder; with `--mutate` every entry must fail.
- `win2_publish.py`: the deposit kit for the three records of this folder. The flagship has its own, `FLAGSHIP_publish_v1_22.py`.
- `drafts/`: the journal draft with the 128 stars, never submitted. It replaces the one in
  `closure_2026_12_18/WBC14_wbc13_verification/jdso/`, which is marked superseded.

`closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_spec.py` still builds version 1.0, with the withdrawn 240.2 km/s. Use
`DR4FIRST1_v1_1/dr4first1_v1_1_make.py`.

## State of the checks

| record | audit | mutated twin | deposit gates | read back from Zenodo |
|---|---|---|---|---|
| 262 list v1.2 | 58 of 58, extra 29 of 29 | fails 58 of 58 | pass, 28 checks | as prepared |
| 98 list v1.1 | 52 of 52, extra 27 of 27 | fails 52 of 52 | pass, 28 checks | as prepared |
| Gaia first measurements v1.1 | 9 of 9, extra 9 of 9 | fails 9 of 9 | pass, 23 checks | as prepared |
| Flagship v1.22 | 22 of 22, extra 11 of 11 | fails 22 of 22 | pass | as prepared |

A second session searched 28 of the 29 lists with its own code (`closure_2026_12_21/WBC18_remaining_companions/`). It finds the same 134
and 56 stars and no others. Its own page counts 131 and 54, because five of those listings count only under the stricter rule used here.

The flagship quotes the decision of 22 December on gate G12. The blind second calculation of the vote behind it is finished
([SWP1, addendum A](../SWP1_every_paper_since_gaia_dr4/RESULT.md)): the word and the card stay. The weakness of the vote stays too, but its
size is less certain. With the star counts the paper cites, the same star speeds would give 175 to 189 km/s, and the vote needs 174.7 or
less, so it would probably go. Section 7.2 now says this, and what speaks against it.

## The deposits

- Carl's decision files of 22 December, one for each record, were each committed on their own before the deposit. For the three data
  records the file is part of the record.
- In a last reading before the deposit three descriptions were put right; no PDF changed. The 262 list's description now also names the
  ten stars left out by mistake. The 98 list points to the 262 list's permanent DOI. The flagship's closing paragraph had still given
  the gate card of 21 December, on canonical only.
- The kits refuse to run a second time. A further correction would be a new version of the numbers above.
- Still with the old counts: the publication table in the top-level README. The six pages on skydex.org are corrected and live since
  22 December, 16:59 UTC ([SKD1](../../closure_2026_12_22/SKD1_skydex_corrections/README.md)).

## For the next version of the two star lists

Found after the deposit. None of it changes a count of new or listed stars.

- **Star masses.** They come from a brightness relation that was used outside its range. With better masses 6 of the 119 leave the
  Newtonian-bound group, and none of the 9 and none of the 42 changes ([WMS1](../../closure_2026_12_22/WMS1_star_masses/README.md), with a sentence for
  both notes).
- **The ten stars left out by mistake.** Checked like the rest, 8 would be new and 2 had been listed before
  ([TEN1](../../closure_2026_12_22/TEN1_left_out_by_mistake/README.md)).
- **Missing arrows.** In 25 of the 128 and 9 of the 42 star figures the motion arrow of one star is not drawn, because it ends outside the
  frame. Two of these are printed in the notes: Zimmerman 297 in the 262 list and 5849893066595895552 in the 98 list. The tables have the right
  motions. `star_figure` in `closure_2026_12_22/SKD1_skydex_corrections/skd1_pages.py` draws them all.

Prepared earlier and published on 26 December: version 1.3 of 10.5281/zenodo.24641587, a correction to the Gaia DR4
pre-registration, [10.5281/zenodo.25667533](https://doi.org/10.5281/zenodo.25667533) ([DR4OC1](../../closure_2026_12_18/DR4OC1_v1_3_correction/README.md)).
