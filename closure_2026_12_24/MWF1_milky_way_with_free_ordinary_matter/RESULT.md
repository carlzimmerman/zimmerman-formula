# MWF1 result: FAILS on both footings, in two programs, but by a hair against STRAINED. With the ordinary matter free, the calm-charge form fits the Milky Way 24 worse in chi-square than the same law with a round cold part, and 26 to 28 worse than an ordinary halo

2026-12-24. [Page](FROZEN_CRITERIA.md) 03a9486d40 (alone, before the programs), [departures](DEPARTURES.md), numbers in [`mwf1.out`](mwf1.out). **Moves no gate word.** kappa = 1/2 and 5.41 FITTED. Footings canonical / alt, never pooled. **Two programs:** a blind one, written from the page alone ([MWF1B](../MWF1B_blind_milky_way/RESULT_BLIND.md)), gives the same word in every row of the table below.

## The words

| | word | chi-square | speeds | pulls | priors |
|---|---|---|---|---|---|
| **calm-charge form, canonical** | **FAILS** | 67.4 for 46 | 10.7 | 40.1 | 16.6 |
| **calm-charge form, alt** | **FAILS** | 65.5 for 46 | 6.0 | 40.6 | 18.9 |
| ordinary halo, two numbers of its own | ONE MILKY WAY DOES IT | 39.4 for 45 | 2.0 | 35.6 | 1.8 |
| beside: form B's round reading, canonical | STRAINED (speed at 20 kpc 2.4 errors low) | 43.8 for 46 | 6.2 | 36.0 | 1.6 |
| beside: form B's round reading, alt | ONE MILKY WAY DOES IT | 41.4 for 46 | 2.7 | 37.2 | 1.5 |

Against the halo the calm-charge form is 28 / 26 worse, 20 / 18 after the halo's two extra numbers: **HALO FAR AHEAD**. No row of the page turns the word on either footing.

**What it would need.** To turn fast enough without pulling too hard above the disc, it needs a Milky Way with 24 / 23 solar masses of stars per square parsec near the Sun, where 33.1 +- 3.0 are counted, 0.73 / 0.67 of the gas, and a short disc of 1.8 kpc. The speed at 20 kpc still comes out 198 / 202 km/s, against 211 +- 4.

## The blind second program

| | calm-charge, canonical / alt | round, canonical / alt | ordinary halo |
|---|---|---|---|
| first program | 67.4 / 65.5 | 43.8 / 41.4 | 39.4 |
| blind program | 66.9 / 65.0 | 43.9 / 41.5 | 39.4 |

Words, best Milky Ways and speeds agree too. **It adds how close the word is:** the total is not what fails (p = 0.024 / 0.034), but one number just past 3 errors: on canonical the speed at 20 kpc (3.26), on alt the star column (3.22). Holding everything inside 3 errors costs 0.8 / 0.1 in chi-square, so **FAILS and STRAINED cannot be told apart by these data.** ONE MILKY WAY DOES IT is out of reach: with everything inside 2 errors the best p is 3e-6 / 0.009. What is firm is the gap to the round shape and to the halo, the same in every row of both programs.

Two loose ends of its page. At RKZ5's own disc lengths its numbers for known answer 2 are 72.5, 69.3, 90.8 and 90.4, off by 0.4, 0.8, 1.6 and 1.2; most of the miss it reports came from leaving the length free. On known answer 4 it finds 90 / 94 of 100 with the prior centres held and 84 / 89 with them scattered, which brackets the 89 / 88 found here.

## What fails is the shape, not the law

The round reading uses the same law, the same a0 and the same four free numbers. Only the cold part is a ball instead of a layer on the disc. It fits 24 better on both footings, close to five errors, and level with a halo that has two numbers more. After the fact, with a mix of the two shapes:

| share of the disc-hugging shape | 0 | 0.2 | 0.4 | 0.6 | 0.8 | 1 |
|---|---|---|---|---|---|---|
| canonical | 43.8 | 46.0 | 50.0 | 55.2 | 61.1 | 67.4 |
| alt | 41.4 | 42.7 | 46.5 | 52.0 | 58.5 | 65.5 |

**The Milky Way allows at most about a third of it** (0.29 / 0.35 within 4 of the best). Calm charge at rest and a free halo together do not mend it: 55.5 / 59.6.

SHO39 read the same from other galaxies on 21 December: in 111 clean discs the round relation leads the action's own disc field by 90 in -2 ln L, most of it beyond two disc lengths, though the sharpest curves lean the other way.

## What would have to be wrong with the data (after the fact, no vote)

[`mwf1_redteam.py`](mwf1_redteam.py), [`mwf1_redteam.out`](mwf1_redteam.out); every loosening is given to all models alike. Chi-square, and the largest single miss in errors:

| | canonical | alt | round, canonical / alt | halo |
|---|---|---|---|---|
| as frozen | 67.4, 3.3: fails | 65.5, 3.2: fails | 43.8 / 41.4 | 39.4 |
| **one error common to all 43 pulls, 5 per cent** | **56.3, 2.8: strained** | **55.3, 2.0: does it, on the line** | 43.8 / 41.1 | 39.4 |
| the same, 10 per cent | 51.3, 2.6: strained | 50.4, 1.7: does it | 43.8 / 41.1 | 39.4 |
| the speeds off together, 5 km/s | 58.9, 2.2: strained | 60.4, 2.7: strained | 43.2 / 41.4 | 39.4 |
| star column +- 5 in place of 3 | 59.0, 3.1: fails | 56.1, 2.6: strained | 43.8 / 41.3 | 39.4 |
| every error 1.5 times larger | 30.0, 2.2: strained | 29.1, 2.1: strained | 19.4 / 18.4 | 17.5 |
| every error 1.7 times larger | 23.3, 1.9: does it | 22.7, 1.9: does it | 15.1 / 14.3 | 13.7 |

**The page left one error out.** It took the errors of the 43 pulls as independent. The team's own tests move all of them together: by about 2 per cent with another distance scale, by up to 5 when the rotation curve is allowed a slope of 0.1 (their section 4.3, read in part from a summary). They print 2.5 per cent for the overall level, "formal". So a common error near 5 per cent is fair, and with it the word on the page is too hard: the new form needs all pulls 10 to 11 per cent higher than measured, 2 of those errors. At the Sun that means 79 to 80, where Kuijken and Gilmore have 71 +- 6 and Holmberg and Flynn 74 +- 6 (the record's list): high, not shut out.

**What stays with every loosening:** the round shape and the ordinary halo fit better, by 12 to 14 with the common error, 24 without. That is 3.5 to 5 errors against the disc-hugging shape. The frozen word is not changed; read it with this table.

## Can anything keep the cold part round? By hand, nothing the theory has

- **Leftover random motion** thickens the layer to sigma / sqrt(4 pi G x rho). To bring it down to a third it must be about 100 km/s near the Sun. Touches take it away in 40 million years, and to keep it up costs some 1e43 erg/s, about twenty times all supernovae. At a tenth of a0 even 3 per cent of such support lowers the pull by 0.05 dex.
- **A stiffness that grows with density** spoils small galaxies, whose middles are as dense as the Sun's surroundings.
- **Free charge mixed in** counts like ordinary matter for the calm part, so it spoils the law outside.
- **Spin** makes the layer flatter, not rounder.
- **Another form of the push** made from potentials gives the same field (SHO39 E1, HLZ1), and by an argument on paper no local medium with a0 as its only constant is round beside a disc (SHO39 E7).

**One way is left on paper: a push whose lines resist being bent and sheared.** Add to the push's energy a positive term made only of the parts of grad P that vanish in every round field. All that was shown for round bodies then stays as it is. When the term is strong, P must point along r with the same size all round, the balance keeps only its average over each sphere, and that average is the galaxy law for the ordinary mass inside r. So the cold part is a ball.

- **That limit fits** ([`mwf1_stiff.py`](mwf1_stiff.py), after the fact, no vote): 44.9 on canonical, STRAINED (speed at 20 kpc 2.7 errors low); 41.5 on alt, ONE MILKY WAY DOES IT; with 33 solar masses of stars per square parsec, as counted. In SHO39's set A the same shape is 10 behind the round relation, where the action's disc field is 61 behind (its E7).
- **Open:** no equation of it has been solved. It needs a length of its own or one built from the field, one more number by hand, and it may spoil small galaxies inside the halo of a large one. SHO39 E2 tried terms of this kind in gravity itself and found them unhealthy; here the term would sit in the energy of real matter, where a positive one resists clumping. E7's argument leaves out media with a length.

## Known answers

1, 2, 3 and 5 pass: McMillan's speeds come back, RKZ5's four chi-squares to 0.1, the field computed directly at the best fits to 0.05 per cent, ordinary matter alone fails (347). **4 fails by a hair:** of 100 planted calm-charge skies 89 / 88 get ONE MILKY WAY DOES IT, where 90 are asked. The word given here is safe all the same: **none of the 200 is called FAILS**, and of 100 skies made by the halo 85 are.

## What it does not show

- One team's 43 pulls (Bovy and Rix 2013), three averaged speeds, heights of the star layers held fixed, no bar, no warp.
- **No evidence for halos over the round reading:** the two are level.
- **Pulsars do not choose.** At the best fits their measured pulls are 3.4 +- 0.6 (Moran) and 2.0 +- 0.2 (Donlon) times what is predicted, for the calm-charge form and for the halo alike.

**Known outside, not new.** [Lisanti and others 2019](https://arxiv.org/abs/1812.08169) found that forces which only strengthen the pull along its own direction cannot fit the Milky Way's speeds and vertical pulls together. [Zhu and others 2023](https://arxiv.org/abs/2211.13153) found a round halo and a force of this kind about equally good, the vertical pull being the force's weak spot. Read here from their abstracts and search summaries only.

Expected before: canonical does it 0.55, alt 0.45. Wrong on both.

Termination line: MWF1; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
