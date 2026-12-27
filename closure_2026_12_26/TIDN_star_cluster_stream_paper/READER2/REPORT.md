# Report of the second independent reader

Read: the draft of 26 December 2026, the rules, programs and outputs of TID1, TID2 and TID3 (not TID2's BLIND folder). Own programs: `r2_physics.py`, `r2_raw.py`, `r2_press.py` with their `.out`. The cells that wait for second programs were left aside. No program of the authors was run again.

## The three gravest findings

1. **"7 to 8 errors away" is too strong; the made-up skies say 3 to 5, and they say that the scale of U is shifted.** The authors' own 11 Newton skies do not read U = 0 but -0.13 on average (scatter 0.13 to 0.17). Their 16 MOND skies read +0.77 to +0.83 (scatter 0.14 to 0.21), not 1. The real sky's 0.16, 0.18 and 0.14 lie 1.6 to 2.2 scatters *above* the Newton skies and 3.0 to 4.7 *below* the MOND skies. In two of the three sets the real value is higher than in every Newton sky. On this scale the real sky stands at 0.25 to 0.33 of the way from Newton to MOND, not at 0.16. The heart alone is worse: MOND skies of clusters born round read between 0.00 and 0.90 there, so the real 0.12 is no 7-error result. The verdict (nearer to Newton, MOND's full stretch not seen) stands. The strength does not.
2. **The fit in which nothing is free is not in the paper, and it does not agree with Newton.** `tid3_read.out`, fit C (heart and middle ring, no free constant): U = 0.36 +- 0.10, 0.23 +- 0.11, 0.41 +- 0.10. That is 2 to 4 errors from Newton and 6 to 7 from MOND. The middle ring by itself reads 0.086 +- 0.003, where Newton asks 0.060 and MOND 0.063 to 0.079. The free constant takes this away. That was fixed beforehand and is defensible, but a reader must be told.
3. **"The hearts are round" is not what is measured.** The mean of cos 2a is 0.015 +- 0.002, seven errors from round. What is found is "no more drawn out than Newton asks". The sentence stands in the title, in bold in the lay part, and as a heading.

One smaller fault is a plain error of fact: the 74 per cent quoted from Hu et al. 2021 is about the shape of clusters in *proper motion*, not on the sky (heading 5).

## 1. Physics

**What I derived and found right.**
- Tide: T = 4A(A-B) = 1.665e-3 (km/s/pc)^2, nothing along the turning, nu^2/T = 3.14 for 0.1 suns per cubic parsec. rN = 8.64 pc for 250 suns; a0/201 and a0/242 (paper: 243); 14.7 and 16.1 times; 32.5 and 34.1 pc. All as printed.
- AQUAL in a dominant outside pull: mu[(1+L) d2/dx2 + d2/dy2 + d2/dz2] phi = 4 pi G rho gives phi = -GM/(mu sqrt(1+L)) / sqrt(x^2/(1+L)+y^2+z^2). Pull 1/mu = 1.477 along, 1.284 across, stretch 1.150. Larger a0: 1.576, 1.349, 1.169. QUMOND: 1.477, 1.297, 1.139 and 1.576, 1.365, 1.155. Outside pull 1.96e-10 m/s^2 = 2.09 and 1.73 a0. All right.
- Shape in balance: if the stars' speeds are alike in all directions, the density depends on the potential alone, so the cluster takes the stretch sqrt(1+L) at every depth. **This needs speeds alike in all directions.** A round heart is also possible if the stars move faster along the line than across it. The authors' clusters born round show that such a state does not last from *their* births, which is good evidence, but the paper should name the assumption.
- View: from the side the full stretch shows, end on none; the rest is the press and the tide. Rightly built in. Inside a circle a stretch of 1.15 gives only cos 2a of about 0.04 in the heart (my made-up ellipses), since the density there is nearly flat. A lay reader who hears "15 per cent" should be told that the measured number is small.
- The tide in MOND's case is fair. T comes from the measured turning, the press from the measured total density; neither needs a theory.

**1a. The test of the hearts: is it fair to MOND?**

| worry | what I find | matters? |
|---|---|---|
| Interpolating function | The function usually fitted to galaxies, 1/(1-exp(-sqrt(y))), asks for a stretch of 1.160 (AQUAL) at a0 = 9.36e-11 and 1.184 at 1.2e-10. More than the paper's 1.150. | In the paper's favour; say so |
| "Standard" function | 1.089 and 1.118, that is 0.59 and 0.70 of the stretch. By quoted errors 3.3 to 4.7; by the scatter of the skies (finding 1) only about 2 to 3. | Yes: not excluded |
| Dense hearts | Solved for QUMOND; the share left is above 0.9 for nearly all. Fair. | No |
| Centring | Median, mean and catalogue centre give 0.0148, 0.0156, 0.0151; in made-up ellipses centring costs 3 per cent. | No |
| Heavy clusters | See 1b | Say so |
| Hidden doubles, mass segregation | Doubles do not turn a shape. Brighter half of the stars: heart 0.013 +- 0.003. | No |
| Out of balance | Tested with births only; no shocks by gas clouds | Say so |

**1b. Clusters heavier than any made-up one. Not said in the paper. Sure.** 241 of the clusters weigh more than 2,200 suns (up to 37,000). They hold 53 per cent of all stars in hearts and about a quarter of the weight of the mean. They are laid beside lighter made-up clusters. Without them I read 0.0137 +- 0.0025, so the mean does not hang on them. Write: "One cluster in ten is heavier than our heaviest made-up one; these stand beside lighter ones. Without them the hearts read the same."

**1c. The press is taken at the present height. Not named as a weakness. Sure of the effect, not of its size in F.** A cluster swings through the disc in about 85 million years and its shape needs tens of millions of years to answer. For a spread in height of 100 pc, clusters now at 120 to 200 pc feel a press of 1.6 but 1.9 over the swing, those at 200 to 400 pc 1.2 but 1.7, those near the plane 2.8 but 2.4. So the asked shapes are too round high up and too flat low down. That goes the way of what is left over: the clusters in the thinnest third read 0.071 where 0.048 is asked, a constant of 0.029 is needed, and F with a constant is below 1. It may also bear on the clusters 5 degrees off the plane, which read U = 0.6. Write in section 7: "We use the press at the place where the cluster is now. Clusters swing through the disc, and those far from the plane have felt a stronger press on the way. This may be part of the flattening left over."

**1d. The computed clusters are simpler than stated.** Constant star masses (no star ages or loses mass), no double stars at birth, pulls softened at 0.03 pc, circular orbits, no gas clouds. The section on the shapes names none of this. A specialist asks this first.

**1e. The shape test and the galaxies' law.** Fair in the main. A smooth round pull makes clusters too round (named: 0.024 for 0.020). The test speaks of the law acting on the cluster's own pull only; said. The gap between 0.02 and 0.10 is far too large for any of my worries.

## 2. My own check from the raw lists

2,364 clusters (the authors have 2,360; I join slightly differently), 381,308 stars, own projection, own weights. All clusters, not only those that vote.

| | mine | the authors' |
|---|---|---|
| heart, all | 0.0148 +- 0.0021 | 0.0147 +- 0.0021 |
| heart, from the side (< 30 degrees) | 0.0204 +- 0.0035 | bins 0.027, 0.013 |
| heart, end on (> 60) | 0.0096 +- 0.0033 | bins 0.011, 0.009 |
| middle ring, all | 0.0857 +- 0.0032 | 0.0862 +- 0.0032 |
| outer ring, all | 0.259 +- 0.006 | 0.258 +- 0.006 |
| Q, all | 0.126 +- 0.004 | 0.104 (1,693) and 0.154 (664), which average to about 0.12 |

**The readings are right.** From the side MOND asks 0.038 to 0.048; I read 0.020 +- 0.004, five to seven errors below, before any error in what is asked.

**What could fake it.** *A wrong centre could round a heart:* it does not (table in 1a). *Doubtful members could flatten an edge:* with only the stars of probability 0.5 or more the outer ring is 0.274 +- 0.006, not less; with the brighter half 0.283 +- 0.008. *Height:* hearts 0.022, 0.013, 0.009 and whole clusters 0.146, 0.136, 0.094 at 0 to 60, 60 to 120 and over 120 pc, as a press would do. I found no fake. What I did not test: whether the finder of members itself loses thin edges.

## 3. Logic and words

- **Section 5, "What MOND's field theories ask lies 7 to 8 errors away".** See finding 1. By the letter it is also 6.6 to 8.5. Write: "By the errors of the fit MOND's answer lies 7 to 8 errors away. Made-up skies scatter more and do not read exactly 0 and 1: Newton's read -0.13 on average, MOND's +0.8. Judged by them the real sky lies 3 to 5 scatters below MOND and about 2 above Newton."
- **Table 3.** The mean heart is 0.015 +- 0.002 against 0.023 to 0.032. A reader divides and gets 4 to 8 errors, not 7 to 8. The low number belongs to clusters born round and to the larger a0. Explain it.
- **Section 5, power of the test. Left out.** By the rules STRETCHED came out in only 5 of 16 MOND skies and CANNOT TELL in 11. Say it; also say that NOT STRETCHED came out in none, which is the strong point.
- **Section 5, first fit.** Add finding 2: "With nothing free in either ring U is 0.2 to 0.4, with errors of 0.1: the middle ring is flatter than Newton asks."
- **Section 8, "a part of its answer could be guessed".** Too weak. KNOWN_BEFORE.md had the hearts at 0.012 +- 0.002, Newton at 0.013 and MOND at 0.033, and says that the hearts will probably say Newton. The deciding fit rests on that average. Write: "We expected this answer: the average of the hearts was known, and it lay at Newton's value. Only the guard fit rests on something nobody had looked at."
- **Title.** "Round Hearts, Flat Edges" is good as a picture; "as Newton Asks" is stronger than F = 0.6 to 1.5 times the pull. Suggested: "Open Star Clusters Yield to the Galaxy's Tide about as Newton Asks".
- **In plain words, "The hearts are round".** Write: "The hearts are no more drawn out than Newton's gravity asks."
- **In plain words, "the tide needs some 50 million years to bend them".** Against section 2, where made-up clusters near the Sun need 20. The young clusters lie where the press is strong (2.4), so 20 applies to them. At 10 to 40 million years they read 0.08 and 0.09 where Newton asks for 0.12 to 0.16. This is unexplained, not a confirmation. Write: "The youngest are almost round, and it takes them about 50 million years to become as flat as the older ones, longer than our made-up clusters need."
- **Section 2, Age: "since the same finder drew up all of them".** Weak: young clusters differ in density, in contrast and in being bound, so the finder may treat them differently. And the flattening falls again after 200 million years, from 0.134 to 0.098. Say so, and that Newton's band falls with it.
- **"24 errors above it".** Counting errors only. Changes of sizes, masses and births move F from 0.73 to 1.77. Write "24 counting errors", and give the lowest value with every change.
- **Section 4, "One uses only the places of the stars".** The members were picked by their motions, and what is asked needs masses from brightness. Write: "One uses only the places of the listed stars (the lists themselves were drawn up with motions)."
- **"Nothing here speaks for or against dark matter".** Too smooth. Ruling out one rival to halos helps the others a little. Write: "This is no evidence for dark matter of its own: it removes some rivals and leaves others."
- **Is the claim against MOND bounded?** Mostly yes: two theories, one law, inertia and a length scale excepted. Missing: the assumption of settled clusters with speeds alike in all directions, and that the "standard" law is only disfavoured (about 2 to 3 scatters).
- **Section 5, "Said of the pull itself: 2.4 +- 1.6 per cent".** Same shift as finding 1; on the scale of the skies it is about 4 to 5. Give both or drop it.

## 4. Numbers

Checked and right (source): F 1.192, 0.871, constant 0.029, Q 0.1044/0.0832/0.0196, tilt 0.0021, rings 0.232/0.197/0.039, direction 0.0375/0.0311/0.0035, 1,693 and 237,242, range 0.73 to 1.77, thirds 0.071/0.108/0.136, few stars 0.499, table sizes 0.461 (tid2_read.out); 1,306 of 1,696, shares 0.73 to 0.78 and 0.56, Q 0.045 under 10 million years, axis 0.58 +- 0.84, equatorial -0.0017, mixed skies 0.222, widest 0.1757, pull 0.58 and 1.45 (tid2_after.out, tid2_attack.out, tid2_young.out); U 0.157, 0.182, 0.145, B 0.134, H 0.106, heart 0.0147/0.0124, 19 changes (tid3_read.out, .json); +1.03 and +0.50, loosest third 1.03 +- 0.35, off the plane 0.57 +- 0.21 and 0.07 +- 0.12, 2.4 +- 1.6 per cent (tid3_attack.out); F 0.747 and total 0.323, 0.41 and 1.00, 72,250 stars (tid1_flow_read.out); 156 of 218, 99 of 206, 13.4 +- 2.2, 14.5 +- 2.4, 14.7 for one cluster, 11.3/8.8/7.2/4.7 (tidn_slopes.out); 1.18 +- 0.16, 1.02 (second program, OUT_attacks.txt); 1.46, 1.46, 1.52 (OUT_read.txt); 0.262/0.247/0.673/0.704, 0.240/0.242, M^0.18 (tid1_read.out); 3 pc at 0.6 km/s = 4.9 million years, growth 2.6 = 0.27 per cent in a million years (own arithmetic).

To mend:
- "F stays between 1.18 and 1.21": the largest is 1.215; write 1.22 or "1.18 to 1.215".
- "7 to 8 errors": 6.6 to 8.5 over the four sets.
- "0.014 +- 0.003" (ecliptic): stored error 0.0035; it is 4 errors from zero. Say that it is a small part of the disc pattern seen in a tilted frame, if that is what you think.
- "some 200 times below the strength at which it sets in": right for 250 suns; 160 to 195 for the middle cluster of 480, about 100 for 2,200. Write "100 to 250 times".

Not checked: the 0.014 to 0.033 left in edge skies, the 18 per cent of the smoothed law, the numbers of made-up clusters.

## 5. Literature

- **Hu et al. 2021: misdescribed. Sure.** The abstract and section 3 define the 74 per cent as the orientation q_pm of clusters with ellipticity e_pm of at least 0.4, both measured in proper-motion space. The paper says "strongly drawn-out ones", which reads as shapes on the sky. The study itself says that the predicted and the seen direction do not agree for most clusters. Write: "in hundreds, where the *motions* of the strongly uneven ones spread along the disc in 74 per cent (50 would be chance)". It belongs beside the drift, not the shapes.
- **Milgrom 2023: right.** The abstract names open and globular clusters among the systems where departures from Newton can be suppressed, by a length or by a short dynamical time. The paper says only "a length"; add the second way.
- **Desmond, Hees and Famaey 2024: right, but soft.** 8.7 sigma by their first choices, down to 1.9 without galaxies with bulges. "Hard to square" is fair; add "in most of their fits".
- **Banik and Zhao: right** for the potentials (QUMOND in the abstract, AQUAL in the text). It is about streams, and does not itself give the shape of a settled cluster; do not lean on it for that.
- **Kroupa et al. 2022, 2024: thin.** Five clusters within 50 pc in 2022; in 2024 they claim 8 sigma against symmetric tails. The paper's "a handful of near clusters show that" hides a claim that contradicts its own conclusion. Name the 8 sigma, then the count that does not see it. I could not find Qin et al. 2025 by searching, so I have not confirmed the 156.
- **Huisjes and Hernandez 2026: right,** including the pockets, the later dissolving and the inner stars that remember. They also say that within the tidal radius the stars are shielded from stripping; the answer in section 4 meets that.
- **Zhao and Tian 2006: right.** It is about the shape of the limiting surface, not of a heart.
- **Missing:** Pflamm-Altenburg 2025 (A&A 693, A127), star-by-star clusters in Milgrom's law with an outside pull: a cluster of 200 suns dissolves about 25 per cent faster. It is the nearest rival computation to section 5. Also the work of Wu and others (2010, arXiv 1005.4629; 2017), who show that an outside field deforms galaxies and makes them lopsided. The *lopsided* shape is a second mark in the same data, and the test does not use it.
- **Done before?** Four searches found nobody who tested MOND's outside pull with the hearts of clusters or weighed the pull by the flattening of many. The paper's modest wording is right.

## 6. Language

- "Two doors and a press": "press" for the disc puzzles. Use "squeeze" throughout.
- "Skies in which the clusters are given one another's asked shapes": hard. "We shuffled the asked shapes among the clusters 400 times."
- "The share of lists that lose their thin edge": say once in one sentence what that means, before section 5.
- "the changes from cluster to cluster count" and "which edge of it is used for the main number was left to a rule fixed beforehand": split in two.
- "does the outside pull stretch them? / on Newton's side?" in Table 3: say what the possible answers are.
- F is used for two different things (shapes and drift). Use F_s and F_d.
- Two sentences that clash: "The hearts are round" and "Newton asks 0.012, we read 0.015 +- 0.002". Two more: "the tide needs some 50 million years" and "Made-up clusters ... need 20 million years near the Sun".

## Would I let it go out as a preprint after the mends?

Yes, after findings 1 to 3, the Hu et al. sentence and the lines on the swing through the disc and the heavy clusters are mended, and after the second programs have filled the gaps. The readings themselves I reproduced; the case against the galaxies' law acting alone is strong, the case against MOND's two field theories is good but not 7 to 8 errors good.
