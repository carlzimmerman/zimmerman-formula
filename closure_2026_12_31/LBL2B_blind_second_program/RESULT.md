# LBL2B, blind second program: result

## Verdict

**One halo: yes, in all four falls.** One label wins everywhere. The smaller kind stays at 0.05 or less from 0.5 (1e10 with 0.15) to 1.1 billion years (1e11 halves) on, and is at 0.0005 or less at the end. Which of two equal halves wins is chance.

**On the law:**
- 1e10, equal halves and 0.15: **yes**, with a wide margin (worst miss 0.012 and 0.003 dex; the line is 0.10).
- 1e11 with 0.15: **yes** (worst miss 0.021 dex; a second draw and a run with 16,000 cold bits agree, at most 1 bit breaks).
- 1e11, equal halves: **not safe**. The counted run passes by a hair (0.087 dex at 2 kpc). Five more runs of the same fall give 0.075, 0.14, 0.17, 0.21 and 0.22 dex there. From 7 kpc outward all six are on the law. The excess in the middle is made by broken bits alone: 0.3 to 1.3 per cent of the cold field breaks when the squeezed halo springs back, feels no push any more, and about half of it sinks to the very middle. The calm part by itself is within 0.02 dex of the law out to 50 kpc, and within 0.03 at 74 kpc, in every run.

**Sabotage** (a bit never goes over) keeps two labels, half and half to the end, and is off the law by up to 0.54 dex. The test bites.

**Energy.** With the exact drop of F_1 + F_2 booked as heat, the energy strays by 0.0001 to 0.008 of the binding. By the letter of my own frozen line (heat of a bit that goes over = m (H_own - H_other)) both equal-halves falls miss the 5 per cent (0.42 and 0.37). So by the frozen page the two falls with 0.15 are PASS, and the two equal-halves falls are "one label, on the law, reading not valid". That word stays. The cause is the book, not the motion (section 3).

## 1. The counted runs (draw 1, frozen settings)

| fall | worst miss, dex (at kpc) | smaller kind at 0.5, 1, 2, 3, 4 billion years | at 0.05 or less from | broken | energy strays, exact / by the letter | by the frozen lines |
|---|---|---|---|---|---|---|
| 1e10 equal halves | +0.012 (2.0) | 0.240, 0.0043, 0.0003, 0.0003, 0 | 0.66 | 0.0005 | 0.0002 / 0.42 | one label, on the law, reading not valid |
| 1e10 with 0.15 | +0.003 (13.5) | 0.050, 0.0005, 0, 0, 0 | 0.50 | 0 | 0.0001 / 0.016 | PASS |
| sabotage, 1e10 halves | +0.537 (13.5) | 0.5 throughout | never | 0 | 0.00001 / 0.00001 | two labels, off the law |
| 1e11 equal halves | +0.087 (2.0) | 0.500, 0.117, 0, 0, 0 | 1.10 | 0.0035 | 0.008 / 0.37 | one label, on the law by a hair, reading not valid |
| 1e11 with 0.15 | -0.021 (73.6) | 0.150, 0.0008, 0.0005, 0.0005, 0.0005 | 0.82 | 0.0003 | 0.0007 / 0.016 | PASS |

All ten radii of every run: grades_counted.out, grades_information.out.

## 2. What happens in a fall

While the two halos first pass into each other no bit changes its label: at first most bits are at rest in their own halo and rule 5 blocks the touch; later many touches slow the bits, but each is still held by its own halo and no place is open. After the star bodies have passed each other (at 0.32 to 0.34 billion years at 1e10, 0.56 to 0.60 at 1e11) they slow down 13 to 43 kpc apart, and most places where the halos overlap become open. Then bits change label at each touch. Between equal halves they go back and forth (5,772 one way and 7,770 the other at 1e10) until one label is ahead; its wall is then the deeper one and it takes the rest within about 0.2 billion years. In the falls with 0.15 the larger halo takes nearly all at once. A few stragglers last longer, since a halo without a push field has no open place and a bit at rest in the large halo shields itself; 2 of 4,000 were still there at the end of the 1e11 fall with 0.15. The cold field then swings, calms down by touches, and is on the law after about 1.5 billion years at 1e10.

## 3. The energy line

In the open moment about 250 bits change label within one round of touches (1e10 halves), all reading the same fields, so each books a fall that the others have already used up. Departure D1 works out all fields anew after every single change. With it 1e10 equal halves meets the line also by the letter (0.042) with the same outcome, but 1e11 equal halves still does not (0.090). The rest is the bit's own charge: it sits in H_own but not in H_other, so one change sets free less than the letter says, on average by 240 (km/s)^2 at 1e10 and 1,100 at 1e11 (books.out), and thousands of changes add up. **The exact drop is the right book for bits of finite mass.** If "the binding" is taken as the gravity alone, the strays by the letter are 5 to 7 times larger (D1, 1e10 halves: 0.25); by the exact book every run but the sign test below stays under 0.05 in either sense.

## 4. Information runs

| fall | run | worst miss, dex (at kpc) | smaller kind at the end | broken (in the middle) |
|---|---|---|---|---|
| 1e10 halves | D1 | +0.022 (2.0) | 0.0003 | 3 |
| 1e10 halves | D1, draw 2 | +0.012 (2.0) | 0 | 2 |
| 1e10 halves | D1, cells 0.6 kpc, double step | +0.019 (2.0) | 0.0008 | 0 |
| 1e10 halves | D1, "open at either place" | +0.010 (23.3) | 0 | 2 |
| 1e10 halves | D1, partner = nearest neighbour | +0.008 (23.3) | 0.0003 | 0 |
| 1e10 halves | D1, middle = mean place of the bits | +0.011 (23.3) | 0.0003 | 0 |
| 1e10 halves | D1, H with the opposite sign in the rules | +1.38 (2.0) | 0.25 | 1,951 |
| 1e10 with 0.15 | D1; D1, draw 2 | +0.005; +0.005 | 0; 0 | 0; 0 |
| 1e11 halves | D1 | **+0.140** (2.0) | 0.0005 | 23 (12) |
| 1e11 halves | draw 2; draw 3 | **+0.174; +0.223** (2.0) | 0.0005; 0.0018 | 23 (14); 40 (20) |
| 1e11 halves | cells 0.8 kpc | +0.075 (2.0) | 0.0008 | 11 (5) |
| 1e11 halves | cells 0.8 kpc, 16,000 cold bits | **+0.208** (2.0) | 0.0019 | 206 of 16,000 (96) |
| 1e11 with 0.15 | D1; draw 2 | -0.019; -0.023 (73.6) | 0.0005; 0.0003 | 0; 1 |
| 1e11 with 0.15 | cells 0.8 kpc, 16,000 cold bits, read from 2.0 to 2.6 billion years | -0.044 (49) | 0.0001 | 0 |
| lone 1e11 | at rest, to 2 billion years | 0.007 | | 0 |

At 1e10 at most one pair breaks by speed (2 of 4,000 bits; in the middle they cost about 0.01 dex at 2 kpc), and no reading of a silent place but the sign changes the word. At 1e11 equal halves the bits of the rebounding halo reach 600 to 950 km/s, and most breaks come in one burst at 1.0 to 1.1 billion years, when one label takes over.

## 5. Known answers (all hold; known_answers.out, rule_audit.out)

- Lone galaxy of 1e10, 2 billion years: worst mean miss of any window 0.0035 dex (line 0.05), single snapshots 0.010; energy strays near 1e-5.
- Force against slope of the energy: median difference 3e-7, worst 3e-5.
- Round halo at 48 places, worst of all: D 1.0 per cent, P 0.01, H 0.02, Y 0.1 per cent, frame 0.4 per cent of the speed put in.
- Touches: momentum kept to 2e-19 of the summed size; energy equals the exact book to 3e-15; number of touches within 0.8 standard deviations of the odds.
- Gravity of a round body within 0.8 per cent from 1 kpc on.
- Rule audit: 4,448 touches in six states decided again in plain Python from the written rules: none differs.
- Names of the two halos exchanged (three draws, 1e10 halves, to 0.7 billion years): the same galaxy wins, bit for bit; galaxy 1 once, galaxy 2 twice (label_swap.out).
- The counted 1e10 equal-halves run repeats digit for digit over all 4 billion years with the final core.

## 6. Where the text was silent or contradicted itself

1. **The sign of H (a contradiction).** "Potential energy per mass" and "-y" against "H(r) = - integral from r outward of a0 [E - b S'] dr". I took the potential energy, H = + that integral (negative inside, because the wall outweighs the push). With the opposite sign in the rules a bit at rest is not held by its own halo, two labels stay, half the cold field breaks and the energy is lost: that cannot be meant.
2. Hernquist stars have no edge: cut at the edge of the cold field, all of M inside, half within the given radius.
3. Middle of a halo: where its own P is deepest, on the axis.
4. Frame: the bit itself left out, distances softened by 0.3 kpc; plain 1/distance weights if no push field is left.
5. Partner: a random free one of the 16 nearest in three dimensions, mean density of the two.
6. "At rest" and "open" with speeds before the slowing, "holds" with speeds after it.
7. "Not open (for both bits)": the touch counts as open only if both places are open.
8. When fields are read: held through the round of 2 million years (counted runs), anew after each change (D1).
9. What is booked as set free: the letter, and the exact drop beside it (section 3).
10. Rule 7 for any two calm bits, whatever their labels; the shield of rule 5 not read into it.
11. Rule 6 "if there is any [heat]": booked in any case; in no run was the heat short.
12. "The binding": motion + gravity + F_1 + F_2 at the start.

## 7. How far to trust this

- Firm: one label in all four falls (20 runs; only the sign test differs); the law at 1e10 in both falls (ten runs, all under 0.025 dex) and at 1e11 with 0.15 (four runs, all under 0.05 dex); the sabotage.
- Firm: at 1e11 equal halves the calm part follows the law; the middle 2 to 5 kpc does not reliably, because broken bits collect there, and more of them with more bits.
- Less firm: how many bits break at 1e11. My fields are averaged round the axis and cold bits start with no turning, so they meet in the middle more exactly than in three dimensions; that may raise the number.
- Not tested: anything that is not the same all round the axis, falls past each other, other masses.
- Not fully blind: I had seen by accident that the first program's smaller kind was at 0.1 and 0.2 per cent at 0.7 billion years in the two falls at 1e10. Mine is at 3.2 per cent (equal halves) and 0.08 per cent (0.15) then; the equal halves take until 1 billion years to fall under 1 per cent.

Files: FROZEN_CRITERIA.md, FREEZE_STAMP.txt, DEPARTURES.md, lbl2b.c (core; lbl2b_v1.c is the core as first built, before the switches for departures were added; with all switches off the two give the same digits), lbl2b.py (bodies, driver), known_answers.py, rule_audit.py, label_swap.py, books.py, grade.py, broken_in_the_middle.py, run_all.sh. Run files in _external_data/lbl2b/.

information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED
