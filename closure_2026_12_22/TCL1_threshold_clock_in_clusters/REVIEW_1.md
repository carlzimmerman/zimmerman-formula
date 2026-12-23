# TCL1, review 1 (independent, hostile)

2026-12-23. Read: the page, both frozen pages, departures, programs, Lean files, blind program's page and A1 output, OPR11, HEQ4, OFC1's loader. My own count: `review/rev1.py`, `review/rev1.out`, with own loaders. I did not compile the Lean files again; I read the statements and the stored logs. Canonical and alt never pooled.

## Verdict: STANDS WITH CORRECTIONS

The numbers and the four words come back. Five sentences are wrong or too strong, or leave out something the reader needs.

## 1. The physics

- **The ceiling follows from the rule as OPR11 writes it.** The sign is right. The mean density is negligible here. D0 is below 1 today. Any shape works, because the flux through a surface is at most its size times the area. Lean proves this for finitely many pieces of surface, not for the continuum.
- **It does not follow from the equation HEQ4 ran.** HEQ4's criteria (line 19) and its program have flux = max(D0, E/(1 + E)) + 0.003 E. That term grows without limit, so there is no strict ceiling. TCL1 names HEQ4 as a source of its rule and drops the term without saying so. The page then calls such a term only a possibility.
- **What the term changes:** at 100 kpc a push of about 230 a0 (K 1.7) or 740 a0 (K 3.2) would be needed on canonical, 130 (1.4) or 550 (2.7) on alt. The pull is a few a0, so nothing can rest there. The bound for settled halos rises by 0.9 per cent. The words stay. The sentence "however hard it pushes" does not.
- **Newton's total less gas and stars is the right cold mass.** In HEQ4's equation the push acts on the cold part alone. Stars, gas and light feel the plain pull of everything. The row with the law on top counts the extra pull twice for this clock; it is a kind test, not a real alternative.
- **The bound for settled halos is right** for a round halo at rest, turning, or with equal motion in all directions and pressure that falls outward. It is not proved for halos that are not round. The page does not say so.
- **"Settled" leaves out mostly radial motion that lasts.** That is not exotic. By hand, for steady radial streams at 100 kpc with r^2 P growing outward and b = 0.1: K = 0.7 needs 470 to 670 km/s on canonical, 520 to 730 on alt. Clusters have such speeds. So the open door is wider than "never settles" sounds. It still ends below K = 1.

## 2. The numbers

| at 100 kpc | canonical, page | canonical, mine | alt, page | alt, mine |
|---|---|---|---|---|
| X-COP mean ln K | 0.52 +- 0.24 | 0.520 +- 0.243 | 0.33 +- 0.24 | 0.331 +- 0.243 |
| CLASH mean ln K | 1.17 +- 0.25 | 1.166 +- 0.248 | 0.98 +- 0.25 | 0.976 +- 0.248 |
| C, main | 4.80 | 4.83 | 3.72 | 3.73 |
| C, A1 | 9.41 | 9.46 | 8.71 | 8.76 |

26 of 28 above the ceiling: confirmed on both (10 of 12 and 16 of 16).

**Other choices, C for main / A1:**

| choice | canonical | alt |
|---|---|---|
| scatter between clusters in place of own errors | 4.87 / 9.24 | 3.83 / 8.56 |
| borrowed stars: median of the seven, not the largest | 4.94 / 9.86 | 3.83 / 9.15 |
| X-COP masses 10 per cent up (gas pressure reads low) | 5.17 / 9.85 | 4.07 / 9.15 |
| CLASH masses 10 per cent down | 4.40 / 8.99 | 3.32 / 8.30 |
| common error 0.15 | 6.20 / 12.19 | 4.79 / 11.29 |
| common error 0.25 | 3.93 / 7.69 | 3.04 / 7.12 |

- **No choice here changes a word.** On canonical C can pass 5, but SHUT also asks 3 errors of each method alone. X-COP has 2.1 on canonical and 1.4 on alt. Even with 0.15 it has 2.8 and 1.8. The page does not print this.
- **0.2 is fair, a little harsh.** I judge 0.1 to 0.15 defensible for the mean of 16 lensing clusters, but I did not derive it. The largest star profile for five clusters is kind to the clock: it gives them 2.1 to 4.0 times their gas at 100 kpc, where the seven measured ones have 0.25 to 0.93.
- **A1 is firm at 100 kpc and beyond.** Its FRAGILE comes from 50 kpc alone, where stars rule.

## 3 to 5. Faults, with the wording I want

**SERIOUS**

1. **The ceiling is stated for more than it holds for.** First bullet, new text: "In OPR11's rule this clock has a ceiling: its flux never passes a0. HEQ4 ran the rule with a small extra term, 0.003 E, that keeps the push finite. With it the ceiling is not strict, but to stand at 1.7 or 3.2 times it the push would have to be about 230 or 740 a0 (canonical; alt 130 or 550 at 1.4 or 2.7), against a pull of a few a0. Nothing rests there." Change point 3 of "Against this result" and the "hole" section to match: the push is infinite there only without that term.
2. **"The bound for settled halos with any motion inside" is false** by the lane's own D3. New text: "the bound for round settled halos that turn or move equally in all directions".
3. **X-COP alone is left out.** Add to the third sentence of the second bullet: "Gas pressure alone stands only 2.1 (canonical) and 1.4 (alt) errors above the ceiling. The frozen line asks 3 of each method, so the word would be CANNOT TELL even with a joined count above 5."
4. **"Galaxies respect the ceiling" is too strong, and the lane's own less kind count is not shown.** `tcl1_real.out` has 25 of 175 (canonical) and 22 (alt) above 1 by 2 errors. The page prints only the blind 6 and 1 at 3 errors. My plain count at 3 errors gives 20 and 17, with speed errors only. New text: "Most galaxies stay below the ceiling. Above 1 by two errors stand 25 of 175 on canonical and 22 on alt; by three errors 6 and 1 if 25 per cent is allowed on ordinary matter (blind). Errors of distance and tilt are not counted." That allowance is why the counts differ; the page does not mention it.
5. **"A loss of energy does not help" is argued, not shown.** "Also empties the clusters" is too strong: a loss removes no matter, it brings the halo to the law's amount. New text: "We expect, but did not run, that a time tau short enough to settle galaxies' halos also brings cluster cores down to the law's amount, a fifth of what is measured, unless fresh matter keeps falling in." Title of the section: "Why we do not expect a loss of energy to help".

**MINOR**

6. Title and fourth bullet give SHUT without its mark. Write "SHUT on both, FRAGILE (at 50 kpc)". Say in the title that this count was added after the main number was seen.
7. "It would have to keep falling in from beyond R500 ... in nearly every cluster". At R500 X-COP stands only 2.5 (canonical) and 2.1 (alt) errors above the law, and CLASH has no R500 here. Write "in 10 of 12 X-COP clusters, by central values; at R500 itself only 2.5 and 2.1 errors". Add my speeds from section 1, marked as by hand.
8. "The threshold clock may do for galaxies". Write: "For galaxies this clock is ONLY STRAINED (OPR11), and its halo forms only if what meets sticks (HEQ4)."
9. The Bullet: the claim is right for the halos CXC2 built, which were made for another clock. Add: "Other halos may do better. Filled to the ceiling out to 2 Mpc, one shows 1.9e14 (canonical) or 2.3e14 (alt) inside 300 kpc; the halves ask 3.0e14 and 2.0e14." So the small half is nearly met on canonical and met on alt. This is already in `tcl1_extras.out`.
10. CLASH at 400 kpc: four of 16 clusters have no point beyond 200 kpc, so that mean is partly carried outward by assumption. Say so or use the 12.
11. "Proved in Lean": add "for the pure rule, on finitely many pieces of surface; the count is not in Lean".
12. **Credit.** OPR11 already says that clusters at rest get the law and no more (1.8 / 1.6 times too little inside R500). HEQ4's Lean already has the halo at rest on the law (`rest_unique`, `rest_is_law`, `one_rest_halo`); L3 repeats it. CLS1 (2026-11-10) already found no resting core for form B's stiff clock in clusters. Name all three. Brada and Milgrom 1999 is the right outside source for the ceiling of the law's extra pull. The cluster shortfall is older than "the 1990s" (from memory The and White 1988, Coma; check before citing).

Termination line: TCL1 review 1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
