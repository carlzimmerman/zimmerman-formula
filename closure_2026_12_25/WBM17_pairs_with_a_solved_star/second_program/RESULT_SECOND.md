# WBM17, second program: wide pairs with a solved star

**CANNOT TELL.** By speed alone the pairs sit on Newton's sky and almost 5 errors from the law's, on both footings. But two gates fail: the strong pairs' speeds depend on the size of their error (G4), and the directions do not fit the orbit shapes taken from ordinary pairs (G3).
Newton is what form B predicts here, so it would be no win for it. Information only; no label changes. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

| beta: 0 = Newton, 1 = the law | canonical | alt |
|---|---|---|
| **beta** | **-0.10** | **-0.04** |
| Newton's skies | 0.03 +- 0.22 | 0.03 +- 0.20 |
| the law's skies | 0.97 +- 0.23 | 0.98 +- 0.21 |
| errors from Newton / from the law | -0.6 / -4.7 | -0.4 / -4.8 |
| second way: registered gamma | 1.0325 | 1.0200 |
| its share of the boost | -0.23 +- 0.34 | -0.26 +- 0.27 |
| share h with a further star | 0.18 | 0.19 |

Pairs: 4,677 (rules 4,597); below a0 760 canonical (750), 867 alt.

## Gates

- G1 pass (known; scatter of the distances 1.00 of the stated errors).
- G2 pass: misfit above that of 88 / 87 of 100 Newton skies; near 50 / 49; far 93 / 90.
- **G3 FAIL:** misfit 29 for 10 means, chance 0.001 on both. Pairs at 2 to 3.5 thousand au move less along their line than WBM8's shapes say, near and far alike; far pairs at 17 to 30 thousand au more.
- **G4 FAIL on alt, close on canonical:** strong pairs with small errors are 5 to 7 per cent slower, against those with large errors, than the skies say: -2.1 errors canonical, -2.65 alt (line 2.5).
- The two ways agree (-0.5 / -1.0 errors apart).

## With shapes fitted to these pairs (asked for when G3 fails; `own_shapes.py`, written after the first reading)

Alpha 0.84 +- 0.18, 1.34 +- 0.27, 1.46 +- 0.43 at 2.5, 8, 20 thousand au: the opposite trend to WBM8's 1.60, 1.01, 0.84. Even so the directions fit poorly (17 for 7, chance 0.02).

| | canonical | alt |
|---|---|---|
| beta | 0.28 | 0.31 |
| errors from Newton / from the law | +1.0 / -2.3 | +1.4 / -2.8 |
| G4 | -2.5, fails | -2.9, fails |

By distance LEANS NEWTON; with G4 again **CANNOT TELL**. The orbit shapes move beta by 0.4 and take the strong word away.

## Rows (WBM8's shapes; word by distance alone)

| row | beta canonical / alt | errors from the law | word |
|---|---|---|---|
| 1 near alone | 0.34 / 0.33 | -2.0 / -2.2 | LEANS NEWTON (its own forecast) |
| 2 far alone | -0.37 / -0.31 | -4.5 / -5.3 | FAVOURS NEWTON |
| 3 periods under 1,500 days | -0.09 / -0.01 | -4.6 / -5.0 | FAVOURS NEWTON |
| 4 error below 0.10 | -0.17 / -0.09 | -4.9 / -4.8 | FAVOURS NEWTON |
| 5 both stars to G 17 | -0.12 / -0.08 | -4.8 / -4.8 | FAVOURS NEWTON |
| 6 only kind 1 | -0.11 / -0.05 | -4.2 / -4.5 | FAVOURS NEWTON |
| 7 published shapes | 0.16 / 0.15 | -3.6 / -3.9 | FAVOURS NEWTON |
| 8 sizes all a^-1.6 | -0.33 / -0.27 | -6.4 / -5.9 | FAVOURS NEWTON |
| 9 solved errors 1.4 larger | -0.14 / -0.05 | -4.8 / -4.7 | FAVOURS NEWTON |
| 10 strong weighted like weak | -0.15 / -0.12 | -4.8 / -5.2 | FAVOURS NEWTON |
| 11 close pairs added | -0.05 / -0.03 | -5.5 / -5.9 | FAVOURS NEWTON |

With the main reading's failed gates applied, no row changes CANNOT TELL. The gates were not worked out again row by row.

## Shown, no vote

- The old pairs in this program (21,662, not the exact old list): -0.05 / -0.03, inside or near the old 0.03 to 0.14; but h comes out at 0.33 there, more than WBM8's 0.18.
- Old and new together: -0.05 +- 0.17 / -0.03 +- 0.15. Not to be quoted alone: it takes the new pairs as if their gates had passed.
- Short orbits alone (799): cannot tell. Both stars solved (237): middle speed 0.555, Newton's skies 0.547.
- Further stars only of the kind Gaia would miss: -0.21 / -0.14, same word by distance.

## Known answers (made-up skies, 40 each)

Newton -0.01 / -0.01, the law 0.95 / 0.96, each +- 0.03. If the true shapes were the published ones: Newton -0.22 / -0.19, the law 0.72 / 0.75.

## What surprised me

- The directions: solved pairs look different from ordinary ones. The same code gives the old far pairs' directions back (5 for 5 means) but the old near ones only roughly (21 for 5, about 0.03 to 0.05 too high), so part of G3 may be this program's (`directions_check.out`).
- All speeds are 5 per cent higher than my masses say. The free scale takes it up.
- Near and far differ (0.34 against -0.37), about 1.7 errors.

## Weak points

- G4 on alt misses its line by 0.15 of an error, and canonical alone passes with WBM8's shapes. I read the rule as: a gate must hold on both footings.
- G3's bins are mine; the rules do not give WBM8's.
- The page with the rules shows the first program's known answers, so those were seen. None of its programs or results was opened.
