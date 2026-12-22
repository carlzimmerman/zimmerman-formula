# NWT31R BLIND (step 1): written before RESULT.md, DEPARTURES.md, any script or any output of NWT31 was opened

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**How blind.** Not fully. The task text gave the headline: best arm "the stronger pull wins", KRR 146 / 123, Li et al. 78 without the law, KRR 388, words PARTLY and LAW NEEDED. The commit list gave the same. Of the lane, only the frozen
criteria and CANDIDATES.md were read. The setting (s 1, concentration 0.8) was given, not found.

**Own code:** `rlib.py`, `rhot.py`, `rg13a.py`, `blind.py`, `blind_scan.py`. **Read from disk:** SPARC rotmod files and Lelli's table; X-COP files; Lovisari's groups; `nwt28_budget.json` (the counted M_200); NWT29's cached matrices
`response.npz` and `li.npz` (the KRR harness and Li et al.'s stack as linear maps of mass steps); HSX3's loader for G13a, with my own mass function injected. Not independent, therefore: the count, the two lens harnesses, the G13a harness.

## Numbers at s = 1, concentration 0.8, lump cut at R200, contracted by the formula in CANDIDATES.md

| rule | footing | G10a (0.0660) | KRR (73.68) | Li et al. (30.58), lump at z 0.3 / 0.1 | X-COP (0.05) | groups R2500 | G13a, two h cells (2) |
|---|---|---|---|---|---|---|---|
| (a) stronger pull wins | canonical | 0.0564 | 146.1 | 26.2 / 30.5 | +0.045 | +0.082 | +1.36, +1.12 |
| | alt | 0.0569 | 123.0 | 29.3 / **33.8** | +0.045 | +0.082 | +1.27, +1.01 |
| (b) baryons + cold | either | 0.0625 | 403.5 | 91.1 / 91.8 | +0.045 | +0.082 | +0.74, +0.54 |
| (c) law only | canonical | 0.0541 | 127.0 | 74.0 | +0.467 | +0.331 | +4.76, +4.26 |
| | alt | 0.0537 | 95.1 | 58.7 | +0.434 | +0.294 | +3.99, +3.51 |

Without contraction: (a) 0.0573 / 0.0558, KRR 169 / 146, Li 21.4 / 24.7; (b) 0.0755 (fails), 394, 77.0. The Milky Way was not run.

**The same lump carried on to 4 R200** (no new number): (a) KRR 136.0 / 118.8, Li 23.9 / 27.8 (z 0.1: 29.4 / 33.1). (b) KRR **228.2**, Li **29.7** (z 0.1: 38.1).

**Own small grid** (s 0.5 to 2, concentration 0.67, 0.8, 1), rows G10a, Li, X-COP, groups together:

| rule | lump | settings that pass the four, of 33 | least KRR among them |
|---|---|---|---|
| (a) canonical / alt | cut at R200 | 7 / 7 | 146 / 123 |
| (a) | on to 4 R200 | 8 / 7 | 136 / 119 |
| (b) | cut at R200 | 0 (least Li 76 at z 0.3, 71 at z 0.1) | none; least KRR 386 |
| (b) | on to 4 R200 | 6 (Li down to 15.3) | 201, at s 1.1, c 0.67 (Li 19 / 25) |

## What the stronger pull is

Discs and light lenses never leave the law: the lump is the stronger one nowhere at lg M_b 8 and 9, inside 4 to 10 kpc at 10 and 10.5 (by at most 11 per cent), and out to 330 to 455 kpc only at 11 and 11.5, by at most 38 per cent
(canonical) or 26 (alt). So the arm is close to "the law in galaxies, the lump in clusters", with a bump in the heaviest lenses.

## My own words, before opening the lane

- **Word one, at this setting: PARTLY on both footings; G11a fails.** Two passes are thin: X-COP by 0.005 dex; Li et al. on alt by 1.3 in chi-square with the lump at z 0.3, and it is a fail (33.8) with the lump at z 0.1, nearer to those lenses. 0.1 more in s cures the second.
- **Word two hangs on the edge of the lump, not on the law.** Cut at R200: LAW NEEDED by the frozen rule. Carried on to 4 R200, the lump alone passes every row that the law's version passes (Li et al. better than the law's version does), and only KRR
  separates them, 201 against 136 / 119. The frozen rule then reads **UNDECIDED** on both footings. A lump that stops dead at R200 with nothing beyond is the less likely of the two pictures, so I give UNDECIDED, leaning on KRR alone for the law.
- **Expected for step 3:** with realistic surroundings Li et al. says LAW NOT NEEDED; KRR stays a fail for both, with the law ahead or level, depending on the lens masses.
