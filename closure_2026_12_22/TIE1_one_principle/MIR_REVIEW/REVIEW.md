**UPHELD WITH CORRECTIONS.** NO SELECTION stands on both footings, but three general statements are too strong: another energy-flipping symmetry keeps the a0 law and forbids every vacuum term, health on de Sitter space does see M(0), and loops can cancel in one (useless) case.

2026-12-22. Information only; adopts nothing; kappa = 1/2 stays FITTED; footings never pooled. `review.py` passes all checks (`review.out`); the altered copy fails 1 and exits 1 (`review_MUTATE.out`). I read Milgrom 2009 (action, eq. 13 to 15, 84 to 89, footnotes 20, 21) and searched Kaplan and Sundrum 2005 for the quoted equations. Arguments marked "by hand" are not in the program.

## 1. The energy-flipping swap (attack 1)

Milgrom's action has beta R on g, alpha R-hat on g-hat, minus 2 (g g-hat)^(1/4) f a0^2 M(z), z = -Upsilon/(2 a0^2). Under g -> -g on both metrics R and Upsilon change sign, and in four dimensions every volume stays the same (computed). "Flips" means I -> -I.

| exact map | action | needs | M(z) | a0 law | M(0) | free volume term |
|---|---|---|---|---|---|---|
| swap | flips | alpha = -beta | zero | **forbidden** | 0 | sqrt g - sqrt g-hat |
| swap | kept | alpha = beta | any | allowed | free | sum |
| **reversal of both signs** | **flips** | **any** | **odd in z** | **allowed** | **0** | **none** |
| swap + reversal | flips | alpha = beta | odd in z | allowed | 0 | difference |
| swap + reversal | kept | alpha = -beta | even in z | allowed | free | sum |

A static field has one sign of z only, so "M odd in z" costs the static law nothing: sign(z) times the measured function is allowed.

- The page is right for the plain swap in row 1, in the twin-symmetric state (equal volumes), with no further derivatives in M.
- It is wrong as a statement about energy flipping in general. SHO21 class A6 names "g -> -g" as well as the mirror sector. The page tested only the mirror.
- Row 1 has two gaps. (a) Milgrom's eq. 89 term (kappa_g - 1/kappa_g) M-bar(z) is odd and legal. Where the two volumes differ by a fixed factor it gives a law again, of free strength. (b) With one more derivative, odd terms exist (by hand: (grad phi)^2 times the Laplacian of phi). I know of none that gives the law.

## 2. The energy-keeping swap (attack 2)

**Values.** V in units a0^2/(8 pi G).

| condition | V | kappa canonical | alt |
|---|---|---|---|
| both flat | 0 | none | none |
| both de Sitter, equal radius | free (automatic when g-hat = g) | free | free |
| M(infinity) = 0, exponential kernel | 12.99 | 1.391 | 1.151 |
| ends opposite, exponential kernel | 6.49 | 1.967 | 1.628 |
| M(infinity) = 0 or ends opposite, form B | none; also a log term, so no clean finite part | none | none |
| de Sitter pull = a0 | 3 | 2.894 | 2.395 |
| de Sitter pull = 2 pi a0 | 118.4 | 0.461 | 0.381 |
| vacuum energy = field energy at a0 | 1 | 5.013 | 4.148 |
| no constant above b = a0, form B / exponential | 0.465 / 0.450 | 7.36 / 7.48 | 6.09 / 6.19 |
| no constant above the handover g = 2b, form B / exponential | 0.182 / 0.170 | 11.76 / 12.17 | 9.73 / 10.07 |

Nine conditions with a value. One is in the window, and there the known relation was put in by hand. No natural condition gives the measured kappa.

**Health.** The page tested flat space with volume terms only. I computed a wave of opposite sign in the two metrics on de Sitter space, with alpha = beta = 1 and Upsilon as M's argument. Let s be the share of the wave's kinetic term that M removes (0 at strong pull, near 1 in the deep law). Then

    mass^2 = -6 s H^2/(1 - s),   H^2 = -a0^2 M(0)/6 (c = 1).

It is negative on de Sitter space for every s between 0 and 1. The sign of M(0) that gives dark energy is the sign that makes this wave unstable, with a rate near H that grows as s nears 1. At exactly zero field the kinetic term is gone, so what happens next is a nonlinear question. This is a warning, not a verdict; other arguments of M were not tried. It fixes no positive V, so NO SELECTION is untouched.

## 3. Regulators (attack 3)

All three factors and both footings are confirmed: 1.128, 0.798, 0.461 and 0.934, 0.660, 0.381. Three additions:
- 1.128 is a ceiling for any cut between 0 and 1. There is no floor.
- The sign is not fixed. A Lorentz-invariant heat-kernel cut gives -mu^4/(32 pi^2), a negative energy (by hand, two massless modes standing in for the graviton). The momentum cut's plus sign is part of the choice.
- The regulator that lands on 0.461 needs a cut-off length of 65 micron. The page's own bound is 38.6 micron. Sharp (30) and Gaussian (35) sit inside it, this one does not (rough comparison).

## 4. "Only without loops" (attack 4)

- True for: 1/G put in by hand, energy at loop order L, a cubic term from loop order L'. The same order for both does not help: the exponent is 6L.
- Not true in general. If 1/G, the energy and the cubic term **all** come from one loop of N kinds of field, then 1/G ~ N mu^2, rho ~ N mu^4, and a0 ~ mu. Cut-off, hbar and N all cancel, and kappa is of order one. The price: mu = 4e-34 eV, a length of 16 Gpc, and N near 1e123. Gravity would exist only beyond the horizon. Dead, but it is a way out of the sentence. The numerical factor again depends on the regulator.
- The page contradicts itself. Section (b) lists two readings with one-loop energy where mu and hbar cancel.
- L' = -1/2 is not a loop order, but it is what a root-mean-square of a one-loop quantity looks like: a0 ~ mu^2/M goes as the square root of hbar. The posit a0 = sqrt(8 pi G) times the mean square amplitude goes as hbar. To be a pull it must be divided by sqrt(hbar c). The cancellation is put in there.

## 5. The word (attack 5)

NO SELECTION is right. The energy-flipping principle gives no relation between kappa and anything else. TRADE fits one cell only: setting C with M(infinity) = 0 and form B, where kappa is exchanged for the edge. The page already says so there.

## 6. Dismissed too fast? (attack 6)

| seed | generous | strict |
|---|---|---|
| **Reversal, g -> -g on both metrics** | One sentence, no galaxies. It forbids gravity's own constant, M(0) and both volume terms, and keeps the law. This is the right way round, which the page says does not exist | Particle masses and light break it: their actions do not flip when kinetic terms do. A mirror matter living on -g repairs this formally, but it has ghost light and massive scalars with the wrong sign of mass^2 (by hand). Exact, it gives V = 0. Broken, V follows the masses and not a0. No kappa |
| No constant in strong fields | The only condition that ties V to the measured law | Needs form B's edge: TRADE (K247, K249, K493). Settings C and form B fail at the planets (AX1) |
| a0 as a root-mean-square pull | Explains the size mu^2/M and why hbar cancels | Gives 5.01 / 4.15 or a regulator choice. How a random pull makes form B is missing. Near K592 and NWT18 |
| All from one loop | Explains order one with nothing put in | Cut-off at the horizon |

The first is a real omission and should be on the page. None is a principle for kappa.

## Corrections wanted

1. **Answer 3.** Replace by: "With two metrics, the plain swap that flips energy forbids the a0 law in the twin-symmetric state and allows any vacuum energy. A different energy flip, g -> -g on both metrics, does the opposite: it allows the law (M odd in z) and forbids every vacuum term. It leaves no dark energy, and particle masses and light break it, so it gives no kappa either."
2. **Section (c), "Odd powers cannot be built".** Add: "without further derivatives, and at equal volumes. Milgrom's eq. 89 term gives a law of free strength where the volumes differ."
3. **Section (c), last line on SHO21.** Replace by: "A6's 'V = 0' fails for the mirror swap with two metrics. It holds for g -> -g, with one metric or two." Add the reversal as a fourth setting in tables (a) and (e): P0 PASS, P1 FAIL (no density), P2 FAIL (matter breaks it), P3 FAIL.
4. **Answer 4 and the "no ghosts" row.** Delete "health does not see it". Write: "On flat space the volume terms add no pole. On de Sitter space the difference wave has mass^2 = -6 s H^2/(1-s), so M(0) < 0 is a warning sign for health. No value of V follows. NOT DECIDED."
5. **Answer 2.** Replace by: "With G put in by hand and a0 read from a cubic term, the cut-off and Planck's constant cancel only at the classical order. They also cancel if G, the energy and the cubic term all come from one loop, but that needs a cut-off at the horizon. The posits of section (b) cancel them by construction."
6. **Regulators.** Add the ceiling, the open sign, and that the 0.461 case needs 65 micron, longer than the bound of 38.6 micron quoted in (d).
7. **Gate P7, setting A.** "Near 30 to 65 micron" becomes "near 30 to 35 micron for the two cuts still inside the bound".
8. **Edge.** "105 a0 for kappa = 1/2" is canonical only. On alt it is 73 a0. The measured one-error ranges are about 101 to 159 (canonical) and 101 to 160 (alt).
9. **Value list.** "Twelve, no hit" becomes: "Twelve. One, 0.461 / 0.381, lies in the window; it comes from a posit and a chosen regulator and is no evidence."

## Not checked
The mu^6 factor, the decay rate beyond a reading, 1202.1239 and the abstract-only sources. De Sitter health for arguments of M other than Upsilon, for waves of other types, and beyond second order. Cosmology of the reversal with unequal metrics (a proportional pair gives z = 0 and no dark energy, by hand).
