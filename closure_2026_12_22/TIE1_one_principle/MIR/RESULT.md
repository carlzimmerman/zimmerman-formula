# TIE1-MIR: **NO SELECTION** (canonical) / **NO SELECTION** (alt). Mirror energy can forbid matter's vacuum energy, but with G put in by hand its leftover does not make a0, and no energy flip tried here fixes kappa

2026-12-22. Information only; adopts nothing; no gate word moves; **kappa = 1/2 stays FITTED**. Footings are never pooled. **Not blind** (`PLAN.md`). `mir.py` passes 15 of 15 (`mir.out`); the altered copy fails 3 (`mir_MUTATE.out`). Reviewed: UPHELD WITH CORRECTIONS (`../MIR_REVIEW/REVIEW.md`); all nine are folded in, see the last section.

## The answer in short

1. With one metric, gravity's leftover can be the dark energy. With G put in by hand it gives **no** a0 of the right size at any loop order.
2. With G put in by hand and a0 read from a cubic term, the cut-off and Planck's constant cancel **only at the classical order**. They also cancel if G, the energy and the cubic term all come from one loop, but that needs a cut-off at the horizon. The posits of section (b) cancel them by construction.
3. With two metrics, the plain swap that flips energy **forbids the a0 law** in the twin-symmetric state and **allows any vacuum energy**. A different energy flip, g -> -g on both metrics, does the opposite: it allows the law (M odd in z) and forbids every vacuum term. It leaves no dark energy, and particle masses and light break it, so it gives no kappa either.
4. The swap that does not flip energy allows both. The vacuum's value stays a free number. Its sign matters for health on de Sitter space, but no value follows.

## (a) The settings

| | setting | what breaks the symmetry | plays rho | plays a0 |
|---|---|---|---|---|
| A | one metric, matter +L, mirror matter -L (Kaplan and Sundrum) | gravity's own action | zero-point energy of gravity's waves, cut at mu | nothing |
| B | two metrics, swap with I -> -I (Milgrom's main choice, alpha = -beta) | the interaction M itself | Lambda (sqrt g - sqrt g-hat), allowed | M, forbidden if the symmetry is exact and the volumes are equal |
| C | two metrics, swap with I -> I (alpha = beta = 1) | nothing | -M(0)/2 times a0^2 | the scale in M |
| D | two metrics, reversal g -> -g on both, I -> -I (any alpha, beta) | particle masses and light | nothing: every vacuum term is forbidden | the scale in M, with M odd in z |

## (b) One metric: both leftovers

**Dark energy.** Matter cancels. Two kinds of gravity wave with half a quantum each leave:

| regulator | leftover | mu for the measured dark energy | length |
|---|---|---|---|
| sharp | mu^4/(8 pi^2) | 6.7 meV | 30 micron |
| Gaussian | mu^4/(4 pi^2) | 5.6 meV | 35 micron |
| exponential | 3 mu^4/pi^2 | 3.0 meV | 65 micron |

- The first order is **mu^4**, with mu of a few meV (KS eq. 15, 16). The brief paired mu near 2 meV with mu^6/M_Planck^2. In the paper that term is the next one (eq. 17) and needs about 10 MeV (eq. 18).
- The factor of the mu^6 term is not known to me. The paper gives its size only. I did not compute it.
- A cut in momentum alone gives the waves pressure +1/3, not -1. A further term has to repair that, and it is free. Gravity's own bare constant is not forbidden either; it is only natural at mu^4.

**a0.** A law like form B needs a term g^3/(G a0) at weak pull. At loop order L' its size gives a0 = mu (M_Planck/mu)^(2L'). At order 0 that is 3e21 m/s^2, at order 1 it is 1e82. The needed size mu^2/M_Planck would be order L' = -1/2, which does not exist. Where a0 should act, one loop changes the field energy by 1 part in 1e59.

**The ratio.** With rho at order L: **kappa^2 ~ (M_Planck/mu)^(2L + 4L')**. This is for G put in by hand and a0 read from the cubic term. It is then free of the cut-off only for L = L' = 0. This extends QLR1 (K852), which has the same result without a cut-off.

**The way out, and its price.** Let 1/G, the energy and the cubic term all come from one loop of N kinds of field: 1/G ~ N mu^2, rho ~ N mu^4, a0 ~ mu. Then cut-off, hbar and N all cancel, and kappa is of order one. But mu is then 4e-34 eV, a length of 16 Gpc, with N near 1e123. Gravity would exist only beyond the horizon. Dead, and its number again depends on the regulator.

**If a0 is put in by hand.** Take a0 = sqrt(8 pi G) times the mean square wave amplitude. It must be divided by sqrt(hbar c) to be a pull, so the cancellation of mu and hbar is put in there. The regulator stays:

| regulator | canonical | alt |
|---|---|---|
| sharp | 1.128 | 0.934 |
| Gaussian | 0.798 | 0.660 |
| exponential | 0.461 | 0.381 |
| exp(-(k/mu)^p), p = 0.25, 0.5, 4, 50 | 0.010, 0.135, 1.000, 1.127 | times 0.827 |

So the ratio is a **regulator choice, and that choice is continuous**. 1.128 is a ceiling for any cut between 0 and 1; there is no floor. The sign is open too: a Lorentz-invariant heat-kernel cut gives -mu^4/(32 pi^2) for two massless modes, a negative energy. The 0.461 is exactly sqrt(2/(3 pi)), the known number. Here it comes from an accident of 1/3! in one regulator, with a posit in front. That regulator also needs a cut-off length of 65 micron, longer than the bound of 38.6 micron quoted in (d); 30 and 35 are inside it (rough comparison). **It is not evidence.** A second reading (field energy of a0 equals the leftover) gives 5.01 / 4.15. There mu, hbar and the regulator cancel by construction, 8 pi is put in by hand, and it misses.

## (c) Two metrics

Milgrom's action has the interaction -2 (g g-hat)^(1/4) f(kappa_g) a0^2 M, with kappa_g = (g/g-hat)^(1/4) and z = -Upsilon/(2 a0^2), where Upsilon is built from the difference of the connections.

**Plain swap that flips energy (B).**
- M's arguments are quadratic in the difference of the connections, so they do not change sign. Odd powers cannot be built without further derivatives. At equal volumes the swap then demands f(1) M = -f(1) M: **M = 0 at every pull**, up to corrections of order phi/c^2. The law goes, not just the constant.
- Two gaps. Where the volumes differ by a fixed factor, Milgrom's eq. 89 term (kappa_g - 1/kappa_g) M-bar(z) is legal and gives a law of free strength. With one more derivative odd terms exist, such as (grad phi)^2 times the Laplacian of phi; none is known to give the law.
- Lambda (sqrt g - sqrt g-hat) is odd, so it is **allowed**, with any Lambda. It is Milgrom's own term (eq. 88, 89). Mirror matter's vacuum energy now sits on the other metric and cancels nothing.
- SHO21's A6 line "V = 0" fails for the mirror swap with two metrics. It holds for g -> -g, with one metric or two.

**Reversal, g -> -g on both metrics (D).**
- R and Upsilon change sign, and in four dimensions the volumes do not. So I -> -I needs M odd in z. A static field has one sign of z only, so this costs the static law nothing.
- M(0) = 0, and both volume terms are forbidden, gravity's own constant included. This is the right way round, but there is then no dark energy (checked for equal or proportional metrics only).
- Masses and light break it: their actions do not flip when kinetic terms do. Mirror matter living on -g repairs this only formally; it has ghost light and scalars with the wrong sign of mass^2. If the flip is broken, V follows the masses, not a0. No kappa.

**Swap that keeps energy (C).** It forces f'(1) = 0 (K029) and Lambda = -a0^2 M(0)/2. Then:

| natural condition | what it does to V | kappa canonical / alt |
|---|---|---|
| a twin-symmetric vacuum exists | nothing: it exists for every M(0) | free |
| both vacua flat | V = 0 | no dark energy |
| both de Sitter | only the sign, M(0) < 0 | free |
| no ghosts | flat space: the volume terms add no pole. De Sitter space: the difference wave has mass^2 = -6 s H^2/(1-s), so M(0) < 0 is a warning sign for health. No value of V follows | NOT DECIDED |
| no constant in strong fields, M(infinity) = 0 | V = half the area under the law's extra pull; the sign comes out right | exponential kernel 1.391 / 1.151 (K026); **form B: no finite V** |
| the two ends opposite | half of that V | 1.967 / 1.628; form B: none |

- In the health row, s is the share of the wave's kinetic term that M removes: 0 at strong pull, near 1 in the deep law. H^2 = -a0^2 M(0)/6 (c = 1). The sign of M(0) that gives dark energy is the sign that makes this wave unstable. This is for M of Upsilon only, at second order.
- The fifth row is the best condition found. It would link the vacuum to the law. But form B's extra pull never dies away in strong fields (it stays near a0, so I grows as 2Y), so V needs an edge: at 105 a0 (canonical) or 73 a0 (alt) for kappa = 1/2. The measured kappa puts it at 125 a0 on either footing, with one-error ranges of about 101 to 159 (canonical) and 101 to 160 (alt). The edge is free: TRADE, as K247, K249 and K493 found. An edge at the Planck pull gives 6e-31 (K032).
- The condition is not protected. Matter's vacuum energy, -rho_vac (sqrt g + sqrt g-hat), respects this swap. Each metric would need its own mirror matter as well, four sectors in all. Then the vacuum problem moves back to setting A.
- Milgrom says himself that a0^2 near Lambda rests on M being of order one (footnote 21). The mirror does not supply that.

## (d) Decay into ghosts

| version | cut-off | published limit | P5 |
|---|---|---|---|
| dark energy = mu^4 | 3 to 7 meV | [3 MeV](https://arxiv.org/abs/hep-ph/0311312), newer [19 MeV](https://arxiv.org/abs/2308.12989) | passes by more than eight powers of ten in mu, **if** gravity breaks Lorentz symmetry there |
| dark energy = mu^6/M_Planck^2, factor 1 | 23 to 39 MeV | same | above both limits; a smaller factor makes it worse. The paper's own rounder 10 MeV lies between them |
| Lorentz-safe version ([1202.1239](https://arxiv.org/abs/1202.1239)) | their limit: below 1.8 to 5.6 meV | their Newton limit: above 2 meV | almost closed: the newer [38.6 micron](https://arxiv.org/abs/2002.11761) is about 5.1 meV |

Setting B has a ghost graviton at every background (BMX1). For setting C the record allows no verdict on ghosts (retraction of 2026-08-19), and its difference graviton loses its kinetic term at weak pull (BMX1). On de Sitter space that wave has a negative mass^2, see (c).

## (e) Gates

| | A one metric | B swap, flips energy | C swap, keeps energy | D reversal, flips energy |
|---|---|---|---|---|
| P0 reason | PASS | PASS | FAIL: it is no longer the principle | PASS |
| P1 names all four | FAIL, no a0 | FAIL, no a0 | PASS | FAIL, no density |
| P2 no added constant | FAIL by the letter: matter's is forbidden, gravity's is not | FAIL | FAIL | FAIL: matter breaks it |
| P3 a number | FAIL | FAIL | FAIL, M(0) is free | FAIL |
| P4 speed | no law to time | no law to time | NOT DECIDED | NOT DECIDED |
| P5 quiet | PASS with broken Lorentz symmetry | FAIL | NOT DECIDED | NOT DECIDED |
| P6 limits | NOT DECIDED | FAIL (ghost graviton) | FAIL on record (AX1: planets, form B on both) | NOT DECIDED |
| P7 test | PASS: Newton's law fails near 30 to 35 micron for the two cuts still inside the bound | none | PASS: mirror matter repels | NOT DECIDED |

Not VOID: setting A is allowed by P5. Not RIGHT SIZE ONLY: the size in C comes from one length in M, which is assumed. On both footings the word is the same, since no premise depends on the footing.

## Every value of kappa (canonical; alt is 0.827 times)
1.128, 0.798, 0.461, 0.010, 0.135, 1.000, 1.127 (regulators); 5.013; 1.391 (repeat); 1.967; 6e-31 (repeat). By hand only: 2.05 (pressure one third of the energy, KTN1's share 1/3). Twelve. One, 0.461 / 0.381, lies in the window; it comes from a posit and a chosen regulator and is no evidence. The reviewer's own values are on the review page.

## Sources
- Text read by me: [Kaplan and Sundrum 2005](https://arxiv.org/abs/hep-th/0505265); [Milgrom 2009](https://arxiv.org/abs/0912.0790), action and cosmology sections.
- Through a reader tool, not line by line: [Linde 2002](https://arxiv.org/abs/hep-th/0211048), section on the antipodal model (any constant drops out through averages over the other universe; a leftover needs a flat potential, put in); [Hossenfelder 2008](https://arxiv.org/abs/0807.2838) (sources cancel for two flat metrics; size not explained); [Milgrom 2022](https://arxiv.org/abs/2208.10882), first two thirds (M's form left open); Cline and others 2003; 1202.1239; [2603.03385](https://arxiv.org/abs/2603.03385), a mirror world of 2026 (uses the event horizon and a Planck cut-off as inputs).
- Abstract only: ['t Hooft and Nobbenhuis 2006](https://arxiv.org/abs/gr-qc/0602076); [Moffat 2006](https://arxiv.org/abs/hep-th/0610162) (leftover zero); [Blanchet and Heisenberg 2015](https://arxiv.org/abs/1504.00870); [Boyle and Turok 2021](https://arxiv.org/abs/2110.06258) (no size given); 2308.12989; 2002.11761 (search summary).
- Not opened: Linde 1984 and 1988; the Boyle, Finn and Turok paper itself.

## Slips and limits
- The first run failed one check: my guess for how low the regulator family goes at p = 0.5 was wrong (0.135, not below 0.05). I moved the check to p = 0.25. The claim (no gap) did not change.
- The loop argument is counting of powers. Effects outside every loop order are not covered. L' = -1/2 is what a root-mean-square of a one-loop quantity looks like; how that would make form B is missing.
- Health was tested at second order on flat space (`mir.py`) and, for one kind of wave, on de Sitter space (the review). Not on a galaxy's field.
- The bound of 38.6 micron is for an added pull of Newton's strength. A cut-off is another shape, so the comparison is rough.

## What the review changed
All nine corrections were checked and taken over; none was found wrong. `mir.py` is unchanged. Claims that fell:
- **"The energy flip has it the wrong way round."** True for the plain swap only. I had skipped g -> -g, although SHO21 A6 names it. It keeps the law and forbids every vacuum term. It is now setting D.
- **"Health does not see M(0)."** True on flat space only. On de Sitter space I got the reviewer's mass^2 by a second route, by hand: Upsilon gives the wave the operator (box - 8 H^2), Einstein's part gives (box - 2 H^2).
- **The 0.461 case.** Its cut-off length, 65 micron, breaks the bound of 38.6 micron that this page quotes itself.
- **"Only if no quantum loop is involved."** One loop for everything is a way out. It is dead, because its cut-off sits at the horizon.

The word does not change: NO SELECTION on both footings.
