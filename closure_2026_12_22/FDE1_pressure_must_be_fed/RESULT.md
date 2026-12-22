# FDE1: the medium's pressure has a price, but nothing fixes it. kappa stays FITTED

2026-12-22. Criteria `FROZEN_CRITERIA.md` (be015a39bb), committed alone before any program. Not blind: worked out by hand first.
Independent review: CONFIRMED WITH CORRECTIONS (`audit/AUDIT.md`). All ten are in this page.
Information only; adopts nothing; no gate word moves. Footings are never pooled.

## Verdict

**PRESSURE HAS A PRICE, if dark energy pays and a0 is to stay constant or follow it. PRESSURE NOT FIXED. kappa is NOT derived.**

MGE1 left one number open: the heat pressure P of a medium that fills space, kappa^2 = 4 pi P/(rho c^2). Kappa = 1/2 needs P = rho c^2/(16 pi), about 2 per cent. Space grows and a gas thins out. If a0 is to hold, the medium must be fed. Who pays?

| who pays | what follows | standing |
|---|---|---|
| dark energy | it must fade: 1 + w >= s kappa^2/(4 pi), alt divided by the dark share 0.685 | depends on the pieces, section 1 |
| the cold part | the expansion does not change at all; a tenth or more of the cold part becomes medium | open, with a serious objection, section 2 |
| nobody | the medium thins and a0 was larger in the past | open, narrowly, but a0 no longer follows dark energy, section 3 |

**None of the three says how large P is.** The other natural reason for about 2 per cent, a crystal at its melting point, was tried before and is void (HCM1, K862).

## 1. If dark energy pays

s is the energy plus pressure of one piece in units of k T. For moving pieces held by a constant force, with all energy counted:
s >= 2 (a massless bead on a line), 14/3 (moving in three directions, bound in one), 5 (tied sideways too). Heavier pieces cost more.
An internal ladder with no moving carrier would cost only 1 (review); it is not MGE1's medium.

Constant w against DESI DR2 with the microwave background, alone and with three supernova sets (arXiv:2503.14738, Table 5):

| kappa | pieces | canonical | alt |
|---|---|---|---|
| 1/2 | bead, s = 2 | w >= -0.960 ALLOWED | w >= -0.942 STRAINED [FRAGILE] |
| 1/2 | s = 3 | w >= -0.940 STRAINED [FRAGILE] | w >= -0.913 STRAINED |
| 1/2 | three directions, s = 14/3 | w >= -0.907 EXCLUDED [FRAGILE] | w >= -0.864 EXCLUDED |
| 1/2 | tied sideways, s = 5 | w >= -0.900 EXCLUDED | w >= -0.855 EXCLUDED |
| measured (0.456 / 0.377) | bead | w >= -0.967 ALLOWED | w >= -0.967 ALLOWED |
| measured | s = 3 | w >= -0.950 ALLOWED | w >= -0.950 ALLOWED |
| measured | three directions | w >= -0.923 STRAINED | w >= -0.923 STRAINED |
| measured | tied sideways | w >= -0.917 STRAINED | w >= -0.917 STRAINED |

- FRAGILE: the word sits on its line (3.04 against 3; 2.04 and 2.10 against 2).
- **The words need the microwave background.** DESI with supernovae alone gives w = -0.914, -0.866, -0.872; no case is then more than 1.5 errors too high.
- With further fading allowed (w0, wa), the price is HIGH for s = 14/3 and 5 on both footings, and LOW for the canonical bead. At 1/2 the frozen word LOW for canonical s = 3 and the alt bead is not safe: the Gaussian used is too kind far from its centre, and the chains are no longer on disk.
- What it is good for: **w measured to 0.01 at -1.00, with the cold part known not to pay, would end this medium at kappa = 1/2.** A dark energy that pays was never lower in the past, so neither was a0 (Lean `never_lower_before`).

## 2. If the cold part pays (after the criteria, no frozen word)

The criteria let only dark energy pay. That was a gap.
- With P constant, cold density plus s P thins exactly like matter (Lean `cold_pays`). The expansion shows nothing, and it no longer limits kappa.
- Spent by today at kappa = 1/2: 10, 24, 26 per cent of the original cold part (canonical; bead, three directions, tied), 15, 35, 37 (alt).
- Structure today is lower by nothing, if the loss follows the local expansion, up to 1.7, 3.9, 4.2 (canonical) or 2.5, 5.7, 6.1 per cent (alt), if it is even everywhere.
- **Main objection (review):** space grows mostly in empty regions, so the medium must be made there, where the cold part must exceed 0.10 to 0.26 (canonical) or 0.15 to 0.37 (alt) of its mean. Deep voids hold about 0.1 to 0.2. The bead is marginal there, the others fail.
- Not worked out: what turns cold matter into heat at just the right rate.

## 3. If nobody pays (from the review)

At fixed heat per piece a bound medium thins like matter and a0 goes as a^(-3/2): 2.8 times larger at z = 1. As a power of H that is 1.79, just inside the record's range (0 to 1.82, STANDING, Z2ETA). For s = 14/3 it is 2.08, outside. Then a0 is tied to matter, and its closeness to dark energy today is an accident.

## 4. Can the feeding fix P?

**FAIL, all cases, both footings.** The one rate the law itself offers is a0/c (posited before, CFG360 C4). Dark energy feeding the medium at that rate gives a pure number:

| pieces | kappa canonical | kappa alt | a0 at z = 1 |
|---|---|---|---|
| bead | 0.384 (-1.4 errors) | 0.318 (-1.3) | 0.47 of today's |
| s = 3 | 0.256 (-3.8) | 0.212 (-3.8) | 0.47 |
| three directions | 0.175 (-5.3) | 0.145 (-5.3) | 0.47 |
| tied sideways | 0.153 (-5.7) | 0.127 (-5.7) | 0.47 |

The bead comes near the measured value but fails on the past: a0 would have been half as large at z = 1 (power of H -1.28; the kindest lower end is -0.95). The number also depends on today's dark share, so it is not a constant. In MGE1's medium a0 is the holding force over the charge; if those are constants, a0 cannot grow at all.

## 5. Checks

- `fde1.py` (12 of 12), `fde1_after.py` (4 of 4); their controls exit 1, as wanted. The first version of `fde1_after.py` had a wrong expectation for the expansion and left a term out of the growth; both are corrected and said so in the file.
- Lean: 29 theorems with their helpers, 18 altered copies proved false, standard axioms only (`bash compile.sh`). They certify the averages and the algebra. **They do not certify the cost itself:** that s is at least 2 or 14/3, that a bound direction has no net pressure, and that the rest of the dark sector does not count negatively are argued in prose or taken as hypotheses.
- DESI's values were read from the web page through a page reader, twice, not from the PDF.

Register rows K873, K874.
