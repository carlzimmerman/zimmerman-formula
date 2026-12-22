# NWT6 RESULT: three-potential gravity (TRIMOND)

**Word: canonical PASSES STEP 2 ONLY (G3, the planets, fails). Alt PASSES STEP 2 ONLY (G3 fails). BAND IS AN INPUT.**

Information only; changes no gate word; adopts nothing. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Criteria:
`../FROZEN_CRITERIA_NWT6.md`. Plan committed alone first: `CANDIDATES.md` (c891c7c0be). Changes: `DEPARTURES.md`.
**Reviewed:** `../NWT6R_blind_review/REVIEW.md` (d13046ff9c), CONFIRMED WITH CORRECTIONS. Its own solver agrees with Q2 and the boost to about
0.1 per cent; the word stands on both footings. Its corrections are folded in here; the estimator was taken from the record, not rebuilt.

**Read with the word:**
- **The band half of the pass holds only for the total-mass composition** (the pair treated as one body of its total mass). With the
  two-body force and the Galactic field on, the reviewer finds the member above the band's top: by 0.020 (1.778) and 0.025 to 0.028 (2.32) on canonical, by
  0.010 to 0.013 and 0.015 to 0.018 on alt; 1.90 was not computed. This is an estimate: the QUMOND part is solved for two bodies, beta's small part is only scaled
  by the same factor. QUMOND overshoots by the same amount, so beta is not the cause.
- **It is not agreement with the binaries.** The DR4 separation bins are missed (chi2 44 to 104, line 14.067), worse than QUMOND in all six cases.
  HSX5's four-population set (S4) reads below the canonical floor at all three fields.
- **It is a tuned cancellation.** beta removes 83 per cent (canonical) or 81 per cent (alt) of QUMOND's Q2 at 1.778; no symmetry does it. C is free by about 7 to 12
  per cent either way at one field, but only 3 per cent (canonical) or 1 per cent (alt) if one C is to serve all three.
- **It needs sigma = +1**, and that sign adds a second gradient of the wrong sign to the one QUMOND already has.
- **The binaries give no evidence for beta.** QUMOND (beta = 0) is already in or on the edge of the band in this composition.

## In plain words

In MOND-type gravity the Galaxy's pull distorts a star's field. That distortion speeds up wide binaries, and it also puts a small
stretching force on the Sun's planets. Cassini-type data say the stretching is far smaller than the usual theories give. The record
suspected that the two effects are locked together: remove one and you lose the other. For this family of theories that is not so. One
extra helper field, with no new length, cancels most of the stretching at the Sun and leaves the binaries almost as they were, in the same
Galactic field. The binaries fall in the registered band only when each pair is treated as one body, and their measured pattern with separation is missed. But the galaxy law used here also gives every planet a constant extra pull of about one a0, more than ten thousand times
what Saturn's orbit allows. For a star on its own no theory of this family can remove that, and with the Galaxy's pull added none tried did. So this is not a working theory. It removes one of
the obstacles and leaves the other standing.

## The member

    L = -(1/8 pi G) [2 grad phi . grad psi - a0^2 F] - rho phi ,   a = grad psi / a0 ,  b = grad chi / a0
    F = Q(|a|) + |b - beta(|a|) a|^2 ,   beta = C / (1 + (|a|/5)^2) ,   C = 1.03 canonical, 1.15 alt
    lap psi = 4 pi G rho ;  lap chi = div(beta a) ;  lap phi = div[ nu a - J (b - beta a) ] ,  J = d(beta a)/da

For a round isolated body b = beta a, so the law g^2/(a0+g) = g_N is exact for any beta.

## Step 1 and step 2, law g^2/(a0+g) = g_N, one field for Sun and binaries

Signs: here QUMOND's Q2 is negative (the usual convention has it positive). So at 1.778 and 1.90 the member keeps QUMOND's sign with a
smaller size, and by 2.32 the cancellation has gone past zero (near 2.1).

Step 1: largest residual 9e-13 (line 1e-6). Step 2 lines: |Q2| <= 5.2e-27 s^-2; gamma_v inside the band at that field.

| footing | field (1e-10) | Q2 (s^-2) | part of line, signed | gamma_v base run / six seeds, total-mass composition | band | QUMOND beside: Q2 part of line, gamma_v |
|---|---|---|---|---|---|---|
| canonical | 1.778 | -4.02e-27 | -0.77 | 1.1714 / 1.1689 | 1.1614-1.1814 | -4.57, 1.1764 / 1.1739 |
| canonical | 1.90 | -2.62e-27 | -0.50 | 1.1539 / 1.1572 | 1.1439-1.1589 | -4.91, 1.1564 / 1.1572 |
| canonical | 2.32 | +3.06e-27 | +0.59 | 1.1089 / 1.1135 | 1.1089-1.1189 | -6.06, 1.1189 / 1.1164 |
| alt | 1.778 | -4.77e-27 | -0.92 | 1.1917 / 1.2075 | 1.1917-1.2267 | -4.88, 1.2042 / 1.2113 |
| alt | 1.90 | -3.09e-27 | -0.59 | 1.1817 / 1.1909 | 1.1792-1.2067 | -5.28, 1.1892 / 1.1934 |
| alt | 2.32 | +4.52e-27 | +0.87 | 1.1342 / 1.1384 | 1.1292-1.1567 | -6.60, 1.1392 / 1.1442 |

The same member meets step 2 at all three fields on each footing. That is no extra evidence, since only one field is real; it narrows the allowed C. Two base-run values (canonical 2.32, alt 1.778) sit exactly on the band's floor,
and one population scatters by about 0.01, so those two are marginal in the binaries.

## Step 3

- **G3 fails.** Extra pull at Saturn 1.36e4 (canonical) and 1.64e4 (alt) times 6.9e-15 m/s^2; at Mars 6.7e4 and 8.1e4 times 1.40e-15. This is the isolated law itself (about
  one a0). For an isolated body it is proved for every member (`NWT6.lean`, `saturn_fails`). With the Galactic field on, the reviewer shows that no member
  of the built subclass with a power-law beta escapes: a beta strong enough to cancel it brings a dipole 1e10 times the Saturn line and spoils the Newtonian limit.
  For a general F the same order count applies, but that is an argument, not a proof. The chosen member's own new terms are harmless (dipole at most 0.024 of the line).
- The other gates were not run, as the criteria say. G8, non-relativistic part: the gradient form is indefinite for every member
  (`gradient_form_indefinite`). QUMOND has one healthy and one wrong sign; with sigma = +1 there is one healthy and two wrong (sigma = -1: two and one). Only sigma = +1 lowers
  the quadrupole, so the feature that makes the pass adds the second wrong sign. Whether these are ghosts needs a relativistic form, and G0 is open: there is none here.
  "Attractive at every angle" does not address this.

## Does the lock argument cover this class?

No. LOCK_ESCAPES section 3 ties Q2 to the binaries through the response L0. For a general F(a.a, b.b, 2 a.b) (`nwt6_algebra.py`):
- The response along the field and across it is fixed by the isolated law for every member. So no member is isotropic, and none
  reproduces ARA3's family A.
- The response at angles in between is free. Here it is T = nu + y nu' cos^2 + (a beta')^2 sin^2 cos^2. QUMOND and AQUAL have two different curves
  between the same ends.
- Q2 is made at 0.3 to 3 r_M by that free part. In the scan (3,600 cells per footing: 240 shapes, 5 values of Q2 within the line, 3 fields) gamma_v
  ran from about 1.15 to 1.51 at canonical 1.778 with Q2 under its line, and 43 to 66 per cent of the graded cells
  fell in the band, depending on field and footing. Every graded cell has sigma = +1. (QUMOND itself is in
  or on the edge of the band, so the share in the band says that beta need not spoil it, no more.)
E2 in LOCK_ESCAPES ("alive but doubtful") can be read as: the Q2 and band conflict is escapable in this class; planets decide by the choice of law.

## With the record's other law (information only, changes no word)

The band and the record's Q2 were computed with nu = 1/(1 - exp(-sqrt y)), whose extra pull dies out near the Sun. With it and the **same**
beta: Q2 0.71, 0.40, 0.83 of the line (canonical) and 0.88, 0.52, 1.10 (alt; the last is over); gamma_v in the band at all six in the total-mass composition; Saturn and Mars under 1e-5 of
their lines. So with that law the member passes step 2 (total mass) and G3 at three canonical and two alt fields. **But it too reads above the band once the record's own
two-body factor is used, and that factor is valid for this law** (reviewer, 1.778, base run / six seeds): 1.196 / 1.194 against a top of 1.1814 (canonical), 1.232 / 1.239 against 1.2267
(alt); with the exact factor, field on, 1.201 / 1.202 and 1.242 / 1.241. It must not be quoted as a pass of the binaries. It is not the criteria's law. Its other tests
(DR4 bins, Pal 4, SPARC discs, Milky Way) were not run; for bodies whose own field dominates, it acts as the bare law does.

## What speaks against the step-2 pass

- **DR4 separation bins.** The criteria's step 2 does not include them, but the record grades binaries on them too (line chi2 14.067). The member reads 64, 58, 44
  (canonical) and 104, 95, 72 (alt) at the three fields: far over, and somewhat worse than QUMOND (56, 49, 32 and 95, 85, 58). So the member meets the registered band,
  not the measured shape. AQUAL, the band's own model, misses the bins too (37.5 and 74.5 in the record).
- **Second pipeline** (`nwt6_hsx_*.out`), fields 1.778, 1.90, 2.32. Canonical S4 1.1594, 1.1437, 1.1019: below the floors 1.1614, 1.1439, 1.1089. EXT 1.1680, 1.1522, 1.1055:
  below the floor at 2.32. Alt: S4 1.2225, 1.2019, 1.1525 and EXT 1.2067, 1.1884, 1.1334, all inside.
- **Composition.** The reviewer computed the two-body factor for this law with the Galactic field on (`../NWT6R_blind_review/grade2.out`), base run / six seeds:
  canonical 1.2014 / 1.2014 at 1.778 and 1.1439 / 1.1468 at 2.32; alt 1.2392 / 1.2367 and 1.1717 / 1.1750. All are above the bands. This lane's own printed values with the other law's
  factor (1.206, 1.194, 1.149 and 1.239, 1.222, 1.177) are superseded. The band's top is itself a two-body reading of AQUAL with a cruder factor, so it might move too; that was not computed.
- **Width of the tuning** (reviewer, `windows.out`), change of C allowed by Q2 at 1.778, 1.90, 2.32: canonical -3 to +21, -6 to +16, -13 to +3 per cent; alt -1 to +22, -4 to +16,
  -13 to +1. At the chosen C the field may lie in 1.66 to 2.47 (canonical) or 1.74 to 2.35 (alt).
- **Freedom.** One free function was chosen. Per footing: two numbers set (C, a1 = 5), two exponents chosen, one sign. C was set by Q2; the shape was
  changed after a first member missed the canonical band. Nothing here is a prediction of the binaries.

## Checks

- QUMOND and AQUAL Q2 of the record: 2.4646e-26 (2.4645e-26); 3.177e-26 and 3.570e-26 (3.189e-26, 3.58e-26).
- AQUAL returns all six band floors to four digits; six-seed centres to 0.0013. Isotropic response: 1.2576 and 1.3034 (record 1.2576, 1.3025).
- Far boost against T(s): 0.15 per cent. Q2 by a second discretisation: 0.0001 of the line. An off-centre round body gives no false polar force (KT37's fault):
  4e-4. Doubled grid: Q2 and gamma_v unchanged at the digits printed.
- MUTATE (beta = 0): the word changes on both footings, exit 1.
- Lean: 6 statements, exit 0, standard axioms, no sorry; twin: 4 of 4 altered statements fail, exit 1.

## Limits

- The paper is arXiv:2305.19986; the criteria's number (2305.01589) is Milgrom's generalised QUMOND. Pages read through a tool, PROVISIONAL.
- G3 is proved for an isolated body, shown for the built subclass with the field on, and only argued for a general F.
- Only a subclass was built. Static fields; one body of the total mass for a pair; no stability study beyond attraction at every angle in the static response.
- Q2 reverses sign between 1.90 and 2.32: the pass is a cancellation that holds over this range of fields, not a zero by symmetry.

Files: `nwt6_lib.py`, `nwt6.py` (`nwt6_{canonical,alt}[_MUTATE].out/.json`), `nwt6_algebra.py`, `nwt6_scan.py`, `nwt6_pick.py`, `nwt6_hsx.py`, `NWT6.lean`,
`NWT6_MUTATE.lean`, `compile.sh`, `compile*.txt`, `first_run/`.

Termination line: NWT6; information only; changes no gate word; footings never pooled.
