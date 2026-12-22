CONFIRMED WITH CORRECTIONS

# NWT6R: independent review of NWT6 (three potentials)

Information only; changes no gate word; adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
Blind step committed first, 6015a89195 (`BLIND_NOTES.md`), before any file of the lane was opened. The lane was not edited.

## In plain words

The Sun half of the claim is right: this theory really does remove most of the Galaxy's stretching force on the planets while leaving wide
binaries almost untouched, so the two are not locked together. The binaries half is weaker than it sounds. The pass holds for the
simplified "one body of the total mass" force. With the correct force between two stars the same member reads above the band. It also misses the
DR4 separation bins. And the extra pull of one a0 on Saturn cannot be rescued by the Galactic field.

## What was derived and computed independently

- Field equations, and exactness of the isolated law for any beta: derived, same as the lane.
- Q2 and the boost are independent functionals. Q2(C) = Q2(0) - K C^2 exactly. Known answer QUMOND 2.4646e-26 (record 2.4645e-26).

One-body boost = sqrt of the sphere-averaged pull over Newton, one solar mass, at 2 / 5 / 10 / 20 kau (`compare.out`):

| footing | field | Q2 mine | Q2 lane (opposite sign convention) | boost mine | boost from the lane's solver |
|---|---|---|---|---|---|
| canonical | 1.778 (blind) | +4.02e-27 | -4.02e-27 | 1.030 1.143 1.184 1.183 | the same |
| canonical | 1.90 | +2.62e-27 | -2.62e-27 | 1.030 1.143 1.174 1.172 | the same |
| canonical | 2.32 | -3.07e-27 | +3.06e-27 | 1.030 1.141 1.147 1.143 | the same |
| alt | 1.778 | +4.76e-27 | -4.77e-27 | 1.035 1.162 1.219 1.219 | the same |
| alt | 1.90 | +3.08e-27 | -3.09e-27 | 1.035 1.162 1.206 1.205 | the same |
| alt | 2.32 | -4.53e-27 | +4.52e-27 | 1.036 1.159 1.173 1.170 | the same |

The population gamma_v was not rebuilt; the lane's copy of the estimator was used, fed with this review's tables.

## Numbered corrections (files are in `../NWT6_three_potentials/`)

1. **The band pass holds only for the total-mass composition; say so in the word** (`RESULT.md` lines 3, 29, 74-76; `DEPARTURES.md` item 6).
   The lane left the two-body reading ungraded because its factor was not valid for this law. This review computed the factor (`twobody.py`): exact
   two-body pull of the QUMOND part with the Galactic field ON, any orientation. Its controls: the record's five Route A factors (1.60 1.68 1.74
   1.69 1.41) come back as 1.60 1.68 1.74 1.70 1.41; the deep limit is met. For this law the isolated factor is 1.44 to 1.46. Results, base run / six seeds (`grade2.out`):

   | footing, field | band | total mass | exact two-body | above the top by |
   |---|---|---|---|---|
   | canonical 1.778 | 1.1614-1.1814 | 1.1714 / 1.1689 | 1.2014 / 1.2014 | 0.020 |
   | canonical 2.32 | 1.1089-1.1189 | 1.1089 / 1.1135 | 1.1439 / 1.1468 | 0.025-0.028 |
   | alt 1.778 | 1.1917-1.2267 | 1.1917 / 1.2075 | 1.2392 / 1.2367 | 0.010-0.013 |
   | alt 2.32 | 1.1292-1.1567 | 1.1342 / 1.1384 | 1.1717 / 1.1750 | 0.015-0.018 |

   So the overshoot is real, not an artefact of the borrowed factor, though smaller in most readings than the lane printed. Caveats: the band's top is
   the same composition for another model (AQUAL), with the factor set to 1 below y = 3.16, where the exact one is already about 1.2 at y = 1 and 1.5 at y = 2;
   beta's own small part was scaled by the same factor, not solved for two bodies. beta is not to blame: QUMOND overshoots by the same amount.
2. **The second pipeline puts the canonical member below the band** (`RESULT.md` lines 73-74 say only that the values "are printed"). S4 reads 1.1594, 1.1437,
   1.1019 against floors 1.1614, 1.1439, 1.1089; EXT is below at 2.32 (1.1055). On alt all six values are inside. Print this.
3. **Sign** (`RESULT.md` lines 31-38). The member's Q2 is signed, QUMOND's is printed unsigned (4.57). In the lane's own convention QUMOND is -4.57
   (`nwt6_canonical.out`), so at 1.778 and 1.90 the member has the SAME sign as QUMOND and at 2.32 the opposite one. As printed it reads the other way round.
   The convention is also opposite to the usual one, where QUMOND's Q2 is positive. State both.
4. **How tuned** (`RESULT.md` line 94 is right but gives no width). See (a) below: add the widths.
5. **"With the Galactic field on, it is computed for the members tried"** (`RESULT.md` lines 16, 47, 92) can be strengthened. See (d).
6. **The gradient matrix** (`RESULT.md` lines 48-49) is worse than stated. See (f).
7. **"The same member meets step 2 at all three fields"** (line 40) is no gain in evidence: only one field is real. It narrows the allowed C instead.
8. **"Not yet reviewed"** (line 7) can now point here.

## The attacks

**(a) A cancellation, moderately tuned.** beta cancels 83 per cent (canonical) or 81 per cent (alt) of QUMOND's quadrupole at 1.778. From `windows.out`:

| footing | C window at 1.778 | at 1.90 | at 2.32 | common to all three | field window at the chosen C |
|---|---|---|---|---|---|
| canonical, C 1.03 | -3 to +21 % | -6 to +16 % | -13 to +3 % | -3 to +3 % | 1.66 to 2.47, i.e. +-20 % (zero at 2.10) |
| alt, C 1.15 | -1 to +22 % | -4 to +16 % | -13 to +1 % | -1 to +1 % | 1.74 to 2.35, i.e. +-15 % (zero at 2.09) |

At any one field C is free over about +-7 to 12 per cent. That is a tuned amount, not a fine-tuned one, and no symmetry makes it. Passing at all
three fields with one C costs +-3 per cent (canonical) and +-1 per cent (alt). The scale a1 is free from about 2.5 to just under 8 (canonical) and 2.5 to 6 (alt) at 1.90.

**(b) BAND IS AN INPUT is strong enough, but for a different reason than it suggests.** The change after the first look is disclosed. Yet with the
final shape the band does not feel C: over the C window gamma_v moves by 0.005 or less at 1.778, and QUMOND (beta = 0) is itself inside the
band at five of the six fields and on its top edge at the sixth. The binaries come from the law and the Galactic field; beta must only not spoil them. The first member missed by
0.005 in six-seed mean, less than one seed's scatter (0.012). Keep the note, and add: no evidence for beta comes from the binaries.

**(c) Report it as a pass on the registered band in the total-mass composition, and not as agreement with the binaries.** The DR4 bins read
64, 58, 44 (canonical) and 104, 95, 72 (alt) against 14.067, worse than QUMOND beside it in all six cases. The band is a prediction of another model
which misses the bins too (AQUAL 37.5 canonical, 74.5 alt, post hoc, in the record). The headline should carry both misses.

**(d) G3 is unavoidable for this law, not only for the members tried.** div w = 0, so w has no mean flux through a sphere, and the field's effect on
the monopole starts at second order. For beta ~ a^k at large a the first-order effect is a dipole pull; the monopole is smaller by n r^2 = 1.8e-6 at Saturn. Computed
(`tail.out`, 1.778 canonical, C = 1): monopole at Saturn 9e-10 a0 at k = -1/2, 2.5e-6 at k = 0.1, 0.05 at k = 0.4, 0.97 at k = 1/2. The law leaves
1 a0. Cancelling it needs k >= 1/2, where the dipole is 1e10 times the Saturn line and Newton is not recovered (k < 1/2 is needed for that).
So no member of the built subclass with a power-law tail is saved. For a general F the same order count applies, but that is an argument, not a proof.
The way out is the law itself, as (e) shows.

**(e) The hopeful line is confirmed for what it says.** With nu = 1/(1 - exp(-sqrt y)) and the same beta, own solver: Q2 0.71, 0.40, 0.83 of the line (canonical), 0.88,
0.52, 1.10 (alt), as printed. The extra pull at Saturn is exponentially small by the kernel; the beta part is far below the line. gamma_v is in
the band in the total-mass composition only. **Here the record's two-body factor IS valid, and the lane did not print the result:** it gives 1.196 / 1.194 (canonical 1.778)
against a top of 1.1814, and the exact field-on factor gives 1.201 / 1.202; alt 1.232 / 1.239 and 1.242 / 1.241 against 1.2267. So this line also reads above the
band when done properly. The common C window is -4 to +1 per cent (canonical) and does not include the chosen C on alt (-1.4 to -0.7 per cent).
Its DR4 bins, Pal 4, SPARC and Milky Way were not run. It stays the best lead of the lane, and must not be quoted as a pass of the binaries.

**(f) Worse than the lane says.** QUMOND's (phi, psi) pair already has one gradient of the wrong sign. The form is 2xy - F2 with F2 containing +sigma z^2, so
its signs are one healthy and TWO wrong for sigma = +1, and two healthy and one wrong for sigma = -1 (determinant = sigma; `compare.out`). The
wrong-signed chi is needed: Q2 = Q2(0) - sigma C^2 K, so only sigma = +1 lowers the quadrupole, and every graded cell of the scan has sigma = +1.
The feature that makes the pass is therefore the feature that adds a second wrong-signed field. Whether that is a ghost still depends on a
relativistic form; constraints could remove it. "Attractive at every angle" does not address it.

## The words

- **What the frozen criteria give, on each footing separately: PASSES STEP 2 ONLY (G3 fails), BAND IS AN INPUT.** Step 2 names the record's estimator; the plan
  fixed the total-mass composition before any number. The word stands.
- **What the evidence supports:** the Sun's quadrupole and the binaries' boost are not locked in this class (firm, reproduced to 0.1 per cent). Step 2 is a pass
  in the total-mass composition only; in the exact two-body composition the member is above the band on both footings. G3 fails for good with this law.

## Not checked

- The estimator itself, HSX5's bands and pipeline, the DR4 bin values and the 5.2e-27 line: taken from the record. The scan's 3,600 cells were read, not rerun.
- beta's part of the force between two comparable masses; the exact two-body reading at 1.90; one mass ratio (0.65) stands for the population.
- AQUAL with the exact field-on factor, which would show how far the band's own top moves.
- Lean files were read, not recompiled. Milgrom's paper was not read. b at infinity is taken as beta a, as in the lane; another boundary value was not tried.
- Slip in this review: `twobody.py` was started twice, so two processes overlapped for about two minutes; its first run lacked the contact term for a light test star (noted in the
  code) and was replaced. No number here comes from it.

Files: `BLIND_NOTES.md`, `blind_solver.py/.out`, `compare.py/.out`, `windows.py/.out`, `twobody.py/.out/.npz`, `grade2.py/.out`, `tail.py/.out`, `run2.sh`.

Termination line: NWT6R; information only; changes no gate word; footings never pooled.
