# KSY1 departures

**Sources.**
- **D1-D5 and D7-D9:** found by an independent review (an Opus subagent, which read both scripts against the criteria and
  the reference code) or by the run itself.
- **D6:** found by me, from the randoms' own profile.

None changes the T4 word or the lane word. Two change other words: D1 changes the frozen code's overall reading, and D6
changes T2's word.

## D1 (the frozen code reads NO VERDICT): K2 was evaluated per lens, not on the stacked bin

**What happened.**
- The criteria ask that the planted profile's recovery match Delta Sigma_p "at the bin's weighted mean R" to 2 %.
- `ksy1_stage.py` evaluated that per lens and bin cell: 25,210 cells, some holding 2-3 sources.
- There the gap between <1/R> and 1/<R> can approach the Kantorovich bound (1 + b)^2 / (4 b) - 1 = 2.37 % for the bin
  width b = 1.359. One cell reached 2.15 %, so K2 read FAIL. Under the frozen code every word is therefore NO VERDICT.

**The repair.**
- `ksy1_stage_recheck.py` evaluates K2 on the stacked bin (sums over the 2,000 planted lenses): 0.80 % at most, 0.61-0.80 %
  per bin. The exact recovery is 1.3e-14.
- It also checks the 478.8 unit factor against an independent value (2.7e-4).
- K1 (cfg110 sums reproduced exactly, 0.0e+00) and K3 (patches equal CFG96's) pass as run.

**Word:** with K2 on the stacked bin, every check passes. The words below are read under D1.

## D2: the ratio r_S divides by a W10 profile that is near zero

**The problem.** The frozen data vector is D_S = B21 x (ESD_rec,S / ESD_rec,W10). In mass bin 1 at R = 2.60 Mpc (inside
G3M), the re-measured W10 ESD is -0.03 +- 0.16. There r_S = 13-44, which breaks:
- the rungs' G3M groups (log A undefined: A <= 0);
- their chi^2 (HF 1,190 / 48).

**What it does not affect.**
- G1M decides the T4 word. There the W10 ESD is at least 1.29, at >= 4 sigma, so the frozen ratio form is well defined.
- The word is taken from the frozen ratio form.

**The added form.** An additive form, D_S = B21 + kappa_b (ESD_rec,S - ESD_rec,W10), is defined at every point.
- kappa_b = B21 / ESD_rec,W10 averaged over the inner group I of bin b: 1.135 / 1.141 / 0.823 / 0.856.
- It gives the same T4 word on both footings (the word is not FRAGILE).
- The full G11a grades on each rung are reported from it.

**A design point, stated rather than changed.** The covariance C_S = C_B21 (x) s s^T scales B21's errors by the subset's
noise. It does not carry the noise of the ratio itself. That noise sits in sigma_Delta, which comes from the 50 jackknife
replicates.

## D3: a non-positive amplitude crashed the run

`grade()` returns log A = None when A <= 0 (D2's G3M). The replicates and printouts now treat it as NaN, with a count. No
G1M replicate was undefined.

## D4: KRR1's known answers are now gated

- ISO1 gates on KRR1's KA1-KA5. The first script printed them without gating; they are now in the check list. All four
  builds pass.
- The HF build (`sls1_nb.npz` with the host-free mask) has no frozen reproduction twin. The review confirmed that
  `sls1_nb.npz` was counted over exactly those 40,667 lenses.

## D5: T3 scales every point

The criteria compute the jackknife / B21 sigma ratio "per point at G1M and G3M". The regrade applies the measured ratio to
all 60 points. Scaling G1M and G3M only is also reported, and it FAILS too.

## D6 (changes T2's word): the frozen randoms sit on real galaxies

**What went wrong.**
- The frozen design put each random on a source-galaxy position, "so it lies inside the source footprint".
- Those positions are real galaxies with their own lensing. Their stacked profile rises to 10 Msun pc^-2 at 35 kpc, and
  they have 7-15 % more source pairs than the lenses.
- The frozen T2 therefore measured galaxy-galaxy lensing by the source galaxies: +1.03 +- 0.12 Msun pc^-2 at G1M, which
  reads RANDOM SIGNAL MATTERS. That is not an additive systematic.

**The redo.**
- `ksy1_stage_d6.py` draws uniform points on the sphere over each KiDS region's lens extent. A point is kept if a source
  lies within 1 arcmin, so it is inside the footprint and outside masked holes.
- Each kept point carries lens i's z and chi by index. Patches use the lens quantile edges.
- `ksy1_t2_d6.py` recomputes T2 with the same statistic. Its check D6a requires the inner profile (0.03-0.10 Mpc) to be
  consistent with zero: chi^2 16.5 / 16, p 0.42, PASS.

**The result.**
- The G1M amplitude is -0.006 +- 0.167 Msun pc^-2, f_rand -0.005 on both footings: RANDOM SIGNAL NEGLIGIBLE.
- The 2 sigma bound is 0.33 Msun pc^-2, which is 28 % of the gap.
- The frozen T4 information line "random-subtracted Delta" used the bad randoms. It is redone with the uniform randoms in
  `ksy1_t2_d6.out`.

## D7 (minor, review)

- T2's weights are the inverse-covariance weights of the randoms' jackknife covariance. The same weights are used for the
  gap, so f_rand is self-consistent.
- The random-subtracted leave-one-out drops randoms by their own sky patch, a spatial jackknife.

## D8 (minor, review)

- The staging checkpoint was written in place, not atomically. No run was interrupted, so it had no effect.
- `ksy1_stage_d6.py` writes its checkpoint atomically.

## D9 (minor, review)

K2's exact half tests only floating-point error and the denominator, so it is close to vacuous. D1 adds the independent
unit-factor check.

## Information added after the run (post hoc)

`ksy1_perbin.py` gives, per mass bin, the subset / W10 ratio summed over G1M and over the inner group I. This shows which
bins carry T4.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
