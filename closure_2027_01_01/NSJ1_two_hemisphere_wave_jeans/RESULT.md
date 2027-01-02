# NSJ1 result: when the north and south halves of the disc are read as one even potential plus a disturbance, our own DR4 Jeans measurement reaches 3 sigma against ODF1's flattened shape. The second program reaches it on alt but not on canonical, so the frozen headline is EXCLUDES on alt and CANNOT TELL (split) on canonical. The round reading and the halo are ALLOWED.

2027-01-01. [Frozen page](FROZEN_CRITERIA.md) 0b41dfe894 (sha256 54852f09a758ef490977ca1266d389d2cb43b87be240b358248429ce71d93aa7),
committed alone before any program, before any mock and before the lane read MPD6's rows. [Departures](DEPARTURES.md):
D1 (information), D2 and D3 (POST_HOC, information), D4 (information). **INFORMATION ONLY.** DR4 is public, MPD6 had
already measured these rows (its halves were known before the page was written, declared in section 0), and the
measurer is the theory's author. So this is not blind under G16-P and moves no gate word. kappa = 1/2, 5.41 and L* are
FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.

## The words (frozen rule: the headline is J1-Seg's word when J2-Seg gives the same word, otherwise CANNOT TELL (split))

| | canonical | alt |
|---|---|---|
| **HEADLINE, ODF1's flattened shape** | **CANNOT TELL (split)** | **EXCLUDES** |
| J1-Seg = Phi(0.4) - Phi(0.1) = **238.2 +- 8.3 (stat) +- 31.3 (total)** vs smallest ODF1 341.6 / 361.1 | n = **+3.30, EXCLUDES** | n = **+3.92, EXCLUDES** |
| J2-Seg (second program) = 231.3 +- 8.5 +- 41.5 | n = +2.66, CANNOT TELL | n = +3.13, EXCLUDES |
| J1-Full = Phi(0.4) - Phi(0) = 261.6 +- 10.2 +- 37.0 vs 376.1 / 397.7 | n = +3.09, EXCLUDES | n = +3.68, EXCLUDES |
| J2-Full = 257.5 +- 9.2 +- 37.9 | n = +3.13, EXCLUDES | n = +3.70, EXCLUDES |
| **HEADLINE, round reading RM-v** (25 counts) | **ALLOWS** (J1-Seg: 24 of 25 allowed, most generous n = -0.03; none too heavy or too light) | **ALLOWS** (24 of 25, n = 0.00) |
| **HEADLINE, predicted halo** (4 M200 x 25 counts, footing-free) | **ALLOWS** (J1-Seg 92 of 100, J2-Seg 100 of 100; none too heavy) | same |
| Baryons alone (information) | allowed on 25 of 25 counts (n -1.55 to +1.36) | same |
| Mocks: 7 families x 5 seeds (3 no wave, 3 bending, 1 breathing), J1 and J2, Seg and Full | all 28 PASS (largest mean bias: J1-Seg 3.5 %, J1-Full 5.9 %, J2-Seg 6.4 %, J2-Full 7.0 %) | |
| Coverage line (breathing mock Ab) | PASS: J1 error 9.3, J2 17.6, both under 27.3 (but only through the 10 % arm, D3) | |
| Sabotages S1, S2, S3, S5 (required) | all BITE (S5, the north half alone, +16 % on Aw) | |
| S6 (information): raw second moment, m1 not removed | does not bite (-2.4 %): the mean motions are too small to matter | |
| K2 (MPD6's 24 files, hashes, 554,390 rows) | PASS | |

**In plain words.** MPD6 found the flattened shape 2.1 and 2.5 total sigma away. Its error was set by the north and
south halves disagreeing (270.8 against 205.5). This lane treats that gap as what it looks like: the disc is not in
a steady state, and its vertical wave makes one half read high and the other low. In the vertical Jeans equation,
the part of the wave in which the whole disc moves up or down (bending) drops out exactly when the two halves are
averaged with one even potential. So the gap is no longer counted as an error. The part that stays (breathing) gets
its own error term. Mocks in which a real bending wave of this size was set going and left to wind up for 0.3 Gyr
show the average landing on the true potential within 0.6 to 3.5 %, while each half alone is off by 10 to 20 %.

With that, the total error falls from 47.4 to 31.3, and the primary program puts ODF1's smallest value 3.3 sigma
(canonical) and 3.9 sigma (alt) above the measurement. The registered second program, which fits one function across
the plane, agrees on the value (231.3) but is looser (41.5). Its largest terms are its own fit-form change (22.6) and
its larger mock floor. It gives 3.13 on alt and 2.66 on canonical. By the rule frozen so that the word does not hang
on one program, the headline is **EXCLUDES on alt** and **CANNOT TELL (split) on canonical**. Phi(0.4) - Phi(0)
excludes on both footings in both programs (3.1 to 3.7), but it is the printed second line, not the headline.

The round reading and the predicted halo sit at the measurement on almost every count (n near 0). So do stars and
gas alone. This test therefore cannot tell the round reading from baryons alone. What it shows is that the extra
pull of the flattened shape is too much.

## 1. The data (MPD6's rows, not refetched)

129,538 giants within 800 pc, with 126,992 single-star RVs. About 3,500 to 4,300 per 25-pc slice near the plane in
each hemisphere, and every slice below 0.775 kpc is valid in both. Mean motion away from the plane, m1, is small in
both halves: mostly within 1 km/s below 0.4 kpc, at 0.3 to 0.7 km/s per slice errors. The breathing part
(m1_N + m1_S)/2 has rms about 0.4 km/s and the bending part about 0.4 km/s. The hemisphere estimates are E_N = 270.8
and E_S = 205.6, so the fitted bending nuisance is B = +32.6 (Seg) and +31.7 (Full). The north/south count ratio
rises to 1.17 at 0.26 kpc and falls to 0.94 at 0.39 kpc. This is the known north/south number asymmetry, and it is
where the gap comes from (D2). The slice table is in [`nsj1.out`](nsj1.out).

## 2. Error budget (COMPUTED, `nsj1.py`)

| term | J1-Seg | J2-Seg | J1-Full | J2-Full |
|---|---|---|---|---|
| bootstrap (200) | 8.3 | 8.5 | 10.2 | 9.2 |
| (a) parallax bias x0 / x2 | 10.3 | 10.2 | 10.6 | 12.5 |
| (b) abs(b) >= 5 deg | 4.5 | 4.0 | 5.2 | 5.0 |
| (c) M0 [-1, 0] / [0, 1] | **16.2** (222.0 / 240.4) | 19.7 | 15.7 | 12.8 |
| (d) z_sun 0 / 27 pc | 9.8 | 9.1 | 5.7 | 7.1 |
| (e) fit forms (sigma^2, ln nu, m1) | 8.2 | **22.6** | 15.4 | 16.1 |
| (f) sigma^2 fit range | 2.1 | 2.7 | 1.7 | 1.8 |
| (g) tilt off | 4.5 | 4.5 | 4.8 | 4.8 |
| (h) breathing W_b (omega_b = 161 km/s/kpc) | 12.8 | 14.1 | 16.2 | 15.1 |
| (h2) W_sun 6.8 / 8.8 | 1.1 | 0.9 | 1.1 | 1.0 |
| (i) half-width 0.3 | 5.2 | 6.8 | 4.3 | 5.0 |
| (j) extinction x0.8 / x1.2 | 5.3 | 4.8 | 5.3 | 5.2 |
| (k) cap A <= 1.5 | 6.8 | 5.5 | 5.4 | 7.7 |
| (l) d <= 0.6 | 0.7 | 0.3 | 2.0 | 0.0 |
| (m) 50-pc slices | 1.7 | 0.2 | 0.6 | 0.0 |
| mock floor | 8.3 (3.49 %) | 14.9 (6.44 %) | 15.5 (5.91 %) | 18.1 (7.04 %) |
| **total** | **31.3** | **41.5** | **37.0** | **37.9** |

Every one of the 22 J1-Seg variants lies between 222.0 and 248.4, and every J2-Seg variant between 211.5 and 253.8.
All are far below 341.6. With omega_b = 80.5 (one times the midplane frequency) W_b would be 6.4 in place of 12.8.

## 3. Mocks (COMPUTED before the data, `nsj1_mocks_SABOTAGE_none.out`)

A one-dimensional population of 2,000,000 stars in equilibrium in a known potential. A bending kick of 4 km/s (or a
breathing heat-up by 10 %) is given, the stars are integrated for 0.3 Gyr, and they are observed in MPD6's geometry,
300,000 per mock. J1-Seg mean biases: A0 +0.3 %, B0 -0.5 %, C0 -3.4 %, Aw -0.6 %, Bw +0.2 %, Cw -3.5 %, Ab -3.4 %.
On Aw the north half alone is off by +19 % and the south by -20 %. MPD6's pooled estimator is off by only -1.7 % on Aw,
so the old base value was never badly biased by a bending wave. What changes here is that the gap is no longer counted
as an error. J2 runs 1 to 7 % low on every family, which is why its floor is larger.

## 4. What this adds to the decision on the flattened shape under G16-P

- Three of our own looks now agree on the value: MPD3 236.7, MPD6 242.5, NSJ1 238.2 / 231.3. So do stars and gas
  alone, Widmark+2021's full Phi(0.4) = 301.8 (J1-Full -1.1 sigma combined), and MPD2's exclusion of the shape on all
  25 counts.
- With the wave modelled, our own measurement crosses 3 sigma on alt in both programs. On canonical it crosses in the
  primary program (3.30) and stays under in the second (2.66). By the frozen rule the canonical word is CANNOT TELL
  (split), not EXCLUDES.
- What could still move it: the M0 window (16 to 20, the largest term of J1); the breathing part, which cannot be
  read from one snapshot (W_b is a postulated scale and did not on its own cover the breathing mock, D3); and 1D
  physics (radial flux of nu vbar and non-axisymmetric motions are not modelled). A phase-spiral fit (Widmark's
  method) on our own sample would address the breathing term directly.

## 5. Tags and limits

- COMPUTED: `nsj1.py` (with MPD6's `mpd6.py` and KZD1's `kzd1_core.py` imported unchanged), `nsj1_posthoc_pattern.py`.
  sha256 in `SHA256SUMS`. POSTULATED: omega_b, the breathing scale; the round part and the halo taken as of constant
  density inside 0.4 kpc for the segment (shares x 1.0 and x 0.8 give the same words). FITTED: kappa, 5.41, L*.
  Quoted: MPD5, MPD6, MPD3, Widmark+2021.
- The cancellation of the bending term is an algebraic identity of the averaged 1D equations. It says nothing new
  about the theory. No theorem is claimed and there is no Lean file.
- The mocks are 1D, test-particle (the wave does not gravitate) and error-free, with one breathing family. The
  bending mocks reproduce the data's pattern (D2, post hoc).
- Runs: mocks 460 s; sabotages about 2 min each; data 1568 s on a shared machine (one or two cores). Nothing
  deposited; nothing graded.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), [`nsj1.py`](nsj1.py), [`nsj1.out`](nsj1.out),
[`nsj1_results.json`](nsj1_results.json), [`nsj1_calibration.json`](nsj1_calibration.json),
`nsj1_mocks_SABOTAGE_{none,S1,S2,S3,S5,S6}.out`, [`nsj1_posthoc_pattern.py`](nsj1_posthoc_pattern.py),
`nsj1_posthoc_pattern.out`, `SHA256SUMS`.
