# NWT30 result: why the two KiDS stacks disagree

**Errors: REBUILT ERRORS TOO LARGE.**
**Levels and shape: CAUSE FOUND by the letter of the frozen rule, but this lane does not claim it; in substance PARTLY.** It takes three changes together, and the rule allows one or two.

Nobody has repeated these numbers independently. Information only; G11a stays FAILS.

## In plain words

Two measurements of how strongly the same kind of galaxies bend light did not match: the published one and our own from the raw data. Ours had error bars that were too big, because we compared each galaxy with just one random spot on the sky.
That one spot is as noisy as the galaxy itself. The published error bars are about right.

The heights differed for three reasons at once: we had picked a different set of "isolated" galaxies, we used a cruder estimate of how far away the background galaxies are, and our random spots sat so close to the galaxies that they contained part of
the signal. With all three changed, our measurement comes within 1 to 5 per cent of the published one. One question stays open: far from the galaxies, even random spots all over the sky show a small signal. The published numbers match ours only if we
leave it in.

## Levels, published / ours

| | bin 1 | bin 2 | bin 3 | bin 4 | shape p |
|---|---|---|---|---|---|
| before, as NWT29 quoted it (jackknife noise) | 1.018 | 1.009 | 0.797 | 0.864 | |
| before, counted noise | 0.950 +- 0.156 | 0.920 +- 0.083 | 0.879 +- 0.068 | 0.870 +- 0.057 | 0.018 |
| **after: list V8, calibrated n(z) behind each lens, no randoms** | **1.014 +- 0.043** | **1.027 +- 0.031** | **1.045 +- 0.027** | **1.009 +- 0.021** | **0.11** |

- Put any one of the three back and it fails (table in WORDS.md); no pair passes.
- **It is not firm.** The noise shared with the published stack is measured as 0.84 +- 0.04. At 0.88 the shape fails (p 0.0018). The combination was put together after seeing numbers.
- Support that does not use this signal: the pair weights match to 2 to 3 per cent. For all lenses together, where isolation plays no part, the levels are 1.005, 1.010, 1.005, 0.992 (their shape does not match, chi2 100 on 56).

**Why not the letter.** "Boost off" alone passes (0.957, 0.952, 0.924, 0.925), as do two unrelated single changes. They pass only because the noisy randoms make the test weak. With many randoms "boost off" fails (bin 4 0.860, p 0.0016), and the
pair weights show that RAW11's lens list is not the published one.

## Errors

- Published = the shape noise of the file's own pair weights, to 1e-4.
- RAW11's jackknife is 1.440 times the noise counted for its lenses. One random per lens, with the boost, predicts 1.438. Without randoms the ratio is 1.014.
- So 0.6 = 1/1.44 x 0.88, the second factor mainly from the longer published list. GPC1's reading, scatter between haloes, is not needed.

## Which is right

- **RAW11's random points are a fault:** noisy, and within 0.05 deg of a lens, where they carry +0.24 to +0.28 Msun/pc^2 at 1.9 Mpc (about 6 sigma) against 1.04 for the lenses.
- **The two lens lists are both legitimate.** They share 108,904 lenses.
- **Open beyond about 1 Mpc.** Random points over the whole footprint still show +0.14 and +0.18 Msun/pc^2 at 1.9 and 2.6 Mpc (3.1 and 5.4 sigma). The paper says it subtracted randoms with a signal of about 1.85 per cent of the lenses'
  (PROVISIONAL, read on the web). With ours subtracted, the published levels are 1.163, 1.072, 1.086, 1.051 of ours, too high in bins 1 and 3 by the test. Not settled.

## Tried alone and excluded (levels, from 0.950 0.920 0.879 0.870)

| change | bin 1 to 4 |
|---|---|
| n(z) of the source's bin (1a) / one per lens (1b) | 0.893 0.858 0.809 0.794 / 0.869 0.850 0.810 0.803 |
| shifted by Z_B (1c) / lens photo-z width (1d) | 0.901 0.864 0.813 0.805 / 0.861 0.844 0.806 0.799 |
| n(z) of the whole source sample (1e) | 0.778 0.711 0.636 0.611 |
| shear calibration per bin / 0.985 | 0.947 0.918 0.878 0.870 / 0.936 0.906 0.866 0.857 |
| source cut 0.1 / 0.3 | 0.955 0.916 0.856 0.862 / 0.965 0.907 0.890 0.847 |
| Omega_m 0.2793 | 0.963 0.917 0.880 0.877 |
| comoving radius / comoving critical density | 0.814 0.676 0.648 0.638 / 1.370 1.482 1.522 1.558 |
| published mass scale on W10 | 0.871 1.024 0.897 0.837 |
| list B / list V8 | 1.079 1.075 1.182 1.011 / 1.087 1.059 1.193 1.063 |
| rings moved by a tenth | 0.902 0.946 0.903 0.913 (shape p 0.0012) |
| no randoms / many randoms near lenses, boost kept | 0.868 0.964 0.880 0.815 / 0.871 1.006 0.850 0.806 |
| lenses weighted by star mass | 0.708 0.897 0.867 0.864 |

## Part C, information only (chi2 on 48 points, 1 per cent line 73.68)

F agrees best with the published profile. J follows the paper's stated method, with footprint randoms subtracted. Both were chosen before any model was loaded.

| | published | F, jackknife (shape noise) | J, jackknife (shape noise) |
|---|---|---|---|
| **canonical** form B | 199.1 | 155.5 (169.9) | 114.7 (97.0) |
| law alone | 127.0 | 93.4 (107.1) | 65.5 (80.4) |
| law + DCS1's halo | 130.7 | 125.7 (116.4) | 114.3 (101.6) |
| **alt** form B | 195.8 | 154.0 (166.3) | 119.1 (95.3) |
| law alone | 95.1 | 69.5 (79.1) | 59.3 (69.6) |
| law + DCS1's halo | 149.1 | 153.6 (142.0) | 146.1 (133.6) |

- **Form B and the law with DCS1's halo are over the line on every new estimator, both footings.** Form B's light bending is too weak at 0.5 to 1.1 Mpc (data +0.15 to +0.19 dex) and at 1.3 to 2.7 Mpc (+0.17 to +0.25).
- The law alone is under the line on J on alt with both kinds of error. On canonical it is under with the jackknife and over with shape noise, so that case is undecided. On F it is over except alt with the jackknife. This is no pass:
  J rests on the unsettled random points, and it falls below the law by 0.08 (canonical) and 0.12 dex (alt) at 1.3 to 2.7 Mpc.
- The model vectors were built for W10's masses and neighbours, not for list V8.

## Checks

RAW11's stored sums return to 3e-13 and its graded profile to 1e-11; a planted shear returns within 0.09 sigma; the cross shear is consistent with zero; rotated ellipticities scatter as counted; the six known grades return. MUTATE (raw ellipticities
times 1.2): the base levels fall to 0.800 0.776 0.731 0.716, the letter word changes to NOT FOUND, the combination no longer agrees, exit 1.

## Not done

- The random signal at large radius was not traced (masked areas, field edges), and the published pipeline was not found.
- The published lens list itself is not public; V8 is a rebuild. Moving the redshifts by only 0.005(1+z) replaces half the list, so isolation is fragile. The levels then range from 1.00 to 1.35 (with near-lens randoms), and
  whether the lists are truly isolated was not tested.
- No neighbour count for V8, no DR5 or Legacy shear, no Lean (nothing exact is claimed).

## What would make it wrong

A fault in our footprint randoms would remove the open point; a fault in the published ones would put the published profile 5 to 16 per cent too high.

NWT30; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
