# PSR1 RESULT: pulsar line-of-sight accelerations, the law's field against the predicted halo

Opened on the owner's "Yes, open it" (decision 12-07k). kappa = 1/2 FITTED. Canonical / alt, never pooled. Form B,
rule 6 and P9 stay ADOPTED. A halo is a comparison model only. **Adopts nothing; the gate table is not touched.**

## Word (frozen rule, graded once)

| footing | gate (smallest S, line 2) | D = chi2_halo - chi2_law over 4 census rows x 4 halo masses (line 4) | word |
|---|---|---|---|
| canonical | 3.18, EVALUABLE | -100.3 to -65.0 | **HALO PREFERRED** |
| alt | 3.59, EVALUABLE | -96.0 to -57.4 | **HALO PREFERRED** |

**Every row also carries the frozen flag NEITHER DESCRIBES THE DATA.** chi2 per pulsar on the primary compilation
(Moran et al. 2024, 27 pulsars): the law's field 34 to 39, the predicted halo 31 to 37, the rotation-curve-fitted
halo 31, Newton on the baryons alone 37 to 41. A value near 1 would be a fit. So the word says which of two poor
descriptions is less poor, and the size of D is not a significance.

The stated expectation (NOT EVALUABLE or NOT DISTINGUISHED) was wrong: on the same halo-free baryons the two fields
are far enough apart for these pulsars to tell (departure 2).

## What the test is

A binary pulsar's orbital period drifts by a_los / c, where a_los = [g(pulsar) - g(Sun)] . n. It is a direct
acceleration: no rotation curve, no tracer in equilibrium. On the same baryons the law's exact field (AQUAL with
mu = x / (1 + x)) pulls toward the disc plane 35 to 98 % harder than the predicted halo at 0.2 kpc and 19 to 66 %
harder at 1 kpc (its phantom mass lies in the plane), and pulls 14 to 30 % less toward the Galactic centre. The
kept pulsars sit 0.02 to 0.95 kpc from the plane. The vertical part carries most of the separation (S 2.1 to 3.9
alone, in-plane 1.2 to 1.8).

## What carries the reading

Terms in D on the middle upper row (canonical, halo mass 1.17e12), primary compilation:

| pulsar | measured (1e-10 m/s^2) | law predicts | halo predicts | term in D |
|---|---|---|---|---|
| B1913+16 | -4.74 +- 0.15 | -0.64 | -0.79 | -53.5 |
| J1909-3744 | +0.246 +- 0.101 | -0.247 | -0.098 | -12.2 |
| J1713+0747 | -0.275 +- 0.052 | -0.422 | -0.279 | -8.0 |
| J2145-0750 | -0.117 +- 0.105 | -0.488 | -0.349 | -7.6 |
| J2129-5721 | +7.14 +- 0.70 | -0.489 | -0.325 | -5.0 |
| J1600-3053 | +0.708 +- 0.242 | -0.222 | -0.081 | -4.2 |

- No single pulsar changes the reading (leave-one-out, every pulsar, both footings). Without J1713+0747 D is -92.3 to
  -67.7 / -85.1 to -59.6; without J0437-4715 -100.1 to -64.9 / -95.7 to -57.2.
- **B1913+16 lies 25 to 29 sigma from every model** (12 to 17 in Donlon et al. 2024, whose value for the same pulsar
  is 2.1 times smaller). **J2129-5721 lies 11 sigma from every model** in the primary. Neither is a test of either
  field; they are in the frozen sum because the frozen exclusions did not remove them.
- J1713+0747, the best-timed pulsar and half of the gate's power, sits on the halo's (and Newton's) value in both
  compilations: 2.8 sigma above the law's prediction in the primary, 5.1 in Donlon.

## POST-RESULT information (written after the grade; no word is read from it)

`psr1_post.py`, `psr1_post.out`.

- Without the pulsars that no model comes within 5 sigma of (B1913+16 and J2129-5721 in the primary; B1913+16 in
  Donlon): D -37.2 to -16.5 canonical, -45.4 to -20.4 alt (Donlon -39.6 to -13.9 / -50.1 to -19.0). chi2 per pulsar
  is then 3.6 to 5.1 for the law's field, 3.0 to 3.4 for the predicted halo, 2.9 for the fitted halo and 3.0 to 3.3
  for Newton on baryons alone: still no fit, by a factor of about 3.
- With every pull capped at 3 sigma (all pulsars): D -15.6 to -5.3 canonical, -19.0 to -7.7 alt (Donlon -20.5 to
  -13.8 / -23.0 to -18.2).
- **One number per row: where the data sit on the line from the halo (0) to the law (1)**, with the error scaled up
  by the scatter (sqrt of chi2 per degree of freedom), the two pulsars above left out:

  | | data | from the law | from the halo |
  |---|---|---|---|
  | primary, canonical | -0.88 to -0.35, error 0.44 to 0.58 | 2.4 to 4.0 sigma | 0.6 to 1.9 sigma |
  | primary, alt | -0.74 to -0.29, error 0.38 to 0.50 | 2.7 to 4.3 sigma | 0.6 to 1.8 sigma |
  | Donlon, canonical | -0.70 to -0.12, error 0.33 to 0.45 | 2.5 to 4.6 sigma | 0.3 to 1.8 sigma |
  | Donlon, alt | -0.62 to -0.12, error 0.28 to 0.39 | 3.0 to 5.1 sigma | 0.3 to 1.9 sigma |

  With all pulsars kept and the same scaling the primary reads 2.0 to 2.9 sigma from the law (canonical) and 1.3 to
  2.2 from the halo. **That range, about 2 to 4 sigma against the law's vertical pull, is the honest size of the
  reading, not D.**
- Newton on the baryons alone fits about as well as either halo once B1913+16 is set aside (in Donlon it fits
  best: 1.9 to 2.2 per pulsar against 2.1 to 2.5). The data at this precision ask for no extra vertical pull from
  anything; they do not show the halo's small extra pull either.
- A two-parameter split (in-plane and vertical strength in units of Newton) was tried first and is unstable (the
  in-plane number is not constrained, correlation up to -0.91). It is kept in the output and not quoted.

## Controls

| control | result |
|---|---|
| K0 (a) Newtonian K_z of an exponential disc | 0.024 % (line 2 %) PASS |
| K0 (b) AQUAL solver on a sphere against the algebraic law | 0.17 % (line 1 %) PASS |
| K0 (c) grid ladder, K_z and g_R at the Sun's radius, 40 tables | 0.047 % (line 2 %) PASS |
| K0 (d) V_c(R_0) of N, H, Hfit against MWC1's stored values | within 0.33 % PASS; no stored value for L (departure 2) |
| K0 (e) a pulsar placed at the Sun | exactly 0 PASS |
| K0 (f) coordinator's own, on the committed tables: flux of mu g_L = flux of g_N; circulation of g_L | 0.004 %; 0.028 % (line 1 %) PASS |
| K1 blind planted files (separate agent, labels sealed until graded) | PASS: law mock reads LAW PREFERRED (D +28.8 to +37.9); halo mock NOT DISTINGUISHED (-11.4 to +4.6); flipped mock worst under every model |
| MUTATE (line of sight reversed) | K1 FAILS, exit 1 (law mock reads HALO PREFERRED); on the real data chi2 per pulsar rises to 61 to 64 |
| Lean (`PSR1.lean`, gate and word on the integer table) | exit 0; planted false word exit 1 |

K1 also showed two properties of the frozen rule. A true halo on one census row was not recovered as HALO
PREFERRED, because the law on a lighter census fits it as well: the every-row rule is conservative toward the
halo, and the real data passed it anyway. And the flipped mock read HALO PREFERRED with chi2 per pulsar of 8 to 13:
a word here must be read with the chi2 flag, which is what the real data carry.

## Blind handling, as it happened

Commit times are the record (the times written inside blind note 2 and the two departures were estimates):
criteria 20:36, blind note 1 20:39, blind note 2 20:49, departure 1 20:51, open inputs 20:52, departure 2 20:53,
field tables 20:53, gate and predictions 20:55, K1 files 20:56, K1 result 20:57, sealed file opened 20:58 UTC.

- The field agent was given no measurement. The sealed file's hash matched at opening.
- Two slips by the coordinator, both recorded before the grade: six sentences of one paper's text (note 1), and
  the sign of six measured values (note 2). Both models predict a negative value for the two well-timed pulsars
  whose sign was seen (J0437-4715, J1713+0747), so the signs could not separate the models; the reading holds with
  either removed.
- After unsealing, all 29 primary values and all 26 Donlon values, errors and distances were re-read on the source
  pages: equal to the sealed and open files. Both papers define c Pb_dot / Pb as [g(pulsar) - g(Sun)] . n in
  their text.

## Red-team of the data (reported, not graded)

1. **The errors understate the scatter.** No smooth model fits: here chi2 per pulsar is about 3 even after the two
   worst pulsars are removed, and Donlon et al. report 2.2 to 3.9 for their own smooth models and need added point
   masses to reach 0.8. A reading in sigma taken from the printed errors is too strong by a factor of about 1.4 to
   1.8.
2. **B1913+16's value rests on the predicted gravitational-wave decay** from the measured masses; the two
   compilations differ by a factor 2.1 on it and neither value is near any Galactic model.
3. **J1909-3744's value is a small difference of two large terms.** In Donlon the observed drift is 5.09e-13 and
   the proper-motion term 4.94e-13; 98 % of its error is the proper-motion (distance) term, and a 3 % change of
   distance moves the value by all of itself. The primary prints an error three times smaller (0.101 against 0.317)
   and takes 12 of its D from this pulsar; in Donlon the same pulsar gives 1.6. Share of the error from the
   proper-motion term for the other carriers (Donlon's columns): J1713+0747 1 %, J2222-0137 3 %, J1600-3053 under
   1 %, J2145-0750 26 %.
4. **Distances differ between the two compilations** by more than a factor 1.2 for six pulsars, and by 15 % for
   J1713+0747 (1.31 against 1.136 kpc). With the six dropped (r3) the frozen inequality still reads HALO PREFERRED
   (D -91.6 to -57.8 / -85.9 to -49.2). A parallax distance that is biased low makes the corrected value too
   positive, which is the direction of most of the residuals; it would have to be 60 % for J1713+0747.
5. **Two primary rows are damaged in the source** (orbital periods about 24 times too short: J1741+1351,
   J2043+1711). They are graded as printed, carry errors of 19 and 194, and add the same amount to every model.
6. r1 (no measured parallax: J0348+0432), r2 (J2043+1711) and the Sun 20.8 pc above the plane change nothing
   (D within 1.2 of the frozen values).

On the model side: neither field is matched to the measured rotation speed on the halo-free rows (the record's
known G12 problem), the law's field is isolated (no external field), and the comparison halo is LFL1's prediction,
not a fit. McMillan's census (information) reads the same way (D -86.3 to -70.7 / -76.1 to -60.6).

## Reading, both ways at equal strength

- **Against the law's field:** this is the first test on the record of the law's off-plane field that reached the
  gate, it was blind, the planted-signal control would have found the law (D +29 to +38), and it did not. The
  best-timed pulsar sits where a field without the phantom disc puts it. The reading survives every leave-one-out,
  both compilations, both footings, every census row, and the removal of the pulsars no model fits.
- **For caution:** no model describes these data, by a factor of 3 in chi2 after the worst two pulsars are removed;
  the printed errors are too small; the preference at honest size is about 2 to 4 sigma, carried by five or six
  pulsars; Newton on the baryons alone does as well as the halo, so the data do not show a halo's pull either.

Nearest record lines: VKZ1 / VKZ2 (HI flaring, the same vertical separator, not yet evaluable), MIN1 (vertical
normalisation), CFG574, G12. What would move this: longer timing baselines (the drift error falls about as
T^-2.5), independent distances for J1909-3744 and J2145-0750, and the HI-flaring test.

Limits: one acceleration per pulsar from published tables; two compilations that share most of their timing data;
no timing data release was pulled (scope 12-07k); the law is read as exact AQUAL off the plane (form B's static
limit inside R_3).
