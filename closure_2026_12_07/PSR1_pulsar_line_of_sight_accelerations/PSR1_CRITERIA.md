# PSR1 frozen criteria: do pulsar-timing accelerations separate the law's field from a halo in the Milky Way?

Committed alone, before any look-up result is read and before any script or prediction. Opened on the owner's
"Yes, open it" (decision 12-07k). kappa = 1/2 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay
ADOPTED. Adopts nothing. A halo is a comparison model only (no-particle rule), never adopted.

## Question

A binary pulsar's orbital period drifts by a_los / c, where a_los is the line-of-sight part of the difference between
the Galaxy's acceleration at the pulsar and at the Sun (after the proper-motion term and the binary's own
gravitational-wave decay are removed). That is a direct acceleration, with no rotation-curve model and no tracer
equilibrium. Do the published values prefer the record's exact field (AQUAL with the law's mu, form B's static limit
inside R_3, whose phantom mass lies in the disc plane) or a round halo, on the same baryons?

Nearest record lines: VKZ1 (HI flaring, NOT EVALUABLE at stage 1), CFG574 (Milky Way flaring, not diagnostic with the
gas dispersion free), G12 (rotation curve, MWC1). No lane on the record uses pulsar accelerations for the field
(pulsars appear only in the preferred-frame bounds, G9).

## Data (look-up scope: decision 12-07k)

- Published per-pulsar line-of-sight accelerations from binary orbital-period derivatives, with errors, positions and
  distances. PRIMARY compilation, frozen order: (1) gives a per-pulsar table; (2) orbital-period method only;
  (3) most pulsars; (4) newest. Other compilations are listed and graded beside, as information.
- Excluded by rule, before any value is seen: pulsars in globular clusters; systems the source flags as having
  orbital-period variations of their own (black widows, redbacks, mass transfer, tides); pulsars outside the field
  grid (R 1 to 16 kpc, |z| <= 5 kpc). Spin-period accelerations are information only.
- BLIND HANDLING. The look-up agent writes the measured a_los values to a sealed file outside the repository and
  reports only names, positions, distances, the errors on a_los, methods and sources, with the file's sha256. The
  field tables and the evaluation script are committed before the sealed file is opened. The coordinator is not blind
  to the literature's headline (recollection: the published local vertical pull from pulsars is uncertain by tens of
  per cent and consistent with standard models).

## Models (each evaluated as Delta a_i = [g(x_i) - g(x_Sun)] . n_i)

- L: the exact AQUAL field, mu(x) = x / (1 + x) (the law g^2 / (a0 + g) = g_N), a0 per footing, isolated, on the
  baryons of each census row below. No external field (the Milky Way's is small on this scale; stated, not graded).
- H: the record's like-for-like LCDM PREDICTION for the Milky Way as LFL1 / DR4LFC1 define it, taken unchanged (round
  NFW from its stated relations; no fit to the rotation curve or to the pulsars), Newtonian, on the same baryons.
- Beside, information: Hfit, a round NFW fitted to the rotation curve (McMillan 2017's); N, Newton on baryons alone.
- Census rows (from MWC1, unchanged): the halo-free rows with the lowest, the middle and the highest total stellar
  mass; and McMillan's own census as information (not halo-free).
- R_0, z_Sun and the gas discs as the census files state them.

## Evaluability gate (from predictions and errors only, before the sealed values are opened)

S^2 = sum_i (Delta a_L,i - Delta a_H,i)^2 / sigma_i^2 over the kept pulsars, per footing and census row.
**EVALUABLE iff S >= 2 on every halo-free census row of that footing.** Otherwise the footing's word is
**NOT EVALUABLE**, and the lane prints S, its split into vertical and in-plane parts, and the factor by which the
errors would have to shrink (timing precision on the period drift improves about as T^-2.5 with baseline T).

## Words (per footing, only if EVALUABLE)

With chi2_X = sum_i (a_i - Delta a_X,i)^2 / sigma_i^2 and D = chi2_H - chi2_L:
**LAW PREFERRED** if D >= +4 on every halo-free census row; **HALO PREFERRED** if D <= -4 on every one;
**NOT DISTINGUISHED** otherwise. Printed beside: chi2 / N of each model (if both exceed 2 the row is flagged NEITHER
DESCRIBES THE DATA), D against Hfit and against N, and D with each pulsar left out in turn.
If NOT EVALUABLE, the sealed values are still opened after the predictions are committed, and chi2 and D are printed
as information; no word is read from them.

## Controls (designed against the size of the effect)

- K0 field machinery: (a) Newtonian K_z of an analytic exponential disc reproduced to 2 %; (b) the AQUAL solver
  reproduces the algebraic law's rotation speed for a spherical test mass to 1 %; (c) grid ladder: K_z and g_R at
  R_0 for z = 0.2, 0.5, 1.0 kpc change by under 2 % between the two finest grids, per model; (d) V_c(R_0) of each
  census row matches MWC1's stored value to 1 %; (e) Delta a = 0 for a pulsar placed at the Sun.
- K1 blind planted files: a separate agent draws three mock data sets at the real positions with the real errors
  (one from L, one from H, one from H with the vertical part sign-flipped), hides the labels in a sealed file, and the
  grader is run on them before the labels are opened. If the footing is EVALUABLE the L and H mocks must not read the
  opposite model's word, and the flipped mock must have the worst chi2 under both models. If NOT EVALUABLE, K1 only
  has to show the flipped mock is rejected (chi2 worse than both others).
- MUTATE (separate outputs, must fail a control): the line-of-sight unit vector reversed (pulsar and Sun swapped).
- Lean: the gate and word logic on the integer table (S x 1000 against 2000; D x 1000 against 4000), `decide`; a
  planted false inequality must fail.

## Red-team of the data (reported, not graded)

Each kept pulsar's distance method (timing parallax, VLBI, dispersion measure) and the share of its error budget from
the proper-motion (Shklovskii) term; the word with dispersion-measure distances dropped; the word with each
compilation's own exclusions.

## Stated expectation (so it can be wrong)

NOT EVALUABLE or NOT DISTINGUISHED. Near the Sun the phantom disc and a round halo give vertical pulls that differ
by roughly 10 to 20 per cent below about 0.5 kpc and nearly coincide near 1 kpc; the coordinator expects the present
pulsar errors to fall short of that, and the lane to end with the size of the shortfall.
