# QW5_CARRIER_DYN · DEPARTURES

Every departure from the frozen text (`FROZEN_CRITERIA.md`, commit 1b2e449824), with the reason and the measured
consequence. **No frozen threshold and no frozen failure rule was weakened or changed. No twin passed.** The
frozen order (two-radius test FIRST) was kept: W4 and the ratio window are computed before any lens projection.

## D1 · The origin amplitude: confirmed, and sharpened

FROZEN W1 says "C = (eta^2/2) u^2 + a3 u^3 + O(u^4), a3 the single free amplitude". The recursion confirms it and
shows more: every coefficient above a3 is fixed by the same equations (`a4 = -eta^2(a2+1)/4`, `a5 = -eta^2 a3/10`,
`a6 = eta^2(1-a4)/18`, `a7 = -eta^2 a5/28`), so the family is exactly two-dimensional `(eta, a3)` and the density
proxy is `rho~ = eta^2/(4 pi u) + 3 a3/(4 pi) + O(u)`. This is a sharpening, not a relaxation; nothing in the
frozen check list changes.

## D2 · W3 at the benchmark has NO member: the frozen outcome, not a repaired one

The frozen instantiation is `eta = mu r_M` at `mu = 198/Mpc` with a3 by matched donors. At that stiffness the branch
ends before 3.5 x_ta for every a3 in a 44-point scan over [1e-8, 1e24] x eta^2/(2 x_don): the cells are REJECTED
(W3 FAIL) and the reach law is reported instead (section 4 of REPORT.md). The threshold (`|C(3.5 x_ta)| <= 1e-9`
relative, `x_z >= x_ta`, `rho >= -1e-15`) is unchanged; the member simply does not exist.

W3's uniqueness clause ("|dC(3.5x)/da3| > 0, bracketed"): at the benchmark it is vacuous (no member). On the
descriptive ladder, where members exist, the shooting is a bracketed bisection whose two ends are the largest
scanning a3 that dies before x_don and the first a3 with `C(x_don) > 0`; the scan's `C(x_don)` is monotone between
them (each step larger), so the root is unique in that bracket. The derivative itself was not printed separately -
a reporting gap, not a threshold change.

## D3 · The reach law `u_max = z1/eta` (an addition, not a threshold)

Not anticipated in the frozen text. Measured: the maximum survival radius over the amplitude scan is
`4.493409457909064/eta`, identical to 15 digits at eta = 1.8121, 0.18121, 0.018121. `4.493409457909064` is the
first positive root of `tan z = z` (equivalently the first zero of `J_{3/2}`), which follows from E5 in the
large-amplitude limit `T ~ C` (`u^2 C'' - 2u C' + eta^2 u^2 C = 0`, regular solution `u^{3/2} J_{3/2}(eta u)`).
The derivation is asymptotic, the measurement is over the scan; the equality of the two is reported, not proved
for all amplitudes (REPORT section 10, open step 3).

## D4 · W5 P1: a ray and a cone

The frozen text says "the derived profile is scored by its 11-shell increments". At the benchmark no member reaches
0.12 x_ta, so the profile is a central mass with no shape freedom, and the family's image under the linear
projection is the CONE `base + sum_b s_b cols[b][:,0]`, `s_b >= 0`, not a one-parameter ray. Both are reported: the
single ray (primary, no freedom) and the cone (a 48-point NNLS/LSQR with 23-25 active amplitudes, so an
UNPENALISED fit and not a calibrated chi2; labelled as an upper bound on what the cone can reach). Both FAIL every
row - the ray on chi2, the cone on the group scores.

## D5 · W5 P2: the node profile is applied to every body

The exact "one prescription per body" would re-solve E5 and re-shoot matched donors at each of the 189 bodies' own
(x_ta, r_M, eta) per key (about 190 s per key per mu). The lane computes the profile at the frozen node
(log10 M_b = 10.75, z = 0.3) and applies its 11-shell increments to every body, printing the vector. This is an
approximation (body masses span 9.0 to 12.0 in log10 M_b, so eta varies by a factor ~3 within a key); it is a
documented approximation, and the verdict does not depend on its size: the profile's mass sits between 1.3 and
3.5 x_ta where the CENTRAL kernel is blind, so chi2 stays at the base (195.5 to 202.0) instead of the 73.68 line.

## D6 · The inner mass is folded into the first shell

The projection basis starts at 0.12 x_ta. Mass below it is carried at the first shell. Measured for the
record-amplitude member: `inside_012 = 4.002e-04` against `C(0.8x) = 5.344e-02`, i.e. 0.75% of the deposited
carrier; for every benchmark member the whole carrier is inside 0.12 x_ta by construction (reach 0.0221 x_ta).

## D7 · The outermost projection shell runs past the donor edge

The shell basis is `[0.12, ..., 3, 4] x_ta` while the matched-donor zero is at 3.5 x_ta, so the last increment
includes the debit between 3.5 and 4 x_ta and the 11 increments sum to `-6.728e-06` rather than exactly zero. The
record's own machinery has the same basis; nothing is re-weighted.

## D8 · The "record-amplitude" member is a descriptive post-hoc selection

`C(x) = 0.134054` selects `eta` by log-log interpolation of `C(x)` over the frozen mu ladder (the small-mu scaling
`C ~ eta^2` is measured: 0.0198 at mu = 0.0198 and 0.000194 at mu = 0.00198). It is labelled descriptive and post
hoc everywhere, is not a fit to any score, and no gate word or evidence claim rests on it.

## D9 · alt: the stored outer carrier is negative, so the record-amplitude member is NOT EVALUATED

For c|alt the stored `C(x_ta) = -0.059728`. Any held member with rho >= 0 on (0, x_ta] has `C(x_ta) >= C(0.8x) >
0`, so no member can match that pair; the interpolation finds no bracket and the lane reports NOT EVALUATED rather
than inventing one. The family-level exclusion applies to alt anyway (ratio -0.1788 < 64/125).

## D10 · QW4_CARRIER_BUILD's K7 residual is cited, not re-run

The lane does not re-implement the running-maximum repair to reproduce its 7.1063e-02 residual; the artifact and
its numbers are cited from 8c5ade882d. The arithmetic cross-check used instead is the forced-R excess in W4, which
reproduces CLOSURE.md's six stored deficits (22.891 / 22.959 / 22.819 canonical, 23.042 / 23.091 / 22.993 alt) to
their 3-decimal quotes.

## D11 · The Lean layer is the algebra; the reduction and existence are elsewhere

`QW5CarrierDyn.lean` certifies the algebraic chain (E1 -> E2, 0 < p < 1, the two-shell window, the sharp 125/64
form, the cusp coefficient, the record ratios outside the window, the exclusion, witnesses, the branch end value).
The step from the action's EL equations to E1-E6 is analytic (W1, sympy literal zeros) and the existence statements
are numerical (W2/W3). No Lean file claims either.

## D12 · Runtime, memory, and the machine-readable results

`scripts/qw5_solve.py`: 102.96 s wall, **peak RSS 76.89 MB**; `scripts/qw5_score.py`: 0.26 s after a 54.0 s
response rebuild in scratch; `scripts/build_qw5.py`: driver peak RSS **16.67 MB**, Lean 2.0 s. No network.
`_scratch/` (including the rebuilt `responses.npz`) is not committed. The two `*_results.json` files are
machine-readable and carry no termination line, as QW4_CARRIER_BUILD's results JSON did; every `.md`, `.out` and
`.lean` deliverable ends with the mandated wave line.

## D13 · Reproducibility of the captures

`QW5_DERIVE.out` and `QW5_SCORE.out` reproduce BYTE-IDENTICALLY on rerun (checked). `QW5_SOLVE.out` differs on
rerun only in its last line's wall time and peak RSS (102.96 s / 76.89 MB committed, 91.37 s / 76.48 MB on the
rerun); every measured number in it is identical. The same applies to `seconds` / `peak_rss_MB` in
`QW5_CARRIER_DYN_results.json`. Timing and memory lines are run-specific; the numbers are not.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
