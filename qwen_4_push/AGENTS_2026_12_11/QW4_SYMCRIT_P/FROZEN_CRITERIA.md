# QW4_SYMCRIT_P — FROZEN CRITERIA (lane dispatch 2026-12-11, restart)

Committed ALONE, before any script, number, Lean file or build output exists in this folder.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 0. The frozen question

SRA1's list "Still cited after this lane" (`closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md`,
section "What stays cited after this lane", item 1) names the metric and clock equations at P != 0 as
*symmetric criticality*, and TPS1's limits repeat it. QX17 E3/E4 (`closure_2026_11_06/QX17_covariant_field_equations/`,
sympy only) is the cited form.

This lane freezes the question: **derive the static metric and clock Euler–Lagrange equations at P != 0 by a
direct first variation of the record's own chart densities (BHS1.A6.Ldens, HIL1.LEH) in which every slot — lapse
N, radial function B, areal radius R, radial profile p, multiplier lambda, clock tau — is varied independently,
with every boundary term kept and written, and in which the variation class is compact support; then state exactly
where the result agrees with the cited form and where it differs, with numbers.** A difference is a discovery and
is a deliverable; an invented agreement is the one fatal error.

## 1. Frozen configuration (one chart, one class)

- Chart: `BHS1.A5.X` (x 0 = t, x 1 = r, x 2 = theta, x 3 = phi), domain `BHS1.A6.D6 U` = {r in U, sin theta > 0},
  U open, r > 0 on U.
- Metric: the **general static spherical chart** in the record's inverse-metric slot layout
  G^ab = diag(-N(r)^-2, B(r)^-2, R(r)^-2, R(r)^-2 sin(theta)^-2), i.e.
  ds^2 = -N^2 dt^2 + B^2 dr^2 + R^2 dOmega^2, with N, B, R smooth (ContDiffOn infinity) and positive on U.
  N is the lapse, B the radial function, **R the areal radius; R is an independent slot** (this is the slot the
  gauge-fixed isotropic slice drops; that is why it is frozen here).
- Clock: tau = t (T1 = (1,0,0,0), T2 = 0).
- Field: P = (0, p(r), 0, 0), p > 0 on U (the positive branch, so |P| = p/B and no |.| kink is crossed);
  the signed branch is not part of this lane.
- Multiplier: lambda = lambda(r), a free function. gamma_L = 0 (P14). W is an arbitrary function with a derivative
  at K p / B (carried as a hypothesis `HasDerivAt W w1 (K * p / B)`); F does not enter at gam = 0.
- Densities: exactly `BHS1.A6.Ldens` and `HIL1.LEH` as SRA1 uses them
  (`SRA1_Defs.lean` `sj`, `sGf`, `sP`), not a truncated or substituted form.
- Specialization used only for the comparison: the isotropic gauge R = B r (then `SRA1`'s chart
  diag(-N^-2, B^-2, B^-2 r^-2, B^-2 r^-2 sin^-2) is recovered).

## 2. Frozen variation class (explicit; the BHN1 v1 trap is named)

- Metric/profile slots: delta N, delta B, delta R, delta p are C^infinity, with tsupport inside one compact
  Kc subset of U (compact support in r). The class is **not** the analytic class: an analytic function with
  compact support in an interval is zero (HIL1 `varOK_trivial`; BHN1 v1's defect). Every class used must have a
  named non-zero member (T11).
- Clock slot: delta tau is C^infinity with tsupport inside one compact Kc subset of D6 U (4-D compact support).
- Multiplier slot: delta lambda likewise.
- No slot is varied on a gauge-fixed slice: N, B, R, p, lambda, tau move independently and simultaneously;
  the R variation is kept even though R = B r is available, and the difference it makes is measured (T7).
- All boundary terms are kept and written as exact r-derivatives of explicit fluxes; the fluxes are shown to be
  compactly supported so that their integrals over R vanish. "Dropped" is never assumed.

## 3. Frozen targets (statements; thresholds are in section 4)

T1 **Density identity.** On D6 U, for every Lambda, mu, gam = 0, K, W and every admissible (N,B,R,p,lambda):
`LEH Lam K (sGf3 N B R) x + Ldens mu 0 K W F (sj3 N B R p lam x) = sin theta * lred3 ...`
with `lred3 = lgrav3 + lmat3`, `lmat3 = n b R^2 (mu^2 (1/n - 1)^2/(2K) + p n1/(n b^2) - W (K p / b))`
(no lambda term: n.P = 0 on the static chart, proved, not assumed) and `lgrav3` the exact per-sin gravity density
of HIL1.LEH on this chart (closed form of sqrt(-g)(R_s - 2 Lambda)/(4K) with R_s the Ricci scalar of the chart).
Frozen Lean name: `total_static3` (with `Ldens_static3` and `LEH_static3` as its two halves).

T2 **Pointwise first variation, every slot independent.** For each slot f in {N, B, R, p} and each admissible
variation delta f, the derivative at eps = 0 of eps -> lred3 with f -> f + eps delta f (every other slot held) is
the sum of the three partials (the value slot, the first-derivative slot, the second-derivative slot) times
delta f, (delta f)', (delta f)'' respectively:
`HasDerivAt (fun eps => lred3 ... (f r + eps * df r) ...) (pF0 * df r + pF1 * df1 r + pF2 * df2 r) 0`
with pF0 = d lred3 / d f, pF1 = d lred3 / d f', pF2 = d lred3 / d f'' as explicit closed forms, transcribed from
the script's exact differentiation and each proved equal to the symbolic partial.
Frozen Lean names: `var_N3`, `var_B3`, `var_R3`, `var_p3`; the all-slots statement `var_all3` adds the four sums.
The second-derivative partials pN2, pB2, pR2 are non-zero (they are the curvature part); p_p2 = 0.

T3 **Boundary terms kept (flux identity).** For each slot f the partial sum equals the Euler–Lagrange expression
times delta f plus the exact r-derivative of an explicit flux:
`pF0 * df + pF1 * df1 + pF2 * df2 = EF * df + deriv (fun r => FF0 * df + FF1 * df1) r`
with `EF = pF0 - deriv pF1 + deriv (deriv pF2)`, `FF0 = pF1 - deriv pF2`, `FF1 = pF2`. Exact symbolic identity,
no term dropped. Frozen Lean names: `flux_N3`, `flux_B3`, `flux_R3`, `flux_p3`.

T4 **Integrated first variation (compact support).** For the reduced action `Sred = fun eps => ∫ r in R, lred3
(with the slots shifted by eps * delta)` and compactly supported smooth deltas:
`HasDerivAt Sred (∫ r, (EN * dN + EB * dB + ER * dR + Ep * dp)) 0`,
the boundary flux integrating to zero because each FF has compact support and is C^1. Frozen Lean name:
`Sred_variation`. If this analysis step cannot be completed in budget it is reported OPEN with the named
remaining step, and T2/T3 still stand.

T5 **The equations.** `EN = 0`, `EB = 0`, `ER = 0`, `Ep = 0` are each equivalent to an explicit ODE
(frozen closed forms `EN`, `EB`, `ER`, `Ep` computed by the script and proved equal to the EL expressions of T3).
Frozen Lean names: `EN_closed`, `EB_closed`, `ER_closed`, `Ep_closed`.

T6 **Projection onto the record's metric Euler–Lagrange operator.** With `ELg m n` the record's 4-D metric
Euler–Lagrange expression at the static jet, i.e. ELg m n = d(total density)/dG^mn - sum_c d_c (d(total density)/
d(d_c G^mn)), the matter part taken from the record's jet density and the gravity part from
sqrt(-g)(Ein_mn + Lambda g_mn)/(4K) (HIL1 `EinG`):
`EN = (2 / N^3) * ELg 0 0`, `EB = (-2 / B^3) * ELg 1 1`, `ER = (-2 / R^3) * ELg 2 2`, exactly.
This is the removal of the symmetric-criticality citation: the reduced equations are the three independent
components of the metric equation of the same density, obtained by the record's own EL operator, with no group
theory and no Palais premise. The off-diagonal components are separately zero on every static spherical
configuration (`ELg_offdiag`: the entries (0,1),(0,2),(0,3),(1,2),(1,3),(2,3) and their transposes), and the map
(tt, rr, theta-theta) -> (N, B, R) is triangular with non-zero diagonal (`proj_invertible`), so the reduced system
is equivalent to the metric equations.

T7 **Where the cited (gauge-fixed, two-slot) form differs.** In the isotropic gauge R = B r the B equation of the
record's reduced isotropic density is NOT the rr component alone. Exact identities:
`EB_iso = EB + (R/B) * ER` (chain rule from R = B r) and
`EB = (-2 * sqg / B^3) * ELg 1 1 + (R/B) * ( -2 * sqg / R^3 * 0 )` written in the corrected form
`EB + (2 sqg / B^3) * ELg 1 1 - (R/B) * ER = 0`, and therefore
`EB_iso = -(2 sqg / B^3) * (ELg 1 1 + (B^2/R^2) * ELg 2 2)`.
The difference between the isotropic B equation and the rr component is `-(2 sqg / (B r^2)) * ELg 2 2`
(r = R/B), i.e. exactly the angular equation's contribution. A configuration where that difference is non-zero is
exhibited with its number (`iso_diff_witness`). Frozen Lean names: `EB_iso_chain`, `EB_projection`,
`EB_iso_projection`, `iso_diff_witness`.

T8 **The clock equation.** At the static jet (every N, B, R, p, lambda, gam = 0, P != 0) the record's clock EL
expression (`ELT` built from the T1 and T2 slot derivatives, second order) is
`Etau = deriv (fun r => lambda r * N r^2 * R r^2 * p r * sin theta / B r) r`
(closed form, script-exact; the sign and every factor checked by re-differentiating the record's density).
Hence `Etau = 0` identically when lambda = 0, and the multiplier and P_0 equations force lambda = 0 on the static
class, so **the clock equation carries no independent content at P != 0 on the static class**: it is a total
derivative, not an independent ODE. Frozen Lean names: `Etau_static_closed`, `Etau_static_zero`,
`lambda_eq_zero`.

T9 **The P equation.** With W' = w1 at K p / B: `Ep = R^2 * (N' - B K N w1) / B`; `Ep = 0` iff
`p = pstar a0 K N N' B` (SRA1 `P_eq_iff`), i.e. the reduced p equation reproduces SRA1's P equation on the static
class. Frozen Lean names: `Ep_closed`, `Ep_iff_pstar`.

T10 **Comparison with the record's printed covariant E4.** Evaluate QX17's printed E4 (`RESULT.md` section 2:
T^Q + T^W + T^P with Pi = D.P, A_m = -h_m^n d_n l, n.P = 0 imposed by P = h.V) on the same chart and compare the
three projections with EN, EB, ER. Report the exact closed-form differences at a named set of configurations
(three exact rational (N,B,R,p) profiles and three rational radii each); zero is reported as agreement, non-zero
as the discovery with its exact formula and numbers. Frozen Lean names: `qx17_diff_N`, `qx17_diff_B`,
`qx17_diff_R` (closed forms only; the ownership of the record's QX17 files is not touched).

T11 **Witnesses (non-vacuity).** `S3Data`: N(r) = 2 - 1/(r+1), B(r) = 1 + 1/(r+1), R(r) = r * B(r) on r > 0 is an
admissible configuration (smooth, positive, R = B r); every variation class {delta N}, {delta B}, {delta R},
{delta p}, {delta tau}, {delta lambda} has a non-zero member with compact support inside the chart (explicit bump);
EN is not identically zero on the class (a configuration and radius where EN != 0, number printed); Ep is not
identically zero (p != pstar at the witness). Frozen Lean names: `witness_S3Data`, `witness_bump`,
`EN_ne_zero`, `Ep_ne_zero`.

T12 **Lean build.** Compile from source into an EMPTY folder outside the repository, record build folder off the
search path, REPO depth three levels (LANE/../../..), one Lean process at a time, `nice -n 10`; standard axioms
only [propext, Classical.choice, Quot.sound]; zero sorry/admit/axiom/native_decide/unsafe/implemented_by code
lines; `#print`-style axiom audit over every theorem under namespace `QW4SP`; SHA-256 anchors of every record source
in the import closure unchanged before/after; peak resident memory printed; the run ends with
`QW4_SYMCRIT_P BUILD OK` only if everything holds.

T13 **Twins and controls (each twin must FAIL on content; each control must compile/pass).**
- W1 "symmetric criticality invoked as a hypothesis": a statement assuming a named
  `PalaisStaticSpherical`-style hypothesis (reduced stationary => full stationary) and using it to derive a
  component of the metric equation it does not give. Must fail (the hypothesis cannot produce the missing
  component; the twin's closing step is unsolved).
- W2 "a slot varied only on the gauge-fixed slice": the claim `EB_iso = -(2 sqg / B^3) * ELg 1 1` (B equation =
  rr component) with R = B r. Must fail on content: the angular term is non-zero at the witness (number).
- W3 "a boundary term dropped": the claim `Sred_variation` for arbitrary smooth (not compactly supported) deltas,
  i.e. the flux integral omitted. Must fail on content: the flux does not vanish at the boundary at the witness.
- C1-C3: the same files with the mutation undone compile (W2's control is `EB_iso_projection`; W3's control is
  `Sred_variation`; W1's control is `EB_projection`).
- Script twins: `qw4_symcrit_MUTATE.py` drops (i) the flux in the EL identity, (ii) the angular term in the B
  projection, (iii) the T2 term in the clock EL; each must make its internal identity check FAIL (non-zero exit);
  the unmutated control must exit 0.

## 4. Thresholds (stated separately from the readings)

- Symbolic identities: exact zero. The check is `sympy.simplify(expand(lhs - rhs)) == 0` (or `.equals(0) == True`)
  after reduction by the named symbols (W, w1). A residual that prints as a non-zero expression is FAIL at that
  row even if numerically small.
- Numeric confirmations: 3 configurations x 3 radii, exact rationals, evaluated at 40 significant digits; relative
  residual <= 1e-35 is PASS for a numeric row (the exact rows above are the proof; the numeric rows only catch
  transcription slips).
- Lean: every theorem closes with `ring`/`field_simp`/explicit lemmas; the axiom audit reports
  `non-standard 0`; the source scan reports 0; the build exits 0; the peak RSS is printed.
- Twins: non-zero Lean exit with an error inside the twin file; script twins non-zero exit with the failing
  identity printed; controls exit 0.
- A frozen row that fails is FAIL with its exact residual and numbers. No threshold is moved after the first run.

## 5. Failure rules and what counts as a discovery

- An honest FAIL or OPEN is a deliverable. A fabricated PASS is the one fatal error.
- T6/T7/T10 compare two computations. If they differ, the difference is not a lane failure: it is reported as the
  lane's finding, with the exact closed form and numbers, and the cited form is named as differing in that term
  only. If they agree, agreement is reported with the same detail.
- No slot may be varied on the gauge-fixed slice and called general; no boundary term may be dropped silently;
  no symmetric-criticality or Palais premise may be assumed anywhere in the main theorems (it may appear only in
  a twin, where it must fail).
- kappa, 5.41, L* stay FITTED; no gate word changes; footings never pooled (no footing enters this lane: it is a
  symbolic/Lean lane).

## 6. Frozen words

- PROVED (scope): the named theorem, for the scope stated beside it (one chart, gam = 0, p > 0, compact support).
- PROVED MODULO <named step>: used only where a named analytic step (e.g. differentiation under the integral,
  or the closed-form Ricci identity) is not in the Lean build; the step is written beside every use.
- OPEN (step): the named step, with what it would need.
- REFUTED / STATEMENT FALSE / NOT EVALUATED: a frozen target that fails is reported REFUTED at that row only,
  never generalized.

## 7. Deliverables (this folder only)

FROZEN_CRITERIA.md (this file, committed alone first), REPORT.md, Lean sources, scripts, captured .out files,
QW4_SYMCRIT_P_results.json, twins/MUTATE + controls, DEPARTURES.md, SOURCES.md. Scratch stays in `_scratch/`
(not committed). Pathspec commits only; `git diff --cached --name-status` checked before each commit.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
