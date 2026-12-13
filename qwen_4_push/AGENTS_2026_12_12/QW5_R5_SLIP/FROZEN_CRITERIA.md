# QW5_R5_SLIP — FROZEN CRITERIA (committed alone, before any script, number, Lean file or output)

Lane QW5_R5_SLIP, qwen_4_push wave 2026-12-12. Frozen 2026-12-12. Information only: this lane **adopts nothing,
changes no gate word**. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2; every table is printed per footing and no number of one footing enters a result of the
other.

## 1 · The frozen question

QW4_A1_CENTRES row **R5 (anisotropic stress / metric slip)** is the only mechanism class the 21-row exhaustion map
leaves open *inside* (A). Its own word is: "c = 0 at first order (PROVED, scope); the second-order slip is SLP1's
named open step".

Frozen question: **extend the static spherical eps-expansion of (A)'s own reduced density to second order with a
slip coefficient sigma, derive the second-order field equations exactly, and decide whether the second-order sector
adds an independent radial degree of freedom / second integration constant that survives every constraint — and, if
it does, whether that degree of freedom can carry the frozen missing mass inside the three A1 anchors.**

Sub-questions, all frozen here:

- **Q1 (structure).** Is the second-order A-slot (radial) equation linear in the second-order slip derivative, and
  does it fix that derivative algebraically from the first-order solution (no integration constant), as the
  first-order SLP1 result E1 = 2 c / r fixed c = 0?
- **Q2 (the constant).** Does SLP1/TPS1's first-order slip constant c re-enter at second order as a *free*
  parameter, or is it fixed?
- **Q3 (source).** Does the second-order sector contain any source — metric-quadratic, clock, Lambda, a0-law,
  baryon fluid stress, layer stress, gamma — that can drive a slip large enough to matter?
- **Q4 (magnitude).** At the three frozen anchors, what fraction of the frozen missing mass can the second-order
  slip carry, with the record's own constants and both footings, and no fitting?
- **Q5 (sign).** Does the slip enter with the sign needed, or does (A)'s own radial equation bound it?

## 2 · The class, the grammar, the hypotheses

Everything is on the record's own static spherical chart, in the isotropic (conformal) gauge of SLP1/TPS1:

    ds^2 = -N(r)^2 dt^2 + A(r)^2 dr^2 + R(r)^2 dOmega^2,   R = r A,   clock tau = t,
    N = 1 + e Phi,  A = 1 - e Psi,  R = r (1 - e Psi),  Lambda -> e Lambda,

with the radial covector eliminated at SRA1's Legendre value (`SRA1.legH`), the multiplier lambda = 0 on shell
(SRA1), gam = 0 (P14, the record's own static-sector postulate), and the reduced density taken **verbatim** as
`SLP1.Dbulk` / `SLP1.Erad` (imported, never redefined):

    E = 1 - (R'/A)^2 - 2 (N'/N) R R'/A^2 - Lambda R^2
        + R^2 [ mu^2 (1/N - 1)^2 + 2 a0^2 ( u/(1+u) - log(1+u) ) ],      u = |N'| / (a0 N A).

The slip is S := Psi - Phi, so S' = Psi' - Phi'; "sigma" is the slip coefficient in the sense Psi = sigma Phi
**or the equivalent TPS1 parametrization** S' = Lambda r/2 + c/r^2 (the two are the same family at first order, and
sigma = 1 is the no-slip member). The exact (non-perturbative) slip variable frozen here is

    S'(r) := Psi'/(1-Psi) - Phi'/(1+Phi),      Q(r) := (R N)'/(A N) = (R' + R N'/N)/A,

so that, exactly, 1 - Q = r S' (identity proved in this lane, not assumed).

Hypotheses actually used, printed with every number:
- H1 the record's reduced density `SLP1.Dbulk` (SHA pinned in `qw5r5_anchors.out`), N, A, R > 0 off the axis.
- H2 the isotropic gauge R = r A (SLP1's class); N -> 1 and A -> 1 as r -> infinity (the record's normalisation).
- H3 the sources set to zero are exactly the record's: baryons are dust in the A slot (CHART_DENSITY `dust_src`,
  `dust_pressure`: the record's `-rho Phi` has no A-dependence, so p_b = 0 at every order), lambda = 0 (SRA1),
  gam = 0 (P14). Restored sources enter only through CHART_DENSITY's exact A-slot forms, quoted below.
- H4 the a0 law term is the record's `2 a0^2 (u/(1+u) - log(1+u))` with u = |N'|/(a0 N A); mu is MKV1's benchmark
  198/Mpc (a benchmark, never a fit); Lambda is derived per footing from the record's own a0 = kappa c sqrt(G
  rho_Lambda), kappa = 1/2, so Lambda_can and Lambda_alt are different numbers and are never mixed.
- H5 the lensing reading: isotropic gauge, weak field, M_lens = (r^2 c^2 / 2G)(Phi' + Psi'), so the slip contributes
  ΔM_slip = r^2 c^2 S' / (2G) on top of the dynamical mass M_dyn = r^2 c^2 Phi'/G. The de Sitter (Lambda) part of
  the slip is the background slip and is cancelled by the same-Lambda background subtraction proved in
  QW4_LENSING_HALF (CANCELLATION PROVED; Lambda column 0.614 kg/m^2 gives DeltaSigma = 0 identically).
- H6 the frozen data lines are A1's, never refitted: missing mass inside SLACS R_E = 1.88e11 Msun (70 lenses),
  inside R500 = 5.07e13 Msun (X-COP, 12 clusters), inside 2 Mpc = 2.27e13 Msun (G13a OUT-M3, the top mass
  tercile). The anchor point data (r, Mb, R) are read from MMR1's committed `mmr1_main.json`; the A1 medians are
  the frozen comparison numbers. The clock-sector route is already REFUTED (A1) and is **not** redone here.
- H7 no network, no fitting, no new fields, no new coefficient. Every number is printed with its source file and
  its hypothesis set, and every script is rerunnable.
- H8 the eps-expansion is formal in e with fixed potentials and fixed a0 (the record's own scaling). At the anchors
  u = g/a0 lies between 0.1 and 30, so the u-expansion is NOT claimed uniform there; the exact identities (Q1-Q3,
  Q5) are therefore stated non-perturbatively and the perturbative statements are scope-marked.

## 3 · Frozen observables and decision thresholds

**Required slip** at radius r (from the frozen data line):
    S'_req(r) := 2 G M_req / (r^2 c^2),      M_req = (R - 1) Mb  (per anchor, per footing; A1's medians).
**Delivered slip** is whatever the record's own equations force, computed two independent ways and both printed:
  (i) exact: S' = [Lambda R^2 - mu^2 R^2 (1/N-1)^2 - 2 a0^2 R^2 rho(u) - S_src] / (r (1+Q)), with
      rho(u) := u/(1+u) - log(1+u) + u^2/2 >= 0 (this lane's exact identity);
  (ii) perturbative: the eps^2 coefficient E2 of `SLP1.Erad` on the frozen family, with the first-order solution
      fixed by E1 = 0 (SLP1) and the second-order slip fixed by E2 = 0.
**Ratio** = delivered / required, computed per anchor and per footing.

Decision rule, frozen before any number:

- **(a) R5 CARRIES MASS** iff, at one or more anchors and on **both** footings, ratio >= 1 with the slip determined
  by the record's own equations (no fitted constant, no new field, no new coefficient), and every other gate of the
  record left intact.
- **(b) R5 INSUFFICIENT / NO-GO** iff at least one of the two decisive statements holds and is proved here:
  - **(b1, structural)** the second-order A slot fixes the second-order slip derivative algebraically (coefficient
    2r != 0) so that no second integration constant survives every constraint; or
  - **(b2, magnitude)** ratio <= 1e-3 at **all three** anchors on **both** footings, under the most generous
    first-order data the anchors allow (|Phi| <= 10 x Phi_anchor and |r Phi'| <= 10 x Phi_anchor, Phi_anchor the
    anchor's own depth), with the delivered slip computed exactly; or
  - **(b3, sign)** the record's own radial equation implies S' <= Lambda R^2/(r(1+Q)) with the Lambda part the
    cancelled de Sitter background (LENSING_HALF), so the non-Lambda slip is <= 0 and cannot add lensing mass.
- **(c) OPEN** with the exact named step, only if (a) and (b) both fail.

A **first kill** must be reported in the report if one fires, in order: the sign bound (b3), then the structural
no-constant result (b1), then the magnitude (b2).

## 4 · Frozen controls, twins and failure rules

- Every twin must FAIL on content (non-zero exit, error inside the twin file); every control must COMPILE.
- Frozen twins: **T1** "the second-order slip carries a free constant c2 that survives the N slot"; **T2** "the a0
  law term sources the second-order slip at order e^2"; **T3** "the slip may exceed the de Sitter value, so the
  slip sector can add lensing mass"; **T4** "the record's dust baryons give a non-zero second-order A-slot stress".
  T1 is refuted by the N-slot mass term 2 mu^2 r^2 K != 0, T2 by the exact cubic zero of rho at u = 0, T3 by rho >= 0
  and (1/N-1)^2 >= 0, T4 by CHART_DENSITY's `dust_src`.
- Frozen numeric control: a planted configuration whose slip is set equal to S'_req must give ratio = 1 (the
  comparison logic can say PASS), and a planted zero slip must give ratio = 0 (it can say FAIL).
- A twin that passes, or a control that fails, means the criteria are wrong: that goes in `DEPARTURES.md`, and the
  word is not claimed.
- No absolute repo paths in any committed output; scratch stays in `_scratch/` and is not committed.

## 5 · Words this lane will use

Exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE /
NO-GO (proof or exhaustive bound). Claim closure only for the scope actually established. A negative result is a
deliverable; an invented PASS is the one fatal error.

## 6 · Deliverables

`FROZEN_CRITERIA.md` (this file, alone, first), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `qw5_slip_derive.py` +
`qw5_slip_derive.out`, `qw5_slip_numbers.py` + `qw5_slip_numbers.out`, `QW5_R5_SLIP_results.json`, `QW5R5_*.lean` +
`build_qw5r5.py` + `qw5r5_build.out`, `qw5r5_axioms.out`, `qw5r5_twins.out`, `qw5r5_anchors.out`, `twins/` +
`twins/controls/`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
