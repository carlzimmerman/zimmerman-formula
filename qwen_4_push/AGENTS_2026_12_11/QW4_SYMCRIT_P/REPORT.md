# QW4_SYMCRIT_P — REPORT: the static metric and clock equations at P != 0, derived by first variation of every slot

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. No footing enters this lane (symbolic + Lean).

Criteria: `FROZEN_CRITERIA.md`, commit 12900db82b (committed alone, before any script, number, Lean file or build
output existed in this folder). Derivation: `qw4_symcrit_derive.py` -> `qw4_symcrit_derive.out`,
`QW4_SYMCRIT_P_results.json`. Lean: `QW4_Symcrit_Defs.lean`, `QW4_Symcrit_Main.lean`. Build: `build_qw4_symcrit.py`
-> `qw4_symcrit_build.out`, `qw4_symcrit_axioms.out`, `qw4_symcrit_twins.out`, `qw4_symcrit_anchors.out`.
Twins: `twins/` + `twins/controls/`, `qw4_symcrit_MUTATE.py`.

## Word

**EVERY-SLOT FIRST VARIATION OF THE RECORD'S OWN DENSITY, ALL BOUNDARY TERMS KEPT: THE REDUCED N, B, R EQUATIONS
ARE EXACTLY THE tt, rr AND theta-theta COMPONENTS OF THE RECORD'S METRIC EULER-LAGRANGE OPERATOR (K2, exact zeros);
THE RECORD'S PRINTED COVARIANT E4 (QX17) AGREES EXACTLY WITH THEM AT P != 0 (K9, exact zeros); THE CLOCK EQUATION
IS A TOTAL DERIVATIVE AND VANISHES IDENTICALLY AT lambda = 0 (K7). THE ISOTROPIC TWO-SLOT (GAUGE-SLICE) B
EQUATION IS NOT THE rr COMPONENT: IT DIFFERS BY THE ANGULAR COMBINATION, -5.498702543 AT THE WITNESS (K5, K6).
THE SYMMETRIC-CRITICALITY CITATION OF SRA1/TPS1 IS THEREFORE REPLACED BY A COMPUTATION FOR THE STATIC CLASS.**

Per-target words, with the scope actually established:

- **PROVED (scope: one general static spherical chart, clock tau = t, P = (0,p,0,0) with p > 0, gam = 0, every slot
  N, B, R, p, lambda, tau, compact support).** T1 density identity, T3 the four flux identities (all boundary terms
  written, nothing dropped) together with the twelve slot partials they are built from, T5 the closed-form equations, T6 the three
  projection identities, T7 the isotropic chain rule and the exact difference, T8 the clock total derivative,
  T9 the P equation, T10 the exact comparison with the printed QX17 E4, T11 witnesses. Rows: K1-N/B/R/p = exact
  zero; K2-N/B/R = exact zero; K3/K4/K5 = exact zero; K6 = the non-zero difference; K7/K8 = closed forms;
  K9-N/B/R = exact zero. Exact = `sympy.simplify(expand(lhs - rhs))` returns literal 0.
- **PROVED (Lean, namespace QW4SP, 57 theorems, standard axioms only, zero sorry).** The closed-form layer:
  `flux_N3`, `flux_B3`, `flux_R3`, `flux_p3` (each slot's first variation = EL expression times the variation plus
  the exact r-derivative of the explicit flux `FF0 df + FF1 df'`); `EN_proj`, `EB_proj`, `ER_proj`,
  `EB_rr_exact`; `EBiso_proj`, `EBiso_naive_diff` (the isotropic two-slot equation and the exact angular
  difference); `Etau_static_zero`, `Etau_static_zero_all`; `Ep_law_form`, `Ep_iff_Peq`; `witness_S3Data`,
  `EN_ne_zero`, `EN_ne_zero'`, `Ep_ne_zero`, `Ep_ne_zero'`, `witness_bump`.
- **PROVED MODULO `density_link` (named step).** The Lean theorems are stated for the exact closed forms
  `lg3`, `pN0..pP1`, `EN..Ep`, `proj00/proj11/proj22/proj33p`, `etau3`. Their identity with
  `BHS1.A6.Ldens` + `HIL1.LEH` on this chart, and the areal-chart Ricci/Einstein closed forms behind `proj*`, are
  established exactly by `qw4_symcrit_derive.py` (K0, K2 rows) but are not yet Lean-certified (SRA1's `SRA1_Geom`
  pattern would carry it). Named step: `density_link` = {`Ldens_static3`, `LEH_static3`, `Rs3_link`,
  `Ein00/11/22/33_link`}.
- **OPEN (step).** (i) Lean certification of `density_link` (areal-chart Riemann/Christoffel tables and the
  Ricci/Einstein components). (ii) The pointwise chain rule `var_*3` (`HasDerivAt` of the density along each slot
  line) and the integrated `Sred_variation` (differentiation under the integral, boundary flux vanishing for
  compact support). Together (i)+(ii) would make "the first variation of the action" a Lean theorem; today the
  first variation is exact in the script (where the chain rule from the slot line to the partials is ordinary
  differentiation of the substituted closed form) and the Lean layer certifies the flux algebra and its
  consequences. The frozen T2 (pointwise `HasDerivAt` along each slot line) is therefore OPEN in Lean and is
  absorbed into this item.

## 1. What was missing and what this lane does

SRA1's verdict lists as still cited: "that the reduced density's equations in N and B are (A)'s metric and clock
equations at P different from zero (symmetric criticality)". SRA1 varied P and the multiplier only (block E);
TPS1 read the leading density at first order. Both left the metric and clock slots at P != 0 cited.

This lane varies all six slots independently on the **general static spherical chart**

    ds^2 = -N(r)^2 dt^2 + B(r)^2 dr^2 + R(r)^2 dOmega^2,      tau = t,   P = (0, p(r), 0, 0),  p > 0,

with `BHS1.A6.Ldens` and `HIL1.LEH` taken exactly as SRA1 takes them (record jet `FEQ1.cj`), gam = 0 (P14), the
multiplier lambda(r) kept, and the compact-support class named (the analytic class holds only zero: HIL1
`varOK_trivial`, BHN1 v1's trap). R is an independent slot — this is the slot the gauge-fixed isotropic slice
drops. Nothing is assumed about symmetric criticality; no Palais premise appears in any main theorem.

What the density is on this chart (exact, T1):

    sqrt(-g) = N B R^2 sin(theta),   Q = 1/N,   n^a P_a = 0,   P.A = p N'/(N B^2),   |P| = p/B,
    Ldens + LEH = sin(theta) * [ lgrav3(N,B,R,N',B',R',N'',B'',R'') + N B R^2 ( mu^2 (1/N-1)^2/(2K)
                                + p N'/(N B^2) - W(K p / B) ) ].

The reduced density is `lr3 = lg3 + lmat3` in the Lean defs; the multiplier term drops because `n^a P_a = 0`
identically on the static chart (proved, not assumed).

## 2. The first variation, every slot, all boundary terms kept

For each slot f in {N, B, R, p} the first variation of the per-sin density along the slot line is the sum of its
three partials (value, first derivative, second derivative slots) times delta f, (delta f)', (delta f)''. Written
with every boundary term kept (T3, K1):

    pF0 df + pF1 df' + pF2 df''  =  EF df + d/dr[ FF0 df + FF1 df' ],
    FF0 = pF1 - d/dr pF2,   FF1 = pF2,   EF = pF0 - d/dr pF1 + d^2/dr^2 pF2.

The fluxes are explicit closed forms (`FFN0`, `FFB0`, `FFR0`, `FFP0 = 0`, and their derivatives `dFFN0` ...), and
for compactly supported smooth deltas they vanish at the ends of the support, so the integrated first variation is
`int EF df`. All four rows are exact zeros (K1-N, K1-B, K1-R, K1-p). No term is dropped; the p-slot is algebraic at
gam = 0 (`d lr3/d p' = 0`), which is why its flux is zero.

## 3. The equations, and what they are

The four Euler-Lagrange expressions are closed forms `EN`, `EB`, `ER`, `Ep` (op counts 58, 57, 49, 7). Their
content, exactly:

| slot | equation | identification |
|---|---|---|
| N (lapse) | `EN = 0` | `EN = (2/N^3) * proj00` = the tt component of the record's 4-D metric EL (K2-N exact) |
| B (radial) | `EB = 0` | `EB = (-2/B^3) * proj11` = the rr component (K2-B, K4 exact) |
| R (areal radius) | `ER = 0` | `ER = (-2/R^3) * (proj22 + proj33p)` = the theta-theta component (K2-R exact) |
| p (radial profile) | `Ep = 0` | `Ep = R^2 (N' - B K N W'(Kp/B))/B`; with W = Wlaw this is SRA1's P equation (K8; Lean `Ep_law_form`, `Ep_iff_Peq`) |
| lambda (multiplier) | `n^a P_a = 0` | identically true on the static chart, so lambda is free in it; the P_0 component of the P equation is `sqrt(-g) lambda/N`, which forces lambda = 0 (SRA1 `EPj_static`, `pvar_equations`) |
| tau (clock) | `Etau = 0` | `Etau = sin(theta) * d/dr(lambda N^2 R^2 p / B)` — a total derivative, zero identically at lambda = 0 (K7; Lean `Etau_static_zero`) |

Here `proj00/11/22/33p` are the per-sin components of the record's own 4-D metric Euler-Lagrange operator at the
static jet: matter part `d/dG^mn - sum_c d/dr (d/d(d_c G^mn))` of `BHS1.A6.Ldens` (computed with the jet's own A
and Pi, not with a substituted off-shell form) plus the Hilbert part `sqrt(-g)(Ein_mn + Lambda g_mn)/(4K)`. The
off-diagonal components of the record's metric EL vanish at the static jet (all six checked, `qw4_symcrit_derive.out`
[K2] line), and the map (tt, rr, theta-theta) -> (N, B, R) is triangular with non-zero diagonal (`EB_proj`,
`ER_proj`: the Jacobians 2/N^3, -2/B^3, -2/R^3), so **the three reduced equations are equivalent to the three
independent metric equations**: no symmetric-criticality premise, no group theory, no Palais.

**Agreement with the cited form.** Evaluating the record's printed covariant E4 (QX17 `RESULT.md` section 2:
`T^Q + T^W + T^P`, with `Pi = D.P`, `A_m = -h_m^n d_n l`) on the same chart and projecting with the same Jacobians
gives exactly zero difference in all three components (K9-N, K9-B, K9-R = 0). The citation is therefore confirmed,
not merely cited: on this chart the printed E4 and the first variation of the record's Lean density are the same
three equations.

**The clock.** The clock is not a slot of the 1-D reduced action (tau = t is fixed); its equation comes from the
4-D tau variation. At the static jet the record's T1 and T2 slot derivatives are

    dL/dT1 = ( mu^2 (1-N) B R^2 sin(theta)/(K N),  -lambda N^2 R^2 p sin(theta)/B,  0,  0 ),
    dL/dT2: the (0,1) entry is -N R^2 p sin(theta)/B, all others 0,

so `Etau = -d_r(dL/dT1_1) + d_0 d_1(dL/dT2_01) = sin(theta) d_r(lambda N^2 R^2 p/B)`: a total derivative, and
identically zero at lambda = 0 for every N, B, R, p, P != 0 included. SRA1's design note ("expected to hold
identically on static configurations with lam = 0") is thus proved. The T2 contribution is d_0 d_1 of a
time-independent quantity, i.e. zero — see D1 in `DEPARTURES.md`.

## 4. Where the gauge-fixed (two-slot) form differs — the discovery

The isotropic gauge is R = B r with only N and B varied. Then (chain rule, K3, exact; Lean `EBiso_proj`,
`EBiso_naive_diff`):

    EB_iso = EB + (R/B) ER  =  -(2/B^3) [ E_11 + (B^2/R^2)(E_22 + E_33/sin^2) ].

So the two-slot B equation is **not** the rr component: it is the conformal combination of rr and theta-theta. The
rr component is recovered only with the R variation, from `EB - (R/B) ER` (the general-chart identity K4, Lean
`EB_rr_exact`). SRA1/TPS1's sentence "the reduced density's equations in N and B are the metric and clock
equations" is therefore correct for the *system* only when the areal-radius equation is included; as a statement
about the two individual equations it is off by the angular term.

Numbers at the frozen witness configuration (N = 2 - 1/(r+1), B = 1 + 1/(r+1), R = r B, p = (r+1)/10, r = 7/5,
K = 1/2, Lambda = 1/10, mu = 3/2, W(Kp/B) = 2/3, W' = 7/5 as witness values of the abstract W and W'; exact
rationals, 25 digits, `QW4_SYMCRIT_P_results.json` -> `isotropic_witness`, `witness`):

- EB_iso = -7.620650407898109364144695
- EB + (R/B) ER at R = B r = -7.620650407898109364144695 (the chain rule, same number)
- rr component  -(2/B^3) E_11 = -2.121947865044595983101416
- angular term  -(2/(B^3 r^2))(E_22 + E_33/sin^2) = -5.498702542853513381043278
- the naive claim "B equation = rr component" is wrong by exactly the angular term: -5.498702542853513381043278
- E_22 = 7.660539085989156544052174 and E_33/sin^2 = 7.660539085989156544052174 (equal, spherical symmetry)
- full equations at the witness: EN = 2.5633787639157951064, EB = -2.1219478650445959831,
  ER = -3.9276446734667952722, Ep = -3.8776921296296296296 (none zero: the equations are not vacuous)

## 5. The Lean build (run of record)

`build_qw4_symcrit.py <empty folder outside the repository>`, run in an empty folder outside the repository, the record's own lake build
folder OFF the search path, only Mathlib and its dependencies pre-compiled, REPO depth three levels
(LANE/../../..), one Lean process at a time, nice -n 10, Lean 4.34.0-rc2, Mathlib 85e3a25e006c.

- 59 record modules of the import closure (the record chain, HIL1, FEQ1, FPC1, SRA1_Defs) and the lane's 2 modules,
  each compiled from source: every one exit 0, no error, no sorry warning (`qw4_symcrit_build.out`).
- Axioms (`qw4_symcrit_axioms.out`): all 57 theorems under namespace `QW4SP` listed by a Lean command that walks the
  environment: `[propext, Classical.choice, Quot.sound]` or fewer; none non-standard; no `sorryAx`.
- Source scan: 0 code lines with sorry, admit, axiom, native_decide, unsafe, implemented_by.
- Peak resident memory of the build: 6.08 GiB.
- Twins 3/3 fail to compile on content; controls 3/3 compile (`qw4_symcrit_twins.out`).
- Anchors: 59 record sources with the same SHA-256 before and after (`qw4_symcrit_anchors.out`).
- The run ends `QW4SYMCRIT BUILD OK`.

Twins (each fails inside its own file):
- W1 (`twins/W1_symcrit.lean`): "symmetric criticality" invoked as a hypothesis to pass from the reduced B equation
  to the theta-theta component. Fails (linarith cannot close; nothing gives that step). Control: the B equation
  gives the rr component (`EB_proj`).
- W2 (`twins/W2_gauge_slice.lean`): a slot varied only on the gauge-fixed slice — the isotropic two-slot B equation
  asserted equal to the rr component. Fails; the angular term is non-zero. Control: the corrected combination.
- W3 (`twins/W3_boundary_dropped.lean`): the boundary term dropped from the N-slot first variation. Fails; the flux
  is non-zero. Control: `flux_N3`.

## 6. What this changes in the chain's list of cited steps

- SRA1 "the reduced density's equations in N and B are (A)'s metric and clock equations at P != 0 (symmetric
  criticality)": removed for the static spherical class. The three independent metric equations are obtained from
  the record's own density by varying N, B and R, with exact projection identities (K2) and exact agreement with
  the printed QX17 E4 (K9). The two-slot isotropic form is the conformal combination, with the exact difference
  recorded above.
- SRA1 design note 9 ("the clock equation at P != 0 is not derived, expected to hold identically on static
  configurations with lam = 0"): proved, with the closed form `sin(theta) d_r(lambda N^2 R^2 p/B)`.
- The P equation at P != 0 is SRA1's (K8), now re-derived as the p-slot equation of the reduced action.
- Still cited/assumed after this lane: gam = 0 (P14) in the metric/clock sector; p > 0 (the signed branch is not
  covered); the multiplier equation forcing lambda = 0 (SRA1); no baryon coupling; kappa, 5.41, L* stay FITTED.

## 7. Remaining open steps, named

1. `density_link` in Lean: the areal-chart Christoffel/Ricci tables and `RsG_static3`, `LEH_static3`,
   `Ldens_static3`, and the Einstein components behind `proj*` (SRA1's `SRA1_Geom.lean` pattern, one chart).
2. `var_*3` in Lean: the pointwise `HasDerivAt` of `lr3` along each slot line (the chain rule giving the twelve
   partials), and `Sred_variation`: differentiation under the integral with the compact-support boundary flux
   vanishing. With (1) these make the first variation itself a Lean theorem.
3. The signed branch p < 0 and p crossing 0 (the |p| kink at K p / B; the record's W'(0)=0 handles the kink at
   p = 0, not the metric-slot variation through it).
4. gam != 0 (F != 0): the metric/clock equations then carry `Pi` and `F'(Pi)`, and the theta-derivative slots of
   `d_2 G^33` enter; not covered here (P14 keeps gam = 0 in the static sector).
5. The 4-D first variation on a general (non-static) background at P != 0 (FEQ1's programme at P != 0); this lane
   covers the static class only.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
