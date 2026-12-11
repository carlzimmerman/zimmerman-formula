# FEQ1 — FROZEN CRITERIA: the field equations of action (A) in the P = 0 sector, from the action, in Lean

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any lane Lean file, proof or build.

## Why

The gravity certificate's trusted base (GCW1, `TRUSTED_BASE.md`) lists two kinds of step outside Lean: Hilbert's
variation, which HIL1 has since proved on a chart (origin aaad9fd41d), and the reductions of the covariant action (A)
to its reduced forms. Its FRW premises `clock_eq` and `efe` are taken as principles: the clock's reduced
Euler-Lagrange equation and Einstein's equation on flat FRW. The record has the matter part of (A) in Lean
(`BHS1.A6.Ldens` with its slot derivatives at P = 0), but the integrated first variation exists at one background
only, the stealth black hole. This lane proves it for every smooth background of the P = 0 sector, reads off the
field equations, and compares them with the FRW premises.

## Objects (fixed before the freeze)

The definitions and every theorem statement were written and type-checked with the proofs left out before this
file was committed. They are fixed by hash:

    FEQ1_Defs.lean          sha256 1bc13436257536481ff0ad11e3bf0d47571afbc85db9c7c2d7f4827a015430f3
    statements (one file)   sha256 76f1b6d7503b8139f35f7402642e94c89a312d619f6256130bde4675dcf707ca

`FEQ1_Defs.lean` enters the lane byte-identical. The statement file is kept in the lane as
`FEQ1_STATEMENTS_FROZEN.txt`; the lane's modules must carry each statement with the same name, hypotheses and
conclusion. In words:

- Fields on a chart U (open in R^4): inverse metric G with det < 0 (`HIL1.Background`), clock tau, P (four
  components), multiplier lam. Background of the P = 0 sector (`MBg`): G, tau, lam smooth (`∞`), P = 0,
  0 < -G^ab d_a tau d_b tau on U. Variations (`MVar`): smooth, support in a compact set inside U, the metric part
  symmetric.
- Matter action difference `dSm`: the integral of `BHS1.A6.Ldens` on the varied configuration minus the background
  one. Total `dStot` = `HIL1.dS` + `dSm`.
- Densities: `EG` = sqrt(-g) ((G_mn + Lam g_mn)/(4K) + Tm_mn) with the record's `Tm`; `Etau` = d_m V^m with
  V^m = sqrt(-g) (mu^2/K) ((Q-1)/Q) G^mn d_n tau; `EP`^c = sqrt(-g) [(1 + gam F'(0)) G^cb A_b + lam n^c].

## Targets

Block I (interface): `vj_zero`, `vj_off`, `vj_line`, `Gm_bj`, `div_identity_gen`, `matter_density_variation`,
`Jm_smooth`, `densities_continuousOn`, `EG_symm`.

- **M** `matter_variation`: with W, F continuous, W(0) = F(0) = 0, W'(0) = 0, F'(0) = dF0, for every `MBg`
  background and every `MVar` variation, `dSm` has derivative
  ∫ [ Σ sqrt(-g) Tm_mn dG^mn + Etau dtau + Σ EP^c dP_c ] at 0.
- **T** `total_variation`: `dStot` has derivative ∫ [ Σ EG_mn dG^mn + Etau dtau + Σ EP^c dP_c ] at 0.
- **E** `field_equations`: the total first variation vanishes for every admissible variation if and only if at every
  point of U the symmetrised `EG`, `Etau` and every `EP`^c vanish.
- **N** `mvar_nontrivial` (at every point of every open U a variation non-zero in every field);
  `total_value_ne_zero` (flat space with a clock at rate 2, mu ≠ 0, K ≠ 0: the first variation is not zero for some
  variation).
- **H** (known answer 1, the stealth hole): `bj_hole`, `hole_background`, `mvar_of_varOKs`, `dSm_hole`,
  `hole_densities_zero`, `hole_total_stationary` (HIL1's `total_action_stationary` re-obtained through T, not
  through the HIL1 theorem).
- **F** (flat FRW, scale factor a(t) > 0 and clock tau(t) with tau' > 0, smooth on an open set I of times):
  `frw_background`, `frw_low_sq`, `frw_EinG`, `frw_Gup` (the record's `ELV1.FRW.Gup` is HIL1's `EinG` raised),
  `frw_Tm`, `frw_Etau`, `frw_EP`, `frw_Etau_reduced` and `frw_eps_p` (the densities are FPC1 A10's reduced
  Euler-Lagrange expression, energy density and pressure), and
  **F4** `frw_field_equations`: FRW is a stationary point of the total action for every admissible variation iff at
  every t in I
  3 (a'/a)^2 = Lam + mu^2 (tau'^2 - 1), 2 a a'' + a'^2 = Lam a^2 - mu^2 a^2 (tau' - 1)^2,
  d/dt[(mu^2/K) a^3 (tau' - 1)] = 0.
- **C** (link to `FPC1Full.FullPremises`, with mu = mu_c, K = 4 pi G): `premise_link`: on the premises' background
  (a, tau assumed smooth on I) the clock density of (A) vanishes, and the metric density of (A) has the explicit
  residual tt: 8 pi G n_b - 8 pi G S + (8 pi G rho_L - Lam); ii: a^2 (Lam - 8 pi G rho_L) - 8 pi G a^2 S;
  off-diagonal 0, with S the stiff remainder K (X B0)^2/(2 mu_c^2 a^6). `premise_witness_smooth`: the record's own
  model meets the smoothness. `premise_witness_not_A`: on that model the tt residual is not zero somewhere.

Predicted reading of C, stated now: `clock_eq` is exactly the action's clock equation on FRW; `efe` is the action's
metric equation plus baryon dust (which (A)'s Lean density does not contain) minus the stiff remainder. So `efe` is
an approximation of the action's equation, not that equation. The lane reports this whichever way the proofs fall.

## Words

- **FIELD EQUATIONS OF THE P = 0 SECTOR DERIVED ON THE CHART** iff M, T, E and both N statements are proved as
  frozen.
- suffix **; HOLE REPRODUCED** iff block H.
- suffix **; FRW EQUATIONS DERIVED** iff block F.
- suffix **; PREMISE LINK PROVED** iff block C.
- **PROVED MODULO <names>** if some frozen statement is left open or needed a changed hypothesis; each is named and
  the change shown.
- **NOT PROVED** if M or T is open.

A statement found false as frozen is reported as such with the corrected statement beside it; the word is then
MODULO for that statement.

## Checks

- Build from zero compiled files outside the repository: the record chain, HIL1, then the lane; every module exit 0.
- Axioms: every theorem under the namespace `FEQ1` (all of them, by a Lean command that walks the environment)
  shows `[propext, Classical.choice, Quot.sound]` or fewer; no `sorry`, `admit`, `axiom`, `native_decide`,
  `unsafe`, `implemented_by` in code lines.
- Classes: `MBg`, `MVar`, `FRWData` use the smooth level `∞`; N and F1 with C1 show they are not empty or trivial.
- Twins (each must fail to compile): T1 `total_variation` with the sign of the clock term reversed; T2 `EP`
  without the factor (1 + gam F'(0)) in `matter_variation`; T3 F4 with the first Friedmann equation's clock term
  replaced by mu^2 (tau' - 1)^2; T4 `mvar_nontrivial` claimed at the analytic level.
- Lead: the FRW closed forms and the residuals of C recomputed by hand from the definitions (independently of the
  drafting script); statements compared with the frozen file; from-zero rebuild; anchors (imported record sources
  unchanged before and after).

## Limits (stated now)

- A chart statement in dimension 4: no atlas, no boundary term, action differences only.
- The P = 0 sector only. The law's sector (P ≠ 0, where W carries the law's function) is not covered; the static
  reduction of (A) to the AQUAL law stays a cited step.
- (A)'s Lean density has the clock, P and the multiplier; it has no baryon term. Statements about baryons are
  statements about a residual.
- C compares equations; it does not say which is right. A proof in Lean is not evidence about nature.
- The certificate stays conditional on its premise list. No premise is edited here. Gate card (10 PASS, 4 FAIL,
  2 NOT DECIDED, 1 NO-GO) and DRV1 counts untouched.
