# QW4_CHART_DENSITY — REPORT: the unfixed-chart density, and the sources restored

Lane QW4_CHART_DENSITY, qwen_4_push wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. (No physical constant is
used anywhere in this lane: every statement is in the record's units a0, K, mu, Lam, and the two footings never
enter.)

Criteria: `FROZEN_CRITERIA.md`, commit 676b2f1324, committed alone before any script, number, Lean file or build
output existed in this lane folder.

## Words

**Task 1. UNFIXED-CHART DENSITY PROVED (scope: the local chart, C^infinity data, off the axis).** SLP1's
`Dbulk` IS HIL1's chart density on `ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2` with N, A, R independent — up to
the divergence of `(R^2 N' + 2 N R R')/A` — and that equality is now proved in Lean from the record's own
density, not cited. The A-slot equation is the chart density's A slot: PROVED for the divergence-free part and
PROVED MODULO SLP1's named boundary step (1) for dropping the total derivative.

**Task 2. SOURCES PARTIALLY RESTORED (scope: the exact A-slot derivatives and the first-order radial
equation).** Baryon dust vanishes identically at every order; a conserved baryon fluid's radial pressure adds
`2K R^2 p_b`; a layer stress enters the radial equation only through its radial part; the gamma term adds
`-2 r^2 gam F'(0) (Phi'' + 2 Phi'/r)` at first order and reintroduces `A''` into the A slot. OPEN (named in §7):
the coupled re-derivation of TPS1's two equations with a source; a distributional shell layer; the P-domain
link of the gamma term.

## 1. What Task 1 proves, in Lean, and against what

Everything is on the record's chart `x = (t, r, theta, phi)`, domain `D6 U` (r in an open U inside r > 0,
sin theta > 0), with `SData3 U N A R`: N, A, R C^infinity and positive on U. Nothing is put equal before the
density is written.

| claim | theorem | statement |
|---|---|---|
| volume element | `sq3` | `HIL1.sq (sG3 N A R) x = N(x1) A(x1) R(x1)^2 sin(x2)`, from `BHS1.A6.det4/Sg` |
| lowered metric | `cd_low` | `HIL1.low = diag(-N^2, A^2, R^2, R^2 sin^2 theta)` |
| Christoffels | `cd_Gam` | all 64 entries of `HIL1.GamG` equal the closed form `Gamcf` |
| Ricci (diagonal) | `cd_Ric` | `HIL1.RicG b b` equals `Riccf b` for b = 0..3 |
| Ricci scalar | `Rs3` | `HIL1.RsG (sG3 N A R) x = RsU (N, N', N'', A, A', A'', R, R', R'')`, theta-free |
| contraction identity | `ident3` | `n a R^2 (RsU/2 - Lam) = gravU - fluxD` (algebra; n, a, R nonzero, D1) |
| the chart density | `leh3` | `HIL1.LEH Lam K (sG3 N A R) x = sin(theta) (gravU - fluxD)/(2K)` for K != 0 |
| **the density is SLP1's** | `chart_is_bulk` | `2K (LEH + sqrt(-g) Ldark) = sin(theta) (Dbulk - fluxD)` |
| A slot, divergence-free part | `a_slot3` | `HasDerivAt (fun a => Dbulk ...) (N Erad ...)` (SLP1 L2, reused: D2) |
| A slot, whole density | `elA_chart` | `d/da (Dbulk - fluxD) = N Erad - fluxDa` |
| total-derivative character | `fluxDa_total` | `fluxDa = d/dr[-(R^2 N' + 2 N R R')/A^2]` |
| first order | `E1_weak` | the first-order radial residual is `E1 = 2 r (Psi' - Phi') - Lam r^2` (SLP1 L4b, reused) |

So SLP1's open step 2 — "that D is HIL1's chart density ... up to the divergence ..., checked only by the
source's computer algebra, not in Lean" — is closed for the density itself: `chart_is_bulk` derives `Dbulk`
from `HIL1.LEH` with independent A and R. What remains of that item is only its last clause, the P domain
(§7, O3).

## 2. Exact numbers, with their source file and hypotheses

All numbers below are exact rationals. `cd_sympy_check.out` (rational arithmetic, `python3 -I`) prints them; the
Lean theorems re-prove the same literals with `norm_num`. No tolerance is used anywhere.

De Sitter static jet, Lam = 9/4, r = 1, N = sqrt(1 - Lam r^2/3) = 1/2, A = 2, R = r:
`n = 1/2, n1 = -3/2, n2 = -6, a = 2, a1 = 6, a2 = 60, R = 1, R1 = 1, R2 = 0`
`RsU = 9 = 4 Lam` (`planted_dS`); `gravU = -5/2` (`planted_dS_grav`); `fluxD = -19/4` (`planted_dS_flux`);
`n a R^2 (RsU/2 - Lam) = 9/4` (`planted_dS_ident`).

Flat jet, Lam = 1, r = 2, N = A = 1, R = r:
`RsU = 0` (`planted_flat`); `gravU = -2` (`planted_flat_grav`); `fluxD = 2` (`planted_flat_flux`);
`n a R^2 (RsU/2 - Lam) = -4` (`planted_flat_ident`).

Generic rational jet G1, Lam = 1/2, r = 3/2: `n = 3/2, n1 = 1/2, n2 = -1/3, a = 5/2, a1 = -1/4, a2 = 2/7,
R = 7/4, R1 = 3/5, R2 = -2/9`:
`RsU = 20276/30625` (`planted_G1`); `gravU = -21699/16000`; `fluxD = 2337/4000`;
`n a R^2 (RsU/2 - Lam) = -31047/16000` (`planted_G1_ident`).

Sympy also checks the identity at 300 random rational jets: worst |residual| = 0, exactly (K2 of
`cd_sympy_check.out`). The identity is exactly zero at the planted rational jets; no floating point enters.

The gauge-fixed control (twin T1's control): at the G1 jet the isotropic (R = r A) Ricci scalar is
`-2894/39375`, the unfixed one is `20276/30625` — the two differ, and they agree on the slice by construction
(`Rs_iso_link`, `rfl`).

The record's own control, `astra_63_push/radial.py` rerun unmodified (`python3 -I`, `cd_record_control.out`):
its three assertions pass, printing "Ricci contraction, total derivative and SRA1 gravity agree / Both gradient
signs, zero limit, stationarity and radial slot agree / Linear residual = 2c/r. de Sitter passes, c=1 at r=1
gives +2". The record's captured copy `slp1_source_sympy_check.out` carries the same three lines under a header.

## 3. Independent sympy recomputation (the control for the tables)

`cd_sympy_check.py` recomputes, from the metric and in the pattern of `astra_63_push/radial.py` (copied logic,
record file not edited): the Ricci tensor and scalar in slot form (K1), the chart identity symbolically at the
function level, at the slot level and at 300 random rational jets (K2), the planted jets (K3/K4), the dark
matter A slot against SLP1's `Erad` bracket (K5, residual identically 0), the radial Pi and its A'/A derivatives
(K6, K9), the two-slot source formula for a stratified density with dust and polytrope instances (K7), and it
emits the Lean tables (K8). It exits 0 with every assertion passing.

## 4. What Task 2 proves about the restored terms

Every source is a matter density `D = 2K sqrt(-g) L_m = 2K n a R^2 L_m` per sin theta, so its A slot is
`d/da D / n = 2K R^2 (L_m + a dL_m/da)`. The four statements, all proved:

1. **Baryon dust vanishes identically.** `dust_src`: for `rho = c m` with `m = M/(A R^2)` the A-slot derivative
   is 0 at every point — not merely small. This is why SLP1's radial equation has no `rho_b`: the record's dust
   source `-rho Phi` (SRA1 `Ldens_baryons`) has no A-dependence. `dust_pressure`: `p = m c - c m = 0`.
2. **Baryon radial pressure adds `2K R^2 p_b`.** `baryon_src`: for a conserved fluid, `m = M/(A R^2)` and any
   energy density `rho(m)` with derivative `rho'`, the A slot is `n * 2K R^2 (m rho' - rho)`. So the omitted
   term is exactly `2K R^2 p_b` with `p_b = m rho' - rho` the fluid's radial pressure; at zero pressure it
   vanishes identically (`layer_A_radial` = `baryon_src`). The R slot of the same fluid is `4K n a R p_b`
   (`layer_tang_R` for the tangential case, same computation).
3. **A layer stress is visible to the radial equation only through its radial part.** `layer_tang_A`: a
   tangential-only density `sigma(m_t)`, `m_t = M_t/R^2`, has A slot `-2K n R^2 sigma` (its radial stress is
   minus its density) and R slot `4K n a R p_t` with `p_t = m_t sigma' - sigma` (`layer_tang_R`). The
   anisotropy `p_t - p_r = m_t sigma'` never appears in the A slot. A distributional shell is outside the smooth
   class (D4, O2).
4. **The gamma term.** `gamma_src`: the density `-2K n a R^2 gam F(Pi)` has A slot
   `-2K n R^2 gam (F(Pi) + a F'(Pi) dPi/da)` with `Pi` the record's radial Pi in slots and
   `dPi/da = -2p1/a^3 + 2 n1 p/(a^3 n) + 3 a1 p/a^4 - 4 p R1/(R a^3)` (`cd_sympy_check` K9). At the planted
   jet `Pi = -103/140`, `dPi/da = 37/28`, `dPi/dA' = -p/A^3 = -3/5` (`Pi_planted`, `gamma_A_planted`,
   `gamma_Aprime`, `gamma_Aprime_planted`). The A'-derivative is not zero, so the gamma term reintroduces
   `A''`: the A-slot equation stops being algebraic in A (`gamma_Aprime`).

**What each adds to the first-order radial equation.** `E1src_split` proves, for every mu and a0 > 0,

  `E1_with_sources = E1 + 2K r^2 p_b1 - 2 r^2 gam F'(0) (Phi'' + 2 Phi'/r)`,  `E1 = 2r(Psi' - Phi') - Lam r^2`.

Plantings (exact): `p_b1 = 7/4`, K = r = 1 adds `+7/2` (`E1src_planted_pb`); `gam = 1/2`, `F'(0) = 3`,
`Phi' = 3/5`, `Phi'' = -2/7`, r = 1 adds `-96/35` (`E1src_planted_gam`); at zero sources the residual is the
SLP1 one (`E1src_none`, `E1src_dust_zero`).

**Consequence for SLP1's word, stated conditionally.** With a baryon radial pressure the test becomes
`2c/r + 2K p_b1 = 0`; with the gamma term it becomes `2c/r + 2K p_b1 - 2 r^2 gam F'(0)(Phi'' + 2 Phi'/r) = 0`.
The record sets both to zero — dust baryons (the source has no A-dependence) and gam = 0 (P14) — and in that
scope SLP1's `c = 0` conclusion is untouched. If the gamma term were switched on with `gam F'(0) != 0`, the
first-order radial equation would acquire a source and SLP1's conclusion would need re-derivation. That is the
honest reading of "restore the terms": the omission is exact for dust and not harmless in general.

## 5. Run of record

`build_chart_density.py <empty folder outside the repository>`, from source, one Lean process at a time,
LEAN_NUM_THREADS=2, the record's own lake build folder OFF the search path (only Mathlib and its dependencies
are pre-compiled).

Run 1 of `build_chart_density.py` started from an EMPTY folder outside the repository: it compiled the 69
record modules of the import closure from source, one Lean process at a time, all exit 0, no error, no `sorry`
warning, total wall 703 s (`qw4cd_build_invocation1.out`, header identical to the log below). Run 1 then failed
on the lane's `QW4CD_Defs` while the lane files were still being edited (a `theta`/`θ` binder mismatch in the
emitted tables) — a lane error, not a record error.

The run of record is the second invocation into the same folder, `--keep` (D8): it reuses the 69 record objects
that run 1 compiled from source (the SHA-256 anchors prove the record sources did not change) and executes
everything else fresh: the four lane modules (all exit 0, 0 errors, no `sorry` warning; wall 5 + 19 + 10 + 8 s),
the axiom audit, the twins and the controls.

- Lean 4.34.0-rc2 (commit 6a10ac8c22be), Mathlib 85e3a25e006c35636f0e53b0e9296caca2685bc0, two threads,
  `nice -n 10`, one Lean process at a time; the record's own lake build folder is NOT on `LEAN_PATH`.
- Axiom report: 84 theorems under `QW4CD`, every one on `[propext, Classical.choice, Quot.sound]`,
  non-standard 0, no `sorryAx` (`qw4cd_axioms.out`).
- Source scan: 0 code lines with `sorry` / `admit` / `axiom` / `native_decide` / `unsafe` / `implemented_by`.
- Twins 2/2 fail on content; controls 2/2 compile (`qw4cd_twins.out`).
- Anchors: 69 record sources, SHA-256 unchanged before and after (`qw4cd_anchors.out`).
- Peak resident memory of one module: 5.86 GB (the record's import closure, as in SLP1/TPS1).
- Lane Lean: 4 modules — `QW4CD_Defs.lean` (definitions and the sympy-emitted tables), `QW4CD_Geom.lean` (the
  geometry tables proved against HIL1's objects), `QW4CD_Main.lean` (the chart density, its A slot, the planted
  jets, the isotropic link), `QW4CD_Sources.lean` (Task 2). `QW4_CHART_DENSITY BUILD OK`.

## 6. Twins

- **T1** (`twins/T1_gauge_fixed.lean`): the gauge-fixed density presented as the unfixed one — the claim that
  `RsU` equals the isotropic `RsIso` at the G1 jet (where R = 7/4 but r A = 5/2). FAILS to compile: the
  arithmetic closes to `False` (goal `⊢ False` after `norm_num`). Its control
  (`twins/controls/T1_iso_link.lean`) compiles: the two values are `-2894/39375` and `20276/30625`, and on the
  slice they are the same object.
- **T2** (`twins/T2_source_dropped.lean`): the gamma-restored first-order residual equated to the gamma-free one
  at a jet with `gam F'(0) = 3/2` and `Phi'' + 2 Phi'/r = 32/35`. FAILS to compile (goal `⊢ False`). Its control
  (`twins/controls/T2_source_kept.lean`) compiles: the gamma-free value is `-6/5` and the gamma shift is
  `-96/35`.

No twin passed; no criterion needs re-freezing on that account.

## 7. Remaining open steps, named

- **O1 (SLP1's step 1, unchanged).** From "the A-slot expression of the density" to "the equation" one needs an
  admissible radial variation — compact support in r or a boundary argument with time cutoffs and angular
  localization. This lane proves the density identity and that the divergent piece's A-slot contribution is a
  total r-derivative (`fluxDa_total`); it does not claim the boundary step.
- **O2 (layer stress as a shell).** A layer localized at a radius is distributional; this lane's smooth
  stratified model (D4) is the smooth representative. The delta-shell case, and the matching across the
  interface, are open.
- **O3 (the P domain).** That the slot expression `Picf` is the record's `BHS1.A6.Jet.Pi` on the static
  configuration with P radial, at every point of the chart domain, is checked in computer algebra (K6) and not
  in Lean. The gamma term's density is therefore PROVED MODULO this identification.
- **O4 (the coupled P-elimination with gam != 0).** `E1src`'s gamma coefficient is first order in gam; the shift
  of the Legendre point `p*` is O(gam) and its effect on the density O(gam^2). Re-deriving `p*` with the gamma
  term is open (D5).
- **O5 (TPS1 re-derived with a source).** SLP1's VERDICT, step 3, asks that both TPS1 equations be rederived with
  the source. This lane gives the source's exact A-slot form and its first-order value, not the rederived
  two-potential system.
- **O6 (the R-slot equation).** With R independent there is a second equation (the R slot). This lane proves the
  R-slot sources (`layer_tang_R`, `4K n a R p_t`) but does not state or prove the R-slot equation itself.
- **O7 (the off-diagonal Ricci and the full tensor).** `cd_Ric` covers the diagonal entries only, which is all
  the scalar `RsG` needs. The off-diagonal entries of `HIL1.RicG` on this chart are not tabulated (D10).

## 8. What this changes, and what it does not

It closes SLP1's open step 2 at the level of the density: `Dbulk` is no longer an ansatz tied to SRA1's
isotropic slice, it is HIL1's chart density minus a divergence, with A and R independent and no gauge fixing.
It gives Task 2's exact A-slot forms and first-order shifts, with the dust case exact and the gamma case
quantified. It changes no gate word and adopts nothing; TPS1's `c` stays fixed to 0 at first order only within
SLP1's scope, now modulo O1-O7.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
