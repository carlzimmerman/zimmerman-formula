# GRAVCERT — the gravity certification

Lane GRAVCERT, 2026-12-11. Criteria `GRAVCERT_FROZEN_CRITERIA.md` (committed alone first,
`fef4f798ba`). Carl's decision (2026-12-11). Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED; footings are never pooled; the cold component is cold dark
energy. Own folder: `deepseek_push/AGENTS_2026_12_10/GRAVCERT/`. No network. The parent re-runs
`bash build_gravecert.sh <out dir>` from zero oleans.

## The word

**GRAVITY CERTIFIED.**

The master theorem `gravity_certified` compiles from one explicit premise structure. The horizon
chart is CLOSED for the falling (Painleve-Gullstrand) clock — the S18 stealth solution solves the
field equations on a chart that covers the horizon and the interior — and PROVED IMPOSSIBLE for the
held clock (the static Killing field is null at `f = 0`; the held clock has no regular unit-timelike
extension, and its J stress is unbounded there). The premise list is P1-P7 plus the classical
theorems plus the one cited S18-chart locator (Carroll eq. (4.66)); nothing is a Lean axiom. All
controls pass. "Gravity certified" means this closed implication from that explicit list; it does
not derive the list (section 7).

## 1. The master theorem

Lean: `GRAVCERT.lean`, namespace `GRAVCERT`, one structure one theorem.

    structure GravPremises extends FPC1Full.FullPremises where
      Mbh, Mbh_pos, Lam, Lam_nonneg, s, s_sq, muK, muK_nonneg, gam,
      W, F, dF0, W_deriv, W_zero, F_deriv, F_zero,
      ELgrav : Fin 4 -> Fin 4 -> BHS1.A5.X -> Real,
      hilbert : Horizon.HilbertVariationAll s Mbh Lam (4*pi*G) ELgrav

    theorem gravity_certified (P : GravPremises) :
        PremiseList P ∧ ClassicalAnchors P ∧ BHChart P ∧ BHObservables P ∧
        WeakFieldLaw P ∧ HorizonChart P ∧ Boundary P

`GravPremises` extends FPC1 A16's `FullPremises` with the black-hole chart data: the hole's mass
`Mbh > 0`, `Lambda >= 0`, the Painleve sign `s = +-1`, the clock stiffness `mu_K >= 0`, the P-sector
stiffness `gam` (on the record `gamma_L = K L*^2/2`; the stealth solution holds for every `gam`),
the law's `W`, `F` with `W(0) = F(0) = W'(0) = 0` and `F'(0) = dF0`, the gravity Euler-Lagrange
expression `ELgrav`, and the one named premise `hilbert` — Hilbert's variation, Carroll
gr-qc/9712019v1 eq. (4.66), on the horizon-inclusive PG chart `D6 Uall` (the same equation as BHS1
A6's `HilbertVariation`, whose domain is the smaller `D6 (US M Lam)`).

The blocks, each proved, never asserted:

| block | content | proof |
|---|---|---|
| `PremiseList` | P1-P7, explicit (section 2) | `premises_hold` from the fields |
| `ClassicalAnchors` | FPC1 A16 `full_chain`; BHS1 A5's PG Einstein identity on `D6 Uall`; BHS1's reduced Hamiltonian identity | `FPC1Full.full_chain`, `Horizon.sds_einstein_all`, `BHS1.hamiltonian` |
| `BHChart` | BHS1 A6's `SolvesA` on `D6 (US M Lam)` (S18-chart) AND `Horizon.SolvesAAll` on `D6 Uall` (the same equations through the horizon and the interior) | `Horizon.s18_chart`, `Horizon.stealth_solves_A_hilbert_all` |
| `BHObservables` | Killing horizon `f(2M) = 0` at `Lambda = 0`; sound horizon `f(2M/c^2) = 1 - c^2` and uniqueness; photon sphere numerator; shadow `sqrt(27 M^2) = 3 sqrt 3 M`; `r_M^2 = G M / a0` and `G M / r_M^2 = a0` | BHS1 `killing_horizon`, `sound_horizon`, `sound_horizon_unique`, `photon_sphere`, `shadow_b`, `rM_sq`, `rM_unit` |
| `WeakFieldLaw` | A5's `ActionLawHolds` on the carrier for every background slot: `AQUALsph`, the forced response `mu = x/(1+x)` (`muB`), the cap identities, `F_q = 2 F_j` (the QUMOND/AQUAL reduction) | `FPC1FS.static_chain` projection |
| `HorizonChart` | the falling clock regular at the horizon; the held clock impossible; the PG chart through `r = 2M` | `Horizon.stealth_solves_A_hilbert_all`, `held_clock_null`, `held_clock_no_regular_extension`, `held_J_stress_unbounded`, `pg_chart_through_horizon` |
| `Boundary` | the held clock with the law on has `mu_K = 0` (`no_third_static_option` at `K = 4 pi G`); the Schwarzschild horizon is exactly `r = 2M` | FPC1BH `no_third_static_option`; BHS1 `sound_horizon_unique` + `Horizon.fS_at_two_M` |

The master also has `gravity_certified_full_chain`, splitting off `PremiseList P` and FPC1 A16's
whole conditional chain (background on `I`, clock on it, static sector for every background slot,
the one-stiffness seam, the Jeans relation, A7's scope).

## 2. The premise list P1-P7

Each is a named `Prop` in `GRAVCERT.lean` built from fields of `GravPremises`; `premises_hold` proves
the list. No premise is a Lean `axiom`.

| # | name | content in Lean | status / source |
|---|---|---|---|
| P1 | the action | `P1_action`: A10's reduced clock equation `ELtau (Lred (fq mu_c (4 pi G))) a tau t = 0` on `I`, and the conserved charge `a^3 n = X B0` on `I` (`FPC1Full.charge_eq`) | `clock_eq` field + A16 theorem; the covariant action (A) and its static / minisuperspace / 1+1 reductions are the CITED steps of FPC1 A5 / A10 / A6 / A12 |
| P2 | Einstein's equation | `P2_einstein`: `Gup = 8 pi G T` on flat FRW at every point of the slab with `y 0 in I`; content `rho_L + baryons + the clock's charge`, pressure `-rho_L`, the clock's stiff remainder DROPPED (stated, not hidden) | `efe` field; ELV1's form |
| P3 | matter | `P3_matter`: baryon conservation `n_b a^3 = B0` on `I`; the clock's share as the initial condition at `t = 0`; the chart's law at the stealth point `W(0) = F(0) = 0`, `W'(0) = 0`, `F'(0) = dF0` | `baryons`, `share0`, `W_*`, `F_*` fields |
| P4 | regularity | `P4_regularity`: `I` open and preconnected, `0 in I`, `Mbh > 0`, `Lambda >= 0`, `G > 0`, `a0 > 0` | fields (A16's interval/positivity plus the hole's) |
| P5 | the tie | `P5_tie`: `VacuumSourced a0 G (rhoFoot G H0 Omega_L footing) c` | `vac` field; equivalent to kappa = 1/2 (`FPC1.T4_iff`) |
| P6 | the fitted constants | `P6_kappa`: `X = 541/100`; `a0` equals A16's `toFormB` a0 on the same footing (its `kappa := 1/2`) | `X_measured` + `FPC1.FirstPrinciples.a0_eq` |
| P7 | footing and locator | `P7_footing`: `Lstar > 0` (FITTED, never selected by the theorem) and `HilbertVariationAll s Mbh Lam (Kbh P) ELgrav` | `Lstar_pos` and the `hilbert` field (Carroll 4.66) |

`Kbh P = 4 pi G`, tied to the chain's `G`. The two footings are never pooled: the master is stated
for every `Footing`; the BH data carry their own mass and tie only `G` and `a0` to the chain's.

## 3. The classical theorems and the one cited locator

These are Lean-proved and quoted; they are not premises of the master beyond the fields they
instantiate.

- FPC1 A16: `FPC1Full.full_chain`, `background`, `background_holds`, `clock_frw_holds`,
  `static_all`, `full_chain_bh`, `full_extends_closed`, `jeans_holds` (`FPC1_FULL.lean`).
- FPC1 A13: `T8_background_on`; A14: `charge_const_I`, `dust_conserved_I`,
  `clock_conserved_full_I`; A12: `jeans_derived`, `rate_half_at_mu`, `jeans_locked`; A15: the static
  chain (`FPC1_FS.lean`); A5: `L5_cold_iff_muK_zero`, `L5_link`; A8: `BHHolds`.
- ELV1: Einstein's equation on flat FRW (`ELV1.FRW.Gup`, `ELV1.FRW.TT`), the lambda-constancy
  theorems; the form carried by P2.
- BHS1 A5 (`BHS1/Covariant.lean`): `inverse`, `Q_one`, `Acc_zero`, `sds_einstein` (ported to
  `Uall` in `GRAVCERT_Horizon` as `sds_einstein_all`).
- BHS1 A6 (`BHS1/Variations.lean`): `Sg_line` (Carroll 4.65), the matter variations and
  `ELg`, `ELT`, `ELP`, `ELlam`; `stealth_solves_A_hilbert` (ported to `Uall`).
- BHS1 A7/A8 (record, not imported here): D41 is `HilbertIntegrated`, and A8 gives its
  equation-level locator. GRAVCERT uses the equation-level `HilbertVariation` form (A6); the
  integrated `HilbertIntegrated` and D41 remain the record's.
- BHS1 algebra: `killing_horizon`, `sound_horizon`, `sound_horizon_unique`,
  `photon_sphere_numerator`, `photon_sphere`, `shadow_b2`, `shadow_b`, `rM_sq`, `rM_unit`,
  `lawJ_deriv`, `lawJ_deriv_zero`, `one_sub_f_nonneg`, `pg_norm`, `hamiltonian`.

The **S18-chart locator** (the one statement outside Lean): S. M. Carroll, "Lecture Notes on General
Relativity", arXiv:gr-qc/9712019v1, ch. 4, pp. 114-116, eq. (4.66): the first variation of
`int sqrt(-g)(R - 2 Lambda)/(4K)` is `int sqrt(-g)(G_mn + Lambda g_mn) delta g^mn/(4K)` for
compactly supported symmetric `delta g^mn`. Relative to the printed equation: the Lambda term is
added through (4.65) (`Sg_line`), both sides carry the factor `1/(4K)`, the variations are the
`VarOK` subclass (smooth, compact support inside the chart domain), `delta G` is symmetric, and the
boundary divergence of `delta R_mn` integrates to zero (D41, BHS1 A7). The premise is stated no
broader than (4.66). It enters `GRAVCERT.lean` only as the `hilbert` field; it is never an `axiom`.

## 4. The S18 horizon chart

The published open: the S18-chart was certified on `D6 (US M Lam)` — `0 < f < 1`, between the
horizons, off the polar axis — so "a horizon-regular chart, so the result covers the horizon too"
was not yet done. The chart here is the Painleve-Gullstrand chart

    ds^2 = -(1 - v^2) dT^2 + 2 v dT dr + dr^2 + r^2 dOmega^2,
    v = s sqrt(2M/r + Lambda r^2/3),   f = 1 - v^2 = 1 - 2M/r - Lambda r^2/3,

on `D6 Uall` with `Uall = {r | 0 < r}` (off the axis). For `M > 0`, `Lambda >= 0` one has
`1 - f = 2M/r + Lambda r^2/3 > 0` on all `r > 0`, so the chart is nondegenerate on the horizon and
in the interior.

| item | result | Lean |
|---|---|---|
| H1 chart through the horizon | At every point of `D6 Uall` — including every `f = 0` (the Schwarzschild horizon `r = 2M` at `Lambda = 0`, and the cosmological horizon at `Lambda > 0`) and the interior `f < 0` — the PG SdS stealth solution (`Q = 1`, `P = 0`, `lambda = 0`) solves every Euler-Lagrange equation of (A) under the same Hilbert locator (Carroll 4.66), for every `s = +-1`, `M > 0`, `Lambda >= 0`, `mu_K`, `gam` (every L*), `K != 0` and every `W`, `F` with `W(0) = F(0) = W'(0) = 0` | `Horizon.stealth_solves_A_hilbert_all`; S18-chart on `D6 (US M Lam)` follows by restriction (`Horizon.s18_chart`) |
| H2 falling clock regular | The falling clock's unit tangent `u = d_T - v d_r` has `g(u,u) = -1` at every `r > 0`, in particular at `f = 0`; its components are finite (`v = 1` at the Schwarzschild horizon) | `Horizon.falling_clock_unit` |
| H3 held clock degenerates | A vector parallel to the static Killing field `d_T` is null at every `f = 0`: `g(c d_T, c d_T) = 0` for every `c`. No `c(r)` makes `c(r) d_T` a unit timelike vector at a horizon: `-f c^2 = -1` is impossible at `f = 0` | `Horizon.held_clock_null`, `Horizon.held_clock_no_regular_extension` |
| H4 held J stress diverges | On Schwarzschild (`Lambda = 0`, `h' = 0`, `e^{2A} = e^{-2B} = f`), `sigma = f'/(2 sqrt f)` and the law's stress term `r^2 J(sigma)`, `J(sigma) = (a0^2/K)(sigma/a0 - log(1 + sigma/a0))`, is unbounded as `r -> 2M+` (Tendsto atTop) | `Horizon.held_J_stress_unbounded` |
| H5 what covers | The chart/clock combination that covers the horizon is the PG chart with the FALLING clock (H1-H2). The HELD clock has no regular extension in any chart (H3), and with the law on and `mu_K != 0` it is not a solution at all (FPC1 A5 `L5_cold_iff_muK_zero`; `Boundary`'s `no_third_static_option`) | combined |

The sharp H4 constant is BHS1's recorded sympy result, quoted not re-derived: the law's source in
`EL_A` and `EL_B` has leading term `+2 M^2 a0^2/K ln(r - 2M)` (`bhs1_derive.out` lines 20-21, from
`bhs1_derive.py`). GRAVCERT's Lean proves the divergence (unboundedness), not the constant; no
number is fabricated. The `f^{-1/2}` pieces cancel as BHS1 recorded.

Reading the result:

- For the S18 stealth solution — the solution that uses the Painleve/falling clock — the published
  open is closed: S18-chart extends to the whole `D6 Uall`, horizon and interior included.
- For a held clock with the law on — the static sector's law zone — no chart covers the horizon:
  the Killing field is null there, the unit timelike normalization is impossible, and the J stress
  diverges. A law-bearing static hole has no horizon-regular chart. This is a proof of impossibility,
  the legitimate outcome named in the criteria.

Concurrent record state, disclosed and not adopted: after this lane's criteria were frozen, lane
BHS1 A9 (commit `5b9b749a46`) independently reports the same extension in its own copies
`BHS1/H/{Covariant,Variations,Stationary}.lean` on `UH = {r > 0, f < 1}` plus `BHS1/H/Interior.lean`
(`normal_unit`, `g_TT = -f`, `d_T` spacelike inside at `f < 0`), with a DRV1 patch written but not
applied. GRAVCERT imports none of `BHS1/H/`; it proves its own copies from the unedited A5/A6
originals (`sds_einstein_all`, `stealth_solves_A_hilbert_all`) and its own falling/held clock lemmas.
The two agree on the domain (`f < 1` holds on all `r > 0` for `M > 0`, `Lambda >= 0`, so `UH` and
`Uall` coincide there) and on the falling-clock conclusion. Nothing is adopted; no gate word moves.

## 5. The spine puzzle and the exact boundary

The master is conditional and does not move the DRV1 counts. The three rows SPINE3 narrowed stay
narrowed, outside the master's implication:

- **S2b (3-D existence).** The weighted coercivity `m (int |grad w|^3)^{2/3} <= int w |grad w|^2`
  is FALSE for every weight (degree obstruction); the sharp replacement is the Bregman/strong-
  monotonicity bound with constant `2(2 - sqrt 2)`; the residual debt is standard functional
  analysis (Orlicz-Sobolev `W^{1,Phi}`, hemi-continuity, Browder-Minty, Poincare), not in Mathlib.
  The master does not prove R^3 existence.
- **S12d (the P-sector).** The fork is a three-route decision tree (R1 keep P18 as frozen; R2 P18H;
  R3 a new field), with NO adoption. The master's BH chart holds at `P = 0`, which is the stealth
  configuration; the P-sector is not derived.
- **S14b (the shell).** The shell's FormDomain is built on the exact radial reduction; the missing
  lemma is the 3-D complex Sobolev trace plus `H^1_D` closedness (Friedrichs). Not in the master.
- **S18.** In the DRV1 counts S18 stays OPEN (the row also covers the held/static sector, the
  P-sector and the interior); `S18-chart` is the sub-statement PROVED MODULO NAMED CLASSICAL THEOREM
  (Carroll 4.66). GRAVCERT's horizon extension is reported beside the record and is not applied to
  any DRV1 file.

What the master covers: the FRW background on `I`, the clock on it, the static spherical sector
with the law, the one-stiffness seam, the Jeans relation, A7's scope, the PG SdS black-hole chart
between the horizons AND through the horizon and the interior for the falling clock, the black-hole
observables, and the weak-field AQUAL/QUMOND reduction as the record has it (FPC1 A5 `L5_link`, the
static block and `ScopeHolds`).

What it does NOT cover: the held-clock horizon chart (proved impossible); the R^3 existence row S2b;
the P-sector row S12d; the shell row S14b; the gate card (data comparison); the derivation of the
premises themselves. kappa = 1/2, X = 5.41 and L* stay FITTED; no value is derived here.

Counts, quoted from the record and unchanged: DRV1/SPINE 26 PROVED / 1 PROVED-DISCRETE / 1
COMPLETE-WITH-NUMERICS / 2 POSTULATE / 1 FITTED / 3 OPEN (35 rows), S18 OPEN; SPINE CLOSED: NO,
SPINE COMPLETE: NO. GRAVCERT adopts nothing and changes no gate word.

## 6. Controls (all measured; outputs in this folder)

| control | result |
|---|---|
| K0 record anchors exact | 62/62 PASS: 14 anchor files byte-frozen by SHA-256 (FPC1 A5/A10/A12/A13/A14/BH/FS/FULL; BHS1 Covariant/Variations/Stationary/Stealth/Horizons/FarZone) and every required declaration/statement present, including `theorem full_chain (F : FullPremises)`, `theorem stealth_solves_A_hilbert`, `gr-qc/9712019v1 eqs. (4.66)-(4.67)`, `def SolvesA (s M Lam mu gam K : Real)`, and the GRAVCERT master names. The GRAVCERT sources contain 0 `sorry` / `axiom` / `native_decide` lines. |
| K1 planted theorem caught | In a temporary copy of `GRAVCERT.lean`, `Mbh_pos : 0 < Mbh` is flipped to `Mbh_pos : Mbh < 0`; the build exits 1 with an error at the planted premise, while the clean master compiles (exit 0). |
| MUTATE each master claim | 6/6 fail as required: M1 the FRW background negated; M2 `X = 542/100`; M3 the chart at `K+1`; M4 `f(2M) = 1`; M5 the J stress bounded (limit 0); M6 a horizon point other than `2M`. Each failure is a type mismatch at the planted line (imports resolve). |
| Axioms | 34/34 declarations on `[propext, Classical.choice, Quot.sound]` only; 0 `sorryAx`; 0 errors / 0 warnings in the `GRAVCERT.lean` build log. |
| Build from zero oleans | The output directory is emptied; every dependency (FPC1 chain, BHS1 A5/A6) and every GRAVCERT module is rebuilt from source: all exit 0. `GRAVCERT.lean` peak RSS 5,927,780,352 bytes (5.93 GB), under the 12 GB cap. 6/6 mutants fail. K0/K1 62/62 pass. |

Files: `GRAVCERT.lean` (master), `GRAVCERT_Horizon.lean` (chart, S18-chart on `Uall`, H1-H3, H5),
`GRAVCERT_Jstress.lean` (H4), `GRAVCERT_Axioms.lean`, `mutate/GRAVCERT_MUTATE_M1..M6.lean`,
`build_gravecert.sh`, `gravecert_k0.py`, `GRAVCERT_FROZEN_CRITERIA.md`, and the measured outputs
`GRAVCERT_build.out`, `GRAVCERT_axioms.out`, `GRAVCERT_mutate.out`, `GRAVCERT_k0.out`,
`gravecert_k0.json`.

To reproduce from zero:

    cd deepseek_push/AGENTS_2026_12_10/GRAVCERT
    bash build_gravecert.sh <empty out dir>

The script never edits the record: FPC1, BHS1, BHR1, DRV1, ELV1 and `lakefile.toml` are compiled
unedited into the output directory. `LEAN_NUM_THREADS=2`; the lean binary is called directly with
`LEAN_PATH = <out> + lake's path`.

## 7. The honest statement

"Certified from first principles" here means: a closed implication chain from an explicit premise
list, each premise being either

- a classical theorem proved in Lean (the FPC1 A16 chain, ELV1's Einstein form, BHS1 A5/A6's
  covariant equations and matter variations, BHS1 A7's D41, the BHS1 algebra), or
- a named postulate or cited equation: the action (A) and its cited reductions, Einstein's equation
  on FRW (`efe`), the vacuum postulate equivalent to kappa = 1/2, the measured X = 5.41 and L*
  (FITTED), rule 5 / rule 6, and the one cited S18-chart locator (Carroll 4.66),

and never the result itself. The master theorem is conditional: true given the premises. It does
not derive the action, the value of kappa, X or L*, and it does not touch the gate card. The only
statement outside Lean is Carroll (4.66), carried as the field `hilbert`; there is no `axiom`, no
`sorry`, and the axioms are Lean's own three.

The horizon question is settled the only way it can be: the stealth (falling-clock) solution has a
regular chart through the horizon and the interior, and the held clock — the clock the law needs —
provably does not. The published open "a horizon-regular chart, so the result covers the horizon
too" is closed for the solution S18 actually uses, and proved impossible for the held alternative.

Carl's decision (2026-12-11). Information only: adopts nothing, changes no gate word; kappa = 1/2,
5.41 and L* FITTED; footings never pooled.
