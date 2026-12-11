# The gravity certificate's trusted base

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

What a reader has to trust in order to accept the Lean certificate (lane GRAVCERT, theorem `GRAVCERT.gravity_certified`,
with this lane's `GCW1.gravity_certified_nonvacuous`), and what the certificate does not say.

## 1. The statement

For every `P : GravPremises`: `PremiseList P ∧ ClassicalAnchors P ∧ BHChart P ∧ BHObservables P ∧ WeakFieldLaw P ∧
HorizonChart P ∧ Boundary P`. And (GCW1) on each footing such a `P` exists, so the implication is not empty.

## 2. What is trusted

| item | value |
|---|---|
| proof checker | the Lean 4 kernel, toolchain 4.34.0-rc2 |
| library | Mathlib at the revision of the lake manifest (recorded in `gcw1_build.out`) |
| axioms | `propext`, `Classical.choice`, `Quot.sound` only: Lean's standard three. No `sorry`, no declared `axiom`, no `native_decide` |
| premises | the fields of `GravPremises` (section 3); none is a Lean axiom |
| meaning of the definitions | Lean checks proofs, not that a definition is the physics its comment names. The flat-FRW Einstein tensor (`ELV1.FRW.Gup`), the Painleve-Gullstrand metric, `Ein`, and the reduced actions are definitions written by this programme |
| cited steps outside Lean | the reductions of the covariant action (A) to its static, minisuperspace and 1+1 forms (FPC1 A5, A10, A6, A12); Hilbert's variation, Carroll gr-qc/9712019v1 eq. (4.66) |

## 3. Every premise field and its status

| structure | fields | status |
|---|---|---|
| `Core` | `G`, `c`, `H0`, `ΩΛ` and their positivity | MEASURED data |
| `Core` | `X ≥ 0` | initial condition (the cold-dark-energy charge per baryon) |
| `Core` | `Lstar > 0` | FITTED coupling (the screen length) |
| `Core` | `footing` | POSTULATE P7: which vacuum density sets the scale; never pooled |
| `Core` | `a0 > 0`, `μq`, `Fq` with `Fq 0 = 0`, `Fq' s = μq (√s)` | POSTULATE: the static sector is of AQUAL class |
| `Core` | `cap` | POSTULATE: the cap principle `1/g_d = 1/g + 1/a0` |
| `FirstPrinciples` | `X_measured : X = 541/100` | FITTED (read as free) |
| `FirstPrinciples` | `vac` | POSTULATE: the vacuum principle on this footing; equivalent to kappa = 1/2 |
| `StaticPremises` | `ρ` continuous, non-negative, supported at the centre | input and regularity |
| `StaticPremises` | `C`, `Λ` | free constants of the static Lagrangian |
| `StaticPremises` | `dΦ`, `noSlip` | CITED STEP (P12, no slip) |
| `StaticPremises` | `m`, `0 < m < 1` | RULE (the screen key, P14) |
| `StaticPremises` | `clock`, `clock_smooth` | regularity |
| `FullPremises` | `I` open, connected, `0 ∈ I`; `a`, `a'`, `a''`, `ρL`, `ρL'` with their derivative relations, `a > 0`, `a 0 = 1` | regularity of the background |
| `FullPremises` | `B0 > 0`, `nb`, `baryons` | MEASURED content; baryon conservation |
| `FullPremises` | `tau`, `v`, `v'` with their derivative relations; `μc > 0` | the clock on the background and its stiffness |
| `FullPremises` | `clock_eq` | PRINCIPLE: the fields solve the clock's reduced Euler-Lagrange equation on `I` |
| `FullPremises` | `share0` | MEASURED initial condition: the clock's charge today is `X` times the baryons' |
| `FullPremises` | `efe` | PRINCIPLE: the fields solve Einstein's equation on flat FRW, content `ρ_L` + baryons + the clock's charge, the clock's stiff remainder dropped |
| `GravPremises` | `Mbh > 0`, `Lam ≥ 0` | MEASURED (the hole) |
| `GravPremises` | `s ^ 2 = 1` | RULE (the Painleve sign) |
| `GravPremises` | `muK ≥ 0`, `gam` | PRINCIPLE (stiffnesses on the chart) |
| `GravPremises` | `W`, `F`, `dF0` with `W 0 = F 0 = 0`, `W' 0 = 0`, `F' 0 = dF0` | RULE (the law's functions at the stealth point) |
| `GravPremises` | `ELgrav`, `hilbert` | CITED: Carroll (4.66). By GCW1 W4 this premise fixes `ELgrav` to the Einstein expression on the chart and constrains nothing else |

## 4. What Lean derives from them

- `PremiseList`: P1 to P7 restated from the fields.
- `ClassicalAnchors`: FPC1 A16's whole chain (the background on `I`, the clock on it, the static sector with the law for
  every background slot, the one-stiffness seam, the Jeans relation), and the Einstein identity of the chart.
- `WeakFieldLaw`: the action's law on the static carrier: the spherical AQUAL equation, the forced response
  `μ = x/(1+x)`, the cap identities, `F_q = 2 F_j`.
- `BHChart`: the Painleve-Gullstrand Schwarzschild-de Sitter stealth configuration solves every Euler-Lagrange equation
  of (A) on the chart, through the horizon and the interior.
- `BHObservables`: horizon `f(2M) = 0`, the sound horizon and its uniqueness, the photon sphere, the shadow
  `3√3 M`, `r_M² = G M / a0`.
- `HorizonChart`, `Boundary`: the held clock has no regular extension at a horizon and its stress term is unbounded
  there; the held clock with the law on has `mu_K = 0`; the horizon is exactly `r = 2M`.

The black-hole blocks say the theory's equations admit general relativity's black hole with the falling clock. The
horizon, photon sphere and shadow values are general relativity's own; they are not new predictions.

## 5. Consistency (this lane)

`GravPremises` is inhabited on the canonical and on the alt footing (W1), the master's conclusion holds for that model
(W2), the black-hole data are free over every model of the chain (W3), and a model carries the record's law function
`x - log(1 + x)` (W5). The model is FPC1 A16's dust + Lambda background with placeholder numbers (`ρ = m = μ = 1`); it
shows the premise list is consistent, not that it is calibrated.

## 6. What the certificate does not cover

- It does not derive the action, the postulates, kappa = 1/2, 5.41 or L*.
- It does not prove Carroll (4.66) or the action's cited reductions.
- It does not prove existence on R^3 (row S2b), derive the P-sector (S12d) or close the shell row (S14b); the held-clock
  horizon is proved impossible, not covered. These rows stand as the record has them.
- It says nothing about data. The gate card is separate and unchanged: 10 PASS, 4 FAIL (wide binaries G2,
  ultra-diffuse galaxies G10c, group lensing G11a, cluster outer shear G13a), 2 NOT DECIDED, 1 NO-GO.

## 7. To reproduce

    bash closure_2026_12_11/GCW1_gravity_certificate_witness/build_gcw1.sh <empty directory outside the repository>

One lean process at a time; the master module peaks near 5.9 GB; about five minutes.
