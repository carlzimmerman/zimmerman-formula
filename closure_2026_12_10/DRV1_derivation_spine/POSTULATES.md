# DRV1 — the postulates of form B, minimised

Lane DRV1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2 and X = 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component.

Each postulate is named in Lean in one of four ways:
- as a field of `DRV1.FormB` (constants and data);
- as a field of `DRV1.StaticSphere` (one static spherical system);
- as a field of `DRV1.Background` (the FRW background);
- as an explicit hypothesis of the theorem that uses it.

The choice of the static Lagrangian is the definition `DRV1.F`. No physics postulate is a Lean `axiom`, so
`#print axioms` lists only Lean's own (`drv1_axioms.out`).

Consistency: three explicit instances satisfy every field.
- `FormB.consistent`: a witness with placeholder numbers.
- `StaticSphere.pointMass`: a point mass whose g is the law. It satisfies the Euler-Lagrange premise, Gauss and
  regularity exactly.
- `Background.exists_bg`: de Sitter.

So the postulate set is not vacuous.

## The irreducible list (16 postulates, 4 data inputs)

After the ELV1 patches (origins 1bdff3083a, 8b769849bc, 0ba55c950a): P2 is a theorem in spherical symmetry and in
3-D on any bounded open region, field nulls included, and would be a postulate only for the whole space with a
condition at infinity; P8 is a theorem on flat FRW from the weaker P8' (no energy exchange of the Lambda sector). In
the spherical / FRW / bounded-region scope the list is therefore 15 postulates (P1, P3-P7, P8', P9-P16) and 4 data
inputs. P14 and P16 are physics not derived by the action (A2: exact Lean structures).

| # | name | plain words | in Lean | status |
|---|---|---|---|---|
| P1 | P-action | The static sector's Lagrangian is AQUAL with F(s) = s - 2 sqrt s + 2 log(1 + sqrt s). It is the same law as QX17B's W in Legendre form. | `DRV1.F` (definition); everything downstream is proved from it | POSTULATE (chosen so that the law comes out; the form of the law is a choice, not derived) |
| P2 | P-EL | The radial field equation is the action's Euler-Lagrange equation in divergence form: d/dr [r^2 mu(g/a0) g] = 4 pi G r^2 rho. | `StaticSphere.EL`; hypothesis `hEL` of `Field.gauss_form` | THEOREM in spherical symmetry (ELV1 `radial_stationary_iff`, `EL_of_stationary`) and in 3-D on any bounded open region, field nulls included (ELV1 A2 `D3.formB_stationaryU_iff`; weak form `D3.formB_weakU_iff` for C^1 potentials; ELV1 patch 3). Not needed as a postulate on any bounded region; it would be needed only for the whole space with a condition at infinity. (A25: THEOREM on the whole space too, in 3-D, for matter bounded, nowhere negative and zero outside some ball, with nothing else pulling from far away: `DRV1.A25.restIsEquation`, `DRV1.A25.oneStateOfRest`.) Proved: the bracket is the g-derivative of P1's density (`Law.flux_from_F`). |
| P3 | P-matter | Matter couples to the metric only. The baryons' Newtonian field obeys Gauss: g_N = G M / r^2 with M' = 4 pi r^2 rho. | `StaticSphere.newton`, `StaticSphere.mass` | POSTULATE (rule 1) |
| P4 | P-regularity | r^2 (mu(g/a0) g - g_N) -> 0 at the centre. | `StaticSphere.reg` | POSTULATE (boundary condition) |
| P5 | P-tie | a0 is kappa times a monomial in (c, G, rho). | `Scale.a0tie`, `FormB.a0` | POSTULATE for the monomial restriction. The exponents (1, 1/2, 1/2) are then PROVED by units (`Scale.dim_unique`). |
| P6 | P-kappa | kappa = 1/2 | `FormB.κ_fitted` | **POSTULATE-FITTED** |
| P7 | P-footing | rho is rho_DE = Omega_L rho_crit (canonical) or rho_crit (alt). | `Footing.canonical` / `.alt` in `FormB.a0` | POSTULATE, one per footing. Never pooled. |
| P8 | P-Lambda | rho_Lambda has zero time derivative. This is the Bianchi identity's content when Lambda couples to no field (AZT1 P2). | hypothesis `hd` of `Scale.rho_const_of_bianchi`, `Scale.a0_const` | THEOREM on flat FRW from P8'. P8' says the Lambda component exchanges no energy with the other sectors: either it is conserved on its own (`ELV1.FRW.lambda_rho_const`), or Einstein's equation holds for the total fluid and the non-Lambda sector is conserved on its own (`ELV1.FRW.lambda_const_of_einstein`). The covariant-divergence calculus is now formalized on FRW (ELV1). In `FormB`, a0 is a coefficient (a real number), which is AZT1 P1. |
| P9 | P-charge | One conserved current (rules 2, 3): n' = -3 (a'/a) n on FRW. | `Background.conserved` | POSTULATE |
| P10 | P-Friedmann | H^2 = (8 pi G / 3)(rho_b + X rho_b + rho_L), with H = a'/a. The clock sector adds no stress on FRW. | `Background.friedmann`, `Background.hubble` | POSTULATE. Supported, not derived: QX17B's FRW stress-zero identity is re-proved as `Cosmo.ac2q_frw_stress_zero`, and L297's Y-gating as `Cosmo.Y_gating`. |
| P11 | P-share | X = 5.41 units of charge per unit of baryons | `FormB.X_fitted` | **POSTULATE-FITTED** (to the CMB) |
| P12 | P-noslip, P-lensing | Phi = Psi (the traceless equation carries no scalar term). Light bends by grad(Phi + Psi) in the weak field. | hypothesis `hT` of `Lensing.*`, `StaticSphere.lensing` | POSTULATE (P-lensing is literature geometric optics, NOT FORMALIZED) |
| P13 | P-aether | The Foster-Jacobson alpha1, alpha2 and Jacobson's c_T^2 = 1/(1 - c13) for Einstein-aether, under the clock's map c1 = K_B, c3 = -K_B, c4 = c14 - K_B. | definitions `Solar.alpha1FJ`, `alpha2FJ`; `Solar.cT_clock` | POSTULATE for c_T^2 = 1/(1 - c13) only (literature, NOT FORMALIZED). alpha1 and alpha2 are DERIVED for the khronon by PNX1 (sympy, moving source, Foster-Jacobson control; K_B drops out); their reduction under the map is PROVED; at form B's own constants they vanish. |
| P14 | P-screen | Newton inside a length L*, the law outside. The covariant key is not defined in the action (MUT2 erratum E2). | `FormB.Lstar`, `Solar.gScreened`; (A2) the structure `P14Screen` (L* > 0; key r < L*, radius form) | **POSTULATE-FITTED, physics not derived by the action** (A2): L* about 25 pc (G1/G6 reading, >= 21.7 / 22.9 pc); 0.06 pc for MUT1's member. Consequences PROVED from the structure: `P14Screen.newton_inside`, `law_outside`, `excess_outside`, `jump` |
| P15 | rule 5 | Counted once: a hot system holds X times the baryons that fell into it. | `Cosmo.counted_once`, `FormB.hot_baryon_fraction` | POSTULATE (a rule, not a solution of the action; FORM6) |
| P16 | rule 6 | The joint: in systems slower than v*(z), the law's halo inside R_3 and the reference layout outside. | `Cosmo.vstar_scaling`; (A2) the structure `P16Joint`: v*(z) = v*(0) H0/H(z); R_3 > 0; a reference shape S (monotone, continuous, S 0 = 0, S R_3 < 1, S -> 1); slow systems (v < v*): M_ph inside R_3, M_ph(R_3) + (X M_b - M_ph(R_3))(S r - S R_3)/(1 - S R_3) outside; fast systems: X M_b S r | **POSTULATE, physics not derived by the action** (A2; FORM6 [Q19]: not constructible in form B's action family); v*(0) and the R_3 fraction FITTED. Consequences PROVED: `P16Joint.join`, `continuous_at_R3`, `monotone_slow`, `total_slow`, `total_fast`, `lensing_inside`, `vstar_falls` |
| data | G, c, H0, Omega_L | measured inputs | `FormB.G`, `.c`, `.H0`, `.ΩΛ` | data, not postulates. PD1's committed footings imply H0 = 67.40 km/s/Mpc and Omega_L = 0.6847 (`drv1_regress.out`). |

The integer k = 3 of rule 6 sits inside P16.

## Dropped: each of these was a premise on the record and is now a theorem

| was | now proved as | from |
|---|---|---|
| the law g^2/(a0 + g) = g_N, i.e. nu(y) = 1/2 + sqrt(1/4 + 1/y) (rule 4's statement; ChainCert's "DECLARED kernel") | `Field.spherical_law`, `Field.spherical_law_rule4`, `StaticSphere.law` | P1-P4 |
| mu(x) = x/(1 + x) | `Law.F_hasDeriv`, `Law.muB_eq_Fprime` | P1 |
| ChainCert's AqualMu fields: x mu(x) positive, strictly increasing, continuous, onto | `Law.xmuB_strictMono`, `Law.xmuB_cont`, `Law.nuB_root` | P1 |
| the deep-MOND limit nu(y) sqrt y -> 1 | `Law.nuB_deep` | P1 |
| the BTFR v^4 -> G M a0 | `Scale.btfr`, `FormB.btfr_limit` | P1-P4, P5 |
| the exponents of the tie | `Scale.dim_unique` | P5 (monomial) + units |
| P2, the Euler-Lagrange equation (spherical; 3-D on boxes, grad phi != 0) | `ELV1.radial_stationary_iff`, `ELV1.EL_of_stationary`, `ELV1.law_of_stationary`, `ELV1.D3.formB_stationary3_iff` (ELV1 library) | P1, P3, P4 |
| P8, rho_Lambda constant (flat FRW) | `ELV1.FRW.lambda_rho_const`, `ELV1.FRW.lambda_const_of_einstein`, `ELV1.FRW.bianchi_frw` (ELV1 library) | P8' |
| a0 constant in time | `Scale.rho_const_of_bianchi`, `Scale.a0_const` | P8 |
| the charge dilutes as cold dust (rule 3) | `Cosmo.conserved_comoving`, `Background.dust` | P9 |
| Omega_m = (1 + X) Omega_b and the expansion rate | `Cosmo.friedmann_share`, `Background.expansion` | P9-P11 |
| phantom mass and density non-negative (spherical) | `Phantom.phantom_point_nonneg`, `Phantom.phantom_density_nonneg`, `StaticSphere.phantom` | P1-P4 |
| alpha1 = -4 c14; alpha2's zero locus; c_T = c | `Solar.alpha1_clock`, `alpha2_clock`, `alpha2_zero_locus`, `cT_clock` | P13 |
| the conformal cancellation (MUT2 erratum E1) | `Lensing.conformal_linear`, `conformal_cancel`, `null_cone_conformal` | algebra only |

## The three constants

| constant | value | word | why |
|---|---|---|---|
| kappa | 1/2 | **POSTULATE-FITTED** | DRV1 proves only that kappa = a0 / (c sqrt(G rho)) (`Scale.kappa_of_a0`). Nothing in the chain fixes its value. ChainCert's C5 shows the four-form closure leaves it free. HFX1, ATT1, CHQ1, TSK1, the horizon routes and the walled SM bridge found no derivation. DRV1 attempted none and ran no null. |
| X | 5.41 | **POSTULATE-FITTED** | It enters only through P10/P15. It is fitted to the CMB (G14 "by construction"). No derivation on record. DRV1 attempted none. |
| L* | about 25 pc (G1/G6); 0.06 pc (MUT1 member) | **POSTULATE-FITTED** | It enters only through P14. HFX1 found the length numerology-level, not forced. MUT1: 0 of 100 regraded members keep their card under a +-10 % change. |

## Addendum A1: hypotheses of the PROVED (PARTIAL) steps (not new postulates of form B)

These enter A1's theorems as hypotheses and are named as each step's residual in `SPINE.md`. None is a field of
`FormB`.

| step | hypothesis | source |
|---|---|---|
| S12d | KM1's static Hamiltonian and trace equations, and KM3's O(m^2/r^2) equations, in their polynomial forms | KM / KM3 sympy expansion of the action (not Lean) |
| S12d | the PPN combinations for Nordtvedt and Mercury | literature (P13-type) |
| S10c-disc | 1-D (slab) and axisymmetric (cylinder) reductions of QUMOND; a subspace K of gradient fields with nu g_N - g orthogonal to it | the QUMOND equations; the Helmholtz split (no Lean) |
| S13d | the linear fluid equations in conformal Newtonian gauge | literature (standard cosmological perturbation theory) |
| S14b | the khronon sector's quadratic action lines (GTL3 / C5); G8b's multi-cell chain | C5's Lagrangian; H2N5's Lean file (cited) |

## Addendum A2: what changed (not new postulates of form B)

- P2: a theorem on any bounded open region, field nulls included (ELV1 patch 3).
- P14 and P16: stated as exact Lean structures (`DRV1.P14Screen`, `DRV1.P16Joint`) and labelled physics not derived
  by the action; every formula-level scorecard consequence is proved from them. The spine is complete relative to
  them in rows S12b and S16.
- Hypotheses of A2's PROVED (PARTIAL) theorems: (S12d) the static, shift-free ADM form N sqrt(gamma)[R3 + alpha_c a^2]
  with dust coupling -rho* N; the Euler-Lagrange expression as the stationarity condition of a radial Lagrangian
  nonlinear in the fields; (S14b) KM1's quadratic matrix as the khronon's quadratic action; (S13d) the
  Ma-Bertschinger hierarchy's form. None adds a physics premise beyond P12, P13.

## Addendum A24: the scope of GRD1's theorems (row S10c-disc; not a postulate of form B)

| step | hypothesis | source |
|---|---|---|
| S10c-disc | matter alike all round the axis and mirrored in the plane, inside a cylinder; density square integrable (with the program's 3 x 3 point cell masses: bounded, and continuous at almost every point) | stated scope of `GRD1.solverGoesToLawL2`, `GRD1.solver_as_run` |
| S10c-disc | fixed outer walls with once continuously differentiable wall values | stated scope |
| S10c-disc | every cell shrinks and neighbouring cells become equal in width | stated scope (`GRD1.Row.Fine`) |

What the program does otherwise is listed in the row (SPINE.md, final table), points 1 to 7. No postulate of form B is added.

## Addendum A25: the scope of row S2b on all of space (not a postulate of form B)

| step | hypothesis | source |
|---|---|---|
| S2b | matter measurable, bounded and zero outside some ball | stated scope of `DRV1.A25.restIsEquation` (`FEX6.Body`) |
| S2b | that matter nowhere negative | stated scope of `DRV1.A25.oneStateOfRest` |
| S2b | nothing else pulls from far away: the field differs from that of a round lump of the same mass by a finite energy | a condition on the state looked for (`DRV1.A25.Alone`); it cannot be dropped (`DRV1.A25.oneWithoutAlone_false`) |

So within this scope P2 is no longer needed as a postulate on the whole space either. P1 is as before: chosen, not derived. No postulate
of form B is added.

## Addendum A26: the scope of what is proved for row S18 (not a postulate of form B; the row stays OPEN)

| step | hypothesis | source |
|---|---|---|
| S18 | the action is action (A), with K not 0 | rule 1: chosen, not derived |
| S18 | W(0) = W'(0) = F(0) = 0, F has a slope at 0, both are continuous near 0 | stated scope (`OPR2.WF`); the law's W and the raw F meet it for every a0 > 0 (`OPR2.law_qualifies`) |
| S18 | smooth and round, the same while the clock runs, a clock of unit rate, P = 0, no multiplier, no matter | stated scope of `DRV1.A26.radiusFree` |
| S18 | light runs on the metric's null lines | P3 |

No postulate of form B is added.

## Addendum A27: the scope of what is proved for row S18 (not a postulate of form B; the row stays OPEN)

A26's table above stands. For what is new:

| step | hypothesis | source |
|---|---|---|
| S18, light | light runs on the metric's null geodesics, to the clock's future | P3 |
| S18, light rays | Lambda = 0, M > 0, the clock on Painleve-Gullstrand time, falling inward | stated scope of `DRV1.A27.fallsIn` and its companions |
| S18, circling light | M > 0, any Lambda, at the radii where f < 1, in the hole's equator | stated scope of `DRV1.A27.circles` |
| S18, clocks | smooth, round, of unit rate, on a connected range of radii, off the axis; P = 0, no multiplier, no matter | stated scope of `DRV1.A27.everyClock` |
| S18, the row's own clock (E = 1) | f below 1 all over the range, or flat space; for M > 0 and Lambda >= 0 always so | `DRV1.A27.pgExactly`, `holeBelowOne` |

No postulate of form B is added.
