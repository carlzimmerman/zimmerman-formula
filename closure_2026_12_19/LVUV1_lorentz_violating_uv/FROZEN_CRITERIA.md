# LVUV1 — does the record's healthy subluminal khronon window (CONE1) meet the known UV-completion bounds for Lorentz-violating theories?

Lane `closure_2026_12_19/LVUV1_lorentz_violating_uv`. Charter written **before** any script, Lean file, number or note of
this lane, and committed alone. Information only; adopts nothing; changes no gate word; **frozen v3s κ = 1/2 FITTED
unchanged; canonical and alt footings computed separately, never pooled; no existing/tracked file edited.**

## Why this lane

- **CNG1 and CNG2.** CNG1 (doi 10.5281/zenodo.25426271) and CNG2 (doi 10.5281/zenodo.25428043) show that every local,
  Lorentz-invariant scalar realisation of the law is superluminal somewhere. Under the Adams et al. (2006) criterion
  (hep-th/0602178), such a theory has no UV completion with an analytic S-matrix.
- **Preferred-frame escape.** Both notes name preferred-frame realisations as an escape. That criterion relies on Lorentz
  invariance, so it does not apply to them.
- **The record's own realisation sits in that escape.** CONE1 (`closure_2026_12_19/CONE1_subluminal_khronon_window`) found
  it has a healthy window with every mode at or below c. That window is the A33-covariant khronon + P family
  T(β > 0, η > 0, γ_F = γ_L, μ_K = 0), candidate β = 1e-3, η = 1.25 γ_L, L★ = 24 pc.
- **Limit (1) of CONE1** leaves the UV question for this family open. LVUV1 asks it.

LVUV1 asks the question in its honest form. It does **not** try to show that the escape is closed (CONE1 is an explicit
counterexample to any class-wide closure). It asks whether the known constraints on UV completion of Lorentz-violating
theories leave any part of the CONE1 window open, and if so which part. It reports an obstruction if it finds one.

## Record checked before freezing

- `covariant_push_2026_10_22/C4_khronon_parent/README.md`: P cannot be integrated out into a local lapse operator in
  the Solar System, (L★/r)² ≈ 2.5e13 at 1 AU. **P is an independent field**, not a Hořava a_i operator.
- `covariant_push_2026_10_22/C5_health/README.md`: β > 0 with the K(Q) dust gives the projectable-Hořava IR band. This is
  why μ_K = 0 in CONE1.
- `covariant_push_2026_10_22/C8_instantaneous/README.md`: C4-literal is khronometric / Hořava-structured. The
  universal-horizon consequence (Blas & Sibiryakov 2011) is cited but not verified there.
- `closure_2026_12_19/CONE1_subluminal_khronon_window/CONE1_RESULT.md`: the window, its front speeds and its group-velocity
  condition η ≥ (32/27) γ_L.
- `closure_2026_12_19/CHER1_gravitational_cherenkov_window/FROZEN_CRITERIA.md` (another session's charter): gravitational
  Cherenkov radiation is **CHER1's question, not LVUV1's**. LVUV1 does not compute it and cites CHER1's result only if it
  has landed.

## Literature read at chartering (titles and journal references checked against the arXiv API, 2026-12-19)

| key | reference |
|---|---|
| GM | Grall & Melville, "Positivity Bounds without Boosts", PRD 105 (2022) L121301, arXiv:2102.05683. Bounds on (derivatives of) the 2→2 amplitude when boosts are broken spontaneously or explicitly, from unitarity, causality and locality. |
| CJS | Creminelli, Janssen & Senatore, "Positivity bounds on effective field theories with spontaneously broken Lorentz invariance", arXiv:2207.14224. Assumes the theory becomes conformal in the UV. |
| BPS | Blas, Pujolàs & Sibiryakov, "A healthy extension of Hořava gravity", PRL 104 (2010) 181302 (arXiv:0909.3525), and "Models of non-relativistic quantum gravity: the good, the bad and the healthy", JHEP 04 (2011) 018 (arXiv:1007.3503). Its IR limit is khronometric scalar-tensor gravity. |
| BBHSS | Barvinsky, Blas, Herrero-Valea, Sibiryakov & Steinwachs, "Renormalization of Hořava Gravity", PRD 93 (2016) 064022, arXiv:1512.02250. Projectable model renormalisable; non-projectable open. |
| CPSUV | Collins, Perez, Sudarsky, Urrutia & Vucetich, "Lorentz invariance and quantum gravity: an additional fine-tuning problem?", PRL 93 (2004) 191301. |
| PS | Pospelov & Shang, "On Lorentz violation in Hořava-Lifshitz type theories", arXiv:1010.5249. Transmission to matter is suppressed by (Λ_HL/M_P)² if the coupling is through higher-dimension operators. |
| DGNR | Dubovsky, Grégoire, Nicolis & Rattazzi, "Null energy condition and superluminal propagation", JHEP 03 (2006) 025. |

## Parts and checks (fixed now)

Units c = ħ = 1 where stated; the record's a₀, L★ and K on each footing separately. Candidate as in CONE1. "Window" means
the CONE1 region on that footing.

### Part H — a Hořava-type UV extension

- **H1 (embedding of the khronon sector).** Write the khronon sector of A33-covariant in BPS variables. The map is
  λ = 1 + β; ξ fixed by the tensor speed; α the coefficient of a_i a^i, with a_i = D_i ln N. Report the map symbolically
  (sympy). PASS iff it is exact, with zero residual. The P sector (P^iD_i ln N − W(u) + (η/2)E_iE^i − (γ_L/2)(D·P)²
  − (γ_F/4)F²) is carried as an extra vector field, not absorbed into α (record, C4).
- **H2 (power counting).** Assign Lifshitz scaling z = 3 in 3+1 dimensions: [t] = −3, [x] = −1. Fix the scaling dimension
  of every field from its own quadratic kinetic terms, and add the z = 3 operators that BPS add to the khronon sector.
  Then give the scaling dimension of every operator in the khronon + P action. Report which operators are relevant,
  marginal or irrelevant, and in particular the status of W(u). W(u) is a non-polynomial function of |P| whose deep
  branch is non-analytic at u = 0.
  - **H2-PASS:** a consistent assignment exists in which no operator of the P sector is irrelevant (power-counting
    renormalisable in the BPS sense). The P sector needs its own z = 3 kinetic terms, which are to be named.
  - **H2-FAIL:** no assignment works. Name the operator that blocks it.
  - **H2-OPEN:** the answer depends on how W is treated, as a potential or as a composite operator. State both.
  Power counting only; renormalisability is not claimed either way.
- **H3 (UV-extended dispersion).** Append the z = 3 terms from H2 with scale Λ_HL, and compute the dispersion of every mode
  on the CONE1 grid backgrounds.
  - **H3a.** For k ≪ Λ_HL, the CONE1 front speeds are reproduced to relative 1e-6.
  - **H3b.** The static (ω = 0) equations, and with them the law, a₀ and κ, change by less than (r Λ_HL)⁻² at galactic and
    Solar System radii. Report the bound.
  - **H3c, information, reported either way.** The high-k behaviour of ω/k. A z = 3 completion has ω ∝ k³, so phase and
    group velocities grow without bound above Λ_HL. CONE1's statement that every mode is at or below c is then an
    effective-theory statement below Λ_HL. Causality rests on the khronon foliation (global time), as in Hořava gravity.
    This is a fact to report, not a fail.
- **H4 (health of the extension).** No ghost and no gradient instability for any k, up to 100 Λ_HL, on the CONE1 grid.
  Use CONE1's Krein-sign and ω² ≥ 0 tests, unedited. PASS iff the extension keeps the CONE1 window healthy for some
  Λ_HL. Report the allowed range of Λ_HL.

### Part P — boost-free positivity

- **P0 (addendum before amplitudes).** Before any amplitude is computed, read GM and CJS in full. Freeze, in an addendum
  `CHARTER_ADDENDUM_A1.md` committed alone:
  - the exact inequality or inequalities that apply;
  - their assumptions (for CJS, conformal UV, which a z = 3 Hořava UV does **not** satisfy);
  - which mode and background they are applied to.
  If no bound applies to this theory, the addendum says so, and Part P is NOT EVALUABLE with the reason stated.
- **P1 (tree amplitude).** Compute the tree-level 2→2 amplitude of the lightest propagating mode on the de Sitter-limit
  (u₀ = 0) background and on one deep-regime background (u₀ = 0.01 a₀). Use the quartic action from A33-covariant
  (sympy), in the kinematics frozen in A1.
- **P2 (the bound).** Evaluate the A1 inequality on the window.
  - **P2-PASS:** a non-empty sub-window satisfies it on both footings.
  - **P2-FAIL:** it excludes the whole window. That is an obstruction.

### Part R — radiative transmission to matter

- **R1.** From PS (and CPSUV), state the estimate for Lorentz violation transmitted to the matter sector, δc_matter, as a
  function of Λ_HL/M_P. For each Lorentz-violating operator of the khronon + P sector that couples to matter, report how
  it enters: directly, or only through M_P-suppressed operators. Matter couples to the metric only in the frozen theory.
- **R2.** Using standard matter-sector bounds on δc (cited, with a value taken from a named review), find the range of
  Λ_HL that keeps δc_matter below them. Intersect it with the H4 range.
  - **R-PASS:** the intersection is non-empty.
  - **R-FAIL:** it is empty. That is an obstruction.

### Part S — string theory (literature only; no claim beyond it)

- **S1.** Report what the literature says about Lorentz violation in string theory: for example, spontaneous breaking
  (Kostelecký & Samuel, PRD 39 (1989) 683), and whether Hořava-type gravity is known to arise from string theory. Read
  each source before citing it.
- **S2.** If no embedding is known, the word for this part is **NOT EVALUABLE**. The lane makes no statement about whether
  string theory can or cannot produce the window.

## Mutations (declared now; each must fail its registered check, exit 1)

- **M1.** Flip the sign of the P kinetic term (η → −η). H4 must fail (ghost), and P2 must fail if Part P is evaluable.
- **M2.** Drop the z = 3 kinetic terms of the P sector (keep only the CONE1 action). H2 must report an irrelevant or
  non-renormalisable P operator, or H4 must fail at k ≫ Λ_HL.
- **M3.** Set the matter coupling of the P sector to unsuppressed (dimension 4, direct). R2 must report an empty
  intersection.

## Lean

Certify the finite statements, with the physics premises as explicit hypotheses and no axiom declarations:
- (a) the scaling-dimension arithmetic of H2;
- (b) for ω² = v²k² + k⁶/Λ⁴, the group velocity exceeds any bound at large k (H3c);
- (c) if the H4 range and the R2 range overlap, the window is non-empty in Λ_HL;
- (d) the P2 inequality's evaluation, if Part P is evaluable.

A false twin must fail to build. Build with the record's relative-path command, so logs carry no home path.

## Verdict words

- **LVUV1-NO-OBSTRUCTION-FOUND**: H1 and H4 pass; H2 PASS or OPEN (stated); R-PASS; P2-PASS or Part P NOT EVALUABLE (stated).
  The window survives every bound that applies; the sub-window and the Λ_HL range are given. This is not a proof of a
  UV completion.
- **LVUV1-OBSTRUCTED**: H2-FAIL, H4 fails for every Λ_HL, R-FAIL, or P2-FAIL. The blocking bound is named. Reported as
  plainly as a pass. It would bear on the frozen theory's relativistic realisation, not on string theory.
- **NOT EVALUABLE**: H1 cannot be completed (the khronon sector does not map onto BPS variables). The reason is stated.

Whatever the word, the lane says nothing for or against string theory beyond S1.
