# GDK1 — charter addendum A1 (committed alone, before any script, Lean file or number of this lane)

Append-only. It fixes what the charter left to A1. It changes no check threshold or verdict word; where the charter's
text needs a reading it is given here, before any number, and listed under "Readings" at the end. Information only;
frozen v3s κ = 1/2 FITTED; footings never pooled; no gate word moves.

## 1. Literature as read

Read on arXiv's HTML (LaTeXML) pages. Formulas were transcribed from those pages. A LaTeXML conversion can garble a
sign or factor, so every formula used below is also checked by a numerical control (C_U, §3).

- **Moore & Nelson, hep-ph/0106220v2 (JHEP 0109:023): READ.**
  - Eq. (4), graviton emission count from a scalar of 4-momentum P:
    dn/dt = (1/2p) ∫ d³k dk₀/(2π)⁴ · 2π δ[n²k₀² − k²] · 2π δ[(p₀−k₀)² − (p−k)² − m²] · 16πG_N Σ_ε (ε^{μν} P_μ (P−K)_ν)².
    The sum runs over the two TT polarizations.
  - Eq. (5), energy loss: dE/dt ≃ G_N p² ∫₀^{k_max} k dk sin⁴θ.
  - Eq. (6), the final formula, in the limit (1−β) ≪ (n−1) ≪ 1: dE/dt ≃ G_N p⁴ (n−1)²/3.
  - Both delta functions are kept exactly: recoil is in, and k runs to k_max.
  - The paper checks scalars and fermions agree; it does not claim universality for every spin.
  - End of §4: for gravity faster than the particles, Cherenkov is impossible and graviton → 2 photons opens. No rate
    is given.
- **Elliott, Moore & Stoica, hep-ph/0505211v2: READ.**
  - Eqs. (15)–(19) and (24): rates (3/2) G_N ε² p³ (fermion) and (12/5) G_N ε² p³ (gauge boson), each ∝ ε², for
    graviton speed 1 − ε.
  - The ε² is a spin-2 effect (their §3).
  - Their constraints (13) exclude superluminal aether modes as an assumption they call controversial (§6). They give
    no rate for decay of superluminal modes.
- **Babichev, Mukhanov & Vikman, 0708.0561: §1–§5 to eq. (41) READ; §5 end, §6–§8 and the appendices UNREAD.**
  - Eq. (16): stable causality on a single preferred-frame background holds for c_s > 1 with ℒ_X > 0.
  - Boosts beyond v = c²/c_s give an ill-posed Cauchy problem in t′ = const, and are resolved by the choice of slicing
    (eqs. 35–41).
- **Dubovsky, Grégoire, Nicolis & Rattazzi, hep-th/0512260v2: §1–§3.1 READ; §3.2 on UNREAD.**
  - Eqs. (29)–(33): for v² > 1 a boost faster than 1/v makes K < 0, so negative-energy quanta appear in the boosted
    frame.
  - Fig. 3: π → 2g in the rest frame looks like vacuum → π + 2g in the boosted frame.
  - Their criterion: quantize in a frame where the system is manifestly stable, if one exists.
- **Jacobson's Einstein-aether reviews and Blas–Pujolàs–Sibiryakov 2011's cubic structure: UNREAD, used for nothing.**
  BPS is still cited where LVUV1 already cited it.

## 2. Modes and dispersions (frozen sources)

Units: L★ = 24 pc; k means kL★ and ω means ωL★/c.

**EFT, background y = 0 (P̄ = 0, g = 0).** The dispersions are C5's own H1 factors at W1 = 1/2, W2 = 0, μ_K = 0, ξ = 1:

- tensor T: ω² = k²;
- vector V (two polarizations): η ω² = 1 + γ_F k²;
- scalar S: ω² (η k² + (2+3β)/β) = γ_L k⁴.

The script re-derives these by factorizing det M of C5's Mloc at these values, and requires the residual to be 0
(control C_D). Inverses: the closed forms for V and S; the positive root of the quadratic in k² for S.

**EFT, backgrounds y ∈ {1, 999, 1e8}, both footings.**
- These backgrounds are anisotropic, and SPC1 showed their fronts reach the closed forms (v_V² = γ_F/η,
  v_S² = γ_L Δ/η, Δ = 1 + 4ηP̄²) to < 1e-15 by kL★ ≥ 1e18.
- They enter route U through the **linear surrogate**: ω = v k with v the closed-form front speed of that footing and y,
  over the whole k grid.
- At y = 0 the script also evaluates the surrogate and reports surrogate/exact rate ratios (information). The surrogate
  is expected to bound the exact rate from above, since the closed-form front is the largest group velocity of the
  y = 0 dispersions at high k; the ratios show whether it does.

**z = 3 completion, y = 0, Λ_HL ∈ {5.11e-3, 1, 2.6} eV.**
- Dispersions: factors of det(Mloc + dM) at the y = 0 values, where dM is LVUV1's UV block (its four operators, BPS
  sign), and k ≥ 0.
- Modes: T, V, S, and the heavy lapse mode H.
- Control C_D3: the Λ → ∞ limit of each factor equals the EFT factor.
- Roots in ω² are found numerically (mpmath findroot on the factor, from the EFT root and the k³/Λ² scaling as
  starting points; dps 60). The inverses k(ω) come from monotone bisection in log k; a mode that is not monotone on a
  needed range is reported, and those cells are NOT EVALUABLE.

## 3. Route U: the frozen formula

This is Moore & Nelson's eq. (4) with three changes:
1. The emitter's 1/(2p₀) becomes 1/(2ω_X(k)).
2. Each external leg has its own dispersion and on-shell factor: emitter X(k) → Y(k′) + T(q).
3. The vertex ε^{μν}P_μ(P−K)_ν becomes V_XY · ε^{ij} k_i k_j.

ε^{ij} k′_j = ε^{ij} k_j because ε is TT with respect to q, and k′ = k − q. Σ_pol (ε^{ij}k_ik_j)² = k⁴ sin⁴θ, the
normalization that turns eq. (4) into eq. (5). Integrating the angle against the energy delta gives:

  dN/dt = (G k³/ω_X(k)) ∫ dq · V² · sin⁴θ · (q/ω_T(q)) · k′/(ω_Y′(k′) ω_Y(k′)),
  dE/dt = the same integrand × ω_T(q),

where:
- ω_Y(k′) = ω_X(k) − ω_T(q), and k′ is its inverse;
- cos θ = (k² + q² − k′²)/(2kq);
- the integrand is zero where |cos θ| > 1 or ω_X(k) − ω_T(q) is below ω_Y's minimum;
- ω_Y′ = dω_Y/dk at k′.

Rules for this formula:
- **Vertex.** Minimal coupling of a dispersion ω² = F(g^{ij}k_ik_j) to the spatial metric:
  V_XY = δ_XY · ½[F_X′(k²) + F_X′(k′²)], with F′ = dω²/d(k²) (= 1 for a luminal or relativistic massive particle).
  Route U has no off-diagonal species vertex: V_XY = 0 for X ≠ Y, so channel (c) is route C's alone.
- **Crossing for channel (e)**, T(q) → Y(k₁) + Y(k₂): same vertex, with the integration over k₁ at fixed q and
  1/(2ω_T(q)) in front, done by the same code with the legs relabelled.
- **Units.** G = l_pl²/L★², with l_pl = 1.616255e-35 m and L★ = 24 pc = 7.4062e17 m (PC as in C5), so
  G = 4.762e-106 in L★ units. M_pl = 1.22091e28 eV (G = 1/M_pl²); k_L(E) = E L★/(ħc), ħc = 1.973269804e-7 eV m.
- **Graded quantity.** Γ/ω, with Γ = max(dN/dt, (dE/dt)/ω_X(k)): the larger of the count rate and the fractional
  energy-loss rate. The largest value and its (mode, channel, k, η, y, Λ) are reported.
- **Quadrature.** mpmath quad on the open q-set. The set's endpoints come from bisection on the kinematic conditions,
  after a log-spaced scan of 400 q values in (0, q_cap] (q_cap = the largest q with ω_T(q) ≤ ω_X(k)). Sub-intervals
  meet at every sign change found. dps 60.
- **Control C_U (must pass before any rate is used).** Emitter ω = k (with F′ = 1), graviton ω_T = q/n, n − 1 = 1e-3,
  p = 1: the code's dE/dt must equal Moore & Nelson's eq. (6), p⁴(n−1)²/3 × G, within 1% (their eq. 6 is itself
  leading order in n − 1). A second point at n − 1 = 1e-4 is reported.

## 4. Route C: file layout, control, budget

- **New file** `gdk1_cubic.py`. It builds C5's action as written in `build_local()`, with these changes and no others:
  - Every field depends on (t, x, y, z).
  - `trunc` keeps eps⁰..³.
  - hinv = I − s + s² − s³.
  - √h is the eps-series of √det(I + s) to order 3.
  - The flat values are substituted at the start: P0 = 0, g = 0 (so N̄ = 1), μ_K = 0, ξ = 1, W1 = 1/2, W2 = 0, with
    β, η, γ_L, γ_F kept as symbols.
  - The spatial matrix s is C5's (2ζ δ_ij plus h₊, h× in the x–y block).
- **Plane waves.** The graviton always runs along z, so its TT polarizations are C5's h₊, h×. The emitter and product
  legs run in the x–z plane at angles from z.
- **Leg polarizations.** Null vectors of C5's numeric Mloc at the flat values, along z, Krein-normalized so that
  e†(∂M/∂ω)e = 2ω (canonical, relativistic normalization). They are rotated to the leg's direction: (N_i) and (p_i) as
  3-vectors, n and ζ as scalars, h₊ and h× unchanged.
  - V: polarizations in-plane (R x̂) and out-of-plane (ŷ); initial averaged, final summed.
  - T: both polarizations summed.
- **Amplitude.** For each cubic monomial c · D₁f_a · D₂f_b · D₃f_c, sum c over the 6 assignments of the legs
  (X incoming: e e^{i(k·x−ωt)}; Y and T outgoing: conjugated). This is the Feynman vertex: a canonical λφ³ gives 3!λ.
- **Rate.** dN/dt = ∫ dq · q k′ Σ|M|² / (16π ω_X ω_T ω_Y(k′) ω_Y′(k′) k), in code units, on route U's open q-set. This
  equals route U when Σ|M|² = 16πG V² k⁴ sin⁴θ.
- **Physical scaling.** C5's Lagrangian is (1/K) × the code Lagrangian with K = 4πG ("All P-sector terms carry an
  overall 1/K", C5 docstring). So |M|²_phys = 4πG |M|²_code, with G in L★ units as in §3.
- **Control C0 (must pass before any amplitude is used).** The eps² part of the new expansion, with fields restricted to
  (t, z) and passed through C5's own `quad_matrix` (frozen {x, y, z → 0}), equals C5's Mloc at the flat values, entry by
  entry (difference expands to 0).
- **Scope.** Flat y = 0 EFT only. Route C has no UV operators.
- **G3 points.** kL★ ∈ {1e3, 1e4, 1e5} for channels (a) and (b) at the candidate η = 0.99 γ_L, plus η = 0.5 γ_L as
  information. Channel (c) at the same k: route U is 0 there, so G3 for (c) is "route C only" and reported.
- **Internal channels (d) and channel (e) in the EFT** get their rates from route C, at the k grid points where G1 finds
  them open, thinned to at most 12 points per channel and η, log-spaced.
- **Budget.** The symbolic stage (building L3 and collecting its monomials) stops at 8 CPU-hours (`resource` CPU
  time). If it is not done by then, route C is NOT EVALUABLE with that reason.
- **Precision.** Amplitudes are evaluated in mpmath at dps 50. One point per channel is repeated at dps 100, and the
  relative change must be < 1e-10 (information; reported).

## 5. Grids and lists

- **η/γ_L:** 0.99 (candidate), 0.9, 0.5, 0.25, 0.1. β = 1e-3, γ_F = γ_L = 1/2, μ_K = 0.
- **Backgrounds:** y = 0 (exact dispersions, footing-independent; reported once and stated so); y ∈ {1, 999, 1e8} on
  each footing through the linear surrogate (§2).
- **EFT k grid:** log-spaced, 4 per decade, from 2.4e-9 to k_L(1e20 eV) = 3.753e44, endpoint included. Channels
  (a)–(e) are on this grid.
- **z = 3 k grid:** log-spaced, 4 per decade, from 2.4e-9 to k(M_pl) = M_pl L★/(ħc) = 4.583e52, endpoint included, at
  each Λ_HL.
- **G1 open test.** max over the q scan of [ω_X(k) − ω_T(q) − ω_Y(|k − q|)] ≥ 0 and q-set non-empty. Open k-ranges
  are reported as intervals of grid points.
- **Information rows (not graded),** in the z = 3 completion only: T → T + T, T → T + Y, and H → anything. They are
  rates by route U where a graviton leg exists.
  - Exception: H's channels are graded in G2. The charter's G1(d) covers "the other internal 1 → 2 channels", and A1
    reads the heavy mode of the completion as one of the new modes.
- **Lifetimes (information):** at kL★ = 1, 1e6 and 1e20 for each open channel.

## 6. G4 and G5 specifics

- **G4(i).** G1(e)'s rows. Where (e) is open (a subluminal stretch of S at low k, or the z = 3 regime), the lane says
  so; the Lean theorem covers only modes at or above c.
- **G4(ii).** Restates SPC1's S3 (spc1_results.json).
- **G4(iii).** C5's `modes()` at the flat values, for each window η, on SPC1's 23-k grid: every root real with Krein
  > 0. Also restates SPC1 S1 (168 points × 23 k, 0 unhealthy). M3 multiplies the vector roots' Krein values by −1
  inside this routine.
- **G4(iv),** argued:
  - The record's setting has one background frame for the new modes, the khronon foliation, which is a global time
    function (BMV eq. 16).
  - The CMB frame and matter flows are states of matter, not background fields entering the new modes' dispersion.
  - For a boost w, the D-G-N-R condition for negative energy is w > 1/v. The script reports 1/v for each window η and
    PFT1's bound on the CMB–khronon relative speed.
  - Matter moving faster than 1/v relative to the khronon (cosmic rays) is channel (f), Cherenkov in the khronon frame,
    as D-G-N-R's own reading says. It is closed (SPC1).
  - G4(iv) names a frame as harmful only if a background field other than the khronon defines a second light cone for
    the new modes. None is in C5's action, and the script asserts that the action's only preferred vector is the
    khronon's (no other background vector in Mloc's free symbols).
- **G5.**
  - Source: PFT1's double-pulsar ratio 7.5e-14 of the quadrupole power.
  - The quadrupole power itself (Weisberg-type formula with PSR J0737−3039A/B elements as PFT1 used) is read from PFT1's
    json if present, otherwise reported as NOT EVALUABLE.
  - The fraction of energy that reaches gravitons within the Hubble time is min(1, Γ t_H) at the pulsar's emitted k.
  - The stochastic-background sensitivity was not read, so it is UNREAD and only the drained power is reported.

## 7. Rebinding (no record file edited)

- **C5:** exec of `c5_health.py` cut at its "H4" marker, OUT and JSON to devnull, C5_MUTATE unset (as LVUV1). Names
  used: Mloc, quad_matrix, modes, bg, w, k, NAMES, PN, FM, summarize. dps 120 for `modes()` (its native setting).
- **LVUV1:** exec of the slice of `lvuv1_uv.py` from its "H3/H4: UV-extended quadratic matrix" banner to the line
  before `def mats_uv`, in a namespace holding C5's names (sp, t_, z_, NAMES, quad_matrix, k) and MUT = None. Names
  used: dM, Lam, gL_s, gF_s.
- **SPC1 and PFT1:** read from their committed json files only. No code of theirs is run.

## 8. Lean

`GravitonDecay.lean`, on a real normed space, with hypotheses explicit:

- (a) ‖k₁ + k₂‖ ≤ v₁‖k₁‖ + v₂‖k₂‖ for v₁, v₂ ≥ 1; strict if v₁ > 1 and k₁ ≠ 0.
- (b) In ℝ², for v > 1 there is q ≠ 0 with v‖k‖ = v‖k − q‖ + ‖q‖ (witness |q| = 1, k = (1, 0)).
- (c) For 0 ≤ v < 1, v‖k‖ = v‖k − q‖ + ‖q‖ forces q = 0. This is the reading of "v ≤ 1": at v = 1 exactly,
  collinear emission of a luminal quantum by a luminal one solves the equation, so the statement is made for v < 1, and
  the v = 1 collinear edge is the charter's own exception in (a).
- (d) For k, v > 0 and A ≥ 0: A k³/(v k) < ε ↔ A k² < ε v.

The false twin `GravitonDecay_MUTATE.lean` has three false claims, exactly three errors, exit 1.

## Readings (all made before any number)

1. G2 "every mode" covers T, V, S (EFT) and T, V, S, H (z = 3). A cell gets the route U rate where a graviton leg
   exists and the route C rate where route C exists (flat EFT). A cell with neither (internal channels in the z = 3
   completion) is NOT EVALUABLE.
   - G2 is graded on the evaluable cells.
   - A word reached with NOT EVALUABLE cells names them.
   - If any graded cell fails, the word is DECAY-HARMFUL whatever the unevaluable cells hold.
2. Route U's validity is judged by its own output: Γ/ω ≪ 1 is a self-consistent perturbative result. No cell is
   excluded for ħω > M_pl c², because in the z = 3 regime the expansion parameter is not E/M_pl. Where ħω > M_pl c², the
   cell is marked so in the output.
3. Footings: at y = 0 the dispersions do not contain a0, so one computation serves both footings, and the script says so.
   y ≠ 0 rows are per footing.
4. Lean (c) is stated for v < 1 (§8).
