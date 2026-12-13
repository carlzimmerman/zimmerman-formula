# SYNTHESIS — the derivation chain, L1 to L8

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_SYNTHESIS`. qwen_4_push wave 2026-12-12.
Criteria `FROZEN_CRITERIA.md` (commit `9a444b4ca2`, alone first). Information only: adopts nothing,
changes no gate word. kappa = 1/2, the share 5.41 and L* FITTED. Footings never pooled.

**WORD: SYNTHESIZED (9 breaks)** — 8 BROKEN, 1 POSTULATE. The word is computed from the break
register by `scripts/qw8syn_assemble.py` and re-derived independently by `scripts/qw8syn_check.py`
(`QW8SYN CHECK OK`). Every number below is printed by a committed script of this lane (check id in
brackets) or read from a committed record file named inline.

The chain, in one page:

    L1 action + EL            DERIVED   S1 S2 S3        one break: K1
    L2 carrier equation       DERIVED   S4 S5 S6        one break: K2
    L3 the law                DERIVED   S7 S8 S9 S9b    one break: K4
    L4 a0                     POSTULATE S10 S11 S12     one break: K3
    L5 EFE tensor             DERIVED   S13a S13b (+S13c FAIL)  one break: K5
    L6 empirical map          BROKEN    S14a S14b S14c  three breaks: K6 K7 K8
    L7 certificate            DERIVED   S15 S15b        one break: K9
    L8 the open breaks        REGISTER  —               9 confirmed of 10 candidates

---

## L1 — the action and its Euler-Lagrange equation

**Statement.** The record's action (`astra_63_push/THEORY.md`, read in QW5_ACTION_TERM with the
disclosed attractive-potential reading) is

    S = ∫ dτ { F[C,Q] + ∫₀^Λ dλ [ Ẋ²/2 + (1+λ)/X ] }
    F[C,Q] = ∫ dx [ C_x²/(2η²x²) + x² W(p) ],   p = (Q−C)/x²,   |p| < 1
    W(p) = −|p| − log(1−|p|)

and its C-slot Euler-Lagrange equation is

    (C_x/(η²x²))_x = −W′(p)      ⟺      C_xx − 2C_x/x = −η²(Q−C)/(1−|p|)

with the Q-slot force `∂L/∂Q = +W′(p)`.

**Symbolic derivation.** `W′ = p/(1−|p|)` and `W″ = 1/(1−|p|)²` exactly, on both branches
(`p > 0`: `W = −p − log(1−p)`; `p < 0`: `W = p − log(1+p)`) [S1, four literal zeros]. The EL of
`F[C,Q]` at fixed Q, computed from the Lagrangian with the chain rule, equals
`C_ss/(η²u²) − 2C_s/(η²u³) + (Q−C)/(u²(1−|p|))` exactly, so EL = 0 is the stated equation
[S2, literal zero on both branches]. The Q-slot identity `W′(p) = a_c/a0 + T/u²` with
`T = 1 + Q` reproduces the record's six-cell table from its own printed columns
`(u*, C(u*), Q(u*))`: worst relative deviation **3.44e-4** against the 5e-4 line set by the
4-significant-digit `p` column [S3, 6/6 cells].

**Provenance.** `astra_63_push/THEORY.md` @ `fbb4b0d5be`; `QW5_ACTION_TERM/REPORT.md` @
`a889e7715b` (the action, the five charge channels, the D1 sign reading);
`QW5_J_FORM/REPORT.md` @ `84104fe09a` (the exact symbol and the reduced symmetriser);
`QW7D_K12_QSLOT/REPORT.md` @ `a9445dce7a` (the six-cell `a_c/a0` table).

**Check numbers.** S1, S2, S3. **Status: DERIVED.** **Break: K1** — the Q-slot is one-sided and the
balance is unsatisfiable on the record's class (named in L8).

## L2 — the carrier field equation

**Statement.** At fixed `Q`, the carrier solves (N5)

    C_ss/(η²s²) − 2C_s/(η²s³) = −W′(p)

whose exact flux is `F_s = −(1/s²)∫₀^s s′² W′(p) ds′`; the carrier-first inverse
`u²p/(1−|p|) = B` gives `p = B/(u²+|B|)` and makes the residual an identity; `F[C,Q]` is strictly
convex in C at fixed Q (at most one carrier).

**Symbolic derivation.** The inverse holds on both branches [S4, two literal zeros]; for arbitrary
`C(u)` with `B := −(C_uu − 2C_u/u)/η²`, `p := B/(u²+|B|)` and `Q := C + u²p`, the residual
`R4 = (C_uu − 2C_u/u) + η²(Q−C)/(1−|p|)` is **identically zero** [S4]. The second variation is
`∫[k_u²/(η²u²) + W″k²/u²]du` with `W″ = 1/(1−|p|)² ≥ 1` [S5], so the quadratic form is positive
definite and the stationary carrier is unique (the record's Galerkin gap `λ₁ = 1.000040`, six cells);
`QW5CarrierStationary.second_variation_pos` is the Lean form. The 3D statement is also exact: the
volumetric lift `(1/s²)(s²·C_s/(η²s²))_s = C_ss/(η²s²)`, and the deficit to (N5) is
**`−2C_s/(η²s³)`** for every non-constant carrier; the exact flux above satisfies (N5) identically
[S6, 3/3].

**Provenance.** `QW5_CARRIER_STATIONARY/REPORT.md` @ `29de2a82b8` (V1-V8, the six members, the
residual ladder `8.168e-05 → 1.579e-10`); `QW5_J_DERIVE/REPORT.md` @ `07271facb6` (the junction
reduction, `det B ≠ 0`); `QW7D_G16_SHAPE/REPORT.md` @ `d53cca508a` (U1 convexity, U3 the volumetric
lift).

**Check numbers.** S4, S5, S6. **Status: DERIVED** (1D, scope: fixed Q, the record's Dirichlet
class, one member per cell). **Break: K2** — no local 3D carrier equation exists: the exact flux is a
non-local radial integral and the off-plane continuation is a choice (G16 OPEN).

## L3 — the law

**Statement.** The rest state of the frozen S2 action,

    K W_rem′(u) = u²/(a0 − n u)   ⟹   u² + n ḡ u = a0 ḡ,   g = ḡ + u

gives `g² = ḡ² + a0ḡ + (2−n) ḡ u`. At **n = 1** this is the canonical Form B law

    ḡ = g²/(g + a0)      ⟺      g² = ḡ(g + a0)

and at **n = 2** the quadratic a0-line `g² − ḡ² = a0 ḡ` — a different theory (tether capacity
halved: `Σ_max` 106.9 vs 213.8 M⊙/pc²).

**Symbolic derivation.** All three forms are exact identities, and the n = 2 root of its own
rest-state polynomial does **not** satisfy the n = 1 law (at `ḡ = a0 = 1` the defect is
`1 − √2 = −0.414214`) [S7]. PAPER49's anchors fall out: `ν(ḡ = 1e-4 a0) = 100.50125` and
`Σ_max = a0/(πG) = 213.75 / 106.88 M⊙/pc²` at AG4's own register `9.3619e-11` [S8]. The record
carries **three distinct laws**, and they are three different numbers at `ḡ = a0`:

| law | `g_obs/a0` at `ḡ = a0` | where it is used |
|---|---|---|
| Form B (n = 1), `ν₁ = (1+√(1+4/y))/2` | **1.618034** | AG4's certified rest state; the SPARC/SLACS fit (S9: `0.5ḡ + √(0.25ḡ²+a0ḡ)` **is** Form B) |
| n = 2 quadratic line, `ν₂ = √(1+1/y)` | **1.414214** | the record's standing law string `g_obs²−g_bar² = a0 g_bar`; the dS-Unruh balance (L4) |
| the balance, `ν_bal = (√(1+4y²)−1)/(2y)` | **0.618034** | the dS-Unruh balance read with its input in the `g_obs` slot (L4) |

[S9, three values to 1e-6, plus the Form-B identity of the fit formula as a literal zero.] The a2
bracket then separates them: `a2_IL(n) = (n²−5n+5)/4`, so `a2(1) = +1/4` and `a2(2) = −1/4 < 0`, with
the bracket `n < (5−√5)/2 = 1.381966` [S9b].

**Provenance.** `argon_push/AG4_law_from_action/README.md` and `ag4_derive.out` @ `f111b2d8d6`
(the jet EL, `G2b` the canonical identity, `G3a` n=2, `G3b` the general capacity identity, `G3c/G3d`
the capacities, Lean T1-T9b 12/12); `QW8_LAMBDA_A0/REPORT.md` @ `233d8e5932` (B1/B6, the a2
bracket); `QW7_RAR_EVIDENCE/REPORT.md` @ `2824c23764` (the fit formula in use).

**Check numbers.** S7, S8, S9, S9b. **Status: DERIVED** (in each action separately).
**Break: K4** — the law-form fork: the certified rest state is n = 1, the standing law and the only
single-scale coefficient mechanism are n = 2, and the a2 test excludes n = 2. One name, two laws.

## L4 — a0: the scaling and the coefficient

**Statement.** `a0 = κ c √(G ρ_Λ)`. The **scaling** is a dimensional theorem; the **coefficient** is
an inserted number.

**Symbolic derivation.** The exponent matrix of `{G, ρ_Λ, c, a0}` in (m, kg, s) has a
one-dimensional nullspace, generator proportional to `(1/2, 1/2, 1, −1)` [S10, dim 1, `Mv = 0`].
`κ = q Z/2` with `Z = 2√(8π/3) = 5.788810036466141` [S11, exact]. The five-construction census is

| construction | q | κ |
|---|---|---|
| energy matching in the 8π convention | 1 | 2.894405018 |
| `a0 = c√(Gρ)` | 1 | 2.894405018 |
| Unruh–DeWitt alone (`a0 = cH`) | 1 | 2.894405018 |
| **dS–Unruh balance (`a0 = 2cH`)** | **2** | **5.788810036** |
| reduced GH (`a0 = cH/(2π)`) | 1/(2π) | 0.460658866 |

count of entries equal to 1/2: **0**; closest entry **7.868 %** away; the `q` that 1/2 requires is
`1/Z = 0.172747074736`, which no construction supplies [S11]. The balance itself is exact:
`g_eff = √(g²+c²H²) − cH = g²/(2cH) + O(g⁴)`, so matching `μ → g/a0` fixes `q = 2` exactly, and then
`g_obs² − g_bar² = a0 g_bar` holds as a literal identity with `(g_obs, g_bar) = (g, g_eff)`, and
`μ_du` is identically Milgrom's `μ_hat` and, in the parametrisation sense of A2.n2_member, the n = 2
capacity member [S12, six literal zeros].

**Provenance.** `QW8_LAMBDA_A0/REPORT.md` @ `233d8e5932` (A1-A5, the census, A4's guards);
`deepseek_push/GF1_germ_flip/README.md` @ `f99dadac6a` (`κ = 1/n`, the 32π² content is the integer
n = 2, V4 OPEN); `deepseek_push/GF2_closure_half/README.md` @ `5b173a046b` (`σ² = C/2`, the SIS
closure coefficient, derived in scope); `FINAL_CLOSURE_2026_12_12.md` @ `92388c6995` (§29's negative).

**Check numbers.** S10, S11, S12. **Status: POSTULATE** — scaling DERIVED [S10]; coefficient
POSTULATE, with the record's own negative recorded. **Break: K3** — kappa = 1/2 is not derivable from
the horizon action: the balance gives `q = 2` and `κ = Z = 5.788810036`; 1/2's only home is GF2's SIS
closure plus GF1's one-integer bridge, which is OPEN (`n = 2` underived).

## L5 — the lensing / EFE saturated tensor

**Statement.** For the record's kernel `μ = x/(1+x)`, the saturated linear-response operator is

    A_ij = ∂(μ g_i)/∂g_j = μ_e ( δ_ij + L0 ĝ_i ĝ_j ),    L0 := d ln μ / d ln x = 1/(1+x_e)

with the record's eigenvalues

    B_par = ν_e = 1/μ(x_e),     B_perp = ν_e/√(1+L0)

and the composition `R_avg = (5/9)R(39.23°) + (4/9)R(90°)`, `γ_v = √(1+R_avg)`.

**Symbolic derivation.** `L0 = 1/(1+x)` exactly, and the operator identity is an exact matrix zero
[S13a]. The four tensor entries reproduce from the record's own `x_e`:

| | `x_e` | `ν_e` | `L0` | `B_par` | `B_perp` |
|---|---|---|---|---|---|
| canonical | 1.900000 | 1.526316 | 0.344828 | 1.526316 | 1.316167 |
| alt | 1.572185 | 1.636057 | 0.388775 | 1.636057 | 1.388298 (printed 1.388296) |

[S13b, printed precision 1e-5] — and V3 of QW7D_EFE_BINARY validates both entries against the full
nonlinear AQUAL PDE at 0.62 %/0.46 % (canonical) and 0.80 %/0.49 % (alt). **The composite does not
reproduce.** None of six compositions of the record's own eigenvalues gives the report's
`γ_v = 1.174696 / 1.209105`; the closest is 2.7e-3 / 3.7e-3 away, and the pair is consistent only
with a single angular weight `w ≈ 0.535-0.546` that is neither `cos²(39.23°) = 0.600` nor
`sin² = 0.400`. The lane's own committed script prints `gamma_v_inf = 0.00000` and word `MIXED`
(`qw7d_efe_binary.out` L122/L132): the number lives only in the report's table [S13c, **FAIL**].

**Provenance.** `QW7D_EFE_BINARY/REPORT.md` and `qw7d_efe_binary.out` @ `1c6365a08e` (V3, V4, the
two tables, the deep-asymptote paragraph).

**Check numbers.** S13a, S13b, S13c (FAIL). **Status: DERIVED** (scope: the operator and the two
eigenvalues, V3-validated; the composite is not). **Break: K5** — the wide-binary window is not
converged (V4 fails at 17.2 %/16.9 % against a 1 % line) and the composite `γ_v` is report-only.

## L6 — the empirical map

**Statement.** Five arms: RAR/SPARC, SLACS, clusters, the MW, and the footing bookkeeping
(canonical `9.3603e-11`, alt `1.1312e-10`, never pooled).

**Derivation / reproduction.**

- **SPARC, rerun.** 175 rotmod files, 3391 rows, the record's own QX8 convention (one `U_d` per
  galaxy on 0.30-1.20, `U_b = 1.4U_d`, weights `1/(eV/Vobs)²`, pooled weighted rms), reimplemented in
  this lane. `S(canonical) = 0.0540875198` against the record's `0.05408747413646312` (diff
  **+4.6e-8**); `S(alt) = 0.0537179494` against `0.05371797229149055` (diff **−2.3e-8**); the grid
  minimum is `a0* = 1.0475e-10`, `Smin = 0.053464`, exactly the record's addendum. The fit formula is
  Form B [S9, S14a].
- **SLACS.** The identity `60.5 % = 1 − (1−0.310)/1.75` holds to **7.1e-4** — the datum is one
  target, not three. The direct map `f_DM(<R_E) = 1.096 % / 1.142 %` sits **55.2x / 27.1x** below
  the datum `60.5 %/31.0 %`; the best extended-baryon ceiling is `19.932 %/22.365 %` Salpeter and
  `27.606 %/30.478 %` Chabrier; the G10c Salpeter ceiling `30.214 %/30.559 %` sits **0.79/0.44
  points** below the 31.0 % line (target/ceiling `1.0260/1.0144`) — a knife-edge, not excluded
  [S14b].
- **Clusters.** `G13a Z = 4.408/4.407` against the 2.0 line = **2.204x**; the U-shape needs
  `alpha_req = 0.75/0.60` against `alpha_hold = 0.15/0.30`; Action B's Landau split, STV1, RCM1 and
  the isothermal minority fluid all fail on their own numbers [S14c, and the lanes cited in L8].
- **MW.** `K_z(R0, 1.1 kpc) = 86.75/90.18` against `66.4 ± 2.2` = **9.25/10.81 errors** on every
  fluid; the carrier that fixes `K_z` (`68.68/69.63`, 1.04/1.47 errors) drags `V_c(R0)` to
  `196.5/199.1` against `217.6-234.7` and breaks G12; the record's own `F[C,Q]` is inadmissible on
  the MW (`|p| ≥ 1` inside 2.267 kpc, max 12.7) [S14c].

**Provenance.** `QW7_RAR_EVIDENCE/REPORT.md` and `ADDENDUM_ARM_B.md` @ `2824c23764`;
`QW6_SLACS_SERSIC_IMF/REPORT.md` @ `d58edb4018`; `QW7_G10C_IMF_CEILING/REPORT.md` @ `f67404c5e3`;
`QW5_LENS_Q2/REPORT.md` @ `254b868860`; `QW5_CLUSTER_U_DYN/REPORT.md` @ `2589cd6c97`;
`QW6_CLUSTER_FILAMENT_WHIM/REPORT.md` @ `df7c2ea01c`; `QW7_TWOFLUID_BOGOLIUBOV/REPORT.md` @
`329390364f`; `QW7_HYDROSTATIC_FLUID/REPORT.md` @ `1f658eaef7`; `QW6_G16_AXI2D/REPORT.md` @
`49108971f7`.

**Check numbers.** S14a, S14b, S14c. **Status: BROKEN.** RAR/lensing pass; the mass-deficit rows
(clusters, groups, SLACS, the MW) fail with no in-model cure. **Breaks: K6, K7, K8.**

## L7 — the certificate

**Statement.** `TheoryOfGravity.certified` (`QW6_MASTER_CERT/MasterGravityCert.lean`) is a
conjunction of **25** component theorems under **9** printed premises
(`Lam kappa share`; `hLam`, `hkappa : κ = 1/2`, `hshare : share = 5.41`; `hC1Slice`, `hSymmetriser`,
`hStationary`), 0 sorry, axioms exactly `[propext, Classical.choice, Quot.sound]`. K12 discharges
`SymmetriserExists` at the record's own magnitudes: `k1Rec = 1`, `k2Rec = 1/8`,
`Hrec = diag(1, 8) ≠ 1`, `Hrec·Grec = −1` — so the master can go **9 → 8** premises when wired.

**Derivation.** Parsed from the committed Lean text: 25/25 numbered conjuncts, 9/9 premises, and the
three K12 values present as theorems [S15]. The premise `hStationary` has **no witness in the
record's class**: enforcing the Q-slot (`W′ = 0`, i.e. `p = 0`) in `MemberBalance`
`1 + C = u²p|p|/(1−|p|)` forces `C = −1`, `T = 1+Q = 0` — the void — identically [S15b]. QW7D_K12_QSLOT
measures the record's member failing the balance by `35.699` to `119.925` (about `1.2e11` times the
1e-9 line) and finds the only global solution to be that void.

**Provenance.** `QW6_MASTER_CERT/MasterGravityCert.lean` @ `86b1dc83d7`,
`QW6_MASTER_CERT/REPORT.md` @ `599dac6cf8`; `QW7D_K12_QSLOT/QW7D_K12.lean` @ `859575a2db`,
`QW7D_K12_QSLOT/REPORT.md` @ `a9445dce7a`.

**Check numbers.** S15, S15b. **Status: DERIVED** (a proved conditional with its premises printed).
**Break: K9** — one premise is dead on the record's class (`hStationary`), one is OPEN (`hC1Slice`),
one is discharged only at the record's numbers (`hSymmetriser`, 9 → 8), and **no conjunct of the 25
is L3's law, L4's coefficient or L5's tensor**: the certificate certifies components, not the chain.

## L8 — the open breaks, named

The register is the ten candidates frozen in `FROZEN_CRITERIA.md` §5. Nine are confirmed; one is not
a break. Each is a precise statement with its number and its provenance — none is a silent gap.

| # | link | type | the break, precisely |
|---|---|---|---|
| **K1** | L1/L2 | BROKEN | **The Q-slot is one-sided and the balance is unsatisfiable on the record's class.** The record holds `Q` fixed, so `V3 = ∂L/∂Q = W′(p)` is never imposed: `max\|W′\| = 1.27e-3..1.54e-3` on the six members, six orders above the record's own 1e-9 gate. Enforcing it (`p = 0`) plus `MemberBalance` gives `C = −1` identically; the record's member fails the balance by `35.699 .. 119.925`; the only exact solution is the void `C = Q = −1`, `T = 0`. [S3, S15b; QW7D_K12_QSLOT §2.3-2.4] |
| **K2** | L2 | BROKEN | **No local 3D carrier equation.** `(N5) − (1/s²)(s²C_s/(η²s²))_s = −2C_s/(η²s³)`: the volumetric lift misses the record's equation by a term that vanishes only for a constant carrier; the exact flux is the non-local radial integral; the off-plane continuation is a choice (G16 OPEN, four free structures). [S6; QW7D_G16_SHAPE U3] |
| **K3** | L4 | POSTULATE | **κ = 1/2 is not derivable.** The record's dS-Unruh balance fixes `q = 2` exactly, hence `κ = Z = 5.788810036`; the five-construction census has **0** entries equal to 1/2 (closest 7.868 %); the `q` that 1/2 needs is `1/Z = 0.172747074736`. 1/2's home is GF2's SIS closure (`σ² = C/2`, derived in the log configuration) plus GF1's one-integer bridge `κ = 1/n` with `n = 2` — **V4 OPEN**. [S10-S12] |
| **K4** | L3/L4 | BROKEN | **The law-form fork.** AG4's certified rest state is n = 1 (Form B, `ḡ = g²/(g+a0)`); the record's standing law `g_obs² − g_bar² = a0 g_bar` and the balance's law are n = 2; the two differ at `ḡ = a0` by 1.618034 vs 1.414214; and the a2 criterion excludes n = 2 (`a2 = −1/4 < 0`) while passing n = 1 (`+1/4`). The empirical arm (SPARC, SLACS) uses n = 1; the coefficient mechanism produces n = 2. One theory cannot carry both. [S7, S9, S9b, S12, S14a] |
| **K5** | L5 | BROKEN | **The wide-binary window is not converged and the composite is report-only.** V4 grid doubling fails at 17.2 %/16.9 % against a 1 % line; `R(s)` at `s ≥ 15 kAU` carries an unquantified error; the report's `γ_v = 1.174696/1.209105` is not produced by the lane's committed script (which prints `0.00000` and `MIXED`) and is not reproduced from the record's own tensor (closest 2.7e-3/3.7e-3; an implied angular weight 0.535-0.546 that is neither cos² nor sin² of 39.23°). The two tensor entries themselves are V3-validated at < 1 %. [S13a-S13c] |
| **K6** | L6 | BROKEN | **Clusters have no in-model cure.** `G13a Z = 4.408/4.407` vs 2.0 = **2.204x**; the U-shape needs `alpha_req = 0.75/0.60 > alpha_hold = 0.15/0.30`; Action B's Landau split is structurally dead (`R1/R2/R3/R5` outside the achievable band for every `f`), the filament/WHIM and `N1 μ_eff` routes are dead, and the isothermal minority fluid has no equilibrium in 427/652 clusters. [S14c; QW5_CLUSTER_U_DYN, QW6_CLUSTER_FILAMENT_WHIM, QW7_TWOFLUID_BOGOLIUBOV, QW7_HYDROSTATIC_FLUID] |
| **K7** | L6 | BROKEN | **The MW fails and its carrier breaks another gate.** `K_z = 86.75/90.18` vs `66.4 ± 2.2` = **9.25/10.81 errors** on every fluid; the carrier that fixes `K_z` (68.68/69.63) drives `V_c(R0)` to `196.5/199.1` against `217.6-234.7` (G12 regresses); the record's own `F[C,Q]` needs `\|p\| ≥ 1` inside 2.267 kpc (max 12.7), i.e. it is inadmissible there. [S14c; QW6_G16_AXI2D] |
| **K8** | L6 | BROKEN | **SLACS: the direct map fails by 55x and the graded row is a knife-edge.** `f_DM(<R_E) = 1.096 %/1.142 %` against `60.5 %/31.0 %` = **55.2x/27.1x**; the extended-baryon ceiling reaches `19.932 %/22.365 %` Salpeter (best) and `27.606 %/30.478 %` Chabrier; the G10c Salpeter ceiling `30.214 %/30.559 %` sits **0.79/0.44 points** below 31.0 %. [S14b; QW6_SLACS_SERSIC_IMF, QW7_G10C_IMF_CEILING] |
| **K9** | L7 | BROKEN | **The certificate is conditional with a dead premise and does not contain the chain.** `hStationary` has no witness in the record's class (K1); `hC1Slice` is OPEN; `hSymmetriser` is discharged at the record's numbers only (9 → 8); and the 25 conjuncts are S2b existence/uniqueness, B7's Λ roots, the short-time and moving continuations, the bridge, the health screen, R5's `E_rad`, S14b, ELV1's growth bound and P_ELIM — **none is the law, the a0 coefficient or the EFE tensor**. [S15, S15b; QW6_MASTER_CERT] |
| K10 | L1 | **NOT-A-BREAK** | The printed action's shell bracket is the **energy** integrand, not the Lagrangian: `L = Ẋ²/2 + (1+λ)/X` reproduces both printed objects (the inward law and the energy), the printed string does not. The C-slot EL (S2) does not involve that term at all and no number in this lane depends on it: a record-text defect, **repaired by a disclosed reading**, excluded from N. [QW5_ACTION_TERM D1] |

---

## What the synthesis says

**The chain is exact where the record's objects are exact, and its breaks are named.** L1's action and
C-slot EL, L2's carrier equation and inverse, L3's rest-state derivation, L4's scaling theorem, L5's
linearized operator and two eigenvalues, and L7's 25-conjunct conditional all reproduce as literal
zeros or as parsed record objects. Nine elements do not: one inserted coefficient (κ), and eight
broken links — the one-sided Q-slot and the unsatisfiable balance, the missing 3D carrier equation,
the law-form fork, the unconverged wide-binary window and its script-less composite, the three failing
mass arms, and the certificate's dead premise.

**What the chain does not do.** It is not one formal implication from the action to the certificate.
L7's certificate is a conditional over components that do not include L3's law, L4's coefficient or
L5's tensor; L4's coefficient is printed, not deduced; L6's mass rows are data-or-new-mechanism. The
honest reading of "the theory" is therefore a **core** (L1-L3 + L5's operator + the RAR arm) that is
exact, a **single inserted number** (κ = 1/2, whose only home is GF2 + GF1's open integer), and a
**boundary** (K1-K9) that is exact in its numbers and unresolved in its physics.

**The fork the record has not yet chosen.** K3 and K4 are the same fork seen twice: the only
single-scale mechanism the record owns fixes `q = 2`, hence `κ = Z` and the n = 2 law — and the n = 2
law is excluded by the record's own a2 test while the n = 1 law is what every empirical arm fits.
Choosing n = 1 keeps the empirical arm and makes κ a postulate; choosing n = 2 makes κ derived and
abandons the empirical arm. That choice is the owner's, not this lane's.

**Recorded negatives outside this chain** (so that nothing looks hidden): G0b's charge delivery at the
formation surface is 39.2x/42.7x short (`D_3 = 0.08570/0.07770` against 1; the whole cosmic share
`0.603236/0.546476`); the two-invariant screen is empty (0 admissible of 4,797); G16 has no unique
round shape; G10c's theory ceiling is a knife-edge at 30.214 %/30.559 % against 31.0 %.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
