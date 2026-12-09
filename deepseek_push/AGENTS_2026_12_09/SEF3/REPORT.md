# SEF3 RESULT: the SEF2 floor and the tidal screen in one action — the cross term does not cancel S′

**Information only. Adopts nothing. Changes no gate word. kappa, 5.41, n and T\* stay FITTED. Footings never pooled.
No fetch. The SEF2 floor survives intact inside the screened action; the S′ obstruction survives with it, unchanged.
G1 stays at 1.4286 / 1.6023 × Park and G2's S′ push stays at −0.02 … −9.5 × g_N. NO-GO, proved in section 6.**

Context:
- Brief: `deepseek_push/AGENTS_2026_12_09/CONTEXT_BRIEF.md`.
- Inputs read: SEF2 `RESULT.md` + `sef2.py` (static-exact floor), SFA1 `RESULT.md` (filter action), SFR1 `RESULT.md`
  (the lift and exp(k²ℓ²/2)), RGT1 `RESULT.md` + `rgt1_local.py` + `rgt1_tss1.py` (the S′ numbers), TWA1 `RESULT.md`
  (C5 and the S′ double divergence), JPK1 `RESULT.md` (the joint symbol and the λ_s stiffness), GMA1, TSS1.
- Working directory for this lane: `deepseek_push/AGENTS_2026_12_09/SEF3/`. Nothing outside it was touched.

## 1. The action

The record's carrier (TWA1's C5, khronon–QUMOND), with SEF2's bare cross term added:

    S = ∫√−g { (R − 2Λ)/(4K) + (1/2K)[ |A − Dχ|² + 2u A·Dχ + S(T) W_Q(|Dχ|) + λ_s (D_iD_jχ)² ] } + S_matter
    A_m = u^n D_n u_m  (the khronon's acceleration)     T = c² sqrt((2/3) X^TF_ij X^TF_ij) + T_host
    X_ij = D_i D_j χ     W_Q(g) = a0² Q(g²/a0²) − g²,  Q′ = ν     K = 8πG

Normalisations are schematic; the quadratic expansion below is what is computed, in SEF2's frozen-Fourier units
(4πG = 1, k = 1), which is the model SEF2 and SFR1 both used. `u` is a background constant — the clock's
acceleration — exactly as in SEF2 (`q = 2u A·Dχ`, `κ = 2u − u²`). The four fields are Φ (the lapse), `a = ξ̇`
(the clock's shift, the only time derivative in the sector), χ (the C5 field) and T (the screen key).

**T is not an independent field.** Its definition is the composite above. Promoting it with a multiplier
`+ λ(T − c²sqrt(2/3 X^TF·X^TF) − T_host)` is algebraically equivalent: the (δT, δλ) Hessian is `[[S″,1],[1,0]]`,
det = −1, so both stay auxiliary, no new degree of freedom and no ghost. That equivalence is used in section 6:
the S′ term *is* the λ-equation's consequence, so nothing that does not change T's definition can remove it.

## 2. The quadratic action and the kinetic symbol of each mode

With `P = Φ − ξ̇` and `F² = F̂(k)²` the low-pass filter of SFA1/SFR1:

    L/k² = −Φ² + (P − χ)² + w F² χ² + 2u P χ + 2Φρ

`m` (the secant, ν−1) sits in the χ² **value** and `w` (the tangent) in its **variation** — SEF2's split. The
Hessian in (Φ, a, χ):

    M = [[0, −1, u−1], [−1, 1, 1−u], [u−1, 1−u, 1 + w F²]]      det M = −(w F² + κ),   κ = 2u − u²

| mode | symbol | ghost |
|---|---|---|
| Φ (lapse) | `M_ΦΦ = 0`: a constraint, no kinetic term | — |
| `a = ξ̇` (clock) | `K_kin/k² = K0 + (1+K0) w F²`, `K0 = κ/(1−κ)` | none for `0 < u < 2`, `u ≠ 1` |
| χ (C5) | no d/dt in the khronon frame; spatial `ρ̃k² + λ_s c²k⁴` | inherits the clock's `K_kin` |
| T (screen key) | auxiliary; potential `½ S″(T)(δT)²` | none (det of the (δT,δλ) Hessian is −1) |
| tensor | GR, untouched by the cross term | — |

`K_kin/k² = K0 + (1+K0) w F²` is **identical to SEF2's**, symbolically (residual 0), with the same
`K0 = κ/(1−κ)`. `det M = −(1−u)² K_kin`, so the no-ghost condition is exactly `det M`'s sign. The inertia of M is
**one negative eigenvalue for every 0 < u < 2** (the same as u = 0, i.e. the record's own QUMOND structure), and
**two for u < 0** — a negative `u` is a ghost. The window is `0 < u ≪ 1`.

Dispersion with the record's stiffness (`rho~` the phantom density, negative in SFR1's band):

    ω²(k) = (ρ̃ + λ_s c² k²) / (K0 + (1+K0) w F²(k))

- Without the floor (`K0 = 0`): `ω² → ρ̃/(wF²) → −∞` as `k → ∞`. That is SFR1's unbounded growth.
- With the floor: every k gives a finite rate. With `λ_s > 0` the numerator dies before `F²` falls, so the maximum
  rate sits at `k = 0` and **equals the record's unfiltered C5 rate**. Measured: max growth time 0.981 Myr
  canonical and 1.24 Myr alt, for every `λ_s` from 1e-14 to 1e-6 and every `κ` from 1e-12 to 1e-5. With `λ_s = 0`
  the bound is `|ρ̃|/K0`: 5.6 kyr at κ = 1e-5 down to 1.8 yr at κ = 1e-12 — finite, but fast.
- Speed: `c_chi² = λ_s c²/K0`, independent of k. 3.2e-4 c at (κ 1e-5, λ_s 1e-12), 1.3e4 c at (κ 1e-12, λ_s 1.8e-4).
  This is JPK1's H3/Cherenkov axis, not re-graded here.

## 3. The static field equations

Position space, `4πG = 1`, `χ = φ_N` (the QUMOND auxiliary), `a = 0`:

    ∇²χ = ρ/(1−u)
    (1−u) ∇²Φ = ∇·[ S(T) ν(|∇χ|/a0) ∇χ ] + (2/3) ∂_i∂_j[ S′(T) W_Q c² X^TF_ij / K ]

The frozen-Fourier solution, with the secant in the value:

    Φ = ρ (1 + S₀ m F²)/(1−u)²        residual 0        (S₀ = 1 without the screen: SEF2's law exactly)

and the ratio to the u = 0 carrier is **(1−u)⁻² exactly** — a constant G rescale, SEF2's own result. So:

- **the static law is exact** in the sense SEF2 proved: the cross term changes nothing but a constant rescaling of G;
- **the cross term's entire static effect is that rescaling.** It has no other static consequence: it enters only as
  `∇²χ` in the Φ equation and `∇²Φ` in the χ equation, and both are absorbed into `χ → χ/(1−u)`,
  `Φ → Φ/(1−u)²`, `T → T/(1−u)`.

That last sentence is the whole no-go, and section 6 makes it exact.

## 4. The S′ term at the Sun (G1)

Reproduced from RGT1's own integrals (`sef3_sun.py`, control C_RGT1: max deviation 7.1e-4 from the stored
0.657/0.745, 0.772/0.857, 1.428/1.602 — PASS):

| footing | T_zz template | T_zz S′ | Q2 template | Q2 S′ | total | × Hees |
|---|---|---|---|---|---|---|
| canonical | −2.2765e-27 | −2.6761e-27 s⁻² | 0.6567 | 0.7719 | **1.4286 × Park** | 0.8254 |
| alt | −2.5818e-27 | −2.9730e-27 s⁻² | 0.7447 | 0.8576 | **1.6023 × Park** | 0.9258 |

ALIGNED, same sign (RGT1's C_A and MUTATE both reproduced; the flipped-sign control gives 0.1153/0.1129 against
RGT1's stored 0.115/0.113 — PASS).

**With the cross term**, the χ sector is rescaled by 1/(1−u) and the key by the same factor:

| u | canonical total | alt total |
|---|---|---|
| 0 | 1.428613 | 1.602349 |
| 1e-6 | 1.428613 | 1.602349 |
| 5e-6 | 1.428612 | 1.602349 |
| **1.25e-5** (the window's top) | **1.428611** | **1.602348** |
| 1e-4 | 1.428601 | 1.602345 |
| 1e-2 | 1.427508 | 1.601853 |

The change over the whole window is **−1.45e-6 × Park (−1.0e-4 %)** canonical and **−4.9e-7 (−3.1e-5 %)** alt.
The target — at most 1 × Park — is missed by 43 % / 60 %.

**What u would be needed.** Solving `total(u) = 1`: **u = 0.7412** (canonical) and **0.8237** (alt), i.e.
`(1−u)⁻² = 14.9` and `32.2`: a fifteen- to thirty-two-fold rescaling of Newton's constant, five orders of
magnitude outside the window and far outside any linearisation. Over the scanned range u ∈ [−0.9, 0.9] the total
never falls below 0.6350 (canonical) / 0.7584 (alt), and that minimum sits at the range's end u = 0.9, at
`(1−u)⁻² = 100`. And **u < 0 makes it worse** (1.4302 at u = −0.5), so the ghost branch does not help either.

## 5. The S′ term in a wide binary (G2)

RGT1's stored l = 0 pushes and the u each would need (`u = −push/2`, exact algebra from the record's numbers):

| separation (kAU) | 5 | 12 | 20 | 30 |
|---|---|---|---|---|
| S′ push / g_N (1.5 M☉ pair, canonical) | −0.02 | −0.60 | −3.3 | −9.5 |
| u needed to cancel it | +0.010 | +0.300 | +1.65 | +4.75 |

This lane's independent integral of the same S′ term brackets the stored row: −0.045 / −1.80 / −8.91 / −23.8 · g_N
for a 1 M☉ point mass, and −0.009 / −0.281 / −2.05 / −6.95 in the pair convention (M = 1.5 M☉, r₃d = r/1.3); alt
is 5–6 % larger. The shape and the conclusion are the record's.

**With the cross term at u = 1.25e-5 the push is unchanged to the seventh digit** (−0.0090133 / −0.2806854 /
−2.0548998 / −6.9504145 vs −0.0090134 / −0.2806875 / −2.0549040 / −6.9504056 at u = 0). G2's carrier row is
untouched.

The u needed rises with separation, crosses 1 between 12 and 20 kAU — where the static law's `(1−u)⁻²` diverges —
and reaches 4.75 at 30 kAU. A constant u cannot track it.

## 6. The no-go, proved

**Statement.** Let the theory be the C5/khronon action with the screen `S(T)`, `T = c²sqrt(2/3 X^TF·X^TF) + T_host`,
plus a cross term `q = 2u A·Dχ` with `u` a background constant. Then in the static weak-field limit the S′
key-variation term is present with the same operator and the same coefficient as at u = 0; the cross term changes it
only through the rescaling of section 3. It cannot cancel or avoid it. **No constant `u` in any window cancels,
avoids or reduces the solar quadrupole below Park's line.**

**Proof, four independent legs.**

1. **Algebraic (exact).** In the static equations the cross term contributes exactly two terms: `2u∇²χ` to the Φ
   equation and `2u∇²Φ` to the χ equation. The first gives `∇²χ = ρ/(1−u)`; the second gives the `(1−u)` in front
   of `∇²Φ`. Nothing else. Hence the map `χ → χ/(1−u)`, `Φ → Φ/(1−u)²` is exact, and the S′ coefficient
   `(2/3)∂_i∂_j[S′W_Q c²X^TF_ij/K]` carries **no u**. Verified symbolically: the ratio of the screened static
   solution to the u = 0 one is `(1−u)⁻²` with zero residual (`sef3_derive.out`).

2. **Tensor rank.** The S′ source is a double divergence of a traceless symmetric tensor,
   `V_i = (2/3)∂_j[S′(K)W_Q c²X^TF_ij/K]`; the cross term's source is the vector `2u G_i` with `G = ∇Φ_b`. In the
   action they are `S′(K)W_Q δK` (two derivatives on δχ, rank 2) and `2u G_i ∂_iδχ` (one derivative, rank 1).
   Cancellation requires `u = −V_i/(2G_i)` to be one number for i = r, θ, φ. Computed in the Sun's frame
   (`sef3_nogo.py`): the r and θ ratios differ by a **median factor 100.8 (canonical) / 99.5 (alt)**, with a range
   of **[5.3, 8.6e5]**, and the r ratio **changes sign with θ** at fixed radius. No single scalar reproduces the
   vector.

3. **Radial profile.** `u_req(r) = −(dC/dr + 3C/r)/(2g_N)` (RGT1's own extra acceleration over `g_N`) spans
   **5.4e-5 to 127.5 at the Sun, 6.4 dex**, with median 0.45; 7.7e-4 at 2e3 AU and 0.447 at 1e4 AU. In binaries it
   is 0.010 / 0.300 / 1.65 / 4.75. A constant cannot match a 6-dex profile, and at the peak the required value is
   ~10⁷ times the window's 1.25e-5.

4. **Definition of T.** The S′ term is what the multiplier formulation of the screen produces when λ is eliminated:
   λ = −S′(T)W_Q, and δT = δK is fixed by T's definition as the trace-free tide. Any term that cancelled S′ would
   have to change T's definition — which is the template's fitted (n, T\*) — or reproduce `−V_i` exactly. The
   first is not a term in the action; the second is the S′ term with a minus sign, i.e. `S = const`.

**What would work** (not in this family, and not adopted): RGT1's own list — a carrier whose energy does not couple
the screen's gradient to the Galaxy's background field energy (a background-subtracted `W_Q`), or a key with the
full tidal tensor and no additive `T_host`. Both change `W_Q` or `T`, which the cross term does not touch. A
counterterm `−S′(T)W_Q X^TF_ij ∂_i∂_j(...)` would cancel it by construction, but it is the S′ term with a minus
sign: it is the statement that the screen does not vary.

## 7. Scorecard against the four targets

| target | verdict | number |
|---|---|---|
| static law exact | **YES** | `Φ = ρ(1 + S₀mF²)/(1−u)²`, residual 0; ratio to u = 0 exactly `(1−u)⁻²` |
| no ghost | **YES** | `det M = −(wF²+κ)`; `K_kin/k² = K0 + (1+K0)wF² > 0` for `0 < u < 2`; one negative eigenvalue, same as u = 0; `u < 0` is the ghost |
| no unbounded negative-charge growth | **YES, bounded — but not stable** | max rate 0.981 / 1.24 Myr at every `λ_s ≥ 1e-14`, i.e. exactly the record's unfiltered C5 rate; SFR1's `exp(k²ℓ²/2)` is gone. The mode still grows at ~1 Myr, as C5 already did. With `λ_s = 0` the bound is `|ρ̃|/K0`: 5.6 kyr at κ = 1e-5 |
| solar quadrupole ≤ 1 × Park | **NO** | 1.4286 / 1.6023 (change over the window −1.45e-6 / −4.9e-7) |

**Which rows this touches.** G1 (Cassini, line Park's 5.2e-27 s⁻²) stays **FAILS** at 1.4286 / 1.6023 × Park
(0.8254 / 0.9258 × Hees: Hees is met, Park is not). G2's carrier row stays **FAILS**: the S′ push is unchanged.
G8's word is not graded here. Nothing in this lane changes a gate word; the result is information about what a
form B-T + SEF2-floor proposal would score, and it would score G1 FAILS.

**One more piece of information.** The record's screen `S = 1/(1+(T/T\*)ⁿ)` with **n = 0.7 has S″ > 0 for every T**.
The exact condition is `sign S″ = sign[(n+1)xⁿ − (n−1)]`, so every `n ≤ 1` is convex and only `n > 1` changes sign,
at `T/T* = ((n−1)/(n+1))^{1/n}` (0.577 for n = 2, verified). TWA1's both-signs lemma (s″(1/4) = −9.217,
s″(3/4) = +9.217) is a statement about a C² step and **does not apply to the record's power-law screen**: the
screen's own fourth-order sector is elliptic for n ≤ 1. This does not move G8's word — SFR1's G8c channel is
`ρ̃ < 0` plus the filter, which is what the floor bounds — but it is a real property of the screen the record uses.

## 8. Controls

| control | result |
|---|---|
| C_RGT1: this lane's integrals at u = 0 vs RGT1's stored G1 numbers | max relative deviation 7.1e-4 (line 2 %) — **PASS** |
| C_SIGN: S′ sign flipped | 0.1153 / 0.1129 × Park vs RGT1's MUTATE 0.115 / 0.113 — **PASS** (the graded sign is the action's) |
| C_A: template matches TSS1's stored | inside C_RGT1's 7.1e-4 — **PASS** |
| KT-style: `K_kin` symbolic residual to SEF2's `K0 + (1+K0)wF²` | 0 — **PASS** |
| static-law residual to `ρ(1+mF²)/(1−u)²` | 0 — **PASS** |
| inertia of M vs u | 1 negative for 0 < u < 2, 2 for u < 0 — matches the ghost statement |
| sign formula for S″ vs numerical scan | 0.3420/0.3420, 0.5768/0.5774, 0.7925/0.7937 — **PASS** |

No Lean file: nothing in this lane is a standalone combinatorial statement that Lean would add to, and section 6's
proof is a symbolic identity plus computed ratios, both checked by script. No `sorry` is written anywhere.

## 9. Limits

- **Frozen-Fourier, one k, k = 1** for the kinetic symbol and the exact law, SEF2's own model. The nonlinear
  spherical check is SEF2's (carried, not redone); its `a0`-from-dark-energy caveat carries with it.
- **The S′ numbers are RGT1's integrals**, reproduced to 7e-4. This lane recomputes them with the 1/(1−u)
  rescaling; it does not re-derive the screen's template or the double-divergence coefficient.
- **`u` is a constant.** If `u` were promoted to a field, the cross term would add a coupled degree of freedom and
  the static law's constant-G-rescale property would fail; that theory is not SEF2's and is not computed here. The
  no-go of section 6 covers any constant u and, leg 2, any u(x) with the wrong tensor structure.
- **The cross term couples the clock to matter** (`≈ u × 4πGρ`, SEF2's caveat). At u ≤ 1.25e-5 it is far below
  `|ρ̃|` and is not modelled.
- **The binary normalisation** is the record's; this lane's integral brackets it between the 1 M☉ and pair
  conventions and does not re-run TSS1's estimator.
- **No grid refit.** n and T\* are the record's; the point is the ratio S′/template, which is what fails G1.

## 10. Files

| file | what it holds |
|---|---|
| `sef3_derive.py`, `.out`, `.json` | the quadratic action, M, det M, K_kin, the static law, the S′ operator, the rescaling theorem, the dispersion |
| `sef3_sun.py`, `.out`, `.json` | G1: template, S′, total at u = 0 and over u, C_RGT1, C_SIGN, u required, u_req(r), wide-binary table |
| `sef3_modes.py`, `.out`, `.json` | mode table, ghost table, growth times, c_chi, S″ sign by n |
| `sef3_nogo.py`, `.out`, `.json` | the r/θ component ratios and the θ dependence: the tensor-structure leg of the no-go |
| `sef3_numbers.py`, `numbers.json` | 61 entries, each read from a stage JSON and tagged with its script |
