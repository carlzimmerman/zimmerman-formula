# KAPPA_SLIP — the cold component's own stress does not source channel B

Lane `KAPPA_SLIP`, 2026-12-09. Adopts nothing. Changes no gate word. κ = 1/2 and 5.41 stay FITTED.
Footings canonical (a0 = 9.3603e-11 m/s²) / alt (1.1312e-10 m/s²), never pooled. No fetch.
Every number below is printed by one of the three scripts in this folder; the JSON mirrors are
`kappa_slip_structure.json`, `kappa_slip_polarization.json`, `kappa_slip_lensing.json`.

**The question.** The capstone (`opus_48_extended_research/kappa_audit_2026/CAPSTONE_kappa_nogo.md`,
§2) closes the κ = 1/2 channel-count derivation for pressureless dust: channel B is the metric slip
G_kk = 2∇²(Φ−Ψ); for dust the anisotropic stress is zero and γ = 1 sets Φ = Ψ, so the engaged rank
is 1 and κ = 1, not 1/2. The crack to test: form B rule 1 gives the cold sector a *polarization on
the clock slices* (`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`, [Q01]),
and rules 1–3 say one conserved charge but the component is a field, not dust. Can the
polarization's anisotropic stress source channel B while γ = 1 is kept on the lensing side?

**The answer.** No, and the reason is sharper than the capstone's: channel B is sourced by the
*spatial trace* T^i_i of the stress, not by its traceless (anisotropic) part. A w = 0 cold component
has zero trace at first order, so its anisotropic stress is not an independent source at all — for a
static sphere the trace and traceless parts are tied by the Bianchi identity, and a pure traceless
stress cannot be a static source. In form B's adopted action every sector's spatial stress is
*quadratic* in the first-order fields; the only first-order trace is the polarization's cross term
with its own cosmological charge, worth ε = 3P̄/ρ_tot = 3 c_s²/c² = 1.2e-11. So the engaged rank is 1
and κ = 1 − O(1e-11). If one instead adds a new term giving a first-order trace, then the same
number ε fixes both the channel weight and the slip: **κ = γ = 1/(1+ε)**, so κ = 1/2 forces γ = 1/2,
i.e. a 25% lensing amplitude deficit (M_dyn/M_lens = 4/3, a0_lens/a0_dyn = 9/16). That is excluded by
the committed KiDS-1000 lensing RAR at Δχ² = 233/215 relative to the framework's own γ = 1
prediction (19.4σ/17.3σ nominal, 10.2σ/9.2σ with the χ²_red-scaled errors, against the best-fit
amplitude). GW170817 passes (single metric, c_T = c) and α₁ passes for the perturbation-only
polarization but kills the background-vector realisation (α₁ = O(1) vs |α₁| < 1e-4).

---

## 1. The exact linearized structure

Static metric ds² = −(1+2Φ)dt² + (1−2Ψ)δ_ij dx^i dx^j, linear order. Symbolic computation
(`kappa_slip_structure.py`, Part A) verifies all of

    G^0_0 = −2∇²Ψ
    G^i_j = (δ^i_j ∇² − ∂^i∂_j)(Φ−Ψ)                        (all components, incl. G^1_2 = −∂_x∂_yΣ)
    G^i_i =  2∇²(Φ−Ψ)

(the trace identity is the capstone's own G_kk = 2∇²(Φ−Ψ), re-derived here as an exact operator
identity for all components). Two consequences:

1. **Channel A is Ψ ← ρ; channel B is Σ ≡ Φ−Ψ ← T^i_j.** The two potentials are fixed by disjoint
   pieces of the stress tensor. The 00 equation is ∇²Ψ = 4πGρ; the whole spatial sector is

       2∇²Σ = 8πG T^i_i = 24πG P̄ ,        P̄ ≡ T^i_i/3 ,    so  ∇²Σ = 12πG P̄.         (1)

2. **The slip is sourced by the trace, not by the anisotropic stress.** In Fourier space the trace
   equation is k²Σ = −12πGP̄ and the traceless equation is k²Σ = 8πGπ_s (with
   π_s the scalar anisotropic stress), so consistency requires

       π_s = −(3/2) P̄ .                                                              (2)

   Eq. (2) is the Bianchi identity (conservation of T) at first order. A *pure* anisotropic stress
   with P̄ = 0 forces Σ = 0 from (1), and then the traceless equation forces π_s = 0. **A traceless
   stress with zero trace cannot be a static source at all.** This is the exact version of the
   capstone's statement: the capstone says channel B is sourced by "pressure / anisotropic stress";
   the correct source is the pressure (the trace), and the anisotropic stress is then *determined*
   by (2), not dialled.

The physical reading: a cold component with w = 0 (dust, or an elastic solid with zero bulk stress)
has P̄ = 0, hence Σ = 0, hence γ = Ψ/Φ = 1 — its anisotropic stress, however large, does not engage
channel B. The anisotropic stress is not a free knob; it is the trace's shadow.

## 2. The rank of the source→response map

Source space (admissible, after (2)): s = (ρ, P̄). Response: r = (Ψ, Σ).

    M = 4πG ∇^{-2} · diag(1, ε),      ε ≡ 3P̄/ρ_tot                                    (3)

(`kappa_slip_structure.py`, Part B). Then

- rank M = 2 if ε ≠ 0, rank M = 1 if ε = 0; the singular values are 1 and ε.
- **dust / w = 0: ε = 0 exactly → rank 1 → κ = 1.** The capstone's obstruction, recovered basis-free.
- **a stressed cold component: rank 2 in principle** — this is the only sense in which the crack
  opens — but the same ε controls the slip (below), so the rank is not the deciding quantity.

For form B's own cold sector (`kappa_slip_polarization.py`), at the linear order where the channel
count lives:

| sector | spatial stress | order |
|---|---|---|
| baryons | dust | T^i_j = 0 |
| khronon J(Y), Y = A·A | (1/8πG)(J δ^i_j − 2J_Y A^iA_j) | O(A²), quadratic |
| khronon dust K(Q) | pressureless khronon dust (Q = 1) | T^i_j = 0 |
| polarization P | T^i_i = (3/2)γ_LΘ² + 3γ_LΘ'P + 9γ_LΘΨ'P | O(Θ²), quadratic |

with Θ = D_iP^i = P' + 2P/r − 3Ψ'P, the charge density. Every entry is *quadratic* in the
first-order fields, so T^i_j^(1) = 0 and Σ^(1) = 0: rank 1, κ = 1. The one first-order piece is the
polarization's cross term with its own cosmological charge Θ = Θ_0 + δΘ:

    3P̄^(1) = 3γ_L Θ_0 δΘ = 3 c_s² δΘ   ⟹   ε_P = 3(c_s²/c²)(δΘ/ρ_tot) ≈ 3 × 4.0e-12 = 1.2e-11     (4)

using c_s = 0.6–0.95 km/s for the P fluid (`rebuild_2026_10_22/X25_floor_from_action`: "c_s at
24 pc is 0.6–0.95 km/s") and δΘ ≈ ρ_tot. That is the entire first-order engagement of form B's
polarization: ε = 1.2e-11 → κ = 1 − 1.2e-11. The second-order residual of the khronon sector is
larger but still post-Newtonian: the J_x kernel's stress is O(A²) = O(g²), so its trace relative to
ρ_tot = g/(4πGr) is O(gr/c²) = O(v_flat²/c²) — |3P̄/ρ_tot| = 2e-7 to 1e-6 for a 1e11 M_sun MOND
galaxy (v_flat²/c² = √(a0GM)/c² = 3.92e-7 canonical, 4.31e-7 alt; v_flat = 188 km/s). The O(1)
coefficient and sign of the J-term's own trace depend on the constraint reaction (the J-term's
stress is not the whole khronon sector) and are not pinned here; the number is quoted only to show
that even the second-order slip is ≤1e-6, not O(1).

## 3. The slip, the channel count, and κ = γ

Give the cold sector a first-order spatial trace with weight ε = 3P̄/ρ_tot and a proportional
profile. Then (3) gives Σ = εΨ, so Φ = (1+ε)Ψ and

    γ ≡ Ψ/Φ = 1/(1+ε)                                                                 (5)

The OR channel algebra with unequal weights (the natural extension of PD01's A1; PD01 assumed equal
channels, which is ε = 1) gives μ = 1 − (1−p₁)(1−p₂) with p₁ = Y, p₂ = εY, so μ ≈ (1+ε)Y and

    κ = 1/μ'(0) = 1/(1+ε) = γ .                                                       (6)

**κ = γ is exact here**, not a coincidence: the channel-B weight and the slip are the same number
because both are 3P̄/ρ_tot. The lensing observable is F ≡ M_lens/M_dyn = (1+γ)/2, so

    F = (2+ε)/(2(1+ε)) ,    κ = γ = 2F − 1 ,    a0_lens/a0_dyn = F² .                    (7)

| ε | κ = γ | F = M_lens/M_dyn | a0_lens/a0_dyn |
|---|---|---|---|
| 0 | 1 | 1 | 1 |
| 0.05 | 0.952 | 0.976 | 0.953 |
| 0.10 | 0.909 | 0.955 | 0.911 |
| 0.20 | 0.833 | 0.917 | 0.840 |
| 0.30 | 0.769 | 0.885 | 0.783 |
| 0.50 | 0.667 | 0.833 | 0.694 |
| **1.00** | **0.500** | **0.750** | **0.5625** |

The equal-channel case ε = 1 (PD01's n = 2 equal channels) gives κ = 1/2, γ = 1/2, F = 3/4,
a0_lens/a0_dyn = 9/16 = 0.5625. So **deriving κ = 1/2 from a sourced channel B predicts γ = 1/2** —
the same coefficient that doubles the deep-MOND slope halves the PPN γ.

## 4. The three constraints the capstone names

### 4.1 GW170817 — passes

Form B is a single-metric theory: matter couples to the metric only (rule 1), and the v3s tensor
speed is exactly c (`covariant_push_2026_10_22/V3_FULL_PICTURE.md` §3 "tensor speed c"; X15 "The
tensor speed is exactly c"), against the bound |c_T/c − 1| ≲ 1e-15 from the 1.7 s arrival over
~40 Mpc. A cold-sector stress in one metric does not change the graviton's null cone, so the crack
is GW-safe by construction. GW170817 kills only the *disformal / second-metric* realisation (a
distinct null cone), which the crack does not need.

### 4.2 α₁ — passes for the perturbation-only polarization, kills the background vector

A perturbation-only polarization has no preferred-frame background: α₁ = 0 at the background level,
and the framework's screened residual is ≤ 3.6e-10 (X15: α₁ = α₂ = 0 at PPN order for every β > 0,
residuals set by L★), inside the bound |α₁| < 1e-4. A spatial vector that carries a *first-order*
stress must have a background value ⟨A_i⟩ ≠ 0 (a perturbation alone gives T^i_j = O(A²)); then the
capstone's pincer applies, α₁ = −2(K_B+2) = O(1) — ≥ 1e4× the bound. So α₁ kills the vector
realisation of an O(1)-engagement channel B, exactly as the capstone says; it does not touch the
perturbation-only polarization, which is the one form B actually has.

### 4.3 The lensing RAR — kills the O(1)-engagement route, with a caveat

The committed KiDS-1000 isolated-lensing RAR (Brouwer et al. 2021; 15 points, full covariance,
`real_research/data/lensing_rar/brouwer2021_rar/`) is read with the same loader MGMI1 uses
(`closure_2026_12_07/MGMI1_mixed_gravity_inertia`). Control: the loader reproduces MGMI1's committed
η = 0.01 number exactly, Δχ² = +8.840 (canonical) / +7.443 (alt) on the rail mask.

A constant slip is a *constant lensing amplitude* F. Fitting F to the 15 points:

| | canonical | alt |
|---|---|---|
| best-fit F* (nominal) | 1.4027 ± 0.0337 | 1.2803 ± 0.0307 |
| χ²_min / dof | 51.07 / 14 = 3.65 | 49.70 / 14 = 3.55 |
| χ²(F = 1, γ = 1) | 194.21 | 133.01 |
| χ²(F = 3/4, κ = 1/2) | 427.14 | 347.93 |
| Δχ²(κ=1/2 vs F*) | **376.08** (19.4σ nominal, 10.2σ scaled) | **298.22** (17.3σ, 9.2σ) |
| Δχ²(κ=1/2 vs γ=1) | **232.93** | **214.91** |

Three honest readings:

- **The κ = 1/2 slip is excluded at high significance against the measured amplitude**: 19.4σ/17.3σ
  nominal, 10.2σ/9.2σ after scaling the errors by √χ²_red (3.65/3.55). The equal-channel case is
  not marginal.
- **The direction is wrong twice over.** The data sit at F* > 1 (the framework's own row-25
  lensing-amplitude anomaly: F* = 1.40/1.28 against the γ = 1 prediction 1, χ²(F=1) − χ²(F*) =
  143.15/83.31). The κ = 1/2 slip moves F to 0.75, i.e. 25% *below* 1 and ≈40–47% below F*, so it
  roughly doubles the existing amplitude failure in the opposite direction.
- **Caveat, stated plainly.** A *constant* slip is degenerate with the lensing amplitude
  normalisation: with F free, the RAR shape is unchanged and the data cannot separate F from a
  baryon-mass recalibration at the ±0.2–0.3 dex level. The record's own row-25 reading is that the
  amplitude offset is absorbed by a +0.2 dex stellar-mass systematic. So the KiDS line is a *strong*
  constraint on the *absolute* amplitude (and the κ = 1/2 case fails it at ~10σ even with the
  χ²-scaled errors), but it is not a shape-level measurement of a constant γ. The MGMI1 η ≤ 0.01
  result constrains a *scale-dependent* modulation (M_lens/M_dyn = ν^{−η}), not a constant slip, and
  does not apply directly. The decisive closure of the crack is therefore structural (§2, §5), with
  the lensing RAR as the empirical backstop.

## 5. The three named carriers, one by one

### 5.1 Elastic solid

Static equilibrium sets the stress from the weight, σ ~ ρ g R; with g ~ Φ_N c²/R this is
σ ~ ρc² Φ_N, *independent of the shear modulus* (`kappa_slip_polarization.py` (c)), where Φ_N is the
dimensionless galactic potential (~v²/c²). The strain is ε = σ/μ = Φ_N c²/c_shear²; with c_shear ≤ c
this gives σ/(ρc²) = Φ_N ~ 1e-6 for every causal solid. To get σ ~ ρc² one needs a **pre-stress**
(strain ~ 1 at μ ~ ρc²), i.e. a new dimensionful input not sourced by the baryons.

Pure shear (w = 0) is not merely small, it is forbidden: P̄ = 0 gives ∇²Σ = 0 → Σ = 0, and the
traceless equation then forces π_ij = 0. A static w = 0 medium cannot carry a shear at all. The
solid's anisotropic stress is therefore either zero (w = 0) or accompanied by a bulk trace (w ≠ 0,
rule 3 violated). An isotropic pre-stress is a cosmological constant (absorbed, no slip); an
anisotropic pre-stress breaks isotropy (α₁ / CMB quadrupole).

### 5.2 Spatial vector polarization

A Proca-type spatial vector contributes a first-order stress only with a background ⟨A_i⟩ ≠ 0:
T^i_j = m²A_iA^j + …, and then α₁ = O(1) (§4.2). A perturbation alone gives T^i_j = O(A²), second
order, rank 1. Form B's own polarization P^i is divergence-only (no kinetic term, η = 0; η > 0 is
ill-posed at β = 0 per C5) and its stress is O(Θ²) with Θ = D·P — the charge density — so it falls
in the second class.

### 5.3 Two-component field

Two gradients χ, ψ give T_ij ~ ∂_iχ∂_jψ + …; both gradients are first order in a static galactic
field, so the anisotropic stress is quadratic (second order) — rank 1. A first-order stress needs
either a light scalar potential (V'δφ ~ ρ): a Brans-Dicke/f(R)-type scalar-tensor theory, where the
capstone's loophole 1 applies (a conformal coupling cannot cancel a source-dependent slip
universally), and which needs a second field outside rule 1's one clock + polarization; or a
background gradient ("wind"), which breaks isotropy (α₁ / CMB dipole). A second conserved charge is
forbidden by rule 2 ([Q02]: "The clock equation is a conserved current"); a complex scalar keeps one
charge, but its stress is still quadratic in the gradients.

## 6. Why the rank is still 1 — the exact reason

1. The slip is sourced by the *trace* T^i_i (Eq. 1), not by the anisotropic stress; the anisotropic
   stress is fixed by the trace through (2), and a pure traceless stress cannot be a static source.
2. Form B's cold component is cold dust where the clock free-falls (rule 3, [Q03]: "the charge is
   cold dust (w = 0)"), and every sector of the adopted action has a spatial stress quadratic in the
   first-order fields (table in §2).
3. Therefore T^i_j^(1) = 0, Σ^(1) = 0, the two metric potentials are equal at the order of the
   count, channel B is un-sourced, and the engaged rank is 1 → κ = 1. The only exception is the
   polarization's cosmological-charge cross term, ε = 1.2e-11 → κ = 1 − 1.2e-11.
4. To open the crack one must add a term linear in a first-order field with a first-order spatial
   trace. The only such structures are a non-minimal scalar coupling, a background vector, or a
   background gradient — the capstone's scalar / vector / tensor taxonomy. Each is closed: the
   scalar by loophole 1 (conformal cannot cancel the slip universally; a disformal coupling is
   GW170817-dead), the vector by α₁ = O(1), the tensor/second metric by GW170817. And any of them
   that does work forces κ = γ (§3), so κ = 1/2 requires γ = 1/2, which the lensing RAR excludes.

## 7. Verdict against the capstone

**The capstone's conclusion stands, and its mechanism is corrected on one point.** The conclusion:
κ = 1/2 is not derivable as a channel count for the pressureless/cold sources MOND governs; it stays
FITTED. The correction: the crack the capstone names ("give the dust anisotropic stress") does not
open channel B, because the source is the spatial *trace*, not the anisotropic stress. The capstone's
loophole-3 arithmetic is also refined: the equal-channel κ = 1/2 case gives a lensing mass ratio
M_dyn/M_lens = 4/3 (0.125 dex), not the "factor 2–4" the capstone quotes (that factor corresponds to
γ = 2 or γ = 0, not to the equal-engagement γ = 1/2). Against the committed KiDS covariance the
correct 4/3 costs Δχ² = 233/215 relative to the framework's own γ = 1 (≈15σ in χ² terms; 19.4σ/17.3σ
against the best-fit amplitude, 10.2σ/9.2σ with the χ²_red-scaled errors), so loophole 3 does
close — but on the correct number, and with the constant-slip/amplitude degeneracy disclosed.

**The exact gate line.** This lane changes no gate word. It bears on the two theory rows: κ = 1/2
stays FITTED (the channel-count derivation is now closed for the cold component as well, not only
for dust), and the weak-lensing amplitude row (row 25 / G11a, already FAILS) is where any O(1) slip
would be judged — the exact line it must beat is F = M_lens/M_dyn = 1 at the framework's own γ = 1
prediction, and a κ = 1/2 slip would move it to 0.75.

**What would reopen it.** A cold sector with a first-order spatial trace of order ρ_tot, i.e. a
relativistic stress (w ~ 1) inside galaxies and w = 0 on the background — a new chameleon-like term
with a new scale, outside the adopted action. Its slip would be O(1) (ε = 1), and it would have to
thread the same needle as the capstone's escape shape: γ = 1 on the lensing side while the channel
count is 2. Eq. (6) says that needle is a contradiction within this structure: κ = γ.

## 8. Proven, assumed, not done

- **Proven (sympy, exact at linear order):** the identity G^i_j = (δ^i_j∇² − ∂^i∂_j)Σ and
  G^0_0 = −2∇²Ψ; the trace-sourcing ∇²Σ = 12πGP̄; the consistency relation π_s = −(3/2)P̄; the rank
  algebra M = diag(1, ε) and κ = γ = 1/(1+ε) = 2F−1 under the OR identification; the P-term trace
  T^i_i = (3/2)γΘ² + 3γΘ'P + 9γΘΨ'P (an identity checked by sympy); the elastic-solid order
  counting and the pure-shear no-go.
- **Assumed:** PD01's OR identification (the response is the OR over the carrier's static channels),
  extended to unequal weights ε; the cold component's stress is described by the adopted action's
  terms (no new polarization kinetic term); the proportional-profile idealisation for the constant
  γ = 1/(1+ε) (a general profile gives a scale-dependent γ, which strengthens rather than weakens the
  lensing tension).
- **Numerical, not exact:** the khronon J-term's second-order residual O(v_flat²/c²) (an
  order-of-magnitude estimate of one sector's trace, not a 2PN solve); the P-term magnitude from
  X25's c_s.
- **Not done:** a full covariant second-order (2PN) slip for v3s; a from-scratch Brouwer ESD→g_obs
  redo (the lensing check uses the committed RAR points and covariance); a Lean certificate (the
  content is linear algebra and a verified sympy identity; no `sorry`-free statement worth a file
  was attempted); a scan of DHOST-degenerate terms (the capstone's own residual sliver, not this
  lane's).

## 9. Files

- `kappa_slip_structure.py` / `.out` / `.json` — the Einstein identity, the rank, κ = γ, the table.
- `kappa_slip_polarization.py` / `.out` / `.json` — the polarization's stress, the three carriers.
- `kappa_slip_lensing.py` / `.out` / `.json` — the KiDS loader control and the F scan.
- `numbers.json` — every number with units and the script that produced it.
- `probe_einstein.py`, `probe_ptterm.py`, `probe_ptterm2.py`, `probe_lensing.py` — exploratory
  probes, superseded by the three main scripts (kept for the record; not part of the result).
