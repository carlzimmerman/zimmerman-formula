# D03 + D11 · FROZEN CRITERIA — the 2-D thin-disc obstacle, its free boundary, and the lensing falsifier

Wave-1 door D03 (halo edge as obstacle / free boundary) and door D11 (the free-boundary lensing
ring), executed as one lane because D11 is the observable face of D03.
**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 and L\* FITTED; footings
canonical / alt never pooled; cold dark energy is a gravitating field component, never a particle.**

Written 30 December 2026 **before** any graded run of this folder. Files written afterwards:
`w1_d03_thindisc_obstacle.py`, `w1_d11_light_and_ring.py`, `common_w1.py`, their JSON output, and
`RESULT.md`.

---

## 0. What the record already says (not re-derived here)

- `hy_41_flash_push/NEW_RESULTS.md` R2 and `scripts/door02_obstacle_edge.py`: a **1-D radial
  reduction** (Plummer baryons, `g_N = GM(<r)/r²`) gives `g_N(r_edge) = a0 D0²/(1−D0)`,
  `r_edge = 50.09 / 45.57 kpc` at `M_b = 1e10` and `158.41 / 144.10 kpc` at `1e11`, and a
  "free-boundary shell" `M_shell/M_b = (1−D0)/D0 = 12.4878`. `OPEN_DOORS.md` names the full 2-D/3-D
  obstacle as **NOT RUN** and the D11 ring as a prediction, never measured.
- The record's own kill lines (quoted verbatim in `OPEN_DOORS.md`, still binding):
  - **D03:** *"if the full action's transition at D0 is smooth (no jump in E(D)), the shell mass is
    not 12.49 M_b and the sharp-ring prediction is wrong; if a 2D solution has no free boundary at
    finite radius, the obstacle framing fails."*
  - **D11:** *"no ring / no steep break at r_edge ∝ √M_b in a deep isolated-lens stack
    (Euclid/DESI) at the predicted mass-to-radius scaling; or a ring much heavier than 12.49 M_b."*
- FTC2 §3: `E = 0` below `D0`; above it `max(D0, E/(1+E)) + eps E = D`, `D0 = 0.0741 H(z)/H0`,
  `eps = 0.003`. FTC2 §4: `g = a0 E(D)`, `D = g_c/a0`.
- WLS1: far (300–1000 kpc) over near (45–300 kpc) light of lone galaxies = **0.37 ± 0.10**
  (canonical; alt 0.37 ± 0.10), law = 1, ordinary halo = 0.55. EVP1 part 7 line: **χ² = 73.68**
  on gate G11a's 48 points (`evp1_lib.LINE["p7"]`); the law gives 127.0 / 95.1.

## 1. The static law used, exactly as FTC2 writes it

All numbers below are computed from these equations, not copied.

    g_N = g²/(a0+g) − eps·g                    (baryon-only pull, over threshold)
    D   = g_c/a0 = g/(a0+g) + eps·g/a0          (calm charge's own pull, in a0)
    D0  = 0.0741 H(z)/H0

Solved for `g` given `g_N` by the quadratic `(1−eps) g² − (eps·a0 + g_N) g − a0 g_N = 0`.

**Two phases.** Where cold charge rests, the *on* branch above holds. Where it does not rest, the
push is off (`E = 0`) and the local field is whatever gravitation gives. The free boundary is the
outer boundary of `{D ≥ D0}`. **Note frozen here:** at `eps = 0` the constitutive law is
`D = max(D0, E/(1+E))`, so `E(D)` is *continuous in value at D0 but has a kink*, and at `eps = 0.003`
it is a steep continuous rise with `dE/dD = 1/eps` at `D0`. Nothing in this lane assumes a jump.

## 2. The 2-D thin-disc problem (part a)

Razor-thin axisymmetric disc, `Σ_b(R) = (M_b/2πR_d²) e^{−R/R_d}`.

The in-plane field of a razor-thin disc is **exactly** a 2-D convolution with the point-mass kernel,
equivalently `g_R(R) = −2πG ∫₀^∞ k J₁(kR) S̃(k) dk`, `S̃(k) = ∫₀^∞ J₀(kR)Σ(R)R dR`
(verified three ways in the script: Hankel vs Freeman formula vs 2-D FFT convolution on a grid,
all at 1e-6 relative where the grid resolves the disc). This is a genuinely **2-D** field: it is
**not** `GM(<R)/R²` and it is **not** the solution of any local 2-D Poisson equation
(`(1/R)d(Rg_R)/dR ≠ −2πGΣ`; checked and printed). Because the disc is axisymmetric, `∇Φ` and `∇Φ_N`
are both radial, hence **parallel**, hence `g_N = mu(g/a0) g` is *exact* pointwise
(`mu∇Φ = ∇Φ_N` ⇒ `div(mu∇Φ) = div∇Φ_N`, i.e. the AQUAL equation itself).

Fiducial disc: `R_d = 3.0 kpc (M_b/1e10)^{0.3}`; a scan `R_d ∈ {1,1.5,2,2.5,3,4,6} kpc` at
`M_b = 1e10` is reported so no conclusion rests on one choice.

**Frozen definitions.**
- `R_out = max{R : D(R) = D0}`, `R_in = min{R : D(R) = D0}`; the coincidence set is
  `Ω = {D ≥ D0}` and its topology is reported (disc or annulus).
- Geometry factor `𝒢 ≡ g_N(R_out) R_out²/(G M_b)` (1 for a point mass; >1 for a thin disc).
- Enclosed-baryon factor `β ≡ M_b(<R_out)/M_b`.
- **Cold mass fraction** `f_c ≡ M_c,tot/M_b`. In a spherical system it is exactly
  `f_c = [a0 D0/g_N(R_out)]·β`; for the thin disc it is taken from the exact surface-density
  inversion (§4), and the spherical value is quoted beside it as the reduction's answer.
- **Ring fraction** `A_ring ≡ M_c(r > 0.99 R_out)/M_c,tot`. R2's sharp ring means `A_ring → 1`.
- **Regularity diagnostics**, at each free boundary:
  - `τ_B = |dD/dR|·R_out/D0` (transversality; a level set is a Caffarelli *regular point* only if
    `τ_B ≠ 0`);
  - `δ_B` = fraction of a disc of radius `0.1 R_out` centred on the boundary that lies inside `Ω`
    (the "density of the coincidence set"; a transversal crossing gives `δ_B → ½`);
  - `J₂ = |[dg/dR]|·R_out/g_edge` (the second-derivative jump across the boundary — the classical
    obstacle result is that `Φ ∈ C^{1,1}` with a *finite* jump in the second derivatives);
  - `p_nd` = fitted exponent of `(D0 − D)` against `(R_out − R)` over the outer decade of
    `(R_out − R)` (Caffarelli non-degeneracy gives `p_nd = 1` for this gradient-constrained problem,
    not the `2` of the classical `u−φ` obstacle);
  - non-axisymmetric run: `|∇D|` minimum on the level set and the curvature radius of the level set
    (a genuinely non-circular free boundary from an `m = 2` distortion of the disc).

**Frozen assumption for the non-axisymmetric run** (stated so it can be attacked): the pointwise
algebra is exact in axisymmetry; for an `m = 2` distortion of amplitude `a₂` the fields are
parallel only to zeroth order, so the level-set geometry computed this way is accurate to
`O(a₂)`. The magnitude error from the misalignment is `O(a₂²)`. `a₂ = 0.30` is used.

## 3. eps and smoothing scans (part c)

- `eps ∈ {0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2}`: `r_edge`, `f_c`, `g_N,edge`, `A_ring`.
- Smoothing family, applied to the kink of `E(D)` at `D0`:
  `E_w(D) = E_sharp(D) · S((D−D0)/w)`, `S(x) = 1/(1+e^{−x})`, `E_sharp = D/(1−D)` above `D0`
  and `0` below, i.e. the transition is rounded over a width `w` in `D`. `w ∈ {0.0024 (=eps·E0),
  0.005, 0.01, 0.02, 0.04}` (in `D` units). Note this family shifts the *value* of `E` at `D0` from
  `E0` toward `E0/2`, which is the most damaging case for the mass fraction and is used on purpose.
- Frozen statement of what "robust" means: `|f_c(w)/f_c(0) − 1| ≤ 0.05` for every `w ≤ 0.005`.

## 4. Projected convergence (part b)

For each footing and `M_b ∈ {1e9,1e10,1e11}`:
`Σ_tot(R) = Σ_b(R) + Σ_c(R) + Σ_ring(R)`, with
- `Σ_b` = exponential disc (same `R_d` as the model);
- `Σ_c(R) = 2∫_R^{R_out} ρ_c(r) r dr/√(r²−R²)`, `ρ_c = (1/4πG)(2g_c/r + dg_c/dr)` — the **volume**
  cold component of the exact spherical solution, quoted beside the exact thin-disc inversion
  `Σ_c = H^{-1}(g_c)` (`H` the thin-disc Hankel operator), which is the geometry-faithful answer;
- `Σ_ring` = R2's sharp-ring model, `M_shell/(2π√(R_out²−R²))` with `M_shell = f_c^{R2} M_b`,
  `f_c^{R2} = (1−D0)/D0·β` — carried as a *testable alternative*, not as this lane's answer;
- `κ(R) = Σ_tot(R)/Σ_crit`, `Σ_crit = c² D_s/(4πG D_l D_ls)`, fiducial `z_l = 0.2`, `z_s = 1.0`
  (ΛCDM, Ω_m = 0.315, H0 = 67.4); `ΔΣ(R) = Σ̄(<R) − Σ(R)`.
- break radius: the radius of the maximum of `ΔΣ`, and the fitted exponent of `r_break` against
  `M_b` (must be ½).
- ring amplitude: `ΔΣ_ring` peak, `Σ_ring(R_out⁻)` in M_sun/pc², and `A_ring` (§2).

## 5. The two observational comparisons, computed in the record's own machinery

Nothing here is re-invented: the lane imports `closure_2026_12_28/EVP1_every_part_at_once/evp1_lib.py`
and `closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share/nwt33_lib.py`, reproduces the
record's own known answers (law: part 7 χ² = 127.0 / 95.1; `Q = far/near = 0.971`), and then
substitutes the D03 mass profile `M_c(<r)` into the same response matrices.

- **WLS1 statistic:** `Q = far/near` over the WLS1 shells (45–300 kpc near, 300–1000 kpc far),
  and EVP1 part 6's grade `p6 = |zs|/2` with `zs` exactly as `evp1_lib.grade` computes it.
  Measured `Q = 0.37 ± 0.10`; law `Q = 0.971`; baryons-only `Q = 0.190`.
- **EVP1 part 7:** `χ² = L.krr(m)` for the model light vector `m` built from the model's own
  `M_c(<r)`; line 73.68.
- Models compared, per footing, never pooled:
  (M1) the law, no edge (`X0 = ∞`); (M2) baryons only (`M_c = 0`);
  (M3) D03 exact edge, `eps = 0`; (M4) D03 exact edge, `eps = 0.003` (the action's value);
  (M5) R2's sharp delta-shell at `R_out` carrying `12.4878 M_b`.

## 6. PRE-REGISTERED KILL CONDITIONS (fixed before any graded number)

Each is a computed comparison, printed by the script as `PASS`/`FAIL`; no verdict is typed by hand.

| # | condition | kill line (fails if) |
|---|---|---|
| **K1** | a free boundary exists at finite radius in the 2-D thin-disc problem, both footings, every mass | `τ_B < 1e-3` at any boundary, or no root — then the obstacle framing fails |
| **K2** | the free boundary is *sharp* at `eps = 0.003` | the field jump across it is `Δg_c/(a0D0) < 0.5`, i.e. the sharp shell is gone |
| **K3** | `M_shell/M_b` robust to `eps = 0.003` | `|f_c(0.003)/f_c(0) − 1| > 0.02` |
| **K4** | `M_shell/M_b` robust to smoothing `E(D)` at `D0` | `|f_c(w)/f_c(0) − 1| > 0.05` for any `w ≤ 0.005` |
| **K5** | the free boundary carries a **ring** (D11's `1/√(R²−r_edge²)` cusp) | `A_ring < 0.30` — the cold mass is not in a ring, and the sharp-ring prediction is wrong |
| **K6** | `r_edge ∝ M_b^{1/2}` | fitted exponent off 0.5 by more than 0.02 |
| **K7** | D03's edge reproduces WLS1's far/near light | `|Q_pred − 0.37| > 2 × 0.10`, or EVP1 part 6 grade `p6 > 1` |
| **K8** | D03's edge **fixes** EVP1 part 7 | part-7 `χ² > 73.68` |
| **K9** | the exact (cusp) edge beats R2's delta-shell reading | the delta shell's χ² is lower than the cusp's, or its `Q` is nearer 0.37 by more than the cusp's |

**K1–K6 grade the geometry; K7–K9 grade the observation.** A lane verdict is one of:
`OBSTACLE HOLDS, RING WRONG`, `OBSTACLE HOLDS, RING HOLDS`, `OBSTACLE FAILS`, assembled from the
nine tests by the script (`verdict()` reads only the computed booleans).

## 6b. Addendum A0 — an identity derived while setting up the code, committed **before** the graded run

Working out how `E(D)` enters the edge condition gives an identity that replaces "how thick is the
shell" by a single number. At the free boundary the total pull is `g = a0 E` and the calm pull is
`g_c = a0 D0`, so the baryon pull there is

    g_N(R_out) = a0 (E(D0) − D0)                      (exact, any geometry)

and therefore, with `β = M_b(<R_out)/M_b` and `δ ≡ E(D0)/D0 − 1`,

    f_c ≡ M_c,tot/M_b = a0 D0/g_N(R_out) · β = β/δ .                                (A0.1)

The sharp branch has `E0 = D0/(1−D0)`, i.e. `δ = D0/(1−D0) = 0.0800` and `f_c = β(1−D0)/D0`.
The constitutive law only requires `E(D0) ∈ [0, E0]` (FTC2: *"at D0 itself any E from 0 to the value
just above it"*), and positivity of the baryon pull requires `E(D0) ≥ D0`. Hence

    δ ∈ [0, D0/(1−D0)]  ⇒  f_c ≥ β(1−D0)/D0 ,  unbounded above.                     (A0.2)

**So 12.4878 is a floor, not a prediction**, unless the sharp branch is taken exactly at the
threshold. The smoothing scan is therefore run as the one-parameter family

    E_λ(D) = E_sharp(D) − (1−λ)(E0 − D0) e^{−(D−D0)/w},  w = 0.01,  λ ∈ {1, 0.9, 0.75, 0.5, 0.25}

whose value at the threshold is `E_λ(D0) = D0 + λ(E0−D0)`, i.e. `δ = λ D0/(1−D0)` and
`f_c = β(1−D0)/(λ D0)` — a clean `1/λ` law that the script must reproduce numerically.
`λ = 1` is the sharp branch, `λ = 0` the extreme smooth one. K4 is graded at `λ ≥ 0.75`
(`f_c` within 5% of sharp ⇒ `λ ≥ 0.952`; so K4 fails for every `λ ≤ 0.9`).

## 7. Declared limitations (before the fact)

1. The disc is razor-thin; a finite thickness `h` is not modelled. It cannot change `R_out` by more
   than the geometry factor (`≲2%` at `R_out/R_d > 15`), but it does remove the razor-thin inner
   free boundary at `R_in ≪ R_d`, whose radius is quoted so the artefact is visible.
2. Baryons are a pure exponential disc for the 2-D part and a point mass for the light machinery
   (EVP1's own convention). The two are not mixed inside one number.
3. `D0` is evaluated at `z = 0`; the `H(z)/H0` rise is quoted as a scaling (`r_edge ∝ 1/(H/H0)`),
   not folded into the light comparison (EVP1's responses are built at `z = 0.3`/`0.03`).
4. No hydrodynamics, no growth, no supply model: the cold mass is whatever the static law plus the
   free boundary requires, exactly as in R2.
5. `eps` is not fitted here and `D0` is not fitted here; both are the record's values.
6. Exploratory algebra and the three-way check of the thin-disc field formula were run during
   setup, before this file was committed. The graded numbers below were not produced before it.
