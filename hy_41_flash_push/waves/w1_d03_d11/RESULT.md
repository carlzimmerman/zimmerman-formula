# D03 + D11 · The 2-D thin-disc obstacle, its free boundary, and the lensing break

30 December 2026, wave 1. Scripts: `w1_d03_thindisc_obstacle.py`, `w1_d11_light_and_ring.py`,
`w1_verdict.py`, `common_w1.py`; output `runs/*.json`, transcripts `run_d03.log`, `run_d11.log`,
`run_verdict.log`. Criteria frozen first in `FROZEN_CRITERIA.md` (with Addendum A0, also before the
graded run).
**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 and L\* FITTED; footings
canonical / alt never pooled; cold dark energy is a gravitating field component, never a particle.**
All numbers below are printed by those scripts (`python3 -B -W ignore`). Nothing is typed by hand
and no verdict is typed by hand: `w1_verdict.py` assembles it from the nine frozen kill tests.

---

## Answer

1. **The obstacle holds, in two dimensions, and it is now solved exactly — not reduced.** The
   coincidence set `{D ≥ D0}` is a **finite annulus**, `R_in ≈ 2–4 pc` and `R_out = 50.54 / 46.06 kpc`
   at `M_b = 1e10` for `eps = 0` (`51.75 / 47.16` with the action's `eps = 0.003`), canonical / alt,
   from the *exact in-plane field of a razor-thin exponential disc*, not from `G M(<R)/R²`. The exact
   2-D geometry lengthens `R_out` by **+0.8 % / +1.0 %** at
   `M_b = 1e10`, and by up to +8 % for a disc with `R_d = 6 kpc` (`R_out/R_d = 8.7`).
   Every free-boundary point is a **regular point**: `τ_B = |∂_R D| R_out/D0 = 0.95–1.03`,
   the coincidence set has density **0.489** in a ball of radius `0.1 R_out` (i.e. ½), the second
   derivative jumps by a **finite** `J₂ = 0.98`, and `D − D0` vanishes **linearly** (fitted exponent
   **1.037**, not 2). A non-axisymmetric run (`m = 2`, 30 % mass distortion) keeps the level set a
   smooth closed curve: `|∇D| ≥ 1.35e-3 kpc⁻¹` everywhere on it, with a median curvature radius of
   51.7 kpc. The free boundary is regular because it sits at 15–17 `R_d`, where any baryonic
   asymmetry is diluted by the monopole: the 30 % mass quadrupole moves `R_out` by only ±0.13 kpc.
2. **D11's `1/√(R²−r_edge²)` ring is wrong, and it is wrong for a reason that is a theorem, not a
   choice.** At the outer boundary `D` must be **continuous** (`|D_in/D_out − 1| = 3.0e-6`), so
   `g_c` is continuous, so there is **no surface layer**. A delta shell at `r_edge` would need
   `M_shell = +12.50 M_b` *and* an interior cold mass of `−12.50 M_b`. The exact solution puts
   **1.06 %** of the cold mass in the outer 1 % of `r_edge` and 10.6 % in the outer 10 %. The
   predicted convergence is a **break/slope change**, not a ring:
   `ΔΣ ∝ R^{-0.5}` inside and `R^{-2.00}` outside, with `ΔΣ(2 r_e)/ΔΣ(r_e) = 0.253`.
3. **The amplitude is a zero-parameter number and it is large enough to matter:**
   `ΔΣ(r_e) = 16.75 M_⊙/pc²` (canonical) / `20.26` (alt), **independent of `M_b`** — 15.96, 16.75,
   16.30 across a decade in mass on canonical. `r_edge ∝ M_b^{0.5000}` exactly (fitted 0.50000 on
   both footings).
4. **The `12.4878` shell mass is a floor, not a prediction.** It is `(1−D0)/D0 = 12.4953` times the
   enclosed-baryon factor `β = 0.99940` — i.e. it is the *Plummer geometry* value of a *total* cold
   mass, not a shell. With the action's `eps = 0.003` it becomes **13.1122 (+4.94 %)**; the exact
   identity is `f_c = β/δ` with `δ = E(D0)/D0 − 1`, and any smoothing that lowers `E(D0)` raises
   `f_c` without bound: `f_c = 12.4953/λ` for a smoothing that keeps the fraction `λ` of the sharp
   branch at the threshold (`λ = 0.9 → 13.88`, `0.75 → 16.66`, `0.5 → 24.99`). The action's
   `eps = 0.003` is exactly `λ = 0.953`.
5. **Observation.** Substituting the D03 mass profile into EVP1's own response matrices:
   WLS1's far/near light `Q = 0.2972` (canonical) / `0.2724` (alt) against the measured
   **0.3695 / 0.3670 ± 0.10** — **0.7σ / 0.9σ**, where the law gives `0.971` (4.7σ) and baryons
   alone `0.190`. EVP1 part 6 goes from `p6 = 2.37` (FAIL) to **`p6 = 0.35` (PASS)**.
   But the same edge **wrecks EVP1 part 7**: `χ² = 604.3 / 607.3` against the line **73.68**
   (the law: 127.0 / 95.1). A scan of the edge scale shows why: part 6 wants `k ≈ 1 × r_e` and
   part 7 wants `k ≈ 10–30 × r_e`; there is **no single edge that meets both**.
6. **Verdict, assembled by `w1_verdict.py` from the frozen tests:**
   **`OBSTACLE HOLDS, RING WRONG`** — `edge matches WLS1's lone-galaxy light; but does NOT mend
   G11a's printed light`. Kill tests: K1 PASS, K2 PASS, K3 **FAIL**, K4 **FAIL**, K5 **FAIL**,
   K6 PASS, K7 PASS, K8 **FAIL**, K9 PASS.

---

## 1. What was set up (part a)

### 1.1 The static law, exactly as FTC2 writes it

    g_N = g²/(a0+g) − eps·g ,      D = g_c/a0 = g/(a0+g) + eps·g/a0 ,      D0 = 0.0741 H(z)/H0
    solved for g by  (1−eps) g² − (eps·a0 + g_N) g − a0 g_N = 0 .

`eps = 0.003`, `D0 = 0.0741` at `z = 0`. Both footings `a0 = 2888.294 / 3490.529 (km/s)²/kpc`.

### 1.2 The 2-D thin disc, and why it is genuinely 2-D

Razor-thin exponential disc, `Σ_b = (M_b/2πR_d²) e^{−R/R_d}`, `R_d = 3.0 (M_b/1e10)^{0.3} kpc`.
Its in-plane field is the exact 2-D convolution with the point-mass kernel, equivalently
`g_R = −2πG ∫ k J₁(kR) S̃(k) dk`. Three independent evaluations are printed:

| check | result |
|---|---|
| Hankel representation vs Freeman (1970) closed form | max rel. err **1.19e-9** over `R = 1…30 kpc` |
| 2-D FFT convolution vs Freeman on a 1024² grid | 1.6e-2, 9.7e-3, 1.6e-2, 2.9e-2 at `R = 6,12,30,50` kpc |
| local 2-D Poisson test `(1/R)d(Rg)/dR ÷ (−2πGΣ)` | −0.364, −0.201, −0.022, **+0.286** at `R = 1.5,3,6,12` kpc |

The last row is the point: **there is no local 2-D Poisson equation for a thin disc's in-plane
field**, so the 1-D radial reduction that used `g_N = G M(<R)/R²` was replacing the disc's field by
a sphere's. And because the disc is axisymmetric, `∇Φ` and `∇Φ_N` are both radial, hence parallel,
hence `g_N = mu(g/a0) g` is **exact pointwise** (`mu∇Φ = ∇Φ_N ⇒ div(mu∇Φ) = div∇Φ_N`, i.e. the AQUAL
equation itself). No PDE solve is needed and none is approximated.

### 1.3 The free boundary of an exponential disc (eps = 0.003)

| `M_b` | `R_in` | `R_out` canonical | `R_out` alt | spherical (point mass) canon / alt | `𝒢` canon / alt |
|---|---|---|---|---|---|
| 1e9 | 0.0042 kpc | **16.60 kpc** | **15.18 kpc** | 16.233 / 14.766 | 1.0457 / 1.0570 |
| 1e10 | 0.0028 | **51.75** | **47.16** | 51.332 / 46.694 | 1.0163 / 1.0199 |
| 1e11 | 0.0020 | **162.83** | **148.22** | 162.326 / 147.660 | 1.0062 / 1.0076 |

`𝒢 ≡ g_N(R_out) R_out²/(G M_b)` — the geometry factor, 1 for a point mass. With `eps = 0`:
`R_out = 50.54 / 46.06 kpc` at 1e10 and `158.98 / 144.72` at 1e11.
`R_d` scan at `1e10` (canonical, eps = 0): `R_out = 50.155, 50.212, 50.294, 50.401, 50.537,
50.915, 52.127 kpc` for `R_d = 1, 1.5, 2, 2.5, 3, 4, 6 kpc`; `𝒢` runs `1.00180 → 1.08211`.
The edge identity `g_N(R_out) = a0(E(D0) − D0)` is satisfied to better than **5e-13 relative** in every row.

**The coincidence set is an annulus, and the inner boundary is real in axisymmetry.** At `R = 0` the
radial field vanishes by symmetry, so `D(0) = 0 < D0` for *any* axisymmetric disc, thin or thick.
The inner free boundary sits where `g_R` first reaches `a0 D0²/(1−D0)`: `R_in = 4.2 / 5.2 pc` at
`1e9`, `2.8 / 3.5 pc` at `1e10`, `2.0 / 2.4 pc` at `1e11`. It is a more-than-four-decade-wide annulus and
both of its boundaries are regular points. A finite disc thickness would move `R_in` in by the
extra central pull but cannot remove it.

### 1.4 Caffarelli-type regularity (all measured, none assumed)

| diagnostic | definition | measured |
|---|---|---|
| transversality `τ_B` | `|∂_R D| R_out/D0` at the boundary | **0.95 – 1.03** (all 12 disc rows) |
| coincidence-set density `δ_B` | fraction of a ball of radius `0.1 R_out` centred on the boundary that lies inside `Ω` | **0.4893** (3-D sphere; ½ up to the `O(ε/R)` correction) |
| second-derivative jump `J₂` | `|[∂_R g]| R_out/g_edge` | **0.9615** (eps=0) / **0.9824** (eps=0.003) |
| continuity of `D` | `|D_in/D_out − 1|` at `R_out` | **2.96e-6** |
| non-degeneracy `p_nd` | fitted exponent of `D − D0` vs `R_out − R` over `R_out−R ∈ [10⁻²,10⁻¹] R_out` | **1.036 – 1.039** |
| level set, non-axisymmetric | `m = 2`, `a₂ = 0.30`, exact FFT field, 1024² grid | `R_level = 51.753 ± 0.130 kpc` (51.44–51.98), median curvature radius 51.7 kpc, `|∇D| ≥ 1.345e-3` (median 1.374e-3), `δ_B = 0.483 / 0.504` |

Reading: this is the classical picture with the exponent changed as the mathematics requires. For
the classical obstacle `u ≥ φ`, `u − φ` grows like `r²` at a regular point; for a **gradient**
constraint `D ≥ D0` the crossing is `D − D0 ∝ (R_out − R)` — `p_nd = 1`, measured 1.037. Because
`|∇D| ≠ 0` on the boundary, both `Ω` and its complement have full density ½ at every boundary point
(**no cusp, no thin tent**), and `Φ` is `C^{1,1}` with a *finite* jump in the second derivatives
(`J₂ ≈ 1`), exactly as Caffarelli's theorem gives for the classical problem. The non-axisymmetric
run confirms the boundary is a smooth closed curve (median curvature radius equal to `R_out`) with
the hollow interior; the 30 % mass quadrupole moves `R_out` by only ±0.25 %, a factor ≈ 100 smaller
in fractional terms than the baryon quadrupole, because the level set lives at 15–17 `R_d`. On alt
one ray shows a 5σ dip
(`R = 46.30` kpc) and a local curvature radius of 9.5 kpc; `|∇D|` there is still `1.49e-3`, so
regularity is untouched, but that one feature is reported rather than smoothed over.

**What is *not* determined in 2-D, and this matters.** In a razor-thin disc the field fixes the
*enclosed* mass, not the radial distribution of the cold component. A non-negative least-squares
inversion of the exact thin-disc kernel recovers an exponential surface density only to a 62 %
residual (run during setup), because the kernel has a large near-null space on the inner cells.
So the free boundary is exactly determined in 2-D and the cold **profile is not**; the energy
principle (the obstacle problem proper) is what would select it, and that is not solved here.
The profile-dependent numbers in §3 are therefore taken from the spherical reduction, which is the
record's own model (`gn = G M/r²` in `evp1_lib.extra`), with the 2-D result supplying the edge
radius and its ≤ 2 % geometry correction.

---

## 2. Is `12.4878` robust? (part c) — no, and the reason is an identity

### 2.1 The identity

At the free boundary the total pull is `g = a0 E` and the calm pull is `g_c = a0 D0`, so

    g_N(R_out) = a0 (E(D0) − D0) ,      f_c ≡ M_c,tot/M_b = a0 D0/g_N(R_out) · β = β/δ ,
    δ ≡ E(D0)/D0 − 1 ,                  β ≡ M_b(<R_out)/M_b .

The sharp branch gives `E0 = D0/(1−D0)` ⇒ `δ = 0.080030` ⇒ `f_c = β(1−D0)/D0 = 12.4953 β`.
The record's `12.4878` is exactly `12.4953 × 0.99940`, i.e. `β` for the Plummer baryons of
`door02_obstacle_edge.py` at `b = 1.0022 kpc`, `r_e = 50.09 kpc`. It is a **total** cold mass, not
a shell — and it is the *floor* of the family, because FTC2 allows any `E(D0) ∈ [0, E0]` and
positivity of the baryon pull requires `E(D0) ≥ D0`.

### 2.2 eps = 0.003

`E(D0) = 0.079751` (the correct inverse of `D = E/(1+E) + eps E`, verified by round trip),
`δ = 0.076265`, `f_c = 13.1122` — **+4.94 %**. `R_out` grows by **+2.44 %** at every mass
(`50.110 → 51.332 kpc`, `45.583 → 46.694`, `158.461 → 162.326`, `144.145 → 147.660`).
Full scan (canonical and alt identical, since `δ` is `a0`-free):

| eps | 0 | 1e-4 | 3e-4 | 1e-3 | **3e-3** | 1e-2 | 3e-2 |
|---|---|---|---|---|---|---|---|
| `g_N,edge/a0` | 0.005930 | 0.005921 | 0.005902 | 0.005837 | **0.005651** | 0.005008 | 0.003231 |
| `δ` | 0.080030 | 0.079904 | 0.079652 | 0.078772 | **0.076265** | 0.067588 | 0.043602 |
| `f_c` | 12.4953 | 12.5150 | 12.5545 | 12.6949 | **13.1122** | 14.7956 | 22.9349 |
| `r_edge(1e10)/r_edge(eps=0)` | 1.0000 | 1.0008 | 1.0024 | 1.0080 | **1.0244** | 1.0882 | 1.3548 |

### 2.3 Smoothing `E(D)` at `D0`

Family `E_λ(D) = E_sharp(D) − (1−λ)(E0−D0) e^{−(D−D0)/w}`, `w = 0.01`, so `E_λ(D0) = D0 + λ(E0−D0)`:

| λ | 1 | 0.95 | 0.9 | 0.75 | 0.5 | 0.25 |
|---|---|---|---|---|---|---|
| `f_c` measured | 12.4953 | 13.1529 | 13.8836 | 16.6604 | 24.9906 | 49.9811 |
| `(1−D0)/(λ D0)` | 12.4953 | 13.1529 | 13.8836 | 16.6604 | 24.9906 | 49.9811 |
| `r_edge(1e10)` kpc | 50.11 | 51.41 | 52.82 | 57.86 | 70.87 | 100.22 |

The `1/λ` law is reproduced to all four printed decimals, and `eps = 0.003` is identical to
`λ = 0.953`. **K3 and K4 both fail**: the `eps` shift is **+4.94 %** against the frozen 2 %, and in
the graded smoothing set (Addendum A0 grades `λ ≥ 0.75`) even the mildest case, `λ = 0.95`, shifts
`f_c` by **+5.26 %**, already past the frozen 5 %; at `λ = 0.75` it is **+33.3 %**.
The number `12.4878` therefore survives only if (i) `eps` is set to zero *and* (ii) the sharp branch
is taken exactly at the threshold *and* (iii) the baryons are the record's Plummer sphere.

### 2.4 Is there a shell at all? No — and this is a theorem

If the cold mass at `R_out` were a delta layer with nothing inside, then
`g_c(R_out⁻) = 0 ≠ a0 D0`, contradicting `D = D0` inside; continuity of `D` at the *outer* boundary
(`|D_in/D_out − 1| = 2.96e-6`, measured) forces `M_shell = −M_interior`. The script prints the
required numbers: `M_shell = +12.4953 M_b` **and** `M_interior = −12.4953 M_b`. The exact solution
instead distributes the cold mass in a `ρ_c ∝ r^{-2}` cusp out to `R_out`:
**`A_ring ≡ M_c(r > 0.99 R_out)/M_c,tot = 0.0106`** (0.0104 at eps = 0) and `A_{10 %} = 0.1055`.

---

## 3. The projected convergence (part b)

Fiducial lensing: `Σ_crit(z_l = 0.2, z_s = 1.0) = 2615.6 M_⊙/pc²` (flat ΛCDM, `H0 = 67.4`).
`Σ_tot = Σ_b` (exponential disc) `+ Σ_c` (line of sight through the exact spherical `ρ_c`)
`+ Σ_ring` (R2's delta shell, carried as a **testable alternative**, never added to the answer).

### 3.1 The break, not the ring

| `M_b` | `r_e` (canon) | `ΔΣ(r_e)` | `ΔΣ(2r_e)` | ratio | `dlnΔΣ/dlnR` in / out | `ΔΣ` peak | at | `κ` peak |
|---|---|---|---|---|---|---|---|---|
| 1e9 | 16.23 kpc | **15.96** | 4.15 | 0.260 | −0.53 / −2.00 | 52.85 | 2.38 kpc | 0.020 |
| 1e10 | 51.33 | **16.75** | 4.24 | **0.253** | −0.56 / −2.00 | 106.62 | 3.60 | 0.041 |
| 1e11 | 162.33 | **16.30** | 4.26 | 0.261 | −0.50 / −1.38 | 174.34 | 7.56 | 0.067 |

alt: `ΔΣ(r_e) = 19.81, 20.26, 20.21`; ratios 0.252, 0.252, 0.255; peaks 58.48, 119.59, 193.14 at
2.31, 3.48, 7.12 kpc; `κ` 0.022, 0.046, 0.074. **`ΔΣ(r_e)` is independent of `M_b`** because
`M_c,tot ∝ M_b` and `r_e² ∝ M_b`: 15.96 / 16.75 / 16.30 on canonical over a decade.

The `ΔΣ` **maximum is not at `r_e`** — it sits at 2.4–7.6 kpc, the baryon scale
(fitted `r_peak ∝ M_b^{0.2505 / 0.2445}`). The edge shows as a **slope break**: `ΔΣ ∝ R^{-0.5}`
inside, `R^{-2.00}` outside, a factor `0.253` drop between `r_e` and `2 r_e`. `κ` at the edge itself
is tiny (`Σ_c(0.99 r_e) = 1.20 / 1.45 M_⊙/pc²`), so a ring-shaped `Σ` spike is not what the exact
solution has.

### 3.2 R2's sharp ring, quantified

With `M_shell = 12.4878 M_b` in a delta at `r_e`:

| `M_b` (canonical) | `Σ_ring(0.99 r_e)` | `κ` there | `Σ_ring(0.9 r_e)` | `ΔΣ` at `r_e` |
|---|---|---|---|---|
| 1e9 | 889.4 M_⊙/pc² | 0.340 | 287.8 | diverges negative |
| 1e10 | 2746.3 | **1.050** | 888.8 | −8.0 at the last bin |
| 1e11 | 8896.4 | **3.401** | 2879.2 | −6.0 |

So the sharp ring is a **super-critical lens** (`κ = 1.05` at `1e10`, `3.40` at `1e11`) sitting in a
`1/√` cusp, and it makes `ΔΣ` diverge *negatively* at the edge. That is not a small correction to
the exact answer: it is 2300× the exact `Σ_c` at the same radius, and the light machinery prefers
the exact edge to it by 2.2σ on `Q` and by 331 in `χ²` (§4). D11's ring, as written in
`NEW_RESULTS.md` R2, is dead — not by a bad fit but by the negative interior mass it needs (§2.4).

---

## 4. The two observational comparisons (part b)

Computed in the record's **own** machinery: `evp1_lib.py` and `nwt33_lib.py` imported read-only, the
law reproduced to `χ² = 127.02 / 95.08` and `Q = 0.9714 / 0.9712` (record: 127.0 / 95.1 and "the
law = 1"), then the D03 profile `M_c(<r)` substituted into the same response matrices
`RESP[foot]`. `Q` = far (300–1000 kpc) over near (45–300 kpc) light; `p6 = |zs|/2` exactly as
`evp1_lib.grade` computes it; `χ² = L.krr(m)` against the line **73.68**.

| model | `Q` canon | `p6` canon | `χ²` canon | `Q` alt | `p6` alt | `χ²` alt |
|---|---|---|---|---|---|---|
| M1 the law, no edge | 0.9714 | 2.37 (zs −4.74) | 127.02 | 0.9712 | 2.38 | 95.08 |
| M2 baryons only | 0.1900 | 0.88 | 1445.92 | 0.1888 | 0.87 | 1445.92 |
| **M3 D03 edge, eps = 0** | 0.2915 | 0.37 | 622.71 | 0.2677 | 0.48 | 625.17 |
| **M4 D03 edge, eps = 0.003** | **0.2972** | **0.35** | 604.30 | **0.2724** | **0.46** | 607.31 |
| M5 R2 delta shell | 0.5874 | 0.97 | 935.06 | 0.5411 | 0.79 | 919.28 |
| *WLS1 measured* | *0.3695* | | | *0.3670* | | |

**WLS1 (K7: PASS).** The edge moves the predicted far/near light from 0.971 to 0.297 / 0.272, against
0.369 ± 0.10 — **0.7σ / 0.9σ**. Part 6 flips from FAIL (2.37) to PASS (0.35). This is the first time
the December halo edge has been *graded* on the lone-galaxy light rather than asserted: the D03
`r_edge ∝ √M_b` puts the model's light exactly where WLS1 measures it, with no fitted number
(the only inputs are `a0`, `D0`, `M_b`).

**How decisive is that? Two honest caveats.** (i) The `eps = 0` edge gives `Q = 0.2915 / 0.2677` and
`p6 = 0.37 / 0.48`, so the pass does not depend on `eps`. (ii) R2's delta shell also slips under
`p6 ≤ 1` on canonical (`p6 = 0.97`) because it puts its mass at `45–160 kpc`, i.e. mostly in the near
annulus; it is the far annulus that discriminates, and there its `Q = 0.5874 / 0.5411` is **2.2σ /
1.7σ** from 0.37 against the exact edge's 0.7σ / 0.9σ, with part-7 `χ²` 935 / 919 against 604 / 607.
So WLS1's far/near ratio *prefers* the exact edge to the shell but does not by itself exclude the
shell; what excludes the shell is §2.4 (it needs a negative interior mass), and the light comparison
is consistent with that. It is also worth saying that the pass is not a fit: nothing in `Q` was
adjusted — `D0`, `a0`, `M_b` and the free-boundary condition fix it.

**EVP1 part 7 (K8: FAIL).** The same edge raises `χ²` from 127.0 / 95.1 to **604.3 / 607.3** against
the line 73.68. Gate G11a's printed light wants *more* mass at 0.5–2.7 Mpc; the edge removes it.
That is not a defect of the computation — it is the p6-vs-p7 incompatibility of EVP1 R1 seen
geometrically, and the edge-scale scan makes it quantitative:

| `k` (`r_edge × k`) | 0.3 | 1 | 2 | 3 | 5 | 10 | 30 |
|---|---|---|---|---|---|---|---|
| `Q` canonical | 0.193 | **0.297** | 0.502 | 0.677 | 0.909 | 1.058 | 1.049 |
| `p6` canonical | 0.86 | **0.35** | 0.61 | 1.34 | 2.17 | 2.62 | 2.60 |
| `χ²` canonical | 1060 | **604** | 358 | 247 | 153 | 121 | 109 |
| `p6` alt | 0.86 | **0.46** | 0.36 | 1.07 | 1.98 | 2.63 | 2.65 |
| `χ²` alt | 1060 | **607** | 351 | 234 | 135 | 101 | 92 |

Part 6 is met for `k ≤ 2`; part 7 needs `k ≳ 5` and never reaches 73.68 even at `k = 30`
(`χ² = 109 / 92`, better than the law's 127 / 95 but still over the line). **The two data sets want
halo edges that differ by a factor 5–10.** D03 cannot be credited with mending part 7, and it should
not be blamed for it either: the edge scale that part 6 selects is the one the free boundary
predicts.

---

## 5. The observational falsifier recipe (D11, repaired)

Stack **isolated** lenses — no companion of ≥ 0.1 M\* within 3 Mpc and 500 km/s (ENV2's criterion),
`z ≈ 0.1–0.3`, masses from stellar + gas — in 0.5-dex bins of `M_b` from `1e9` to `1e11`, and measure
`ΔΣ(R)` (or `γ_t = ΔΣ/Σ_crit`) from `0.3 r_e` to `3 r_e`. Five numbers to test against:

1. **Break radius.** `r_e = 50.1 / 45.6 kpc × (M_b/1e10)^{1/2} × (H0/H(z))` (51.3 / 46.7 with the
   action's `eps = 0.003`), i.e. **45.2 / 41.1 kpc**
   at `z = 0.2` (`H/H0 = 1.109`). Fitted exponent must be `0.500 ± 0.02` (measured here: **0.50000**
   on both footings). A break at a fixed radius, or no break, kills D03.
2. **Slope change.** `dlnΔΣ/dlnR = −0.50` inside and `−2.00` outside; `ΔΣ(2r_e)/ΔΣ(r_e) = 0.253`.
   An NFW ordinary halo has no such break (its `ΔΣ` declines logarithmically), and the law without
   an edge has slope −0.5 all the way out — so this separates D03 from both.
3. **Amplitude at the break, zero free parameters.** `ΔΣ(r_e) = 16.75` (canonical) / `20.26` (alt)
   `M_⊙/pc²`, **independent of `M_b`** (15.96, 16.75, 16.30 across a decade). With `Σ_crit` above
   that is `γ_t(r_e) = 6.4e-3 / 7.7e-3`. A stack of `10⁵` lenses reaches this (WLS1's own sample is
   145,540 galaxies and resolves `Q` to ±0.10).
4. **WLS1 statistic.** far/near `= 0.297 / 0.272` against the measured `0.37 ± 0.10`; the law gives
   `0.971` (4.7σ), baryons alone `0.190`.
5. **What must be absent.** No `1/√(R²−r_e²)` cusp: `Σ` at `0.99 r_e` must be `1.2 / 1.4 M_⊙/pc²`,
   not the `2746 / 3019 M_⊙/pc²` (κ ≈ 1) that R2's shell demands; and no more than ~1 % of the cold
   mass in the outer 1 % of `r_e`. A detected ring carrying ≥ 30 % of the halo mass kills the exact
   solution as computed here (K5).

**Kill lines for the observer.** (i) No break at `r_e ∝ M_b^{1/2}` in a stack of ≥ 10⁴ isolated
lenses at 3σ; (ii) `ΔΣ(r_e)` off `17 / 20 M_⊙/pc²` by more than a factor 2 at fixed `M_b`;
(iii) a ring. Any one of the three closes D11 on this reading. If instead the break and the
amplitude come out as above, D11 becomes the record's first *positive* prediction with no fitted
number beyond `a0`, `eps` and `D0`.

---

## 6. Deviations from the frozen criteria, and limits

1. **`Σ_c` from the spherical reduction, not from the thin-disc inversion.** FROZEN §4 asked for the
   thin-disc inversion `Σ_c = H⁻¹(g_c)`. It is ill-posed: a non-negative least-squares inversion of
   the exact kernel recovers a known exponential surface density only to a 62 % relative residual,
   because the in-plane field of a thin disc constrains the *enclosed* mass, not the radial
   distribution. So the free boundary is exact in 2-D (§1) and the profile-dependent numbers (§3)
   use the spherical `ρ_c`, which is the record's own model, with the 2-D `R_out` correction
   (+0.8 %/+1.0 % at `1e10`) quoted. This deviation is recorded here, not hidden.
2. **Baryons**: exponential disc for §1, point mass for §3/§4 (EVP1's own convention). The two are
   never mixed inside one number.
3. **`R_d`** is a fiducial `3.0 (M_b/1e10)^{0.3} kpc`; the `R_d` scan (§1.3) shows every conclusion
   is insensitive to it except `𝒢`, which reaches 1.08–1.10 only at `R_out/R_d < 9`.
4. **`D0` at `z = 0`.** The `H(z)/H0` rise enters as `r_e ∝ 1/(H/H0)`; at `z = 0.2` the edge is
   9.8 % smaller. EVP1's responses are built at `z = 0.3`/`0.03` and this is not folded in, so the
   §4 numbers are the `z = 0` values compared against `z ≈ 0.1–0.3` data — a ≤ 10 % bias on `r_e`,
   which moves `Q` by about half that.
5. **The 2-D energy principle is not solved.** The cold density profile in the razor-thin disc is
   underdetermined by the force balance alone; the obstacle problem's minimisation is what selects
   it. What *is* exact in 2-D is the free boundary, its topology (annulus), and its regularity.
6. **The inner boundary is a razor-thin / axisymmetry feature.** `D(0) = 0` holds for any axisymmetric
   disc, so a two-to-four-parsec hole is structural, not numerical; a finite thickness or a
   non-axisymmetric centre would change its radius but not its existence.
7. **`eps` is not fitted here and `D0` is not fitted here.** Both are the record's values.
8. **One program, no blind repetition.** The part-7 and part-6 grades reuse EVP1's stored response
   matrices, which were built for the law's own profile family; substituting a different `M_c(<r)`
   into them is legitimate (that is what they are for) but has never been checked against a
   blind second program.
9. **D03's own kill line is partly vindicated and partly fatal to R2.** *"If the transition at D0 is
   smooth (no jump in E(D)), the shell mass is not 12.49 M_b and the sharp-ring prediction is
   wrong"* — `E(D)` is a *continuous, kinked* function at `D0` with `dE/dD = 1/eps` there, the shell
   is not a shell, and the sharp-ring prediction is wrong. What survives is the free boundary
   itself, the `√M_b` scaling, and the break amplitude.

---

Termination line: D03 + D11; information only; adopts nothing; changes no gate word; kappa = 1/2,
5.41 and L\* FITTED; footings never pooled; cold dark energy is a gravitating field component,
never a particle.
