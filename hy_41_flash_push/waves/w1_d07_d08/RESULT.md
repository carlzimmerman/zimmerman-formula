# D07 + D08 RESULT: the coincidence set's shape is the field's, not a free lenticular — and the settling rate is not the meeting rate

2026-12-30. Doors `../../OPEN_DOORS.md` **D07** (quadrature-domain / Monge–Ampère shape) and **D08**
(Wasserstein / JKO settling). Criteria `FROZEN_CRITERIA.md` in this folder, written before any
graded number. Scripts `d0708_common.py`, `d0708_controls.py`, `d07_shape.py`, `d08_jko.py`.
Outputs `runs/d07_shape.out`, `runs/d08_shape.json`, `runs/d08_jko.out`/`.json`.
**Information only. Adopts nothing. Moves no gate word. κ = ½, 5.41 and L\* FITTED. Footings
canonical / alt never pooled. Cold dark energy is a gravitating field component, never a particle.**
Every number below comes from a script in this folder under `python3 -B -W ignore`.

---

## 0. What this is not (the SYN7 distinction, kept)

`SYN7 RESULT.md:62` tested Monge–Ampère **as a source of the law** (`det Hess Φ = ρ` ⇒ `g ∝ M^{1/3}`,
no `1/r`) and read FAILS. That is accepted here and not re-run, and nothing below is used to
defend or repair the law. `SYN7 CANDIDATES.md:15` named the other use — *"optimal transport and one
Monge–Ampère step to SETTLE the cold component, not as a source of the law"* — and never ran it.
This folder runs exactly that use. The law is an input; only **shape** (D07) and **settling** (D08)
are on trial. A shape statement can fail. It can never promote the law.

`H051 M003` (Caffarelli free boundary, written for the older G132 two-zone transition) and
`H051 M009` (Wasserstein/JKO, written for the older phantom/dust model) are executed here for the
first time on the FTC2 static reduction.

---

## 1. D07 (a) — the obstacle / quadrature structure, and h\*

### 1.1 Four exact statements (derived, then checked numerically)

With `g = −∇Φ`, `∇·(μ(|∇Φ|/a0)∇Φ) = 4πGρ_b`, `μ(x) = x/(1+x)`, `g_c = (1−μ)g`, `D = g_c/a0`:

- **S1 `D ≡ μ` identically.** `g_c = g − g_N` and `g_N = g²/(a0+g)` give `D = g/(a0+g) = μ`.
  So the coincidence set is `Ω = {D ≥ D0} = {μ ≥ D0} = {|∇Φ| ≥ x0 a0}` with
  `x0 = D0/(1−D0) = 0.08002…` — a **gradient-constraint (thin-obstacle) set**, whose boundary is a
  level set of the field magnitude, not of the potential. Machine-checked (`C5`, `|D−μ| = 0`).
- **S2 the cold mass is a boundary functional** (the quadrature-domain property):
  `ρ_c = −∇·[(1−μ)∇Φ]/(4πG)`, so for any domain ω
  `M_c(ω) = −(1/4πG)∮_{∂ω}(1−μ)∇Φ·n dS`.
  Checked on the well-resolved cylinder ω = {R < 10 kpc, |z| < 1.1 kpc}: volume integral
  `1.7544e10 M_sun` vs boundary flux `1.7544e10 M_sun`, **ratio 1.00000**. The interior profile is
  not the carrier; the boundary is.
- **S3 the column deficit.** For a layer thin against the field's variation,
  `Σ_c(R) = Σ_b(R)(1/μ₀ − 1)`, `μ₀ = μ(|g(R,0)|/a0)`. The slab part of the exact solution obeys it;
  the full solution exceeds it by a factor 1.33 / 1.31 (canonical / alt) because of the radial
  "floor" below.
- **S4 the coincidence set is not a layer.** `D` at the Sun is 0.62 (canonical) / 0.59 (alt) and
  only falls to `D0` at `r_edge = 114 / 103 kpc` — see `D(R0,z) = 0.625 / 0.528 / 0.501` at
  z = 1.1 / 8 / 16 kpc. The **coincidence set is the whole galactic volume**, so "the shape of the
  coincidence set" cannot mean a disc layer; the *cold mass* is what has a thickness.

### 1.2 The solver, and its controls (`d0708_controls.py`)

Axisymmetric finite-volume Picard solve of the exact AQUAL equation on a (R, |z|) grid, with the
correction carried on top of the **exact Newtonian potential of the same baryon model** (Bessel ×
vertical-Green's function), so the boundary condition on the correction is harmless. Controls:

| control | result |
|---|---|
| C1 Newtonian Plummer `g_R` vs `G M(<R)/R²` | 1.8 % worst |
| C2 spherical law `g = law(g_N)`, both footings | 1.4 % worst |
| C3 Newtonian finite-thickness disc `g_R` vs an independent Bessel quadrature | 0.8 % worst |
| C4 AQUAL sheet jump `g_z(0+) = 2πGΣ_b/μ` | 2.2 % / 2.5 % |
| C5 `D = μ`; boundary at `|g| = a0D0/(1−D0)` | machine / 2 % |
| C6 `dz` halved: `h*` moves 2.0 %; `dR,dz` both halved: 1.8 %; box ×1.5: `K_z(1.1)` moves 0.26 % | PASS |

**Accuracy claim: 1–2 % radial, ≈3 % vertical.** A spherical-reference version was tried first and
rejected: it gave a vertical force that *grew* with z (14 % high at 2 kpc), which is why the
reference is the exact Newtonian field of the model.

### 1.3 Numbers (MW baryons: Σ\*(R0) = 33.06, gas 13.20 ⇒ Σ_b(R0) = 47.87 M_sun/pc², R_d = 2.64,
h\* = 0.30 kpc, bulge 1e10 Hernquist; 267 × 320 grid; both footings)

| | canonical | alt |
|---|---:|---:|
| `|g|/a0` at the Sun; `μ = D`; `1/μ−1` | 1.631; 0.6199; 0.6131 | 1.411; 0.5853; 0.7085 |
| `V_c(R0)` of the model | 195 km/s | 195 km/s |
| `r_edge` (spherical law, `M_b = 5.14e10`) | 114 kpc | 103 kpc |
| `ρ_c` in the plane at the Sun | **90.1 M_sun/pc³** | 104.0 M_sun/pc³ |
| `Σ_c` (total, at R0) | **75.7 M_sun/pc²** | 85.1 M_sun/pc² |
| `Σ_c(<1.1 kpc)` | 39.0 M_sun/pc² | 44.6 M_sun/pc² |
| **`h*` = Σ_c/(√(2π)ρ_c(0))** | **0.335 kpc** | **0.327 kpc** |
| `h50` (half the cold column) | 1.425 kpc | 1.375 kpc |
| `K_z(1.1)/(2πG)` vs the four star-count rows 66.4 ± 2.2 | **88.3 (9.95 σ)** | **93.5 (12.32 σ)** |
| 43-row χ² (E1 / E2), no fitted parameter | 142.2 / 118.9 | 216.7 / 180.3 |

**Predicted vertical pull `K_z(z)/(2πG)` at the Sun, M_sun/pc²** (a curve for Gaia DR4, not just the
one measured point):

| z (kpc) | 0.10 | 0.25 | 0.50 | 0.75 | 1.10 | 1.50 | 2.00 | 3.00 | 4.00 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical | 30.5 | 59.4 | 76.8 | 83.1 | **88.3** | 92.9 | 97.7 | 104.7 | 108.9 |
| alt | 32.2 | 62.8 | 81.2 | 88.0 | **93.5** | 98.5 | 103.8 | 111.5 | 116.2 |

The curve keeps **rising** with z — the disc's slab field plus the thick cold floor — while the
measured value at 1.1 kpc is the only point the record has. The measured point sits 10–12 σ below
the prediction on the record's own baryons.

### 1.4 `h*` and its error bar

Model family (K7a, 3 `R_d` × 5 `h_*` × bulge on/off = 30 models, per footing, never pooled), on a
267 × 320 grid, 21 min:

| | `h*` median | 16–84 % band | spread | n |
|---|---:|---|---:|---:|
| canonical | **0.360 kpc** | [0.289, 0.467] | ×1.62 | 30 |
| alt | **0.351 kpc** | [0.282, 0.456] | ×1.62 | 30 |

**`h* = 0.36 +0.10/−0.07 kpc (canonical), 0.35 +0.10/−0.07 kpc (alt)** — inside the pre-registered
factor-3 spread, so it is a prediction, not an unconstrained number.

The three thickness measures disagree by a factor 4 and that is the physical statement:
`h* = Σ_c/(√(2π)ρ_c(0)) ≈ 0.33 kpc` (midplane-weighted), `h50 ≈ 1.4 kpc` (mass-weighted), and the
whole coincidence set reaches ~100 kpc. **R3's `h* = 2.82 kpc` is 8.5× the field's `h*`** and 2× its
`h50` — R3 imposed a Gaussian and read off the h that put the midplane at the round-halo 0.01
M_sun/pc³; the equation does not give that profile.

### 1.5 The vertical-pull test proper (K7c), and the R3 lenticular (K7b)

K7c: the exact shape lands **9.95 σ (canonical) / 12.32 σ (alt)** above the four star-count rows'
66.4 ± 2.2 — outside the pre-registered 3 σ line on **both** footings. The shape is disfavoured on
the vertical pull.

K7b was run as the "shape family" the criteria fixed: keep the field's own total cold column, put it
in a Gaussian of free scale h, and solve **the same equation** with that layer as an extra source;
ask which h reproduces 66.4 ± 2.2.

| h (kpc) | 0.10 | 0.25 | 0.50 | 0.80 | 1.20 | 1.80 | 2.80 | 4.00 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical | 199.3 | 199.2 | 195.6 | 178.0 | 154.2 | 131.4 | 112.5 | 102.1 |
| alt | 207.6 | 207.5 | 203.7 | 185.5 | 161.0 | 137.5 | 117.9 | 107.3 |

**No Gaussian scale in [0.1, 4] kpc reproduces 66.4 ± 2.2**; the pull falls with h but even at
h = 4 kpc it is 102.1 / 107.3 (16–19 σ high). The R3 lenticular does not survive: **K7b fires
against R3.** (Caveat, stated: this family *adds* the layer, so it can only over-predict; the exact
test of "replace" is the bound below.)

### 1.5b The sharp obstruction (`d07_bound.py`)

The cold component can only **add** to `|g_z|`. Hence the baryons-alone AQUAL value is a lower bound
on the prediction of *any* cold shape. Using only the observed baryons (Σ_b = 47.87 M_sun/pc²) and
the law's own slab identity `g_z(1.1) = 2πGΣ_b/μ`:

| | canonical | alt |
|---|---:|---:|
| Newtonian baryon `K_z(1.1)` | 46.0 | 46.0 |
| `|g|` at the plane (full AQUAL solve) | 1.631 a0 ⇒ μ = 0.6199 | 1.411 a0 ⇒ μ = 0.5853 |
| **lower bound `K_z(1.1) ≥`** | **74.1** | **78.5** |
| measured (four star-count rows) | 66.4 ± 2.2 | 66.4 ± 2.2 |
| errors above the measurement | 3.5 σ | 5.5 σ |
| μ the measurement needs | 0.7209 | 0.7209 |
| mismatch μ_needed/μ_speed | **1.16** | **1.23** |

**So no shape of the cold component can fit the vertical pull at the Sun**: the baryons alone,
under the law, already overshoot the measured value by 12 % / 18 %. The failure is in the vertical
response of the law at the observed baryon column (μ = 0.62 from the rotation speed versus
μ ≥ 0.72 from the vertical force), **not** in the cold part's shape. That is a sharper form of
MWF1's "the Milky Way's cold part must lie on the disc, and speeds and vertical pulls then cannot
be met together".

### 1.6 D07's graded numbers (from `runs/d07_shape.out`)

`runs/d07_shape.out` holds the whole log. One defect: the JSON writer in the first run hit a
serialisation error (`default=float` cannot take a 9-element array), so **`runs/d07_shape.json` was
not written**; every number quoted here is read from the stdout log, and the writer is fixed in
`d0708_common.write_run` for future runs.

Summary lines, verbatim:

```
canonical h* = 0.360 kpc, 16-84 % [0.289, 0.467], spread x1.62, n=30
alt       h* = 0.351 kpc, 16-84 % [0.282, 0.456], spread x1.62, n=30
canonical required Gaussian scale h = none in [0.1,4] kpc
alt       required Gaussian scale h = none in [0.1,4] kpc
M_c(omega) = 1.7544e+10 (volume) vs 1.7544e+10 (flux)  ratio 1.00000
```

---

## 2. D08 (b) — the free energy, the JKO flow, and the rate

### 2.1 The free energy, derived and verified

In the radial reduction the push flux is fixed by the enclosed calm charge, `|P| = m/(4πr²)`, and
the action's push energy is `dW/d|P| = a0E(D)` with `D = 4πG|P|/a0`, i.e.
`W = (a0²/4πG)[−D − ln(1−D)]`. Hence

    F[ρ_c] = − Σ_i dm_i G(M_b(r_i) + m_i)/r_i  +  Σ_i W(D_i) dV_i ,   D_i = G m_i/(a0 r_i²),

and its first variation under a transport of mass is the residual force
`(1/dm) dF/dr = a0E(D) − g_N − g_c`, with `E = D/(1−D)`; `a0E − g = 0` **is** `g_N = g²/(a0+g)`
(the law). Verified: on a 15 % stretched configuration the finite-difference `(1/dm)dF/dr` equals
the residual to **1.5 %** (canonical 15.555 vs 15.793; alt 18.805 vs 19.078), the exact equilibrium
is stationary to `1e-9`–`1e-3` of `a0`, and the two footings agree. No fitted number enters.

**But:** the free energy is **not monotone** along the settling (it rises by 3.8 % / 2.7 % of its
initial excess), and the compact start has *lower* F than the equilibrium. The obstacle equilibrium
is a **stationary point of F, not its minimum** — the same "attractive side sits at an energy
maximum" that SYN7's candidate 7 found for a different object. So the strict JKO reading ("gradient
flow of a free energy to its minimiser") **fails**; what the flow does is relax to force balance under
the meeting law's drag, which is a dissipative flow, not a descent.

### 2.2 The flow

1-D in the mass coordinate, where `W₂` **is** the `L²` metric (a theorem), so the JKO implicit step
and the ODE `dr/ds = residual` are the same flow; integrated with an adaptive step, step halved as a
control. Equilibrium target: the exact D03 obstacle, `r_edge = 50.11 / 45.58 kpc`, shell mass
`M_c(<r_edge)/M_b = 12.4917 / 12.4909` against the exact `(1−D0)/D0 = 12.4878`.

| | canonical | alt |
|---|---:|---:|
| final rms miss of `g_c` to the exact law target on [2, r_edge] | 2.21 % | 2.21 % |
| outermost shell vs `r_edge` | 46.97 vs 50.11 kpc | 42.72 vs 45.58 kpc |
| final max residual | 9.1e−3 a0 | 1.5e−1 a0 |
| `s90` (code time to 90 % settled) | 0.252 | 0.190 |
| `s90` with the step halved | 0.0016 | 0.0001 |
| `t90` (physical, via `γ = qKv_bρ`) | **3.30e7 yr** | **1.87e7 yr** |
| `t_meet = 1/(qKv_bρ_c)` | 1.31e8 yr | 9.88e7 yr |
| `t_dyn` | 5.11e8 yr | 4.23e8 yr |
| **`t90/t_meet`** | **0.252 (log₁₀ = −0.60)** | **0.190 (−0.72)** |
| `t90/t_dyn` | 0.065 | 0.044 |

### 2.3 The rate: two readings, and why the slower one is not the resolved one

`s90` is **not resolved**: halving the step gives 0.0016 / 0.0001, a factor ~100–1900 shorter. Both
readings are *shorter than one meeting time*. The physical diagnosis is unambiguous and does not
depend on the step: the implied terminal speed is `v = a/γ` with `a ~ a0` and
`γ = qKv_bρ_c ≈ 2.4e−16 s⁻¹` at the mid-radius density, i.e. **`v ~ 1.2e6 m/s ≫ w_b = 9.0e5 m/s`**.
The inertialess (Stokes) reading of the meeting law is therefore **invalid at galactic
accelerations**: the cold charge would not creep to the obstacle, it would run and break
(`FTC2 §5` rule 3) before it settled. That is a statement about the law of meetings, not about
the transport step, and it is new here.

- **K8c (rate within 1 dex)**: PASSES on the coarse reading (−0.60 / −0.72) and **FAILS on the
  resolved fine reading** (≈ −2.7). The direction (the free-energy flow is *faster* than the meeting
  law) is robust; the magnitude is not resolved. **Written as FAILED with the magnitude unresolved**,
  because the pre-registered line is about the rate and the resolved end of the bracket is 2.7 dex
  away.
- The meeting-law numbers also **correct R8**: `K = 500 cm²/g = 50 m²/kg`, not 5000; R8's
  `t_meet = 1.92e6 yr` at 10 kpc is 100× too short and its 5.41 M_b supply could never reach
  `r_edge` (this run supplies the exact 12.4878 M_b).

---

## 3. Kill lines, as pre-registered

| line | what it asked | what happened |
|---|---|---|
| **K7a** resolvability | `h*` moves < 30 % under `dz`/2 | **PASS**: 2.0 % (C6) |
| **K7b** the R3 lenticular | does some `h ≥ 2 kpc` reproduce 66.4 ± 2.2? | **FAILS (fires)**: no `h ∈ [0.1,4]` kpc does; the best is 102 / 107 at h = 4 kpc |
| **K7c** vertical pull | exact shape inside 3 σ on both footings | **FAILS (fires)**: 9.95 σ / 12.32 σ |
| **K7d** quadrature identity | volume vs boundary flux, 2 % | **PASS**: ratio 1.00000 |
| **K8a** convergence | final rms miss < 5 % | **PASS**: 2.21 % both footings |
| **K8b** conservation / monotone F | mass drift; monotone F | mass **exact** (fixed shells); **F NOT monotone** ⇒ the strict gradient-flow reading fires |
| **K8c** rate within 1 dex | `|log₁₀(t90/t_meet)| ≤ 1` | coarse PASS (−0.60/−0.72), resolved FAIL (−2.7); written **FAILED, magnitude unresolved** |
| **K8c'** not slower than 10 `t_dyn` | `t90/t_dyn < 10` | **PASS**: 0.065 / 0.044 |
| **K8d** same equilibrium | outermost shell within 10 % of `r_edge` | **PASS**: 47.0/50.1, 42.7/45.6 kpc |

**Words (computed from the lines, not typed in):**

- **D07 — the quadrature-domain / Monge–Ampère shape door CLOSES for MWF1, and it closes on a
  proof-grade bound, not on a fit.** (1) The cold component is a **thin** layer,
  `h* = 0.360 / 0.351 kpc` (16–84 % band [0.29, 0.47], spread ×1.62 over 30 models on each footing)
  — **8× thinner than R3's 2.82 kpc** — with a thick floor (`h50 = 1.4 kpc`); it is *slaved* to the
  field, so no shape freedom exists. (2) **The baryons alone already overshoot the measured vertical
  pull**: `K_z(1.1) ≥ 2πGΣ_b/μ = 74.1 / 78.5` against 66.4 ± 2.2 (3.5 σ / 5.5 σ), and the cold
  component can only add. (3) The measured pull needs μ ≥ 0.7209 where the rotation speed gives
  0.6199 / 0.5853. So **no shape of the coincidence set can fit the vertical pull**; the failure is
  in the law's vertical response at the observed baryon column. The shape statement is not a rescue;
  it is the sharpest form of the MWF1 failure yet on record. The **exact S1–S4 structure survives** and is usable elsewhere: in particular
  `M_c(ω) = −(1/4πG)∮_{∂ω}(1−μ)∇Φ·n dS` (verified to 1e−5) is the cleanest form of the D03/D11
  obstacle identity on record, and it says the mass of the coincidence set is a *boundary*
  functional — which is what makes the D11 lensing ring a shape measurement.
- **D08 — the strict Wasserstein/JKO gradient-flow reading FAILS** (the equilibrium is a stationary
  point, not a minimiser; F is not monotone; the rate is 2.7 dex faster than the meeting law on the
  resolved step). **What survives** is (i) the free-energy functional itself, derived from the
  action's `W(|P|)` and verified to 1.5 % against the residual force; (ii) the fact that the damped
  flow *does* reach the exact D03 obstacle (2.2 % rms, `r_edge` right to 6 %); and (iii) the new
  diagnosis that at galactic accelerations the implied drift speed `a/γ` exceeds `w_b`, so the
  inertialess/Stokes reading of the meeting law is invalid there.

---

## 4. Limits, stated

- The MW baryon model is the record's own numbers with the gas kept and a 1e10 Hernquist bulge; its
  **rotation speed at the Sun is 195 km/s**, below the measured 230 (the record's known "speeds
  low" tension, MWF1's speeds χ²). A speed-matched (heavier) model would raise `Σ_b` and lower
  `Σ_c/Σ_b`; the vertical pull's sign would not change. Not run.
- The solver is 1–3 % accurate; the vertical force is the weakest quantity because the disc's slab
  field and the thick floor partly cancel.
- `ρ_c(0)` is a cell-averaged quantity; `h*` is stable to 2 % under `dz`/2, but `ρ_c(0)` itself is
  resolution-flattered (90 vs 104 M_sun/pc³ across footings, and CRD1's 0.056 M_sun/pc³ from a
  coarser grid is the same object at worse resolution — the *equivalent* `h*` agrees with CRD1's
  0.27 kpc).
- D08 is 1-D and radial. The 3-D settling of a flattened coincidence set is not computed. The
  step-size convergence of `s90` failed; the rate is quoted as a bracket.
- The `h ≥ 2 kpc` K7b family adds the cold layer as a source *outside* the theory's own reduction
  (a shape family, as the criteria said). It answers "what would the data require", not "what the
  theory gives".
- Not reviewed. Literature is read from the record, not re-fetched.

Kappa ½, 5.41 and L\* FITTED. Footings never pooled. Moves no gate word. Terminates: D07, D08.
