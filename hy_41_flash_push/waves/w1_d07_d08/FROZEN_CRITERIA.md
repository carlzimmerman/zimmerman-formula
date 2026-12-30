# FROZEN CRITERIA — D07 (quadrature-domain / Monge–Ampère shape of the MW coincidence set) and D08 (Wasserstein / JKO settling of the cold charge)

Written 2026-12-30 14:05 EST, **committed before any graded number of this folder exists**.
Door register: `../../OPEN_DOORS.md` D07, D08; route census `../../ROUTE_CENSUS.md` rows D07, D08.
**Information only. Adopts nothing. Moves no gate word. κ = ½, 5.41 and L\* FITTED. Footings
canonical / alt never pooled. Cold dark energy is a gravitating field component, never a particle.**
Every load-bearing number below is produced by a script in this folder under
`python3 -B -W ignore`.

---

## 0. What this lane does NOT do (the SYN7 distinction, written before the numbers)

`closure_2026_12_21/.../SYN7_maths_materials/RESULT.md:62` tested **Monge–Ampère as a source of
the law**: `det Hess Φ = ρ` ⇒ `g³ ∝ M` ⇒ no `1/r`, word FAILS. That no-go is accepted here and is
**not** re-run, re-opened or appealed to.

`SYN7 .../CANDIDATES.md:15` named the *other* use — *"optimal transport and one Monge–Ampère step
to SETTLE the cold component, not as a source of the law"* — and never ran it. This lane runs that
named-but-unexecuted use only:

- the **law is given** (`g_N = g²/(a0+g) − eps g`, equivalently `μ(x) = x/(1+x) − eps`,
  `D = g_c/a0`, threshold `D0`), and is never derived from, fitted to, or corrected by any
  transport/Monge–Ampère statement;
- Monge–Ampère / quadrature-domain / Schwarz machinery is used only to ask **what shape the
  coincidence set must have** (D07) and **how fast it settles** (D08). A shape statement can
  fail; it can never promote the law.

`hy4_push/H051_MATH_TRANSPLANTS_100.md` M003 (Caffarelli free boundary, written for the *older*
G132 two-zone transition) and M009 (Wasserstein/JKO, written for the *older* phantom/dust model)
are executed here for the first time **on the December action / the FTC2 static reduction**.

---

## 1. Fixed inputs (no number below is chosen after seeing a graded result)

**Law.** `g = (g_N + sqrt(g_N² + 4 a0 g_N))/2`, `g_c = g − g_N`, `D = g_c/a0 = μ(|g|/a0)` (the two
are identically equal, derived in `RESULT.md` §1.1), `D0 = 0.0741`, `eps = 0` for the clean
obstacle limit (eps = 0.003 is carried as one audit row, never as the primary).

**Footings** (`scripts/common.py`, unchanged): canonical `a0 = 9.360324825e-11 m/s²`,
alt `a0 = 1.131203541e-10 m/s²`. Never pooled; every table printed twice.

**Milky Way baryons** (the record's own numbers; `MWF1/RESULT.md`,
`CRD1_card_of_the_calm_charge_form/RESULT.md`, `RKZ5/RESULT.md`):
- stellar column at the Sun `Σ_*(R0) = 33.06 M_sun/pc²`, exponential in R with `R_d = 2.64 kpc`
  (RKZ5's adopted star-count scale length). `R_d ∈ {2.4, 2.64, 3.0}` is the audit family.
- gas: exponential, `Σ_g(R0) = 13.2 M_sun/pc²`, `R_d,g = 3.5 kpc`, Gaussian vertical, `h_g = 0.13 kpc`
  (McMillan's local gas; the record's "the gas kept").
- stellar vertical profile `sech²(z/h_*)`, `h_* = 0.30 kpc` (thin disc). Audit family
  `h_* ∈ {0.25, 0.30, 0.40, 0.60, 1.00}` — the last three stand for thin+thick two-component discs;
  `h_*` is **never fitted to the graded statistic** in the primary run.
- bulge: Hernquist, `M = 1.0e10 M_sun`, `a = 0.5 kpc` (present in every model; audit row without).
- Sun at `R0 = 8.122 kpc` (RKZ4's frame), `|z| = 1.1 kpc` for the pull rows.

**Pull data.** `real_research/data/mw_kz11_bovyrix2013_table3.tsv`, 43 rows, unchanged, read
read-only. Statistic as in `RKZ4_CRITERIA.md` §3: `χ² = Σ ((K_model(R_i) − K_i)/σ_i)²`, no fitted
parameter, with E1 = the table's errors and E2 = E1 + 5 % of K in quadrature. The four
star-count rows' local value is `66.4 ± 2.2 M_sun/pc²` (`CRD1` prints it); it is quoted, not
re-fitted.

**Meeting law** (`FTC2 §5`): `K = 500 cm²/g = 50 m²/kg`, `q = 0.15`, `v_b = 200 km/s`.
**Unit correction, stated before use:** `1 cm²/g = 0.1 m²/kg`, so `K = 50 m²/kg`.
`scripts/door06_jko_relaxation.py` uses `K*10.0` = `5000 m²/kg`, a factor 100 too large, so its
`t_meet = 1.92e6 yr` at 10 kpc is to be divided by 100 (`1.92e8 yr`). This lane recomputes the
meeting timescale from scratch and reports both its own number and the corrected R8 number.

---

## 2. D07 — definitions fixed now

1. **Coincidence set** `Ω = {(R,z) : D(R,z) ≥ D0}`. With `D ≡ μ` this is
   `Ω = {|∇Φ| ≥ x0 a0}`, `x0 = D0/(1−D0) = 0.08002…`: a **gradient-constraint (thin-obstacle) set**
   whose boundary is a level set of `|∇Φ|`.
2. **Cold density** `ρ_c = −∇·[(1−μ)∇Φ]/(4πG)` (exact consequence of the two equations; sign
   convention `g = −∇Φ`, `∇·(μ∇Φ) = 4πGρ_b`).
3. **Half-thickness, primary (`h*`):** the *equivalent Gaussian scale height* of the cold component
   at the Sun,
   `h* ≡ Σ_c(R0) / (√(2π) ρ_c(R0,0))`, `Σ_c(R0) = 2∫_0^∞ ρ_c(R0,z) dz`.
   Two secondary definitions are printed beside it and never substituted:
   `h50` = the `|z|` containing half of `Σ_c`; `h_Ω` = the `|z|` at which `D(R0,z) = D0`
   (the half-thickness of the coincidence set itself, not of its mass).
4. **`h*` error bar:** the 16th–84th percentile of `h*` over the 3 (`R_d`) × 5 (`h_*`) × 2 (bulge
   on/off) = 30-model audit family, **per footing separately**, never pooled. If that spread
   exceeds a factor 3 the entry reads **NO PREDICTION** and no `h*` is quoted.
5. **Prediction to compare with the record:** `K_z(z) = |g_z(R0,z)|/(2πG)` in `M_sun/pc²` for
   `z = 0.05 … 4 kpc`, and the 43-row `χ²` at `|z| = 1.1 kpc`.

### D07 kill lines (pre-registered)

- **K7a — resolvability.** If `ρ_c(R0,0)` and `h*` change by more than 30 % under a factor-2
  refinement of the vertical grid (`dz` 0.10 → 0.05 kpc at fixed box), the cold profile is not a
  resolved object of this equation: the door closes as NOT COMPUTABLE and no `h*` is quoted.
- **K7b — the R3 rescue.** R3 (`NEW_RESULTS.md`) claims a *lenticular* coincidence set with
  `h ≈ R_d ≈ 2.8 kpc` resolves MWF1. Test: with the same total cold column the field equation
  requires, replace the equation's own vertical profile by a Gaussian of free scale `h` and ask
  which `h` reproduces the four star-count rows' `66.4 ± 2.2` at `|z| = 1.1 kpc`.
  **If that `h` is ≥ 2 kpc → the R3 lenticular survives and the door stays open with `h*` = the
  fitted value. If no `h ∈ (0.05, 8) kpc` reproduces it, or the fitted `h` is < 1 kpc → the
  lenticular is not a solution of the equation and D07 closes for MWF1.**
- **K7c — the vertical-pull test proper.** Compute `K_z,1.1/(2πG)` from the exact field at the four
  star-count rows' radii, with the record's own local column. **If the exact field misses
  `66.4 ± 2.2` by more than 3.0 errors on *both* footings, the coincidence-set shape is
  disfavoured at ≥ 3 σ on the vertical pull. If it lands inside 2.0 errors on at least one
  footing, the shape is compatible and the MWF1 failure is not a shape failure.**
- **K7d — the quadrature/obstacle identity (a control, not a verdict).** `M_c(Ω)` computed as a
  volume integral must equal the boundary flux `−(1/4πG)∮_{∂Ω}(1−μ)∇Φ·n dS` to better than 2 %.
  If it does not, the quadrature-domain framing is not numerically realised and the D07 shape
  statements are withdrawn.

---

## 3. D08 — definitions fixed now

1. **Free energy on an even-clock slice** (static, at rest, `c = 1`, one cold stream):
   `F[ρ_c] = −(1/8πG)∫|∇Φ|² + (a0²/8πG)∫F(y) + ∫(ρ_b+ρ_c)Φ`, `y = |∇Φ|²/a0²`, `F'(y) = μ(√y)`,
   together with the push energy `∫W(|P|)`, `dW/d|P| = a0E(D)`; `δF/δ(stream displacement) = 0`
   must reproduce `g = a0E(D)` and hence the FTC2 law. Verified as a control.
2. **Equilibrium target:** the exact `door02_obstacle_edge.py` solution
   `g_c^eq(r) = ½(sqrt(g_N²+4a0g_N) − g_N)` truncated at `D = D0`, `r_edge = 50.09 / 45.57 kpc`
   for `M_b = 1e10` (canonical / alt; `NEW_RESULTS.md` R2). This is the D03 obstacle solution.
3. **Supply:** cold mass `M_c(<r_edge) = (1−D0)/D0 · M_b = 12.4878 M_b`, i.e. **the full shell
   fraction**, distributed out to `r_edge` (this is the "enough outer cold mass" that R8 lacked;
   R8 used 5.41 `M_b` inside 20 kpc).
4. **JKO step:** the exact implicit-Euler step in the 1-D radial Wasserstein metric, done in
   Lagrangian mass coordinates: with `r(m)` the inverse cumulative mass,
   `W₂²(ρ₀,ρ₁) = ∫₀^M (r₁(m) − r₀(m))² dm`, and
   `ρ^{n+1} = argmin_ρ { W₂²(ρ^n,ρ)/(2τ) + F[ρ] }` — a *Monge–Ampère step* in 1-D
   (the optimal map is the monotone rearrangement; this is the exact 1-D MA/transport step, not a
   finite-difference caricature). The minimisation is over the map, unconstrained, by L-BFGS with
   analytic gradient.
5. **Physical time.** The friction law `γ = q K v_b ρ_c` makes the inertialess flow
   `∂_tρ = ∇·(ρ∇(δF/δρ)/γ) = ∇·(∇(δF/δρ)/(qKv_b))` — the density cancels, so the mobility is the
   *constant* `1/(qKv_b)` and `t_phys = t_JKO/(qKv_b)` exactly. `t_meet ≡ 1/(q K v_b ρ_ref)` with
   `ρ_ref` **declared** as the cold density at the mid-radius of the relaxation zone in the
   converged equilibrium (printed with the number). `t_dyn ≡ r/|g|` at the same radius.
6. **`t_90`:** the JKO time at which the normalised residual
   `‖g_c − g_c^eq‖/‖g_c^0 − g_c^eq‖` first drops to 0.10, on the mass shells that carry the
   relaxation.

### D08 kill lines (pre-registered)

- **K8a — convergence.** If the flow does not reach the D03 obstacle equilibrium — final relative
  residual `> 0.05` on the shells inside `r_edge`, or `r_edge` of the flow's equilibrium moved by
  more than 10 % from 50.09 / 45.57 kpc — the gradient-flow reframing **FAILS**.
- **K8b — conservation and monotonicity (controls).** Cold mass drift `> 1e-8` or a non-monotone
  `F` ⇒ the scheme is invalid and no rate is quoted (NOT COMPUTABLE).
- **K8c — the rate.** `t_90` must lie within **1 dex** of `t_meet`, i.e.
  `|log10(t_90/t_meet)| ≤ 1`. Outside that band the free-energy (Wasserstein) flow is a different
  process from the meeting law and cannot replace or constrain `(K, q)`: the reframing **FAILS**.
  `t_90/t_dyn` is printed beside it; it is *not* a kill line (the record never claimed settling is
  dynamical-time limited), but a value `> 10` would mean the cold charge cannot settle inside a
  galaxy's assembly time and is reported as a second, separate failure.
- **K8d — the equilibrium identity.** If the flow's minimum has a *different functional form* of
  `g_c` inside `r_edge` (RMS relative deviation `> 3 %` on `r ∈ [2, r_edge]`), the free energy is
  not the action's and the reframing **FAILS**, whatever the rate.

---

## 4. By-hand expectation (may be wrong; written before the numbers)

- D07: I expect `h* ≈ 0.3 kpc` (a *thin* cold component), **not** 2.8 kpc, because the cold
  density is the divergence of a flux and is concentrated where the field's vertical derivative is.
  I expect the exact field to over-predict `K_z,1.1` by 10–30 %, matching `CRD1`'s 72.7–85.2.
  I expect **K7b to fire against R3**: no Gaussian `h ≥ 2 kpc` reproduces the pull once the cold
  column is the field's own.
- D08: I expect the JKO flow to converge to the obstacle equilibrium (K8a passes) but to be
  **diffusive**: `t_90 ≫ t_meet` by 1–3 dex, so **K8c fires**. Reason: the meeting friction is
  local (a touch removes motion at one place), while settling a *global* obstacle shape requires
  transport of mass across `r_edge`; the two differ by the ratio of the transport length to the
  touch mean free path.

Either outcome is information. Nothing here adopts, promotes or demotes any door; a fired kill
line is written as a closed door, a passed line as an open one.

---

Kappa ½, 5.41 and L\* FITTED. Footings never pooled. Moves no gate word. Terminates: D07, D08.
