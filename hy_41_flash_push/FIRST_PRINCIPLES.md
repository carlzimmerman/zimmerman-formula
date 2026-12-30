# A Lean-certified conditional theory of gravity from named first principles

30 December 2026 · `hy_41_flash_push/lean/` · **20 captured theorems, zero `sorry`, standard axioms only**
(`propext, Classical.choice, Quot.sound`), 5/5 premise-relevance mutations rejected.

**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 and L\* FITTED; footings
canonical / alt computed separately and never pooled; cold dark energy is a gravitating field
component, never a particle.**

This is a **conditional logical certification**, not an empirical complete theory. Every
principle below is a *new named law* (postulate), not a theorem of GR/QFT, and none of the
record's three empirical failures (`HPS1` satellites, `MWF1` Milky Way disc, `DHC1` galaxies in
clusters) is removed by it. What is certified is that **if** P1–P4 hold, the galaxy law, the
BTFR, the exact free-boundary edge and shell, κ = ½, and the halo-membership separation
follow by pure logic with Lean's three standard axioms.

---

## The named principles (no target constant smuggled in)

| | principle | statement | what it does NOT contain |
|---|---|---|---|
| **P1** | `CalmStationarity` | The calm charge's own pull `g_c ≥ 0` is a stationary point of the cubic free energy `Φ(x) = x³/3 + g_N x²/2 − a0 g_N x` at fixed ordinary pull `g_N ≥ 0`: `g_c² + g_N g_c = a0 g_N`. One scale `a0 > 0`, cubic self-interaction. | the galaxy law, `g²/(a0+g)`, no interpolation fit |
| **P2** | `ThresholdActive` / boundary | The push acts where `g_c/a0 ≥ D0`, with `0 < D0 < 1`; outside, `g_c = 0`. | any halo radius or mass rule |
| **P3** | `HorizonLengthPrinciple` | `a0 = c²/(2 r_s)` and `1/r_s² = G ρ_Λ / c²`: the acceleration scale is the surface gravity of the Schwarzschild horizon whose Gauss curvature equals the vacuum energy density. **A length, not a shape.** | `κ`, `1/2`, `Z`, `32π` |
| **P4** | `SphericalEdgeBookkeeping` | At the spherical outer free boundary `r_e`, `M_b = r_e² g_N/G` and `M_shell = r_e² g_c/G` (Newton's law). | any fitted halo profile |

**P5 (topological premise of FP5)**: `SeparatedBySaddle` — two wells of the effective potential
are separated by a saddle of height `Φ_s` at `x_s`, so every continuous path between them
crosses `x_s`.

---

## The certified chain (all theorems in `FP0`–`FP6`)

1. **P1 ⇒ unique global minimizer** (`cubic_free_energy_gap`, `calm_stationarity_unique_minimizer`):
   the exact identity `6(Φ(x) − Φ(g_c)) = (x − g_c)²(2x + 4g_c + 3g_N)` proves that the
   stationary point is the unique global minimizer on `x ≥ 0`. This is why the principle is
   variational, not an inserted interpolation.
2. **P1 ⇒ exact galaxy law** (`law_from_calm_stationarity`, `law_cross_multiplied`,
   `calm_pull_closed_form`): with `g = g_N + g_c`,
   `g_N = g²/(a0 + g)` and `g_c = (√(g_N² + 4a0 g_N) − g_N)/2`, exactly, at every pull.
3. **⇒ exact BTFR with correction** (`btfr_exact`, `btfr_relative_correction`): for a circular
   orbit `g_N = GM/r²`, `v² = r g`, `v⁴ = G M (a0 + g) = G M a0 (1 + g/a0)` exactly. Deep MOND
   `v⁴ = G M a0` is the weak-field limit `g ≪ a0` with an explicit correction term.
4. **P1 + P2 + P4 ⇒ obstacle free boundary** (`edge_pulls`, `shell_mass_ratio`,
   `edge_radius_sqrt`, `shell_convergence_lower_bound`): at `g_c/a0 = D0`,
   `g_N,edge = a0 D0²/(1−D0)`, `g_c,edge = a0 D0`, the surface shell mass is
   **`M_shell/M_b = (1−D0)/D0 = 12.495277`** (for D0 = 0.0741), `r_e ∝ √(M_b)` exactly,
   and the projected convergence ring satisfies `Σ_ring(R) ≥ M_shell/(2π r_e)` for `0 ≤ R < r_e`.
5. **P3 ⇒ κ = 1/2, and P3 is NOT a GR theorem** (`kappa_of_horizon_length`,
   `sds_no_horizon_at_r_s`): `κ = a0/(c√(Gρ_Λ)) = 1/2` exactly; with `Λ = 8πGρ_Λ/c²`, the
   horizon's dimensionless radius obeys `x² = 8π`, so `x³/3 − x > 0` and the Kottler equation
   `x³/3 − x + 2M√Λ = 0` has **no solution with M ≥ 0**. P3 is therefore a genuine new law,
   not a hidden consequence of Schwarzschild–de Sitter.
6. **P5 ⇒ conserved halo membership** (`saddle_barrier`, `leaf_label_conserved`,
   `merger_requires_barrier_drop`, `saddle_threshold_speed`): a bit with `E < Φ_s` has no real
   speed at the saddle (`v² < 0`), so its Reeb leaf (halo membership) is conserved; a merger
   requires the barrier to drop by at least `Φ_s − E`, a local energetic condition rather than
   a push-sharing strength.
7. **`chain_summary`** combines P1–P4 into one theorem.

## Verification

```sh
python3 -B hy_41_flash_push/lean/build.py mutate    # 7 files exit 0, 0 holes, 5/5 mutations refused
python3 -B hy_41_flash_push/verify_chain.py          # numerical instantiation on both footings
```

`runs/chain_verification.json`: every certified theorem's conclusion holds numerically at the
record's constants on canonical **and** alt (e.g. `a0_P3 = 9.360325e-11 / 1.131204e-10`,
`κ = 0.500000000000`, `r_edge(1e10) = 50.11 / 45.58 kpc`, `r_edge(1e11) = 158.46 / 144.14 kpc`,
`x² = 8π = 25.132741`, SdS barrier = 36.986).

## Falsifiers (so the principles are not unfalsifiable)

- **P1** fails if the fitted best interpolating `Q(s)` of a calm fluid in Einstein gravity does
  not satisfy `s − Q(s) = s²/a0 + O(s³/a0²)` (this is NCC1's `Equal`, which is *equivalent* to
  the law — so P1 is a physical claim about the fluid's free energy, not a new fit).
- **P2** fails if a deep isolated-lens stack shows no convergence ring / steep break at
  `r_e ∝ √M_b`, or a ring mass far from `(1−D0)/D0 M_b`.
- **P3** fails if a length-measuring derivation of `a0` from vacuum density returns a different
  horizon radius, or if `a0(z)` tracks `H(z)` instead of `√(Gρ_Λ)` (the alt footing is not P3).
- **P5** fails if halo membership changes without a saddle topology change / barrier drop.

## Honest scope — what is NOT proved

- P1–P4 and P5 are **postulates**, not derived from a deeper covariant action. The cubic free
  energy is *chosen* to be stationary at the law (though it is not the law written in symbols,
  and it has extra content: convexity, uniqueness, the edge, the shell). Calling this a
  "derivation of the law from first principles" without naming P1 as a postulate would be
  theatre physics.
- The Lean chain does **not** solve the three empirical failures (`HPS1`, `MWF1`, `DHC1`),
  does not derive `5.41`, does not derive the full collision law `(K, q, w_b)`, and does not
  establish stability of the relativistic even-clock action.
- `κ = 1/2` stays FITTED in the frozen action; P3 is a candidate *new* length principle that
  would fix it if adopted by the owner.
