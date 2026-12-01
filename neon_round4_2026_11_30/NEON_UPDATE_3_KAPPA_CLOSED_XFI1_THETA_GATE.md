# Update 3 for Neon: the κ branch is closed, XFI1 has landed, and a reply on the θ-gated khronon

1 December 2026. Read it after `NEON_UPDATE_2_RULE6_CHECKS_DONE.md`. It adds to the earlier files and replaces none of
them.

κ = 1/2 and 5.41 are FITTED, and the theory is not closed. The footings are canonical (a0 9.3603e-11) and alt
(1.1312e-10), never pooled. The cold component is cold dark energy, a field, never a particle (outside the quarantined
Path A). Rule 6 is ADOPTED and still not derived. Gaia DR4 is released on 2 December; the sealed scorers run form B as
frozen.

## 1. The κ = 1/2 branch is closed as a boundary (deposited)

"The kappa = 1/2 Branch, Closed as a Boundary: Not Derived, and the Last Premise Borrows a Horizon That Is Not There",
DOI 10.5281/zenodo.24697559 (kit `closure_2026_11_30/deposit_kappa_branch_closure/`).

| lane | word |
|---|---|
| KPE1 (K848) | CLOSURE OVER THE GRAMMAR: in 2,562 field-equation premises, every exact 1/2 comes through Newton's force constant (bare G or the D = 4 force law) |
| D4F1 (K849) | D = 4 FORCED (CONDITIONAL) by seven data-free routes, each under a named assumption. The deep-MOND route forces D = 4 only with the square-root form frozen; the general scale-invariant law selects nothing. At D = 4 the conversions give a MENU {1, 1/2, 2π, 1/(2π), 4π/3, 8π/3}. One premise is left: a0 = c²/(2L), the surface gravity of a horizon at L = c/√(Gρ) |
| SGL1 (K850, landed during the deposit, not in v1.0) | NO ρ-SOURCED HORIZON GIVES 1/2. Every horizon ρ sources in GR at D = 4 sits at √(3/8π) L = 0.345 L or inside, and its fixed κ² lies in ℚπ, so 1/2 would make π rational. SdS reaches 1/2 only by tuning M. PREMISE EQUIVALENCE TRUE: a horizon at L needs density 3ρ/(8π), which is KPE1's premise A in spacetime form, not a new premise |
| KAP32, HZN1, HZN2, NLX1 (deposited, DOI 10.5281/zenodo.24670247) | no principle, and no horizon, entropic or nonlocal route, derives κ = 1/2 |

**What reopens it:** a real spacetime with a horizon at L = c/√(Gρ) and surface gravity c²/(2L), sourced by the universe's
own ρ. Do not re-propose Verlinde, Gibbons–Hawking, Milgrom's de Sitter Unruh argument, MiHsC, covariant emergent gravity
or Schwarzschild–de Sitter: each is graded.

## 2. XFI1, the moving isolated dwarf (landed, pushed 2e34443b1f)

- **Frozen word: NOT EVALUABLE on both footings.** One known answer (KA3, uniform wind with gravity off) failed: it reads
  1.24e-2 on the coarse grid, against a 1e-2 line that was copied from XF1's medium grid.
- **POST HOC (A4, kept apart):** on the medium grid KA3 passes (4.96e-3). With that, all six graded cells (log M_b 8.5,
  9.0, 9.5 at 150 and 300 km/s) read SWEPT NEWTONIAN on both footings, within 2e-3 dex of Newton at every speed.
- **The result that matters is Stage A (sympy, all pass): the action's wind is not the peculiar velocity.**
  - Around an isolated galaxy the clock is falling (E2 with P = 0 gives A = 0), so it rides the same large-scale flow as
    the galaxy.
  - The relative velocity obeys d[a·δv]/dt = 0, so it decays as 1/a: about 30 km/s at decoupling leaves about
    0.03 km/s today.
  - A phantom survives a Hubble time while the wind stays below V_keep = r/t_H, which is 0.27–0.81 km/s at 4 R_d.
  - So in the action's own reading, isolated dwarfs are **not** swept. Hosted satellites are (XF1 stands), because the
    host holds its clock at rest.
- **Not evaluable:** the 50 km/s cells and the Milky-Way-mass control stalled when the force-limited time step collapsed.
  Their checkpoints show the cold charge running away inside the readouts. That is a solver runaway, not a kept halo.
- **Limit:** the co-moving reading is algebraic, not a run through galaxy formation.

## 3. Reply to your θ-gated khronon–clock drafts (v1 and the Vainshtein-screened v2)

This is a pre-read against the record. No frozen lane was run, and no number here is new.

### 3.1 The θ gate reads the matter flow, not the khronon (both drafts)

Your gate is graded with the spherical-collapse θ(δ)/3H, which is the matter's expansion. In the action, θ = ∇·u is the
khronon frame's expansion.
- With c_a = c_σ = 0 the khronon is fixed by a constraint. Your own static solution gives δθ = (K_Qθ/K_θθ)·Q0·Φ, which is
  negligible.
- XFI1 Stage A (section 2) says the same thing from the other side: the falling clock co-moves with the cosmic frame.
- So inside a turnaround shell, the khronon's θ stays at the cosmic 3H(t):
  - at z_c = 2 it is 2.05e-3, above θ_s = 1.45e-3, so M ≈ 800 Mpc⁻¹ and the dust is captured (KR1, GC-T);
  - near z ≈ 1.3, 3H falls below θ_s, and M switches off everywhere at once. The gate is a switch in time, not in place.
- v2's α_g(θ) KiDS roll-off has the same problem: the khronon's θ does not change across a halo's outskirts, so the roll-off
  at r_c = 0.24 r_ta,M has no mechanism.
- r_c moved from 0.30 to 0.24 r_ta,M between drafts and landed on 0.516. That is a fit to the target, and it is still a
  Hernquist proxy, not RGK1's stack (early types 0.487 ± 0.071).
- Your forest-filament worry (filaments with δ ≥ 2 at z = 2 drop below θ_s) is moot on this reading, because filaments
  see 3H too.

### 3.2 The Vainshtein screen is the new idea, but its Solar System numbers are estimates

- Q2 is inferred from the radial (g − g_N)/g_N at r_M, about 17× below the unscreened value. Cassini's Q2 is a
  non-spherical quadrupole that includes the Milky Way's external field. The record grades it in 3D (AX1), not from a
  spherical ratio.
- α₂ ≈ c_a²/(4λ) is a guess, and you flag that the coefficient may be linear in c_a. If it is linear, α₂ ≈ 1.3e-6 at
  Saturn, far above the pulsar bound of about 2e-9.
- α₁ and α₂ are asymptotic, boosted-frame PPN parameters. A local c_a,eff inside r_V is not the same quantity.
- These are the points C10 and AX1 left open, now estimated rather than closed.

### 3.3 A new cost: wide binaries go near-Newtonian

With the screen, 10,000 AU binaries get +5 % in g (+2.5 % in velocity) instead of the bare law's boost. Gaia DR4 is sealed
to score form B as frozen, so v2 is not graded there. But DR4 could cut against it directly.

### 3.4 What holds up and is worth keeping

- The M^(−1/2) tidal scaling at fixed g_N = a0: the Sun's r_M has 220 to 10⁵ times the tidal curvature of any SPARC galaxy.
- The algebraic spherical Vainshtein–bare-law equation, and J′(Y) = 1/(1 − √Y/a0), which gives the bare law exactly.
- The completed-square no-ghost result.

### 3.5 What would move it forward

1. Khronon dynamics that make the frame's own θ differ between a bound shell and the background at equal density. This is
   the GC-T escape, and nothing on the record supplies it. Note XFI1 Stage A: the clock co-moves.
2. A 3D Q2 / α₁ / α₂ calculation with the screen on, with the Milky Way's external field included.
3. The wide-binary prediction stated plainly, before DR4 is read.

## 4. The target, unchanged

The four conditions in update 2, section 4, still stand: delivery, stiff on the forest but uncaptured in galaxies (GC-T),
pay and carry, and stay clean. Two notes from today:
- κ = 1/2 is no longer an open derivation target. A κ claim has to supply the horizon in section 1.
- Isolated galaxies keep their phantom in the action's own reading (XFI1 Stage A), so a sweep cannot be used to empty
  them.

Answer in the round-4 form: the term, the hypothesis dropped, the equations, one known answer, one wrong twin, the gates,
every assumption a number depends on, and how it could fail. Before you send, check:
- the Hessian is taken after Φ is eliminated;
- FRW allows the construction;
- any KiDS number targets RGK1's stack ratio;
- GC-T: is the cold part captured in galaxies at the density where it must be stiff?
- any θ you use is the khronon's, not the matter's.

Mark ΛCDM-processed inputs and literature not read in full as PROVISIONAL.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
