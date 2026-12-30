# Open doors — 30 December 2026

Twelve doors that are **not** ruled out by the record, ranked by leverage. Each is a
synthesis, a geometric closure, or a reframing of existing mathematics; none is a rerun of a
closed κ bound, none reopens `HPS1`/`MWF1`/`DHC1`/`CLO1` inside the parameter spaces where
they were killed. Every door has a script in `scripts/` and a pre-registered kill line.
**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 FITTED; footings never pooled.**

Status legend: `SMOKE PASS` = setup/known-answer check passed on 30 Dec; `NOT RUN` = the
physical test has not been executed; `PREPARED` = script exists, no execution yet.

---

## Priority 1 — Synthesis of two December lanes never crossed

### D04 · HFA1's smooth helper field + the even clock
**Type:** cross-lane synthesis (HFA1 28 Dec × OWH13/LCC11 26 Dec).
**Why open:** HFA1 explicitly says its candidate has no cure for the energy maximum and
superluminal ripple, while the even clock *is* that cure on the action on record: *"the
action on record since 26 December has a clock, and its push has no ripple of its own in any
place tested, which is not a proof; this candidate has no such cure"*
(`HFA1/RESULT.md`, price 3). Nobody has put `η` with `e^{−η}F² + a0²(sinh η − η)` into the
even-clock action (`k = div n` imposed by `Lam^m`).
**What it would close:** a smooth action with **no** `|field|³` and no hand-chosen `W(|P|)`
that still gives `Q = a0 s/(a0+s)` and the law; potentially removes the two worst prices of
HFA1 (energy maximum → instability; ripple speed² = 1 + s/a0 > 1).
**Test recipe:** (i) write the combined action; (ii) vary `η` on an even-clock slice and
check whether `η` is algebraic (no Cauchy data) once `k` is fixed; (iii) run the G8-style
health battery (`CRD1 A3`'s 192 patches) and the ripple cones (`LCC11`); (iv) check whether
the helper's `e^{−η}` factor conflicts with `Lam^m` or with the threshold `D0`.
**Kill line:** if `η` retains a propagating mode with a superluminal cone, or if the law's
branch is dynamically unstable on any G8 patch, the synthesis fails. Even if it passes,
push = weight is still inserted by hand (WPW1 unchanged) and κ = ½ stays FITTED.
**Script:** `scripts/door03_hfa1_even_clock.py` (`SMOKE PASS`, exact algebra + all three
prices reproduced). Full covariant synthesis: `NOT RUN`.

---

## Priority 2 — Geometric closure of the halo edge and a positive lensing falsifier

### D03 · The halo edge as an obstacle / free boundary
**Type:** geometric closure; reframing of `H051 M003` (Caffarelli) applied to the December action.
**Why open:** the threshold `D0` in the action makes `{D ≥ D0}` a coincidence set. We showed
(R2) that the static reduction gives `g_N(r_edge) = a0 D0²/(1−D0)`, reproducing FTC2's
recorded edges to 2–3% on both footings, and an exact shell mass `(1−D0)/D0 = 12.4878 M_b`.
This converts the hand-set "push lets go at 48/44 kpc" into a free-boundary theorem.
**Test recipe:** solve the 2D/3D obstacle problem (not just the 1D radial reduction) for a
flat disc and a triaxial halo; check Caffarelli regularity at the free boundary; carry the
shell into the relativistic even-clock action.
**Kill line:** if the full action's transition at `D0` is smooth (no jump in `E(D)`), the
shell mass is not 12.49 M_b and the sharp-ring prediction is wrong; if a 2D solution has no
free boundary at finite radius, the obstacle framing fails.
**Script:** `scripts/door02_obstacle_edge.py` (`SMOKE PASS`). Full 3D obstacle: `NOT RUN`.

### D11 · Measure the free-boundary lensing ring, not just "the light stops"
**Type:** Kepler-grade observational prediction + falsifier.
**Prediction:** a cold shell of mass `(1−D0)/D0 ≈ 12.49 M_b` at `r_edge = 50.1 / 45.6 kpc ×
√(M_b/1e10)` (canonical / alt), producing a projected convergence ring
`Σ_ring(R) ∝ M_shell / (2π√(R² − r_edge²))` just inside `r_edge`, followed by a rapid drop
outside. Independent of neighbour contamination (stack isolated lenses by `M_b`, look
*inside* `r_edge`, where neighbours contribute little).
**Kill line:** no ring / no steep break at `r_edge ∝ √M_b` in a deep isolated-lens stack
(Euclid/DESI) at the predicted mass-to-radius scaling; or a ring much heavier than 12.49 M_b.
**Script:** `scripts/door02_obstacle_edge.py` (`SMOKE PASS`, ring profile printed).

---

## Priority 3 — Reframing the EVP1 lensing failure

### D05 · Environmental pair term in the lens response (p6 ↔ p7)
**Type:** reframing of a 2–11 December + EVP1 failure.
**Why open:** our fresh minimax analysis (R1) shows the binding incompatibility is
`p7 vs p6` (1.547 / 1.486), not `p7 vs the gas-rich dwarfs`; ENV2 finds 81–85 of 100
"isolated" lenses have a neighbour ≥ 0.1 M\* within 3 Mpc and 500 km/s, and EVP1 says *no
forecast has neighbours in it*.
**Test recipe:** convolve EVP1's 60-shell response matrix `L.RESP[f]` with the ENV2
neighbour catalogue (mass-weighted pair correlation), recompute p7 for the two saved
parameter sets that pass every other row, and check whether the neighbour convergence
accounts for the 9.65 / 8.82 excess without changing p6.
**Kill line:** if the neighbour term contributes < 1/3 of the required p7 excess on both
footings, or if adding it breaks p6/p5, this reframing is dead and the far-light failure is
intrinsic to the law.
**Script:** `scripts/door04_evp1_frontier.py` (`SMOKE PASS`; frontier + audit reproduction).
Environmental convolution: `PREPARED`, `NOT RUN`.

### D06 · Corrected minimax / carry-forward search on EVP1
**Type:** repair of a search defect found by the 30 Dec audit.
**Why open:** EVP1's restarted subset search discards saved solutions and uses a capped sum
instead of the frozen page's worst excess. Our audit reproduces the two saved parameter sets
exactly (9.6517 / 9.4958 canonical, 8.8233 / 8.5111 alt).
**Test recipe:** carry forward **every** feasible point from all local searches, regrade on
the full 9-row grid, rank by minimax worst excess, and report the Pareto frontier. Then add
the environmental term from D05 and repeat.
**Kill line:** if a full carry-forward minimax search over the declared 10-parameter space
still cannot meet all 9 rows without D05, the search space itself is exhausted (report as
"no solution found within this search", not a proof).
**Script:** `scripts/door04_evp1_frontier.py` (`SMOKE PASS` on saved matrices).

---

## Priority 4 — Topological / geometric closure of halo membership (the knot)

### D01 · Reeb-graph / Morse-saddle criterion for merger vs visit
**Type:** geometric closure of the "joining rule" knot (`CLO1 §2`, handoff Job 1).
**Why open:** `CLO1` proves no local force-sharing strength works; all four joining-rule
versions asked local speed/height questions. A merger is a **topology change of the level
sets of the combined effective potential** (the index-1 neck saddle disappears), while a
visitor is above the saddle energy and a satellite is a separate Reeb leaf (its Hill
component). The smoke test on analytic Plummer pairs separates all three cases with one
local criterion and returns the exact dissipation `ΔE_req = Φ_s − E` needed to merge.
**Test recipe:** replace T4/GRH6's joining rule with the Reeb-leaf label in `grh5_build.py` /
`grh6b.py`; run the four handoff cases (1e11 and 3e11 equal halves + 0.15 lesser part;
swallowed small galaxy; 26 satellites; 6 GIC3 cluster orbits) with full energy booking.
**Kill line:** drop at the first case it fails; if every local-potential criterion fails
either the merger or the visit, write the obstruction as a theorem with named assumptions.
**Script:** `scripts/door01_membership_reeb.py` (`SMOKE PASS`).

### D02 · Conserved circulation / Casimir label for calm charge
**Type:** reframing of halo identity as a Lie-transported stream invariant.
**Why open:** the cold fluid is a conserved charge in many crossing streams with a
collision law; its collision invariants (charge, momentum, scalar energy `y`) admit a
discrete leaf index (which connected component of the potential's sublevel set a stream
belongs to). Unlike a hand-set flag, this label is transported by the characteristics and
can only change at a Morse topology change (D01).
**Test recipe:** derive the Casimir of the `F_c, F_f` Boltzmann operator in FTC2 §6, add a
1-D two-halo transport test, and check satellite stripping against `HPS1`'s 21/20 cases.
**Kill line:** if the collision operator mixes leaf labels without a saddle crossing (or if
the label cannot be defined locally from the fields), the invariant does not exist.
**Script:** `scripts/door01_membership_reeb.py` (topological part, `SMOKE PASS`).

---

## Priority 5 — Potential theory / convex analysis from other fields

### D07 · Quadrature domains & Schwarz function for the MW coincidence set
**Type:** reframing of MWF1 (flat-disc failure) as a Monge–Ampère / obstacle shape problem.
**Why open:** in the deep-MOND limit `div[μ(|∇Φ|)∇Φ] = −4πGρ_b` is a degenerate elliptic
Monge–Ampère problem; the classical Schwarz-function / quadrature-domain theory constrains
the possible shapes of a self-gravitating 2D domain. Instead of asking "can a razor-thin
cold part lie on the disc?" (MWF1: no, ≤ 1/3), ask "what is the thickness of the coincidence
set?" Our toy calculation (R3) gives **h\* ≈ 2.82 kpc ≈ R_d**, with only an 8% change in the
radial pull.
**Test recipe:** compute the exact Schwarz-function / moment condition for the Milky Way's
observed baryon distribution; solve the nonlinear Monge–Ampère obstacle problem on a 2D grid
with half-thickness `h` free; compare `K_z(z)` with Gaia DR4 vertical pulls and the law's
rotation curve simultaneously.
**Kill line:** if no `h` reproduces both the radial law and the vertical pull within the
record's MWF1 tolerances, the quadrature-domain door closes (and the flat-disc failure is
intrinsic to the law, not to the cold part's shape).
**Script:** `scripts/door05_quadrature_disc.py` (`SMOKE PASS`).

### D08 · Wasserstein / JKO gradient flow of the cold fluid
**Type:** reframing of relaxation (H051 M009 applied to the December action).
**Why open:** the static equilibrium is the obstacle solution of D03; a mass-conserving
Wasserstein gradient flow of its free energy has a curvature-set relaxation rate with no
new fitted number. This could replace or constrain the hand-set `(K, q)` and explain why
touches take ~40 Myr (`FTC2 §11 point 1`).
**Test recipe:** derive `F[ρ_c]` on even-clock slices from the action's energy, verify the
JKO implicit step converges to the D03 equilibrium with a supply large enough to reach the
outer edge, and compare the predicted `t_90` against `GWP14`'s growth runs.
**Kill line:** if the free-energy flow's relaxation rate differs by > 1 dex from the
meeting-law rate required by galaxy growth, or if it converges to a different equilibrium,
the gradient-flow reframing fails.
**Script:** `scripts/door06_jko_relaxation.py` (`SMOKE PASS` setup check only; full run `NOT RUN`).

### D09 · Kinetic derivation of K, q, w_b from collision invariants
**Type:** dimensional / kinetic-theory reframing; reduces hand-set numbers.
**Why open:** WT-05 found an H-theorem for older readings; the December collision operator
conserves charge, momentum and the scalar's energy `y`. R5 gives a scale-free target:
`w_b²/v_law²(M_break) = 8.392 / 7.634` (canonical / alt), or
`w_b²/(a0 r_edge) = 0.646 / 0.588`, with exact identity `a0 r_edge/v_law² = √(1−D0)/D0 = 12.9857`.
**Kill line:** `K` (area/mass) is **killed by dimension** as a derivation from `(a0, D0, eps)`
alone; any candidate for `w_b` that gives different `F` on the two footings is closed.
**Script:** `scripts/door07_kinetic_numbers.py` (`SMOKE PASS`).

---

## Priority 6 — Evidence reframing and the gas-rich dwarf rule

### D10 · One supply rule for the three dwarfs via a geometric second trait
**Type:** reframing of the handoff's Job 4; anti-overfit test.
**Why open:** mass and star share cannot give NGC 3741 = 15.7, DDO 154 = 6.3, AGC 114905 = 0.4.
R6 shows compactness `C = g_b/a0`, surface density `Σ` and dynamical time all fail on the
three quoted ranges; only `V_last`, `M_b` and `s` fit — and those are the variables EVP1's
search already spans, so they have no out-of-sample power yet.
**Test recipe:** grade any candidate rule on EVP1's `part1b` (45 dwarfs), `part3` (143 UDGs)
and `part1` (153 discs) before believing it; fix the rule on the three dwarfs first.
**Kill line:** no rule with ≤ 2 new numbers that meets all three dwarfs and keeps parts 1,
1b, 5, 6, 8, 19 on both footings → this problem is closed for this law, and the gas maps
(HBR2 / GMRT) decide.
**Script:** `scripts/door08_dwarf_supply.py` (`SMOKE PASS`, 3-point traits/fits).

### D12 · Fixed-M/L and unit audit of the gas-rich disc lag
**Type:** evidence re-audit (not a new theory).
**Why open:** R7 shows the crude fixed-M/L reversal −0.1569 is an estimator artefact, the
proper fixed-Υ slope is +0.0873 ± 0.0380, the filed +0.1312 dex slope is +0.2309 per SD
(κ/2, not κ/4), and the entire slope is carried by the **low-SB half** (+0.4302 ± 0.1448 vs
−0.0168 ± 0.0912). That is the same population as the gas-rich dwarfs, so the law and the
halo picture may be failing on one population rather than on a universal state law.
**Test recipe:** re-grade every "gas-rich disc" claim (parts 1b, 2, 3, 4, SMD1–3, GSH1,
STW1, HBM5) with fixed Υ and in per-SD units, separating low/high SB; run the blind
inclination-independent test on WALLABY/HI line widths proposed in the handoff.
**Kill line:** if the low-SB slope survives a blind fixed-Υ, inclination-independent
reduction at > 3σ, no uniform-supply rule can save the law on gas-rich discs.
**Script:** `scripts/door09_fixed_ml_control.py` (`SMOKE PASS`).

---

## Explicitly NOT open (do not spend cycles here)

- **κ = ½ derivations from bounds without a0**: closed by homogeneity; all exact-half
  invented principles collapse to `N_eff = 4`; Gauss–Bonnet/32π² is bookkeeping.
  `kappa_1000/`, `lane-algebra-pitfalls/references/a0-prefactor-audits.md`.
- **Topology selecting κ**: S³ exists for every κ > 0; lens spaces are κ-free.
- **A fifth version of the joining rule inside local speed/density/height**: `LTS3` froze
  "no fifth version", and `CLO1 §2` is a no-go for shared-push strength in [0.2, 0.83].
- **The G11a "Model U" cold-halo profile family**: `FXG11`, `FDP1`, `FXG13`, `FREECOLD`,
  `FLK1` all failed; the real lever is the environmental pair term (D05).
- **Superseded papers**: `CAE1` v1 (anisotropy sign/floor), `RGV7` v6, `CMI9` v8, `TVP1` v1.0,
  `NWT/SYNTHESIS.md`'s "every halo share ruled out", `A0S1`'s crude −0.1569 estimator.
- **More disc speeds, more κ hunts, ENV3 photometric lens list, WCP2 WALLABY reduction**:
  named as "not to be taken up" in `deepseek_push/HANDOFF_2026_12_28_TO_CLOSURE/JOBS.md`.
