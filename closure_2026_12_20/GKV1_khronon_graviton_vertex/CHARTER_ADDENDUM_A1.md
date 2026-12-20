# GKV1 — charter addendum A1 (committed alone, before any script, Lean file or number)

Append-only. It fixes what the charter left open, and records the places where the charter's wording cannot be carried
out as written, each with its replacement. No verdict word, threshold or mutation target changes. Information only;
frozen v3s κ = 1/2 FITTED; footings never pooled.

## 1. Literature

Jacobson's and Blas–Pujolàs–Sibiryakov's papers on the cubic structure of Einstein-aether and khronometric theory
are **UNREAD**. The vertex here is derived from C5's own action, so no formula is taken from them. Any comparison
with them is left to a later lane.

## 2. The derived vertex: one new expansion with a general graviton field

**New file `gkv1_vertex.py`.** It executes C5 unedited up to H4, exactly as GDK1's `gdk1_cubic.py` did, and expands
C5's covariant docstring action using the rules GDK1 A2 froze. It does not read `gdk1_cubic.pkl` or any route C
output.

The field content changes:

- **Mode fields** are n, N_x, N_y, N_z, ζ, p_x, p_y, p_z on (t, x, y, z).
- **The graviton** is a general symmetric spatial field H_ij(t, x, y, z) with all six components, carrying the
  marker τ: h_ij = δ_ij + ε(2ζ δ_ij + τ H_ij).
- Order 2 is kept whole.
- Order 3 keeps only the τ¹ and τ² parts.
  - The τ¹ part of the order-3 action is ∫ H_ij δS₂/δh_ij, which is −½ ∫ √h N H_ij T^ij: the charter's stress-tensor
    vertex, with every frame term included.
  - The τ² part is the vertex with two gravitons and one mode, used for K3.
- **Control K0v.** On (t, z), with H restricted to TT along z (H_xx = −H_yy = h₊, H_xy = hₓ, others 0), the order-2
  part must equal C5's Mloc at the flat values, all 100 entries.

A graviton of direction n̂ and polarization λ enters as H_ij = c_λ (R ε_λ Rᵀ)_ij, where:

- ε₊ = diag(1, −1, 0) and εₓ = x̂ŷ + ŷx̂;
- R takes ẑ to n̂;
- c_λ is the Krein scale of C5's Tp or Tx leg along z. That leg has h_xx = −h_yy = c₊ and h_xy = cₓ, so the
  normalization matches GDK1's.

**What this means for K2, stated before any number.** For a graviton along ẑ, the τ¹ vertex is the same mathematical
object as GDK1's route C vertex, computed by different code: a general H instead of z-TT fields.

- K2 therefore tests the implementation (vertex code, off-axis graviton, rate assembly). It is not an independent
  physics derivation.
- GDK1's G3 failure then has one candidate cause: Moore–Nelson's minimal-coupling vertex is not the vertex of the
  khronon + P action.
- The physics test independent of both codes is K1 (Weinberg's soft limit).

## 3. Route U′ and route C′ as computed

**Amplitude engine.** Both routes use GDK1's monomial engine:

- the sum over the 6 leg assignments;
- e^{−iωt + ik·x} legs, conjugated when outgoing;
- Krein-normalized polarizations, e†(∂M/∂ω)e = 2ω, from C5's blocks S [n, N_z, ζ, p_z] and V [N_x, p_x] / [N_y, p_y].
- The S and V legs along a direction k̂ are rotated as in GDK1. In U′ the mode vectors (N_i, p_i) are rotated; ζ and n
  are scalars.

**Route U′.**

- Vertex: the τ¹ monomials of `gkv1_vertex.py`.
- Frame: the decaying mode is along ẑ. The graviton is off-axis at the angle fixed by kinematics, with H rotated
  as above.
- Rate: Moore–Nelson's form from GDK1 A1 §3, integrated over the graviton momentum q with k′ from energy
  conservation:

  dN/dt = (G/ω_X) ∫dq Σ|M′|²/(4k) · (q/ω_T) · k′/(ω_Y′ ω_Y), where ω_Y′ = dω_Y/dk at k′.

  This equals GDK1 A1's form with V² sin⁴θ k⁴ replaced by Σ|M′|²/4. It is exact for the minimal vertex: Σ_pol|M|² =
  4k⁴F′² sin⁴θ.
- Graded quantity: Γ = max(dN/dt, (dE/dt)/ω). Units: |M|²_phys = 4πG |M|²_code, with the 4π absorbed into the factor
  above (derivation in the result note).
- Crossing (T → Y + Y′): GDK1's crossing assembly, with Σ|M′|² in place of the minimal vertex.

**Route C′.**

- One graviton: GDK1's route C unchanged. Vertex from `gdk1_cubic.pkl` with τ ≤ 1, graviton along ẑ, golden rule
  integrated over the graviton's momentum.
- Two gravitons (K3): `gkv1_vertex.py`'s τ² monomials. Both gravitons are off-axis, each with its own R. The decaying
  leg is along ẑ. The golden-rule assembly is GDK1's `rate_C`, with ½ for identical gravitons.

**Precision.** dps 130 for kinematics, dispersions and the amplitude sums. This raises the charter's dps 50, because the
mode-separating terms at k_L(1e20 eV) are 1/k² ≈ 7e-90 relative to ω². At the top point of each K2/K4 channel there
is a dps 160 repeat (information).

## 4. Controls

- **K0a.** The U′ engine, with Σ|M|² set to the minimal 4k⁴F′² sin⁴θ, for Lin(1) → Lin(1) + slow graviton
  (n − 1 = 1e-3). Pass: within 1 % of Moore–Nelson eq. (6). The charter's "Lorentz-invariant scalar limit of V′" is
  not a limit of C5's action (no parameter removes the khronon). K0a tests the rate assembly and its normalization,
  and K0v and K0b test the vertex.
- **K0b.** At three kinematic points of S → S+T and V → V+T at the candidate, kL★ = 1e3 (graviton momentum
  q/k = 0.1, 0.3, 0.6 of the open range), compare Σ|M|²:
  - U′'s vertex with the configuration rotated so that the graviton points along three directions n̂ ≠ ẑ: polar
    angles 0.7, 1.9 and 2.8 rad, azimuths 0.3, 2.1 and 4.0 rad;
  - against GDK1's pkl vertex with the graviton along ẑ.

  Pass: relative difference ≤ 1e-20. This is the charter's rotation control, done at the amplitude level, which is
  sharper than at the rate level.
- **K0c.** For every rotated graviton polarization used: |k̂_i ε_ij| ≤ 1e-40, |ε_ii| ≤ 1e-40, and Krein norms within
  1e-40 of 2ω.
- **K0v.** As in §2.

## 5. K1, Weinberg's soft limit

- Points: kL★ = 1e3, 1e4 and 1e5 at the candidate (η = 0.99 γ_L), channels S → S+T and V → V+T.
- At q/k = 1e-6, 1e-8 and 1e-10, form R = Σ_pol |M|² / (4 ω⁴ v_g⁴ sin⁴θ) for both routes.
  - θ is the on-shell angle between k and q. v_g = dω/dk of the decaying mode.
  - Σ means: averaged over the initial mode's polarizations, summed over the final ones.
- Pass: |R − 1| ≤ 0.01 for both routes, at all 3 k, both channels and all 3 q.

**Normalization.** The charter's factor ε_ij v^i v^j ω needed one. Here it is fixed so that a Lorentz scalar gives
Moore–Nelson's vertex: ω = k, v = 1, so the target reduces to 4k⁴ sin⁴θ.

**Information only.** The other textbook form, ε_ij k^i v^j (momentum density times group velocity), differs from the
charter's by (v_g/v_ph)². The result reports that factor at each K1 point. The grade uses the charter's form.

## 6. Grids for K2, K3, K4 (charter wording narrowed, reasons stated)

- **K2.** The twelve candidate ratios as in the charter. η = 0.5 is information only.
- **K3** and **K4**, on the EFT y = 0 grid (GDK1's KEFT), at all five window η:
  - per channel and η, up to 12 log-spaced open grid points (GDK1's internal-channel rule), plus the highest open
    grid point;
  - K3 channels: S → T+T, V → T+T, T → S+T, and T → V+T if open;
  - K4 channels: every open one-graviton channel: S → S+T, V → V+T, S → V+T, V → S+T, T → S+S, T → S+V, T → V+V.
  - The full grid would need about 2 500 rates, which does not fit the charter's 12 CPU-hour numeric budget.
- **The charter's "GDK1's full grids" is narrowed to EFT y = 0 for K4.**
  - On the surrogate (y ≠ 0) and z = 3 grids, U′ cannot be formed. The surrogate has no action. The z = 3 dispersions
    come from LVUV1's quadratic UV block, whose cubic operators are not written anywhere in the record.
  - Those cells are counted as NOT EVALUABLE for U′, with that reason. GDK1's route U grades of them (worst 3.5e-17
    on the surrogate, 1.2e-27 in z = 3) are reported as information.
  - **Word consequence:** K4 then passes or fails on the EFT y = 0 cells alone. The result states the surrogate and
    z = 3 limitation next to the word.

## 7. Mutations as run

- **M1.** Drop from the U′ vertex every τ¹ monomial containing a lapse or shift field of a mode leg (n, N_x, N_y,
  N_z). That is how "the h-dependence entering through N and N_i" is read: for a TT graviton the graviton's own
  δN and δN_i vanish at linear order, so the frame response sits in the mode legs' lapse and shift.
  - Runs K0 and K1 only.
  - Bite: R_U′ outside [0.5, 2] at q/k = 1e-8 for at least one of the six (k, channel) points.
- **M2.** M_pl → 1 TeV. Runs K4 at the highest open point of each channel and η only. Bite: K4 fails.
- **M3.** A longitudinal ε = n̂n̂ replaces ε₊ for one graviton leg. Runs K0c only. Bite: K0c fails.

Each mutation writes `_MUTATE_` outputs and exits 1 when it bites.

## 8. Lean

As the charter states.
- (c) is for `Matrix (Fin 3) (Fin 3) ℝ`, with hypothesis Rᵀ * R = 1.
- (d) takes Γ ≤ G V² P as a hypothesis.

## 9. Files

- `gkv1_vertex.py` → `gkv1_vertex.pkl`, `gkv1_vertex.out` (K0v).
- `gkv1_rates.py [--mutate M1|M2|M3]` → `gkv1_rates.out`, `gkv1_results.json`. It execs GDK1's `gdk1_decay.py` up
  to its G1 marker for the dispersions and rate helpers (GDK1's C_U is re-run there, as information).
- `KhrononVertex.lean`, `KhrononVertex_MUTATE.lean`.

Scratch smoke tests on thin grids may be run before the graded run. They are disclosed, and any fix is committed
before the graded run.
