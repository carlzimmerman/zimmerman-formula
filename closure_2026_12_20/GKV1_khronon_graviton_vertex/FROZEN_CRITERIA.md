# GKV1 — FROZEN CRITERIA (written before any script, Lean file or number)

**Question.** GDK1 ended NOT EVALUABLE (G3 FAIL), for two reasons:

1. Route U used Moore–Nelson's minimal-coupling vertex V = ½[F′(k²) + F′(k′²)], carried over from a Lorentz scalar.
   Route C computed the rate from the cubic khronon + P action. The two disagreed by a factor of up to 3.58, against
   a factor-3 band.
2. The channels with two graviton legs (S → T+T, V → T+T, T → S+T) were open but could not be rated. C5's field basis
   holds the TT modes only along z.

This lane addresses both:

- It derives route U's graviton vertex from the khronon + P action itself, as the stress tensor of each mode, with no
  Lorentz-scalar import.
- It builds off-axis TT legs, so that every three-leg channel can be rated in route C.

Then it asks whether the two routes now agree, and whether any channel is fast enough to matter.

Information only. It adopts nothing and moves no gate word. GDK1's word stays as frozen. Frozen v3s κ = 1/2 stays
FITTED. The law, a0 and κ are untouched. The canonical and alt footings are computed separately and never pooled.

## Record checked before freezing (disclosed)

GDK1's graded numbers are known to the writer of this charter:

- Γ_C/Γ_U at the candidate (η = 0.99 γ_L, kL★ = 1e3, 1e4, 1e5):
  - S → S+T: 3.58, 2.09, 2.04;
  - V → V+T: 1.80, 1.81, 1.81.
- At η = 0.5: 1.36–1.37 and 2.21–2.23.
- Route C's rates for the mode-changing channels S → V+T and V → S+T (route U gave 0).
- G2: worst Γ/ω 3.5e-17. z = 3: at most 1.2e-27.
- The cubic expansion `gdk1_cubic.pkl` with up to two tensor fields (C0 PASS).

Because the target ratios are known, the vertex derivation is fixed here, before any code, and may not be adjusted
after seeing a ratio. The derivation file must not read `gdk1_cubic.pkl` or any route C output.

GDK1 left the following literature UNREAD: Jacobson's and Blas–Pujolàs–Sibiryakov's papers on the cubic structure
of Einstein-aether and khronometric theory. A1 reads them, or records them UNREAD.

## The derived vertex (route U′)

- **Rule.** Write the quadratic action S₂[φ; g] of the S and V modes on a weakly curved background:
  - g_μν = η_μν + 2 h_μν/M_pl, h TT;
  - the khronon frame u_μ is kept as the unit normal of the foliation, so that it carries h through N, N_i and h_ij;
  - every term is covariantized by the same rules A2 froze for C5's docstring action (1/N, D_i N_j, h^ij, √h N).
- **Stress tensor.** T^ij = −(2/√h N) δS₂/δh_ij at h = 0, evaluated between one-mode states. This includes the
  terms from the khronon frame's response, through N and N_i, which minimal coupling misses.
- **Vertex.** V′(k, k′, q, ε) = ε_ij T^ij(k, k′) for each pair of Krein-normalized polarizations (C5's blocks,
  rotated). It is off-diagonal in the mode labels, so route U′ also rates S → V+T and V → S+T.
- **Rate.** The rate formula is Moore–Nelson's eq. (4) as generalized in GDK1 A1 §3: the same phase space, quadrature,
  units (|M|²_phys = 4πG |M|²_code) and graded quantity Γ = max(dN/dt, (dE/dt)/ω). Only the vertex changes.

**Precision.** dps 130 for kinematics and dispersions (GDK1 A3), dps 50 for vertex sums, plus a dps 100 repeat at the
candidate.

## Off-axis TT legs (route C′)

At flat values (P̄ = 0, which GDK1 also used) the background is spatially isotropic. A graviton of direction n̂ is
therefore obtained by applying the spatial rotation R(n̂) to every field, background included:

- the TT polarizations e₊ and eₓ along n̂ are built as R ε R^T;
- the S and V legs are rotated as in GDK1.

Route C′ uses GDK1's cubic expansion, keeping the τ² monomials, for the two-graviton channels. It uses the same
Krein normalization and the same golden-rule rate as GDK1.

## Checks

- **K0 controls** (all must pass before any graded rate):
  - **K0a.** In a Lorentz-invariant scalar limit (one scalar, ω² = n² k², no khronon terms), V′ equals Moore–Nelson's
    vertex and the code reproduces their eq. (6) within 1 % at n − 1 = 1e-3.
  - **K0b, rotation control.** For the one-graviton channels S → S+T and V → V+T at the candidate, route C′ with
    n̂ ≠ ẑ (three directions) reproduces GDK1's route C with n̂ = ẑ, to 1e-20 relative, at kL★ = 1e3.
  - **K0c, transversality.** The rotated TT polarizations satisfy k̂_i ε_ij = 0 and ε_ii = 0 to 1e-40, and the Krein
    norms equal 2ω to 1e-40.
- **K1, soft limit.** As q → 0 at fixed k, both routes approach Weinberg's soft-graviton factor for the decaying
  mode's own dispersion: ε_ij v^i v^j ω, with v = ∂ω/∂k.
  - Measured as the ratio of each route's amplitude to that factor at q/k = 1e-6, 1e-8 and 1e-10, for S → S+T and
    V → V+T at the candidate.
  - Pass: within 1 % for both routes.
  - This is the sharp test that is independent of the hard structure.
- **K2, route agreement.** Γ_U′/Γ_C′ ∈ [1/3, 3] at the candidate for:
  - channels (a) S → S+T and V → V+T;
  - channels (c) S → V+T and V → S+T;
  - at kL★ = 1e3, 1e4 and 1e5: twelve ratios in all.
  - η = 0.5 is reported as information only.
- **K3, the two-graviton channels.** S → T+T, V → T+T and T → S+T are rated by route C′:
  - on GDK1's EFT y = 0 grid (4 per decade up to k_L(1e20 eV));
  - at all five window η;
  - Pass: Γ/ω < 1e-3 on every graded cell.
  - T → S+T is the graviton's own decay. Its lifetime at kL★ = 3.5e6 (the pulsar scale) and at k_L(1e20 eV) is
    reported.
- **K4, re-grade.** Route U′ is run on GDK1's full grids (EFT, surrogate, z = 3) for the one-graviton channels.
  - Pass: Γ/ω < 1e-3 on every graded cell.
  - The z = 3 non-monotone cells stay NOT EVALUABLE under GDK1 A1's rule. They are counted, not rated.

## Words

- **GKV1-BENIGN**: K0, K1, K2, K3 and K4 pass. The routes agree, and no graviton channel is fast enough to matter.
- **GKV1-HARMFUL**: K0 passes, and K3 or K4 finds Γ/ω ≥ 1e-3 on some graded cell. The channel, η, k range and Λ are
  named.
- **GKV1-ROUTES-DISAGREE**: K0 passes, K3 and K4 pass, and K1 or K2 fails. The derived vertex still does not match
  the cubic action. Which one is wrong is not decided here.
- **NOT EVALUABLE**: a K0 control fails, or the derivation or route C′ exceeds the budget (8 CPU-hours symbolic, 12
  CPU-hours numeric). The reason is stated.

## Mutations (each writes `_MUTATE_` outputs and exits 1 when it bites)

- **M1**: the frame-response terms (all h-dependence entering through N and N_i) are dropped from T^ij, leaving the
  minimal-coupling part. Bite: K1 fails for route U′ at q/k = 1e-8, with the ratio outside [0.5, 2].
- **M2**: M_pl → 1 TeV in the vertex normalization. Bite: K4 fails.
- **M3**: one rotated graviton polarization is replaced by a longitudinal ε_ij = n̂_i n̂_j. Bite: K0c fails.

Each bite line is one-sided, with a wide margin.

## Lean (certificate and false twin)

`KhrononVertex.lean`, with the physics premises as explicit hypotheses and no axiom declarations:

- **(a) Band symmetry.** For r > 0, r ∈ [1/3, 3] ⟺ 1/r ∈ [1/3, 3].
- **(b) Band chaining.** If r₁ ∈ [1/a, a] and r₂ ∈ [1/b, b] with a, b ≥ 1, then r₁r₂ ∈ [1/(ab), ab].
- **(c) Rotated transversality.** For an orthogonal R and any ε with ε n = 0, R ε R^T is transverse to R n.
  Stated for 3 × 3 real matrices.
- **(d) Rate bound.** If |V| ≤ B and the phase-space integral is at most P, then Γ ≤ G B² P. Hence Γ/ω < ε whenever
  G B² P < ε ω.

The build must exit 0, using standard axioms only. The false twin makes three false claims and must fail with exactly
three errors and exit 1. Both are built from `fable_independent_2026/lean_2026` with the record's relative-path command.

## Rebinding

- C5, SPC1, LVUV1 and GDK1 machinery is executed as GDK1 did, unedited: exec slices, not imports that edit.
- GDK1's `gdk1_decay.py` and `gdk1_cubic.pkl` are read-only inputs for route C′ and K0b.
- New code goes in `gkv1_vertex.py` (the derivation, which does not read route C outputs) and `gkv1_rates.py`.
- Charter and addenda are committed alone, before the code or numbers they govern.
