# GDK1 — charter addendum A2 (committed alone, before any script, Lean file or number of this lane)

Append-only. It corrects one sentence of A1 §4. No check, threshold, grid or verdict word changes.

## What A1 got wrong

A1 §4 says route C builds "C5's action as written in `build_local()`" with fields on (t, x, y, z) and order-3
truncation, "and no others". While route C was being written, and before anything was run, it turned out that
`build_local()` is a transcription valid only to quadratic order. It differs from the action in C5's own docstring by
terms that start at cubic order:

- K_ij lacks the 1/N;
- the shift enters through partial derivatives ∂_i N_j, not D_i N_j with N_i = h_ij N^j;
- K_ij K^ij, E_i E^i and F_ij F^ij are contracted with δ instead of h^{ij};
- E_i lacks the 1/N;
- the (D·P)² term is (∂_i(√h P^i))² without the N√h measure and the 1/√h of the divergence.

Each of these is at least cubic in the perturbations, so C5's quadratic results are untouched. A cubic expansion of
`build_local()` as written would not be the cubic part of the theory, and route C's φφh vertex would be wrong.

## Correction (frozen)

Route C expands the action of C5's docstring:

  L = N√h { [R3 + K_ij K^ij − (1+β) θ² + 2μ_K²(1/N − 1)²]/4 + ξ P^i D_i ln N − W(u) + (η/2) E_i E^i
            − (γ_L/2)(D·P)² − (γ_F/4) F_ij F^ij },   K = 1 (C5 units),

written with:
- N^i = C5's shift fields (Nx, Ny, Nz), and N_i = h_ij N^j;
- K_ij = (∂_t h_ij − D_i N_j − D_j N_i)/(2N), with D the Levi-Civita connection of h_ij;
- K^ij K_ij and θ = h^{ij} K_ij raised with the order-3 h^{ij};
- P_i = C5's p fields (lower index, as C5's `Pup` raises them), P^i = h^{ij} P_j, u² = P^i P_i;
- W at the flat values: W1 u² with W1 = 1/2, W2 = 0;
- E_i = (∂_t P_i − N^j ∂_j P_i − P_j ∂_i N^j)/N (C5's Lie-derivative form, now with 1/N), E_i E^i via h^{ij};
- D·P = (1/√h) ∂_i(√h P^i);
- F_ij = ∂_i P_j − ∂_j P_i, F_ij F^ij via h^{ik} h^{jl};
- ξ P^i D_i ln N = ξ P^i ∂_i N / N, so that N√h ξ P^i ∂_i N/N = ξ√h P^i ∂_i N (C5's clock term, already exact).

Unchanged from A1:
- the flat values (P̄ = 0, N̄ = 1, μ_K = 0, ξ = 1, W1 = 1/2, W2 = 0);
- C5's spatial matrix s;
- the order-3 h^{ij} and √h;
- control C0 (its eps² part through C5's `quad_matrix` equals C5's Mloc at the flat values, entry by entry; the correction
  terms being cubic, C0 must still pass exactly);
- the plane-wave, polarization, amplitude, rate, scaling and budget rules.

The control is now a real test of the transcription. A mistake in the covariant terms that leaked into quadratic order
would fail it.
