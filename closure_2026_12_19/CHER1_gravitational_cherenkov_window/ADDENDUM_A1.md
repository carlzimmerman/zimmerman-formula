# CHER1 — ADDENDUM A1 (implementation details; committed before any graded number)

Written after reading the three papers in full and before computing any emission strength. It fixes the details the
charter left open. It moves no threshold and no verdict word.

## What the papers fix

- **Moore & Nelson 2001** (JHEP 0109:023, hep-ph/0106220), eq. (3.2): a nearly luminal point particle (β → 1) emitting a
  spin-2 mode of index n loses dE/dt ≃ G p² ∫ k dk sin⁴θ. At k ≪ p, cos θ = 1/n = v, so the spectrum is
  d²E/dk dt = S G p² k with S_T = (1 − v²)². Their bound (4.1), n − 1 ≤ √(m_pl²/((0.1E)³ t)) ≃ 2e-15, uses E = 3e11 GeV,
  t = 10 kpc = 1.57e36 GeV⁻¹ and partons carrying 0.1 of the momentum.
- **Elliott, Moore & Stoica 2005** (JHEP 0508:066, hep-ph/0505211), eqs. (4.9), (4.13), (4.14): the aether's
  longitudinal mode is **not spin-suppressed**. Its emission does not vanish as its speed → 1 and is set by its mixing
  with the graviton. At k → 0 their spectrum is dN/dk dt = 2 G p² (c₃ − c₄)²/|c₁ + c₄|, i.e. S = 2α with α the squared
  mixing (derived here from their (4.9) and (4.13); their total (4.14) at s = 1 reproduces 17/24 = (2/15)·5.3125).
  For unsuppressed emission they weight quarks by ∫x³f = 0.0052 (their text before (4.15)).
- **Milgrom 2011** (PRL 106, 111101, arXiv:1102.1818), eqs. (1)–(4): in a theory that is GR at accelerations ≫ a₀, a
  cosmic ray's own field screens emission within r_M = (Gp/ca₀)^{1/2}, so the spectrum S G p² k is cut at k ~ 1/r_M,
  the hadron radiates coherently (no parton factor), and D_loss = q ℓ_M with ℓ_M = c²/a₀ and the energy cancelling.
  His factor 1 − μ(a/a₀) at a/a₀ = (k r_M)² is what the screening must supply. The integral converges only if that factor
  falls faster than 1/(a/a₀).

## Method (fixed now)

1. **Matrix.** C5's 10-field quadratic matrix M(ω, k) (`covariant_push_2026_10_22/C5_health/c5_health.py`, executed
   unedited up to its H4 marker with outputs redirected, as in CONE1), k along z, background P̄ and lapse gradient at
   angle θ to k from C5's `bg(a0L, y, ...)`. Candidate β = 1e-3, γ_F = γ_L, μ_K = 0, L★ = 24 pc, η/γ_L from the list below.
2. **Matter vertex** (matter on the physical metric only; T^{μν} = E v̂^μ v̂^ν, v̂ = (1, p̂), β = 1; δg₀₀ = −2n,
   δg₀ᵢ = Nᵢ, δgᵢⱼ = sᵢⱼ): ĵ over (n, Nx, Ny, Nz, ζ, hp, hx, px, py, pz) =
   (−1, p̂x, p̂y, p̂z, 1, (p̂x² − p̂y²)/2, p̂x p̂y, 0, 0, 0).
3. **Emission strength of mode i.** For each root 0 < ωᵢ < k, the Cherenkov angle is cos θc = ωᵢ/k. The null space
   {e} of M(ωᵢ) gives Rᵢ = vᵢ Σ_e |ĵ·e|²/(e†(M₁ + 2ωᵢM₂)e), averaged over 8 azimuths φ of p̂ about k. Roots with
   ωᵢ ≥ k emit nothing.
4. **Calibration (C1b).** The reference is the Minkowski block (P̄ = 0, lapse gradient 0) with the hp, hx ω²-coefficients
   scaled by 1/v_T², at the same k. Sᵢ = (1 − v_T²)² Rᵢ/R_T(v_T) with v_T² = 0.8. C1(b) passes iff the machinery
   reproduces Moore–Nelson's sin⁴θ law, i.e. R_T(v)/(1 − v²)² is the same at v_T² = 0.5 and 0.8 to rel 1e-9 (so the
   calibration constant does not depend on v), and iff (4.1) recomputed from (3.4) gives 2e-15 within a factor 2.
5. **C2 tensors.** At y = 0, with p̂ fixed at 60° to k (not a Cherenkov angle), the theory's luminal tensor |ĵ·e|²/N
   equals the reference block's at v_T = 1 to rel 1e-9. Every Sᵢ on the grid is finite.
6. **Grid.** η/γ_L ∈ {1 + 1e-6, 1.01, 1.1, 1.25, 1.5, 2, 4}; y ∈ {0, 1e-4, 1e-3, 1e-2, 0.1, 0.3, 1, 3, 10, 1e2, 1e3,
   1e4, 1e6}; cos θ at 3 Gauss–Legendre nodes on [0, 1]; kL★ ∈ {1e6, 1e8, 1e10, 1e12}. Both footings. Large-k behaviour:
   if Sᵢ changes by < 1e-3 (rel) from 1e10 to 1e12 it is taken as constant; otherwise a power law from those two points
   is used to extrapolate.
7. **C3 (linear, EMS form).** S_lin = Σᵢ Sᵢ(y = 0) at the largest k (extrapolated to k = p if a power law),
   D_lin = 1/(S_lin G p³ × 0.0052) in natural units (G = 1/m_pl², m_pl = 1.2209e19 GeV, ħc = 1.97327e-16 GeV m).
8. **C4 (Milgrom form, this action's screening).** y(k) = (k r_M)², r_M² = G E/(c² a₀) (E = pc). Emission with the
   particle's own field included: dE/dt = G p² ∫ S(y(k), k) k dk = (G p a₀ / 2) ∫ S dy in c = 1 units, so
   D_loss = 2 ℓ_M / ∫₀^∞ S̄(y) dy, with S̄ the cos θ-average of Σᵢ Sᵢ at kL★ = (L★/r_M)√y (by step 6's extrapolation).
   **Premise test:** PASS iff S̄(y) falls faster than 1/y between y = 1e4 and 1e6 (then the tail beyond 1e6 is added
   analytically); otherwise the premise fails in this action, C4 reports it, and C3 governs.
9. **C5 / C6.** Survival iff D ≥ path for E = 1e19, 1e20 eV and paths 10 kpc, 100 Mpc, per footing. The allowed set of
   the η list is reported; CONE1's window edge (1 + ~1e-18) is represented by 1 + 1e-6 (the list's nearest point;
   disclosed). Verdict words as in the charter.
10. **Mutations.** M1: ĵ = 0 (no coupling) — D = ∞ everywhere, verdict not CLOSED. M2: every mode's kinematic speed set
    to 1 (cos θc = 1, no emission) — same requirement. M3: ĵ × 1e3 (squared coupling × 1e6) — the candidate's governing
    D_loss must fall by at least 1e5. Mutations run on a reduced grid (η ∈ {1.25}; y ∈ {0, 1, 1e4, 1e6}).

Frozen v3s κ = 1/2 FITTED; footings never pooled; no gate word moves.
