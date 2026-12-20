# PFT1 — CHARTER ADDENDUM A1 (committed alone, before any script or number)

Freezes the bound values, the calibration formulas, the extraction recipe and the backgrounds. Nothing here was
chosen after seeing a PFT1 number; no PFT1 script exists yet.

## 1. Calibration formulas (C0)

Source: Blas, Pujolàs, Sibiryakov, arXiv:1007.3503, Sec. 5.4, read verbatim:
- eq. (91), small α, β, λ': α1 = −4(α − 2β), α2 = (α − 2β)(α − λ' − 3β) / (2(λ' + β));
- eq. (87): G_N = 1/(8π M'²(1 − α/2)); eq. (89): G_cosm = 1/(8π M'²(1 + 3λ'/2 + β/2));
- eq. (85): λ' = λ − 1 − β; eq. (86a): c_g² = 1 + β.

Map to the CONE1 action: our θ² coefficient is (1 + β_ours), ξ = 1, so BPS λ = 1 + β_ours, BPS β = 0, λ' = β_ours.
C0 uses the P-free khronometric with an added (α/4)(∂n)² term (the BPS α a_ia^i with M_P²/2 = 1/(4K), K = 1).
Then α1 = −4α, α2 = α(α − λ')/(2λ'), G_cos/G_N = (2 − α)/(2 + 3λ').

**C0 criterion, amended.** Eq. (91) is leading order in the small parameters, so the charter's "residual 0 and 1e-10"
cannot apply to it. C0 passes iff, at (α, λ') = (1e-6, 1e-3), (1e-5, 1e-2), (1e-4, 1e-3):
|computed/formula − 1| < 10 max(α, λ') for α1, α2 and G_cos/G_N; computed γ = 1 to the same tolerance; and the O(v²)
reference (section 2) is the same at λ' = 1e-3, 1e-2, 1e-1 to relative 1e-8.

Not used: Yagi et al. (arXiv:1311.7144) eq. (21) relation α2 ≈ α1/8, which disagrees with BPS eq. (91) unless α = 2β.
Their exact eqs. (48)-(49) were not read verbatim and are not used.

## 2. Extraction recipe (O1)

Linear response of the C5 quadratic matrix M(ω, k) (plane wave along z, background P̄ at angle θ to z) to a point
dust source moving at v relative to the khronon frame: ω = k·v; matter couples through ½h_μνT^μν with
T^00 = m(1 + v²/2), T^0i = m v^i, T^ij = m v^iv^j; h00 = −2n, h0i = N_i, h_ij = s_ij. U ≡ −n from the same theory's
static (v = 0) response, so G_N normalisation cancels.

- α1 from the transverse shift (gauge invariant under t → t + ξ0): PPN gauge gives h0⊥ = −(4 + α1/2) U v⊥ (γ = 1,
  ζ1 = ξ = 0), so **α1 = −2(N⊥/(U v⊥) + 4)**.
- α2 from the time-slicing invariant **I = h00 + 2 v_z h0z** (k along z). In PPN gauge h0z = (−3 − α1/2 + α2) v_z U,
  so the v_z² coefficient of I/U shifts by 2(α2 − α1/2). The reference I_ref is the P-free khronometric at α = 0,
  where eq. (91) gives α1 = α2 = 0: **α2 = α1/2 + [(I − I_ref)/U]_{v_z²} / 2**.
- γ = ζ/U is reported (must be 1); the v⊥² part of I is reported against I_ref (conservative structure, information).
- v components 1e-25 (dps 300; second differences for v_z²).

## 3. Backgrounds and grading points

Charter correction: y = g/a0 at 1 AU is 6.3e7 (canonical) / 5.2e7 (alt), not 5e10. The y grid stays.

Two background conventions, both graded (a check passes only if it passes in both):
- **(a) record's Solar-System convention** (C5 `bg_named("Solar System")`, used by CONE1): u0 from the Galactic
  external field x_e = max of D7d (2.60 canonical, 2.154 alt), local lapse gradient g = G M_sun/r².
- **(b) local saturation**: u0 = a0 y/(1 + y) with y = g/a0 at the same r (C5 `bg(a0L, y)`); also on the charter's y grid.

O1 graded at r = 1 AU (k L★ = L★/1 AU) for all four PPN bounds, θ ∈ {0, π/4, π/2}, max |α| taken. Reported, not
graded: r = 1e9 m and 1e4 m, and the y grid.

## 4. Bounds (verified from the primary sources)

| quantity | bound | source |
|---|---|---|
| α1 weak field | abs < 1e-4 | lunar laser ranging, as quoted in arXiv:1311.7144 Sec. II.1 and 1007.3503 Sec. 5.4 |
| α2 weak field | abs < 1e-7 | solar spin alignment, same two quotes |
| α̂1 strong field | −3.5e-5 < α̂1 < 3.3e-5 (95%) | Shao & Wex, arXiv:1209.4503 abstract: −0.4 (+3.7, −3.1) e-5, PSR J1738+0333 |
| α̂2 strong field | abs < 0.8e-9 | Shao et al., arXiv:1307.2552 abstract: abs < 1.6e-9 (95%); halved because a later review reports a factor −1/2 between conventions that was not checked in the body (conservative) |
| c_T − 1 | −3e-15 ≤ c_T − 1 ≤ 7e-16 | arXiv:1710.05834 abstract |
| G_cos/G_N | abs(G_cos/G_N − 1) ≤ 1/8 | arXiv:1311.7144 after eq. (28) (BBN); 1007.3503 quotes 0.13 |
| extra radiation (O4) | fraction < 1.3e-4 | Kramer et al. arXiv:2112.06795 abstract: GR quadrupole validated at 1.3e-4 (95%), double pulsar |

Pulsar bounds transferred with zero sensitivities (charter caveat). J1738+0333 orbital decay (Freire et al.,
arXiv:1205.1450 abstract: intrinsic (−25.9 ± 3.2)e-15, GR (−27.7 +1.5/−1.9)e-15) reported as information.

## 5. O2, O3, O4 details

- **O2**: G_cos from the minisuperspace reduction of the CONE1 action (homogeneous P = 0), G_N from O1's static
  response under (a) and (b) at 1 AU. Graded value: the worse of the two.
- **O3**: c_T from the roots of det M near ω = k, at f = 100 Hz (k L★ = 2π f L★/c), on backgrounds y = 0
  (cosmological propagation) and (a); graded max abs(c_T − 1) over tensor roots, θ grid.
- **O4**: double pulsar, P_b = 0.10225156 d, m_A = 1.3381, m_B = 1.2489 M_sun (Kramer et al. 2021; used only to set
  ω = 4π/P_b and the wave-zone radius r = c/ω, not re-verified). Monochromatic quadrupole source (traceless Q_ij,
  orientation-averaged over an orthonormal basis): T^00 = −½k_ik_jQ_ij, T^0i = −½ω k_jQ_ij, T^ij = −½ω²Q_ij. At
  fixed ω, power into each mode with real on-shell k_m is k_m² Σ_j abs(e_j†J)²/abs(λ_j), with e_j the null vectors of
  M(ω, k_m) diagonalising ∂_kM on the null space (λ_j its eigenvalues). Tensor = roots with abs(k/ω − 1) < 1e-3.
  Fraction = non-tensor / tensor, max over θ and over backgrounds (a) and (b) at r = c/ω. Unscreened y = 0 reported as
  information.
- **O5**: as chartered, only if the candidate fails.

## 6. Unchanged

Words, mutations (M1 α = 1e-2 with P kept; M2 ξ = 1 − 1e-12; M3 β = 10), Lean plan, caveats. Footings separate.
M2 is implemented as the BPS ξ (coefficient of R) on the tensor gradient energy (the k² part of the hp, hx
diagonal entries); C5's own symbol `xi` is the clock coefficient and is not touched.
