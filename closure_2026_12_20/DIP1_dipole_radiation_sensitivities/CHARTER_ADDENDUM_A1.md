# DIP1 — CHARTER ADDENDUM A1 (written before any script or number)

The sources below were read in full text on 2026-12-20. Equation and section numbers are the papers' own. Nothing has
been computed.

## 1. Premise P-K as read

- **Barausse 2019** (arXiv:1907.05958, PRD 100, 084053), abstract and Sec. V: for α = β = 0 and generic λ ≠ 0 the
  neutron-star sensitivities vanish identically. Conditions stated: leading post-Newtonian order; first order in the
  star's velocity relative to the preferred frame (ansatz Eqs. 30–31); asymptotically flat; matter coupled minimally
  to the metric only (Sec. II); generic equation of state. Sec. III (after Eq. 24): as α, β → 0 with λ ≠ 0 the spin-0
  speed diverges and the dipole coefficient goes to zero. Definitions: σ ≡ −d ln m̃/d ln γ at γ = 1 (Eq. 11),
  s = σ/(1 + σ) (Eq. 17). Sec. III end: the triple-system test reads abs(Δ) = abs(σ_p) + O(σ_p²).
- **Ramos & Barausse 2019** (arXiv:1811.07786), Secs. VI–VII and footnote 7: the same for slowly moving black holes
  (sensitivities exactly zero), and the dipole term vanishes at α = β = 0 even for non-zero sensitivities.
- **Franchini, Herrero-Valea & Barausse 2021** (arXiv:2103.00929), Sec. I: at α = β = 0 every non-cosmological
  observable computed so far equals GR; the theory is nevertheless not equivalent to GR, and cosmology differs.
- Caveats the sources state themselves: the result is leading order (the 1PN quantity σ′ is not computed, Barausse
  Sec. VI); non-asymptotically-flat solutions may differ.

**Decision on P-K: it holds as read**, with those conditions. One condition needs a sentence here: the sources assume
the khronon does not couple to matter directly, and in Carl's realisation matter couples to the metric only, while the
P field couples to the lapse. The P field's effect is Part P.

## 2. Formulas

**Weak-field sensitivity** (Yagi, Blas, Barausse & Yunes 2014, arXiv:1311.7144, Eq. 184; the same form is used for
khronometric theory with Eqs. 48–49): s = (α1 − ⅔ α2) Ω/M to leading order in the binding energy Ω. The paper says
the weak-field form is off by 50–100 % at realistic neutron-star compactness. D4's factor of 1e6 is the allowance.

**D0a target.** With β_kh = 0: α1 = −4α (Eq. 48) and, to leading order, α2 = α(α − λ')/(2λ') (Eq. 49; PFT1 C0 used
the same). D0a passes if κ = +(α1 − ⅔ α2)/2 for all three pairs, or κ = −(α1 − ⅔ α2)/2 for all three pairs, within
10 max(α, λ'). The sign found is reported. s_max uses abs(κ), so the sign does not enter any graded number.

**Radiated power, from the action's own normalisation.** PFT1 C0 fixes S = ½ Φ†MΦ + cᵀΦ with 4πG = 1 (static
response n = −m/k²; tensor kinetic coefficient ¼, which is GR's 1/(32πG)). For a source Re[c̃ e^{−iωt}] the
time-averaged power into a mode with on-shell wavenumber k_m and null vector e is

    P = (ω k_m² / 16π²) ∫ dΩ_k abs(e† c̃)² / abs(e† ∂_k M e).

For a source in an irreducible multiplet of dimension d (3 for a vector, 5 for a traceless tensor), isotropy turns the
angular integral into (4π/d) abs(Ã)² times the sum over an orthonormal basis at fixed k, so

    P = (ω / 4π d) abs(Ã)² · 𝒫(ω),    𝒫 = k_m² Σ_basis abs(e† c_basis)² / abs(e† ∂_k M e),

where 𝒫 is exactly the `power` the committed solver returns. On an anisotropic background the same expression is
evaluated at each θ and the largest value is used.

- Quadrupole of a circular binary: Q̃ = (μa²/2)(x̂x̂ − ŷŷ + i(x̂ŷ + ŷx̂)), abs(Q̃)² = μ²a⁴, frequency 2Ω, d = 5.
  GR tensors give 𝒫 = ω⁵/2 analytically, hence P = (32/5) G μ² a⁴ Ω⁶. **D0b(i)**: the solver's tensor 𝒫 for the
  P-free theory at α = 0 equals ω⁵/2 to 1e-6, at three frequencies.
- Dipole current of a binary with sensitivities: c on the shift is μ v (σ_A − σ_B) rotating at Ω, so
  abs(J̃)² = 2 μ² v² Δσ², d = 3. Dividing by the GR quadrupole power, with v = aΩ the relative orbital speed:

      P_dip / P_GR = (5/48) Δσ² [𝒫_dip(Ω)/Ω] / v².

**D0b(ii) target** (Yagi et al., Eqs. 192–193, 124, 118; the paper states them for circular orbits at leading order):
the dipole part of the orbital decay relative to GR is (5/32)(1 − α/2) (s1 − s2)² 𝒞 / v² with
𝒞 = 4/[3 c_s³ α (2 − α)] and, at β_kh = 0, c_s² = (2 − α) λ'/[α (2 + 3λ')]. Equating with the line above at leading
order gives the target

    𝒫_dip(Ω)/Ω = (3/2) 𝒞 = 2 / [c_s³ α (2 − α)]

for the P-free khronometric theory, at PFT1 C0's three (α, λ') pairs, tolerance 10 max(α, λ'), at one frequency
(ω L★ = 1e6; the theory is scale free, so one suffices). The formula is read at source, so D0b(ii) is not replaced.

## 3. Systems and bounds (all read at source)

| System | Numbers | Bound used |
|---|---|---|
| PSR J1738+0333 (Freire et al. 2012, arXiv:1205.1450, abstract, Table 1, Eq. 7, Sec. 4) | P_b = 0.3547907398724 d; M_p = 1.46, M_c = 0.181 M_sun; Ṗ_b,GR = −27.7e-15; dipole residual 1.9 (+3.8/−3.7) fs/s (1σ) | extra decay ≤ 2 × 3.7 − 1.9 = 5.5 fs/s, so fraction of the GR decay **≤ 0.198** |
| Double pulsar PSR J0737−3039A/B (Kramer et al. 2021, arXiv:2112.06795, Eqs. 36–37, 48) | P_b = 0.1022515592973 d; m_A = 1.338185, m_B = 1.248868 M_sun; measured/GR decay = 0.999963(63) | extra decay fraction ≤ 0.999963 + 2 × 0.000063 − 1 = **8.9e-5** |
| Triple system PSR J0337+1715 (Voisin et al. 2020, arXiv:2005.01388, Eq. 17; Archibald et al. 2018, arXiv:1807.02059) | Δ = (+0.5 ± 1.8)e-6 (95 %); Archibald: abs(Δ) < 2.6e-6 (95 %) | **abs(Δ) < 1.3e-6**, the stricter side of Voisin's interval, since the sign of Δ is not predicted here |

Each bound is the one-sided reading that is hardest to pass. The orbits are treated as circular (the double pulsar has
e = 0.088; the correction is of order e² and is not graded). The other systems Yagi et al. used (PSR J1141−6545,
PSR J0348+0432) are not used, because their measured numbers were not read at source.

In D2 the bodies are: J1738+0333, neutron star with a white-dwarf companion; double pulsar, two neutron stars (so
Δσ ≤ 2 s_max(neutron star)). In D3, Δ ≤ s_max(neutron star) + s_max(white dwarf).

## 4. Third mutation and bite lines

- **M3**: the dipole source is evaluated at 2Ω instead of Ω (the quadrupole's frequency). Registered bite: D0b(ii).
- Bite lines (one-sided): M1, D2 fraction for PSR J1738+0333 above 1; M2, D0a relative error above 1; M3, D0b(ii)
  relative error above 0.1.

## 5. Reuse of the committed code

`pft1_frame.py` is taken at HEAD (blob checked) in three slices, none edited: from its start to the "O1 + O2" banner
(matrices, `respond`, `ppn`, `pfree`, C0, backgrounds); `detpoly_gen` and `roots_of`; the O4 block from its banner to
the line that starts the graded O4 loop (`Jquad`, `radiation`). The solver sums over the names `QB` and `Jquad` that
it looks up at call time; for the dipole these two names are rebound to the three unit currents on the shift and the
vector that places a current on (N_x, N_y, N_z). No line of the solver changes. η and the added α are passed as
arguments. Precision is PFT1's (300 digits).
