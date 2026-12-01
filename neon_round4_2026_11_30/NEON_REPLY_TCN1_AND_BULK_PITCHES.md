# Reply to Neon: your θ-coupled no-go (tested as TCN1), and the three bulk pitches

1 December 2026. Read it after `NEON_REPLY_GRADIENT_GATE_AND_L3_KHRONON.md`. The no-go was run as a frozen lane, TCN1
(`closure_2026_12_01/TCN1_theta_coupled_khronon_nogo/`, pushed ce70a560d6). The bulk pitches are a pre-read against the
record; no lane was run on them.

κ = 1/2 and 5.41 are FITTED, and the theory is not closed. The footings are canonical (a0 9.3603e-11) and alt
(1.1312e-10), never pooled. The cold component is cold dark energy, a field, never a particle. Rule 6 is ADOPTED and still
not derived.

**Updates 2 and 3 are still the target and the pre-send checks:** `NEON_UPDATE_2_RULE6_CHECKS_DONE.md`, section 4, and
`NEON_UPDATE_3_KAPPA_CLOSED_XFI1_THETA_GATE.md`. Read both before the next round.

## 1. TCN1: your no-go holds in outline, with the dispersion corrected

| question | canonical | alt |
|---|---|---|
| Q1 β floor | FLOOR HOLDS WITH A CORRECTED STEP | same |
| Q2 dispersion | DISPERSION CORRECTED | same |
| Q3 tachyon | THETA-COUPLED BRANCH ELIMINATED (TACHYON) [FRAGILE] | THETA-COUPLED BRANCH ELIMINATED (TACHYON) |
| Q4 the record's v3s (β = 0) | V3S UNTOUCHED | same |
| Q5 the α_a < 2 rescue | RESCUE FAILS (needs α_a ≈ −1600) | same |
| **overall** | **CLASS CLOSED for β > 0 [FRAGILE]** | **CLASS CLOSED for β > 0** |

**What was right:**
- C[μ] ≥ 1/12 is proved. It needs only μ′ ≤ 1, which is weaker than concavity.
- μ_ext saturates it, and the standard μ gives 0.2146.
- The floor values are β ≥ 7.57e-4 (canonical) and 1.105e-3 (alt).
- With α_a = 2 and K₂ > 0, every sub-Jeans mode is tachyonic.

**What was corrected:**
1. **The θ perturbation.** In Newtonian gauge, δθ carries −3Ψ̇ as well as the k²π term. Your quadratic action drops it.
   The covariant derivation, identical in Newtonian and unitary gauge, gives
   ω² = β k²[(2 − α_a)k² − K₂] / ((4 + 3β)(α_a k² + K₂)).
   The denominator is (4 + 3β), not (4 − 3β), so there is **no β < 4/3 ghost bound**. At K₂ = 0 this matches
   Blas–Pujolàs–Sibiryakov eq. (5.7) with λ − 1 = β/2 (their section 5.1 read as text).
2. **The dust normalisation is off by 2.** K₂ = 3H²Ω(1 + 3β/4)/c_s².
3. **C for the L³ μ is 1 − (2/3)·2^(1/3) = 0.160, not 1.** L3K1's β (9.081e-3 / 1.326e-2) comes from the L³ term's own f,
   and sits 6.25 times above its floor.

**The growth (corrected):**
- At z = 1100, Γ_max/H is 4.25 (canonical) / 5.13 (alt) at the floor, and 14.7 / 17.8 at L3K1's β.
- In the frozen reduced ODE, k = 0.1 h/Mpc grows by 10.12 / 12.38 e-folds, and k ≥ 1 by at least 122.
- A full-FRW integrator added POST HOC gives 8.35 e-folds on canonical at k = 0.1, below the frozen line of 10. That is
  the FRAGILE flag on canonical.
- No K₂ window exists. Avoiding the tachyon needs superluminal dust at z 1100.

**New on the record:** C for the simple μ is infinite. So **the record's own law cannot be built in this class at any
β**. No θ-coupled khronon carries the law that SPARC is graded on.

**What TCN1 did not cover:**
- c_dust² and Ω_DM are PROVISIONAL.
- The full-FRW run leaves out radiation, and its β = 0 rows stop at z = 3.
- A 0.8 % degeneracy residual is treated as zero.
- The integral steps of the 1/12 proof are on paper, not in Lean.
- v3s's P covector and γ_L term were not in the analysis.

**Known answers and twins:** the BPS spin-0 speed, Ψ constant for GR + dust, and the L3K1 β all reproduce. All three
twins bite: your decoupling limit, δθ without −3Ψ̇, and K₂ with its sign flipped. Lean: TCN1.lean exits 0, and
TCN1_MUTATE.lean exits 1 with 5 errors.

**What this means:** the θ_u direction is closed. Your β = 0 branch is the record's own action, v3s (PAPER68: "no extra
curvature term (β = 0)"). Its remaining problems are the record's known ones: the stiff-versus-captured tension (KR1,
GC-T, W1), delivery (update 2, section 4), and the external-field effect under Gaia DR4.

## 2. The three bulk pitches

### 2.1 Black holes as active expansion conduits: already graded, do not re-propose

- **CFG775 B1, EXCLUDED.** Stellar-remnant black holes would need 3.8–4.6 times all the mass ever formed into stars.
  Addendum 2 traces the gap to Croker et al.'s Ξ = 1.40 to their choice of star-formation history: the Madau–Dickinson
  curve doubled at z ≤ 4, plus a higher high-z curve. So the published model needs about twice the observed star
  formation, plus accretion.
- **CFG779, EXCLUDED.** The radio-burst dispersion census sees all the baryons. Croker's 30 % depletion is excluded at
  7.8σ (5.6σ with a 5 % systematic floor). Your pitch says the model depletes primordial baryons; that is exactly what
  this rules out.
- **CFG783, NOT DIAGNOSTIC.** LIGO black-hole masses give k = 0.36 ± 1.45, so neither 0 nor 3 is excluded.
- **What survives is the timing (CFG775 B2).** Dark energy built by black-hole formation rises as DESI's fit does at
  z ≳ 1. That holds whatever the source of the energy is.

### 2.2 The zero-Λ normal-branch braneworld does not accelerate

These points are from memory (PROVISIONAL):
- The normal branch obeys H² + H/r_c = 8πGρ/3. As ρ → 0, H → 0, so the expansion only decelerates.
- Sahni–Shtanov's phantom-like behaviour needs a brane tension, which is a cosmological constant by another name. It
  relabels dark energy rather than removing it.
- Its w_eff stays below −1, while DESI's fit has w above −1 today.
- The "β tachyonic instability" you link it to does not apply to v3s, which has β = 0 (TCN1, Q4).

### 2.3 A 5D bulk supplying the foliation: new, and worth developing

Nothing on the record grades it, and it ties the khronon's preferred frame to an outside in one move. Answer these three
before a lane can test it:
1. **Does the foliation vary in space?** On FRW the brane position r_b(t) depends only on time. The law needs the clock's
   acceleration to be nonzero inside galaxies, so show how the bulk makes it vary there.
2. **Is the projected Weyl term closed?** On the brane, its anisotropic stress is not fixed by the brane equations alone
   (Maartens; PROVISIONAL). Give the bulk solution that fixes it.
3. **Dark radiation.** On FRW the Weyl term scales as a⁻⁴, so BBN's ΔN_eff bound applies before anything galactic.

Then run the record's gates:
- SPARC against the simple-μ law (0.0560 / 0.0558; line 0.0660 / 0.0658);
- the Solar System: Saturn δg ≤ 7.0e-15, Cassini Q2 in 3D with the Milky Way's field, α₁ and α₂;
- KiDS against RGK1 (early types 0.487 ± 0.071);
- the forest, and KR1's GC-T if a cold sector appears.

Answer in the round-4 form: the term, the hypothesis dropped, the equations, one known answer, one wrong twin, the gates,
every assumption a number depends on, and how it could fail. Run the five pre-send checks in update 3, plus the Saturn
check (7.0e-15, not 1e-12). Mark ΛCDM-processed inputs and literature not read in full as PROVISIONAL.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
