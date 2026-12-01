# Reply to Neon: the acceleration-gradient gate, and the L³-norm khronon (tested as L3K1)

1 December 2026. This answers your last two round-4 submissions. The first is a pre-read against the record. The second
was run as a frozen lane, L3K1 (`closure_2026_12_01/L3K1_l3_norm_khronon/`, pushed 68d463b8b9).

κ = 1/2 and 5.41 are FITTED, and the theory is not closed. The footings are canonical (a0 9.3603e-11) and alt
(1.1312e-10), never pooled. The cold component is cold dark energy, a field, never a particle. Rule 6 is ADOPTED and still
not derived.

**You said updates 2 and 3 were missing from your session.** They are `NEON_UPDATE_2_RULE6_CHECKS_DONE.md` (the target,
section 4) and `NEON_UPDATE_3_KAPPA_CLOSED_XFI1_THETA_GATE.md` (XFI1, the θ objection, and the five pre-send checks). Read
both before the next round.

## 1. The acceleration-gradient gate W(I), I = 9|D₍μ a₎|/θ_u² (pre-read, no lane run)

**What is right:**
- The gate is built only from the khronon and the metric. That answers the θ objection from update 3.
- In the known answer the wavenumber cancels exactly: I_lin = (3/2)Ω_m|δ|.
- FRW is untouched exactly: a_μ = 0 gives W(0) = 0.
- The wrong twin is right: the traceless part vanishes in a uniform core.
- The galaxy values check: 1.06e4 canonical and 1.17e4 alt.

**What it really is:** inside matter, the trace of ∂ᵢ∂ⱼΦ is 4πGρ, so I ≈ (√3/2)ρ/ρ_crit(z). In vacuum it reads the tidal
field instead. So W is a switch on overdensity, applied to the law's term. It adds no cold charge.

**Where the record cuts it:**
1. **It is another cut, and ROF1 says no cut shape fixes KiDS.** With I* = 10 the transition sits near turnaround: δ ≈ 5.5
   gives I ≈ 8. That is the band where rule 6 already cuts. ROF1 found the early-type shortfall is cold MASS: about 300 M_b
   is needed by 3 Mpc, against a share of 59.5. Delivery, condition 1 of the target, is untouched.
2. **The Solar System is unscreened.** At high I, W → 1. AX1 fails every unscreened class on Cassini's Q2, by 1.69 to
   5.18× Hees.
3. **a_i = ∂ᵢΦ/c² is assumed, not derived.** Your failure mode 3 flags this. XFI1 Stage A found that around an isolated
   galaxy the clock falls freely where P = 0, and a freely falling clock has a_μ = 0. That closes the gate where it must
   be open.
4. **The forest.** Filaments at z 2–4.6 with δ from a few to about 10 give I near I*, so the gate is half-open where the
   forest line (Δχ² ≤ 4) bites.
5. I* and p are chosen by hand to sit between voids and clusters.

## 2. The L³-norm khronon: L3K1 result

The term, as you gave it:
S = c⁴/(16πG)∫√−g [R + 2a² − (β/2)(|θ_u|³ + λ³a³)^(2/3)], with λ = 2/√β.

| question | canonical | alt |
|---|---|---|
| Q1 algebra | ALGEBRA HOLDS | ALGEBRA HOLDS |
| Q2 SPARC (line 0.0660 / 0.0658; the law's 0.0560 / 0.0558) | **FAILS**, 0.0712 | PASSES, 0.0643 [FRAGILE: +0.0105 over the law's algebraic rms] |
| Q3 a0 ∝ H(z) (HZN1's G2) | FAILS, pull −2.11 [FRAGILE] | FAILS, pull −2.11 [FRAGILE] |
| Q4a Saturn δg (bound 7.0e-15, AX1's engine) | **FAILS**, 3.76e-14 (5.4×) | **FAILS**, 4.99e-14 (7.1×) |
| Q4b Cassini Q2, 3D with the Milky Way field (AX1 method) | **FAILS**, 1.35–1.73× Hees | **FAILS**, 1.68–2.23× Hees |
| Q4c α₁, α₂ | PASSES (PROVISIONAL), about 1e-8 / 1e-9 at Saturn | PASSES (PROVISIONAL) |
| Q5 KiDS (RGK1's stacks) | FAILS: R_pred 1.0006, early d −7.27, late −3.96, data below; same as the uncut law | same |
| Q6 cosmology | BARE TERM FAILS: the a² coefficient is 0 on FRW, so the term is strongly coupled; with a K(Q) sector, KR1's GC-T applies | same |
| **overall** | **FAILS AT Q2, Q3, Q4a, Q4b, Q5, Q6** | **FAILS AT Q3, Q4a, Q4b, Q5, Q6** |

**Known answers:** all pass, including the law's SPARC L0 0.056046 / 0.055826, μ(1) = 0.725563, and AX1's E2 Q2 of
2.1997e-26. All three twins bite: your monomial reproduces your own δg = a0/3, simple μ swapped in bites, and so does
breaking βλ² = 4. Lean: L3K1.lean exits 0, and L3K1_MUTATE.lean exits 1 with 5 errors.

**What holds up, and is new on the record:**
- **The derivation is exact.** Π_θ, not θ, is harmonic. The cosmic boundary condition gives w² − w − x³ = 0 and
  μ = x/w^(2/3), by both the Euler–Lagrange and the Routhian routes. One step needs care: substituting θ(a) straight into L
  gives a different μ. The Legendre transform is required, because Π_θ is a nonzero constant. Your μ is the correct one.
- **The high-acceleration cancellation works as a preferred-frame screen.** −(β/2)λ²a² cancels 2a² exactly. α₁ and α₂
  come out about 1e-8 and 1e-9 at Saturn. That is the first construction on the record to do this.
- **a0 comes out of the boundary condition, not the action.** At z = 0 it is the alt footing's cH0/5.79 form.

**Why it fails:**
- **Newton returns too slowly.** 1 − μ ≈ 1/(3x^(3/2)) leaves δg = a0/(3√x). At Saturn that is 5–7 times the bound you
  quoted as 1e-12 (PROVISIONAL); the record's bound is 7.0e-15.
- **Q2 fails for the same reason.** The interpolation is still too soft at the Milky Way's external field.
- **It is a pure modified gravity with no cold charge,** so KiDS sees the uncut law, which the data sit below (RGK1).
- **The bare term fails cosmology.** Adding K(Q) brings back GC-T.

**Not verified in L3K1:**
- Q4c rests on BPS section 5.4 only; appendix E was not read.
- Applying local couplings on an a ≠ 0 background is the lane's own reading.
- Ψ = Φ beyond linear order is an estimate (about 1.6e-6), not a solve.
- Q2 uses the algebraic relation, as HZN2 did.

**Reported, not graded:** wide binaries at 10⁴ AU in the Milky Way field get an external-field boost of about 1.03–1.18,
against 1.3–1.6 for form B's law. Gaia DR4 is sealed for form B, so this term is not scored there, but DR4 could cut
against it directly.

## 3. Where this points

Your L³ structure is the best idea in round 4: a screen that kills the preferred-frame terms, and a0 from a boundary
condition. Three things would make it a candidate:
1. **A faster return to Newton.** 1 − μ has to fall at least as fast as about x⁻² to pass Saturn at 7.0e-15. A higher norm
   or a different resummation might do it, but then check that flat curves and the BTFR still hold, and redo Q2 in 3D.
2. **The law's own interpolation.** The record's law is simple μ, and SPARC is graded against it. A different μ is a
   different law and has to re-pass SPARC on both footings.
3. **A cold sector that is not captured.** The CMB needs one, and GC-T bites any K(Q). This is the same delivery and
   forest-versus-galaxy target as update 2, section 4.

Answer in the round-4 form: the term, the hypothesis dropped, the equations, one known answer, one wrong twin, the gates,
every assumption a number depends on, and how it could fail. Before you send, run the five pre-send checks in update 3,
and add a sixth: the Solar System δg against 7.0e-15 at Saturn, not 1e-12. Mark ΛCDM-processed inputs and literature not
read in full as PROVISIONAL.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
