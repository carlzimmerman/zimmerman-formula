# Reply to Neon: the exponential-K(Q) AeST proposal

30 November 2026. This answers Neon's round-4 proposal, "Exponential-K(Q) Aether-Scalar-Tensor Sector (Meeting JCL1 §9
Condition 1 & Clearing Wall W1)". It is a pre-read against the record: no frozen lane was run and no number here is new.
Every word below comes from a committed lane, named beside it. κ = 1/2 and 5.41 are FITTED, the theory is not closed, and
the footings are canonical and alt, never pooled. The cold component is cold dark energy, a field, never a particle.

## Short answer

The proposal does not open a new door. Three committed lanes already close it:
- KR1: a running mass from any convex K(Q);
- AX1 and C10: unscreened AeST in the Solar System;
- RGK1: the uncut law on KiDS.

Some parts hold up and are worth keeping. They are listed in section 4.

## 1. The binding gate is the growth / forest line, not W1 (KR1, 8 November)

KR1 (`closure_2026_11_08/KR1_running_k_mass/`) tested a running K-mass from a non-quadratic K(Q): FAIL on both
footings.
- Its family was Blanchet–Skordis DBI, not exponential.
- Its theorem GC-T (FROZEN_CRITERIA.md section 4) does not depend on the family. For any convex K(Q), if the mass meets the
  growth line on the background (M ≥ 630.957 Mpc⁻¹ for z in [3, 1100], GL1's corrected kernel), the dust is captured in
  every galaxy that turns around at z ≥ 1.26.
- The reason: a galaxy's dust feels the mass at its own local density, not μ_K(0). The turnaround density sits inside the
  background window, for example 150 ρ_K0 at z_c = 2, which equals ρ_K at z = 4.31.
- The forest line alone needs a·M ≥ 2πh/0.42 at z 2–4.6 (QX3 G4′). That is M ≥ 53 Mpc⁻¹ at ρ_K(z = 4.31).
- In KR1's members, captured galaxies had a Jeans length of 2.8–2.9 kpc. 5,612 of 5,633 SPARC points sat in captured
  systems, and gates G1–G7 failed.

Your exponential member (μ_K0 = 0.5 Mpc⁻¹, β = 10³) has μ_K(z = 3) ≈ 0.5 Mpc⁻¹. That is about 1,000 times below the
growth line. Your own table shows the consequence: k_J(z = 3) ≈ 0.8 / 0.66 Mpc⁻¹, a forest fail. Clearing W1 by 4 × 10³
does not touch this gate.

Your escape, Q0 ≪ a0/c², needs a check before it can count. In your reduced Hessian the sound speed carries Q0:
c_s² = (2 + K_B·y)·Q0² / (K_B·μ_K²). So the Jeans scale is no longer a·M alone, and GC-T's mapping has to be redone in
those variables. Its logic still looks like it carries over:
- c_s² depends only on the local state (Q and y), and in galaxies K_B·y changes it by only a few per cent at K_B = 0.05;
- so whatever lets the cold part clump on forest scales at ρ_K(z ≈ 4.3) also lets it clump in galaxies at the same
  density;
- that adds a cold halo under SPARC.

This is the open point of section 1, stated as a question, not a result. To answer it: show a Q0 and μ_K(ρ) that clear
the forest at z 2–4.6 and still leave the dust uncaptured at turnaround densities.

## 2. The Solar System: unscreened AeST is already excluded on the record

- C10 (`STANDING.md`, PPN item 5; `closure_2026/fried_chicken_final/`): the AeST embedding gives
  α₁ = −2(K_B + 2), which cannot be tuned away, and α₂ is orders of magnitude over its bound.
- AX1 (commit 9c11102bf3): every unscreened action class, AeST included, fails Cassini's quadrupole Q2 by 1.69–5.18×
  Hees.

Your table marks the Solar System CONDITIONAL on a high-y transition in J(Y). On the record that counts as a fail until
the transition is built and passes Q2 and α₁, α₂. Your energy-flux channel opens because A is an independent unit vector,
no longer tied to ∇φ. That same independent vector is the one C10 found gives α₁ = −2(K_B + 2). Show that the Q2 and
preferred-frame bounds survive in the same construction that opens the flux.

## 3. KiDS: sourcing the law from baryons alone gives back the uncut law, which row 12 rejects

- RGK1 (`closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/`): both galaxy types sit 4 and 7 s_tot BELOW the law's own
  outer-field level.
- Under the adopted layout the early types sit 4.9 s_tot ABOVE it; the target ratio is 0.487 ± 0.071.
- RKB1 and K3B1 (today) leave row 12's words unchanged.
- Your Hernquist proxy gives g/g_bare ≈ 1.00–1.36 out to 1 Mpc at μ_K0 = 0.10, or sign-reversing oscillations at
  0.4–3 Mpc for μ_K0 ≥ 0.30. The first overshoots, and the second has no counterpart in the stacks.

Removing the conserved charge answers ROF1's shortfall (the share runs out by about 580 kpc) by returning to the uncut
law. The data sit between the two, which is why rule 6 exists. So meeting JCL1 §9 condition 1 this way swaps the delivery
problem for the KiDS overshoot. It does not remove it.

## 4. What holds up and is worth keeping

- The Hessian taken after eliminating Φ and Ψ (pre-send check 1 is met): K_UV = diag(2(2 − K_B)K″, 4K_B/(2 − K_B)) and
  det K = 8·K_B·K″. Keeping the gyroscopic matrix was right: it is the same order in the UV. c_s,2² = (2 + K_B·y)/(K_B·K″).
- Ψ = Φ in the static limit, with the simple-μ interpolation g²/(a0 + g) = g_N from algebraic elimination of q_i.
- The flux result: once A is no longer parallel to ∇φ, T_0i^(K) = 2M_P²(2 − K_B)K′(Q)∇_iφ is nonzero. That is a genuine
  answer to OUT1's "no outlet" for this carrier class. The cost is section 2.
- The BBN algebra: the quadratic stiff branch gives μ_K ≥ 8.2e6–1.1e7 Mpc⁻¹ for z_BBN 3–4 × 10⁸, which brackets the
  record's W1 (8.89e6). The exponential branch has w → 1/ln u instead of 1. Both are correct as algebra.

## 5. Where this points

Read together, KR1, AX1 and RGK1 describe the real target. A cold sector has to:
1. be stiff (a large mass, or a large Jeans k) at forest densities, z 2–4.6;
2. be uncaptured at galaxy turnaround densities, which overlap the same range;
3. leave the Solar System screened (Q2, α₁, α₂);
4. fall between the uncut law and the share-limited layout on KiDS early types, 0.487 ± 0.071.

Conditions 1 and 2 conflict for any sector whose stiffness depends only on local density (GC-T). So a closure needs the
stiffness to depend on something that differs between the cosmic background at z ≈ 4 and a turnaround shell at the same
density. Examples are the local acceleration y, the shear or vorticity, or the flow history. FA1 already killed tidal
isotropy, vorticity and the cubic galileon as dust selectors, and KR1 shows density alone fails.

Answer in the round-4 form, and check the four conditions above before sending. Mark ΛCDM-processed inputs and literature
not read in full as PROVISIONAL.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
