# Standing mass when all enclosed baryons gravitate

In the native XJ1 galaxy model the baryons inside a physical radius r have mass B(r), the sum of a compact component and a positive diffuse component. Let C be the enclosed cold mass, S the entire turnaround cold budget and A(r) = a₀r²/G. Assume spherical Newtonian gravity and the adopted signed polarization force U(P) = KP/(1−K|P|/a₀), K = 4πG. A regular fully polarized field has 4πr²P = C. In the algebraic limit with zero gradient stiffness the standing equation is

    U(P) = G(B+C)/r²,       C² + BC = BA.
    C₀(B,r) = [√(B²+4BA)−B]/2.

There is exactly one positive solution, with C₀<A. It increases with B and r when B is positive and nondecreasing. A charge shell held at C feels outward acceleration U(C/(4πr²))−G(B+C)/r². Its sign on the physical branch is the sign of C²−B(r)[A(r)−C]. The radial derivative of this expression at equilibrium is −B′(A−C)−BA′<0. Thus a small displacement at fixed enclosed charge and fixed baryon profile has a restoring force. This is radial shell stability within its ordered, purely polarized reduction. Cosmological capture requires an evolution and an energy budget. [Independent shell equation and assembly calculation](evolution/RESULT.md#what-work-baryonic-assembly-can-do)

## The cost at the third caustic

Evaluating the positive root with all the baryons and the existing third radius R₃ changes the mass the adopted rule would place there. Charge conservation would set the exterior multiplier to (S−C₀)/(S−C_ref(R₃)). A negative multiplier means every positive reference shell outside the edge would contribute negative cold mass. The calculation uses all the eligible native slow-galaxy cells and verifies the mass identity directly. Each range gives the percentage increase in enclosed cold mass over the compact-source prescription. [Native source](../../closure_2026_11_10/FZS1_forest_settled_radius/fzs1_hm.py#L54) · [Calculation](orbital_edges.py) · [Numerical table](orbit_run/results.json) · [Execution manifest](orbit_run/manifest.json)

| Redshift | Canonical increase | Canonical over budget | Alternate increase | Alternate over budget |
|---|---:|---:|---:|---:|
| 0 | 63.54–93.10% | 49 / 191 | 63.19–93.29% | 59 / 196 |
| 2.2 | 27.51–38.35% | 0 / 151 | 26.72–38.69% | 0 / 161 |
| 3 | 17.67–25.12% | 0 / 129 | 17.88–25.43% | 0 / 139 |
| 4.4 | 6.70–12.75% | 0 / 98 | 6.90–12.94% | 0 / 108 |

The maximum fraction of the entire cold budget needed at the edge today is 1.576 canonical and 1.735 alternate. The limiting radius r_c at which C₀ first exhausts S lies between 0.705 and 0.993 R₃ for the over-budget canonical rows and between 0.655 and 0.994 R₃ for the alternate rows. A model using a different edge or a different supply would need its own formation calculation and observable scores.

## Can positive stiffness save the fixed radius and total budget?

Allow the cold profile to vary freely. Assume a regular centre, nonnegative enclosed dust with nonnegative local dust D, nonnegative total cold density ρ = Π+D, and 0 ≤ C(r) ≤ S. Require the cold clock to stand on the annulus from r_c up to R = R₃ on its inner side. The native baryons still source gravity. These hypotheses allow arbitrary positive dust fractions, a finite stiffness and either sign of radial polarization. With Γ = 2πG L⋆² and H = F′(Π), radial E2 gives ΓH′ = U(P)−G(B+C)/r². Regularity and Gauss's law give 4πr²P ≤ C. Since the constitutive map and C²/(A−C) are increasing and S<A on this annulus,

    ΓH′ ≤ −Δ(r),       Δ(r) = G [B(r)−S²/(A(r)−S)]/r².

The numerator is positive for r>r_c, since B(r_c)[A(r_c)−S] = S² and B and A increase there. The blend has H≥0 and H=Π whenever H>b, where b is the adopted transition density. Integration from r to R bounds H(r) below by ∫ᵣᴿ Δ(u)du/Γ. Thus even a small deficit in acceleration requires positive cold density over a finite volume.

**Elementary bound.** Put m=(r_c+R)/2. On [m,R], Δ is at least G[B(m)−S²/(A(m)−S)]/R². Multiply that by (R−m)/Γ to obtain a lower bound H_min throughout [r_c,m]. If H_min>b then ρ≥Π≥H_min there. The mass of this inner half alone must exceed S in 41 of 49 canonical and 52 of 59 alternate over-budget cells.

**Integrated bound.** Throughout the annulus, ρ≥H−b. For H>b this follows from Π=H and D≥0. For H≤b it follows from ρ≥0. Integrating over the volume and exchanging the order of the two radial integrals gives

    C(R)−C(r_c) ≥ [4π/(3Γ)] ∫ᵣ꜀ᴿ (u³−r_c³) Δ(u) du − (4πb/3)(R³−r_c³).

On the same redshift-zero grid this lower bound alone exceeds S in **44 of 49 canonical** and **54 of 59 alternate** over-budget cells. The weakest of these exclusions require 1.198 and 1.461 times the entire cold budget in that annulus. The five remaining cases per calibration are unresolved by this inequality. Independent nested integration of the original force difference on 2,049 radial points recovered both counts, with a maximum difference of 1.38 × 10⁻⁷ relative to the larger of one and the quoted budget ratio. Finite stiffness therefore fails to rescue even a freely chosen standing interior at the adopted radius and mass budget in the excluded cases. [Code](budget_bound.py) · [Per-cell bounds](budget_run/results.json) · [Execution manifest](budget_run/manifest.json)

For a local existence test with prescribed masses on a shorter annulus see the [six finite-stiffness solutions](stiff/RESULT.md). For the distinct question of the *exact adopted compact-source interior*, the [direct force test](evolution/RESULT.md) and the [signed-dust analytic identity](evolution/SIGNED_DUST.md) apply. All three tests use the native halo-model baryons. The isolated lens projection explicitly uses a central point baryon plus the cold profile. [Projection code](../../closure_2026_11_10/SRH1_settled_radius_history/srh1_lens.py#L78)
