# KSC1 inventory: what the record already says about strong coupling (read before any computation of this lane)

Criteria `FROZEN_CRITERIA.md` (f97fb9869e). Quotes are short; path:line as read on 2026-12-04. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Summary

No file computes a strong-coupling scale for v3s's khronon scalar (the P covector with the switched / Pi^6 stiffness).
The record has: (i) one scale for a different member of the family (C5's A33 k^4 mode, W's cubic only); (ii) words
"strongly coupled" for other actions (AEK1, HZN2, L3K1) and for the beta = lambda = 0 khronon literature (ARA1 look-up,
ARA3 red team); (iii) two places that name v3s's question and leave it open (H2N3 N4, the owner's G8 decision); (iv)
one lane that names the scale as not computed (WV1). TCN1 Q4 covers v3s's khronon + K(Q) sector on FRW at linear order
only and finds no vanishing kinetic coefficient there, but explicitly not v3s's P covector or gamma_L term.

## Item by item

| file:line | what it states (short quote) | bearing on v3s |
|---|---|---|
| `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md:63-64` | "whether a vanishing sound speed far from the source is a strong-coupling problem (outside H2's wording)" | the question of this lane, open |
| `closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md:108-111` (N4) | "Whether a vanishing sound speed signals strong coupling ... is a different health question that H2's wording does not grade" | names it, does not compute |
| same, `:19-21` (L1) | "the gradient coefficient rho_tau gamma_L Theta tends to 0 at large radius" | the fact behind (a) |
| same, `:211-213` | "The coefficient falls as R^-10 (rho ~ R^-2, Theta ~ R^-8)" | slopes; this lane reproduces rho -2.00, Theta -8.00 |
| `closure_2026_12_04/H2N2_h2_step2_analytic_bound/DERIVATION.md:12` | the L2 with "+ mu_K^2 dXi1^2/2K" | quadratic action used here (KA3 reproduces it) |
| same, `:104-105` | "Minkowski (B1): Theta = 0 and M = 1, so V = 0 identically" | B1 line of this lane |
| `rebuild_2026_10_22/V3X_v3s_close_undecided/FROZEN_CRITERIA.md:92-93` | "L = -\|grad phi\|^2/2K - rho_b phi + P.grad Xi - W(K\|P\|) ... Xi = phi - d_t sigma + \|grad sigma\|^2/2" | the PN Lagrangian; its \|grad sigma\|^2/2 is the source of the cubic vertex V1 |
| `rebuild_2026_10_22/V3X_v3s_close_undecided/README.md:137` | "In the hedgehog region c_s^2 = gamma_L rho_tau = \|Phi_N\| exactly. That gives 33 km/s at 0.8 AU" | cross-check: this lane gets 29.8 km/s at 1 AU = sqrt(G Msun / 1 AU) |
| `closure_2026_12_03/FBR1_form_b_rows_at_p9/G8B_H2_AT_P9.md:23-24, 37-41` | L2 at P9; "omega^2 -> -rho_0 K for k below about mu_K" | the P9 Jeans branch; not a strong-coupling statement |
| `covariant_push_2026_10_22/C5_health/README.md:85-89` | "Strong coupling (W's cubic only): p_sc = ... 7.5e-112 eV (IR regime) ... At gamma_L -> 0 the coupling diverges: the stiffness is what makes the theory perturbative" | a scale for A33's k^4 mode (beta > 0, eta), not v3s (beta = eta = 0) |
| same, `:128` | "The strong-coupling estimate uses W's cubic only. Gravity and clock vertices are not included." | the clock vertex (V1 here) was never computed |
| `closure_2026_11_06/SV2_causality/README.md:74-75` | "c_k^2 = (beta + lambda) c^2/alpha ... At alpha = 0 the large-k speed is infinite" | added khronometric terms; v3s has alpha = beta = lambda = 0 as explicit terms |
| same, `:79-83` | "\|alpha - 2 beta\| <= 2.5e-5 ... On the alpha = 2 beta line, alpha <= 2.8e-15" | windows for ADDED terms (literature, provisional); no strong-coupling scale |
| `closure_2026_12_03/ARA1_arm_a_relativistic_inventory/lookups/lit_L2_aest_khronon_aether.md:25` | "GSS18 ... M_SC ≈ √α M_Æ c_S^{3/2}, so both vanish at β = γ = 0"; "BB15: strong coupling at low acceleration" | literature (PROVISIONAL web reads by ARA1) for Blanchet-Marsat khronon MOND, not v3s |
| same, `:27` | BS24: "The naive strong-coupling scale is about meV, which the authors expect to change" | literature, relativistic khronon of Blanchet-Skordis |
| same, `:57` | "the strong-coupling scale M_SC ≈ √α M_Æ c_S^{3/2}, which goes to 0 with c_S (substitution)" | the c_S^{3/2} scaling; this lane's vertex gives l_sc^-2 proportional to (rho v)^(1/2), same structure |
| `closure_2026_12_03/ARA3_action_search_all_gates/redteam/REFEREE_ARA2.md:94-98` | "At beta = lambda = 0 ... the strong-coupling scale goes to zero ... the 1PN expansion at low acceleration is strongly coupled (BB15)" | about ARA2's bare action, cited by v3s's family; flags the same Xi structure |
| `closure_2026_12_03/ARA3_action_search_all_gates/redteam/LOCK_ESCAPES.md:84` | "at beta = lambda = 0 strongly coupled (BB15; GSS18 M_SC ~ c_S^3/2 -> 0)" | escape E4 (khronon non-stationary response), not v3s's scale |
| `closure_2026_11_28/AEK1_aether_kinetic_law_frame/RESULT.md:66-69, 169` | "That is exactly 2 at a = 0, the pole of K_0: strong coupling on FRW"; "With gamma_L on ... C_law(k) = C_law / (1 + (Lstar k)^2 ...)" | the aether frame of the law: the alpha-type coefficient sits at the GR pole; gamma_L regularises it at k L* > 1 |
| `closure_2026_12_01/TCN1_theta_coupled_khronon_nogo/RESULT.md:134, 142, 148` | "v3s's -2J(Y) has the a^2 coefficient 2 at Y -> 0"; "No kinetic coefficient vanishes"; "Not covered here: v3s's P covector and the switched gamma_L term" | v3s's khronon + K(Q) sector on FRW, linear: no vanishing kinetic term; P sector not covered |
| `closure_2026_11_30/HZN2_covariant_eg_perturbations/RESULT.md:12` | "Q3 at chi_b = 0 ... STRONGLY COUPLED" | a different action (covariant emergent gravity), not v3s |
| `closure_2026_12_01/L3K1_l3_norm_khronon/RESULT.md:5, 164` | "The bare term is strongly coupled on FRW" | a different (L3-norm) khronon term, not v3s |
| `closure_2026_11_10/WV1_wave_dust_split_charge/FROZEN_CRITERIA.md:68` | "for V1 the strong-coupling scale is not computed and is not graded" | named, not computed (a different construction) |
| `closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:92` | "At fixed charge c_s^2 = K N / mu^2: degenerate (strongly coupled) as mu_in -> 0" | a K(Q) stream; the same 1/mu^2 stiffness that sets v3s's P9 phase speed here |
| `closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/even_frame/vacuum_modes/RESULT.md:69` | "AEK1 established the C=2 pole for the unmodified zero-acceleration response" | restates AEK1 |
| `closure_2026_12_03/ARA1_arm_a_relativistic_inventory/INVENTORY.md:556, 597` | "the low-acceleration 1PN dynamics is strongly coupled"; "The naive strong-coupling scale is about meV" | literature rows, as above |

## What this lane adds that is not on this list

An explicit cubic vertex of v3s's own PN action (V1, from the \|grad sigma\|^2/2 in Xi; V2, from the Pi^6 stiffness;
W's cubic), its canonical normalisation with the record's own quadratic operator V(k), and the resulting length
l_sc on B2-B5 at mu_K = 0 and P9, both footings, plus the far-region behaviour and the B1 statement.
