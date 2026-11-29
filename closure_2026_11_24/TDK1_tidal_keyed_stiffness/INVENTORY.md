# TDK1 INVENTORY: what the record already says about a tidal (Weyl) key (read before the criteria, 2026-11-24)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Scratch lane, untracked; nothing committed. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Prior Weyl / tidal attempts (grep "Weyl", "tidal" over the named folders)

| where | what it did with a tidal / Weyl quantity | job | outcome |
|---|---|---|---|
| closure_2026_11_07/FA2_local_action_search/IDEAS.md:98 (C6) | "The Weyl / tidal variant (E_ij E^ij relative to (G rho_DE)^2) is an enclosed-density key (QX5) and FA1 I1 / KT28-KT32 killed its shape form" | a switch on the LAW's amplitude (hot/cold step, T4) | killed on paper, for the law-amplitude job |
| FA2 IDEAS.md:24 | "Shape-only keys are dead (FA1 I1 tidal isotropy, KT28-KT32 tidal rules)" | law amplitude | closed |
| closure_2026_11_06/OQ1_one_quantity_both_walls FROZEN_CRITERIA.md:19 | q_t = sqrt(E_ij E^ij)/(4 pi G rho_DE), "reported only (not graded for a label)" | law amplitude + web | not graded |
| astra_goal_2026_11_03/P2/AZ1_newtonian_tidal | a Newtonian tidal estimator of the point mass | the law's a0 filter (Solar System) | FAIL on the both-footing requirement (alt Q2 margin -0.057) |
| closure_2026_11_07/HOLD_KERNEL_REREAD, CMB2, CMB3 | "Weyl potential" = (Phi+Psi)/2 as a CMB/lensing source | CMB | not a key |

No lane has graded a Weyl / tidal invariant as the key of the STIFFNESS mu_K (wall W1: stiff early, law-on in galaxies).
So the key is NOT literally closed for this job. Two record facts bear on it directly:

- In spherical symmetry the traceless tidal tensor of the total field is (g' - g/r)(n n - 1/3) with
  g' - g/r = 4 pi G (rho - rho_bar_enc) (to be checked by sympy in this lane). So the Weyl key is a key on the
  enclosed-minus-local total density. FA2 C6 says the same. Density keys are closed for the stiffness job in the forms
  graded: the sector's own density (A.R33, A.C15-A.C22), rho_b (SLR2b K4: FAILS AT H6), delta_b (SLR2b K3: FAILS AT
  H7 / H9). Enclosed density was closed for the law-amplitude job (QX5). None of them vanishes on FRW; E_ij does. That
  is the one new feature, and the lane grades it.
- HRE1 E1 (c) (closure_2026_11_22/HRE1_held_region_edge/RESULT.md): in a static region the held P is slaved to the local
  total field, K P = a0 g/(a0 + |g|), and **mu_K does not appear**; E3 says the edge theorem holds "for any mu_K
  profile, thin or thick, keyed on anything". So for T4 the edge statement is already proved for every mu_K key. This
  lane re-derives it for the Weyl profile and computes the required charge.

## 2. Numbers carried (not recomputed unless stated)

- W1 lines (SLR1 REQUIREMENTS.md): mu_K >= 198 per Mpc (cold by z 3400); >= 8.89e6 per Mpc (BBN); KiDS host-free <= 1.00
  / 0.765; SPARC <= 7.08 / 5.62; Saturn <= 6.22e3; CP02 ~450 per Mpc. H7 forest: dust-like to lambda_hm <= 0.42 Mpc/h at
  z 2-3. H10 Saturn 7.0e-15 m/s^2. GW170817 |c_T - 1| <~ 1e-15.
- v3s static limit (EQUATIONS_IN_ORDER 2.5): div[mu grad psi] + mu_K^2 psi = 4 pi G rho_b. Record normalisation (NDT1
  ndt1_numbers.py:26,80): K = 4 pi, Q - 1 = 4 pi G N / (mu_K^2 c^2), L_K = p_K = N c^2 (Q-1)/2. rho_DE = 4 a0^2/(G c^2)
  at kappa = 1/2 (EQUATIONS 3.2).
- RRG1 (closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json, read-only): R_k, x_k, x_ta, X_s = 59.49 / 59.50
  (the fair-share supply per kept baryon), demand C_law(R_k), CLA2-type supply C_R(<R_k). The law to turnaround
  Xlaw(x_ta) = 84-255 M_b over the cells (the "84-255" of the brief).
- QX15 (closure_2026_11_06/QX15_cmb_primary_likelihood/qx15.json, read-only): the record's CMB fit per footing
  (omega_b, omega_d, ln As, n_s, h). Used for the background and the primordial amplitude.
- NDT1: gravity sees the total charge N = mu_K^2 h / K + div P; counted once forced. DEC1: D-a (law beside dust) FAILS
  SHP1 R1 (0.263 / 0.310 dex vs 0.10). MBS1 D6: offset, theta, acceleration, density, Pi, time, depth, host keys closed;
  MBS1 (iii): a switch without a conversion term disperses the charge (CPF1 (b2)).
- SLR2b W2 statement: "A coefficient F changes how cold the charge is and where it stands. It does not change the 5.41
  per baryon in a host's Lagrangian region or the 1.06 the flow delivers."

## 3. What I expect before any script (disclosed; not blind)

The threshold (4 pi G rho_DE)^2 is today's dark-energy scale. Linear perturbations carry E ~ 4 pi G rho_bar delta, and
rho_bar / rho_DE grows as (1+z)^3-(1+z)^4. So I expect q >> 1 everywhere early (law-on at recombination and BBN), the
opposite of W1. Estimates are in FROZEN_CRITERIA.md section 6.
