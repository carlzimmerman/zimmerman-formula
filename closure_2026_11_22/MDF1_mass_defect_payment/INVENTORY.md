# MDF1 inventory: what the record says about paying the switch, breaking the charge, and covariant consistency

2026-11-22 (written 2026-11-23 ~02:40 UTC). Scratch lane, untracked (commit freeze until Gaia DR4). Read-only survey
written before FROZEN_CRITERIA.md and before any script or number of this lane. No number here is new. Cold dark energy
is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never
pooled. Paths are relative to the repo root. kappa = 1/2 FITTED; not theory closed. Adopts nothing.

## A. The switch's unpaid energy and momentum

| id | what it found | where |
|---|---|---|
| ACT2 (O) | count switch at fixed (phi, N) does work W_sw = +3.3 to +10.2 M_b v_f^2 per galaxy (L1 NFW supply, L2 law profile), = 0.92-1.02 of the held field energy E_W; N conserved identically (Noether, shift symmetry); skin of width 1/mu_out = 0.11 pc where the unswitched dust absorbs the polarization flux | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:13, :59-61, :84 |
| STP1 step theorem | at an explicit count step every field's canonical data are continuous; no coupled field takes a share; step cost Delta E = N^2 c + d, costless iff c = d = 0 (Lean S1) | closure_2026_11_22/STP1_stopping_term/RESULT.md:26-38, STP1.lean |
| STP1 T4(b) | momentum part of the front: Pi = Delta L(R_k)/(N g R_k) = 0.490-0.497, computed as wstar(s_k) x_k/(Q'(y+s)) (stp1_numbers.py:76-77); "not small, and no term here carries it" | STP1 RESULT.md:20, :46-47 |
| STP1 runs | switch work with moving arrival +10.6 to +26 M_b v_f^2 per galaxy | STP1 RESULT.md:91 |
| DEX1 (ii-b) | an equation-level exchange with a rolling DE scalar pays the ENERGY only; the momentum part -(dL/dn) grad n is spacelike for a sub-luminal front, an exchange along d phi cannot pay it; size not computed | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:27-28, :122-123 |
| DEX1 (ii-a) | a pure vacuum payer pins its depletion and pushes on the held field with 0.38-0.96 of its weight | DEX1 RESULT.md:61-67 |
| DSW1 | NO-GO for a switch carried by an order parameter in a conservative local action (NG-P parity, NG-E Eulerian critical bubble, NG-L label counter needs an outlet) | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:13-45 |
| RAD1 Part 0 | static is forever under Lipschitz dynamics; hot arrival pays the switch in total (KE_iso/E_W 1.69-1.86 without the tail); a sink is needed | closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:47-60 |

None of these lanes lets the charge's REST energy pay. All are Newtonian-order bookkeeping in which N c^2 is conserved
separately from kinetic and field energy.

## B. Breaking the clock's shift symmetry / the Noether charge

| id | what it is | verdict | where |
|---|---|---|---|
| MBS1 D1 | create charge past the fold (late conversion; DE -> new mass) to SUPPLY the halo, O(1) new charge | CLOSED (SS1-SS4, CBK1) | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:88 |
| CBK1 / R4.1 | DE -> new halo mass | EXCLUDED BY DESI (15.2 / 12.6 / 14.6 sigma; 5 sigma near Omega_conv ~ 0.03) | MBS1 REQUIREMENTS.md:81 |
| R7 / H12 | "a non-variational completion must not create energy" (CPF1 FROZEN_CRITERIA.md:33) | requirement | MBS1 REQUIREMENTS.md:105-110 |
| R541A | -alpha rho_b f(Q), beta (Q - 1) T: clock coupled to matter | EXCLUDED (MICROSCOPE, Cassini) | closure_2026_11_10/R541A_clock_matter_coupling/RESULT.md |
| R541B | V(tau) on the clock: charge source dC/dt = -N a^3 V'; "a decaying vacuum dumped into the clock's dust"; energy conserved on shell | TRADES (not excluded) | closure_2026_11_10/R541B_early_symmetry_breaking/RESULT.md:1-34 |
| R541B GB5 | late safety line: \|Delta C / C\| <= 1 % after z 3000 | line | R541B RESULT.md:50 |
| R541C/D/E | Gauss-Bonnet, baryon current, B - L current as sources of the cosmic amount | EXCLUDED | closure_2026_11_10/R541C..E/RESULT.md |
| X54 = A.C26 | smooth background exchange Q = xi H rho_c at all epochs | EXCLUDED BEYOND xi in [-0.0035, +0.0011] | rebuild_2026_10_22/X54_cold_de_exchange/README.md |
| CQ4 | unimodular tie of a0 to the HT multiplier Lambda; it breaks the UNIMODULAR shift symmetry Lambda -> Lambda + delta (a vacuum-energy symmetry, not the clock's tau -> tau + c) | TIE BY HAND (C1 FAIL) | cq_lanes_2026_11_04/CQ4_unimodular_tie/README.md:1-40 |
| X14 C9 | adhesion / vanishing viscosity completion of the caustic | FAIL (non-variational; merging creates energy) | rebuild_2026_10_22/X14_caustic_completion/README.md:26 |

## C. Covariant consistency precedent (the record's own gate)

| id | what | lines | where |
|---|---|---|---|
| BI1 B0 | a switched coupling must keep nabla_mu T^{mu nu}_total = 0. Carrier (ii) (f in the active mass only) FAILS: momentum non-conservation; galaxies self-propel ~0.63 Mpc in 10 Gyr at a 10 % dipole; Bianchi violation 5-47 % of g | B0(ii) FAIL if any non-vanishing violation term >= 1e-3 of rho g at 0.1-1 Mpc, or if a_cm over 10 Gyr displaces a galaxy from its component by > 0.1 Mpc at epsilon = 0.1 | closure_2026_11_09/BI1_switched_coupling_consistency/FROZEN_CRITERIA.md:14-45; RESULT.md:29-31, :157-200 |

## D. Where the record uses N conservation (the lines an O(v^2/c^2) violation would have to reach)

| use | tightest line | where |
|---|---|---|
| the cosmic 5.41 per baryon (CMB acoustic peaks) and late charge | \|Delta C/C\| <= 1 % after z 3000 (R541B GB5) | R541B RESULT.md:50 |
| supply budgets (MBS1 T*, RTN1, CLA2, CPF1, RRG1) | D_k inside 0.10 dex ([0.794, 1.26]) | MBS1 RESULT.md:127-128; RTN1, CLA2 RESULT.md |
| cluster sums (rule 5 hot branch) | RB1: X-COP at 0.96-1.06 of a full share; the edge turns on ~10 % in the hydrostatic mass | closure_2026_11_09/RB1_form_b_hot_systems/RESULT.md:34-49 |
| background exchange | xi in [-0.0035, +0.0011] (X54); CBK1 5 sigma near Omega_conv ~ 0.03 | X54 README; MBS1 REQUIREMENTS.md:81-83 |
| the counted-once halo | 59.5 M_b per galaxy (PD1) | closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md:19-20 |

## E. Lensing lines (for M5)

| line | value | where |
|---|---|---|
| row 7.1 | phi = psi in the static limit: the Psi equation has no source at O(GM) | closure_2026_11_06/EQUATIONS_IN_ORDER.md:108 |
| H9 | isolated late types at the law's level within 0.05 dex at 100-300 kpc | MBS1 REQUIREMENTS.md:107 |
| record readings | pooled isolated lenses 1.34 / 1.39 of the law (PD1/ONE1); SHP1 1.40 / 1.28; KiDS amplitude gaps 1.7-3.9 widths | THEORY_ASSEMBLED_2026-11-10.md section 2 |

## F. What this inventory leaves untried (checked before proposing)

- No lane pays the switch from the switching charge's own rest energy (a mass defect), so that total T^{mu nu}
  (rest energy included) is conserved and N is broken only at O(v^2/c^2).
- No lane writes the switch's energy and momentum non-conservation as one four-vector (the gate gradient), and asks
  whether any rest-mass change (a timelike four-vector) can cancel it.
- No lane derives the gate's force at the held region's edge from the skin solution (STP1 sized Delta L with W*; the
  skin derivation is not on the record), or notes that it is present when the front is static.
- No lane sizes the recoil a momentum-conserving completion would put on the switching charge.

A class here that falls into a line above is graded ALREADY CLOSED with that line.
