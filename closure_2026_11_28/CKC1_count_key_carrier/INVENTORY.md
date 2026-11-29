# CKC1 inventory: what the record already has on the count-key door (H10)

2026-11-28 (EST; 2026-11-29 UTC). Scratch lane, untracked. Read-only survey, written before FROZEN_CRITERIA.md and
before any script or number of this lane. No number here is new. Cold dark energy is a gravitating field component,
never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not
theory closed. Paths relative to the repo root. c06..c24 = closure_2026_11_06..closure_2026_11_24.
Folders not opened (sealed): dr4_push_2026_11_05, closure_2026_11_25, the other folders of closure_2026_11_28.

## 0. The door

- c24/NOGO1_counted_once_halo_no_go/THEOREM.md:147-150: H10, "the count key (stream crossings) is the only open key
  ... Carried by an order parameter alone it is a NO-GO (DSW1) ... OPEN for a count key carried otherwise; nothing on
  the record constructs one."
- c21/MBS1_what_the_mechanism_must_be/RESULT.md:61 (R1: stiff >= 198 per Mpc by z 3400, >= 8.89e6 at BBN; soft
  <= 1.00 / 0.765 KiDS; gap x8.9e6 / x1.2e7); :98-109 (C*, S1-S4); :86 (route B: the dust -> held move is CLOSED
  alone, REQUIRED with the switch).
- c21/MBS1/REQUIREMENTS.md:51 (R1.7: mu_K(n) passes H12 for mu_in > 0; c_s^2 = K N / mu^2 at fixed charge); :118
  (closed list includes "listed nonlocal and memory kernels (FA3)").

## 1. What DSW1 assumed (c22/DSW1_dynamical_switch)

| theorem | exact assumption | file:line |
|---|---|---|
| NG-P (parity) | the count is to be read from the element's PRESENT local data (position, velocity, J, label derivatives); harmonic core makes the flow 2 pi periodic while J changes sign twice | RESULT.md:26-30 |
| NG-E (Eulerian memory) | E1 local autonomous action; E2 memory is a FIELD ON SPACE sigma(x, t) with a thin wall of tension S >= 0; E3 held phase costs energy at fixed charge (w_sw > 0, falling outward); E4 the exterior tilt does not fall faster than w_sw (single first-infall stream outside) | RESULT.md:32-52 |
| NG-L (label memory) | a per-element counter that is CONSERVATIVE (energy of the counter conserved after a kick: fidelity 0/400); a universal latent heat cannot match psi_A (misses by >= 1.25-1.49 v_f^2) | RESULT.md:54-61 |
| open routes left | drop E2 and keep per-element memory with an escaping channel taking >= ~1.3 v_f^2 per unit charge; or drop E4 (persistent multi-stream exterior) | RESULT.md:63-70 |
| class grades | C1L label counter DOES NOT COUNT, NEEDS A SINK; C2 Lagrangian labels mu_K(J), mu_K(det dX), mu_K(sign J) ALREADY CLOSED (own density R33; parity); C3 stream-number functional UNHEALTHY; C4 rate-independent dissipation (hysteresis potential) NOT CONSERVATIVE | RESULT.md:14-19; FROZEN_CRITERIA.md:26-33 |
| scope | Newtonian, spherical, point-mass baryons; covariant form not derived; thin wall only | RESULT.md:88-93 |

## 2. Class (a): entropy / shock heat as the carrier

| id | what | file:line | verdict on the record |
|---|---|---|---|
| SE1 arm (a) | entropy-keyed stiffness in an ACTION, F = (mu_K^2/2K) g(s)(Q-1)^2, with a Lagrange-multiplier advection of s | c06/SE1_shock_entropy_sector/RESULT.md:11-17, :25 | FAIL (as an AMOUNT key across classes; discs need alpha <= 2/3, X-COP 5/3) |
| SE1 Theorem K | static sectors with F_s s' != 0 have secularly growing T_tx: static sectors are isentropic per region | c06/SE1/RESULT.md:34, :141 | certified (sympy + Lean `secular`) |
| EN1 | shock-entropy field setting the cold fraction by K | c06/EN1_shock_entropy_field/RESULT.md:8-21 | FAIL; within a host K rises outward while the need falls outward (keys outer shells first) |
| QX13 | gamma 5/3 virial-shocked sector as the halo itself | cited by c22/SHK1/INVENTORY.md:19 | FAIL (clusters under) |
| VSH1 | law-on clock with gamma 5/3 pressure and viscosity: SETTLES BY SHOCK, holds 1.4 M_b | c10/VSH1_viscous_shock_settling/RESULT.md:1-17 | amount short; never switches |
| SLR2a K1(c) | dissipative completion of the single-valued clock | CPF1 INVENTORY.md:14 (A4) | FAILS AT H11 (a single-valued clock cannot carry two crossing halos), W2 |
| SHK1 | the ENTROPY-LATCHED switch: zone keyed once K_i = (gamma-1) e rho^(-2/3) >= k_th (irreversible), switch paid from the element's own heat, S2 by rule | c22/SHK1_shock_heat_pays_switch/FROZEN_CRITERIA.md:68-73; RESULT.md:29-31, :93-100 | heat pays ~half (checkerboard), pressure carries 0.70-0.74 of the held weight against the T2 line 0.132 (= 10^0.054 - 1, FROZEN_CRITERIA.md:130); layout 0.08-0.26 dex off; SETTLES OFF THE LAYOUT / HEAT SHORT |
| SHK2 | SHK1 + cooling | c22/SHK2_shock_plus_cooling/RESULT.md:27-49 | OVER-CONCENTRATES; cooling starves the payment (heat kept 0.3-2 % of cost at c_psi 1) |
| SHK3 | heat-free held phase | c22/SHK3_heat_free_held_phase/RESULT.md:25-43 | NOT EVALUABLE: held zones crushed 100-300x by hot neighbours, zone inversion at t/t0 0.012-0.022 |
| SHK4 | held phase out of pressure contact | c22/SHK4_interpenetrating_phases/RESULT.md:25-42 | NOT EVALUABLE: held shells fall to the solvability edge |
| PH1 / QX28 | two-phase / superfluid (condensed + normal) cold energy with phase criteria | DSW1 INVENTORY.md:43-44 | NO-GO / FAILS G3-G6, G8 (equilibrium phase criteria; no memory) |

What these cover: SHK1-4 grade the entropy key as a RULE inside a Newtonian 1D-spherical fluid code with S2 imposed by
rule; SE1 writes s in an action but as an amount key. Not on the record: (i) the first-law statement that the
switch's cost at fixed dust charge is a state function of the end stiffnesses, whatever the carrier and whatever the
shape of mu_K(s); (ii) an EOS-free Rankine-Hugoniot bound linking the heat's pressure to the shock's compression;
(iii) the logical relation between "shocked" and "crossed" in a single-valued medium.

## 3. Class (b): geometric / label carriers

| id | what | file:line | verdict |
|---|---|---|---|
| CSK1 | the count key KC(k) as a layout | c21/CSK1_caustic_count_key/RESULT.md:49-50 | H12 NOT SCREENABLE: "a passage count needs a multi-stream description. The clock is single-valued and breaks at the fold" |
| CSK1 k = 1 | the fold itself as the key | CSK1 RESULT.md:38 | f = 1.0000: FAILS H7 (1.0 vs 0.722) |
| CSK1 minihalos | "Inside a collapsed minihalo the law is on once its shells have crossed. That is not gated." | CSK1 RESULT.md:42-43 | noted, not graded |
| CPF1 (b2) | count-switched stiffness alone | c21/CPF1_clock_past_the_fold/RESULT.md:19, :83-95 | FAILS AT T*; at fixed charge the pressure rises x(mu_out/mu_in)^2 = 3.93e4 to 7.90e13; K(Q) dust held at mu_in = 0.0014-0.015 / 0.0008-0.0087 of C_law; mu* = 8.2-26.5 per Mpc |
| CPF1 H12 | the count as the per-element Morse index | CPF1 RESULT.md:118-123 | screenable under (b2) given a multi-stream count |
| DSW1 C2 | Eulerian labels X^a (fluid EFT), Lagrangian map, mu_K(J), mu_K(sign J) | DSW1 FROZEN_CRITERIA.md:28-29; RESULT.md:17 | ALREADY CLOSED (own density R33, J = rho0/rho; sign J = parity) |
| ACT2 (V) / (M) | count n[phi] varied / count as a constrained field | DSW1 INVENTORY.md:13-14 | impulsive memory force / ghost |
| SLR2a K1(a2) = O1(e) | one action copy per stream (multi-valued labels) | CPF1 INVENTORY.md:12 (A2) | FAILS AT H8 (labels never merge) |
| X14 C8 | multi-stream / kinetic clock | CPF1 INVENTORY.md:21 (A11) | FAIL at DOF and health; a kinetic sector counts as a particle sector (owner rule) |
| AC2q | post-fold weak / BV continuation | CPF1 INVENTORY.md:33 (A23) | OPEN: no uniquely selected singular continuation |
| X14 C9 adhesion | vanishing-viscosity single-valued continuation | CPF1 INVENTORY.md:22 (A12) | FAIL: merging opposite-sign charge creates energy |

Not on the record: a proof that a regular single-valued clock has Morse index identically 0 on its whole domain of
existence (so no local functional of it can read n >= 1), and the statement that a single-valued label field's
Jacobian can change sign only through a density singularity (the fold itself).

## 4. Class (c): hysteresis / two-branch free function

| id | what | file:line | verdict |
|---|---|---|---|
| DSW1 C4 | rate-independent dissipation (hysteresis potential) | DSW1 FROZEN_CRITERIA.md:32-33; RESULT.md:19 | NOT CONSERVATIVE (baseline only = ACT2 (O) / STP1 friction) |
| DSW1 C1L / NG-L | staircase-potential counter (k wells) kicked at crossings | DSW1 RESULT.md:16, :54-61 | DOES NOT COUNT (0/400) when conservative; NEEDS A SINK |
| DSW1 NG-E (ii) | Eulerian two-phase region with a wall: critical bubble, E'' < 0 in 16/16 cells | DSW1 RESULT.md:44-52 | unstable |
| X60 E2-L | local hysteresis latch on the acceleration key (dust above g', vacuum below) | rebuild_2026_10_22/X60_acceleration_dependent_cold_sector/README.md:22; SLR1 census_A.md:89 (C28) | EXCLUDED BY R0, R1, R2, R5 (a w = -1 phase carries no momentum) |
| FA3 I4 | ratchet (phantom charge never decreases) | c07/FA3_nonlocal_action_search/RESULT.md:16-18; IDEAS.md:77-92 | FAIL (web W1); NO VERDICT (history not carried) |
| R33 own density | density cannot be the switch | c20/SLR1_second_law_requirements/census_A.md:45 | CMB dust 43 Msun/pc^3 at z 1090 (x5e4 the galaxy range); X-COP inside the disc range |
| R38 / H13 | dark-ages gas must not trigger conversion | census_A.md:50; SLR1 REQUIREMENTS.md:37 | <= 1 % by z 20 |
| ACT2 E2 | dH/d(mu^2) at fixed N = -h^2/(2K) < 0: the switch costs energy at fixed charge | DSW1 INVENTORY.md:15 | on record |

Not on the record: a hysteretic stiffness triggered by the density SPIKE of a fold (memory of one bit, set by the
spike, kept at low density), with its ordering conditions against the background history and the bound a single-valued
medium puts on the spike.

## 5. Shared constraints used here

- FORMAL_MECHANISM_2026_11_23.md:28-36 (Prop. 1, coexistence lemma), :37-40 (Prop. 2: any caustic-count switch
  k = 1, 2, 3 leaves 0.5-2.8 M_b falling charge inside R_k, RAR +0.11 to +0.23 dex against H8), :42-47 (Prop. 3:
  KE - psi_A ~ -v_f^2 R_e/R_ta).
- SLR1 REQUIREMENTS.md:17 (W1), :32 (H8 extra mass <= 0.33 / 0.19 M_b), :35 (H11 collisionless), :36 (H12), :37 (H13).

## 6. Verdict of the inventory

The door is not closed by any single line above, but every named carrier in the three classes has an ancestor:
(a) SHK1-4 (rule-level entropy latch), SE1 (action-level entropy stiffness, amount key), SLR2a K1(c) (H11);
(b) CSK1 H12, DSW1 C2; (c) DSW1 C4 / C1L, X60 E2-L, FA3 I4. A class that reduces to one of these lines is graded with
that line. New in this lane: the carrier-independence of the switch cost, the EOS-free shock identity, the
shock-or-cross dichotomy, the Morse-index-0 lemma for regular single-valued fields, and the spike-triggered one-bit
hysteresis with its ordering and spike-reach conditions.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
