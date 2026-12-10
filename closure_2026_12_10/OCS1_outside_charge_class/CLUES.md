# OCS1 CLUES: what the record's own findings force on the action

2026-12-10. Built on Carl's decision (2026-12-10): build the theory from the record's own clues and from nothing else.
Each clue below gives its source file, what the record measured, and what that forces on an action. A term that no clue
forces is flagged FIT. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Information only.

| # | clue (source) | what the record measured | forced on the action |
|---|---|---|---|
| C1 | No-go (`closure_2026_12_10/ZBS2_phantom_charge_and_dust_profile/RESULT.md`; `ZBS3_sourced_clock_charge/STEP0_DOOR_LIST.md`; VCC1; R6CONV; TFD3) | with the law on the clock, the phantom is the shift charge; delivery 1-7 %; sourcing costs c^2 per unit and breaks the 5.41 count; transport cap 0.165 | **the halo must not be a delivered conserved charge.** The law's source term may not be part of any shift Noether charge whose current is limited by the flow |
| C2 | Photons and GW (DEC1 Wall 1; G4, G5 on the closure sheet) | a field part that is not stress-energy lenses only by splitting the light cones | **the phantom must be T^00 of the metric (lenses like mass, slip 0), with the tensor sector GR's, so c_T = c** |
| C3 | Counted once at SPARC (G10a; DEC1 N19 shape line 0.345 / 0.215; FLH1 A1) | a free phantom pulls a cold dust in to 0.51-1.35 (canonical) / 0.40-1.36 (alt) of the demand (snapshot), 0.66-1.11 phase-mixed | **if the halo is not the share, the share must not gather in galaxies** (gathered/demand <= 0.345 / 0.215) |
| C4 | Cold share (G14; FLH1 lines W1 BBN >= 8.89e6 /Mpc, z 3400 >= 198, forest >= 17.0, web >= 10) | the share is cold dust on the web and at early times | **the share is a pressureless component at mean density, 5.41 x baryons (FITTED)**. A constant Jeans scale that keeps it out of galaxies would need <= 2.80 / 2.22 /Mpc |
| C5 | MUT2 12/3/2 (`deepseek_push/AGENTS_2026_12_10/MUT2/REPORT.md`) | body-keyed screen S, 0.0614 pc, gives G2 and keeps G1 (Sun S = 0); chameleon (beta 1.2247, m 0.40 /Mpc, rho_c 1e-24, p_s 2) gives G13a | S and the chameleon are kept as sectors. **Both FIT** (HFX1: no fitted constant is forced) |
| C6 | KMS1 motion screen (`closure_2026_12_09/KMS1_motion_screen_two_dr4_outcomes/RESULT.md`) | S = 1/(1+(v tau/r)^2) along the clock ties form B; tau 1/H0 or c/a0 | a preferred frame (the clock) is useful for screens. Not needed by G0b. Kept beside, not in the action |
| C7 | SOC1 stars-only (`closure_2026_12_09/SOC1_stars_only_coupling/RESULT.md`) | lifts HUDs +0.34 dex, TDG hold-out FAILS (-0.336 / -0.363), no action (WEP or action=reaction) | **the source of the law is the total baryonic T (WEP)**; stars-only is not admissible |
| C8 | EHS1 / GLX1 / G11R1 (`closure_2026_12_09/G11R1_g11a_grader_reconciliation/RESULT.md`) | model low at every radius beyond 0.5 Mpc (ISO1 counts, chi2 199.1 / 195.8). Bare law on the isolated lens 113.7 / 126.8. No non-negative M_b-scaled layout closes G11a (best 98.7 / 95.1, line 73.7). The best layout, carried to clusters, drives G13a Z_out to -225 / -210 | nothing that adds non-negative mass scaled by M_b can close G11a. This is a limit on any action |
| C9 | RAW10 / HLD1 / RAW_CUBE (G10c sign) | HUD -0.507 / -0.545 on raw data; AGC 114905 central tilt confirmed (-0.837 / -0.876) | the HUDs hold **less** mass than the law gives. Adding mass cannot fix them |
| C10 | CLU1 (`closure_2026_12_09/CLU1_clue_ledger/RESULT.md`) | no shared driver; gas and youth order the families only between families | no single key variable is forced. Any key would be a FIT |
| C11 | LAW1 / LAW2 rule 0 | at the measured radius only mass x stellar density separates the HUDs from SPARC (= stars-only, C7) | G10c can only be closed by a term that C7 forbids |
| C12 | SWE1 (`closure_2026_12_08/SWE1_supply_wall_external_field/RESULT.md`) | in an ambient field >= e* = 0.0138-0.0140 a0, the law's halo inside turnaround fits the patch supply | the external field caps the halo. This is the law's own EFE, already in the law |
| C13 | NOGO2 formation key | named open for screens | not forced for the share. FIT if used |

## The action the clues force

Units c = 1, K = 4 pi G.

```
S = Int sqrt(-g) [ R/(2K) ]                                   C2 (GR tensor sector, c_T = c)
  + S_cold[sigma, u_sigma]                                    C4 (pressureless share, 5.41 FITTED)
  + Int sqrt(-g) [ - Pi^mu a_mu[U] - S(x) W(|Pi|) ]           C1+C2: the law as the polarisation of the metric's
                                                              acceleration in a frame U; W fixed by the law (G10a);
                                                              a0 FITTED; S = MUT2's body screen (FIT, C5)
  + chameleon sector (MUT2)                                   C5 (FIT)
  + S_m[psi; g]                                               C7 (WEP: source = total baryonic T)
```

W(Pi) = (a0^2/K)[-y - ln(1 - y)], with y = K|Pi|/a0. This W is the one whose Legendre reduction gives
g_N = g^2/(g + a0), the law's simple mu (QX29's derivation). Statically, Lap Phi = K(rho_b + sigma - div Pi), and
rho_pol = -div Pi has zero net charge.

**The open choice is the frame U.** The clues do not fix it. In 1+1, sympy classifies four frames:
- F1: the clock, U = grad tau (form B and MUT2).
- F2: the share's own potential flow, U = grad phi of the cold component.
- F3: an independent vector u with its own velocity field (FLH1's C_u).
- F4: a fixed, non-dynamical background frame.

The clues require all three of the following, and the lane tests whether any frame meets them:
- the frame is outside the charge class (C1);
- the frame is non-empty, meaning the law switches on from FRW (G10a);
- the frame keeps the share out of galaxies (C3 with C4).

If no frame meets all three, the clues contradict, and the contradicting pair is named.

Not forced, flagged as FIT: a0's value, the share 5.41, kappa, the screen S (0.0614 pc), the chameleon's four numbers.
