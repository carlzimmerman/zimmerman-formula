# MBS1 requirements: what any second law must satisfy (assembled 2026-11-21)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
Every number below is a record number with its source; none is new. Paths are relative to the repo root.
c21 = closure_2026_11_21, c20 = closure_2026_11_20, c14 = closure_2026_11_14, c10 = closure_2026_11_10.

## 0. First question: dust and the clock's charge, one field or two?

**The record's answer: one field, one conserved charge, two states.**

- c10/THEORY_ASSEMBLED_2026-11-10.md:11-12: "One conserved charge. The clock equation is a conserved current. Its charge
  N is the clock's dust plus the polarization term D.P. The universe carries 5.41 units of it per unit of baryons."
- Same file :13-14: "Falling clock = cold dust. Where the clock free-falls with the expansion, P = 0 and N is
  pressureless." :15-17: "Standing clock = the law ... and the halo is the charge itself".
- Same file :19-20: "Counted once. A halo is made of the charge its region brought: for a galaxy the dust inside the
  Lagrangian sphere of its turnaround shell, 59.5 M_b at every mass (PD1)".
- c21/CPF1_clock_past_the_fold/FROZEN_CRITERIA.md:20: "clock charge N = mu_K^2 h / K + div P; d_t N + div(N v) = 0".
  The dust part is mu_K^2 h / K; the held (polarization) part is div P. One current.
- c20/PAY1_conversion_energy_ledger/RESULT.md:20-24 prices "the dust-to-halo conversion" as a change of state of that
  charge (held charge does not bind itself, U_rep > 0); :146 leaves open "whether the standing state is counted-once
  charge at all".

So (i) the gathered cold dark energy of the reference layout (59.5 M_b inside r_ta) and (ii) the held charge CPF1 bounds
are the SAME conserved N. They differ in which part of N carries it (dust term or div P) and, decisively, in the regime of
the infall that gathered it:

- c14/CSD1_charge_delivery_at_the_caustic/RESULT.md:53: with the law off the clock's own shell equation turns around
  59.32 M_b (against 59.49); with the law on, 2.0 M_b (c21/CPF1 RESULT.md:93: "With the law on, the clock no longer binds
  itself (CSD1: 2.0 against 59.3 M_b turned around)").
- c20/SLR2a_action_level_keys/RESULT.md:29-37: Q_ta <= 1.121 / 1.584 M_b law-dominated (1.727 with self-gravity); "If the
  clock self-gravitates (CMB-cold mu), the ceiling is the share 5.41 per retained baryon".

Consequence for the escape routes: CPF1's Q_ta bounds the charge gathered by a clock that is ALREADY in the law-dominated
regime (galaxy-side mu_K, P non-zero during infall) before the fold. A clock that falls as CMB-cold, self-gravitating dust
(P = 0, mu_K at the CMB/BBN value) until it folds is not bounded by Q_ta; it is bounded by the fair share. That route does
not escape W1 (the constant conflict) or the energy bill; it moves the whole problem onto them.

## 1. Requirements (numbered; Rn.m)

### R1 Epoch and constant (SLR1 W1; c20/SLR1_second_law_requirements/REQUIREMENTS.md:17, census_B.md:20-24)

| id | requirement | number | source |
|---|---|---|---|
| R1.1 | cold in the background by z 3400 | mu_K >= 198.25 per Mpc | census_B R2 (MK1) |
| R1.2 | cold in the radiation era (BBN) | mu_K >= 8.89e6 per Mpc (>= 2.30e6 if stiff energy = all radiation) | census_B R4 |
| R1.3 | seeds / QSO1 | every channel met at the BBN line | census_B R5 (QSG2) |
| R1.4 | inert in static galaxy wells (held clock) | mu_K <= 1.00 / 0.765 (KiDS host-free), <= 7.08 / 5.62 (SPARC), groups 0.91-1.51 / 0.76-1.38, Saturn <= 6.22e3, CP02 ~450 per Mpc | SLR1:17; census_B R6 |
| R1.5 | consequence | no single mu_K meets R1.2 and R1.4: gap x8.9e6 (canonical) / x1.2e7 (alt) | c20/SLR2a RESULT.md:27-28 |
| R1.6 | the stiffness change cannot key on: offset, expansion, acceleration, own density, flat Pi gate, time alone, depth, host property | closed keys (section 7 below) | SLR1:52-62 |
| R1.7 | count-keyed stiffness mu_K(n) (CSK1 / CPF1 (b2)) passes H12 for mu_in > 0, degenerate as mu_in -> 0 | c_s^2 = K N / mu^2 at fixed charge | c21/CPF1 RESULT.md:92, 116-123 |

### R2 Amount and delivery

| id | requirement | number | source |
|---|---|---|---|
| R2.1 | law's charge inside caustic k (KiDS masses log M_b 9.4-10.9, z 0 / 0.3) | C_law(R_k) = 7.38-21.41 M_b (canonical) / 8.16-23.58 (alt) | c21/CPF1 cpf1_screen.json "bound" |
| R2.2 | CPF1 theorem: shift-symmetric completion + R0 => N(< R_fold) <= Q_ta | Q_ta/M_b = 1.1208 (1 Gyr ramp) / 1.5835 (at once), alt 1.1209 / 1.5836; 1.727 with self-gravity | c21/CPF1 RESULT.md:29-36; SLR2a A1 |
| R2.3 | D = Q_ta / C_law(R_k) | <= 0.081-0.234 / 0.073-0.212 against 0.794: BLOCKED in 16 / 16 KiDS cells per footing | CPF1 RESULT.md:34-36 |
| R2.4 | sign-indefinite (Gauss-neutral) layouts | negative layer -7.5 to -21.9 M_b; exterior 5-28 % of the law at 100 kpc: H9 fails | CPF1 RESULT.md:37-41 |
| R2.5 | self-gravitating (CMB-cold) gathering = the reference layout | 59.5 M_b inside r_ta; s_k = C_R(<R_k)/C_law(R_k) = 0.49-1.67 over all masses (CSD1 S-ref), 0.708-1.275 at the KiDS masses z 0 (RRG1) | c14/CSD1 RESULT.md:16-20; c21/RRG1 rrg1_budget.json |
| R2.6 | rearrangement needed to put the law exactly inside R_k | phi_zv +1.35 to -0.27 (k 2), +0.83 to -0.19 (k 3); phi monotonic decreasing in M_b; sign change at log M_b 10.1-10.5; no key beats M_b | c21/RRG1 RESULT.md:9-31 |
| R2.7 | fair-share retention the cosmic share implies | 59.5 M_b needs F_b = 0.0909 (excluded as "baryon loss" by GAS1, census_B R16); filling only C_law(R_k) needs F_b <= 0.229-0.733 | census_B R16; CPF1 RESULT.md:44-46 |
| R2.8 | the clock's own flow (law on) delivers | 1-7 % (S-seed), 2-12 % (S-cos) of C_law at the caustics; non-advective flux ~1e-6 | c14/CSD1 RESULT.md:16-21; census_B R17 |

### R3 Energy (PAY1 / PAY3)

| id | requirement | number | source |
|---|---|---|---|
| R3.1 | held charge does not bind itself | U_rep > 0; E_H grows like a logarithm | c20/PAY1 RESULT.md:20-34 |
| R3.2 | threshold | X_0 = 2.366767551578 M_b: below it dust -> held releases energy, above it absorbs (vs same-profile settled dust) | PAY1 RESULT.md:66; PAY3 RESULT.md:11-15 |
| R3.3 | the halo to 60 r_M | D_vir(59.5) = +27.2731 M_b v_f^2; D_ta today +10.04 to +23.54, at 2.6 Gyr +38.91 to +79.98 | PAY1 RESULT.md:61, 82 |
| R3.4 | largest charge the infall pays for | X_ta = 16.47-25.96 M_b (t 13.8 Gyr), 7.64-12.16 (t 2.6 Gyr) | PAY1 RESULT.md:85; pay1_ledger.out:46-61 |
| R3.5 | payers (share of D_vir(59.5)) | baryon binding 0.0216 (r_M/R_d 2) / 0.1078 (10): SHORT; supernovae (upper bound, provisional) 0.534-3.300: SHORT above log M_b 9.4; vacuum inside the edge 1.33e5 x (not a payer in the action as written) | PAY1 RESULT.md:93-105 |
| R3.6 | support field beyond the edge is forced (Gauss), 54 % of the 27.27 | not a choice | c20/PAY2 RESULT.md:10-19 |

### R4 Background (CBK1)

| id | requirement | number | source |
|---|---|---|---|
| R4.1 | dark energy -> new halo mass (w = 0, dilutes a^-3) | EXCLUDED BY DESI: 15.2 / 12.6 / 14.6 sigma (Pantheon+ / Union3 / DESY5) on the cheapest case vs LCDM 2.56 / 3.39 / 3.91; all 36 cases >= 9.64 sigma; 5 sigma reached near Omega_conv ~ 0.03 (post hoc) | c21/deposit/ELM_halo_mechanism_elimination_2026.tex:20-21, 69-70; SCR1 cbk1.json |
| R4.2 | exchange with dark energy, Q = xi H rho_c | xi in [-0.0035, +0.0011] (95 %) | census_A R37 / C26 (X54) |
| R4.3 | reading | CBK1 tests NEW mass-energy taken from dark energy. A change of state inside the cold charge (dust term -> div P) keeps N, and both parts gravitate as mass (THEORY:15-17), so Omega_m(a) is unchanged and CBK1 does not apply. This is right with one proviso: if the energy bill of R3 is paid from the vacuum, that energy (not mass) is a DE -> matter transfer and must sit inside R4.1 / R4.2 (checked numerically in the screen). | this lane |

### R5 Dependence

| id | requirement | source |
|---|---|---|
| R5.1 | mass-only at fixed M_b within DWF1's weak trends (SPARC n = 120: partial trends weak) | c21/deposit tex:97; SCR1 dwf1.json |
| R5.2 | no central black-hole key (BHL1: no signal at n = 8; BHL2 pays only on firm limits) | c21/deposit tex:74-86 |
| R5.3 | no measured host property as a switch (A.C43-A.C46; SK1 spin) | SLR1:57-58 |
| R5.4 | any rearrangement key reduces to M_b on the grid (s_k ~ M_b^0.130-0.135) | c21/RRG1 RESULT.md:33-38 |

### R6 Layout target

| id | requirement | source |
|---|---|---|
| R6.1 | the law unscaled inside R_2 or R_3 (R_2/R_fold 0.681-0.683, R_3/R_fold 0.534-0.537), |log10 D| <= 0.10 | CPF1 FROZEN_CRITERIA.md:35; JNC1 (rescaled junction EXCLUDED BY T2) |
| R6.2 | extra charge drawn locally (between R_k and R_zv): hybrid H HOLDS the forest at caustic 2 (D 0.176 / 0.222) and 3 (0.063 / 0.075), not fragile | c21/HYF1 RESULT.md:12-20 |
| R6.3 | the action does not select the junction (interface velocity, P at the junction, delivered-charge history missing) | c21/JNC1 RESULT.md:20-25 |
| R6.4 | SPARC radii lie inside R_2 and R_3 (0 of 175 beyond) | CPF1 RESULT.md:91 |

### R7 Health and keep-rows

H1-H14 of c20/SLR1 REQUIREMENTS.md:23-38, verbatim by reference. The ones a fold-local mechanism reaches: H7 (forest:
HYF1), H8 (SPARC extra mass f <= 0.33 / 0.19 on the exact field), H9 (KiDS late types at the law's level; isolated
<= 0.05 dex at 100-300 kpc), H11 (Bullet: collisionless), H12 (no ghost, no gradient instability, well-posed, matter second
order; a non-variational completion must not create energy: CPF1 FROZEN_CRITERIA.md:33), H13 (dark-ages gas does not
trigger conversion: <= 1 % by z 20), H14 (xi band). W3: the polarization charge inside any surface <= a0 area / (4 pi G).

### R8 Closed keys (SLR1 section 4, c20/SLR1 REQUIREMENTS.md:54-62, plus this week)

Offset alone; expansion theta; acceleration (AKD1, REL1); Pi as flat gate; time-only switches; own density; depth; host
properties; switches multiplying the law, walls, envelopes (SWT1); late conversion, warm components, late warmth
(SS1-SS4, WM1, GRW1); couplings to matter or dark energy (R541A-E, C26 beyond the xi band, C38 separate dust, C39, C40
feedback couplings); material, contact, edge media; supply routes for the amount (LFS1, SMF1, VCC1, CSD1, VSH1's amount);
listed nonlocal and memory kernels (FA3); particles, PBHs, remnants; fold as seed (QSG3, QSG4). Added 11-21: dark energy
-> new mass (CBK1); black-hole scaling (BHL1/BHL2); rescaled junction (CSK1/JNC1); envelope clocks (CPF1 (a)), mean-frame
clock (CPF1 (b1) = SMF1), count-switched stiffness alone (CPF1 (b2): FAILS AT T*), stop at apocentre (CPF1 (c) = SWT1).
