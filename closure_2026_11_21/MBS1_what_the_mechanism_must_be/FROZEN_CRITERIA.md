# MBS1 frozen criteria: screen of the minimal specification (2026-11-21)

Frozen before the screen script exists and before any number of this lane is computed. Never edited after hashing
(FROZEN_SHA256.txt); changes go in AMENDMENTS.md, marked POST HOC if written after numbers. Scratch lane, untracked;
nothing committed or pushed. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Requirements: REQUIREMENTS.md (Rn.m ids).

**Disclosure.** Before freezing I read: CPF1's C_law(R_k) at the 16 KiDS cells per footing (7.38-23.58 M_b), RRG1's s_k at
the KiDS masses at z 0 (0.708-1.275), PAY1's D_vir table (1.21 at 5.41, 8.43 at 20.96, 27.27 at 59.5), its X_ta (16.47-25.96
at 13.8 Gyr, 7.64-12.16 at 2.6 Gyr) and payer shares, and CBK1's sigma table. Hand estimate before freezing: the held part
of the hybrid costs about 2.5-13 M_b v_f^2 against settled dust; most KiDS cells have |log10 s_k| <= 0.10; a vacuum payer
is far inside the background bounds. The screen is therefore not blind; the rules below, not the estimate, set the words.

## 1. The specification screened (C*: count-switched stiffness with a charge-conserving re-partition)

Newtonian order, spherical, the setting of CPF1 FROZEN_CRITERIA.md section 1. Per stream element, caustic count n
(Morse index, CPF1 (b)). N = N_d + N_h, N_d = mu_K(n)^2 h / K (dust part), N_h = div P (held part); d_t N + div(N v) = 0.

- (S1) Stiffness: mu_K(n) = mu_out for n < k, mu_in for n >= k; k in {2, 3} declared, not fitted. mu_out >= 8.89e6 per
  Mpc (R1.2; record value), 0 < mu_in <= 1.00 / 0.765 per Mpc (R1.4). Free constants: mu_in (in its window), k.
- (S2) Re-partition at the k-th crossing: the element's dust part goes to the held part, N_h += N_d, N_d -> 0, h set to
  the standing value (A = grad Phi), N unchanged locally. This is the new term: a source Gamma = N_d delta(t - t_k) in the
  held-part equation and -Gamma in the dust part. It is not a creation of charge (P1 of CPF1 kept) and not a removal
  (SS1-SS4 remove the component; S2 does not).
- (S3) Held layout: held charge Q_k (the charge that has crossed k times) stands on the law's profile from the centre out
  to x_t(Q_k) = sqrt(Q_k (1 + Q_k)) r_M (the law's X(x) inverted; PAY1's edge). Outside, the reference dust.
- (S4) Energy: the change E_H(Q_k) - E_dust(Q_k) is supplied by a channel named as a free constant eta_j (fraction paid
  by payer j). The screen asks which payer tier can cover it; it does not build the coupling.
- Coefficients fixed by the record: a0 (both footings), rho_DE through a0 = (1/2) c sqrt(G rho_DE), the share 5.41,
  PAY1's closed forms and payer budgets, mu_out (record line), the R_k (XJ1 via CPF1 / RRG1).

Supply in the screen: Q_k <= C_R(< R_k) = s_k C_law(R_k) (RRG1's reference layout, the self-gravitating gathering;
upper bound because some charge inside R_k has crossed fewer than k times). Q_k = s_k C_law(R_k) is used for the
amount and energy rows.

## 2. Screen rows (both footings; KiDS cells log M_b 9.4, 10.45, 10.7, 10.9 x z 0, 0.3 x k 2, 3 = 16 per footing)

| row | rule | met if |
|---|---|---|
| W1e | early universe (H1-H4, H13) | S1 leaves n = 0 everywhere on FRW, at BBN, CMB, dark ages, with mu_out >= 8.89e6: structural (R0) |
| W1g | galaxy wells | the held region carries no dust part (S2) and mu_in sits in R1.4's window; MUTATE M1 tests the converse |
| AMT | T*(ii) at the upper-bound supply | |log10 s_k| <= 0.10 in >= 12 of 16 cells per footing: "AMOUNT MET (UPPER BOUND)"; >= 1 cell: "AMOUNT PARTIAL"; 0: "AMOUNT SHORT" |
| EN | energy tier, bill B = D_vir(Q_k) (primary, PAY1's closed form, units M_b v_f^2) | first tier that covers B in all 16 cells: T0 infall (D_ta(Q_k; 13.8 Gyr) <= 0, PAY1's top-hat formula), T1 baryon binding (r_M/R_d = 10: 0.10780 x 27.2731 M_b v_f^2), T2 supernovae (PAY1's upper bound per mass; touches closed key C40 as a coupling), T3 vacuum (needs R4 met; coupling unbuilt) ; none: "NO PAYER" |
| BG | background, only if the tier is T3 | Delta Omega = Omega_bgal B (v_f/c)^2 <= 0.03 (R4.1) at Omega_bgal = 0.006, largest B and v_f over cells; equivalent xi = Delta Omega / 0.26 inside [-0.0035, +0.0011] (R4.2) |
| H12 | health | S1 met for mu_in > 0 (CPF1); S2 is non-variational: met only if S4 balances (tier found), and the dust offset energy removed by S2 is reported |
| LAY | layout (reported, no gate) | edge ratio x_t(Q_k) / x_k per cell |

## 3. Words

Overall (first applicable): "FAILS AT W1" if W1g fails; "FAILS AT T*" if AMT is SHORT; "NO CANDIDATE (ENERGY)" if EN is
NO PAYER; "CANDIDATE (tier Tn; untested: ...)" if every row is met (AMT MET or PARTIAL, tier found, BG met when needed).
The word CANDIDATE is never a result. Per footing; the lane word is the pair.

## 4. Known answers (must pass before any word is used; a failure makes the lane NO VERDICT)

- KA1 CPF1 Q_ta bracket from its own outputs: cpf1_screen.json KA2 = 1.1208 / 1.5835 (canonical), 1.1209 / 1.5836 (alt)
  to 1e-4; SLR2a slr2a_k1_MUTATE.json self-gravity 1.727 to 1e-3.
- KA2 PAY1 X_0 = 2.366767551578 (root of the closed form D_vir, own root finder) to 1e-9; D_vir(59.5) = 27.2731 to 1e-4.
- KA3 PAY1 D_ta(59.5; log M_b 10.45, canonical, 13.8 Gyr) = 19.1535 (pay1_ledger.out:48) to 1e-3 relative, own code.
- KA4 CBK1 primary Pantheon+ sigma = 15.2226 recomputed from the chain file (fable_independent_2026/data/desi_dr2_w0wa_
  thinned/pantheonplus.txt) with own Mahalanobis code at CBK1's primary (w0, wa), to 1e-3.
- KA5 C_law(R_k) recomputed from RRG1's x_k by X(x) equals CPF1's C_law at the same cell to 1e-3 relative.

## 5. MUTATE twin (same script, flag)

- M1: drop the W1 switch (mu_in = mu_out = 8.89e6 per Mpc in the held region): W1g fails -> word must become FAILS AT W1.
- M2: halve the energy bill (B -> B / 2): reported; the tier word may change.
- M3: supply = the law-dominated bound (Q_k = 1.727 M_b instead of s_k C_law): AMT must become SHORT -> FAILS AT T*.
At least M1 and M3 must change the overall word; if neither does, the screen does not bite and the lane is NO VERDICT.

## 6. Limits stated now

Spherical; point-mass baryons; supply from RRG1's reference layout (an N-body-calibrated, LCDM-like gathering: ELM tex:172);
the fraction of C_R(< R_k) that has crossed k times is not computed; held-charge dynamics after S2 are not run (PAY1
finding 2); H9, H11 not computed. Nothing downloaded; no existing file edited; nice 19, python3 -I -B.
