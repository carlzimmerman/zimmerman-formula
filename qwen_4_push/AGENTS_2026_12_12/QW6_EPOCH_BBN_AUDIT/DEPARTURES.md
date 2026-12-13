# QW6_EPOCH_BBN_AUDIT — DEPARTURES

Lane QW6_EPOCH_BBN_AUDIT, wave 2026-12-12. Each item is a place where the frozen criteria or
the record's conventions needed a reading; none changes a reported number, and none is pooled.
Footings never pooled; `kappa = 1/2`, the share `5.41` and `L*` are FITTED; adopts nothing;
changes no gate word.

## D1 — K2's 1e-12 line against a 5-digit printed figure

`FROZEN_CRITERIA.md` section 6 said K2 reproduces the claim's `6.8075e-14` to 1e-12 relative.
That is impossible literally: `6.8075e-14` is the claim's five-significant-digit printing, and
the exact value under its own inputs is `6.807501024471553e-14` (relative difference 1.5049e-7).
The control therefore grades two separate things: (K2a) the claim's printed digits are
reproduced within the 5-digit printing (`<=5e-6`), and (K2b) the closed form and the direct
density path agree to 1e-12 (`1e-80` measured). No word depends on the mis-phrased line; the
1e-12 rule itself is met by the two exact paths. This is a criteria-text defect, not a physics
departure.

## D2 — "15 orders" in the criteria vs the measured 16.954

`FROZEN_CRITERIA.md` section 7 described the dropped-`a^-6` twin as "15 orders below the `a^-6`
value". The measured ratio is `6.697660602640e7 / 7.441845064433e-10 = 9.0e16`, i.e.
**16.954 orders**. The twin still fails on content; the criteria's order-of-magnitude phrase was
loose. The exact ratio is printed in `twins/T2_drop_a6.out`.

## D3 — two radiation constants in the record

The record carries two `omega_gamma` values: the first-principles value from
`T_CMB = 2.7255 K` (`2.4729753332598063e-5`, used by H_A) and the committed QW5_BOLTZ2
recombination constant (`2.4697e-5`, used by H_B). They differ by 0.13 %, which moves
`Omega_r,0` from `9.207465765799e-5` to `9.195270933745e-5`, `R(3e8)` from `6.697660602640e7` to
`6.706543086559e7`, and `p_min(A-frozen)` from `0.5720121695605` to `0.5720461187485` (4e-5).
Both are printed as separate hypothesis sets; the word-bearing set is H_A (first principles),
because the physical BBN floor is a statement about the actual radiation density. `H_B` is kept
because it is the background that prints the record's `z_rec = 1089.3402189807564` (control K3).
Neither is averaged with the other, and neither is called "the record value" alone.

## D4 — the footing closure and the alt branch

The stiff term carries no `a0`, so both footings give identical `R(z)` and `p_min` (an identity
by construction, as in L84 and QW5_BOLTZ2). Two secondary mappings are reported:

1. **F-closure (used):** impose `a0 = c H_Lambda/Z`, `Z = sqrt(32 pi/3)`, flatness and the B2
   `omega_b, omega_c, Omega_r`; each footing fixes its own `h`. Canonical gives
   `h = 0.6740783123174683` (B2 `h` to 3.3e-9, control K4) and `Omega_stiff,0 = 6.852053321783e-14`;
   alt gives `h = 0.7730547195486665` and `Omega_stiff,0 = 5.209799035539e-14`. `R_0` is
   identical (`7.441845064433e-10`) because `Omega_stiff ∝ h^-2` and `Omega_r ∝ h^-2`.
2. **Fixed-H0 variant (not used):** hold `H_0` at the B2 value and let `Omega_Lambda` float.
   The alt footing then requires `Omega_Lambda = 0.999761406353`, `Omega_m = 2.38593647e-4`,
   which is incompatible with the B2 `Omega_m = 0.315370641796`. That branch is not a viable
   B2 cosmology and carries no number; it is printed only to show that the alt `a0` cannot be
   accommodated at fixed `H_0` with the B2 densities. This matches QW5_QCD_DE_JOIN's independent
   finding that the alt footing needs `Omega_DE` near 1 on a fixed-`H_0` reading.

The alt absolute `Omega_stiff,0 = 5.209799035539e-14` is reported in its own column, never
pooled with the canonical `6.852053366514e-14`. The identical `R_0` is stated as an exact
cancellation, not as an average.

## D5 — the `mu_phys(a) = mu_0 a^-p` substitution is the claim's, not N1's derivation

The lane audits the claim's own substitution
`(K D/(c mu_phys))^2 a^-6 = (K D/(c mu_0))^2 a^{-6+2p}`. That is the reading in neon 01/04 and
the background-level statement of N1 (`mu_eff^2 ∝ rho_c ∝ a^-3`, so `p = 3/2`). The full N1
action (canonical Madelung kinetic term, `rho_c` background, charge normalization, pressure) is
not varied here. The `a^{-6+2p}` scaling and the `p_min` roots are therefore **PROVED MODULO**
that named substitution, and the N1 derivation is an **OPEN** step (REPORT section 9, item 1).

## D6 — the `Delta N_eff` conversion

Two record conventions are printed, never pooled:

- **A-frozen** (the claim's `z = 3e8`, post-e± annihilation):
  `rho_stiff/rho_rad = Delta N_eff f_nu/(1 + N_eff f_nu)`, so
  `R_max = 0.1 f_nu/(1 + N_eff f_nu) = 0.01342425192100937`.
- **A-1MeV / A-D** (L84's own rows): `T_BBN = 1 MeV`, `g_* = 10.75`, with
  `rho_stiff = Delta N_eff (7/8) rho_gamma`, `rho_rad = (g_*/2) rho_gamma`, so
  `R_max = 0.1 (7/8)/(10.75/2) = 0.01627906976744186`.

The strictest `p_min` (1 MeV) is word-bearing; the claim's `z = 3e8` root is printed beside it.
The two `R_max` values differ by 21 %, and the anchors differ by a factor 14 in `z`; both are
stated, neither is averaged. The `6.8e7` figure is quoted at the claim's anchor, not at 1 MeV;
at 1 MeV the same constant-`mu` term would be `1.347550034302e10` times radiation.

## D7 — the thermal `e±` row is indicative and carries no word

The record's `R(z) = R_0 (1+z)^2` treats radiation as exactly `a^-4` and omits the residual
`e±` pairs at `z = 3e8` (`T = 70.46 keV`). A free Fermi gas gives
`rho_e+/rho_gamma = 0.061054360906`, lowering `R(3e8)` to `6.464367606589e7` (3.5 % below the
record convention). This is not a full entropy-conserving thermal history (it uses
`T_gamma = T_CMB(1+z)` and a free gas), so it is printed as an indicative sensitivity only; it
changes the magnitude by 3.5 %, not the verdict, and no word is attached to it.

## D8 — implementation corrections made before the graded run

During development, before any result was reported or committed, the main script had four
self-caught errors: (i) the sympy chain differentiated `f(q)` with `q` independent of `tau/N`
instead of applying the chain rule, which produced spurious `N-1` factors; (ii) the Epoch
`load` identity was compared without the `Lambda` term (the record's `today` is
`3H^2 = Lambda + load`); (iii) the direct density path carried an extra `c^2` in `D`, inflating
the ratio by ~8e33; (iv) the thermal row divided the today-ratio instead of the BBN-ratio, and
the `z(R=1)` line used `1/(2-p)` instead of `1/(2(1-p))`. Each was caught by a control or by
inspection before the graded run; the capture and the JSON here are from the corrected code, and
the controls (K1-K6) exercise the corrected expressions independently. No reported number was
taken from a faulty run.

## D9 — the `5.41` share vs the B2 ratio

The record's FITTED dark-to-baryon share is `5.41`; the B2 fit gives
`omega_c/omega_b = 5.409583163839`. The lane uses `Omega_c = omega_c/h^2` from the B2 JSON, not
the rounded share; the difference in `Omega_stiff` is 0.008 %, below every threshold here. It is
stated because the share is used as the identification `2K D = 3 H_0^2 Omega_c`; the number is
not adjusted to 5.41.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
