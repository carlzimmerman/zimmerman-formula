# QW5_BOLTZ2 REPORT — the Boltzmann floor: the recombination replaced and validated, the C_l floor still open

Lane QW5_BOLTZ2, wave 2026-12-12. TEST lane, quarantined. Adopts nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. **In this lane a0 does not
enter**: the Boltzmann step is GR plus the record's own B2 fit, so both footings give bit-identical
C_l; that is stated as an identity by construction, never pooled. Criteria `FROZEN_CRITERIA.md`
committed alone first (`0296028457`); result commit on top.

**Words: PARTIAL.** The recombination block is **DELIVERED** and validated against CAMB's own
Recfast — R1, R2, R3, R4 and K-REC all PASS, and `z_rec` moves from QW4's 1281.4 to **1089.34**
against CAMB's 1090.033 (0.064 %). **L2 now PASSES** (it failed in QW4): `l_A = 301.7` against
CAMB's 301.9 (0.06 %), `l_peak = 216`, `l_peak/l_A = 0.716`. The **C_l floor is NOT delivered**:
L1(b) and L1(c) are wrong as written and are graded NO VERDICT with CAMB's own failure printed
beside them, L3 fails, C1 = 134.1 fails, and two controls (K3, K-ISW) fail. The convergence study
locates the C1 failure precisely: the **tight-coupling switch**, whose transfer-function error at
the first-peak scale is 3.66x at the production `tau_tc = 2` and 0.53x at QW4's "high accuracy"
`tau_tc = 6`. That is the named open step, not a mystery.

## 1. What changed, and what it bought (before → after, both measured)

| quantity | QW4_BOLTZ (pin 321eb6f521) | this lane | CAMB 1.6.6 (Recfast) |
|---|---|---|---|
| z_rec (visibility peak) | 1281.35 | **1089.34** | 1090.033 |
| eta_rec | 247.99 Mpc | **280.21 Mpc** | 280.246 Mpc |
| r_s(z_rec) | 129.47 Mpc | **144.30 Mpc** | 144.205 Mpc |
| l_A = pi(eta0-eta_rec)/r_s | 337.0 | **301.7** | 301.866 |
| tau(z=1100) | 0.196 | **1.185** | (photosphere at tau ~ 1) |
| visibility FWHM in z | 151 | 195 | — |
| L2 | FAIL (l_peak/l_A 0.66) | **PASS** (0.716) | — |
| L1(b) level ratio | 76.7 | 19.15 | 8.42 (the same line) |
| C1 | 228.1 | 134.1 | — |
| L3 | not measurable | fit exists, corr 0.31 -> FAIL | — |

Two effects move the amplitude ratio: the corrected history (x_e at z = 1200 is now 0.326 against
CAMB's 0.323, where QW4 had 0.0496) and the removal of QW4's amplitude fudge (DEPARTURES D3).

## 2. The recombination (the lane's headline deliverable)

**The equation actually integrated** (FROZEN_CRITERIA section 2a, `qw5_boltz2_recomb.py`): hydrogen
by Saha above z = 1600 and by the Peebles/recfast three-level equation below, with the tanh-window
smooth switch; helium by Saha at both stages with the physical degeneracies (the He II->He I ratio
carries the factor 4 = 2 x g_HeII/g_HeI, where QW4 had 0.25 — a factor 16 low); the matter
temperature by Compton exchange; reionisation as a tanh at `z_re` fixed by the fitted tau.

The closed form that carries the physics is the fate probability of a level-2 atom:

    C = (Lambda_2s + R_esc)/(Lambda_2s + R_esc + beta_2),
    R_esc = 8 pi H/(lambda_alpha^3 n_H(1-x)),  beta_2 = alpha_B n_q(T_r) exp(-E_2/kT_r),
    dx/dz = C [alpha_B(T_m) n_H (x + x_He) x - beta_2 (1-x) exp(-E_21/kT_r)]/((1+z)H),

with `Lambda_2s = 8.22458 s^-1`, `E_2 = chi/4 = 3.3996 eV`, `E_21 = 3chi/4 = 10.1988 eV`,
`alpha_B = 2.84e-13 (T_m/1e4)^-0.79 cm^3/s`, fudge 1.125 (CAMB's default). The numerator is the two
ground-state channels (2s two-photon and Lyman-alpha escape), the denominator adds the level-2
photoionisation that would send the atom back to the continuum. That ratio is ~1e-3 during
recombination, which is what produces the observed lag of Saha; the escape-probability-alone form
gives ~0.2-0.4 and leaves the solution tracking Saha (DEPARTURES D2 has both measured).

**The tables** (`recomb2.out`):

| z | x_e (this lane) | x_e (CAMB Recfast) | ratio | T_m [K] | tau(z) |
|---|---|---|---|---|---|
| 1500 | 9.552742e-01 | 9.549702e-01 | 1.0003 | 4091.5 | 22.967 |
| 1400 | 8.076490e-01 | 8.030447e-01 | 1.0057 | 3817.4 | — |
| 1300 | 5.687702e-01 | 5.618380e-01 | 1.0123 | 3546.4 | 7.447 |
| 1200 | 3.258870e-01 | 3.226107e-01 | 1.0102 | 3273.9 | 3.270 |
| 1100 | 1.451202e-01 | 1.452227e-01 | 0.9993 | 3001.3 | 1.185 |
| 1000 | 4.817435e-02 | 4.889221e-02 | 0.9853 | 2728.8 | 0.390 |
| 900 | 1.235873e-02 | 1.277443e-02 | 0.9675 | 2456.2 | 0.163 |
| 800 | 3.356416e-03 | 3.576307e-03 | 0.9385 | 2183.7 | 0.108 |

The history matches CAMB's own Recfast to 0.03-1.2 % over z = 1200-1500 (the recombination era that
sets z_rec and r_s) and to 1.5-6 % over z = 1000-800 (the residual-ionisation tail, where the two
models' fudge Gaussians differ; it contributes ~0.005 to the optical depth and nothing to z_rec).

**Helium table** (Saha, Y_p = 0.24; fractions per He nucleus):

| z | T [K] | f(He I) | f(He II) | f(He III) | n_e(He)/n_H |
|---|---|---|---|---|---|
| 6000 | 16355.7 | 0.00000 | 0.35093 | 0.64907 | 0.13019 |
| 5000 | 13630.2 | 0.00000 | 0.99887 | 0.00113 | 0.07904 |
| 3000 | 8179.2 | 0.00110 | 0.99890 | 0.00000 | 0.07886 |
| 2500 | 6816.5 | 0.46338 | 0.53662 | 0.00000 | 0.04236 |
| 2000 | 5453.7 | 0.99995 | 0.00005 | 0.00000 | 0.00000 |
| 1500 | 4091.0 | 1.00000 | 0.00000 | 0.00000 | 0.00000 |

Half-recombination redshifts: He III->He II at **z = 5901**, He II->He I at **z = 2491**; the helium
electron contribution at z = 1500 is **0** (helium neutral at last scattering). The fudge's effect:
`z_rec` 1089.16 / 1089.34 / 1089.36 for fudge 1.0 / 1.125 / 1.14; `x_e(1100)` changes by 0.09 %,
`x_e(800)` by 6 %. It is stated, not fitted.

**Optical depth.** `tau(z=1100) = 1.185` (from z = 0), i.e. the CMB photosphere sits at optical
depth of order unity — the physical condition. The full table is in `recomb2.out`; QW4's 0.196 was
5x low because its x_e was 2-10x low through the recombination era.

## 3. The frozen check table

| check | measured | line | result |
|---|---|---|---|
| **R1** z_rec | 1089.34 vs CAMB 1090.033 (0.064 %) | 2 % | **PASS** |
| **R2** r_s | 144.30 vs CAMB 144.205 (0.063 %) | 5 % | **PASS** |
| **R3** helium | z(HeIII->II) 5901; z(HeII->I) 2491; he_e(1500) = 0 | [5000,7000], [1800,2800], <=0.01 | **PASS** |
| **R4** tau(1100) | 1.185 | [0.5, 2.0] | **PASS** |
| **K-REC** x_e vs CAMB | ratios 1.0003 / 1.0057 / 1.0123 / 1.0102 / 0.9993 / 0.9853 / 0.9675 / 0.9385 | each in [0.90, 1.10] | **PASS** |
| **L4a-d** Lean CDM reductions | 0.000e+00 | 1e-12 | **PASS** |
| **L4e** record MUTATE v=1/10 | 2.511e+01 | must fail | **FAILS as predicted** |
| **L1(a)** SW flatness | 1.099 | <= 1.30 | **PASS** |
| **L1(b)** SW level | 2.0352e-09 vs A_s T0^2 = 1.0627e-10 (ratio **19.15**, T0 = -0.2215) | 25 % | **FAIL** — criterion miscalibrated (CAMB's own ratio 8.42) -> **NO VERDICT**, D6 |
| **L1(c)** conservation | k=1e-3: (T0+P) 0.00988 -> -0.26720 (dev **28.03**); k=3e-3: -0.12892 -> -0.17585 (dev 0.364) | 0.02 | **FAIL** — ill-posed at the frozen k (`eta_hc > eta_rec`) -> **NO VERDICT**, D7 |
| **L2** acoustic scale | l_A 301.7 vs 301.9 (0.06 %); l_peak **216**; l_peak/l_A **0.716** | 15 %, [200,260], [0.68,0.78] | **PASS** |
| **L3** Silk envelope | l_D fit 1973.9 vs analytic 700.6; corr **0.314** (n = 1201) | corr >= 0.98, l_D > 400, 30 % | **FAIL** |
| **C0** record's CAMB check re-run | TT 0.032, EE 0.033, TE 0.019 | 0.1 (record 0.018/0.026/0.019) | **PASS** |
| **C1** own settings convergence | **134.125** | 0.1 | **FAIL** (stretch, not attempted beyond the metric) |
| **K1** no-op | 0.00e+00 | 1e-10 | **PASS** |
| **K2** RHS vs trajectory | 7.92e-10 (h=0.005), 3.17e-09 (h=0.0025) | 1e-8 | **PASS** |
| **K3** Poisson constraint | 1.014e-02 subhorizon (k=0.05, 0.1); 1.185 superhorizon | 1e-3 | **FAIL** |
| **K-E** TE vs CAMB | 0.9989 | 0.9 | **PASS** |
| **K-ISW** low-l vs CAMB | corr 0.709, mean ratio 2.269 | corr >= 0.95, ratio [0.8,1.2] | **FAIL** |

**C-KA (reported, not graded)** — this code's D_l against CAMB's (muK^2):

| l | code | CAMB | ratio |
|---|---|---|---|
| 2 | 2118.6 | 1047.9 | 2.022 |
| 10 | 1927.5 | 822.4 | 2.344 |
| 221 (first peak) | 1574.9 | 5696.1 | 0.276 |
| 300 | 264.8 | 4061.7 | 0.065 |
| 550 | 1007.5 | 2563.6 | 0.393 |
| 1000 | 200.6 | 1063.6 | 0.189 |
| 2000 | 34.0 | 231.0 | 0.147 |

The shape is wrong at both ends: **2.0-2.3x too much power at l = 2-10** and **2.5-15x too little**
through the acoustic region. The low-l excess and the acoustic deficit are separate defects.

## 4. The convergence study (`conv.out`, `conv2.json`)

Frozen statistic: `max_l |C_l^B - C_l^A|/(C_l^A cv)`, `cv = sqrt(2/(2l+1))`.

| sweep | settings | C1-type statistic |
|---|---|---|
| N_k | 120 vs 60 (l_max 500, tc 2, dt 0.2) | **91.83** |
| N_k | 240 vs 120 | **20.66** |
| N_k | 240 vs 60 | 42.43 |
| l_max | 700 vs 500, 500 vs 350 (N_k 120) | **0.000e+00** (exact: truncation, not approximation) |
| the frozen pair | production (Nk 120/L 500/tc 2/dt 0.2) vs high (Nk 240/L 700/tc 6/dt 0.1) | **134.13** |

**Convergence order in N_k: p = 1.09 (l = 2..100), 0.80 (100..350), 1.07 (350..700)** — first
order, not second. Extrapolating, 0.1 needs `N_k ~ 5e4` at this scheme. The k-quadrature is the
second channel (D11), but it is not the dominant one.

**The tight-coupling switch at the frozen k = 0.05 /Mpc** (`k*chi = 693`, so the physical band is
l = 560..820; the frozen l = 2..20 band is the far j_l tail where |Delta_l| ~ 1e-4 and the ratio is
noise — both printed, D11):

| tau_tc | max ratio-1, l = 560..820 | max ratio-1, l = 2..20 |
|---|---|---|
| 2.0 (production) | **3.657e+02** | 8.484 |
| 6.0 (QW4 "high accuracy") | **5.303e+01** | 3.533 |
| 10.0 (reference) | 0 | 0 |

The tc error falls roughly as `tau_tc^-1.8` (366 -> 53 for a factor 3). At the production setting
the transfer function at the first-peak scale is wrong by **366 %**; at QW4's high setting by 53 %.
**This is the C1 failure.** It also explains the acoustic deficit in C-KA: the source that feeds
l ~ 200-1000 is the k ~ 0.015-0.07 band, exactly where the tc switch is worst. The dt sensitivity
at `tau_tc = 2` is 3.97e-04 (the time step is not the problem; the switch is).

Two measured instabilities, recorded: (i) with the frozen `dt = 0.2` the `tau_tc = 6` and 10 runs
**diverge** (`|Delta_l| ~ 1e52` and `1e263`) because explicit RK4 needs `dt * tau_tc < ~2.8`; the
study therefore uses `dt = 0.05` for all four. (ii) The neutrino `l = 2` truncation (twin M2)
diverges for the same reason.

## 5. Twins and controls

| id | measured | expected | result |
|---|---|---|---|
| **M1** sign of the driving term flipped | flatness 1.099 -> 1.150; level ratio 19.15 -> 12.24 | L1 must fail | FAILS as predicted — but **no discriminating power**: L1's level already fails untwinned (D8) |
| **M2** neutrino octupole dropped | run returns non-finite moments, no C_l | shift > 0.1 cv | **NOT EVALUATED** (truncation unstable, as in QW4; D9) |
| **M3** QW4 recombination substituted | z_rec 1282.3, r_s 129.4, l_A 337.2, l_peak 234 | R1 and L2 must fail | **R1 FAILS as predicted**; **L2 PASSES** on the bad history (the 15 % l_A line was calibrated to carry the recombination residual; D10) |
| K1, K2, K3, K-E, K-ISW, K-REC | see the table in section 3 | — | K1, K2, K-E, K-REC PASS; K3, K-ISW FAIL |

The M3 reproduction is faithful to QW4: 1282.3 vs its measured 1281.4, r_s 129.4 vs 129.47, l_A 337.2
vs 337.0 (`twins/m3_legacy_recomb.py`, output in `twins/`).

## 6. First kill, in plain words

**The tight-coupling switch.** At the frozen production setting (`tau_tc = 2`) the transfer function
at `k = 0.05 /Mpc` differs from the `tau_tc = 10` reference by **366 %** in the band that feeds the
first acoustic peak, and by 53 % at QW4's "high accuracy" setting. Nothing downstream (C1 = 134, the
2.5-15x acoustic deficit, L3's failed envelope fit) can be repaired while the switch carries that
error. The second kill is the **superhorizon evolution**: `(Theta_0+Psi)` is not conserved — for
k = 1e-3 it drifts from -0.274 at `k eta = 0.3` to +0.010 at `k eta = 1.0` (**104 %** against the
2 % line; `sw_cons.out`), which is the defect behind the 2.0-2.3x low-l excess. Both are measured,
both are named, neither is a fitting problem.

## 7. What the record can and cannot take from this

- **Take:** a RECFAST-type recombination history that reproduces CAMB's own Recfast to 0.03-1.2 % in
  the recombination era, `z_rec = 1089.34` against 1090.033, `r_s = 144.30` against 144.205,
  `l_A = 301.7` against 301.9, `tau(1100) = 1.185`, the helium table, and a validated K-REC. The
  named QW4 recombination residual (`z_rec` 1281.4) is **closed**. L2 now passes. C0 reproduces the
  record's frozen CAMB check (0.032/0.033/0.019). The convergence study's two measured facts: the
  k-quadrature is first order (C1 91.8 -> 20.7 for 60 -> 120 -> 240), and the tight-coupling switch
  dominates (366 % at tau_tc = 2, 53 % at 6, at the first-peak scale).
- **Do not take:** any claim that the C_l check (C1) passes, that the acoustic amplitude is right,
  that the low-l amplitude is right, that the damping envelope is reproduced, or that the neutrino
  octupole has been tested. The COMPLETE-WITH-NUMERICS bar of DRV1 A2 section 2 is **not met**: the
  RHS is inspectable and agrees with the Lean closed forms (L4 exact) and with its own trajectory
  (K2 8e-10), but the numerical output is not converged at the frozen settings.
- **The two L1 criterion errors are the record's to accept or decline** (D6, D7): the frozen
  L1(b) line is the pure-SW value that CAMB itself misses by 8.4x, and the frozen L1(c) k values
  never cross the horizon before recombination. Neither row is scored.

## 8. Remaining open steps (named for the next wave)

1. **The tight-coupling switch (top item).** The transfer error is 366 % at `tau_tc = 2` and 53 % at
   `tau_tc = 6` in the l = 560..820 band for k = 0.05. Fix: a proper first-order tc slip/quadrupole
   (the seeded quadrupole is evidently not enough), or an implicit/exponential treatment of the
   damping, or a switch line high enough (`tau_tc ~ 40-100`, with `dt < 2.8/tau_tc`) that the
   O((k/tau')^2) error falls below 1 %. Re-measure with the frozen-k instrument.
2. **The superhorizon evolution of (Theta_0+Psi).** It decays from -0.274 at `k eta = 0.3` to 0.010
   at `k eta = 1.0` (104 % drift). The initial conditions and the neutrino anisotropic stress
   (the slip term) are the candidates; this is the low-l amplitude defect.
3. **The k-quadrature.** First order in `N_k`; reaching C1 = 0.1 needs `N_k ~ 5e4` at this scheme,
   so replace the brute-force log grid by a per-l adaptive quadrature (or the Limber approximation
   above l ~ 200) rather than by brute force.
4. **L3's envelope.** The fit exists now (l_max = 2100) but the correlation is 0.31; it must be
   re-measured after items 1-3, and the analytic l_D must be recomputed with the corrected tau'
   (this lane measures 700.6; QW4 reported 1054.5 with its too-small tau').
5. **The neutrino truncation (M2).** A stable l_max damping/truncation is needed before the octupole
   mutation can be scored.
6. **Polarisation and lensing.** K-E passes (0.9989) but EE/TE are not otherwise validated, and
   lensing is absent (the record's C0 check is lensed; C1 is unlensed-to-unlensed).
7. **The L1(b)/L1(c) criteria** (D6, D7): the record should decide whether to restate them (compare
   against CAMB's own low-l D_l; use modes that cross before recombination).

## 9. Hypotheses printed

Every number above depends on: the record's B2 fit (h = 0.6740783101172539,
omega_b = 0.022356930725653812, omega_c = 0.12094167604861616, ln(1e10 A_s) = 3.0752412883011813,
n_s = 0.9670711462125764, tau = 0.06970882556368713) from
`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` (pin 215ea5a09c);
T_CMB = 2.7255 K, N_eff = 3.046, Y_p = 0.24 (stated, not fitted); flat FRW; GR; massless neutrinos;
the three-level recombination of section 2 (fudge 1.125, switch z = 1600, tanh width 20); the
tight-coupling and late-time truncations of `qw5_boltz2_solve.py`; and the line-of-sight sources
S_T = g(Theta_0+Psi) + e^{-tau}(Phi'+Psi') + g Theta_1, S_E = g Pi. No a0 enters; both footings give
bit-identical C_l (a stated identity by construction, never pooled). The CAMB reference is
CAMB 1.6.6 at the same parameters, whose default recombination model IS Recfast (fudge 1.125,
fudge_He 0.86, Heswitch 6), captured in `camb_ref.out`.

## 10. Files

`FROZEN_CRITERIA.md` (0296028457); `qw5_boltz2_recomb.py` -> `recomb2.out`;
`qw5_boltz2_rhs.py` -> `rhs2_dump.out`; `qw5_boltz2_solve.py` -> `qw5_boltz2_prod.json`,
`qw5_boltz2_high.json`, `qw5_boltz2_L3_dedicated.json`, `qw5_boltz2_M1_sign.json`,
`qw5_boltz2_M2_nooct.json`, `qw5_boltz2_M3_legacy.json`, `qw5_boltz2_K1_repeat.json`;
`qw5_boltz2_conv.py` -> `conv.out`, `conv2.json`, `qw5_boltz2_conv_*.json`;
`qw5_boltz2_checks.py` -> `checks2.out`, `QW5_BOLTZ2_results.json`;
`qw5_boltz2_cambref.py` -> `camb_ref.out`; `qw5_boltz2_sw_cons.py` -> `sw_cons.out`;
`twins/m1_sign.py` -> `twins/M1_sign.out`, `twins/m2_nooct.py` -> `twins/M2_nooct.out`,
`twins/m3_legacy_recomb.py` -> `twins/M3_legacy.out`, `twins/controls/run_controls.py` ->
`twins/controls/controls.out`;
`DEPARTURES.md`; `SOURCES.md`. Scratch in `_scratch/` is not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.