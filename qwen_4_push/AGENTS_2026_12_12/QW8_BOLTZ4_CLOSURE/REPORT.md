# QW8_BOLTZ4_CLOSURE REPORT — the Boltzmann engine repaired where it could be measured, and the full cosmology graded beyond TT

Lane QW8_BOLTZ4_CLOSURE, wave 2026-12-12, pillar 27 (`QW8_FULL_COSMO_PK_LENSING_BAO`,
`neon_suggestions/12_MISSING_SIX_PILLARS.md`), executed as the successor of the unlanded
`QW7_BOLTZ4_CLOSURE` on the engine of `QW6_BOLTZ3_RECONCILE`. TEST lane, quarantined. Adopts
nothing, relabels nothing, changes no gate word. kappa = 1/2, the share 5.41 and L* are FITTED;
footings never pooled. No a0 enters the Boltzmann step; the a0-dependent row is the L180 growth
kernel and is reported per footing. Criteria `FROZEN_CRITERIA.md` committed first and alone
(`255f94e55d`); the result commit is on top.

## 0. The word

**Q-A = FAIL (C1 NO VERDICT by control C-Q; L3, K3, K-ISW measured FAIL).
Q-B = B1 FAIL / B2 FAIL / B3 NO VERDICT / B4 FAIL / B5a PASS / B5b NO VERDICT / B6 FAIL.**

| row | measured | threshold | word |
|---|---|---|---|
| **C1** prod vs high, TT | **94.9679 cv** at l = 494 (band medians 0.676 / 3.779 / 53.368) | < 0.1 | **NO VERDICT** — control C-Q measures the projection's quadrature at **5.290e-02** against its frozen 2e-02 |
| **L3** damping envelope, l_max = 2100 | corr **0.9548**, `l_D` fit **inf** (`D_l` = 6574 at l = 800, 25516 at 1500, 64618 at 2000 against CAMB's 2520 / 689 / 232), analytic `l_D` 702.5 | corr >= 0.98, `l_D` > 400 | **FAIL** |
| **K3** Poisson residual | **5.5816e-03** (the predecessor's own instrument, subhorizon columns k = 0.05, 0.1; superhorizon max 4.934e-02) | <= 1e-3 | **FAIL** |
| **K-ISW** l = 2..15 | corr **0.94688**, mean ratio **1.70378** (code 1753 -> 1367 against CAMB 1048 -> 848) | corr >= 0.95, ratio [0.8, 1.2] | **FAIL** |
| **B1** TE | corr **0.64393** over l = 20..500 | >= 0.90 | **FAIL** |
| **B2** EE | corr 0.91432, geometric amplitude ratio **87.02** over l = 100..400 | corr >= 0.90, ratio [0.8, 1.2] | **FAIL** |
| **B3** C_l^phiphi | corr **0.99132**, geometric amplitude ratio **0.01277** over l = 100..1000 | corr >= 0.95, ratio [0.8, 1.2] | **NO VERDICT** — control C-PP measures the phi-phi normalisation at mean ratio 0.00054 against its 1e-3 line |
| **B4** P(k) + BAO wiggles | max \|P/P_CAMB - 1\| = **0.16122** over k = 0.02..0.20; wiggle amplitude ratio **1.94851**; k_peak ratio 0.99249 | 0.15 / [0.8, 1.2] / 0.02 | **FAIL** (two of three) |
| **B5a** S8 (GR; both footings identical) | code/CAMB = **1.03193** (sigma8 0.821054 vs 0.795652 over the common range; the record's full-range S8 = **0.861842**) | <= 0.05 | **PASS** |
| **B5b** the record's L180 growth kernel | `sigma8_F/sigma8_L` = **1.010906 (canonical) / 1.015448 (alt)**, `S8_F` = **0.871241 / 0.875156** | control C-G, 0.001 | **NO VERDICT** (C-G misses by 0.00118 / 0.00186) |
| **B6** DESI DR2 BAO | **chi^2/dof = 2.8777** (34.5319 / 12), max \|pull\| 2.864 | <= 1.5, <= 3 | **FAIL** |

The three things the lane actually delivers, in order of weight:

1. **The record's `C_l` floor was mis-scaled by 7.42826.** `QW6_BOLTZ3_RECONCILE/qw6_b3_checks.py`
   lines 244/249 convert the code's dimensionless `C_l` to uK^2 by `1e12`; the correct factor is
   `T_CMB^2 = (2.7255e6)^2 = 7.42826e12`. Every `D_l`, every code/CAMB ratio and the K-ISW mean
   ratio in QW5_BOLTZ2 and QW6_BOLTZ3 is therefore understated by exactly 7.42826. Corrected, the
   predecessor's committed `D_2` is **5858.4** (printed 788.7) and its ratio at l = 2 is **5.5910**,
   not 0.753; its K-ISW mean ratio is **6.25**, not 0.841. The predecessor's reading — "the low-l
   level is 25 % low, the acoustic region 4-5x low" — is **inverted**: the engine came out **5.6x
   HIGH at l = 2**. (Control C-U; an arithmetic identity on the predecessor's own committed JSON.)
2. **The Doppler term was folded wrong, and repairing it moved the low-l level by 3.3x.** The
   predecessor folds `int d eta S1 j_l'` into `int d eta (dS1/deta) j_l / k` with a **minus** sign;
   the exact algebra gives **plus** (verified to 4e-15 on a uniform grid at k = 1e-3, 1e-2, 0.05,
   0.1 and l = 2, 100, 200). Replacing the folding by the exact recurrence
   `j_l' = [l j_{l-1} - (l+1) j_{l+1}]/(2l+1)` — no `1/k`, no boundary term — moves `D_2` from
   **5.72x** (twin T1, the predecessor's form: 6000.0) to **1.673x** CAMB (1755.6) and puts the
   first acoustic peak back at **l = 221**, the CAMB position (twin-cost projections put it at 260,
   which is where the predecessor's `l_peak = 260` came from).
3. **The beyond-TT rows are measured for the first time with exact numbers**: TE, EE,
   `C_l^phiphi`, `P(k,z=0)` with its BAO wiggles, `S8` on both footings, and the record's own
   background against the twelve DESI DR2 BAO distances. One passes, five fail, three are
   no-verdict or fail — and every failure is located to a named mechanism (section 6).

**The engine is not a delivered Boltzmann solver.** After the repair its TT is 1.673x CAMB at
l = 2, 1.127x at l = 60, 1.152x at l = 100, 1.375x at l = 221 and 1.894x at l = 500: a
scale-dependent **amplitude** excess (1.29-1.38 in amplitude), not a phase error.

## 1. What was built (and what was not changed)

Three repairs, each frozen in `FROZEN_CRITERIA.md` section 5 before the graded runs, each with a
twin that must bite:

- **P1 — the Doppler form and sign** (`qw8_proj.py`). The by-parts folding is replaced by the exact
  Bessel-derivative recurrence on the same `j_l`. Twin T1 restores the predecessor's folding (form
  **and** sign: shift 11.4233 cv), twin T2 flips the sign alone (5.8201 cv).
- **P2 — the Weyl potential on the line of sight** (`qw8_engine.SolverW`): `W = Phi + Psi` stored
  with the four temperature sources, so `C_l^phiphi` comes from the same trajectory:
  `Delta_l^phi = -2 int d eta (chi*-chi)/(chi* chi) (Phi+Psi) j_l(k chi)`, `chi* = eta0 - eta_rec`.
- **P3 — the P(k) readout** (`qw8_engine.phase2_all`, `qw8_pk.py`): `delta_c(k, eta0)` from the
  record's own matter sector for **every** k up to 0.22 (the predecessor's phase 2 freezes
  k > 0.02), then `P(k) = (2 pi^2/k^3) Delta_zeta^2(k) delta_c(k,eta0)^2`, `sigma8` by an 8/h Mpc
  top-hat, `S8 = sigma8 sqrt(Omega_m/0.3)`.

**Not changed**: the record's published equations (the repair lives in this lane's modules over
verbatim copies of the predecessor), the recombination, the background, the potential algebra, the
initial conditions, the phase-1 truncation at `eta_rec + 100 Mpc`, the K3 instrument, and the
tight-coupling switch mechanism. Nothing in the record was edited.

## 2. The settings (frozen) and the engine's own rows

Production N_k = 120, l_max = 500, tcl = 2.0, dtmax = 0.2, n_ref = 16: 174 s, 5643 steps.
High N_k = 240, l_max = 700, tcl = 6.0, dtmax = 0.1. L3 N_k = 120, l_max = 2100: 593 s.
Twin cost line N_k = 60, l_max = 350, dtmax = 0.5, n_ref = 8.

| inherited row | measured | line | word |
|---|---|---|---|
| R1 z_rec | **1089.34022** vs 1090.0334067 (6.36e-04) | <= 0.02 | PASS |
| R2 r_s | **144.29545 Mpc** vs 144.20504364 (6.27e-04) | <= 0.05 | PASS |
| l_A | 301.68 (CAMB 301.8657) | reported | — |
| eta_rec | 280.21157 Mpc | reported | — |

## 3. Q-A: the four frozen TT lines

**C1 — NO VERDICT at 94.9679 cv (l = 494).** Two separate facts. First, the measurement itself:
the prod/high pair disagrees by 50x more than the frozen line at the top of the band (TT at l = 300:
6207.4 vs 12016.5; at l = 500: 4614.0 vs 23566.2), and the predecessor's 40.4271 was **better** —
because its Doppler carried a `1/k` amplification which at the high l where C1 is decided
(k ~ 0.036 /Mpc) dominated both spectra with the same projection noise. The exact recurrence
removes the amplification and exposes the real high-l disagreement, which is the predecessor's own
located step (the `O(1/Gamma^2)` switch seeding and the high-l hierarchy truncation). Second, the
row is not readable anyway: control C-Q measures `|dD_l|/D_l` between n_ref = 16 and 32 at
**5.290e-02** against its frozen 2e-02 line, and a failing control makes the row it guards
NO VERDICT. Both facts are reported; neither is repaired.

**L3 — FAIL.** The dedicated l_max = 2100 run gives `D_l` = 6574 (l = 800), 8062 (1000), 11071
(1100), 12163 (1300), 25516 (1500), 23863 (1800), 64618 (2000), 70673 (2100) against CAMB's
2520, 1064, 1213, 727, 689, 358, 232, 208: the envelope does not have the damping shape, the fit
returns `l_D = inf`, and the correlation of `ln D_l` with the fitted line is 0.9548 against 0.98.
The analytic `l_D` from the frozen formula `k_D^-2 = (16/15) int_0^{eta_rec} d eta/tau'` is
**702.5** (the predecessor printed 700.6). The code's tail is 2.6x CAMB at l = 800 and 279-341x at
l = 2000-2100 — the same amplitude excess as the acoustic region, growing, plus the high-l
aliasing the predecessor named.

**K3 — FAIL at 5.5816e-03** (line 1e-3), measured by the predecessor's own instrument on its own
engine (`qw6_b3_checks.k3_constraint`, verbatim in this lane): the (0-0)-carried `Phi` and the
(0-i) algebraic substitute differ by 0.56 % on the subhorizon columns. Unchanged by anything in
this lane, because the state evolution is unchanged (the Doppler lives in the projection).

**K-ISW — FAIL.** corr 0.94688 against 0.95 (just short) and mean ratio 1.70378 against
[0.8, 1.2]. The code's `D_l` falls monotonically 1753 -> 1367 over l = 2..15 while CAMB rises
1048 -> 822 -> 848: the repaired engine has no low-l ISW plateau. Relative to the predecessor's
printed 0.717/1.115, the true comparison is 0.717/6.25 -> 0.947/1.70 (the 1.115 was the unit
error divided out, D2).

## 4. Q-B: the cosmology beyond TT

**B1 TE — FAIL.** corr = 0.64393 over l = 20..500 (line 0.90). The measured `D_l^TE` is
-211.97 / -863.00 / -823.47 / -129.55 at l = 100 / 200 / 221 / 300 against CAMB's
-22.98 / -15.58 / +14.66 / +117.66: the code's TE is an order of magnitude too large and
**sign-opposite in the acoustic region**. TE is the cross-correlation of the monopole and the
polarization quadrupole, so this is not a normalisation: the polarization sector's phase relative
to the (now correctly phased) temperature sector is wrong.

**B2 EE — FAIL.** corr = 0.91432 passes its 0.90 line; the geometric amplitude ratio over
l = 100..400 is **87.02** against [0.8, 1.2]. `D_l^EE` at l = 300 is 366.7 against CAMB's 9.005
(40.7x); the excess grows with l. The E-mode source `0.75 sqrt((l+2)(l+1)l(l-1)) int g Pi j_l/x^2`
is inherited unchanged; the E sector was explicitly "left exactly as published" by
`QW6_BOLTZ3_RECONCILE` and this lane inherited that scope choice (D6).

**B3 C_l^phiphi — NO VERDICT.** The code's φφ correlates with CAMB's at **0.99132** but its
amplitude is **0.01277** of CAMB's over l = 100..1000 (78x low): `D_l` = 3.428e-08 (l = 2),
2.170e-11 (100), 7.360e-16 (300), 1.636e-16 (500) against CAMB's 8.622e-09, 1.060e-11, 4.375e-13,
8.222e-14. Two causes, both measured: (i) the **physical** one — the engine freezes every column
with k > K_SPLIT = 0.02 after `eta_rec + 100 Mpc`, and the lensing kernel is dominated by late-time
`(Phi+Psi)` at k ~ 0.02-0.2, i.e. exactly the frozen columns (harmless for the TT ISW, fatal here);
(ii) the **instrumental** one — control C-PP feeds CAMB's own Weyl through this lane's integral and
recovers only mean ratio 0.00054 of CAMB's `C_l^phiphi`, so the integral's normalisation is not
certified either. Per the frozen rule the row is NO VERDICT, and the physical location stands as
the named open step.

**B4 P(k) and its BAO wiggles — FAIL.** Against CAMB's linear `P(k,z=0)` at the same cosmology:
max |ratio - 1| = **0.16122** over k = 0.02..0.20 (line 0.15); the BAO wiggle amplitude ratio is
**1.94851** (line [0.8, 1.2]); the wiggle peak-position ratio is **0.99249** (passes). The wiggles
are at the right place — the record's own transfer carries the BAO scale to 0.75 % — but the
broad-band power is 16 % high and the residual wiggle contrast is about twice CAMB's (contaminated
by the broad-band tilt, DEPARTURES D9). `sigma8` over the common range 0.003-0.22 /Mpc (89.60 % of
CAMB's full-range variance): code **0.821054**, CAMB **0.795652**.

**B5a S8 — PASS.** code/CAMB = **1.03193** (line 0.05) on the common range. The record's own
full-range `S8 = sigma8 sqrt(Omega_m/0.3)` = **0.861842** (`sigma8 = 0.840577`,
`Omega_m = 0.3153706`), identical on both footings. `P(k)` is the record's ΛCDM transfer to 3.2 %
in amplitude, 16 % in power.

**B5b the record's L180 growth kernel — NO VERDICT.** Recomputed in-lane from
`G_eff/G = nu(x)`, `nu = 1/(1-exp(-sqrt(x)))`, `x = cH(z)/a0` on the B2 flat background:
`sigma8_F/sigma8_L` = **1.010906 (canonical 9.3603e-11) / 1.015448 (alt 1.1312e-10)**;
`S8_F` = **0.871241 / 0.875156** (full-range GR x the kernel), range-limited 0.824677 / 0.828383.
Control C-G's frozen target was `1.00973 / 1.01359` and it misses by 0.00118 / 0.00186 against
0.001, so the row is NO VERDICT (D10). The miss is the **background**, not the kernel (`nu(cH0/a0)` =
1.0763 reproduces the record's 1.07589 to 4e-5): the record's committed ratios are on the
`QW5_QCD_DE_JOIN` arm background, this lane's on the B2 flat ΛCDM. The direction is not in doubt
and is the physically relevant one: the kernel **raises** `S8` by 1.1 % (canonical) / 1.5 % (alt)
relative to GR, i.e. it **worsens** the S8 tension rather than easing it.

**B6 DESI DR2 BAO — FAIL.** The record's own background (`H0 = 67.40783`, `Omega_m = 0.31537064`,
flat) and its own `r_d = 146.86505 Mpc` against the twelve transcribed DESI DR2 distances give
**chi^2 = 34.5319 over 12 = 2.8777** (line 1.5), max |pull| 2.864 (passes). The per-bin table
(`qw8_bao.out`) shows the pattern: `D_M/r_d` 0.5-2 % low, `D_H/r_d` 2-4 % **high** at z = 0.5-0.93
(LRG1 22.756 vs 21.863 +- 0.425, chi^2 4.74; LRG2 20.183 vs 19.455 +- 0.330, chi^2 15.23). The
prediction was cross-checked against CAMB's own background at the same parameters (identical to
four decimals), so this is a statement about the **B2 fit**, not about the law: a0 does not enter
the background at all. It is the same direction and size as the published DESI DR2 preference for
evolving dark energy, and the record's own DE-evolving branch (`QW5_QCD_DE_JOIN`, CPL `w0 = -0.752,
wa = -0.86`) is the natural next test — named in section 8, not run here.

## 5. Twins and controls

**Twins — 6 of 6 fail on content** (twin cost line, N_k = 60, l_max = 350, n_ref = 8; the statistic
is the C1-type shift in cv units against the repaired baseline):

| twin | what it removes | statistic | fails |
|---|---|---|---|
| T1 | the predecessor's by-parts Doppler (form and sign) | **11.4233 cv** at l = 21; `D_2` 6000.0 vs 1755.6 | yes |
| T2 | the Doppler sign alone | **5.8201 cv** at l = 95; `D_2` 407.3 | yes |
| T3 | the published monopole `-Psi'` | **8.0278 cv** at l = 350; `D_2` 3022.7 | yes |
| T4 | the factor 3 reverted in l = 0 (inherited mutation) | **8.6346 cv** at l = 349 | yes |
| T5 | the lensing kernel halved (`W -> W/2`) | mean `C_l^phiphi` ratio **0.250000** (expected 0.25) | yes |
| T6 | the P(k) growth scaled by 1.05 | `S8` ratio 1.03193 -> 1.08352, 0.08352 vs the 0.05 line | yes |

**Controls** (`controls/controls.out`):

| control | measured | line | word |
|---|---|---|---|
| **C-U** the unit identity | predecessor `D_2` prints 788.7; x 7.42826 = 5858.4; /CAMB = **5.5910** | 5.59 +- 0.5 % | **PASS** |
| **C-B** K1 no-op (same settings twice) | **0.000e+00** | <= 1e-10 | **PASS** |
| **C-F** Bessel evaluator vs scipy | **1.129e-10** over l = 2..2100 | <= 1e-8 | **PASS** |
| **C-Q** quadrature n_ref 16 vs 32 | **5.290e-02** | <= 2e-02 | **FAIL** -> C1 NO VERDICT |
| **C-PP** lensing normalisation (CAMB's Weyl through this lane's integral) | mean ratio **0.00054**, corr 0.88444 | 1e-3 in the mean | **FAIL** -> B3 NO VERDICT |
| **C-Z** footing identity | **0.0 exactly** over TT/TE/EE/PP (twinbase canonical vs footalt alt) | must be 0 | **PASS** |
| **C-R** recombination rows | z_rec 6.36e-04, r_s 6.27e-04 | 0.02 / 0.05 | **PASS** |
| **C-G** growth kernel | 1.010906 / 1.015448 vs 1.00973 / 1.01359 | 0.001 | **FAIL** -> B5b NO VERDICT |

## 6. First kill, in plain words — where the residual is, and what it is not

**It is not the phase.** After P1 the production TT peaks at **l = 221**, the CAMB position, and
TT's first three extrema agree in order with CAMB's. The predecessor's `l_peak = 260` (which failed
the inherited L2 row) was the N_k = 60 / n_ref = 8 projection, not the physics (D5).

**It is not the primordial amplitude.** The same trajectory gives `P(k)` 3.2 % high in amplitude
while it gives TT 67 % high at l = 2. A common `A_s` or `zeta` error cannot do both, so the excess
is in the photon sector.

**It is an acoustic amplitude excess of 1.67-1.89 in `D_l` (1.29-1.38 in amplitude), growing with
l.** Candidates in the order the measurements point: (1) the visibility function's width against
Silk damping — the excess grows exactly where the damping should be cutting the spectrum; (2) the
`(0-i)` constraint is not enforced anywhere (K3 = 5.58e-3 measures a 0.56 % potential
inconsistency at recombination, a per-cent-level acoustic source error); (3) the switch seeding at
`O(1/Gamma^2)`, which C1 shows is still 50x too large at l = 494.

**TE's sign flip is the sharpest remaining single fact.** `D_l^TE` at l = 221 is -823.47 where CAMB
is +14.66. TT's peak is in the right place, so the temperature phase is approximately right and the
**polarization quadrupole's** relative phase is wrong by ~pi. The E-sector's `l = 0, 1` equations
were never brought into the repaired normalisation: `E_0'` still carries `-dPhi` where the repaired
temperature monopole carries `+dPhi`, and `E_1'` still carries `k Psi` where the repaired photon
dipole carries `k Psi/3`. That is the same defect the TT monopole had, unrepaired, in the sector
the predecessor scoped out — and it is a one-line test away from being settled (section 8 item 1).

**The lensing potential's amplitude is one freeze away from being testable.** The code's
`C_l^phiphi` shape matches CAMB's (corr 0.99); only the late-time Weyl evolution for k > 0.02 is
missing, because the engine freezes those columns (D7). The repair is a re-run, not a
re-derivation.

## 7. Hypotheses printed

Every number above depends on: the record's B2 fit (`h = 0.6740783101172539`, `omega_b =
0.022356930725653812`, `omega_c = 0.12094167604861616`, `ln(1e10 A_s) = 3.0752412883011813`,
`n_s = 0.9670711462125764`, `tau = 0.06970882556368713`) from
`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` (pin 215ea5a09c);
`T_CMB = 2.7255 K`, `N_eff = 3.046`, `Y_p = 0.24` (stated, not fitted); flat FRW; GR; massless
neutrinos; the predecessor's recombination (fudge 1.125, Saha-Peebles switch z = 1600, tanh width
20); its line of sight `S_T = g(Theta_0+Psi) + e^-tau(Phi'+Psi') + 3 g Theta_1`, `S_E = g Pi`; the
late-time truncation at `eta_rec + 100 Mpc` (radiation kept for k < 0.02); the R1/R2 repairs of
`qw6_b3_correction.py`; this lane's P1 (Doppler by recurrence), P2 (Weyl on the line of sight) and
P3 (matter readout for all k); the projection's Miller Bessel with the clip at +300 and the k-axis
blocked in four; the `T_CMB^2 = 7.42826e12` unit convention of FROZEN_CRITERIA section 0. **No a0
enters any of it**: the two footings are bit-identical on every CMB row (C-Z = 0.0 exactly), and
the only a0-dependent numbers in this report are the B5b kernel values, printed per footing and
never pooled. The CAMB reference is CAMB 1.6.6 at the same parameters (local build, no network;
`qw8_cambref.py` reproduces the predecessor's `camb_ref.out` to the printed digits).

## 8. Remaining open steps (named for the next wave)

1. **The E sector's normalisation** (TE's sign flip, EE's 87x amplitude). Bring `E_0'`/`E_1'` into
   the repaired normalisation (`+dPhi`, `k Psi/3`, and check the `sqrt6 tau' Pi` source sign against
   CAMB's own `E_2`), then re-grade B1/B2. Highest-value repair left: TT's phase is already right.
2. **The k > 0.02 phase-2 freeze** (B3's 78x, and the C-PP normalisation). Evolve every k to `eta0`
   with the matter RHS and store `W = Phi + Psi`; one re-run of each setting, no new physics. Close
   C-PP by calibrating the phi-phi integral against CAMB's `get_time_evolution` output with the
   primordial amplitude divided out (the control's 0.00054 is the double-counting signature, not a
   physics statement — that has to be settled before B3 can be read at all).
3. **The acoustic amplitude excess** (1.67-1.89 in `D_l`). Candidates in section 6; the decisive
   instrument is a state-versus-state comparison of `(Theta_0, Theta_1, Phi, Psi)` against CAMB's
   `get_time_evolution` at k = 0.001, 0.01, 0.05, 0.2 (started in this lane's development, not
   committed).
4. **C1's high-l tail** (94.97): the switch seeding at second order and the hierarchy truncation,
   the predecessor's items 1-2, now unmasked by the Doppler repair.
5. **K3's `(0-i)` constraint**: enforce it instead of comparing a carried `Phi` against an algebraic
   substitute in a different equation.
6. **The DE-evolving background** (B6): `QW5_QCD_DE_JOIN`'s CPL `(w0 = -0.752, wa = -0.86)` and its
   `a0(z)`. Re-grading B6 on the CPL background is the honest test of whether the 2.88 is the B2 fit
   or the dark energy.
7. **The wiggle-amplitude metric** (B4's 1.949): the peak-to-trough of `ln(P/P_smooth)` is
   contaminated by the broad-band tilt; a cross-correlation of the residuals is the cleaner
   statistic.
8. **The E-mode and lensing anchors**: Planck PR4 / ACT-DR6 / SPT-3G TE, EE and `C_l^phiphi` band
   powers are not transcribed anywhere in the record, so B1-B3 are graded against CAMB (the
   same-model reference), not against the sky.

## 9. Files

`FROZEN_CRITERIA.md`; `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`; the engine as verbatim
predecessor copies (`qw5_tc_recomb.py`, `qw5_tc_rhs_core.py`, `qw5_tc_scheme.py`,
`qw5_tc_solve_core.py`, `qw6_b3_correction.py`, `qw6_b3_proj.py`, `qw6_b3_engine.py`,
`qw6_b3_checks.py`) plus this lane's `qw8_correction.py` (the T3 switch), `qw8_proj.py` (P1, P2 and
`bessel_check`), `qw8_engine.py` (P2, P3), `qw8_pk.py` (P3, sigma8, S8, the growth kernel),
`qw8_bao.py` (DESI DR2), `qw8_cambref.py` (the CAMB reference), `qw8_run.py`, `qw8_lines.py` (the
grader); captures `camb_ref.json`, `qw8_{prod,high,L3,K1_repeat,twinbase,footalt}.json`,
`qw8_prod_los.npz`, `qw8_pk.json`, `qw8_pk.out`, `qw8_bao.json`, `qw8_bao.out`, `qw8_lines.out`,
`QW8_BOLTZ4_CLOSURE_results.json`, `twins/run_twins.py` + `twins/run_twins.out` + `twins/twins.json`,
`controls/run_controls.py` + `controls/controls.out` + `controls/controls.json`.
Scratch (`_scratch/`) is not committed. No absolute repo paths in the committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
