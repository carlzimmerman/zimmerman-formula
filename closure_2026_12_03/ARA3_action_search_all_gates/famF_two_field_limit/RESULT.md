**FAMILY F (AeST m_x -> 0 / TeVeS two-field limit carrying nu_RAR), canonical AND alt: G0 PASSES | G1 FAILS (every healthy member: 6.13x / 6.89x Park at the one-field end f_G -> 0, rising monotonically to 22.0x / 27.3x at f_G = 0.96) | G2 PASSES for f_G <= 0.5, FAILS for f_G >= 0.8 | G3 NOT EVALUATED | G4 PASSES (AeST) / FAILS (TeVeS) | G5 PASSES | G6 NOT EVALUATED | G7 PASSES | G8 FAILS for f_G >= D_min = 0.96755 (the brief's f_G = 1 included; H2), NOT EVALUATED below (H2 PASSES, H1/H3 not computed) | G9-G15 NOT EVALUATED. DECIDING GATE: G1 (both footings, every member with a healthy kinetic function); members with f_G >= 0.96755 die at G8.**

# ARA3 family F -- the two-field limit: result

> The Gaia DR4 wide-binary fit carried NO registered label when this was written. G2 is scored against the registered
> band only; the DR4 r_b numbers below are POST HOC information (statistical errors only, no registered weight), never a
> gate. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. This lane adopts nothing. Nothing here was
> committed. Words are PASSES / FAILS / NOT EVALUATED; nothing is "confirmed".

## The answer in four sentences

1. The brief's claim holds: with Phi_hat exactly Newtonian (f_G = 1), the scalar must carry z(y) = y/(e^sqrt(y) - 1).
   That function peaks at y* = 2.53964, z* = 0.64761 (s* = sqrt(y*) = 1.5936243 is the root of s = 2(1 - e^-s)). Above
   the peak no single-valued kinetic function exists and the operator is not elliptic (1 + L < 0).
2. The claim does not close the family. AeST's own coupling f_G (G_N = G_hat/f_G; Skordis & Zlosnik's
   f_G = lambda_s/(1 + lambda_s); TeVeS's Xi/(Xi + k/4pi)) gives u(y) = y(nu - f_G). That is single-valued and elliptic
   for every y iff f_G < D_min = min_y d(y nu)/dy = 0.9675525 (at y = 6.634). These members carry nu_RAR EXACTLY for an
   isolated spherical system: zero departure at wide-binary accelerations and in the Solar System.
3. Every such member fails the Solar-System quadrupole worse than one-field AQUAL. Q2 rises monotonically with f_G, from
   ARA2's 6.13x / 6.89x at f_G -> 0 (the one-field limit, a dead class) to 22.0x / 27.3x at f_G = 0.96. The scalar sees
   only part of the Galactic field (u_e = 0.66 a0 against x_e = 1.90 a0 at f_G = 0.96), sits deeper in its own nonlinear
   regime, and responds far more anisotropically (L_e = 0.37 -> 3.37).
4. The wide-binary boost falls as f_G rises. Through the registered Amendment-10 mapping (pinned exactly at f_G = 0), the
   member's band overlaps the registered band for f_G <= 0.5 and lies below it for f_G >= 0.8. No member passes G1, so
   the trade does not open in this family.

## (i) The quasi-static equations, from the sources (`famF_derive.py`, 5/5 checks; twin D1 caught)

- **AeST, m_x -> 0** (Mistele 2024, arXiv:2305.07742, eqs. 1, 3, 4, 31, 33a,b). This lane derived the equations
  symbolically from the quasi-static action (eq. 1), taken static, with the ghost-condensate mass term dropped
  (r << 1/m) and curl A -> 0 forced by the curl term's coefficient Q0^2/m_x^2:
  - lap(Phi - alpha) = 4 pi G_N f_G rho
  - div[mut(|grad alpha|/a0) grad alpha] = 4 pi G_N f_G rho
  - mut = J'(|grad alpha|^2); test bodies feel Phi = Phi_hat + alpha.
- **TeVeS** (Bekenstein 2004, astro-ph/0403694, eqs. 53, 58, 62, 66):
  - Phi = Xi Phi_N[G] + phi, and div[mu(k l^2 |grad phi|^2) grad phi] = k G rho.
  - G_N = (Xi + k/4pi) G, which is the two-field form with f_G = Xi/(Xi + k/4pi).
  - The carried law needs mu = (1 - f_G)/(nu - f_G). That lies inside TeVeS's static branch 0 < mu < 1.
- **Spherical reduction.** Phi_hat carries f_G g_N and alpha carries a0 u, with mut(u) u = f_G y. Carrying nu exactly
  needs u = y(nu - f_G).
- **Ellipticity.** The eigenvalues are mut and d(mut u)/du = f_G/(du/dy). The operator is elliptic iff du/dy > 0.

## (ii) The claim (`famF_kernel.py`, 8/8 checks; twins K1, K2 caught)

- **f_G = 1.**
  - z increases on y < y* and decreases on y > y*: one turning point, proven via h(s) = 2(1 - e^-s) - s, which is
    concave and has exactly one positive root.
  - Every u in (0, z*) is produced twice. For example, u = 0.5 arises at y = 0.549 and at y = 8.081, so mut would have to
    equal both 1.10 and 16.2.
  - 1 + L = +60.7 at y = 2.4 and -54 at y = 2.7. It stays negative everywhere above y* (= r < 0.63 r_M around every mass,
    the whole Solar System included).
  - Theorem (mean value): any f_G = 1 member whose scalar force vanishes at high acceleration loses ellipticity
    somewhere. nu_RAR's does vanish (u ~ y e^-sqrt(y)).
- **General f_G.** du/dy = D(y) - f_G, and D dips below 1 because D -> 1 - e^-s(s/2 - 1) for s > 2. The region where
  ellipticity is lost (y-band where du/dy < 0):

  | f_G | non-elliptic band in y |
  |---|---|
  | 0.97 | 4.96-9.21 |
  | 0.98 | 3.56-15.5 |
  | 0.99 (Mistele's illustration) | 2.94-25.4 |
  | 0.99762 (Bekenstein's k = 0.03) | 2.62-48.3 |
  | 1 | y > 2.5396 |

  Healthy carrying needs TeVeS k/Xi > 0.4214, or AeST lambda_s < 29.8.

## (iii) The nearest healthy member and how far it departs

- **f_G < D_min.** The kinetic function is single-valued and monotone. 1 + L stays in [1, 3.6] at f_G = 0.9 and
  [1, 17.3] at f_G = 0.96. Mistele's limits (5a) mut -> f_G u and (5b) mut -> f_G/(1 - f_G) hold.
  - The spherical law IS nu_RAR: zero departure at y = 0.1-10 and in the Solar System, where the monopole anomaly is
    ARA2's e^-sqrt(y). Checked numerically: the FV solver's control C6, and V2 of the spectral solver (within 0.5 %).
  - The members differ from Arm A only through the external-field effect, below.
- **f_G = 1, nearest elliptic member** (running-maximum envelope u_h = max_{y'<=y} u).
  - Force departure: 0 for y <= 2.54, +0.08 % at y = 3, +0.88 % at y = 5, +1.97 % at y = 10.
  - It leaves a constant extra pull z* a0 = 6.06e-11 / 7.33e-11 m/s^2 at every planet: 8.7e3x / 1.05e4x the Saturn S2
    bound and 4.3e4x / 5.2e4x the Mars bound.
  - Any elliptic f_G = 1 member that carries nu_RAR at even one y in 0.1-10 leaves at least 3.6e3x / 4.3e3x the Saturn
    bound.
  - This is the nu_RAR version of the record's CT2 theorem T2.

## G1 -- Solar-System quadrupole

Sources: `famF_q2_two_field.py` (FV Newton; controls C1-C6 PASS) and second calculation in `famF_gammav.py` (spectral).

Setup: Park 2026 two sigma, 5.2e-27 s^-2; primary field 1.778e-10 m/s^2; the Galactic field is split by the record's
closure inversion (= Mistele eq. 52).

| f_G | \|q_zz\| canonical / alt | \|Q2\| / Park, canonical / alt | spectral \|q_zz\| (2nd calc) | word |
|---|---|---|---|---|
| 0 (one-field limit) | 0.2705 / 0.2289 | 6.13 / 6.89 | 0.2696 / 0.2283 | FAILS |
| 0.30 | 0.2941 / 0.2517 | 6.67 / 7.58 | -- | FAILS |
| 0.50 | 0.3238 / 0.2804 | 7.34 / 8.45 | 0.3227 / 0.2796 | FAILS |
| 0.70 | 0.3874 / 0.3414 | 8.78 / 10.28 | -- | FAILS |
| 0.80 | 0.4586 / 0.4094 | 10.40 / 12.33 | 0.4572 / 0.4084 | FAILS |
| 0.90 | 0.6360 / 0.5785 | 14.42 / 17.43 | 0.6344 / 0.5773 | FAILS |
| 0.95 | 0.8874 / 0.8207 | 20.12 / 24.72 | 0.8860 / 0.8199 | FAILS |
| 0.96 | 0.9712 / 0.9047 | 22.02 / 27.25 | 0.9707 / 0.9048 | FAILS |

- **Validation.** Two independent solvers agree within 0.4 % on every member.
  - The spectral solver runs at the pipeline's a0 = 9.36e-11 / 1.13e-10, so eta differs by 0.03-0.13 %.
  - C2: f_G = 0 reproduces ARA2's 0.2705 / 0.2289.
  - C3: the rescaled and direct code paths agree to 1e-11.
  - C4: f_G = 0.96 at half resolution moves 0.25 %, at 1.5x resolution 0.03 %.
  - C5: moving the outer boundary to 3000 r_M changes it by 0.01 %.
  - C1: a linear scalar gives 0.
- **Other external fields.** At 2.078e-10 and 2.32e-10 every ratio is larger: up to 23.5x / 29.9x.
- **Split sensitivity** (`famF_q2_split_sensitivity.out`, information). Mistele's axisymmetric-Galaxy factor f = 0.963 on
  the scalar's share gives 7.09x / 8.14x at f_G = 0.5 and 13.8x / 16.7x at f_G = 0.9. The bracket 0.90-1.05 gives
  6.66x-18.4x. The word does not change.

## G2 -- wide binaries

Sources: `famF_gammav.py`, a copy of Amendment 10's mapping. Pin E3: at f_G = 0 it reproduces 1.1614 / 1.1814 /
1.1917 / 1.2267 exactly.

| f_G | canonical [FLOOR, TOP] (band 1.1614-1.1814) | alt [FLOOR, TOP] (band 1.1917-1.2267) | G2 (rule: intersects the band on both footings) |
|---|---|---|---|
| 0 | [1.1614, 1.1814] | [1.1917, 1.2267] | PASSES |
| 0.50 | [1.1514, 1.1664] | [1.1842, 1.2142] | PASSES |
| 0.80 | [1.1414, 1.1539] | [1.1667, 1.1892] | FAILS (below) |
| 0.90 | [1.1264, 1.1414] | [1.1542, 1.1792] | FAILS |
| 0.95 | [1.1164, 1.1289] | [1.1467, 1.1692] | FAILS |
| 0.96 | [1.1139, 1.1264] | [1.1442, 1.1667] | FAILS |

- **The rule.** It was written into the script before the first G2 number was computed. The strict reading ("both grades
  inside") is printed beside it. At f_G = 0 the strict reading prints FAILS only because 1.1614 - 1.1614 rounds below
  zero in floating point; that member is Arm A itself.
- **Near the edge.** The f_G = 0.8 alt top sits 0.0025 below the band floor, inside the estimator's +-0.01 seed grade.
- **The trade.** Every member that keeps the boost has Q2 >= 6.13x.

## Gates read from the sources (PROVISIONAL)

- **G4:** AeST PASSES. The tensor sector is as in GR (Skordis & Zlosnik 2021, eq. 13).
- **G4:** TeVeS FAILS. Tensor and light cones differ (Bekenstein eq. 147); excluded by GW170817 (Boran et al. 2018,
  arXiv:1710.06168; Skordis & Zlosnik 2019, arXiv:1905.09465).
- **G5:** PASSES for both. AeST has Psi = Phi (eq. 6); in TeVeS lensing uses the dynamical Phi (Bekenstein eqs. 109, 116).
- **G7:** PASSES. No particle species (ARA1).
- **G3:** NOT EVALUATED. S2 is ARA2's spherical law, about 1e-361 at Saturn. S1 has gamma = 1 from Psi = Phi, but beta
  is not derived.
- **G8, f_G < D_min:** NOT EVALUATED. H2 is computed and PASSES. H1 and H3 are not computed here. The literature and
  record: Skordis & Zlosnik's quadratic action is ghost-free for 0 < K_B < 2, lambda_s > 0, K2 > 0, with a Jeans-like
  omega = 0 mode below about mu; the record's FC_AEST flags a superluminal c_s at Solar-System scales.
- **G6, G9-G14:** NOT EVALUATED.
- **G15:** NOT EVALUATED, by rule.

## POST HOC information only (coordinator's addition; ARA5's catalogue-pair route, copied; route check R0 PASS)

Measured DR4 r_b, 2-30 kAU in seven bins: +0.031 +0.029 +0.081 +0.063 +0.073 +0.049 +0.104.

| f_G | canonical: r_b per bin, chi2_0 | alt: chi2_0 |
|---|---|---|
| 0 (one-field AQUAL, total-mass) | +0.042 +0.085 +0.128 +0.140 +0.147 +0.148 +0.149, chi2_0 30.6 | 62.3 |
| 0.50 | chi2_0 26.0 | 54.3 |
| 0.80 | chi2_0 17.5 | 39.8 |
| 0.90 | chi2_0 10.5 | 27.7 |
| 0.95 | chi2_0 4.8 | 16.7 |
| 0.96 | +0.026 +0.048 +0.070 +0.082 +0.098 +0.103 +0.111, chi2_0 3.4 | 13.5 |

- The contamination factor c pins at 1 in every row.
- ARA5's QUMOND Arm A gives 37.5 / 74.5.
- The members whose shape sits nearest the DR4 bins are exactly the ones that fail G1 worst and G2. Statistical errors
  only, no registered weight; this is no support for anything.

## Dedup (FROZEN_CRITERIA section 5)

- **f_G -> 0 / m_x -> infinity:** one-field AQUAL with nu_RAR. This is ARA2 and ARA1 row A1 (Q2 6.13x / 6.89x), dead;
  reproduced here (C2). ARA1 row A6, THE COMPLETION v9 (AeST, one-field, 6.2x / 6.8x QUMOND), is the same class.
- **The record's FC-AeST** (`qwen_claude_field_theory/closure_2026/FC_AEST/STATUS.md`, Aug 2026). It remarked that a
  two-field f_G = 1/2 split "could at most halve" the scalar-channel quadrupole. That is refuted here: f_G = 0.5 RAISES
  Q2 by 20 % / 23 %.
- **FC-AeST's vector-sector lock.** It treats the m_a r << 1 regime as AQUAL, while Mistele places m_x l << 1 in the
  two-field limit. Not resolved here; both limits are computed and both fail G1. Intermediate m_x is not computed.
- **f_G = 1 envelope:** the nu_RAR analogue of CT2 theorem T2 (`complete_theory_2026_11_04/CT2_local_gravity/CT2_REPORT.md`).
- **TeVeS:** the G4 calibration row (ARA1 evidence_B, B2).
- **New class:** the members 0 < f_G < D_min are a class not in the record; computed here.

## Departures and caveats (logged after the fact; each is in the scripts)

- **D1.** ARA2's Picard iteration diverges for the stiff two-field kernels (L up to 16). The FV solver therefore solves
  the same discrete equations by inexact Newton with a line search; at f_G = 0 it gives ARA2's numbers to 4 digits.
- **D2.** In the copied spectral solver, the far-field check V3 (r = 300 r_M, against Mistele eq. 47) reads 0.8-3.0 % for
  f_G > 0, which is above 2 % at f_G >= 0.9. This is NOT convergence: 600 and 1500 iterations and relax 0.53 and 0.25
  agree to 1e-4. After diagnosis, V3 became information for f_G > 0 and was replaced by V3b: the spectral boost against
  the independent FV solver over the wide-binary range 0.2-5 r_M, every angle. V3b agrees within 0.85-1.88 % (tolerance
  2 %, set after one diagnostic run). At f_G = 0, V3 stays a check and passes.
- **D3.** For f_G > 0: Picard relax <= 1.5/max d(mu x)/dx with 600 iterations, plus a Newton polish of the kernel table.
  At f_G = 0 the registered (220, 0.55) and the table are kept verbatim. The Picard change metric stalls at about 1e-3
  at the poles in the registered f_G = 0 run as well; convergence is judged on the boost.
- **D4.** V3a reads 1.7e-4 against 1e-4 at f_G = 0.95 canonical and is left FAILED, so `famF_gammav.py` reports 30/31.
  That member's gamma_v is identical to 4 decimals in a run where it read 4.6e-5.
- **D5.** f_tm(y) is carried over unchanged. This is exact at its QUMOND grade (an identity); stated in the script header.
- **Literature.** Every literature reading is PROVISIONAL (arXiv abs/HTML through a fetch tool).

## Files and reproduce commands

Each command is one line, run from `closure_2026_12_03/ARA3_action_search_all_gates/famF_two_field_limit/`. All of them
take the prefix `OMP_NUM_THREADS=1 nice -n 10 python3 -u -B -W ignore`:

    famF_derive.py > famF_derive.out                      (seconds)    twin: --twin-D1
    famF_kernel.py > famF_kernel.out                      (seconds)    twins: --twin-K1, --twin-K2
    famF_q2_two_field.py > famF_q2_two_field.out          (~15 min)    twins: --twin-F1, --twin-F2 (light controls)
    famF_gammav.py > famF_gammav.out                      (~10 min)    twin: --twin-G1 --fG 0.5 --no-rb
    famF_q2_split_sensitivity.py > famF_q2_split_sensitivity.out   (~4 min, information)
    famF_collect.py > famF_collect.out                    (writes famF_numbers.json; lists clean-run checks and twins)

State at hand-back:
- **Clean runs.** derive 5/5, kernel 8/8, Q2 controls C1-C6 PASS (`famF_q2_two_field.out` rerun on the final script),
  split sensitivity done, gammav 30/31. The one gammav failure is D4, left failed. Because of it `famF_collect.py` exits 1
  by design.
- **Planted twins.** All six are caught:
  - D1 by D1.
  - K1 by A1-A4.
  - K2 by C1 and others.
  - F1 (non-elliptic kernel) by C2, C3 and C6.
  - F2 by C3.
  - G1 by V2 and V3b.
