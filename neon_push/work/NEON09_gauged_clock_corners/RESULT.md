Written by Claude (Opus) as a follow-up to NEON07 on an opening named in round 3 to Gemini's Neon; not Neon's work.

No part of this lane adds a constant to the record's action. The variants carry their own: V1a the Proca mass m_B,
V1b a potential V(B^2), V2 a function f(Q_B), V3 theta, theta(Q_B) or k_CFJ, Q2 the coupling alpha_D (q_B and alpha_B
are NEON07's).

# NEON09 RESULT: the open corners of NEON07 part B, the gauged clock (2026-11-30 UTC)

- Criteria: `CRITERIA.md`, sha256 51f51429ce94090521ff67e8c0645baf464c61039265c8ef71928da3640008eb, frozen
  2026-11-30T02:40:23Z, committed alone (a02e351bdc) before any script or number. Not blind (criteria section 9).
- Amendments: A0 implementation; A1 development faults (POST HOC as to timing); A2 POST HOC after the graded numbers.

Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Nothing here says the data favour the
framework or LCDM.

## 1. Words

**As frozen, every word is NO VERDICT on both footings.** One known answer failed: KA5's second value. This lane gets
4 pi G rho_c0 = 1.9053e-36 s^-2. The frozen value was 1.906e-36, and at 4 digits 1.905 is not 1.906. The frozen
1.906 was copied from AEK1's rounded hand check. AEK1's own computed rho_d0 (`aek1_numbers.json`) is matched to
better than 1e-6 on both footings (A2 item 1). Every other known answer passes and every twin bites. The words below
take AEK1's computed value as the known answer. **That reading is POST HOC.**

| | canonical | alt |
|---|---|---|
| **Lane** (POST HOC reading) | **ZERO CHARGE ROBUST IN THE GAUGE-INVARIANT FAMILY; ESCAPES ONLY BY BREAKING GAUGE INVARIANCE (V1a Proca, V1b potential)** | same |
| V0, the whole gauge-invariant family (theorem) | **CHARGE FORCED TO ZERO** | same |
| V1-0, homogeneous B_0 with no potential | **CHARGE FORCED TO ZERO** (pure gauge) | same |
| V1a, Proca mass m_B | **CHARGE SURVIVES (CANDIDATE)**; **HEALTHY** for m_B^2 > 0; **DOES NOT ACT ON DUST** (best ratio 6.2e-14 dust-dust, 1.5e-7 phantom-dust, against 0.1) | same (6.2e-14, 1.6e-7) |
| V1b, potential V(B^2) | **CHARGE SURVIVES (CANDIDATE)**; **HEALTHY** iff V' >= 0 and V' + 2X V'' > 0; **ACTS ON DUST (CANDIDATE)**, by an explicit V (ratio 0.73 at R_3; early-universe energy 1.1e-10 of the charge) | same |
| V2, f(Q_B) F^2 | **CHARGE FORCED TO ZERO** | same |
| V3a theta F F~ / V3b theta(Q_B) F F~ / V3c CFJ u-term | **CHARGE FORCED TO ZERO** (all three) | same |
| V4, homogeneity broken (second order; positivity) | **CHARGE FORCED TO ZERO** (zero mean at every order; zero everywhere if Q_B >= 1) | same |
| Q2, alpha_D F_mn u^m a^n | **GHOST**. Spin-0: in screened regions at k -> infinity, for every alpha_D != 0 (AEK1's c14 < 0 ill-posedness). Spin-1: wherever 2 a0/(a0+a) < 2K alpha_D^2. So **alpha_D = 0 is forced**. | same |
| Q3, off spherical symmetry | **NOT EVALUABLE** as frozen: the disc numerics fail KA7, 0.079 against 0.03. Q3-S, the spherical theorem with any Yukawa mass, holds. POST HOC disc numbers: no point pushes dust against g for any eta < 1. | NOT EVALUABLE (KA7 0.068); same POST HOC reading |
| Known answers | KA1, KA2, KA3, KA4, KA5 r_M, KA6 PASS; **KA5 4 pi G rho FAIL as frozen** (PASS against AEK1's computed value); KA7 FAIL (Q3-D only) | same |
| Twins | MT1 (F_0i := d_t B_0): the charge is no longer forced, bites. MT2 (Maxwell sign): the shift becomes +2K alpha^2, bites. MT3 (m_B^2 < 0): det T < 0, bites. MT4 (eta = 1.3): outward from x = 3.83 r_M, bites. Lean mutant: 4 errors, exit 1. | |
| Lean `NEON09.lean` (13 theorems) | exit 0 | |

Priors (frozen) against the outcome:
- V0 theorem 90 %: it holds.
- V1a survives 85 %: it survives. Acts on dust "no" 70 %: no.
- V1b survives 80 %: it survives. Acts on dust 50 %: it acts, as a candidate.
- Q2 GHOST with alpha_D = 0 forced 70 %: that word.
- Q3: NOT EVALUABLE was not in the priors.
- Lane word 75 %: that word, on the POST HOC reading.

**Said plainly.**
- **NEON07's zero cosmic charge is a theorem of gauge invariance. It is not an accident of the minimal action.**
  - Take any local action where B enters only through F and D tau = d tau - q_B B. Its B_0 equation is
    q_B (charge density) = (spatial divergence of G^{i0}), exactly.
  - On any homogeneous slice the divergence is zero. So q_B != 0 forces zero charge.
  - This covers f(Q_B) F^2, theta F F~, theta(Q_B) F F~ and NEON07's alpha_B coupling. It also covers Q2's alpha_D
    coupling and a CFJ-like u-term, which was checked directly on FRW.
  - In a periodic box the mean of a divergence is zero at every order. So breaking homogeneity gives local charge
    with zero mean, and never a nonzero cosmic charge.
  - If the cold component is nonnegative everywhere (Q_B >= 1), zero mean forces zero everywhere.
- **The only escape is to break gauge invariance with a mass or a potential for B.** Then B_0 is slaved to the
  charge (B_0 = q_B rho_c/m_B^2) and the charge survives.
  - A Proca mass is healthy (det T = A m_B^2/D > 0), but it fails on the early universe. The slaved B_0 carries
    q_B^2 rho_c^2/(2 m_B^2). That is a stiff energy (w = 1) and grows as (1+z)^3 relative to the charge.
  - Under the loose, PROVISIONAL BBN line (0.1 of radiation at 1 MeV), q_B^2/K <= 3.4e-14 at a range of R_3. The
    force on dust at R_3 is then at most 6e-14 (dust-dust) or 2e-7 (phantom-dust) of gravity.
  - **A Proca mass can keep the charge, but then it cannot touch the dust.**
- **A nonlinear potential evades that, at the price of a free function.**
  - The energy of the slaved B_0 is rho_B = q_B int_0^y y' rho'(y') dy', where y = B_0 and rho(y) is the charge it
    holds.
  - Take V linear (range R_3) below the cosmic mean charge and arbitrarily stiff above it. Then rho_B is 1.1e-10 of
    the charge at all early times. Meanwhile the Yukawa force on dust at R_3 is 0.73 of gravity (zeta = 0.99).
  - Health needs V' >= 0 and V' + 2X V'' > 0, which this V meets.
  - This is a CANDIDATE. It adds one free function, a "chameleon vector" whose range depends on the local charge
    density. It is not a result.
- **Q2: the derivative coupling is a negative c14 in disguise.**
  - With b_0 eliminated (q_B = 0, as Q1 requires), alpha_D F u a adds -(alpha_D^2/2)|a|^2. So C_eff =
    C - 2K alpha_D^2 = C - delta.
  - On FRW that lifts AEK1's pole: K_0 = 4/delta - 2 > 0 and c_S^2 > 0 for 0 < delta < 2.
  - Where gamma_L screens C_law (C_law(k) -> 0 at high k), C_eff -> -delta and K_0 < 0. That is a spin-0 ghost with
    gradient blow-up for every delta > 0, AEK1's c14 < 0 line.
  - Without screening, spin-0 at the Earth's orbit needs delta < 5.0e-16 / 7.3e-16.
  - The transverse photon-frame mix needs C_T = 2 a0/(a0+a) > delta. At the Earth's orbit that means
    delta < 3.2e-8 / 3.8e-8.
  - In a galaxy the coupling sources E = -alpha_D g. That renormalises the local Newton constant to G/(1 + delta/2).
    The law becomes (1 + delta/2) g - a0 g/(a0 + g) = g_N, a change of 2e-8 to 3e-7 at the largest spin-1-healthy
    delta.
  - **A bare c14 = +delta could cancel the shift, but that only returns FRW to AEK1's pole.** So alpha_D = 0.
- **Q3: with a Yukawa mediator, cleared dust cannot be pushed out in spherical symmetry.**
  - The shell theorem fails for a Yukawa kernel. Even so, inner shells pull no harder than Newton:
    (1 + x)(1 - e^{-2x})/(2x) <= 1. Outer shells pull outward on the Yukawa part, which only pushes the dust inward.
  - So f_d >= g_b + (1 - eta) g_ph > 0 for eta < 1, at every m. Numerically, at eta = 0.99, min f_d/g is 0.013 (m = 0)
    rising to 0.90 (m = 3/r_M).
  - At m = 0 off spherical symmetry, the cleared force is exactly (1 - eta) g + eta g_N. Pushing dust against g needs
    g_N . g < 0.
  - The disc test (POST HOC, KA7 failed) finds cos(g, g_N) >= 0.99996. The smallest eta that would push anywhere is
    1.25 at m = 0, rising to 4.0 at m = 3/r_M. All are above 1.
  - **A Yukawa mediator makes a push harder, not easier.**

## 2. Q1 in detail (`neon09.out`; sympy residuals 0 unless stated)

- **V0.**
  - In 1+1, with a generic L(F01, D0, D1), EL(B_0) = -q_B L_D0 + d_x L_F holds identically (MT1 breaks it).
  - On a homogeneous configuration, EL(B_0) = -q_B L_D0, with L_D0 the tau-shift charge density.
- **3+1 FRW** (lapse N, scale factor a). The minimal B_0 equation is (mu^2/K) q_B (1 - Q_B) a^3 = 0, NEON07 B4
  reproduced as KA1. f(Q_B) F^2, theta F F~, theta(Q_B) F F~, k_CFJ eps u B F, alpha_D F u a and alpha_B F u P each
  leave it unchanged.
- **V1-0.** Q_B is invariant under b -> b + lambda', tau -> tau + q_B lambda, so a homogeneous B_0 without a potential
  is a gauge choice.
- **V1a.**
  - The FRW equation is a^3 [m_B^2 B_0/N - q_B rho_c] = 0, so B_0 = N q_B rho_c/m_B^2.
  - The energy of the slaved B_0, from -d(NL)/dN, is q_B^2 rho_c^2/(2 m_B^2). Its pressure equals its energy.
  - Longitudinal sector (b_0 eliminated):
    - T = [[(A q^2 + m^2)/D, k A q/D], [k A q/D, A - A^2 q^2/D]], D = k^2 + A q^2 + m^2.
    - det T = A m^2/D, and det U = A c_d^2 k^2 m^2.
    - No velocity-coordinate cross terms.
    - T > 0 and U > 0 at 2000 random positive parameter sets.
  - Roots of the dispersion: omega^4 - omega^2 (k^2 + m^2 + c_d^2 k^2 + A c_d^2 q^2) + c_d^2 k^2 (k^2 + m^2 + A q^2) = 0.
    As m -> 0 they tend to c_d^2 (k^2 + A q^2), NEON07 B9 (KA2), and to k^2, the decoupling longitudinal Proca mode.
  - The transverse mode is healthy for m^2 >= 0.
- **V1b.**
  - The charge condition is 2 V'(X) B_0 = q_B rho_c.
  - Energy rho_B = V - 2X V'(X), and d rho_B/dy = q_B y d rho/dy.
  - Masses: b_0 gets 2(V' + 2X V''), b_L gets 2V'. det T = A M0/(k^2 + A q^2 + M0), det U = A c_d^2 k^2 Ms.
- **V4.**
  - At second order in a periodic box (f = 1 + f1 (Q-1) + f2 (Q-1)^2), the period mean of d_x L_F is exactly 0.
  - The identity EL(B_0) = -q L_D0 + d_x L_F holds off FRW.
  - Lean `periodic_mean_div_zero` and `nonneg_zero_mean` certify the two cores.

Gate numbers (frozen gates D1, S1, S2; S1 and S2 PROVISIONAL; 1 + z_BBN = 4.258e9; rho_c/rho_rad at BBN 6.79e-7):

| | canonical | alt |
|---|---|---|
| R_3 (10.45, k 3, z 0) | 74.55 kpc | 74.53 kpc |
| V1a: zeta allowed by S1 / S2 at m_B = 1/R_3 | 3.40e-14 / 0.138 | 3.40e-14 / 0.138 |
| V1a: best D1 under S1 and S2, dust-dust (m R_3) | 6.17e-14 (2.74) | 6.17e-14 (2.74) |
| V1a: best D1, phantom-dust (eta <= sqrt(zeta)) | 1.55e-7 (1.62) | 1.55e-7 (1.62) |
| V1b: rho_B/rho_c at BBN (closed form / M_hi = 1e30 M) | 1.111e-10 / 1.153e-10 | 1.110e-10 / 1.153e-10 |
| V1b: rho_B/rho_rad at BBN; D1 dust-dust / phantom | 7.5e-17; 0.728 / 0.732 | 7.5e-17; 0.728 / 0.732 |

Only R_3 and rho_c0 depend on the footing, and both barely, so the gate numbers agree to the digits shown.

## 3. Q2 in detail

FRW, longitudinal sector: Maxwell (1/2) k^2 e^2, e = b_0 + beta' (gauge invariant), plus alpha_D k^2 e (psidot + phi),
plus AEK1's spin-0 Lagrangian.
- Eliminating e gives C_eff = C - 8 pi G alpha_D^2.
- Then K_0 = 2(C - delta)/(2 - C + delta) and c_S^2 = s2 (2 - C + delta)/(2 (C - delta)). At alpha_D = 0 these are
  AEK1's 2C/(2 - C) and s2 (1 - C/2)/C (KA3).
- At C = 2: K_0 = 4/delta - 2. MT2 (wrong Maxwell sign) gives C + delta and c_S^2 < 0.
- Transverse: kinetic det = C_T/(8 pi G) - alpha_D^2. This is a Newtonian reduction without the vector metric
  constraint (limit).

Galaxy:
- EL(B_0) gives B_0' = alpha_D g. The background field substituted back gives -(alpha_D^2/2)|grad Phi|^2.
- The ultraviolet principal part is FRW's with the local C_law(a, k).
- The terms of order k g (from F_ij v^i a^j and Ebar . (dv . grad) dv) are subleading as k -> infinity. They were not
  graded.

| | canonical | alt |
|---|---|---|
| Earth's orbit a/a0 | 6.335e7 | 5.242e7 |
| spin-1 healthy there iff delta < | 3.157e-8 | 3.815e-8 |
| spin-0 healthy there (unscreened) iff delta < | 4.98e-16 | 7.28e-16 |
| spin-0 with gamma_L on, k -> infinity | ghost for every delta > 0 | same |
| law change g/g_law - 1 at delta = 3.2e-8 / 3.8e-8, g_N = 1e-3 / 1e-2 / 0.1 / 1 a0 | -2.6e-7 / -8.7e-8 / -3.4e-8 / -1.9e-8 | -3.1e-7 / -1.1e-7 / -4.1e-8 / -2.2e-8 |

The spin-1 ghost acceleration is a > a0 (2 - delta)/delta. The spin-0 (unscreened) one is a > a0 (sqrt(2/delta) - 1).
Both are in `neon09.json`.

## 4. Q3 in detail

**Q3-S** (graded; holds).
- The shell formulas are checked numerically: outside, -M e^{-mr} sinh(ms)/(m s r); inside,
  -M e^{-ms} sinh(mr)/(m s r).
- The inner-shell factor max (1+x)(1-e^{-2x})/(2x) is 1 (at x -> 0) on [1e-6, 1e4].
- Point mass plus law phantom, cleared, eta = 0.99: min f_d/g = 0.0129 / 0.2738 / 0.4553 / 0.7289 / 0.9032 at
  m = 0, 1/R_3, 3/R_3, 1/r_M, 3/r_M (canonical). The alt values are 0.0129 / 0.2614 / 0.4377 / 0.7289 / 0.9032.
- KA6 reproduces NEON07 B7: 1.000, and outward from 3.40 r_M at eta = 1.342.
- MT4 (eta = 1.3) turns outward from x = 3.83 r_M at m = 0. At m >= 1/R_3 it stays inward (min 0.046 / 0.030). So the
  Yukawa kernel weakens even an over-strong mediator.

**Q3-D** (Miyamoto-Nagai disc with a 3 kpc / b 1.5 kpc, QUMOND approximation, cleared). The frozen word is NOT
EVALUABLE: KA7a gives 0.079 / 0.068 > 0.03. KA7b (Plummer Yukawa) passes, at 0.020 / 0.004 / 0.005. The error sits in
the disc plane next to the centre, where the disc is 1.85 cells thick. Off the plane it is 0.0025 (A2). POST HOC
numbers:

| N = 128 (N = 96) | canonical | alt |
|---|---|---|
| min cos(g, g_N) | 0.99996 (0.99977) | 0.99998 (0.99982) |
| negative phantom cells | 0 | 0 |
| min eta_crit O1, m = 0 | 1.2523 (1.2525) | 1.2495 (1.2497) |
| m = 1/R_3 | 1.3361 (1.3363) | 1.3204 (1.3206) |
| m = 3/R_3 | 1.7397 (1.7399) | 1.6807 (1.6809) |
| m = 1/r_M | 2.919 (3.045) | 2.671 (2.825) |
| m = 3/r_M | 4.008 (4.555) | 3.691 (4.243) |

- O2 (radially outward) tracks O1 within 2-5 %.
- The total field points outward at no evaluated point.
- The m = 0 minimum lies at the box's evaluation edge (|x| ~ 4 r_M). There eta_crit -> (1 + X)/X, the spherical value,
  which tends to 1 from above at large radius.
- The large-m minima are near the centre and are not converged (4-14 % between N = 96 and 128). They stay well above 1.

## 5. Limits

- Q1 V1a/V1b health: flat-space WKB, gravity and expansion dropped, as NEON07 B9. The FRW Proca and potential
  energies are exact.
- The S1 and S2 lines are PROVISIONAL (from memory). The BBN redshift ignores e+e- reheating. Under these loose lines
  V1a's failure is by 12 orders of magnitude, so a tighter line cannot change the word.
- V1b's construction has a kink at the cosmic mean density. A smooth version was not built. Its Yukawa range is set by
  the local charge, so the force on dust in a galaxy depends on how far the region has cleared. This chameleon
  behaviour was not modelled beyond the cleared limit.
- Q2: transverse sector without the vector metric constraint. The spin-1 gradient coefficient c1 is not fixed (AEK1).
  Subleading O(k g) terms in galaxies are not graded.
- Q3-D: the QUMOND approximation to the record's AQUAL-type law; one disc geometry, thicker than a real disc; cleared
  dust only; the frozen word is NOT EVALUABLE.
- Gauge-breaking variants change the record's symmetry. Whether B with a mass is a "second carrier" is answered here
  only in the narrow sense of section 0: B_0 has no own data. Its energy is reported.

## 6. Files

- `CRITERIA.md`, `CRITERIA_SHA256.txt` (frozen, committed alone a02e351bdc); `AMENDMENTS.md` (A0, A1, A2)
- `neon09.py`; `neon09.out` / `.json` (graded); `neon09_MT1..MT4.out` / `.json` (twins)
- `neon09_disc.py`; `neon09_disc.out` / `.json` (graded, KA7 fails); `neon09_disc_posthoc.py` / `.out` / `.json` (A2)
- `NEON09.lean` and `compile.txt` (exit 0); `NEON09_MUTATE.lean` and `compile_MUTATE.txt` (4 errors, exit 1)
- `run_commands.txt`, `time_main.txt`, `time_disc.txt`; *.log git-ignored

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Rule 6 adopted, not derived. Not theory closed.
