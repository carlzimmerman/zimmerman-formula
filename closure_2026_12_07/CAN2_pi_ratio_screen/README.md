# CAN2: the Pi-ratio screen, graded inside form B

**Final word: FAILS AT 4** (items 1, 2, 3 and 7 pass). The short form is `RESULT.md`.

**Process:**
- Criteria `FROZEN_CRITERIA.md`: local 64541fc309, origin 7755c4b2ec, committed and pushed alone before any script or
  number.
- Departures `DEPARTURES.md`:
  - D1 (pre-result, local 58df05e6cd, origin 0037b3bce0): theta_eff = 4 <sin^2 s>;
  - D2 (post-result): the symbolic MUTATE twin crashed and was fixed; the defect run is kept as
    `can2_symbolic_MUTATE_run1_defect.out`.
- Owner decision: "Yes, open both" (CAN2 and NLW1), 2026-12-07.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. **Adopts nothing.** Changing form B's screen would be an owner
decision.

## The candidate

    form B with -gamma_L F(Pi) replaced by  -(K L*^2/2) Pi^2 z^4/(1 + z^4),   z = L* |Pi| / |P|,   L* = 25 pc

**Exact (4a, at 50 random rational points of a generic ADM metric):**
- Pi = nabla_m P^m - P^m A_m = (1/sqrt(gamma)) d_i(sqrt(gamma) gamma^ij P_j). The lapse factor in the divergence
  cancels P^m A_m.
- So the term has no lapse, no shift and no time derivative. P stays auxiliary: 3 DOF, as DOF1.
- It adds no O(v) preferred-frame coupling, so alpha1 = alpha2 = 0 are carried from form B (G9).

**In the static weak limit,** with p = K P and D = div p:
- the Phi equation is div(grad Phi - p) = K rho, exactly, with no screen term;
- the p equation gains grad U_D - U_|p| p-hat, with U = (L*^2/2) D^2 s(L* |D|/|p|).

**At large z** the term is C6's quadratic stiffness at L*_eff = sqrt(2) L* = 35.36 pc. At small z it is
Pi^6/|P|^4.

## Item by item

### 1. Static weak limit: PASSES WITH A SHIFT

- **1a:** at U = 0 the p equation gives p = a0 g/(a0 + g) and g - p = g^2/(a0 + g) = g_N: the law.
- **1b, Neon's "Pi ~ 2 a0/(K r) near r_M".** On the law's point mass, D r/(2 a0) = x/(x+2) exactly. That is 0.98 at
  0.1 r_M, 0.707 at 0.5 r_M, **0.447 at r_M** and 0.050 at 10 r_M. Word: **HOLDS ONLY FOR r << r_M**.
- **1c (SPARC, 3389 points in 175 galaxies; frozen first-order radial shift with the QUMOND midplane phantom):**
  - z_P median 0.023, p95 0.24, max 9.5. Delta median about 1e-13 dex. SBdisk tercile medians |.| <= 6.5e-12 dex.
  - The word is **SMALL SHIFT** on both footings, because the max is not under 0.010 dex.
  - The tail (`can2_info_1c_tail.out`, information): 23 / 25 points beyond 0.02 dex, in 21 / 23 galaxies.
    - 21 / 23 of them are a galaxy's innermost point (one-sided differences), with z_P ~ 0.5-1.8. There the
      first-order reading is outside its validity: |dg/g| ~ 0.7-1.5, and DDO064's first point hits the log floor.
    - CamB (+0.31 / +0.33 dex) and UGC 4305 (+0.29 / +0.32 dex) are such first points. Their second points read
      -0.006 / +0.013 dex.
    - No galaxy has a median beyond 0.02 dex (CAN1 family B had 4, going Newtonian).
- **1d (information):** a star's hole (z_P > 1) is about 0.47 pc for 1 Msun at the median SPARC p. Holes do not enter
  the word, by the frozen reading: the Phi equation has no screen term, and the far field is fixed by the mass alone at
  linear order (SSG1's class).

### 2. Solar System: PASSES

**Cassini** (CQ2X1's solver). The screen about the uniform Galactic field is Pi^6, with no linear piece, so it is
graded with a frozen local-balance screen sigma, read through mu_eff = 1 - sigma (1 - mu_1):

| c_k | canonical Q2 | alt Q2 | sigma at r_M (equator) |
|---|---|---|---|
| 0.1 | 4.777e-28 | 7.808e-28 | 3.0e-3 / 5.9e-3 |
| 1 | 3.246e-28 | 6.035e-28 | 1.9e-3 / 3.7e-3 |
| 10 | 2.154e-28 | 4.300e-28 | 1.2e-3 / 2.4e-3 |

- Words use the worst c_k: 0.053 / 0.087 of the 9.0e-27 line. Both PASS the 0.9e-27 pass line, by 1.9x / 1.2x.
- **Neon's "about 1e-4 of the line" is not what this method gives.**
- **KC calibration:** on C6's solved quadratic hedgehog (24 pc) the same method gives 4.2e-33 to 4.3e-31, against
  C6's 1.86e-34 / 1.58e-34. The method is conservative by 23-2700x.
- The hedgehog branch carried from C6 at L*_eff (~5e-35) is printed beside, not graded.

**Planets** (c_k = 0.1): Mars 1.0e-18 / 1.2e-18 and Saturn 9.0e-18 / 1.1e-17 m/s^2, against 1.4e-15 / 7.0e-15. Both
PASS. The hedgehog branch is ~1.1e-16.

**PPN:** alpha1 = alpha2 = 0 CARRIED from G9, through 4a.

### 3. Lensing: PHI = PSI AT O(GM) HOLDS

Pi carries no Phi. Psi enters G only at O(eps^3), times P^2.

### 4. DOF and stability: FAILS AT 4

- **3 DOF (structural, 4a). NO GHOST** (G >= 0; root count 1 + 2 tensor).
- **The new instability.** CAN1's copy of X14's disp at M_L = M_T = 1 (P0 = 0) gives
  omega^2 = K rho0 (Theta gamma_L k^4 - Theta gamma_L k^2 mu_K^2 - K mu_K^2) / (K k^2 + K mu_K^2 + Theta gamma_L k^2 mu_K^2),
  which is Theta gamma_L k^2 rho0 at mu_K = 0.
  - theta_eff(k L*) = 2.8e-3 at 1e-3, 1.59 at 1, and 2.000 at 1e3.
  - 12 of 66 backgrounds where form B has omega^2 >= 0 go negative: all rho0 < 0 at P0 = 0, at mu_K 0 and 1.
  - Their rates grow as k: at rho0 = -1, 10 / 100 / 1000 at k L* = 10 / 100 / 1000 (K = 1).
- **GRADIENT UNSTABLE (new), UNBOUNDED.**
- **Mechanism:** z_P = L* |Pi| / |P| is 0/0 on P = 0 backgrounds, so any longitudinal P wave there sees the full
  quadratic stiffness. On P0 != 0 the term has no quadratic piece (Pi^6/|P0|^4), and form B is unchanged.

### 7. GW speed: PASSES (c_T = 1 EXACTLY AT THE PRINCIPAL LEVEL)

This is the exact eps^2 action of sqrt(gamma) N G(Pi, |P|^2), not the linear argument, at a generic static background
point:
- e^{2w} conformal factor with generic gradient;
- generic P0, dP (9) and d^2P (18);
- wave gam = G0 + G1 z + G2 z^2/2, plus and cross.

Checks:
- **7a:** coef(G1^2) = 0, and G2^2, G1 G2, G0 G2 are 0, for both polarizations. The h h term of sqrt(gamma) and the
  first-order h_ij P^i P^j of |P| give G0^2 (mass) terms only.
- **7b:** the eps-delta couplings to dP(z) and the lapse are only G0 Q0_j, G0 Q1_z and G0 n. There is no derivative on
  h, and a derivative only on the longitudinal dP_z.
- **7c:** f(u) = u^6/(1+u^4) has f'' = 2 u^4 (u^8 + 15)/(u^4+1)^3 > 0. So eliminating dP_z (operator ~ G_PiPi k^2)
  leaves a k-independent term.
- **7d:** mass terms give |delta v| at 10 Hz at most 9.3e-32 / 1.4e-31, over the Sun's hedgehog (1 AU to L*) and
  galaxy nuclei (1e-3 to 100 pc).

**K7:** CAN1's item 7 code, executed verbatim, reproduces family B's 2.9955e-14 / 4.3749e-14, with a nonzero principal
coefficient. The MUTATE run (z built from |D_i P_j|, with Christoffels) gives a nonzero principal coefficient, and 7
flips to FAILS LOCALLY.

## Scope

CAN2 addresses form B's rules 1-4 (the action) only. **It claims nothing about rule 6** (or rule 5): CAN1 items 5 and 6
are carried as NOT PRODUCED. A change of screen does not touch the cold component's placement.

## D3 rows (post-result, `DEPARTURES.md` D3 committed alone before `can2_d3.py`; printed beside the frozen words, none moves)

- **D3a, C5_health's v4 defect (unbounded scalar speed): NO UNBOUNDED SCALAR SPEED.**
  - Large-k limit on every background: omega^2/k^2 -> K Theta gamma_L rho0 / (K + Theta gamma_L mu_K^2). That is
    omega^2 ~ k^2, not C5's L*^2 k^4.
  - Minkowski (rho0 = 0): 0.
  - Static radial background (WKB, Theta = f''(u)): sup f'' = 4.52 at u = 0.85, finite.
  - c_s for the cosmic Omega_c rho_crit: 1.05-1.58 m/s at mu_K = 0, 4.2e-5 m/s at P9.
  - c_s for a galactic 0.01 Msun/pc^3: 581-874 m/s at mu_K = 0, 0.023 m/s at P9.
  - The same expression with rho0 < 0 is item 4's failure.
- **D3b (information), Neon's void UV rate: MATCHES.** 4b's limit at M = 1, Theta -> 2 is
  omega^2/k^2 -> K L*^2 rho0 / (1 + L*^2 mu_K^2) = -K |rho0| / (mu_K^2 + L*^-2) for rho0 < 0. That is Neon's formula,
  and it is the instability item 4 already failed on.
- **D3c (information), Neon's non-convexity: NON-CONVEX (confirmed).**
  - The static integrand is K W(p) + (p^2/2) f(L* D/p).
  - U alone has det Hessian proportional to (p - D)(p + D): it is non-convex wherever u = L* D/p > 1.
  - With W added, the minimum eigenvalue is -0.31, at u = 1.5-2.2 and p/a0 <= 0.14 (deep MOND).
  - U_p/p = -0.65 at u^4 = 3, as Neon says. Still, h(p) + U_p >= 0.35 p > 0, so the p equation keeps its sign; what
    is lost is joint convexity in (div p, |p|).
  - This is a second defect of the |P| form, beside item 4.

## What it means

- Neon's screen does what it was built for: c_T = 1 exactly, Cassini under the line, and the law kept in bulk.
- It also removes CAN1 family B's Newtonian dwarf cores, because the screen is a gradient stiffness that conserves the
  phantom charge, not a multiplicative cut.
- Its own defect sits at |P| = 0. That is the cosmological background and every homogeneous P = 0 state, where the
  ratio switches the stiffness fully on. With form B's rho0 < 0 class this is an unbounded gradient instability.
- A floor in the denominator (z = L*|Pi| / sqrt(|P|^2 + P_min^2)) would make the term analytic, with no quadratic
  piece at P = 0. Whether such a floor keeps item 2 and costs no new constant is open, and not graded here.

## Files

- Symbolic: `can2_symbolic.py` → `.out` / `.json`. MUTATE: `can2_symbolic_MUTATE.*`; the crashed first twin is
  `can2_symbolic_MUTATE_run1_defect.out`.
- Numerics: `can2_numeric.py` → `.out` / `.json`, plus `parts/` (cached Cassini solves). MUTATE: `can2_numeric_MUTATE.*`.
- Information, written after the words: `can2_info_1c_tail.py` → `.out` / `.json`.
- D3 rows: `can2_d3.py` → `.out` / `.json`.
- Lean: `CAN2.lean` (exit 0) and `CAN2_MUTATE.lean` (exit 1).

Run from the repo root:

```bash
PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN2_pi_ratio_screen/can2_symbolic.py
```

```bash
OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN2_pi_ratio_screen/can2_numeric.py
```

Add `--mutate` for the twins. The symbolic run takes about 35 s, and the numerics about 1 min with cached solves
(about 4 min fresh).
