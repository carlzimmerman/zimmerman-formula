# CAN2 RESULT: the Pi-ratio screen (Neon's c_T-safe replacement for form B's blend)

Full write-up: `README.md`. Criteria `FROZEN_CRITERIA.md` (origin 7755c4b2ec), committed and pushed alone before any
script or number. Departures (`DEPARTURES.md`): D1 pre-result (a factor of 2 in theta_eff's definition), D2
post-result (the symbolic MUTATE twin crashed; fixed, no word changes).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. **Adopts nothing.**

## FINAL WORD: FAILS AT 4 (items 1, 2, 3 and 7 pass)

The candidate: -G = -(K L*^2/2) Pi^2 z^4/(1+z^4), z = L*|Pi|/|P|, L* = 25 pc, in place of -gamma_L F(Pi).

**What Neon got right:**
- **c_T = 1 exactly at the principal level.** The exact eps^2 tensor action at a generic static background point
  (generic P, dP, d^2 P, conformal factor; both polarizations; generic G(Pi, |P|^2)) has a principal coefficient of
  zero. This is not the linear argument:
  - sqrt(gamma)'s -(1/4) h h and |P|'s h_ij P^i P^j enter only as mass terms;
  - the h-dP and h-lapse couplings carry no derivative of h;
  - the only derivative coupling, h d_z dP_z, is tamed by G_PiPi > 0.
- **Local |delta v|** at 10 Hz is at most 9.3e-32 / 1.4e-31, against the 7e-16 line.
- **The control reproduces CAN1 family B's failure exactly:** 2.9955e-14 / 4.3749e-14. The MUTATE (tidal norm
  |D_i P_j|) flips 7.

**What fails: item 4.** On P0 = 0 homogeneous backgrounds the stiffness is non-analytic: z_P = 0/0 there, so a plane
wave switches it fully on (theta_eff(k) -> 2 at k L* >> 1).
- With rho0 < 0: omega^2 = Theta gamma_L k^2 rho0 < 0 (mu_K = 0), where form B is marginal (0).
- The rate is **UNBOUNDED**, about k L* sqrt(K |rho0|), the same at P9.
- It is form B's own rho0 < 0 class, but now Hadamard-like (CAN1 and RGR1 had bounded rates).
- 12 of 66 scanned backgrounds. On P0 != 0 the term is Pi^6/|P0|^4: no quadratic piece, form B unchanged.

## Per-item words (canonical / alt)

| item | word | deciding numbers |
|---|---|---|
| 1 static limit | **PASSES WITH A SHIFT** | 1a law exact (U carries no Phi: div(grad Phi - p) = K rho). 1c SMALL SHIFT: tercile medians at most 6.5e-12 dex. 23 / 25 of 3389 points beyond 0.02 dex, nearly all a dwarf's innermost point with z_P ~ 1, where the first-order reading fails (DDO064's first point hits the log floor). CamB +0.31 / +0.33, UGC 4305 +0.29 / +0.32 dex at the first point (beyond validity), then -0.006 / +0.013. 0 of 175 galaxies with median beyond 0.02 (CAN1 B: 4) |
| 1b Neon's Pi ~ 2 a0/(K r) | **HOLDS ONLY FOR r << r_M** | exactly D r/(2 a0) = x/(x+2): 0.98 at 0.1 r_M, **0.447 at r_M** |
| 2 Solar System | **PASSES** | Cassini Q2 (frozen local-balance screen, worst of c_k 0.1-10): 4.78e-28 / 7.81e-28 = 0.053 / 0.087 of the 9.0e-27 line, under the 0.9e-27 pass line by 1.9x / 1.2x. **Not Neon's ~1e-4.** KC: the method over-reads C6's solved quadratic hedgehog by 23-2700x (4.2e-33 to 4.3e-31 vs 1.9e-34), so the true value is likely far lower (hedgehog branch carried from C6: ~5e-35). Mars 1.0e-18 / 1.2e-18, Saturn 9.0e-18 / 1.1e-17 m/s^2. alpha1 = alpha2 = 0 CARRIED (Pi has no lapse, shift or time derivative, exact at 50 rational points) |
| 3 lensing | **PHI = PSI AT O(GM) HOLDS** | Psi enters G only at O(eps^3) |
| 4 DOF / stability | **FAILS AT 4** | 3 DOF (structural), NO GHOST, **GRADIENT UNSTABLE (new), UNBOUNDED** for rho0 < 0 at P0 = 0 |
| 7 c_T | **PASSES (c_T = 1 EXACTLY AT THE PRINCIPAL LEVEL)** | 7a-7c hold; 7d max 9.3e-32 / 1.4e-31 |

Rules 5 and 6 are untouched by a change of screen (CAN1 items 5 and 6, NOT PRODUCED, carried).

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

## Checks

- **Controls:** K1, K1a, K2 (3.1144e-26 / 3.4796e-26), K3, KC, K4, K7 and K7b all PASS.
- **MUTATE:** symbolic (tidal-norm z_P) flips 7 to FAILS LOCALLY, exit 1. Numeric (screen off) flips 2a to FAILS
  (3.1e-26 / 3.5e-26) and 2a', exit 1.
- **Lean:** `CAN2.lean` exit 0; `CAN2_MUTATE.lean` exit 1.

**Reading (not a word).** Neon's screen fixes CAN1 family B's c_T problem and keeps Cassini and the law. Its new defect
is the 0/0 at |P| = 0: a fully stiff longitudinal P mode on every P = 0 background. That is harmless for rho0 > 0
(a sound speed L* sqrt(K rho0)) and ill-posed for rho0 < 0. A regulator in the denominator (for example
|P|^2 + P_min^2) is the obvious repair, and an open question, not graded here.
