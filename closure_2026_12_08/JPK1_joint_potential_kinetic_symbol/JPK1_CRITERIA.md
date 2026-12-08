# JPK1 frozen criteria: a joint potential-kinetic symbol for the filtered khronon

Written 2026-12-08, before any JPK1 script or number. Committed alone. Opened on Carl's words "freeze a lane for the
joint potential-kinetic symbol".

Information only: adopts nothing and changes no gate word (G8 stays as recorded). kappa = 1/2, 5.41 and ell FITTED.
Footings never pooled. No particle is used. **No new fetch without Carl's typed GO**; the rows that need one are named
in section 6 and read AWAITING FETCH until then.

**Not blind.** Read before writing:
- FSY1's result (origin a2e988b6ce). Its D1: on A2's law-keeping branch the rate is tied to 1/F. The floor puts
  eta a0 on the planets. No floor window.
- SFR1 RESULT, A2-A3 and A5; GMA1 RESULT. GMA1 gives, at mu_K = 0, the kinetic coefficient of xi-dot as k^2 w with
  gravity's mixing, the A^2 coefficient equal to GR's, and the decoupling-limit alpha_eff = 2w/(1+w).
- The record's khronometric lines:
  - `opus_48_extended_research/reviews/ROUTE3_HORAVA_NONPROJECTABLE_IR_VERDICT_2026-06-17.md`. In the Horava IR
    action [K_ij K^ij - lambda K^2 + R + alpha a_i a^i], the alpha a^2 term only renormalizes G_N (lapse equation
    (2 alpha - 4) nabla^2 Phi = kappa rho). It leaves gamma = 1 and c_T = c. The khronon speed is
    c_s^2 = ((2 - alpha)/alpha)((lambda - 1)/(3 lambda - 1)).
  - `toe_2026_11_10/HZ1_uv_completion/FROZEN_CRITERIA.md`: |alpha_2^PPN| <= 1.6e-9 (pulsars, PROVISIONAL) and the
    lambda-channel line c2 <= 6e-4 (L350).

## 1. Question

FSY1 showed that no filter symbol that keeps SFA1's law, inside A2's class, can bound the clock mode's growth better
than 1/F. That is because the kinetic and potential symbols are the same filtered object there. The handoff asks
for the high-wavenumber potential and kinetic operators to be set **together**, keeping the action-derived local
force and giving a finite characteristic speed.

**Can unfiltered covariant khronometric terms, added beside SFR1's filtered C5 at the GA health point, bound the
growth under A5's line, give a finite khronon speed, keep SFA1's static law up to a constant G rescale, and meet the
preferred-frame and cosmological-G lines, all at once?**

## 2. The family (only the covariant khronometric terms at this order; c_T = c is kept exactly)

SFR1's filtered C5: GA filter in W, ell = 6.978305848598663 kAU on both footings (SFA1's A1 grid point; RGT2's common
length), mu_K = 0. To it are added, **unfiltered**:
- **delta_alpha a_i a^i**, an extra bare acceleration term. It puts a floor under the kinetic symbol.
- **lambda_s K^2**, the leaves' trace stiffness. It gives a k^4 potential term for xi.
- beta (K_ij K^ij) is held at 0. GW170817 bounds it at the 1e-15 level, and c_T = c stays exact.

Grid: delta_alpha in {0} plus log-spaced 1e-12 to 1e-1 (4 per decade); lambda_s in {0} plus log-spaced 1e-12 to 1 (4
per decade). Both footings.

## 3. Stage A, derivation (sympy; no fetch)

Extend GMA1's linear system (`closure_2026_12_08/GMA1_c5_shell_global_modes/gma1_d1_derive.py`, text-sliced after a sha256
check, writing nothing) with SFR1's filter in W and the two terms. Eliminate dPhi and dchi exactly, as GMA1 does.
Derive and print:

- **A1** the kinetic coefficient of xi-dot, K_kin(k; F, w, delta_alpha);
- **A2** the potential symbol of xi, V(k; rho~, lambda_s);
- **A3** the static law in the khronon-free static sector (xi-dot = 0, xi = 0): whether it is SFA1's
  Phi = phi_N + F m F phi_N up to a constant rescale of G, with the rescale factor printed;
- **A4** the dispersion omega^2(k) = V / K_kin and the characteristic speed c_chi(k) = sqrt(d omega^2 / d k^2) where
  omega^2 > 0.

**Stage A controls.** A failed control makes every word NOT EVALUABLE.
- **KA1:** delta_alpha = lambda_s = 0 and F = 1 reproduce GMA1's kinetic k^2 w (mu_K = 0).
- **KA2:** delta_alpha = lambda_s = 0 with the GA filter reproduces SFR1's k^2 w F^2 and
  omega^2 = rho~ / (w F^2).
- **KA3:** with rho~ = 0, F = 1 and w -> 0, the dispersion reproduces the record's c_s^2 = ((2 - alpha)/alpha)
  ((lambda - 1)/(3 lambda - 1)) at small alpha and lambda - 1. The script states the map between its delta_alpha /
  lambda_s and the record's (alpha, lambda - 1) in its printed derivation, and KA3 checks it.
- **KA4:** the static G rescale for delta_alpha alone matches ROUTE3's G_N = G / (1 - alpha/2) under the same map.

## 4. Stage B, the lines (no fetch)

Per footing and grid cell, with the Sun's band from `sfr1_a2.json` at 6.978 kAU (rho~_min, w, r_band) and v = 370 km/s,
as in FSY1:

- **H1, growth.** The largest omega^2 < 0 over k gives Gamma_max; the gain is e = Gamma_max x 2 r_band / v.
  PASS if e <= 10 (A5's line).
- **H2, no ghost.** K_kin > 0 at every k on the grid k ell in [1e-3, 1e6] (log, 200 per decade).
- **H3, finite speed.** sup_k c_chi(k) is finite on that grid and its value is printed. PASS if sup c_chi < infinity;
  numerically, the sup grows by less than 1 % between k ell = 1e5 and 1e6.
- **S1, static law.** A3 holds, and the fractional G rescale is printed. Its effect on a0 = (1/2) c sqrt(G rho_DE) is
  printed (half the rescale) and not graded.
- **L1 (record line, no fetch), lambda channel.** lambda_s (mapped to the record's c2) <= 6e-4 (L350).

## 5. Stage C, rows that need the literature (AWAITING FETCH until Carl's typed GO)

These rows are not written from memory. Each needs the formula from its source, transcribed with the citation and
checked against a published special case:
- **P1:** |alpha_1^PPN| <= 1e-4;
- **P2:** |alpha_2^PPN| <= 4e-7, the record's G9 line, with the pulsar line 1.6e-9 (PROVISIONAL) beside it;
- **C1:** |G_cosmo / G_N - 1| <= 0.1 (BBN);
- **C2:** the gravitational-Cherenkov line on c_chi < c, information.

Sources to fetch, all as named in the khronometric literature:
- Blas, Pujolas and Sibiryakov (JHEP 2011, arXiv:1007.3503): alpha_1, G_cosmo / G_N, strong coupling;
- Blas and Sanctuary (2011): alpha_2 in the khronometric model;
- Jacobson (arXiv:1310.5115), as a cross-check of both.

Until the GO, P1, P2, C1 and C2 read AWAITING FETCH.

## 6. Words, per footing

| word | condition |
|---|---|
| **A JOINT WINDOW EXISTS** | some grid cell passes H1, H2, H3, S1, L1, P1, P2 and C1 |
| **NO JOINT WINDOW IN THIS FAMILY** | no grid cell passes H1, H2, H3, S1 and L1 together, or none passes every row once the fetched rows run |
| **STAGE B WINDOW, AWAITING FETCH** | some cell passes stages A and B; stage C not yet run |
| **NOT EVALUABLE** | a stage A control fails |

Printed beside the word:
- the stage B window, as the delta_alpha and lambda_s ranges;
- delta_alpha_H, the smallest delta_alpha that passes H1 at lambda_s = 0;
- the strong-coupling caveat: BPS's scale shrinks with alpha. It is reported, not graded.

## 7. MUTATE and Lean

- **MUTATE:** the added terms are filtered like W (F^2 on delta_alpha and lambda_s). By FSY1's D1 the rate must
  then be unbounded again: H1 must fail in every cell, and the word must read NO JOINT WINDOW IN THIS FAMILY. If it
  does not, the mutant has not bitten, and the result says so.
- **Lean:** `JPK1.lean` re-derives each footing's word on integer twins (x 1e4) of log10 delta_alpha_H and log10 of
  the window's upper delta_alpha; it must exit 0. `JPK1_MUTATE.lean` claims the other word and must exit 1.

## 8. What JPK1 does not do

- It does not build a nonlinear action or check the planets' moving-Sun field. The delta_alpha term enters the
  moving-Sun problem through preferred-frame effects; P1 and P2 are the proxy for that, and only once fetched.
- It does not refit DR4. The G rescale is constant and is absorbed; its size is printed.
- The growth is linear WKB on SFR1's band. v is the cosmic-frame speed, as in A5 and FSY1.
- It does not change G8 or any gate word.

## 9. By hand, before any number

- With lambda_s = 0, the rate is bounded by sqrt(|rho~| / delta_alpha') once F -> 0, with delta_alpha' the mapped
  coefficient. Then H1 needs delta_alpha' >= |rho~| (L / (10 v))^2, which is about 2.6e-28 x (2.4e9 s)^2, or 1.5e-9.
- alpha_1 of about 4 delta_alpha, if the textbook form holds, allows delta_alpha up to about 2.5e-5.
- **Guess: a stage B window exists over about four decades of delta_alpha, and the word reads STAGE B WINDOW,
  AWAITING FETCH.** The real risks are the map in KA3 / KA4, which could put a factor of (1 + w) or 1/w between
  delta_alpha and the coefficient that bounds the rate, and the alpha_2 row once fetched, since alpha_2 can carry
  1/(lambda + beta).
