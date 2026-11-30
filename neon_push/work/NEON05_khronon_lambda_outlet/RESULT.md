# NEON05 RESULT: is the khronometric lambda term an energy outlet for the joint? (2026-11-29)

**This lane adds a new constant, lambda_kh** (the coefficient of -(lambda_kh / 4K) K^2, K = nabla_m n^m). It is not
in Eq. A and nothing on the record fixes it.

**OUTLET CLOSED on both footings** (under A1 and A2). Read literally, criteria section 8 gives **NO VERDICT** on both
footings, because one clause of KA3 fails as written (A2).

Written by Claude (Opus 5.5) as a follow-up to an idea from Gemini's model "Neon". It is not Neon's own work.
Criteria `CRITERIA.md`, sha256 ac52fa26f1486a0fc6f059738e8479ac33a0cf27d62907e78d7bb31bb3662f9b, frozen
2026-11-30T00:06:24Z (UTC), before any script or number. A1 (`AMENDMENTS.md`) fixes how the code applied KA2 and KA3,
written before any cell number was printed. A2 is POST HOC. A3 holds the POST HOC readings of section 6. Not blind:
before freezing I had sketched the falling-background action by hand (criteria section 0). Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never
pooled. Adopts nothing. Says nothing about the data favouring the framework or LCDM.

## 1. Words

| item | canonical | alt |
|---|---|---|
| **Lane (A1, A2)** | **OUTLET CLOSED** | **OUTLET CLOSED** |
| Lane read literally | NO VERDICT (KA3's Jeans clause) | NO VERDICT |
| lambda > 0: first line that closes it | **E, NO ESCAPING MODE**: omega^2 < 0 at every k of every cell, on every stiffness line | same |
| lambda < 0: first line that closes it | **S, SIZE FAILS (NEGATIVE ENERGY)**: the only escaping mode of the falling clock is a ghost | same |
| healthy sign, falling background | **none** above k_g = sqrt(8 pi G rho / (\|lambda\| c^2)): lambda > 0 UNSTABLE, lambda < 0 GHOST | same |
| healthy sign, held background | lambda > 0 HEALTHY; lambda < 0 GHOST | same |
| (a) FRW | G_cosmo / G_N = 1 / (1 + 3 lambda/2); H3 allows -0.0419 <= lambda <= +0.0479; H2, H14 PASS | same |
| (b) growth, \|lambda\| caps | H5 7.2e-7; H6 2.4e-6; H7 3.8e-9 (cosmological lines); see section 5 | same |
| H12, \|lambda\| caps | lambda < 0: 1.2e-23; lambda > 0: 5.1e-22 (BBN line) to 4.0e-8 (KiDS line) | 5.1e-22 to 6.7e-8 |
| (c) static law | PASS: K = 0 exactly for a standing clock | PASS |
| (d) tensors, Solar System | c_T^2 = 1 exactly, lambda-free: PASS; static Solar System PASS; preferred-frame PPN NOT COMPUTED | same |
| KA1, KA2, KA4, KA5, KA6, KA7 | PASS (sympy residuals 0; KA6 0.0) | PASS |
| KA3 | sound-speed and khronometric clauses PASS; Jeans clause fails as written (A2: untestable at this order) | same |
| MT1 (sign flipped inside L) / MT2 (metric frozen) | BITES / BITES | BITES / BITES |

**Priors and outcomes.** I gave these priors before any number. OUTLET CLOSED 85 %: came out. Falling lambda < 0 a
ghost 80 %: came out. Falling lambda > 0 with no real mode 80 %: came out. Held lambda > 0 healthy 85 %: came out.
G_cosmo = G/(1 + 3 lambda/2) 90 %: came out. c_T = c 95 %: came out. Static untouched 99 %: came out.
lambda_esc near 2 (v_k/c)^2, 6e-7 to 8e-6, at the cosmological lines 70 %: came out (5.9e-7 to 1.0e-5). H7 cap near
4e-9 70 %: came out (3.8e-9). KA4 passes 80 %: came out. I did not foresee A1 or A2.

## 2. The mode (check 1; `neon05.out` A1-A2, B1)

The quadratic Lagrangian was built by sympy from the covariant definitions: GR's sqrt(-g) R / 4K, Q, K and A of the
clock, the dust term, the Legendre sector, and the lambda term. The objects came out as delta Q = sigma_t - Phi,
delta K = -(sigma + B)_xx - 3 Psi_t, delta A_x = Phi_x - sigma_tx (this equals -h d ln Q), and the gradient part of
delta^2 Q is -(sigma + B)_x^2 / 2. The dispersion was then taken from the averaged-Lagrangian matrix, with B kept in
the action and the gauge fixed in the equations. Exact within the Jeans swindle, in units with x^0 = c t,
K C = 4 pi G rho / c^2:

    omega^2 = k^2 (2 K C + lambda k^2) [k^2 (Z - K) - mu^2 Z] / [(2 + 3 lambda)(k^2 - 3 K C)(mu^2 Z + K k^2)],
    Z = K f + gamma_L F'' k^2

    T = d m_eff / d omega^2 on the mode = (2 + 3 lambda)(k^2 - 3 K C) / (K (2 K C + lambda k^2))

The wave energy has the sign of T. T is the same in the Newtonian and unitary gauges (T_N / T_U = 1), and on both
backgrounds. It does not depend on mu_K, f or gamma_L. Each dropped gauge equation holds on the mode (relative
residual 0 in three exact draws).

**Falling background** (A = 0, f = 1, F''(0) = 0), sub-horizon, SI:

    omega^2 = -[mu^2 / (mu^2 + k^2)] [4 pi G rho + lambda c^2 k^2 / (2 + 3 lambda)]

- **lambda = 0** (KA2). For k << mu, omega^2 = -4 pi G rho + (Q - 1) c^2 k^2 with Q - 1 = K rho / mu^2. That is
  OUT1 L3's sound speed together with the Jeans rate. For k >> mu the dust does not oscillate: its growth falls as
  mu^2 / k^2. The Legendre sector's A^2/2K term cancels the dust's pressure support there.
- **lambda > 0.** T > 0 and omega^2 < 0 at every k, so there is no propagating mode.
  - For k << mu this is a gradient instability, with rate sqrt(lambda / (2 + 3 lambda)) c k.
  - For k >> mu the rate saturates at sqrt(lambda / (2 + 3 lambda)) mu_K c.
- **lambda < 0.** omega^2 > 0 above k_g = sqrt(8 pi G rho / (|lambda| c^2)), and there T < 0: the mode is a ghost.
  - For k_g << k << mu the group speed is c_lambda = c sqrt(|lambda| / (2 - 3 |lambda|)).
  - For k >> mu it falls as c_lambda (mu/k)^3.
  - B1 shows this numerically at lambda = -1e-6: 212 km/s at k = mu/100, and 2e-4 km/s at k = 100 mu.
- **Mimetic limit** (mu -> oo; KA3). c_s^2 = -lambda / (2 + 3 lambda), which is gamma / (2 - 3 gamma) with
  gamma = -lambda. This is the mimetic-matter structure: one sign gives a sound speed with a ghost, the other gives a
  gradient instability. The finite stiffness and the Legendre sector do not change it, because T does not depend on
  them.

**Held background** (static clock, slaved P, W*'' from the Legendre form, KA7), mu = 0, sub-horizon, SI:

    omega^2 = [4 pi G Pi + lambda c^2 k^2 / (2 + 3 lambda)] [(f - 1) + L*^2 F'' k^2 / 2],   f in [1+x, (1+x)^2]

- **KA1.** With the metric frozen, the same build gives [4 pi G Pi + lambda c^2 k^2 / 2][f + L*^2 k^2 / 2]. That is
  SV2's closed form at alpha = 0, and at lambda = 0 it is OUT1 L4 (sympy residual 0).
- **Gravity mixing** changes f to f - 1. At k = 2 pi / R_k with lambda = 0 this gives 0.56-0.83 / 0.56-0.83 per Gyr,
  against L4's 1.33-2.44 / 1.38-2.54 per Gyr. L4's large-k speed sqrt(gamma_L F'' Pi) is unchanged.
- **lambda > 0 is HEALTHY** in every cell. At large k the group speed is c_g = k L* c sqrt(2 lambda / (2 + 3 lambda)).
  - At lambda = 1e-6 this is 62-113 km/s at 2 pi / R_k, and 3.7e5 / 3.9e5 km/s (above c) at the skin scale.
  - It exceeds v_k at the skin scale already for lambda of about 2e-13 to 2e-12. This is a closed-form estimate from
    that formula, not a scan.
  - These waves are inside the held region, and the falling region has no positive-energy mode to carry them out.
- **lambda < 0 is a GHOST** above k = sqrt(8 pi G Pi / (|lambda| c^2)).

## 3. Escape (check 2; `neon05.out` B2)

Band 2 pi / R_k to 2 pi / (0.11 pc). The WKB condition is omega >= 10 max(v_k / R_k, sqrt(4 pi G rho_d)), at the
cell's rho_d (64-183 rho_m0). The scans were monotone in every cell.

| line (per Mpc) | lambda > 0 | lambda < 0: lambda_esc over the 6 cells, canonical | alt |
|---|---|---|---|
| KiDS 1.00 / 0.77 | NO ESCAPING MODE | 0.6666-0.6667 (only as 1 + 3 lambda/2 -> 0, c_lambda -> oo) | 0.6666-0.6667 |
| SPARC 7.08 / 5.62 (reported) | NO ESCAPING MODE | 0.039-0.665 | 0.136-0.666 |
| z 3400, 198 | NO ESCAPING MODE | 2.31e-6 to 9.31e-6 | 2.54e-6 to 1.02e-5 |
| seeds 1e5, 1.8e6; BBN 8.89e6 | NO ESCAPING MODE | 5.92e-7 to 7.42e-6 (= 2 (v_k/c)^2 at the smallest k) | 6.51e-7 to 8.14e-6 |

The escaping waves sit at the long end of the band, at wavelengths of 21-213 kpc. At the galaxy-side stiffness every
band k is >> mu_K, so c_g carries the factor (mu/k)^3. Escape there needs the edge of the domain.

## 4. Size (check 3; `neon05.out` B2)

- **S-sign (graded).** T < 0 at every escaping (k, lambda), in every cell, on every line and both footings. The
  escaping waves carry negative energy. Emitting them adds energy to the front instead of removing it, so
  R_E <= 0 < 1 and the word is SIZE FAILS (NEGATIVE ENERGY), at any amplitude and for any front model.
- **S-wave-max (diagnostic here, since T < 0).** The generous bound at lambda_esc is P_w / P_out = 3e6-5.7e8 at the
  seed and BBN lines, 5e7-1e11 at z 3400, 2e12-7e15 at SPARC and 2e17-9e20 at KiDS. The term's magnitude is not what
  closes it; the sign is.
- **S-bound (the brief's bound flux).** It is graded as an upper-bound reading only and does not enter the word.
  - The infall's expansion at R_k^+ is K = -(5.0 to 10.6) e-25 / m, convergent, with d_r K > 0 in every cell. So
    S_r = -(lambda c^5 / 8 pi G) d_r K points outward for lambda < 0.
  - lambda_b, the lambda at which 4 pi R_k^2 S_r = P_out, is 8.4e-16 to 1.0e-13 (canonical) and 1.0e-15 to 1.3e-13
    (alt). That is about 1e49 |lambda| W.
  - This flux rides on the infall's own K(r) at every radius, with or without a front. It is not radiated, and it
    cannot satisfy E.
- **What a solved front would need.** The moving skin solved with the term in place, and the Cherenkov resonance
  omega(k) = (v_k + V) k in the infall's frame, on a positive-energy branch. In the falling region this term has no
  such branch at either sign.

## 5. Cost elsewhere (check 4; `neon05.out` A3-A5, B5)

- **(a) FRW** (sympy minisuperspace in N, a, tau, with the dust clock, radiation, baryons and Lambda).
  - H^2 = (8 pi G / 3) rho_tot / (1 + 3 lambda/2). The dust charge a^3 mu^2 (Q-1)/K is conserved, and the constraint
    is preserved by the other two equations.
  - G_N = G, because the static law is untouched (c). So G_cosmo / G_N = 1 / (1 + 3 lambda/2).
  - Every component's H^2 is rescaled by the same factor, so H(z) keeps its shape in fitted densities. The effect
    appears where a density is fixed independently: radiation from T_CMB at BBN.
  - H3 (|Delta H^2 / H^2| <= 0.067, my translation of the stiff-phase line): -0.0419 <= lambda <= 0.0479. H2 and H14
    PASS (no exchange term; the dust stays a^-3).
  - My reading, not graded: on the canonical footing, Lambda inferred from H0 would move by (1 + 3 lambda/2), and a0
    by its square root.
- **(b) growth.** delta omega^2 = -[mu^2 / (mu^2 + k^2)] lambda c^2 k^2 / (2 + 3 lambda), the same magnitude for
  either sign. Caps on |lambda|, the same on both footings unless shown as canonical / alt:

  | line | H5 (0.1 h/Mpc, z 0-3) | H6 (1 h/Mpc, z 0) | H7 (forest, z 2.5) |
  |---|---|---|---|
  | KiDS | 7.28e-7 / 7.30e-7 | 3.52e-6 / 4.28e-6 | 4.69e-6 / 7.90e-6 |
  | z 3400 | 7.24e-7 | 2.42e-6 | 3.88e-9 |
  | seeds, BBN | 7.24e-7 | 2.42e-6 | 3.76e-9 |

- **H12** (FRW today and each cell's falling region, k up to 2 pi / delta).
  - lambda < 0: a ghost sits below the skin scale unless |lambda| <= 1.22e-23 = 8 pi G rho_c0 (delta / 2 pi)^2 / c^2.
    This holds on every line and footing.
  - lambda > 0: the lambda-driven growth exceeds the Jeans rate unless lambda <= 2 (Q - 1) = 8 pi G rho_c0 /
    (mu^2 c^2), which is 4.0e-8 / 6.7e-8 (KiDS), 1.0e-12 (z 3400), 4.0e-18 and 1.2e-20 (seeds), 5.1e-22 (BBN).
- **(c) static law.** K = 0 identically for a standing clock, both in the spherical metric and in a general static
  diagonal one. The law, G_N and the static Solar System are untouched.
- **(d) tensors.** For the transverse-traceless mode on FRW, K = 3H exactly. The tensor action is lambda-free, and
  c_T^2 = 1 with no mass term. The preferred-frame PPN of a Solar System moving through the clock frame was NOT
  COMPUTED.
- **Published bounds, PROVISIONAL** (from memory, not read, not gating).
  - BBN: |G_cosmo / G_N - 1| of about 0.13 or less (Carroll and Lim 2004). That reads as about -0.077 <= lambda <= 0.10
    at alpha = beta = 0.
  - CMB and large-scale structure: per-cent level on G_cosmo / G_N (Audren et al. 2013, 2015), so |lambda| of order
    0.01.
  - PPN alpha_1 and alpha_2 of khronometric theory are proportional to alpha - 2 beta (Blas, Pujolas and Sibiryakov
    2011), so they do not bound lambda alone. This does not transfer here, because the screened Legendre term takes
    alpha's place.
  - Mimetic matter: c_s^2 = gamma / (2 - 3 gamma) (Chamseddine, Mukhanov and Vikman 2014), and a healthy sound speed
    comes with a ghost (Ramazanov et al. 2016; Ijjas, Ripley and Steinhardt 2016; Firouzjahi, Gorji and Mansoori
    2017). Section 2 reproduces that structure.

## 6. Verdict path, and POST HOC readings (A3)

Every pair (sign, stiffness line), on both footings, closes at the same first line. lambda > 0 closes at E, with
window [0, 1e3]. lambda < 0 closes at S. For lambda < 0 the window after E was [lambda_esc, 2/3), with
lambda_esc = 7.4e-6 (canonical) / 8.1e-6 (alt) at the seed and BBN lines, 9.3e-6 / 1.0e-5 at z 3400, and 0.6667 at
KiDS.

The following readings were made after seeing the numbers. They change no word.

- **With S and H12 set aside, lambda < 0 still closes.**
  - At the cosmological lines it closes at H5: escape needs 7.4e-6 to 1.0e-5, and H5 allows 7.2e-7. H7 alone allows
    3.8e-9, a factor of about 2000 short.
  - At KiDS it closes at H3: escape needs 0.667, and H3 allows 0.042.
  - So the closure does not rest on the ghost alone. Escape needs |lambda| of at least 2 (v_k/c)^2, about 6e-7 to
    1e-5, and the growth rows cap |lambda| below that.
- **MT2 freezes the metric**, which gives the falling clock a positive-energy lambda > 0 mode, as in SV2's leaf
  model. The window still closes.
  - Escape then needs 5.0e-7 to 8.1e-6, and the size bound is met, so S is NOT GRADED (upper bound only).
  - The frozen H12 formula closes it. Without that formula, H5 (7.2e-7) closes it on every line.
- **Why lambda = 0 has no outlet here either.** At lambda = 0 the falling region at k >> mu_K has no propagating
  mode, which matches OUT1 (c3).

## 7. Said plainly

- The K^2 term's flux does reach the falling region (NEON03's C1). Per unit lambda it is enormous: a lambda of 1e-15
  to 1e-13 would carry P_out. But it is a bound flux that rides on the infall's own expansion at every radius. It is
  not radiated.
- The only mode this term lets the falling clock propagate is a ghost (lambda < 0). Its outgoing waves carry negative
  energy, so they would heat the front rather than drain it.
- With lambda > 0 the falling clock has no propagating mode at all. The term turns the cold dust gradient-unstable up
  to k of order mu_K, and the rate then saturates at sqrt(lambda / (2 + 3 lambda)) mu_K c.
- This is the mimetic-matter no-go, a healthy sound speed only with a ghost, carried over to the record's finite
  stiffness. The energy sign T does not depend on mu_K, on the law's sector, or on the gauge.
- In the held region lambda > 0 is healthy and gives fast short-wavelength leaf waves. They stay inside, which is the
  PMX1 problem, not an outlet.
- The rows allow very little.
  - H12 allows |lambda| <= 1.2e-23 for lambda < 0, and 5e-22 to 7e-8 for lambda > 0, depending on the stiffness line.
  - H7 allows <= 3.8e-9 at the cosmological lines, and H3 allows about 0.04.
  - Escape needs |lambda| >= 5.9e-7, and only for lambda < 0.
- The static law, the tensor speed and the static Solar System are untouched exactly.

## 8. What was not computed

- No moving front was solved with the term in place. The size line is graded by sign. The wave magnitude is only a
  generous upper bound.
- No FRW perturbation theory beyond the Jeans-swindle sub-horizon limit. So the O(lambda K C) coefficient of the
  Jeans term is open (A2); no graded line uses it.
- Not done: the 1PN and preferred-frame PPN pieces, the alpha and beta khronometric terms, strong field.
- The multistream structure at R_k: K(r) is the single infalling stream's.
- The held background takes SV2's leaf Lagrangian for the P sector (background-P0 terms of order a0/omega dropped, as
  in SV2). The held dust-offset term is not included. The held lambda for c_g > v_k is a closed-form estimate, not a
  scan.
- Published bounds were not read (PROVISIONAL). No Lean certificate was written.

## 9. Files and compute

| file | contents |
|---|---|
| `CRITERIA.md`, `CRITERIA_SHA256.txt` | frozen criteria; hashes and UTC times of the criteria and of each AMENDMENTS.md version |
| `AMENDMENTS.md` | A1 (KA2/KA3 implementation, before any cell number), A2 (POST HOC, KA3 Jeans clause), A3 (POST HOC readings) |
| `neon05.py` | one script: Part A sympy (covariant pieces, dispersion, energy sign in two gauges, KAs, FRW, tensors, static), Part B numbers, grader |
| `neon05.out`, `neon05.json` | main run |
| `neon05_MT1.out`, `.json` | sign of lambda flipped inside the Lagrangian: held lambda > 0 becomes GHOST, the closing lines swap, KA1/KA3/KA5 fail: BITES |
| `neon05_MT2.out`, `.json` | metric frozen in the falling dispersion: lambda > 0 now closes at H12, not E: BITES |
| `time_main.txt`, `run_commands.txt` | timing and the exact commands |

Inputs read only: `closure_2026_11_24/MSE1_multistream_held_edge/mse1_numbers.json` and
`closure_2026_11_28/OUT1_outlet_in_the_action/out1_numbers.json`. KA6 reproduces OUT1's R_k, v_k, V, P_out and rho_d
exactly. The main run took 24 s of CPU, one process at nice 19, with peak resident memory 0.13 GB. Each twin took
about 24 s. A second main run reproduces `neon05.out` line for line, runtime lines aside. Nothing was downloaded,
committed or pushed, and no file outside this folder was edited.

kappa = 1/2 and 5.41 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not theory closed.
