This lane adds a new constant: v_*, and the shape of the function B (q, and s0 for the smoothed q = 1 member).

# NEON06 RESULT: triage of "dark-sector conformal repulsion" (2026-11-30 UTC)

Written by Claude (Opus) on a proposal from Gemini's model "Neon" (its third reply). It is not Neon's own work, and
Neon's estimates were not taken as given: every relation was re-derived (sympy) and every number recomputed (numpy, SI).
- Criteria: `CRITERIA.md`, sha256 5fd3fa70f78467c9a8ee951f1ee13d19fbbc35d8a9840d4e151cc63422d7bb19, frozen
  2026-11-30T00:15:25Z, before any script or number. Not blind (the criteria list what had been seen).
- Amendments (`AMENDMENTS.md`): A0 is an implementation note written before any number. A1 is POST HOC as to timing: two
  code faults found in reduced-grid development runs, and reporting added; no word changed.

Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. Adopts nothing. Nothing here says the data favour the framework or LCDM.

## 1. Words

| | canonical | alt |
|---|---|---|
| **Lane** | **DEAD ON PAPER** (HEALTH FAILS; LSB dwarf DEADLOCK) | **DEAD ON PAPER** (HEALTH FAILS; LSB dwarf DEADLOCK) |
| Health | **HEALTH FAILS**: a ghost from the clock-frame mixing, (mu_K v_*^2 B'/a0)^2 > F'(s) + Sigma B''(s) | **HEALTH FAILS**, same term |
| Nucleation | **DEADLOCK** in all five cells; no clearing start anywhere with the record's resolved baryons | **DEADLOCK** in all five cells; same |
| Endpoint | **NOT REACHED** (conditional reading: SHELL FAILS KiDS) | **NOT REACHED** (conditional reading: SHELL FAILS KiDS) |
| Known answers KA1-KA6 (+ projection check) | all PASS | all PASS |
| Twins | MT1 DEADLOCK everywhere (as required); MT2 CLEARS everywhere (as required; flips the word in every cell) | same |

Priors (frozen) against the outcome:
- HEALTH FAILS 85 %: it fails.
- Dust-dominated DEADLOCK 75 %: deadlock.
- A baryon-dominated start in the high-mass cells 60 %: none with the primary baryons; yes with point-mass baryons.
- LSB DEADLOCK 85 %: deadlock.
- Conditional SHELL FAILS 80 %: it fails.
- Lane DEAD ON PAPER 85 %: dead.

**Said plainly.**
- **Neon's own catch is real, and it is total.** With the cold part at the record's N-body-calibrated layout, the
  barrier never beats gravity where the cold part dominates.
  - The largest ratio over every v_* and every B in the family is 0.369-0.481 (canonical) / 0.372-0.484 (alt).
  - It sits at the layout's edge r_ta and is reached by B = s at v_* ~ 1000-2700 km/s.
  - A shape-free, v_*-free bound derived here caps it at 0.417-0.506 at every dust-dominated radius of every cell.
- **Dense cold matter switches the law off, as Neon said, and that is what locks it.**
  - In the cusp-dominated centre no configuration pushes the cold part outward at all. That is inside 1.0 kpc in the
    LSB dwarf and 0.1-0.5 kpc in the high-mass cells.
  - Elsewhere the push is at most half of gravity.
- **Clearing can start only inside the baryon core, and only for compact baryons.**
  - With the record's resolved baryons (Plummer, b = 0.3 r_M) it starts nowhere. In log M_b 9.4 the local ratio reaches
    5.7 there, but over a hill of only 0.3-0.5 of the cold part's kinetic scale.
  - With point-mass baryons it starts inside r_c = 0.9-2.5 kpc. That is well inside r_bd (4-28 kpc, where baryons stop
    dominating) and R_3 (33-167 kpc).
  - The LSB dwarf has no baryon-dominated radius at all.
- **Health kills it before any of that matters.**
  - Neon's W_eff is convex at fixed charge. But the clock's velocity is a kinetic variable too.
  - With P eliminated exactly and Phi by its constraint, the ultraviolet kinetic matrix has det = mu_K^2/(D - 1), where
    D - 1 = F'(s) + Sigma B'' - (mu_K v_*^2 B'/a0)^2.
  - The dust term's compressibility, mu_K^2/(4 pi G) at the BBN stiffness, multiplies the square of the key's slope.
    Health therefore needs v_*^2 B'(s) < (a0/mu_K) sqrt(F' + Sigma B''), with a0/mu_K = (0.570 / 0.627 km/s)^2.
  - The largest healthy v_* is 0.27-12.6 km/s across the family. There the barrier is at most 2.6e-5 of gravity.
  - Every configuration whose barrier reaches a tenth of gravity anywhere is a ghost: 0 healthy of 1002 (canonical) /
    1056 (alt).
- **The acceleration-key closure applies in effect.**
  - The record's closed acceleration keys (`02_RULED_OUT.md` 2.6 item 3; AEK1 Q4(i)) keyed a stiffness. This one keys
    the zero point.
  - The ghost does not use that difference. It comes from the cross term d^2 L_d/dp dw = -mu_K^2 v_*^2 B'/a0: the same
    mu_K^2 times key-slope-squared structure as AEK1's R = p (mu0 q0/g_c)^2.
  - So the zero point is not an escape. In Phase 1 the screened s is also a function of the cold density, which is
    closed key 6 in disguise.
- **KiDS would need the whole cold component pushed beyond about 1.3-3.5 Mpc.**
  - Partial expulsion leaves the law acting on the cold part's Newtonian mass. In deep MOND that gives up to
    sqrt(60.5) = 7.8 times the law at 1.4-2.6 Mpc.
  - The v_* that does this screens the law inside the galaxy in Phase 1 (Sigma = 82-89 at 10 kpc for B = s), so the
    deadlock only deepens.
  - Even then KRR1 fails, because inside 1 Mpc the model is then form A's.

## 2. The construct and the derivation (`neon06_derive.py`, every residual 0)

- **Dust.** c^2 (C Q - 1) = w - v_*^2 B(s) + O(1/c^2), with w = chi_t - Phi - chi_x^2/2.
  - In FLH1's normalisation, L_d = mu_K^2 w~^2/(8 pi G) and rho_d = mu_K^2 w~/(4 pi G).
  - The clock's Euler-Lagrange equation is continuity, and Dv/Dt = -grad(Phi + v_*^2 B + w~). So the dust feels
    **Phi_eff = Phi + v_*^2 B**, as Neon said.
  - c_s^2 = w~, and the Jeans wavenumber is exactly mu_K (a length of 0.11 pc).
- **P equation.** a/a0 = s/(1-s) + Sigma B'(s), with Sigma = 4 pi G rho_d v_*^2/a0^2. For q = 2 this is Neon's
  s/(1-s) + Sigma s (KA3). In spherical symmetry (g = g_N + p, a = g) it reads g_N/a0 = F(s) + Sigma B'(s), with
  F = s^2/(1-s). At Sigma = 0 it gives s = g/(a0 + g) (KA1).
- **Kinetic Hessian of L_eff(a, w), P eliminated exactly.** h_aa = 1/D and det = mu_K^2/D, with
  D = W'' + Sigma B'' - (mu_K v_*^2 B'/a0)^2 and W'' = 1/(1-s)^2.
  - At fixed charge (Neon's W_eff, the Routhian), d^2R/da^2 = 1/(W'' + Sigma B'') > 0. **Neon is right that this is
    convex.**
  - At fixed clock variable, the clock entry is mu_K^2 + m^2/D, which is negative when D < 0.
- **With the Newtonian constraint, mode k, k -> infinity (A0).** K_XX = 1/(D - 1) and det K = mu_K^2/(D - 1), so the
  pair is healthy only if D > 1.
  - Since W'' - 1 = F'(s) = s(2-s)/(1-s)^2, the line is **(mu_K v_*^2 B'/a0)^2 < F'(s) + Sigma B''(s)**.
  - At v_* = 0 this is AEK1's frame: C_law = 2 a0^2/(a0+a)^2 = 2 at a = 0, with the spin-0 combination (C/2)/(1 - C/2)
    (KA5). AEK1's pole is D = 1.
  - For the dust alone the clock entry flips sign below k = mu_K. That is the Jeans instability, not a ghost (A0).
  - F' + Sigma B'' is also the denominator of ds/dr below. The quantity that limits the barrier's gradient also sets the
    health line.
- **Nucleation identities.** ds/dr = (gamma_N' - Sigma' B')/(F' + Sigma B''). The outward force is
  f = (G/kappa)(kappa'/kappa G - gamma_N')/(F' + Sigma B''), with G = Sigma B' and kappa = 4 pi G rho_d/a0^2.
- **General bound.** B'' >= 0 only lowers f, so the supremum over the family is B = s (q = 1) at each radius. With
  F' >= 2F/s:

      N(r) = max over (v_*, B) of R(r) <= [rho_bar_N(<r) / (3 rho_d(r))] * Psi(alpha, beta),
      Psi = (alpha/2)(1 - sqrt(1 - beta/alpha))^2  for 0 < beta <= alpha;   0 for beta <= 0;   no bound for beta > alpha

  - alpha = -dln rho_d/dln r and beta = -dln g_N/dln r.
  - rho_bar_N/(3 rho_d) = g_N/(4 pi G rho_d r) = (1 + g_b/g_d)/eta, with eta = dln M_d/dln r.
  - In words: the barrier can beat gravity only where the local cold density is far below the mean enclosed Newtonian
    density and g_N falls faster than the cold density. Where the cold part dominates, beta < alpha and the bound is
    finite.
- **Neon's r_eq** (point mass, deep MOND, unscreened). Barrier/gravity = (v_*^2/a0) r_M^(q-1)/r^q, so
  r_eq = (v_*^2/a0)^(1/q) r_M^(1-1/q) (KA4).
- **A static cleared region of a single-valued clock needs negative charge.**
  - There w~ = E - Phi_eff < 0, so rho_d < 0 (H5) and c_s^2 < 0 (a gradient instability). A stationary flow only lowers
    w~.
  - At the BBN stiffness |rho_d| = mu_K^2 |w~|/(4 pi G) ~ 1e-12 kg/m^3 (about 1e7 Msun/pc^3) for |w~| = (100 km/s)^2.
    Hand arithmetic: 8.30e-32 x 1e10 / 8.387e-10.
  - So Phase 2 as a static clock state does not exist with the record's symmetric dust term. It needs a non-static
    clock (zero-charge streamlines flowing out) or a one-sided dust term, and neither is in the record.
- **MT1** (sign of v_*^2 flipped): a/a0 = s/(1-s) - Sigma B' (anti-screening), Phi_eff = Phi - v_*^2 B,
  D_t = W'' - Sigma B'' - (mu_K v_*^2 B'/a0)^2.

## 3. Numbers (`neon06_numbers.out`, `.json`)

Set-up:
- Cells at z = 0. Log M_b 9.0 is the LSB dwarf: Plummer b = 1.5 r_M, peak g_b = 0.171 a0. Log M_b 9.4, 10.45, 10.9 and
  11.5 use Plummer b = 0.3 r_M; brackets are a point mass, 0.1 r_M and 1.0 r_M (LSB bracket 2.0 r_M).
- Cold part at RRG1's reference NFW layout out to r_ta. mu_K = 8.89e6 per Mpc.
- Grids: v_* from 1e-3 to 3e5 km/s in 0.025-dex steps; 16 members of B; 800 radii from 0.01 r_M to r_ta.

### 3.1 Nucleation, primary baryons (canonical / alt)

| log M_b | R_3 (kpc) | dust-dominated max N (at r_ta; B = s at v_* in km/s) | analytic bound max, dust-dominated | baryon-dominated max N; largest hill / sigma^2 | word |
|---|---|---|---|---|---|
| 9.0 (LSB) | 24.4 / 24.4 | 0.481 (1000) / 0.484 (1059) | 0.506 / 0.506 | no baryon-dominated radius; 0 / 0 | DEADLOCK / DEADLOCK |
| 9.4 | 33.2 / 33.2 | 0.465 (1122) / 0.467 (1259) | 0.491 / 0.491 | 5.67 / 5.77; 0.32 / 0.53 | DEADLOCK / DEADLOCK |
| 10.45 | 74.6 / 74.5 | 0.416 (1679) / 0.421 (1778) | 0.453 / 0.453 | 0.16 / 0.31; 0 / 0 | DEADLOCK / DEADLOCK |
| 10.9 | 105.4 / 105.4 | 0.397 (1884) / 0.401 (2113) | 0.438 / 0.437 | 0.10 / 0.15; 0 / 0 | DEADLOCK / DEADLOCK |
| 11.5 | 167.4 / 167.3 | 0.369 (2371) / 0.372 (2661) | 0.417 / 0.417 | 0.06 / 0.08; 0 / 0 | DEADLOCK / DEADLOCK |

- The bound is finite at every dust-dominated radius (beta <= alpha there). No grid value exceeds it, nor the
  closed-form q = 1 supremum: 0 violations, and grid max / supremum = 1.0000.
- In the cusp-dominated centre the best configuration's ratio is <= 0. That is inside 1.0 kpc (LSB dwarf) and
  0.1-0.5 kpc (10.45-11.5).
- With the health line applied, the largest ratio over the primary cells is 2.2e-5 (canonical) / 2.6e-5 (alt).

Baryon brackets (reported). The word is DEADLOCK in every cell and bracket. The table gives baryon-dominated max N;
largest hill / sigma^2; and the start radius r_c (kpc), where one exists.

| log M_b | point mass, canonical | point mass, alt | b = 0.1 r_M, canonical | b = 0.1 r_M, alt | b = 1.0 r_M | r_bd (kpc) |
|---|---|---|---|---|---|---|
| 9.4 | 274; 3.08; r_c 1.13 | 4.8e3; 3.73; r_c 1.27 | 67; 1.62; r_c 1.06 | 59; 1.99; r_c 1.22 | 0.03 / 0.04; no start | 4.3 |
| 10.45 | 771; 1.84; r_c 1.67 | 234; 2.24; r_c 2.10 | 25; 0.84; no start | 77; 1.08; r_c 1.73 | no baryon-dominated radius | 11.0-11.1 |
| 10.9 | 430; 1.48; r_c 1.79 | 3.5e3; 1.79; r_c 2.54 | 17; 0.63; no start | 18; 0.80; no start | none | 16.6-16.7 |
| 11.5 | 221; 1.10; r_c 0.88 | 335; 1.31; r_c 2.22 | 119; 0.40; no start | 31; 0.53; no start | none | 28.3-28.4 |
| 9.0, b = 2.0 r_M | | | | | no baryon-dominated radius; no start | |

### 3.2 Health (UV kinetic matrix; v_*,ghost is the largest v_* passing (a)-(c) in that cell)

| B | v_*,ghost (km/s), canonical, cells 9.0 / 9.4 / 10.45 / 10.9 / 11.5 | alt | max R at v_*,ghost (canonical) |
|---|---|---|---|
| q = 1 (B = s) | 0 (fails at FRW: B'(0) = 1) | 0 | - |
| q = 1.1 | 0.34 / 0.34 / 0.38 / 0.38 / 0.40 | 0.36 / 0.36 / 0.40 / 0.42 / 0.42 | 2.1e-7 to 2.6e-6 |
| q = 1.25 | 0.42 / 0.45 / 0.47 / 0.47 / 0.50 | 0.47 / 0.47 / 0.50 / 0.50 / 0.53 | 3.1e-7 to 4.3e-6 |
| q = 1.5 | 0.67 (all) | 0.75 (all) | 5.1e-7 to 8.6e-6 |
| q = 2 | 1.00 (all) | 1.12 (all) | 9.6e-7 to 1.6e-5 |
| q = 2.5 | 1.26 / 1.19 (others) | 1.33 (all) | 1.2e-6 to 1.8e-5 |
| q = 3 | 1.50 / 1.41 (others) | 1.68 / 1.50 (others) | 1.4e-6 to 2.2e-5 |
| q = 4 | 2.24 / 1.68 (others) | 2.51 / 1.88 (others) | 1.5e-6 to 2.2e-5 |
| q = 6 | 4.73 / 2.11 (others) | 5.62 / 2.37 (others) | 1.5e-6 to 2.0e-5 |
| q = 8 | 10.6 / 2.51 (others) | 12.6 / 2.82 (others) | 1.4e-6 to 1.7e-5 |
| smoothed, s0 1e-4 to 1e-2 | 0.27-0.36 | 0.30-0.38 | 1.7e-7 to 2.1e-6 |
| smoothed, s0 0.1 / 0.3 / 1 | 0.45 / 0.63 / 1.06 (all) | 0.50 / 0.71 / 1.12 (all) | 2.7e-7 to 1.5e-5 |

- Clearing-relevant configurations (max_r R >= 0.1 in some cell): 1002 (canonical) / 1056 (alt). Healthy in every
  cell: 0 / 0.
- Scale of the ghost: a0/mu_K = 3.2489e5 / 3.9263e5 m^2/s^2, that is (0.570 / 0.627 km/s)^2. Hand check:
  9.3603e-11 x 3.0857e22 / 8.89e6 = 3.249e5.
- The members with q > 2 are degenerate at FRW (D = 1 at s = 0). That is AEK1's inherited strong coupling, and is not
  counted as a fail.
- The dust's own sector is healthy wherever N_d > 0 (c_s^2 = w~ > 0). A static cleared region is not (section 2).

### 3.3 Phase 2 endpoint (static estimate; a conditional reading, since nucleation is DEADLOCK)

v_* needed for clearing to reach a given radius (0.1-dex grid, dust-free barrier on the baryons; canonical / alt):

| requirement | B = s (q = 1) | q = 2 |
|---|---|---|
| r_eq >= R_3 | 316-794 / 316-1000 km/s | 1259-2512 / 1585-2512 km/s |
| r_eq >= 300 kpc | 1000 / 1259 km/s | 3981-15850 / 5012-19950 km/s |

Partial expulsion fails KiDS. Example, log M_b 10.45, canonical, B = s, ESD ratio to the law:

| v_* (km/s) | r_eq (kpc) | 30 kpc | 100 kpc | 200 kpc | 300 kpc | 1 Mpc | 0.5-1 Mpc | 1.4-2.6 Mpc |
|---|---|---|---|---|---|---|---|---|
| 501 | 76 | 1.00 | -0.29 | 4.36 | 5.28 | 7.10 | 6.80 | 7.89 |
| 1000 | 336 | 1.00 | 1.00 | 1.02 | 1.63 | 4.60 | 2.59 | 7.89 |
| 1995 | 1368 | 1.00 | 1.00 | 1.00 | 1.00 | 1.10 | 1.03 | -2.40 |
| 3162 | 3451 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.04 |

- The 7.89 at 1.4-2.6 Mpc is the law acting on the expelled cold part's Newtonian mass: sqrt(1 + 59.5) = 7.8 in deep
  MOND, a double count.
- Negative values are the ESD hole of a shell lying just outside R.

The H9 window (H9a and H9b in all three KiDS cells, shell on [r_eq, 2 r_eq]):
- It opens only once the cold part sits beyond r_eq = 1.3-2.6 Mpc. That needs v_* from 1995 / 2512 km/s (B = s and
  s0 <= 1e-3); 2512 / 3162 (q = 1.1); 3981 / 5012 (q = 1.25, s0 = 1e-2); 1.0e4 (q = 1.5); 1.6e4-5.0e4 (s0 = 0.1-1);
  5.0e4 (q = 2); 2.5e5 (q = 2.5). For q >= 3 it is empty up to 3e5 km/s.
- At the window's lowest v_*, Sigma at the Phase 1 reference density is 82 / 89 at 10 kpc (B = s), 5.2e4 / 3.6e4
  (q = 2) and 1.3e6 / 8.9e5 (q = 2.5). At R_3 it is 1.6 (B = s) to 1.0e3 (q = 2) on canonical. **The v_* that KiDS
  needs screens the law in the galaxy itself.**
- **KRR1** (log M_b 10.9, corner "c only"): passes at no v_*, for no B and no bracket.
  - Inside the H9 window the model inside 1 Mpc is the law alone, with ratios 1.000-1.004 at 30-300 kpc. KRR1 fails
    that as it fails form A: G200, G300 and G1M (canonical A = 1.222 / 1.262 / 1.403, sigma 0.069 / 0.072 / 0.063).
  - Nearer shells fail H9 first, through the double count and the hole.
- **Conditional reading: SHELL FAILS KiDS** on both footings: 0 passing configurations out of 16 B x 55 v_* x 4
  brackets. The cold mass left inside R_3 is 0 at every v_* in the H9 window.

### 3.4 Cosmology and inheritance (reported)

**Sigma at recombination** (z = 1090, mean cold density):

| v_* | canonical | alt |
|---|---|---|
| largest v_*,ghost (10.6 / 12.6 km/s) | 31 | 30 |
| v_* for r_eq >= R_3 (B = s: 501 / 631 km/s) | 7.0e4 | 7.6e4 |
| v_* for r_eq >= R_3 (q = 2: 1995 km/s) | 1.1e6 | 7.6e5 |
| lowest H9-window v_* (B = s) | 1.1e6 | 1.2e6 |

For every v_* that could clear a galaxy, the law's P is suppressed at recombination by a factor of order Sigma. Neon's
"automatic CMB screening" holds for those values. On FRW itself P = 0 anyway.

**The forest** (z = 2, mean density):
- Sigma is 1.5e-3 at 501 km/s and 0.37 at 7943 km/s (canonical). Times 1 + delta, that is still no screening for the
  B = s values.
- The barrier does act on the web's dust there. For a mode with delta = 1 at k_h = 1.5 h/Mpc, barrier/gravity is
  v_*^2 s^q k/g:

| v_* (km/s) | B = s, law on | B = s, AEK1's web line | q = 2, law on |
|---|---|---|---|
| 501 | 0.26 | 0.010 | 0.0017 |
| 1000 | 1.04 | 0.039 | 0.0068 |
| 1995 (lowest H9 window, B = s) | 4.2 | 0.15 | 0.027 |
| 7943 | 66 | 2.4 | 0.43 |

- At the v_* the H9 window needs, the barrier is 0.15-4 times gravity on forest-scale dust. That is a pressure-like
  term on the forest (H7 at risk; not graded). NEON04 found AEK1's law on at these scales, which is the "law on" column.
- **Inherited from AEK1 and assumed, not solved:** the frame's central fold (8.6 r_M/s); the mode-speed window, open
  only for low-mass cells and empty at the strict web line; the c14 = 0 tuning; strong coupling at a = 0; the frame
  standing with a^(u) = g.

## 4. Wrong twins

- **MT1** (sign of v_*^2 flipped: attractive, anti-screening). DEADLOCK in all 10 cell-footings. The largest outward
  ratio anywhere is 0.0014-0.038. Solver failures: 0 of 4.35e6. It meets its requirement. It does not flip the word,
  because the frozen word is already DEADLOCK.
- **MT2** (screening removed from the P equation, barrier kept: Neon's unscreened picture). CLEARS in all 10. The
  clearing extends into dust-dominated radii (1.0-2226 kpc) and inside R_3, with max ratio 1.1e5-1.6e6. It meets its
  requirement and **flips the nucleation word in every cell**. The deadlock therefore comes from the screening, not from
  the code.
- A1's development fault, the barrier's sign wrong in the hill test, also flipped every word, to CLEARS: an accidental
  third twin.

## 5. Known answers

- KA1: v_* = 0 gives K|P| = a0 g/(a0 + g) at every radius (max relative error 4.4e-16).
- KA2: the reference layout reproduces RRG1's C_R(<R_k) in FLH1's 12 cells exactly (max relative error 0). It gives
  FLH1's printed M0 range: s_k 0.780-1.704 (canonical) / 0.708-1.539 (alt).
- KA3: Neon's q = 2 screened equation, and Phi_eff = Phi + v_*^2 B (sympy, residual 0).
- KA4: Neon's r_eq, numeric over formula minus 1 at r_eq = 500 r_M: -0.0031 / -0.0024 (canonical, q = 1 / 2),
  -0.0034 / -0.0021 (alt).
- KA5: at v_* = 0 the kinetic matrix reduces to AEK1's C_law and its pole (sympy).
- KA6: r_M(10.45, canonical) = 6.4783 kpc in SI; a0/mu_K as above.
- Projection check (implementation): the ESD of a point mass is right to 1e-15, and of an SIS to 1.1e-6.

## 6. What was not computed; limits

- **No evolution.**
  - Nucleation is static: forces and hills on the Phase 1 state.
  - The 1D collapse that this triage was meant to gate was not run. Neither was the race between infall and clearing,
    nor the Phase 2 front.
- **Newtonian, spherical, static backgrounds.**
  - Not included: the relativistic aether equations, the v.grad v part of a^(u), flows in the kinetic matrix, and the
    frame's own gradient terms (AEK1's c_i).
  - Health is graded in the ultraviolet only (A0).
- **The layout.**
  - RRG1's NFW, truncated at r_ta, with no cold matter beyond it apart from the Sigma-floor bracket.
  - The dust-dominated maxima sit at r_ta. Because the bound grows like 1/eta, a layout continued beyond r_ta would
    raise it slowly.
  - A multi-stream halo is treated as one fluid. Each stream adds the same mu_K^2/(4 pi G) to the ghost term, so one
    stream is the most favourable case.
- **Phase 2 lensing.**
  - Cells at z = 0, against KiDS data at z ~ 0.3.
  - No neighbours, two-halo term or hot gas; KRR1's "c only" corner.
  - H9b is read on the ESD ratio at 30 kpc-1 Mpc.
- **The cosmology rows** are order-of-magnitude: a mode with delta = 1 at k_h = 1.5-1.9 h/Mpc, with s on the web
  bracketed.
- Not done: a Lean certificate; clusters, growth and the CMB.

## 7. Files and compute

- Criteria and amendments: `CRITERIA.md`, `CRITERIA_SHA256.txt`, `AMENDMENTS.md` (A0; A1 POST HOC as to timing).
- Derivation: `neon06_derive.py` (`neon06_derive.out`, `.json`).
- Numbers: `neon06_numbers.py` (`neon06_numbers.out`, `.json`; the JSON is compact, with radial arrays at every fourth
  point). Twins: `neon06_numbers_MT1.out` / `.json` and `neon06_numbers_MT2.out` / `.json`.
- Logs: `run_main.log`, `run_MT1.log`, `run_MT2.log`, `time_main.txt` (the twins' stderr was empty and is not kept),
  `run_commands.txt`.
- Inputs, read only: RRG1 `rrg1_budget.json` and KRR1 `krr1.json`. Nothing downloaded. Nothing committed.
- Compute, one process at a time at nice 19:
  - graded main run 334 s (216 s user, peak 0.88 GB);
  - re-run after a storage-only change 326 s, identical apart from the relabelled cosmology rows and timings;
  - MT1 30 s, MT2 2.4 s, derivation 0.7 s, four development runs of about 6 s each.

## Lead session's check (2026-11-30, after this lane landed)

- **The re-runs.** The lead session re-ran the graded `neon06_numbers.py` twice. `neon06_numbers.out` reproduces
  line for line apart from timings. In `neon06_numbers.json`, every difference is a NaN entry against a NaN entry
  (125 leaves, which never compare equal) or the log and timing fields; no number differs. The lane's own outputs were
  restored afterwards.
- **The hill-test sign** in the code (`Pe = Phi + sgn v_*^2 B`, sgn = +1 in the main run and -1 in MT1) matches the
  derivation's D2, Phi_eff = Phi + v_*^2 B. So A1's first fix brought the code to the derivation; it is not a free
  choice.

kappa = 1/2 and 5.41 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Adopts nothing. Not theory closed.
