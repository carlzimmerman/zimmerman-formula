Written by Claude (Opus) as a follow-up to NEON07 on an opening named in round 3 to Gemini's Neon; not Neon's work.

# NEON08 RESULT: is there ANY dropping key that stays healthy on dust-filled backgrounds? (2026-11-30 UTC)

- Criteria: `CRITERIA.md`, sha256 5b70c3ce907ac278b2cda84fdc551943ca7a1b44b9feeeb0d4e4798dfd575773, frozen
  2026-11-30T02:12:49Z, committed alone (bcbdbf7564) before any script or number. Not blind: the criteria list what had
  been seen and reasoned before freezing.
- Amendments (`AMENDMENTS.md`): A0 implementation choices; A1 POST HOC as to timing (KA3's quoted literal was my
  rounding error; the comparison follows the criteria's own definition); A2 POST HOC analyses, reported apart in
  section 7. No frozen word was set from a faulty run.

Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Nothing here says the data favour the
framework or LCDM.

## 1. Words

| path | canonical | alt |
|---|---|---|
| **P1**, the brief's path: every density from 0 to the reference layout's value at the radius whose law value is s | **A KEY EXISTS (CANDIDATE, explicit)**: 16 of 24 members of family C pass | **A KEY EXISTS (CANDIDATE, explicit)**: 16 of 24 |
| **P3**, the barrier clears: the polarization at a radius rises while that radius's dust is still there | **NO KEY EXISTS (THEOREM T1, hypotheses named)** | **NO KEY EXISTS (THEOREM T1, hypotheses named)** |
| Known answers KA1-KA5 | all PASS | all PASS |
| Twins | MT1 (drop the (mu^2)'' term): KA2 changes (0 of 16 psi = 0 members fail, against 15), every member passes even at 1e30 x rho_bg; Lean mutants fail. MT2 (flip F'): the BBN key's margin is -1.81 at every s, 0 of 24 pass. Both bite. | same |
| Lean | `NEON08.lean` (10 theorems) exit 0; `NEON08_MUTATE.lean` 3 errors, exit 1 | |

The headline answer to the brief is the P1 word. The P3 word stands beside it; they are not merged.

Priors (frozen) against the outcome:
- P1: candidate 55 % -> candidate.
- P3: theorem 85 % -> theorem.

**Said plainly.**
- **NEON07's closure does not extend to all keys as the brief posed it.** On the brief's density path a smooth key exists
  that drops from the BBN line to 480 / 487 per Mpc. It lifts the barrier to 0.11 of gravity at the lift point and
  stays healthy at every density of the path. The same holds on both footings.
- **What NEON07's tanh ramps actually hit.** The cost of a drop is the growth of u = 1/mu_eff, not of ln mu_eff.
  - A tanh ramp in ln mu_eff^2 makes u rise exponentially at its bottom corner. That is where NEON07's members failed.
  - Health caps the rate of growth of u at about sqrt(F')/(K rho) per unit of p.
  - Over s = 0.01 to s_g the path's densities allow u to grow to about 65 / 62 times 1/mu_lift.
  - A key that spreads its drop over the outskirts, where the path's densities are low, uses a little of that budget.
- **The catch is the path, and it is a big one.** P1 puts at each s only the reference density of the radius whose law
  value is s. The key drops at s = 0.01 to 0.05. A radius whose polarization is still passing through that range must
  then hold no more than the outskirts' density.
  - For the candidate shown below, the dust at the lift point must already be down to 1.5 % (canonical) / 1.8 % (alt)
    of its reference value before its polarization passes the key's drop (POST HOC, PH1).
  - So P1 assumes that the dust is cleared before the barrier exists. Clearing the dust was the barrier's job.
- **If the barrier does the clearing (P3), no key exists.** This is a theorem. The density coefficient of the health
  line does not contain the barrier. Under the reference layout's cusp every density is met at every s, and then
  health forces (mu_eff^2)'' <= 0.
  - A concave mu_eff^2 that starts at the BBN value and stays positive to s = 0.99 has mu_eff(s_g) > 6.47e6 / 6.66e6
    per Mpc.
  - Lifting needs less than 587 / 595 per Mpc, a factor of 1.1e4 lower.
- **Without the cusp** (P3 cut at x = 0.1, 1.1e-20 kg/m^3), every passing member fails by a factor of 1e5 to 1e9. The
  bound T2 also excludes lifting there, if the key has stopped dropping by s = 0.9 (POST HOC, PH2).
  - T2 does not exclude the lift point's own density (2.2e-22) at any landing point. Between the brief's path and the
    cusp there is ground that this lane did not close.
- **Escapes, each named.**
  - *The cross term with psi'.* It is not used: in family C the barrier is off while the key drops.
  - *A psi chosen to cancel.* It cannot cancel the n^2 term, which is psi-free (T1's mechanism).
  - *Densities the clearing never visits, and a key that drops only where rho_d is small.* Both are exactly how the
    candidate passes P1. That is the path's assumption, not something the key does.

## 2. The health line over all keys (sympy residuals 0; Lean `f_m_form`, `n2_coeff`, `f_total`)

Normalisation as NEON07: p = K|P| = a0 s, ' = d/dp, n = K rho_d. Write u = 1/mu_eff and chi = psi'/u. Health (UV, Phi
eliminated, Z_a = 0) is D > 1, that is F'(s) = s(2-s)/(1-s)^2 > f(n):

    f(n) = chi^2 + n (3 chi u' - u chi') + n^2 (3 u'^2 - u u'')
         = (chi + 2 n u')^2 - d/dp [ n u chi + n^2 u u' ]        (n constant)

- f equals NEON07's Kc_pp(key) = (mu^2)'' w~^2/2 - 2 (mu^2)' w~ psi' - mu^2 w~ psi'' + mu^2 psi'^2 with w~ = n/mu^2. The
  brief's form is right (KA1b).
- The n^2 coefficient 3u'^2 - u u'' is (mu^2)''/(2 mu^4). It contains no psi (KA1c).
- Kc_hp drops out of the UV determinant: det K = mu^2/(D - 1), K_XX = 1/(D - 1) (KA1e, KA1f).
- Equivalently, J(n, p) = n psi + n^2/(2 mu^2) + V(p), with V'' = F', must be jointly convex in (n, p) at every visited
  point (KA1g).
- u = 1/mu_eff is a length, chi is a pure number, n u' and n u chi' are pure numbers (SI check).

## 3. Theorem T1 (P3)

**Statement.** Assume:
- (h1) NEON07's health line: UV, WKB, Z_a = 0, flow terms dropped;
- (h2) the key class Kc = (mu_eff^2/2)(h - psi)^2, for any C^2 barrier psi;
- (h3) health at every dust density n >= 0 at every s in [0.01, 0.99];
- (h4) m = mu_eff^2 continuous on [0.01, 0.99], twice differentiable inside, positive, and m(0.01) = mu_K^2.

Then m is concave on [0.01, 0.99]. For every s_g inside the interval, m(s_g) > mu_K^2 (0.99 - s_g)/(0.98).

**Proof (Lean `T1`).**
1. f is quadratic in n with leading coefficient m''/(2m^2) (`n2_coeff`).
2. Health for every n >= 0 forces that coefficient <= 0 (`quad_lead_nonpos`), so m'' <= 0
   (`health_all_n_forces_m2_nonpos`).
3. m is then concave (Mathlib `concaveOn_of_deriv2_nonpos`, used in `T1_concave`).
4. The chord inequality with m(0.99) > 0 gives the bound (`chord_bound`).

Concavity in p and in s are the same, since p = a0 s.

**Numbers.** s_g = 0.47113 / 0.44072, so mu_eff(s_g) > 6.469e6 / 6.656e6 per Mpc. Lifting needs mu_eff(s_g) < mu_lift,1 =
587.17 / 594.67 per Mpc (ratio 1.10e4 / 1.12e4; `T1_no_lift`).

**Does (h3) hold on P3?** The reference layout is NFW, and rho_ref y/A -> 1 as y -> 0, so it is unbounded. Under P3 every
radius inside r(s) is met at s with its own reference density, so every n >= 0 is visited.

**Hypotheses the result needs, and what dropping each does.**
- (h3) is load-bearing. With a finite ceiling N the n^2 term can be balanced by psi'' and the linear terms, and T1 says
  nothing. P1 and the lift-point density are such cases.
- (h1) is NEON07's test. A full nonlinear stability analysis, or Z_a != 0, is not covered. NEON07 showed that Z_a >= 0
  only makes the line stricter; Z_a < 0 is not covered.
- The barrier need not be off, and psi may take any sign or shape: T1 does not use psi.
- The key needs to be C^2 only on the open interval. Corners in m' that make m'' a positive delta are excluded by (h3)
  in the limit, and are not covered as a distribution.

## 4. The candidate (P1)

Family C (frozen). The key is

    u(s) = 1/mu_K + (u_L - 1/mu_K) S(x),   x = clip(ln(s/0.01)/ln(s_b/0.01), 0, 1),   S(x) = 35x^4 - 84x^5 + 70x^6 - 20x^7

with u_L = lambda/mu_lift,0.9. The barrier is chi(s) = 0.9 sqrt(F'(s)) S(y) with y = ln(s/s_b)/ln(s_c/s_b) and
s_c = sqrt(s_b s_g). It is switched on only after the key has landed.

The member shown, s_b = 0.05 and lambda = 1.1 (it passes on both footings and also passes R1):
- mu_eff = mu_K for s <= 0.01 and 480.41 / 486.55 per Mpc for s >= 0.05, with the C^3 step in ln s between;
- psi_s = a0 chi u, with s_c = 0.1535 / 0.1484;
- F_bar/g = 0.110 at 10 kpc in the 10.45 cell.

| | canonical | alt |
|---|---|---|
| lift point s_g; 1/mu_lift,1 | 0.47113; 1.7031 kpc | 0.44072; 1.6816 kpc |
| members passing P1 (min margin > 1e-3 on G1 and G2, lift >= 0.1) | 16 of 24: every s_b with lambda 1.1 and 2; none with lambda 10 | same |
| shown member: min margin over the path; where the key drops | 0.190 (the barrier at 0.9 of its vacuum line); 0.978 | 0.190; 0.975 |
| lambda = 10 (mu_L 52.8 / 53.5): worst margin | -0.56 to -4.9, at s 0.013-0.12 | -0.76 to -4.9 |
| budget int sqrt(F')/(K rho_hi) dp over [0.01, s_g] (reported) | 111.8 kpc = 65.7 x 1/mu_lift,1 | 104.6 kpc = 62.2 x |
| rho_hi at s = 0.01 / 0.05 / 0.12 / s_g / 0.99 (kg/m^3; the 9.4 cell sets it) | 3.7e-26 / 3.3e-24 / 2.8e-23 / 4.8e-22 / 1.1e-20 | 4.9e-26 / 4.1e-24 / 3.4e-23 / 4.8e-22 / 1.2e-20 |

Reported checks for the passing members (frozen, not graded):
- **R1, cells 8.0 and 9.0 and z = 0.3 added.** With lambda = 1.1, the members s_b = 0.02 to 0.2 pass on both footings
  (s_b = 0.015 passes on canonical only, and s_b = 0.3 fails, margin -0.06 / -0.04). Every lambda = 2 member fails. The
  dwarf cell 8.0 is denser at the same s.
- **R2, P3core (1.14e-20 / 1.26e-20 kg/m^3 at every s).** Every member fails, by margins of -4.0e5 to -3.5e9 (canonical)
  and -3.3e5 to -2.8e9 (alt).
- **R3, NEON07's own frozen test (each density 1e-27 to 1e-22 at every s).** No member passes 1e-22. The shown member
  is healthy up to 1e-24. NEON07's frozen test is stricter than P1, since it puts 1e-22 at s = 0.02.

## 5. Known answers and twins

- **KA1** (7 sympy identities): residual 0.
- **KA2**, NEON07's A7 table from this lane's own analytic code: lift 52.8 / 5.28 / 0.528 / 0.0528 (canonical) and
  53.5 / 5.35 / 0.535 / 0.0535 (alt). The lowest failing densities are 1e-27/1e-27/1e-26/1e-25 ... 1e-24/1e-24/1e-23/1e-22
  for all 16 members per footing, equal to neon07.json. 15 of 16 psi = 0 members fail. PASS.
- **KA3**, the BBN-constant key: F_bar/g 5.944e-6 / 6.020e-6, equal to 0.9 x NEON07's cap (A1), and margin 0.1900 at every
  s and density. PASS.
- **KA4**: r_M(10.45, canonical) = 6.47839 kpc. PASS.
- **KA5**: the reference layout's mass to r_ta equals X M_b (relative 2e-10), X = 59.486 / 59.503. PASS.
- **MT1** (the n^2 term dropped):
  - The psi-at-line rows of KA2 do not change. In NEON07's family the barrier's cross term 3 n chi u' (the barrier was on
    while its key dropped) fails them on its own at the same densities.
  - The psi = 0 rows go to 0 of 16 failing. Every member of family C becomes healthy even at 1e30 rho_bg.
  - Lean mutants `mut_drop_n2_identity` and `mut_drop_n2_forces` fail.
  - It bites.
- **MT2** (F' flipped): KA2 and KA3 fail, the BBN key's margin is -1.81 everywhere, 0 of 24 members pass, and
  `mut_flip_vacuum` fails. It bites.

## 6. Limits

- The health test is NEON07's: UV, WKB, Z_a = 0, flow terms dropped. It is not a nonlinear analysis.
- The (s, rho) a clearing visits is not computed by any dynamics here. The two words rest on the two frozen paths.
  - P1 is the brief's.
  - P3 is the barrier-driven reading.
  - A real clearing path lies in between, and its shape is the joint itself, which the record does not derive.
- s maps to radius through the point-mass law (NEON07's map). Extended baryons change which radius has which s near
  the centre.
- The cells are spherical NFW reference layouts at z = 0 (P1: 9.4 / 10.45 / 11.5). Discs, satellites, groups, clusters
  and earlier epochs are not in the visited set. R1 shows that adding the dwarf cell 8.0 already removes the lambda = 2
  members.
- The candidate is one explicit construction, not an optimum. The lambda = 10 failures mean only that family C does not
  reach mu_L = 53 per Mpc.
- Two new free functions (the key and the barrier) are needed. The candidate is tuned to the reference densities, and
  it is a CANDIDATE, not a result.
- PROVISIONAL from memory: none. The BBN line and the reference layout are the record's.

## 7. POST HOC (A2; decided after the graded numbers; no word changes)

- **PH1, what P1 presupposes.** Each passing member stays healthy where its key drops only up to a constant density of
  1.9e-25 to 1.8e-23 kg/m^3 (canonical) or 2.4e-25 to 2.2e-23 (alt).
  - That is 0.09 % to 8 % (canonical) or 0.1 % to 10 % (alt) of the reference density at the lift point (2.16e-22,
    10.45 cell, 10 kpc).
  - The shown member allows 3.18e-24 / 3.90e-24, which is 1.5 % / 1.8 %.
  - So, for the candidate to be healthy, about 90 % to 99.9 % of the lift point's dust must be gone before the
    polarization there passes s_b.
- **PH2, bound T2** (Lean `NEON08_POSTHOC.lean` for its algebraic step; Cauchy-Schwarz for integrals cited).
  - Hypotheses: health at n = 0 and at a constant N on [0.01, s_b]; the key BBN-flat at 0.01; the key landed at s_b
    (u'(s_b) <= 0, rising on [s_g, s_b)).
  - It excludes lifting if N exceeds 1.28e-21 (canonical) / 1.42e-21 (alt) kg/m^3 for landing just past s_g. The
    threshold rises to 9.3e-21 / 1.1e-20 for landing by s = 0.9, and to 6.3e-20 / 7.7e-20 by s = 0.99.
  - So P3core (1.14e-20 / 1.26e-20) is excluded for every landing point up to s = 0.9, on both footings.
  - The lift point's own density (2.2e-22) and the 9.4 cell's at s_g (4.8e-22) are not excluded at any landing point.
  - T2 does not cover a key that never stops dropping.

## 8. Files

- `CRITERIA.md`, `CRITERIA_SHA256.txt` (frozen, committed alone, bcbdbf7564)
- `AMENDMENTS.md` (A0, A1, A2)
- `neon08.py`; `neon08.out` / `.json` (graded run); `neon08_MT1.out` / `.json`, `neon08_MT2.out` / `.json` (twins);
  `time_main.txt` (the run logs are git-ignored; their text is in the .out files)
- `neon08_posthoc.py`; `neon08_posthoc.out` / `.json` (A2)
- `NEON08.lean` and `compile.txt` (exit 0); `NEON08_MUTATE.lean` and `compile_MUTATE.txt` (3 errors, exit 1);
  `NEON08_POSTHOC.lean` and `compile_POSTHOC.txt` (exit 0)
- `run_commands.txt`

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Rule 6 adopted, not derived. Not theory closed.
