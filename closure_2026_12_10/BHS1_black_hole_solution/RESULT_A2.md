# BHS1 addendum A2 RESULT — moving and cosmological junctions in action (A)

Criteria `FROZEN_CRITERIA_A2.md` (committed alone first). Departures: `DEPARTURES.md` (D22-D29). Carl's decision
(2026-12-10). Information only: adopts nothing, changes no gate word, edits no DRV1 file (spine patch
`BHS1_A2_SPINE_PATCH.md`). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled. Cold dark energy is a
gravitating field component.

## Verdict in plain words

**Neither motion nor the cosmic clock forces a screen radius. Under action (A), L* (P14) is free data, never derived.**

- **Moving body (Q1).** Phantom density rides on the clock: div(rho_ph u) = 0. So it is zero on every clock streamline
  that comes in from upstream, and the law can act only where the clock is held relative to the body. A held halo
  cannot carry a uniform drift: its drift exponents are 2 and -1 (deep tail) and +-sqrt 2 (core), never 1. The body
  drags its clock. The falling branch boosted to v is exact and Newtonian; GM/v^2 is only its focusing-caustic scale
  (Sun at 370 km/s: 0.0065 AU, inside 1.4 solar radii). **Lipschitz class (L): NO.** v sets no radius: neither GM/v^2
  nor sqrt(GM/a0).
- **Cosmological clock (Q2).** Cosmic acceleration (q_c > 0) opens a class-(L) branch that flat space lacks. The clock
  is held (law) inside r_j and falls into the Hubble flow outside. The window is r_j >= 0.737 r_0, where
  r_0 = (GM/q_c)^(1/3) is the radius where the held clock's acceleration is 0 and the enclosed phantom mass returns to
  0. **JOINED WITH A FREE CONSTANT** (r_j; datum: the clock's Bernoulli constant E_inf relative to the Hubble flow,
  which is < 0 across the whole window, so the datum E_inf = 0 excludes it). This is the reverse of P14: the law
  inside and the cosmic clock outside. Sun: r_0 = 111 pc (Lambda alone) or 122 pc (today's q); galaxy: 0.44-0.48 Mpc.
  Before acceleration onset (q_c < 0, MUTATE M-a) there is no branch.
- **New, and it narrows A1 (Q0).** Action (A) has no gradient term for the clock's velocity, so a weak solution may let
  P jump where the clock stops (u = 0). Then a static solution exists for every R:
  - the clock falls from rest at R;
  - gravity is Newton exactly inside R;
  - a positive phantom shell at R carries exactly the AQUAL halo's phantom mass inside R;
  - the law holds exactly outside R.

  That is P14's structure, jump included, with **L* = R a free constant**. Its datum is the core clock's Bernoulli
  constant E0 = Phi(R). **Weak class (W): JOINED WITH A FREE CONSTANT.** A1 required r^2 P to be continuous, which
  excludes it, so A1's NO holds in class (L) only. The shell costs a log-divergent integral of K^2 (coefficient GM/2),
  so any clock-gradient term in the action removes the whole family.

## Words

| question / class | (W) weak | (L) Lipschitz clock |
|---|---|---|
| Q0 static, falling core + held law outside (P14 orientation) | **JOINED WITH A FREE CONSTANT** (R, datum E0 = Phi(R)) | **NO** (A1) |
| Q1 moving body | **JOINED WITH A FREE CONSTANT** (R and an outer shell; v enters only E_inf = v^2/2; spherical proxy) | **NO** (v sets no radius) |
| Q2 cosmic clock, q_c > 0 | free (contains the class-L branch) | **JOINED WITH A FREE CONSTANT** (r_j >= 0.737 r_0; reverse orientation) |
| Q2 cosmic clock, q_c <= 0 | — | **NO** |
| P14 radius / S12d held clock | not forced (free datum) | not forced; the P14 orientation never joins |

## Items

| item | result | word |
|---|---|---|
| 3-D weak field | (M) div(grad Phi/K - P) = rho and (C) div(rho_ph grad psi) = 0, rho_ph = div P. 3 random polynomial trials, residuals exactly 0 (`bhs1_a2_reduce.out`); reduces to A1's w Ecal = C | **DERIVED** |
| stream tubes | rho_ph \|u\| A is constant along a tube. psi strictly increases along a streamline, so a potential flow has no closed ones. Hence rho_ph = 0 on every tube from upstream | **DERIVED** (by hand) |
| boosted falling branch | S = k xi/2 - I(eta), I' = sqrt(k^2/4 + 1/eta): \|grad S\|^2 = k^2 + 2/r (residual 4e-15; Lean `coulomb_eikonal`). E = v^2/2, sigma = 0, P = 0, Newtonian. Flow converges onto the downstream axis (caustic). K0: k -> 0 gives \|grad S\|^2 = 2/r | **DERIVED / PROVED** |
| drift on the held halo | s(s + 1 - k) = 2 (Lean `drift_uniform_needs_flat`, `drift_deep`, `drift_core`). Regular solution on the exact AQUAL profile: local exponent 1.41421 at r = 1e-5, 1.996 at 10, 2.000000 at 1e5 r_M; never 1 | **PROVED + NUMERICAL** |
| shell family (W) | R = 0.1-650 r_M: Gauss residual <= 3e-16; D >= 0 inside; m_s = R^2 p(R) (R = 650 r_M, the Sun at 25 pc: m_s = 649.5 M of phantom shell); integral of K^2 grows 2.30 per decade of the cut-off, slope 0.5000 = GM/2 per ln (Lean `shell_K2_density`, `held_law_gauss`). No jump inside a held zone (`Hf_strictMono_nonneg`) | **DERIVED / PROVED / NUMERICAL** |
| flowing exterior (W, spherical proxy) | held halo to R2, P-flux jump up to m, free exterior: E_inf = (sqrt m/2) ln((R2 + sqrt m)/(R2 - sqrt m)) - (m + 1)/R2. This covers [E_min, +infinity), and E_inf = 0 is reached at m = 0.93 / 16.4 / 172 for R2 = 1 / 10 / 100 | **NUMERICAL**; uniform-drift 3-D exterior **OPEN** |
| Lambda junction (L) | 6 values of h; the windows start at r_pk = 0.7438-0.7369 r_0 (deep closed form 0.4^(1/3) = 0.7368, Lean `deep_peak`) and run to the scan edge 20 r_0. Every launch inside has D > 0 out to 1e3 r_0 and E_inf < 0 (h = 1e-3: -3.31 to -0.0137). sigma(r_0) = 0, m(r_0) = 0 (Lean `lambda_zero_accel`, `Hf_zero`). Sign of the start: (1 - sigma_P) m'/r^2 (Lean `junction_sign`, `sigmaP_ge_one`); E_inf < 0 for m <= 0 (`Einf_neg_of_m_nonpos`). h = 0: 0/41 | **PROVED + NUMERICAL** |
| what v sets | nothing in class (L); in class (W) only E_inf = v^2/2 of the exterior, not a radius | **NO** |

## Numbers (`bhs1_a2_numbers.out`; r_M canonical / alt; r_0 for Lambda alone / today)

| system | GM/v^2 | r_M | r_0 | vs L* = 25 pc, 0.06 pc, 100 AU |
|---|---|---|---|---|
| Sun, 370 km/s | 0.0065 AU | 0.0386 / 0.0351 pc | 111 / 122 pc | none matches |
| wide binary (2 Msun) | 0.013 AU | 0.0546 / 0.0496 pc | 140 / 153 pc | r_M ~ 0.06 pc only (already in A1) |
| dwarf satellite (1e7), 552 km/s | 0.141 pc | 122 / 111 pc | 24.0 / 26.2 kpc | none |
| MW-like galaxy (6e10) | 847 pc | 9.45 / 8.60 kpc | 436 / 476 kpc | none |
| Sgr A* | 0.056 pc | 77.2 / 70.2 pc | 17.7 / 19.3 kpc | none |

## Clean conclusion and minimal extension (written down, not adopted)

Under action (A), the held clock (S12d) is admitted wherever the clock stops. Where it stops is free data: E0 in the
static weak class, r_j / E_inf with cosmic acceleration. Motion sets none of it. So the P14 radius is an independent
postulate under (A).
- (A) has no clock-gradient term. A khronometric expansion term S_lambda = (lambda_K/4K) Int sqrt(-g) (nabla_mu n^mu)^2
  would give the class-(W) shells infinite action. It is dimensionless, so it brings no length.
- (A)'s only scales are a0 and Lambda (plus GM). A universal L* needs a clock-sector coupling with the dimension of a
  length, e.g. (ell_*^2/4K) Int sqrt(-g) (nabla_mu A^mu)^2.
- Whether that pair forces R = O(ell_*), and what it does to PPN / c_0 / GW bounds: **OPEN**. Not adopted.

## Controls

| control | result |
|---|---|
| K0 (v -> 0) | boosted falling clock -> \|grad S\|^2 = 2/r (residual 7e-16), E = 0, Newtonian, = A1's falling branch; drift problem empty; h -> 0: 0/41 junctions (A1). **PASS** |
| M-a (q_c -> -q_c) | no r_0; 0 junctions at every h (`bhs1_a2_MUTATE.out`). **Bites** |
| M-b (uniform phantom medium, k = 0) | drift exponent 1.0000000000 everywhere: the uniform drift is then allowed. **Bites** (the exclusion is the tail's doing) |
| M-c (Lean twin `BHS1_A2_MUTATE.lean`) | 5/5 statements fail, exit 1 (`bhs1_a2_mutate_lean.out`). **Bites** |

## By-hand guess against the result

Right:
- the stream-tube reading and the drift exponents;
- Q1 (L) NO;
- the class-(W) shell family with P14's structure, the K^2 log divergence and its removal by a gradient term;
- the Lambda branch: reverse orientation, r_0, E_inf < 0, none before acceleration.

Wrong in detail:
- GM/v^2 for the Sun is 0.0065 AU, not 6.5 AU;
- the Lambda window's upper edge was not found: it is the scan edge (20 r_0); physically it ends where the weak field
  fails (r << c/H).

## Lean (library `BHS1`, module `BHS1/Motion.lean`)

13 theorems.
- `lake build BHS1`: exit 0 (`bhs1_a2_build.out`).
- 42/42 axioms propext / Classical.choice / Quot.sound only (`bhs1_axioms.out`).
- A2 twin: exit 1.

## Files

- `FROZEN_CRITERIA_A2.md`, `RESULT_A2.md`, `BHS1_A2_SPINE_PATCH.md`
- `bhs1_a2_reduce.py` (+ `.out`, `.err`, `.json`)
- `bhs1_a2.py` (+ `.out`, `.err`, `.json`; MUTATE `.out`, `.err`, `.json`)
- `bhs1_a2_numbers.py` (+ `.out`, `.json`)
- `bhs1_a2_build.out`, `bhs1_a2_mutate_lean.out`
- Lean: `BHS1/Motion.lean`, `BHS1_A2_MUTATE.lean`, `BHS1_Axioms.lean` (extended), `BHS1.lean` (import added)
