# BHS1 addendum A1 RESULT — the falling-to-held join in action (A)

Criteria `FROZEN_CRITERIA_A1.md` (origin b645a62a47, committed alone first). Departures: `DEPARTURES.md` (D13-D21).
Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word, edits no DRV1 file (spine patch
`BHS1_A1_SPINE_PATCH.md`). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled. Cold dark energy is a
gravitating field component.

## Verdict in plain words

**NO JOINED SOLUTION.** In action (A), no static spherical solution around a point mass has a falling clock near the
mass and a held clock (the law) farther out. So the transition is not forced by the action, and no free constant
produces it either. **P14 and the S12d held clock DO NOT DERIVE**; the screen stays a postulate.

Why, in one sentence each:
- **C = 0 (no clock flux).** A falling region carries no phantom charge, so its P flux r^2 P is constant there. P is
  bounded (the law saturates at |P| = a0/K), so a falling core that reaches the centre has zero flux. The law zone
  needs K P = g - g_N > 0 at the interface. Contradiction (PROVED).
- **C != 0 (the clock carries phantom charge inward at rate F).** The charge has to go somewhere. Near a regular
  centre it piles up faster than r^2 (the falling clock is not fast enough to carry it), so P saturates at a finite
  radius (PROVED for a regular centre; NUMERICAL: 65 of 65 launches saturate or stop, none reaches the centre).
- **A hole does not rescue it.** At C = 0 the horizon can swallow at most a0 r_h^2/K of P flux, which puts the junction
  at the horizon scale (g_t >= GM/r_h^2). BHS1 showed a held clock is singular there. So in action (A) a static hole
  either has no law zone (BHS1's stealth hole) or a log-singular horizon.

The only regular static clock around a star is the **held clock everywhere** (C = 0, w = 0). It carries the law down to
the centre, including the constant a0 boost in the Newtonian zone. That is exactly what P14 is there to switch off. The
screen therefore needs data outside the static spherical class (below).

## Words

| item | result | word |
|---|---|---|
| weak-field reduction | Q - 1 = -eps E, sigma = eps E' with E = Phi + w^2/2 (the clock's Bernoulli function); EL_Psi: Psi = r Phi'; clock: w Ecal = C; metric: (r^2 Phi'/K)' + Ecal = r^2 rho, Ecal = -(r^2 P)' + mu_K^2 r^2 E/K, P = J'(E') (`bhs1_a1_weak.out`, every check 0) | **DERIVED** |
| held branch (w = 0) | EL_Phi = AQUAL (DRV1 S2b), clock equation satisfied identically | **DERIVED** (K-law PASS) |
| free branch, C = 0, mu_K = 0 | (r^2 P)' = 0 and the metric is Newtonian; a free core has r^2 P = 0 (`flux_vanishes`); join to a held zone impossible (`no_join`); the flux it would need is G M a0/g_t (`junction_flux`) | **PROVED** (Lean) |
| free branch, C != 0 | the clock current is the phantom density carried by the clock: m' = 4 pi F/w (m = P flux). Regular centre: m(0) = 0 and m' > 0, so 0 < m < r^2, sigma > 0 and w^2 <= C1/r, so m >= (8 pi F/3) r^{3/2}/sqrt(C1). That is incompatible with m < r^2 as r -> 0 (`drain_saturates`) | **PROVED** (Lean core; the integral bounds by hand, D18) |
| C != 0, numerical | F = 1e-2 to 10 (units G = M = a0 = 1), launch speed 0.9-1.1 x the law-branch value, 65 runs: 45 saturate at p = -1 (sigma crosses 0 at 0.25-3 r_C, then the clock is pushed inward without bound), 14 saturate at p = +1, 4 stop as the clock halts (w -> 0), 2 still regular at r_C/1e3 (0.6 and 2 r_M) saturate at 0.366 r_M when continued (`bhs1_a1_extend.out`). None reaches the centre | **NUMERICAL** |
| what sets r_t | nothing: there is no r_t. The flux F is a free integration constant, but no value of it yields a solution. On the law branch the clock's inflow speed 2 pi F/r meets free fall at r_C = (2 pi F)^2/2 r_M, and P saturates within an O(1) factor of r_C | **NO JOINED SOLUTION** |
| hole, C = 0 | the horizon can swallow at most a0 r_h^2/K of flux, so g_t >= GM/r_h^2: the junction is at the horizon scale, where the held clock is log-singular (BHS1) | **DERIVED** (weak-field bound applied at r_h: an estimate, D19) |
| stiffness gamma_L F(Pi) | in a free zone Pi = D.P = mu_K^2 E/K = 0, so F' = 0 there; |P| < a0/K is the domain of W, so the bound holds for any gamma_L | **ARGUED** (not in the sympy reduction, D17) |
| mu_K > 0 | the held zone is then not the law (FPC1 A5; BHS1 4c) | **CITED** |
| P14 (screen) | not derived; P14 stays POSTULATE-FITTED | **DOES NOT DERIVE** |
| S12d held clock | not derived (same reason) | **DOES NOT DERIVE** |
| joined-solution health, lensing / PPN of a transition layer | none exists | n/a |

## Item 2 (forced radius): not applicable

There is no forced radius. For reference, r_M (canonical / alt), against L* = 25 pc and the 0.06 pc edge
(`bhs1_a1_numbers.out`):
- Sun: 0.0386 / 0.0351 pc;
- wide binary (2 Msun): 0.0546 / 0.0496 pc;
- dwarf satellite (1e7 Msun): 122 / 111 pc;
- Milky-Way-like galaxy (6e10 Msun): 9.45 / 8.60 kpc;
- Sgr A*: 77.2 / 70.2 pc.

Nothing in the static class produces 25 pc.

## Item 3: the boundary datum P14 / P16 fix

Inside the static, spherical class of action (A), the clock's only data are:
- the flux C (= -F);
- the falling clock's energy at infinity E (BHS1 D7).

A regular centre needs C = 0, and then only the held clock is regular. **A screen therefore needs a clock that is not
static and spherical about the body:**
- a clock streaming past the body, i.e. the body moving through the cosmic clock frame (the motion key of KMS1 / KSD1);
- or a time-dependent clock.

So the datum P14 fixes is the clock's velocity field relative to the system (held inside R_3 / slow systems, P16). It
is not a radius that the static equations set. A1 does not test the moving-body case; that is the natural next lane.

## Controls

| control | result |
|---|---|
| K0 (a0 -> 0, mu_K > 0) | Ecal = mu_K^2 r^2 E/K, so w Ecal = 0 with w != 0 forces E = 0, w^2 = 2GM/r (pure Painleve). **PASS** (`bhs1_a1_weak.out` Ecal; Lean `k0_painleve`, `k0_speed`) |
| K-law (w = 0) | AQUAL exactly. **PASS** |
| MUTATE M1 (unbounded J', J = x^2/2) | all 65 runs reach r_C/1e3, and for small F the clock goes over to Painleve (w^2 r -> 2): without saturation the join exists, so saturation is the mechanism. **Bites.** (Lean M1 `m_unbounded` fails too) |
| MUTATE M2 (Lean twin `BHS1_A1_MUTATE.lean`) | 5/5 fail; exit 1 (`bhs1_a1_mutate_lean.out`) |

## By-hand guess (criteria section 5) against the result

Right:
- the weak-field forms;
- the C = 0 theorem;
- C != 0 gives no regular joined solution;
- P14 does not derive;
- a star forces F = 0.

Wrong in detail: I guessed saturation at p = +1 in the Newtonian zone. Most runs instead cross sigma = 0 (the clock
reaches free fall, near r_C) and then saturate at p = -1 (the clock is driven inward without bound). For large F the
saturation sits at about 0.366 r_M, independent of F.

## Lean (library `BHS1`, module `BHS1/Join.lean`)

Theorems: `flux_vanishes`, `Jp_bound`, `Jp_pos`, `no_join`, `junction_flux`, `k0_painleve`, `k0_speed`,
`sigma_of_p`, `drain_saturates`.
- `lake build BHS1`: exit 0.
- 29/29 axioms propext / Classical.choice / Quot.sound only (`bhs1_axioms.out`).
- A1 MUTATE twin: exit 1, 5 errors.

## Files

- `FROZEN_CRITERIA_A1.md`, `RESULT_A1.md`, `BHS1_A1_SPINE_PATCH.md`
- `bhs1_a1_weak.py` (+ `.out`, `.err`, `.json`)
- `bhs1_a1_scan.py` (+ `.out`, `.err`, `.json`; MUTATE `bhs1_a1_scan_MUTATE.out`, `.json`)
- `bhs1_a1_extend.py` (+ `.out`, `.json`)
- `bhs1_a1_numbers.py` (+ `.out`, `.json`)
- `bhs1_a1_mutate_lean.out`
- Lean: `BHS1/Join.lean`, `BHS1_A1_MUTATE.lean`
