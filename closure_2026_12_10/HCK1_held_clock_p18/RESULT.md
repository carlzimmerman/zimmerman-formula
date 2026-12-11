# HCK1 RESULT: P18 as written has no solution for a moving Sun; its static reading is excluded on the constant-mu_K branch and survives on CTS1's; overall NOT DECIDED

Lane HCK1, 2026-12-10. Criteria `FROZEN_CRITERIA.md` (local 3f5ffc81a2, committed alone first). Departures
`DEPARTURES.md` (D1-D6). Carl's decision (2026-12-10): candidates are not accepted or rejected by Carl; frozen data
tests decide. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L*
FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled (every word below is the same on
both; only the branch values differ). Cold dark energy is a gravitating field component.

## Words

| part | word |
|---|---|
| D1 literal P18, moving source | **INCONSISTENT** for every mu_K != 0 and every mode with k.w != 0; consistent (and GR) at mu_K = 0 and at v_z = 0 |
| P18's "no stress-energy at 1PN" | **FAILS** as a consistent statement: the holder must carry energy density sigma = -rho_Q, of Newtonian order times (mu_K r)^2 |
| D2 completion H (holder at rest, sigma only; H2 adds j_i) | **UNIQUE**: sigma = -2 m_K2 A_h00 (exact cancellation of the held clock's charge), j = 0; G_N/G = 1, gamma = 1, **alpha1 = alpha2 = 0** for every mu_K |
| Lean (`HCK1.lean`, 10 theorems) | exit 0, axioms {propext, Classical.choice, Quot.sound} on all 10, 0 sorry; MUTATE twin exit 1, all three mutants fail |
| constant branch (BBN floor 8.890e6 / 8.889e6 per Mpc), static reading | **P18 EXCLUDED BY DATA ON THIS BRANCH** (canonical and alt): B3 all six planets, B4 density and extra mass, B9 DR4 |
| CTS1 branch (late window, upper end 1.00 / 0.765 per Mpc), static reading | **P18 SURVIVES DATA ON THIS BRANCH** (canonical and alt), every item by > 10 dex |
| **Overall (as frozen)** | **NOT DECIDED**: excluded with a constant stiffness, survives with CTS1's clock-time stiffness. Ceiling mu_K,max(P18) = **1.417e5 per Mpc** (Mars binds first) |
| H reading (departure D1, information) | P18H (= P18 + holder with energy -rho_Q) gives GR at linear order: every item PASSES on both branches. P18H is a different postulate, because P18 forbids the holder's stress-energy |

## Per item (static reading as frozen; values at the branch's graded end)

| item | bound (record) | constant branch, canonical / alt | word | CTS1 branch, canonical / alt | word |
|---|---|---|---|---|---|
| B1 Cassini, proxy (mu AU)^2 | 2.3e-5 | 1.86e-9 / 1.86e-9 | PASSES | 2.4e-23 / 1.4e-23 | PASSES |
| B2 beta, same proxy | 1e-4 | 1.86e-9 | PASSES | 2.4e-23 | PASSES |
| B3 delta g, Mercury ... Saturn [m/s^2] | 4.6e-14, 8.0e-14, 8.7e-15, **1.4e-15 (Mars)**, 5.6e-13, 7.0e-15 | 5.51e-12 at every planet (constant, G M mu^2 / 2); Mars 3.9e3 times its bound | **FAILS** (all six) | 7.0e-26 / 4.1e-26 | PASSES |
| B4 mean extra density inside Saturn | 1.1e-17 kg/m^3 | 1.375e-14 (1.25e3 times) | **FAILS** | 1.7e-28 / 1.0e-28 | PASSES |
| B4 extra mass inside Saturn | 7.1e-11 Msun | 8.52e-8 (1.2e3 times) | **FAILS** | 1.1e-21 / 6.3e-22 | PASSES |
| B5 Nordtvedt, proxy (mu AU)^2 | 2.1e-4 (2 sigma) | 1.86e-9 | PASSES | 2.4e-23 | PASSES |
| B6 Sun's spin alpha2 | 2.4e-7 | 0 (D2; literal: no solution, D2 of DEPARTURES) | PASSES | 0 | PASSES |
| B7 pulsars alpha-hat1, alpha-hat2 | 3.3e-5, 1.6e-9 | 0 | PASSES | 0 | PASSES |
| B8 LLR alpha1 | 1.1e-4 | 0 | PASSES | 0 | PASSES |
| B9 DR4 wide binaries, max delta over 2-30 kAU | PASSES < 0.01, FAILS > 0.2 | 0.518 | **FAILS** | 1.1e-14 / 6.2e-15 | PASSES |

Beside (not branches): KD1's 198.25 per Mpc and v3s's 0.1 per Mpc pass every item. Every number is in
`hck1_grade.out` / `hck1_grade.json`.

## What was derived (`hck1_derive.py` -> `hck1_derive.out`, `hck1_derive.json`; sympy 1.14, 11 s, 76 MB)

- **K1 controls**, on PNX1's D2 machinery (copied, unchanged except extra source unknowns): GR (1, 1, 0, 0) PASS;
  Foster-Jacobson at D0PN1's three points PASS; PNX1's S-hold INCONSISTENT reproduced; the free clock (S-fall) is GR.
- **D1.** The clock is held to PPN time (chi = 0, PPN gauge), the khronon equation is replaced by the holding force,
  and all metric equations are kept:
  - at m_K2 = 0 the system is UNIQUE and GR;
  - at symbolic m_K2 it is INCONSISTENT. The left null space has dimension 3; one vector, which depends on m_K2, gives
    a nonzero obstruction rho (v_x^2 + 2 v_z^4 - 3 v_z^2 + 1) / (2 (2 v_z^2 - 1)).
  - Point checks: at v_z = 0 it is CONSISTENT; at v_z = 1e-3, m_K2 = 1e-6 it is INCONSISTENT; at v_z = 1e-3,
    m_K2 = 0 it is CONSISTENT.
  - The khronon equation on the held configuration is E_chi = 2 i k m_K2 v_z A_h00. Its value on the GR solution is
    -i m_K2 rho v_z (...) / (k (v_z^2 - 1)).

  The diffeomorphism identity of the quadratic action ties a combination of the metric equations to E_chi. So the held
  clock solves the metric equations only where m_K2 v_z = 0 (Lean `held_obstruction`).
- **D2.** Completion H is unique:
  - sigma / rho = m_K2 (v_x^2 + 2 v_z^4 - 3 v_z^2 + 1) / (k^2 (v_z^2 - 1)), which equals -2 m_K2 A_h00 (Lean
    `holder_cancels`: this is exact cancellation of the K(Q) term's source);
  - G_N/G, gamma, alpha1 and alpha2 are 1, 1, 0 and 0 identically, with no series in m_K2 / k^2 left over;
  - H2 gives j_x = j_z = 0 and the same result.
- **D3.** Point mass, held clock: U = G M cos(mu r) / r solves Lap U + mu^2 U = 0 for r > 0 (Lean `helmholtz_first`,
  `helmholtz_second` for r U). From it:
  - delta g = (G M / r^2)(cos x + x sin x - 1) = (G M / r^2)(x^2/2 - x^4/8 + ...), with (9/20) x^2 <= f <= x^2 / 2
    on [0, 1/10] (Lean `excess_lower`, `excess_upper`);
  - rho_eff = mu^2 M / (4 pi r), M_eff(<R) = mu^2 M R^2 / 2.
- **Lean numbers.** `mars_excludes_constant_branch`: for every mu_K from the BBN floor (8.889e6 per Mpc) up to
  mu rMars = 1/10 (about 1.35e10 per Mpc), delta g at Mars > 1.4e-15 m/s^2. `mars_passes_below_ceiling`: for
  mu_K <= 1.41e5 per Mpc, delta g at Mars < 1.4e-15. Above 1.35e10 per Mpc a dense scan (K4) finds no mu_K that
  passes all six planets.

## Checks

- **K1:** PASS (above).
- **K2:** the PNX1 half PASSES (5.5202e-12 against 5.52e-12). The STF1 half **FAILS as frozen**: 1.7398e-14 against
  the printed 1.7e-14 is +2.34 % against a 2 % tolerance. STF1 prints 2 significant figures and 1.74 rounds to 1.7
  (DEPARTURES D4).
- **K3:** second path in SI (numpy trapz density, complex-step delta g): 0 mismatches above 1e-6, worst 2.5e-11.
  The first run used a central difference and failed the threshold (D3).
- **K4** (added, D5): no mu_K above the ceiling, up to 1e14 per Mpc, passes all six planets.
- **MUTATE:**
  - sympy S2: the completion removed returns INCONSISTENT. Bites.
  - grade S1: a Yukawa sign flips delta g at Mars to -6.97e-12. Bites.
  - Lean M1-M3 (`HCK1_MUTATE.lean`): exit 1, one error per mutant (`hck1_mutate_lean.out`).
- **Compute:** sympy 11 s, 76 MB; grading 0.3 s, 137 MB; Lean 3.8 s, 2.38 GB peak RSS (one process each, under 6 GB).
  No network fetch, no raw data, ChainCert not imported.

By-hand guess (criteria section 7):
- right on D1, on every branch word and on the ceiling scale (guess ~1e5, found 1.417e5);
- wrong on D2: the guess was alpha's of order (mu_K r)^2. They are exactly 0, because the minimal holder cancels the
  charge.
- not anticipated: the completion also removes the static anomaly for any moving source.

## What it means

1. **P18 cannot be adopted as written.** For the Sun, which moves through the CMB frame at about 370 km/s, a holding
   force with no stress-energy is inconsistent at any mu_K != 0. A consistent holder must carry stress-energy of
   exactly the size of the held clock's charge, at Newtonian order times (mu_K r)^2, and that is what P18's text
   excludes.
2. **On the static reading** (the w -> 0 idealisation; PNX1's and STF1's numbers):
   - the planetary ephemerides cap mu_K at 1.417e5 per Mpc. That kills P18 on the constant-stiffness branch, where
     BBN needs mu_K >= 8.89e6: it is the same physics as STF1's P2 standing-clock charge, now Lean-certified at Mars
     and graded against every bound;
   - CTS1's clock-time stiffness (about 1 per Mpc today) leaves P18 untouched by > 10 dex.
3. **Completion H (P18H) is GR at linear order and passes everything** on both branches. It is a different postulate,
   not P18. Whether a holder with energy density -rho_Q is physical is not graded here.
4. **For DRV1 S12d** (`HCK1_S12D_PATCH.md`, not applied): residual (e) moves from "NOT DERIVABLE" to "P18 INCONSISTENT
   for moving sources; P18H gives GR (G_N = G, gamma = 1, alpha1 = alpha2 = 0)". Residual (f), the static Helmholtz
   term, applies only at rest in the cosmic frame. The row's word does not change.

## Files

- `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`, `HCK1_S12D_PATCH.md`
- `hck1_derive.py` (+ `.out`, `.json`; MUTATE `hck1_derive_MUTATE.out`, `.json`)
- `hck1_grade.py` (+ `.out`, `.json`; MUTATE `hck1_grade_MUTATE.out`, `.json`)
- `HCK1.lean` (+ `hck1_lean.out`, with the axiom prints), `HCK1_MUTATE.lean` (+ `hck1_mutate_lean.out`)
