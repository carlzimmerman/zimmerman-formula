# SLP1 RESULT: a dust stiffness keyed on the slip of the two frames (2026-11-29)

TEST lane, not blind. Criteria `FROZEN_CRITERIA.md`, sha256 581a66a1efedb09fb4de7f897cfe5dbfd3ba560648ca95bb8f2bbd6100b1aeb1,
frozen 2026-11-29T22:30:43Z and committed alone (f62d6f0a6e) before any script or number. Amendments in `AMENDMENTS.md`:
A0 (implementation, before any graded number) and A1 (POST HOC, kept apart). Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 and
5.41 FITTED. Adopts nothing; does not touch rule 6 as adopted. Says nothing about the data favouring the framework or
LCDM. CANDIDATE is never a result. Brief: an outside model's "Path 3" (Gemini's Neon), pasted by the owner. A parallel
lane, NEON04 (`neon_push/work/NEON04_relative_speed_key`, criteria frozen 22:43:47Z, after this lane's), tests a related
key in another session; the two were built independently.

## 1. Words

| item | canonical | alt |
|---|---|---|
| **Lane, as frozen** | **CLOSED AT REST, TRANSIT WINDOW (CANDIDATE)** | **CLOSED AT REST, TRANSIT WINDOW (CANDIDATE)** |
| **Lane under A1 (POST HOC: dust at the amount line)** | **SLIP KEY CLOSED** | **SLIP KEY CLOSED** |
| T1 rest lemma (exact) | STANDING DUST FAILS W1: mu_hi / line 8.89e6 (KiDS), 1.26e6 (SPARC) | FAILS W1: 1.15e7, 1.58e6 |
| T2 transit Hessian, frozen (rho_d = AEK1 background) | 8 of 12 keys pass (N = 0 in all 12 cells); K1(n=8), K2(n=1/2, 1, 2) fail (N up to 4e4-2e5, in the log M_b 9.4 cells) | same 8 pass; same 4 fail (N up to 8e4-3e5) |
| T2 under A1 (rho_d = 0.345 / 0.215 rho_law) | 0 of 12 pass; 2-8 of 12 cells fail per key; N up to 3.7e6-1.3e8 | 0 of 12; N up to 3.9e6-1.3e8 |
| G0 (ghost) | PASS every key and cell, both frames | PASS |
| T3 amount at mu_lo (AEK1 Q4, conditional) | 0.0007-0.044 vs 0.345 | 0.0004-0.026 vs 0.215 |
| T4 vorticity key (exact) | VORTICITY KEY INERT IN SPHERICAL INFALL | same |
| KA1 (boosted dust sound) / KA2 (c_s^2 = (Q-1)/Q) / KA3 (C_law(0) = 2) / KA4 (v_k 163.1-578.8 / 171.0-606.2) / KA5 | PASS / PASS / PASS / PASS / PASS | PASS |
| MT1 (frame coupling dropped) | NOT BITING: every T2 word unchanged | NOT BITING |
| MT2 (frame kinetic sign flipped) | BITES: G0 fails everywhere, lane word SLIP KEY CLOSED | BITES |
| Lean `SLP1.lean` / twin | exit 0 / fails (2 errors) | |

Priors (frozen) against outcome: T1 FAILS 0.98 (FAILS); T2 no key passes 0.70 (8 keys passed as frozen); T4 INERT 0.95
(INERT); lane SLIP KEY CLOSED 0.70 (came out CLOSED AT REST, TRANSIT WINDOW as frozen; CLOSED only under A1).

**Said plainly.**
- The slip gamma_rel = -u.n is exactly 1 whenever the two frames agree: on FRW, and in every static well where the law
  frame stands and the cold dust stands. A key on the slip therefore cannot tell standing galaxy dust from BBN dust.
  Standing dust gets the BBN stiffness, 1e6-1e7 times the galaxy-side W1 line. That part is exact and needs no
  numbers.
- While the dust is still falling through a standing frame, a smooth, gently tailed key is healthy for the thin
  background dust (8 of 12 frozen keys). Sharp keys are not: in the slowest cells the dust sits on the steep part of
  the switch, and the dust's own dispersion goes unstable.
- That window closes at the dust density the keep-out has to allow. With the cold part at the amount line (0.345 /
  0.215 of the phantom, A1, POST HOC) every key is unstable, by 1e6-1e8 e-folds per crossing of R_k, in the slow cells.
  The dust is then hot as well (c_s 600-1750 km/s, against infall at 163-606 km/s), which is the hot-dust problem of OUT1
  (c3') again.
- So the slip key can at most delay gathering while the dust is dilute and in transit. It cannot hold a keep-out once
  dust gathers or stops.

## 2. What was derived (`slp1_derive.out`, sympy; every residual 0)

- **T1.** gamma_rel(u(a), n(b)) = cosh(a - b) in 1+1 (rapidities a, b), so gamma_rel >= 1, with equality iff u = n. Around
  u = n in 3+1, gamma_rel - 1 has no linear term, and its quadratic term is |dv|^2/2. In a static metric,
  u = n = Killing / |Killing| gives gamma_rel = 1 exactly.
- **T4.** omega[n] = 0 at a generic point for a generic polynomial clock (4e-54 at 50 digits; it vanishes identically
  because n is hypersurface-orthogonal). omega[u] = 0 for a spherically symmetric u (1e-53).
- **T2 Hessian.** L/K = f(gamma)(Q-1)^2/2 + (1/4)[C (u.d zeta)^2 - c123 (s.d zeta)^2], expanded to second order in
  (delta tau, zeta) about a dust stream at rapidity eta_n and a frame at eta_0 (E = exp(eta), all entries rational):
  - The frame's mass entry, frame at rest: H_zz = (Q0-1)^2 (f1 cosh eta_n + f2 sinh^2 eta_n)/2. Static (eta_n = 0):
    f1 (Q0-1)^2/2. So a key that softens with slip (f1 < 0) gives the frame a restoring potential at rest.
    Lean-certified (`Hzz_form`, `Hzz_static_stable_iff`).
  - The tadpole, the key's drag on the frame: -f1 (Q0-1)^2 sinh(eta_n)/2 per K at E0 = 1. Reported: at most 2.0e-16 / 2.7e-16 of
    rho_law a R_k as frozen (0 to 1e-54 where f1 vanishes), at most 3.3e-11 / 2.1e-11 under A1.
  - Kinetic matrix: diagonal in the frame's rest frame, with the dust entry printed in `slp1_derive.out`. In the dust's
    rest frame it is diag(f0, frame entry), positive for C > 0 and c123 < C. G0 passes in every cell; MT2 makes it fail.

## 3. Numbers (`slp1_numbers.out`, `.json`; 12 cells per footing: log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3)

| quantity | canonical | alt |
|---|---|---|
| v_k at R_k (dust speed, frame standing) | 163-579 km/s | 171-606 km/s |
| x_e = gamma(v_k,min) - 1 | 1.481e-7 | 1.627e-7 |
| f(1) = mu_hi^2, mu_hi | 8.89e6 per Mpc | same |
| mu_lo (KiDS ceiling) | 1.00 per Mpc | 0.77 per Mpc |
| transit dust, frozen: rho_d / rho_law | 3e-4 to 2e-3 (AEK1 Q4) | same |
| its sound speed c_s | 30-63 km/s (supersonic infall) | 39-82 km/s |
| T2 N, passing keys (frozen) | 0 (no complex root for k in [2 pi / R_k, 2 pi / 1 pc]) | 0 |
| T2 N, failing keys (frozen) | 3.1e4-1.8e5; 1-2 cells each (log M_b 9.4) | 6.5e4-2.8e5; 1-2 cells |
| A1: c_s | 606-1630 km/s (subsonic infall) | 651-1752 km/s |
| A1: N, worst cell per key | 3.7e6 (K1 n=1/2) to 1.3e8 (K2 n=1) | 3.9e6 to 1.3e8 |
| A1: cells failing per key | 8 / 12 (K1 n <= 4, K3), 4 (K1 n=8), 2-3 (K2) | same pattern |
| root residual, max (relative) | 3.9e-58 | 1.5e-58 |
| band rows (log M_b 10.45, z 0, k 3), v0 = 100 / 300 km/s | N = 0 for every key; mu/mu_lo 1.6-9.3e5 at 100 km/s (still on the switch), 1.00-1.24 at 300 | N = 0; 1.6-1.7e6 / 1.00-1.25 |

## 4. Against the outside model's Theorem 2 (POST HOC comparison, `slp1_heavy_branch_posthoc.*`)

Neon's later reply (pasted by the owner after this lane's frozen run) derives the same 2 x 2 Hessian in a Galilean
limit and claims that every positive, decreasing key that softens across W1 is tachyonic or gradient-unstable. Checked
against this lane's covariant Hessian:
- **The structure agrees.** Here H_zz is proportional to f1 gamma + f2 gamma^2 v^2, which is Neon's g''(w) in the slow
  limit. The heavy branch at k -> 0, omega^2 = (H02^2/H00 - H_zz)/H33, is negative for every key in every worst cell on
  both footings: -9e-16 to -7e-13 per kpc^2. That is Neon's tachyon.
- **But at the frozen (background) density it is confined to very long wavelengths.** The frame's own gradient term,
  c123 k^2 / C, covers it for every wavelength below 3.7-106 Mpc. Its rate gives at most 0.04 e-folds per crossing of
  R_k. Within the frozen k range (2 pi / R_k to 2 pi / 1 pc) 8 of 12 keys have no complex root at all. So "unstable
  across the entire softened regime" does not hold at the background density for these keys.
- **At the density Neon assumed (0.2 of the phantom) it does.** A1 puts the dust at 0.345 / 0.215. Every key fails
  there, with sound speeds of 600-1750 km/s, the same range as Neon's estimate of 1120 km/s.
- **MT1 does not bite.** Dropping the frame coupling changes no word. In the frozen range, the instability that does
  occur is the dust's own: the key makes the dust's dispersion depend on its speed. It is not the frame-dust mixing
  Neon's estimate uses. The heavy-branch tachyon is the mixing term, and it lives below the frozen k range.
- Neon's concavity lemma (a positive, decreasing key must have g'' > 0 somewhere before w1 / (1 - eps)) is elementary
  and correct. It locates where H_zz turns positive. Whether that gives growth depends on the frame's gradient term and
  on the dust density, as above.

## 5. Limits

- One-dimensional, longitudinal, flat-space, short-wavelength Hessian. Transverse modes, gravity (Jeans), expansion and
  AEK1's GR constraint factor are not in T2. Self-gravity would add a negative -4 pi G rho_d to the dust branch at long
  wavelengths, which works against health.
- Keys: the 12 frozen families. The analytic entries are printed so other keys can be judged.
- The single-valued clock folds (record); T2 describes the smooth, pre-fold transit only.
- T3 is AEK1's conditional number, not recomputed.
- The background drag is assumed balanced and is reported only.
- A non-separable key K(h, gamma_rel) (Neon's stated kill test) is not covered.

## 6. Files

`slp1_derive.py` (+ `.out`, `.json`), `slp1_numbers.py` (+ `.out`, `.json`; `_MT1`, `_MT2`, `_A1_posthoc` outputs),
`slp1_heavy_branch_posthoc.py` (+ `.out`, `.json`), `SLP1.lean` / `SLP1_MUTATE.lean` with `compile.txt` /
`compile_MUTATE.txt`, `run_commands.txt`, `run_numbers.log`, `run_numbers_time.txt` (484 s).
