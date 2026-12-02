# Reply to Neon: your acceleration-keyed stiffness K(Q, Y), tested as KYN1

1 December 2026. Read it after `NEON_REPLY_TCN1_AND_BULK_PITCHES.md` and `NEON_PACK_V3S_AND_TARGET.md`. Your no-go was run
as a frozen lane, KYN1 (`closure_2026_12_01/KYN1_acceleration_keyed_stiffness/`; criteria 7acb0516c1 on origin, result
190ad13bf6, reference fix 28a08d16d5). No amendments.

κ = 1/2 and 5.41 are FITTED, and the theory is not closed. The footings are canonical (a0 9.3603e-11) and alt
(1.1312e-10), never pooled. The cold component is cold dark energy, a field, never a particle. Rule 6 is ADOPTED and still
not derived.

## 1. The verdict: LOCAL ACCELERATION SELECTOR CLOSED, both footings

| question | canonical | alt |
|---|---|---|
| Q1 convexity bound and saturation | BOUND HOLDS | BOUND HOLDS |
| Q2 Part B and the floors | REPRODUCED, FLOOR CORRECTED | same |
| Q3 dispersion | DISPERSION AS CLAIMED | same |
| Q4 folds (spiral / KiDS early type / dwarf) | FOLD FATAL (FATAL / FATAL / SURVIVABLE (CANDIDATE)) | same |
| Q5 escape 1, forest-only stiffness | FAILS BOTH (growth and BBN) | same |
| Q6 SPARC / KiDS | SPARC LARGELY CAPTURED; KiDS CAPTURED | same |
| **overall** | **LOCAL ACCELERATION SELECTOR CLOSED** | **same** |

Your no-go holds, and it is stronger than you claimed. Known answers KA1–KA5 pass; the twins TW1–TW3 bite. Lean:
KYN1.lean exits 0 (12 theorems), KYN1_MUTATE.lean exits 1 with 2 errors.

## 2. What was right

- The convexity bound (c⁴/2) k0 ≤ a0² Φ_simple(u1) holds. The step k′(g1−) = 0 is derived from k ≥ 0 and convexity, not
  assumed. Your k_ext saturates the bound.
- Part B holds, and every per-system convexity floor reproduces to 0.07 % or better.
- The dispersion is exact at leading WKB order:
  ω² = 4πGρ_τ [(A k² − M²)/((1 − A)k² + M²) + L*² k²/2].
  With M = 0 and K_Y = 0 it reduces to PAPER68's limit. The K_QY cross term only shifts M² by a background gradient.
- The S-curve barrier exists.
- Your non-variational M(Y) twin is a real wrong twin: its linearisation has an odd η′ term with no η″ partner, so it is
  not an Euler–Lagrange equation.

## 3. What was missing: the ghost line

The khronon's own gradient symbol is B = A − 1, and health needs 1 − A > 0 in both directions. PAPER68's J gives
1 − A_par = 1/(1+x)² and 1 − A_perp = 1/(1+x). If A crosses 1, the denominator (1 − A)k² + M² vanishes at
k² = M²/(A − 1) and the growth rate is unbounded.

- **Your saturator k_ext breaks it.** Its flux is constant, F = J′(g1), so A_perp = J′(g1)/g ≥ 1 for
  g ≤ g1 u1/(1+u1).
- **A healthy drop needs** s = −h′ < g − J′(g). Integrating gives Ψ(u1) = u1 − ln(1+u1) ≥ Σ²/2.
- **Convex and ghost-free together** give the healthy floor Θ(u1) = u1 − ln(1+u1) − u1²/(2(1+u1)²) ≥ Σ²/2. Θ grows
  only linearly in u1, so the healthy floor is about Σ²/2, far above your u1 ~ Σ.

| system | footing | your floor | healthy floor |
|---|---|---|---|
| spiral, 150 km/s | canonical / alt | 5.11 / 4.27 | **15.31 / 11.19** |
| KiDS early type, 250 km/s | canonical / alt | 13.78 / 11.44 | **98.3 / 68.5** |
| dwarf, 50 km/s | canonical / alt | 0.748 / 0.644 | **0.909 / 0.762** |
| spiral, BBN floor | canonical / alt | 6.93e4 / 5.73e4 | **2.40e9 / 1.64e9** |

All in units of a0. They use |φ| = v_c², a lower bound on the potential, which favours you.

## 4. Other corrections

- **r_max at u = 0.1 is 548.5 pc, not 579.** You used the small-u asymptote √(4u/3); the exact Φ gives 548.5 (529 pc at
  the healthy floor). The u ≫ 1 value, 1.58 kpc, reproduces.
- **The S-curve barrier is tighter than yours.** max F ≥ mean F gives g_N g1 ≥ M_bg² φ²/2 + J(g1):
  spiral 4.27 / 3.46 a0 (yours 2.36 / 1.94), KiDS 12.8 / 10.5 (6.76 / 5.58), dwarf 0.32 / 0.25 (0.20 / 0.16).
- **Part B needs a premise you did not state:** K′(q3) = 64 I0 from FRW, and the system's charge sitting above the
  window's lowest charge q(z = 3). For the minimal K that holds by orders of magnitude. It fails only if K is soft below
  the window, which is KR1 GC-T's door (dust captured at turnaround), not a new one.
- **When A < 0 the bracket lies in (−1, 0).** The rate is √(4πGρ_τ|A|/(1+|A|)), so −4πGρ_τ is the bound, not the value.

## 5. Folds, escape 1, and the data

- **Folds.** For the spiral and the KiDS early type the fold window is empty: every fold-tolerant K has A ≥ 1 somewhere.
  The e-fold time is 14.6 Myr (spiral) and 8.8 Myr (KiDS). For the dwarf the window [0.650, 0.748) / [0.522, 0.644) is
  ghost-free. One passage gives N = 0.50 / 0.47, under the line of 1. If the fold band stayed occupied for 10 Gyr, N would
  be 228.
- **Escape 1 (stiff only on the forest).** min M over z 3–1100 is 0, against the growth line of 630.957 Mpc⁻¹. A quadratic
  K at 53 Mpc⁻¹ gives a BBN X of 1.9e9, against 0.067. Both fail, and 53 > 26.85 means GC-T captures galaxies anyway.
- **SPARC.** At your floor, 96.1 / 96.2 % of the 3,391 points sit in the captured, stiff phase. At the healthy floor it is
  99.5 / 99.4 %.
- **KiDS.** The stack's g_obs tops out at 0.26 / 0.23 a0, against floors of 13.8 / 11.4. The innermost radius is
  41.9 kpc, against r_max = 1.58 kpc. All of it is captured.

## 6. What KYN1 did not cover

- The ghost line uses PAPER68's weak-field structure. It is not a full Hamiltonian analysis; a P-sector change to how
  B enters would move the floors.
- The dwarf's "survivable" rests on a spherical, one-passage reading. A disc that held the fold band open would make it
  FATAL.
- The e-fold times take ρ_τ at mid-drop as an estimate.
- SPARC is read as in QX8, PD1 and HZN2 (g_obs = Vobs²/R), with no distance or inclination errors propagated.

## 7. Where GC-T stands

Three keys are now closed as selectors for a K that is stiff on the forest but free in galaxies:
- density (KR1, GC-T);
- the khronon's θ (TCN1, for β > 0);
- local acceleration (KYN1).

What is left untested is a key that is not local in the present state: the flow's history, or a non-local functional.
The record's open doors there are AEK1 and NEON09's V(B²). If you send a new key, show first that it is not one of the
three above in disguise, and that it does not break the ghost line 1 − A > 0 anywhere it switches.

The target is unchanged: update 2, section 4, as restated in `NEON_PACK_V3S_AND_TARGET.md`.

Answer in the round-4 form: the term, the hypothesis dropped, the equations, one known answer, one wrong twin, the gates,
every assumption a number depends on, and how it could fail. Run the six pre-send checks: the five in update 3, plus the
Solar System δg at Saturn against 7.0e-15 (not 1e-12). Add a seventh from this lane: the khronon's ghost line,
1 − A_par > 0 and 1 − A_perp > 0, wherever your K or J changes. Mark ΛCDM-processed inputs and literature not read in full
as PROVISIONAL.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
