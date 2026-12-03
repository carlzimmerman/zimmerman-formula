# KAV1 FROZEN CRITERIA: can form B's own action supply the vacuum-energy rule that fixes kappa?

Committed alone, before any script exists. This lane is the action-internal half of the owner's request of 2026-12-03
evening, relayed by the coordinating session: "do this.. Deriving ½ still requires an independent physical rule for the
vacuum energy." The literature half is lane KVR1 (`closure_2026_12_03/KVR1_vacuum_energy_rules/`, criteria 819029b067).
The rules of `campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md` apply in full.

kappa = 1/2 is FITTED, and stays FITTED whatever this lane outputs. The primary measurement is CFG493: kappa_Lambda =
0.417 +- 0.095 on the rho_DE footing and kappa_crit = 0.345 +- 0.078 on the rho_crit footing. The two footings are never
pooled. Rule 6 and P9 stay ADOPTED. No dark-matter particle. A hit is a CANDIDATE to be audited, never a derivation.
This lane adopts nothing.

**Not blind.** Before freezing, I worked the expected answer of each reading by hand. I also read k01 (register K205,
`kappa_closure/k01_zero_mode_theorem_and_lambda_free_vacuum.out`), K621, K817 (KT3) and K847 (W4-24), so I know their
numbers: kappa 0.984 for the RAR kernel's full branch and 3.545 for the exponential carrier, a free zero mode, and a
divergent Newtonian offset for linear kernels. The criteria below freeze what is computed and how each output is
graded. They do not freeze my expectations as results.

## 1. Mechanism, equations taken from the record, and added hypotheses

### 1.1 The adopted action (form B at P9)

Source: `closure_2026_11_06/QX17_covariant_field_equations/RESULT.md` §0 eq. (A). Units c = 1 and K = 4 pi G.

    S = Int sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P^m A_m - W(K|P|) - gamma_L F(Pi) + lambda n^m P_m } + S_m
    W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)]

- **The stiffness F** is the adopted Pi^6 blend: `closure_2026_11_07/OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md`,
  71e4014cd5; `action_search_2026_11_05/AC21_smooth_3d/README.md` iter_6.
  - F = gamma b^2 f(Pi/b), with b = rho_DE.
  - f'' = A q^4 for 0 < q <= 1/2, with A = 734183424/8922115.
  - f = q^2/2 for q >= 1.
- **mu_K = 1e9 per Mpc (P9):** `closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md`.
- **Rule 6** (adopted 11-29) acts inside the third caustic only. It does not enter the cosmological attractor or the
  empty static vacuum, so no reading below uses it.
- **The printed J-form:** `closure_2026_11_07/FINAL_THEORY_2026_11_07.md`; `covariant_push_2026_10_22/V3_FULL_PICTURE.md`
  §1.
  - J(Y) = Lambda - 2 a^2 [u - ln(1+u)], with u = sqrt(Y)/a and a = a0/c^2.
  - The khronon slot reads 1 + J_Y = mu(u), with mu = u/(1+u).
  - QX17 K0: max over P of [P.A - W(K|P|)] = (a0^2/K)[u - ln(1+u)].
- **Energy density** (QX17 K5): rho = (mu_K^2/2K)(Q^2 - 1) + W(K|P|) + Pi + gamma_L F(Pi).
- **The a0 law,** used only to state what the action carries by hand and never upstream of a computed kappa:
  a0 = kappa c sqrt(G rho_DE).

### 1.2 The states read

- **The cosmological attractor:** FRW with the khronon along cosmic time. Then A = 0, P = 0, Pi = D.P = 0 and
  Q = Q-bar (the dust).
- **The static vacuum:** Minkowski, with A = 0, P = 0, Pi = 0 and Q = 1.

### 1.3 Readings: each is a named hypothesis, frozen here

- **R0 (as adopted).** Lambda is a separate term. The sector's own vacuum energy is W(0) + gamma F(0) + the dust term at
  its state.
- **R1 (printed J-form).** The dark energy is the khronon function's own constant, J(0) = Lambda. Test S6: does any
  symmetry, quantisation or dynamics of (A) fix J(0)?
- **R2 (Lambda-free, Newtonian-end normalisation).** There is no separate Lambda. J's constant is fixed by the principle
  that the sector carries no energy where gravity is Newtonian/GR, i.e. J(Y) -> 0 as Y -> infinity, where mu -> 1.
  - Then Lambda_eff = J(0) = Integral_0^inf (1 - mu) dY = a^2 Delta_mu, with
    Delta_mu = Integral_0^inf [1 - mu(sqrt z)] dz = 2 Integral_0^inf x[1 - mu(x)] dx.
  - With Lambda_eff = 8 pi G rho_DE / c^2 and a = a0/c^2, this gives **kappa^2 = 8 pi / Delta_mu** on the footing whose
    vacuum is rho_DE.
  - This is the one named principle this lane tests. Other zero points (the MOND transition u = 1, a Planck cutoff,
    and so on) are posits: they are not computed here (no knob scans; K817 already lists them).
- **R3 (attractor blindness).** Any self-consistency condition imposed on the attractor or the static vacuum, through
  the background and linear order. This reading computes the orders at which a0 and b first appear in the action
  expanded about those states.
- **R4 (the clock is the dark energy).** This is AC2q's reading, carried to QX19's one action, where the blend scale is
  b = X. The dark energy is a canonical clock scalar with kinetic energy X and potential V.
  - Test: can b = rho_DE follow from b = X?
  - Test: does a0 follow?

### 1.4 Kernels, the same slot (mu in 1 + J_Y = mu)

The request names "the adopted function, the galaxy kernel, the original exponential one". The record uses
"exponential kernel" for two functions, so all four candidates are run, labelled, and graded separately:

| id | name | definition | record |
|---|---|---|---|
| Kx | adopted (law S) | mu = x/(1+x) | QX17, FINAL_THEORY |
| Kr | RAR / galaxy kernel, called "the exponential kernel" in RETRACTIONS.md:28 | nu(y) = 1/(1 - e^{-sqrt y}); AQUAL mu by inversion, x = y nu(y), mu = 1/nu | k01 nu_RAR |
| Ke | exponential carrier | mu = 1 - e^{-x} | k01 l.80 |
| KB | law B (squared excess) | g^2 = g_N^2 + a0 g_N, i.e. y = (sqrt(1 + 4x^2) - 1)/2, mu = y/x | TP01 law dictionary |

## 2. Inputs and provenance

- Symbols: G, c, rho_DE, a0, Lambda, K = 4 pi G, gamma_L, b, mu_K. hbar does not enter any reading. The one-loop vacuum
  of the sector is excluded because it needs a cutoff (S6); this is stated, not computed.
- Pure numbers: those forced by each kernel's integral, and A from AC21.
- **Information-only numbers** (never upstream of a kappa):
  - the size of the dust term's stiff energy at P9 and at P0, from H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.685,
    Omega_b = 0.0493 and the FITTED 5.41;
  - w for R4.
- Forbidden inputs (§2 of the rules) are absent. I1 greps the script for them.

## 3. Footing

R2 gives kappa on the rho_DE footing, the footing on which the action's vacuum is rho_DE. The rho_crit footing is
reported at the very end as kappa_crit = kappa sqrt(Omega_Lambda), with measured Omega_Lambda = 0.685. The two are
never pooled.

## 4. Option space and class

- **R2.** Per kernel the value is determinate: one principle, no variants. The kernels are different theories, not
  variants of one route. For the adopted action only Kx counts.
  - Kr, Ke and KB are information about other functions in the same slot.
  - If Kr or Ke returns a number already in the register (K205), it is a duplicate, and no new trial enters the
    look-elsewhere tally.
  - Class: `any` (density route).
- **R0, R1, R3, R4.** No number is expected (class `free`). If one appears, it is graded under §7 like any other.

## 5. pi-parity and hbar

- R2's kappa^2 = 8 pi / Delta_mu carries pi^(1 - weight of Delta_mu). The route reads rho_DE, not only a0 and H, so
  exact 1/2 is not excluded a priori.
- I8 prints the weight per kernel.
- hbar is absent.

## 6. Checks (I1 to I8 of the rules, plus this lane's own)

- **KA1 (known answer):** R2 for Kr and Ke reproduces k01's constants, 4 pi^4/15 and 2, i.e. kappa 0.984 and 3.545
  (k01 K5, K_B = 0), to 1e-6.
- **KA2:** the Legendre identity K0, max over P of [P.A - W(K|P|)] = (a0^2/K)[u - ln(1+u)], holds in sympy with
  residual 0.
- **KA3:** f(q) = A q^6/30 for q <= 1/2, i.e. f, f', ..., f^(5) vanish at 0.
- **I2:** sympy: kappa as a function of G, c, rho_DE, with no residual dependence.
- **I3:** scaling of G, rho and c leaves kappa invariant.
- **I4 (rename):** the law's kappa is set to 0.4 in the code. R2's output must not move.
- **I5:** no Friedmann identity is used.
- **I6:** declared footing only.
- **I8:** pi-weight.
- **Mutation (§5 of the rules), separate `_MUTATE` outputs:** the Einstein coupling 8 pi G -> 4 pi G.
  - Expected: R2's kappa^2 halves for every finite kernel (kappa / sqrt 2).
  - Expected: R0, R1, R3 and R4 stay free.
  - The scorer exits non-zero when a control bites.
- **Second path:** an independent subagent (Opus) re-derives KA2, the expansions in R3, the four Delta_mu and the R2
  bookkeeping without seeing my numbers. It must agree to 1e-6, or the lane reads VOID until the difference is found.

## 7. Outcome classes per reading (from §7 of the rules)

- **R2, per kernel:**
  - EXACT CANDIDATE: kappa = 1/2 exactly, symbolic, and all checks pass.
  - CONSISTENT: inside W_data, [0.227, 0.607] (rho_DE) or [0.189, 0.501] (rho_crit).
  - MISS: outside W_data.
  - CLOSURE: Delta_mu diverges, so there is no finite Lambda-free vacuum.
  - Delta_mu <= 0 (no positive vacuum) also reads CLOSURE.
- **R0, R1, R3:**
  - CLOSURE if the sector's vacuum energy is zero or a free constant on both states, or if a0 and b do not enter the
    attractor through linear order.
  - TRADE if a0 or b is fixed only in exchange for another free constant.
- **R4:** b = rho_DE reads DERIVED-IN-READING only if b = X gives b = rho_DE for every admissible w. If it holds only at
  one w, or never, b reads ADOPTED IDENTIFICATION. a0 reads FREE if it is not fixed.

**Lane word.**
- ACTION SUPPLIES A RULE (CANDIDATE, TO BE AUDITED), if Kx under any reading gives a determinate kappa inside W_data on
  either footing.
- ACTION SUPPLIES A RULE BUT MISSES, if Kx's determinate kappa lies outside W_data.
- ACTION SUPPLIES NO RULE, if Kx gives no determinate kappa under R0 to R4.

**Premise A (the third question).** It is stated in the action's own terms, and the lane reports whether P9 changes it
relative to P0 (mu_K < 0.1 per Mpc). It is a statement, not graded.

## 8. Second prediction (S4)

- R2 fixes w = -1 exactly, because the attractor has A = 0, and it fixes a constant a0.
- Under (A), a0 is a constant of the action, so a0 cannot follow an evolving rho_DE(z) under any reading. This lane
  reports that as a consequence for the record's a0(z) claim (S8).
- The data that test it: DESI w0/wa. Information only.

## 9. Register

Proposed rows go in this folder (`PROPOSED_REGISTER_ROWS.csv`). The register itself is not edited. Duplicates of
K205/K621 are marked as such and add no trial. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
