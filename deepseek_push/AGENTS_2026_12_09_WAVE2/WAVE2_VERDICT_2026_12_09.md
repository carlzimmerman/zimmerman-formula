# Wave 2 verdict (2026-12-09): the candidate's kappa premise dies; no key rescues G10c; the Lean certificate exists

Three lanes: K1_CMB, G10C_KEY, LEAN_CLOSURE. The parent re-ran K1_CMB's `k1_verify.py` (exit 0;
mutant exit 1), G10C_KEY's `g10c_key.py` (exit 0), and recompiled `CLOSURE_W2.lean`
(**exit 0, 0 sorry, 0 errors**) and its mutant (**exit 1, 15 errors**). This note adopts nothing
and changes no gate word. Kappa = 1/2 and 5.41 remain FITTED.

## 1. K1_CMB: the sound-speed test passes; the kappa premise dies on the same number

- **Derivation (sympy, exact).** Complex order parameter `Psi = (phi/sqrt2) e^{i theta}`,
  `n = phi^2 mu`, `rho = phi^2 mu^2/2 + V`, `p = phi^2 mu^2/2 - V`. A2 (`rho = |q| c^2`, i.e.
  `rho = n mu` for every q) **forces `V = mu^2 phi^2/2` exactly**, so `V'' = mu^2`,
  `m_r^2 = V'' - mu^2 = 0`, and `p = 0` is an **identity** in the charge density — zero
  compressibility, not a point condition.
- Synchronous-gauge equations for modulus and phase, with the `h'` sources kept (they drop out of
  `delta p/delta rho`; `k/(aH) = 3.3e3-5.0e4` at z = 1100). Determinant
  `(k^2 + m_r^2 - omega^2)(k^2 - omega^2) = 4 omega^2 mu^2`; gapless branch
  **`c_s^2 = m_r^2/(m_r^2 + 4 mu^2)`**; exact identity `delta p/delta rho = omega^2/k^2` for
  every mode. `m_r = 0` gives `c_s^2 = k^2/(4 mu^2)`; `m_r >> mu` gives 1; a kink potential gives
  `-1/3` or `-1` (gradient instability).
- **Number at z = 1100** (5.41 share `rho_d = 3.031e-18 kg/m^3`; a0 frozen; `cH/a0 = 1.657e5 /
  1.371e5`, matching CMB3): `c_s^2(k->0) = 0`; finite k `3.10e-12` at k = 0.05/Mpc (0.53 km/s),
  `1.12e-10` at 0.3, for `mu = 1e-22 eV`. Against CJ1's cold-sector line `c_s^2 <= 1e-6`, the
  **margin is 3.2e5 to 9.0e3**; against the forest's 1e-9, 3.2e2 to 9.0. `P/G = 3.5e-10` at
  z = 1100; Jeans length 2.3 kpc comoving.
- **a0 enters nowhere** in `c_s^2` (`d c_s^2/da0 = 0`), so the footings only set comparison
  scales.
- **A1's letter survives, its content does not.** The pass requires a new mass premise the model
  does not supply: `mu >= 1.06e-24 eV` (CJ1) / `3.34e-23 eV` (forest). "No new parameter" is true
  of the amplitude, false of the mass. Every completion where the second channel carries real
  pressure fails (c_s^2 ~ 0.2-1 by 5-6 orders).
- **Kappa premise dies:** A2's linearity gives `p = 0`, so `eps = 3p/rho = 0` and
  `kappa = 1/(1+eps) = 1`; perturbatively `eps_eff = 3 c_s^2 <= 3e-6`, so `kappa >= 0.999997`.
  `kappa = 1/2` needs `eps = 1` (`p = rho/3`, `c_s^2 = 1/3`), whose `P/G = 37.5` is the smooth
  component CMB1 excludes by +35,812 chi2; the CJ1 line excludes `c_s^2 = 1/3` by 3.3e5. This is
  the parent's batch-3 correction re-derived from the CMB side.
- **Record note (does not affect the line):** the "3732.7558 with 5.41 fitted" pairing is
  CLOSURE_SHEET shorthand. CSA1's H0-free fit carrying 3732.7558 has X = 5.2137; the tied
  X = 5.4096 fit reads 3740.16. K1's line ("the cold sector is the cold reference") is unaffected.

## 2. G10C_KEY: no <= 2-parameter key reconciles the 105 with SPARC

- **The binding check kills every key.** SPARC's faint quartile and the 105 sit at the **same MOND
  depth** (median nu 5.60 vs 6.73) and at the same values of every candidate key: log Sigma_b
  7.10/7.34/7.58 vs 7.01/7.15/7.40; log j_b 1.16/1.46/1.98 vs 1.50/1.74/1.98; f_gas 0.24/0.70/0.77
  vs 0.71/0.79/0.84. The AUC of "is a 105" against the n = 17 faint quartile is **0.52-0.74**
  (j_b is a coin flip: 0.519).
- **Necessary condition, no functional form assumed:** any monotone key that turns off 53/105 also
  turns off **2-5 of the 17 faint rows** and **2-12 of the 31 gas-rich rows**.
- **Ceiling under the record's own four SPARC medians:** five of seven keys buy **<= 0.023 dex of
  the 0.547**; `f_gas` reaches only -0.189. One key (`f_gas/Sigma_b`) reaches the line on both
  footings — but only as a step of width **0.0229 dex (6 % of its own measurement error)**.
- **What the 0.647 costs SPARC:** `f_gas/Sigma_b` at the resolution floor gives 105 -> -0.0996,
  faint quartile -> **+0.0323** (bound +0.0320, over by 3e-4), gas-rich +0.056, but **8 of 17**
  faint rows move > 0.10 dex (max 0.77), **19/153** SPARC rows move > 0.10 (12 > 0.25), injected rms
  **0.168-0.208** vs a graded 0.0563 (line 0.0660) -> **G10a fails**.
- **Edge-on fifth:** -0.664 -> **-0.040** — a key has no trouble there (object-keyed, not
  inclination-keyed). **SPARC is the obstacle, not the tilts** — the mirror image of G10C_BIAS.
- **Gates:** G1/G3/G5 cannot be pushed toward FAILS (suppression only shrinks a deviation; G1 has 7
  orders of margin, Mars 0.173 of bound); G2 is already Newtonian (8.1e-6) and already FAILS. The
  cost lands on G10a.
- **Sign test:** `f_gas` has the wrong sign inside the 105 (+0.236, p 0.015) and the opposite sign
  in SPARC (-0.196); `Sigma_b` has the same sign in both; `j_b`/`V_rot` have the right shape but the
  faint quartile repeats the trend (V: +0.903 in the 105 vs +0.581 at the same V in the faint
  quartile). M/L x0.5/x2, radius convention and He conventions do not move it; the best classifier
  (stellar-only Sigma_b, AUC 0.877) buys **no repair at all**.

**Word: G10c FAILS / FAILS; no key rescue. The 105 and SPARC faint sit at the same MOND depth and
the same tested keys, yet differ by 0.65 dex. The universal law is not a function of g_bar and the
tested keys.**

## 3. LEAN_CLOSURE: the certificate of the closure state

- `CLOSURE_W2.lean`: **59 theorems, zero sorry**, exit 0, 0 errors, 0 warnings; 59 `#print axioms`
  lines, 14 theorems axiom-free, 45 on subsets of {propext, Classical.choice, Quot.sound}; no
  `sorryAx`. MUTATE: **15 errors**, exit 1.
- The four items: (1) `formB_tally = (10,5,2,0,0)`, total 17, index sets for the fails
  `[0,2,10,11,13]`, undecided `[15,16]`, passes `[1,3,4,5,6,7,8,9,12,14]`. (2) Ceiling swap:
  G0b fix 11/4/2; G2 fix with G6 paid 10/5/2 (pass-neutral); G0b+G2+G6-paid 11/4/2; P4R1
  (G2+G6 both pass) 12/3/2; `ceiling_generic`, `twelve_needs_two_unpaid`,
  `twelve_fixes_exactly_G0b_and_G2`, `twelve_impossible_under_cost`; the RGT2 squeeze re-proved
  over R. (3) G10c: -0.647 + 0.030 = -0.617 < -0.10, alt -0.656; the edge-on fifth -0.664 with
  CI [-0.833,-0.435]; the b/a bins, resolved rows, AGC 114905 and SPARC controls certified.
  (4) Kappa: `kappa = 1/(1+eps)`, `kappa 0 = 1`, `kappa eps = 1/2 <-> eps = 1`; two-fluid
  `1/(1+2eps) = 1/2 <-> eps = 1/2`; `f541 < 0.1317`; subluminal two-stream eps < 1; eps = 1
  implies c < du; 100 km/s < 1.5e-8; 6.1/8.4 sigma pulls for kappa = 1.
- Honest premises stated: the "only G0b and G2 are repairable" ceiling premise; the squeeze's
  monotone-tide scope; P4R1's physical realisation is a reading (hence 12/3/2 is conditional); the
  +0.030 max shift is a premise from G10C_BIAS; the median/tail Monte Carlo is left out.

## 4. State after wave 2

- **Kappa:** FITTED, and now closed from the CMB side too. The candidate's A1 is inert on kappa:
  its own A2 forces p = 0, hence eps = 0 and kappa = 1. The only coefficient-free number remains
  0.4607.
- **G10c:** FAILS on both footings, now with **two independent no-gos**: the inclination channel
  cannot move it (G10C_BIAS), and no <= 2-parameter key can reconcile it with SPARC
  (G10C_KEY). The 105 and SPARC faint are at the same MOND depth and keys but differ by 0.65 dex.
  The only untested channel is the velocity estimator itself (pressure support / asymmetric drift /
  beam smearing), which is the next lane.
- **Table:** form B 10/5/2; ceiling 11/4/2 (12/3/2 only under P4R1); no 17/0/0. The Lean
  certificate of this state is `CLOSURE_W2.lean`, verified here.
- The SYNTH2 candidate is reduced to its cold-sector ontology: kappa claim dead, G10c forecast
  dead, G0b/G2 still conditional (K2/K3). Its only surviving content is the one-object charge
  and the SFR1 sign cure.
