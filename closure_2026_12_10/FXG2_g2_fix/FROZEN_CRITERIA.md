# FXG2 — a route for G2 (wide binaries) that keeps G1/G3, G6, G16 and the dwarfs: FROZEN CRITERIA

Frozen 2026-12-10, committed alone before any FXG2 script, Lean file or graded number. Carl's decision (2026-12-10):
fix the gates; work all lanes; frozen data tests decide; nothing is fixed, but every change must keep the ten passing
gates. Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Cold dark energy is a gravitating field component, never a
particle. External field: ACTUAL-FIELD reading (record rule 11-12). No network; Gaia DR4 only as already on disk;
the DR4 pre-registration is not opened for writing; form B is scored by the 11-05 rows.

## 0. What G2's frozen grade needs (record check, done before freezing)

* **Line.** FREEZE.md row G2 (FRZ1, origin 8e4671fe4e): the completion's predicted pooled wide-binary gamma through
  the registered pipeline must sit in **Arm A's band: 1.1614-1.1814 (canonical), 1.1917-1.2267 (alt)**. Form B
  predicts Newton (gamma_v - 1 = 8.1e-6 at 20 kAU; CQ2 95303af61c, C6 ae428dc252), so G2 FAILS by theory vs band;
  no DR4 number enters that comparison (RAW2 ASSUMPTIONS_LEDGER section 0). RAW2's raw gamma-hat (1.068 / 1.076)
  and G15's registered gamma-hat (1.1375 / 1.1575) are information, never G2 graders.
* **Operational grader used by every member-search lane since 12-09 (MUT1, KMS1): registered reading R (outcome B).**
  `mut1_core.evaluate` (closure_2026_12_09/MUT1_lagrangian_mutation_search, read-only):
  - **bins:** DR4's seven separation bins (ARA6's committed DR4 population and template, MASTER_SCREEN
    `BinsHarness`), per pair gamma = 1 + S (gamma_PQ - 1) at the pair's r3d and Mt, chi2 <= 14.067;
  - **S4:** pooled gamma on CW1's four 30,000-pair PQ populations (registered pipeline, `ArmHarness.SAVED`) in band;
  - **EXT:** pooled gamma on TWR1's 16 EXT populations (seed 20261209) in band.
  G2 (B) PASSES iff all three hold. **Outcome N** (|pooled - 1| <= 2 sigma_b, sigma_b 0.0629 / 0.0572) printed beside.
* **Why no single screen variable works (ALT1, closure_2026_12_08):** Pal 4 sits between the binaries and the
  galaxies in size, density and T, and overlaps the binaries in g_int and g_int/g_ext; under G6's central reading
  (Pal 4 Newton) every one-variable screen needs 3 switches or has none. MASTER_SCREEN: 0 / 41,664 single-family
  members pass DR4 bins + G1 + Pal-4-Newton + Solar System. MUT1: the only G2-passing members on record are
  two-branch screens switched on the external field (g_e >= 1e-10) with a fitted hi-branch length (0.0583 pc
  canonical gk), and none survives a +-10 % change of that length ("fit, not find").
* **HHG1 (c90957c1d0):** a form-B-class grad-div screen F(Pi) that keeps the planets clean keeps a static isolated
  1 Msun field below the law out to 28.59 / 30.92 kAU (reduction R1; not the gate's state: field, mass, estimator).
* **New inputs today.** HCK1 (588db0e449): P18 inconsistent for moving sources; its minimal completion P18H (holder
  sigma = -rho_Q at rest in the cosmic frame) is GR at linear order for every mu_K and every source velocity; Mars
  caps the literal static held-clock term at mu_K <= 1.417e5 per Mpc. BFG1 (fb4660418a): binaries sit inside the
  Milky Way's locked clock (law on); the lock proxy also locks Pal 4 and the satellites, so it does not separate them.
  V4K2 (criteria 28e24c23e0, running): W(T) = S_pow(T* = 2e-27, n = 2), monotone in T; not duplicated here.

## 1. Candidates (each graded per footing)

**C1 — P18H acting on a binary moving through the Milky Way's clock (derivation).** Claim to be checked: P18H's holder
cancels the held clock's (mu_K-mass-term) charge exactly, sigma = -2 m_K2 A_h00 (HCK1 `holder_cancels`), for every
source velocity (HCK1 D2, j = 0); the law's phantom term lives in the QUMOND sector and is not touched. Hence P18H
adds zero to the binary's field at every separation and leaves S unchanged: **its G2 card equals form B's.** Beside:
the literal static held-clock (Helmholtz) excess at a binary, f(x) = cos x + x sin x - 1, x = mu_K r: below Mars's
ceiling (mu_K <= 1.41e5 per Mpc), at r <= 30 kAU, x <= 1/10 and f <= x^2/2 (Lean, the boost is < 2.2e-4, far under
the band floor's 0.1614), so **no mu_K route to G2 exists** whatever the holder. Words: **NOT A SCREEN (NEUTRAL)** if
the derivation holds, else **NOT DECIDED**; and **NO MU_K ROUTE** if the Lean cap holds.

**C2 — zero-new-constant field-switch members (numbers).** MUT1's two-branch grammar with every new number fixed by
the law or by measured fields, none fitted:
- switch at g* = a0 (the footing's own a0): hi branch where the body's external field g_e >= a0;
- lo branch = form B's own screen, step at 25 pc (L* already FITTED in form B; nothing new);
- hi branch: a body key at a **natural length**, one of
  - **RM**: the MOND radius r_M = sqrt(G M / a0) (MUT1 key B with L = sqrt(G Msun / a0), gamma = 1/2),
  - **RE**: the external-field radius r_e = sqrt(G M / g_e) (g_e the body's external field as the grader passes it),
- with a parameter-free shape: **step**, **gk** (1 - exp(-x^2/2)), **din** (1 / (1 + x^-2), KMS1's).
Six members (N-RM-step, N-RM-gk, N-RM-din, N-RE-step, N-RE-gk, N-RE-din) x two footings. Graded with
`mut1_core.evaluate` unchanged (all seventeen rows as MUT1 grades them); the RE key and the din shape are plugged in
by patching `key_x` / `h_shape` / `S_member` in the FXG2 process only (as KMS1 did), and the RE key gets the same
health check as key B (`bkey_kinetic_ok`).
- **Per-gate words read off:** G2 (B) and G2 (N) beside; G1 (Park <= 1); G3 (planets <= 1 and ppn <= 2.3e-5);
  G6 (Pal 4 max S <= 0.02, both Pal 4 fields); **dwarfs**: G10a word from the SPARC length (r99 <= LMAX 272.6 pc) AND
  every one of ALT1's 24 dwarfs (CQ1's loader, D10's Milky Way field g_mw at R = D with EBR's three baryon masses;
  M31 satellites and isolated galaxies have g_e < their MW value) has g_e < g*, so it reads the lo branch = form B's
  screen and keeps form B's dwarf word; **G16**: G12 PASSES iff the longest class length <= LMAX, then G16 NOT DECIDED
  as for form B (word unchanged); every other row as MUT1 grades it.
- **Robustness (MUT1's own test):** each member that reads G2 PASSES is regraded with its hi-branch length x 0.9 and
  x 1.1 (information, two fresh evaluations). ROBUST iff G2 PASSES at both.
- **Member word:** **KEEPS THE TEN AND PASSES G2** iff on that footing G2 (B) PASSES and G1, G3, G4, G5, G6, G7, G8,
  G9, G12, G14 all PASS (tally 11 / 4 / 2 / 0 or better); else **FAILS G2** or **BREAKS <rows>**.
- **Lane word for C2, per footing:** **NATURAL ROUTE FOUND** (some member KEEPS THE TEN AND PASSES G2 and is
  ROBUST); **NATURAL ROUTE FOUND, TUNED** (keeps the ten and passes G2, not robust); **NO NATURAL ROUTE** (none).
  A found route is a template (a screen rule), not an action: G0a reads NOT GRADED for a switch, as in MUT1.

**C3 — V4K2's tidal gate W(T).** By ALT1 (monotone in T) it cannot pass G2 and G6-central together. Lean: for any
antitone S of T and T(Pal 4) <= T(binary), S(Pal 4) <= 0.02 < S(binary) is impossible; with ALT1's band edges
(Pal 4 T <= 10^-27.78, binaries T >= 10^-26.83 s^-2, canonical) the order holds. Word: **COVERED BY ALT1** (G2 and
G6-central exclusive). V4K2's own numbers are read if they have landed when FXG2 reports; never regraded here.

**C4 — KMS1 motion screen and BFG1 lock.** Cited, not rerun: KMS1 ties form B under outcome B (no member gives the
boost); BFG1's lock proxy locks binaries and Pal 4 alike.

## 2. Controls

* **K0:** form B (`mut1_core.FORM_B`) reads 10 / 5 / 2 / 0 on both footings, G2 FAILS, S4 0.9925 / 1.0131 within 5e-4.
* **K1:** MUT1's best canonical member (switch 1e-10; hi gk at 0.05832 pc, gamma 0; lo step 25 pc) reproduces 11 / 4 /
  2 / 0, chi2 10.111, S4 1.1719, EXT 1.1739, G1 0.4248 x Park, each within 2e-3.
* **K2 (SI):** r_M(1 Msun) recomputed by hand in SI (7.96 kAU canonical, 7.24 kAU alt) within 1e-3 of the code's.
* **K3:** the RE patch with g_e set equal to a0 reproduces the RM member's per-pair S on the DR4 bins exactly.
* **MUTATE (numeric):** g* set to 0 (every body on the hi branch): every C2 member and K1 must read G6 FAILS (Pal 4
  unscreened). If not, the switch is not doing what is claimed, and C2's words read NOT EVALUABLE.
* **Lean:** `FXG2.lean`, standard axioms only (propext, Classical.choice, Quot.sound), zero sorry, run with
  `lake env lean` (no lakefile edit). Theorems: P18H neutrality (source sum zero for every v), the binary Helmholtz
  cap below Mars's ceiling (x <= 1/10 at 30 kAU, f <= x^2/2 < 0.1614 and < 0.1917), the switch branch assignment
  (Sun 2.32e-10, binaries 1.9e-10 >= a0; Pal 4 <= 7.30e-11, SPARC <= 1.59e-12, dwarfs <= their computed maximum
  < a0, on both footings), r_M(1 Msun) > Saturn's 9.58 AU (step members: planets' phantom exactly zero), and the
  ALT1 antitone lemma with the band edges. **MUTATE twin** `FXG2_MUTATE.lean` with planted wrong constants (alt a0
  above the binaries' field; cap x^2/4 at x = 1/10; Pal 4's T above the binaries') must fail (exit != 0).
* Peak RSS <= 6 GB; one process at a time; no raw data committed.

## 3. Words reported

Per footing: C1 (NOT A SCREEN (NEUTRAL) / NOT DECIDED; NO MU_K ROUTE), C2 lane word and each member's per-gate words
(G2, G1/G3, G6, dwarfs, G16), C3 COVERED BY ALT1, C4 cited. **G2's gate word for form B as adopted is not changed by
this lane**; a found route is reported as a candidate completion with its fitted-constant count, for the frozen
tests, not for acceptance.

## 4. By-hand guess (written before any run)

C1 NEUTRAL, NO MU_K ROUTE. C2: the step members screen the binaries' inner pairs out to ~8-10 kAU; the canonical band
sits above the bare law's 1.147, so some inner screening is needed; I guess N-RM-gk lands nearest the band on both
footings but misses it on at least one, and the step members fail G1 (Park) because the quadrupole comes from the
phantom beyond r_M. Lane word guess: NO NATURAL ROUTE on canonical, uncertain on alt.
