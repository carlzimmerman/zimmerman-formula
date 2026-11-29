# DEX1 RESULT: a dark-energy exchange term to pay the switch of candidate C* (scratch, 2026-11-21)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed. Lane id DEX1 was free.
Criteria `FROZEN_CRITERIA.md`, sha256 5f73ad81a72b998bec91744d63d2f2fa65838534ebe6a5b808155be6123dab88, frozen
2026-11-22T02:57:48Z (UTC) before any script or number (`FROZEN_SHA256.txt`); hand expectations disclosed there.
Four post hoc amendments (`AMENDMENTS.md`); none changes a check, threshold or word. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never
pooled; every word is the same on both.

## 1. Words

| form | word (canonical = alt) |
|---|---|
| step 1: has the record closed this class? | **NOT ALREADY CLOSED** (section 2) |
| (i) rho_DE inside mu_K or W | **NOT CONSTRUCTIBLE** (the explicit count step survives; a constant rho_DE does no work) |
| (ii-a) exchange with a pure vacuum (w = -1, V(x)) | **EXISTS BUT BREAKS THE STATIC LAW** (the depleted vacuum pushes on the held field with 0.38-0.96 of its weight; 0.98 deep) |
| (ii-b) exchange with a rolling dark-energy scalar, Q along d phi | **EXCHANGE TERM EXISTS (healthy, DESI-safe)**, for a rolling dark energy with 1 + w >= 6.6e-5 / 6.3e-5 at the switch; **not for an exact cosmological constant** |
| (iii) AC2q: the clock is the dark-energy scalar | **NOT CONSTRUCTIBLE** (AC2q has no mu_K; on one shift-symmetric field the step survives, and V(phi) is R541B's charge source) |

Said plainly:
- The only form that works is an equation-level exchange with a dark energy that rolls. It is not an action term:
  ACT2 already showed the switch has no healthy action reading, and a source q / phidot is not one either.
- The energy is too small to see. Over cosmic time it is Omega_drawn = 2.6e-10 to 6.1e-8 of critical. The xi
  equivalent is <= 3.4e-8, inside X54's band [-0.0035, +0.0011] by about 3e4. DESI moves by <= 2e-6 sigma.
- It needs dark energy to roll: phidot != 0, and 1 + w >= 6e-5 at the switch (3e-4 at the worst radius). An exact
  Lambda cannot pay, because exchange with a scalar runs along d phi, and that vanishes for Lambda.
- What it does not pay: only the energy part of the switch's non-conservation. The momentum part at a moving switch
  front, -(dL/dn) grad n, is not covered and was not graded (section 6).

## 2. Step 1: what the record closed

| lane | what it is | class | file:line |
|---|---|---|---|
| R541A | -alpha rho_b f(Q), beta (Q - 1) T: clock coupled to MATTER, to make the cold share | EXCLUDED (R_cold = 0; MICROSCOPE, Cassini) | closure_2026_11_10/R541A_clock_matter_coupling/RESULT.md:1, 10 |
| R541B | V(tau) on the clock: "a decaying vacuum dumped into the clock's dust", early, to make R = 5.41 | TRADES (not an exclusion); charge source dC/dt = -a^3 V' | closure_2026_11_10/R541B_early_symmetry_breaking/RESULT.md:1, 26-30 |
| R541C / D / E | Gauss-Bonnet, baryon current, B - L current: sources of the cosmic AMOUNT | EXCLUDED | R541C/D/E RESULT.md:1 |
| A.C26 = X54 | smooth background exchange Q = xi H rho_c at ALL epochs, along the cold 4-velocity | EXCLUDED BEYOND xi in [-0.0035, +0.0011] | census_A.md:87; rebuild_2026_10_22/X54_cold_de_exchange/README.md:14; FROZEN_CRITERIA.md:29-33 |
| A.C38 = X6 | a separate dust coupling in the khronon family | NO-GO (double counts) | census_A.md:99; X6_dust_coupling/README.md:3-17 |
| A.C39 = X57 | exclusion mechanisms coupling to matter | M1-M4 EXCLUDED | census_A.md:100 |
| A.C40 | feedback energy couplings to baryons | WRONG SHAPE / FAILS | census_A.md:101 |

Decision: an exchange that is zero for n < k and acts only at an element's k-th crossing is **not** any of these.
- It pays an energy step at fixed charge. It does not make the cosmic amount (R541A-E) and does not couple to
  baryons (R541A, C38-C40).
- It is not X54's smooth Q ~ H rho_c at all epochs.
- Averaged over the cosmos it is a C26-type exchange, so it must sit inside the xi band. It does, at xi_eq <= 3.4e-8.
- R541B is the nearest class: a potential on the clock field itself. That is form (iii), and it fails here for a
  different reason (section 3).

## 3. The forms (`dex1_derive.py/.out/.json`, sympy)

The base is ACT2's L_ACT2 in reading (O). For one element with a stepped coefficient m(t) = mu_K(n(t))^2 / K:

    dH_c/dt = -(dm/dt) qdot^2 / 2 = -dL/dt|explicit    (sympy: True)

Integrated across the step this is ACT2's W_sw.

- **(i)** m -> M2(t, psi), with psi a dark-energy scalar (or b = rho_DE constant).
  - sympy: dE_total/dt = -d_t M2|explicit qdot^2/2 exactly (residual 0).
  - psi takes no share of the step. A constant rho_DE has no dynamics, so it does no work (PAY1 RESULT.md:105).
- **(ii-a)** interacting vacuum, d_mu T^mu_nu(vac) = -d_nu V, with Vdot = -q at the switch.
  - Energy is conserved (residual 0).
  - The depletion V0 - e(x) stays pinned, because a vacuum has no gradient dynamics. Bianchi then puts the force
    +grad V on the receiving sector permanently.
  - On the law profile, with e = (a0^2/K)(-s - ln(1 - s)) and s = G Q(<r)/(r^2 a0), that force is 0.38-0.96 of the
    held field's weight N g over x in [1, x_k]. It is 0.98 at x = 50, and tends to 1 in the deep regime analytically.
    K-STATIC (<= 1e-3) fails.
- **(ii-b)** canonical scalar: phidd + 3 H phid + V'(phi) = -q / phidot.
  - The total d(a^3 e_c) + d(a^3 rho_phi) + p_phi d(a^3) has residual 0.
  - The identity d_mu T^mu_nu(phi) = (Box phi - V') d_nu phi has residual 0 (1+1D), so a scalar exchanges only along
    d phi, in dark energy's rest frame.
  - The clock's equations are unchanged, so ACT2's C1-C4 health holds on both sides.
  - The dark-energy sector stays a canonical scalar with c_s = 1, and the source carries no derivative coupling.
  - Its single requirement is phidot != 0.
- **(iii)** AC2q has no K(Q) and no mu_K (EQUATIONS_IN_ORDER.md:37-40), so C* has nothing to act on. Putting a stepped
  K(Q) back on phi:
  - the step's work survives: dE/dt = -mu2'(thetadot - 1)^2/2, residual 0;
  - the only other reservoir is V(phi), which makes charge (d/dt[mu2(thetadot - 1)] = -V'), as in R541B;
  - V(phi) acts wherever the field rolls, not at the switch.

## 4. Checks (`dex1_numbers.py/.out/.json`, `dex1_words.*`)

| check | (ii-b) canonical | (ii-b) alt | note |
|---|---|---|---|
| K-CONS | residual 0 | residual 0 | sympy; MU1 sign flip gives 2 q a^3 |
| K-EARLY | n = 0 gives q = 0 identically | same | W1 / BBN / CMB untouched (structural) |
| K-HEALTH: 1 + w_min at R_k (linearity, \|grad dphi\| <= 0.01 phidot/c) | 6.6e-5 | 6.3e-5 | max over radius 3.0e-4 / 3.2e-4; t_sw = 0.1 Gyr (worst); PASS (<= 1e-3) |
| K-STATIC: force on the held field / N g, at 1 + w_min | <= 2.0e-5 | <= 2.1e-5 | PASS (<= 1e-3). Local dark-energy change <= 4.1e-11 / 3.9e-11 |
| K-DESI: Omega_drawn | 2.8e-10 to 5.8e-8 | 2.6e-10 to 6.1e-8 | W from ACT2 (net min to gross max), v_f 50-300 km/s, Omega_bgal 0.003-0.006 |
| K-DESI: \|Delta sigma\| at the high corner | <= 1.9e-6 | <= 2.0e-6 | PantheonPlus / Union3 / DESY5; PASS (<= 0.01) |
| xi equivalent | <= 3.2e-8 | <= 3.4e-8 | inside [-0.0035, +0.0011] |

**Direction.** Taking energy from dark energy as galaxies form does make rho_DE fall late. With CBK1's Madau timing,
though, most of the fall comes at z ~ 1-3 and the curve is nearly flat today.
- In CPL terms this is wa > 0. The dark energy alone gives w0 = -1 - 5e-8 and wa = +4e-7 to +1.7e-6. With the held
  energy included, w0 = -1 + 2e-8 and wa = +7e-7.
- So it moves away from DESI's preferred wa < 0. Sigma rises on PantheonPlus and Union3 and falls slightly on DESY5.
- The size is negligible either way, about 1e-6 sigma. A test amplitude of 1e-3 gives sigma changes of +0.03 / +0.01 / -0.01.

## 5. Known answers and MUTATE

| check | result |
|---|---|
| KA1 ACT2 ranges | W_sw 3.30-9.63 / 3.68-10.22; net 3.72-7.79 / 3.12-6.83 M_b v_f^2: PASS |
| KA2 CBK1 machinery copy | LCDM 2.56 / 3.39 / 3.91; CBK1 primary 15.22 / 12.57 / 14.60; zero draw (-1, 0): PASS |
| KA3 row 3.1 | a0 = (1/2) c sqrt(G rho_DE), Planck 2018: 9.3603e-11 (rel. -5e-6): PASS. The alt footing at the same rho_DE has kappa_eff = 0.604 |
| KA4 law profile | s -> 1 at the point mass, s x -> 1 deep (0.989 at x = 50): PASS |
| MU1 (exchange sign flipped) | K-CONS fails (residual 2 q a^3). (ii-b) goes to NOT CONSTRUCTIBLE (conservation), and so does (ii-a). **Bites** |

## 6. New prediction, and what remains untested

- **New prediction (structural, not measurable now).** If C* is paid this way, dark energy is not an exact
  cosmological constant: 1 + w >= ~6e-5 wherever and whenever galaxies switch. No survey resolves that, so the
  prediction is real but cannot be tested.
- **Other effects, all far too small to measure:**
  - a0 drift from the drain: Delta a0 / a0 <= 4.5e-8;
  - a dark-energy dip at galaxies: <= 4e-11.
- **Conditional (reported, not graded).** A canonical scalar cannot be phantom. The DESI chain means' CPL w(z)
  crosses -1 at z = 0.36 / 0.44 / 0.40 (PantheonPlus / Union3 / DESY5), and galaxies switch mostly beyond that. If
  the phantom crossing is real and not a CPL artefact, (ii-b) needs a non-canonical dark energy, which was not tested.
- **Untested:**
  - the momentum part of the switch's non-conservation at a moving front, -(dL/dn) grad n. It is spacelike when the
    front moves slower than light, and an exchange along d phi cannot pay it. Its size was not computed, here or in
    ACT2;
  - a covariant derivation beyond Newtonian order;
  - multi-element timing (t_sw is bracketed only at 0.1 and 1 Gyr);
  - the relaxation sink R, which (ii-b) does not supply;
  - minihalo-epoch switches;
  - any action from which q / phidot follows.
- Compute: < 2 s in total, nice 19. Nothing downloaded. No existing file edited.

Files: `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt`, `AMENDMENTS.md`, `dex1_derive.py/.out/.json`,
`dex1_derive_MUTATE.out/.json`, `dex1_numbers.py/.out/.json`, `dex1_words.py/.out/.json`, `dex1_words_MUTATE.out/.json`.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
