# MDF1 RESULT: pay the switch from the charge's own rest energy? (2026-11-22)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed; nothing downloaded; no
existing file edited. Criteria `FROZEN_CRITERIA.md`, sha256
e9157e32fbb61f9ffa8a9193be7d7a4a5667e00b2d31bde54f4e394a36c88b96, frozen 2026-11-23T02:39:37Z (UTC) after INVENTORY.md
and before any script or number. Not blind (disclosed in the criteria). Amendments: A0 (a crash fix, no criterion
changed) and A1 POST HOC (a known answer built wrong; section 4). Cold dark energy is a gravitating field component,
never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; every word below is the same
on both footings.

## 1. Words

| test | word (canonical = alt) |
|---|---|
| **Lane** | **CONSISTENT PAYMENT (ENERGY) BUT MOMENTUM UNPAID** |
| M1 energy | **ENERGY PAID**: total energy closes exactly with the decrement; the 1PN remainder is 1.5e-7 to 2.0e-6 of the source |
| M1 momentum | **MOMENTUM UNPAID**: no rest-mass change can carry the front's four-vector, which is spacelike (V/c = 7e-6 to 5e-5) and of Newtonian size (Pi_W = 0.44-0.48 of a column weight, against BI1's 1e-3 line) |
| M1 recoil arm | **RECOIL BREAKS THE HELD LAW**: a momentum-keeping kick moves each switched element at 3.9-8.4 v_f even at the fastest growth tried (8.7-19 v_f at the primary rate) |
| M1 non-spherical (BI1's 0.1 Mpc line) | **SELF-PROPELS**, marginally: d_10 = 0.010-0.121 Mpc at a 10 % offset; 1 of 12 cells per footing is over the line (log M_b 11.5, z 0.3, k 3) |
| M2 size of the charge violation | **NO VERDICT** as frozen (known answer KA-W built wrong). Under A1 (POST HOC): MARGINAL by the frozen thresholds, set only by the cluster bracket; every reading is <= 5.3e-4 of its own line |
| M3 already closed? | **NOT ALREADY CLOSED** as a class; its momentum residue fails the record's own covariant gate (BI1 B0), as BI1 (ii) did |
| M4 action term | **NOT CONSTRUCTIBLE AS AN ACTION TERM**; as an effective rule the Bianchi identity closes in energy and fails in momentum |
| M5 observables | **HARMLESS**: lensing and dynamical masses move by <= 5.5e-7 |
| MUTATE | MT1 BITES (wrong sign: ledger residual 2 s); MT2 BITES (displaced decrement: local residual 1.00 of s at the front); MT3 BITES (a superluminal switch surface flips the momentum word to PAID BY THE DECREMENT); Lean twin fails on both theorems |

Hand estimate before numbers: lane word 85 %. Every test word came out as estimated except two: M2 (estimated NOT
VISIBLE; NO VERDICT because a known answer was built wrong) and the non-spherical line (estimated MET at 60 %; came
out just over).

Said plainly:
- **The energy can be paid this way.** Take the switch's work out of the switching element's rest energy,
  delta N (c^2 + v^2/2 + Phi) = -W. Then total energy is conserved exactly, at the event, in the element. The charge is
  broken by 3e-8 to 4e-7 of itself. Nothing on the record can see that.
- **The momentum cannot.** This is decisive.
  - The switch's non-conservation is one four-vector, the gradient of the gate: f = -(h^2/2) grad(mu_K^2/K). At a front
    moving at speed V its energy part is V times its momentum part (sympy, exact).
  - The front moves at 2-15 km/s. So the four-vector is spacelike by five orders of magnitude.
  - Removing rest mass removes a timelike four-vector (J u). A timelike vector never equals a spacelike one (Lean P1-P3).
    So the decrement pays the energy part and leaves the whole momentum part.
- **What the momentum part is.** It is the held field's edge tension.
  - Inside the held region the polarization field has a Maxwell-like stress: tension W along its lines, pressure W*
    across them. This stress holds the charge against gravity everywhere inside (sympy, residual 0).
  - At the edge the field lines end in ACT2's 0.11 pc skin. There the unswitched dust cancels the polarization charge, so
    no charge is left to hold the lines. The gate takes the tension: exactly W(P_X) per unit area (closed form, checked
    numerically to 5e-12).
  - That is 0.44-0.48 of the weight of a column of held charge of height R_k. It does not need the front to move: a
    static held region in reading (O) already has it. A mass defect is an energy rule, and a static force carries no
    energy, so it cannot touch this.
- **Making momentum balance by a recoil is worse.** If the switching charge takes the reaction, each switched element
  is pulled inward at 4-34 v_f. The held law needs it at rest. The kick's kinetic energy would also cost 5e-6 to 6e-5 of
  the charge's rest energy.
- **A lopsided front makes the whole galaxy self-accelerate.** The baryons' pull on the lopsided held charge is not
  reacted. Over 10 Gyr at a 10 % offset this moves a galaxy 0.01-0.12 Mpc, against BI1's 0.1 Mpc line. This is an
  equilibrium-approximation estimate, and the local failure above does not depend on it.
- **No action gives the rule.**
  - A count-gated shift-breaking potential, eps Theta(n - k) V(tau), is an explicit step. N is continuous across it,
    so nothing is removed at the event (STP1's step theorem).
  - Afterwards it removes charge at a rate that depends only on tau, which is the time on held elements. Elements of
    different mass switching together would need different amounts.
  - An impulsive term that does remove the right amount must also make the clock jump by 2 tau delta N/N, which is
    600-10,000 yr across the front. The time function is then discontinuous.

## 2. Derivations (`mdf1_derive.out`; every sympy residual 0)

- **M1(a) canonical identity.** The 1+1D L_ACT2 with gate m(t, x) = mu_K^2/K and fields (phi, P, Phi) gives:
  - d_mu T^mu_nu + d_nu L|explicit + Sum EL_q d_nu q = 0 off shell, for nu = t and x;
  - d_nu L|explicit = (h^2/2) d_nu m - Phi d_nu rho_b;
  - the momentum density is -T^t_x = N v, with N = m h + P_x;
  - for a front m = M(x - X(t)): f_t + Xdot f_x = 0.
- **M1(b) KA-SKIN.** On the dust side, W(P) + N h - m h^2/2 is conserved. So the gate force is
  W(P_X) + N sqrt(2 W/m) + N^2/(2m), which is W(P_X) exactly at N = 0. Shooting with the nonlinear w at s_X = 0.05, 0.5
  and 0.9 agrees with the closed form to <= 1e-11: PASS. The skin's own charge feels N sqrt(2 W/m), which is 0 at N = 0.
- **M1(c) held stress.** sigma_ij = P_i A_j - delta_ij W*: sigma_rr = W, and
  d_r sigma_rr + 2(sigma_rr - sigma_tt)/r = N A.
- **M1(d) energy ledger.** d_t e + d_x S = s - J(c^2 + v^2/2 + Phi). This is 0 for J = s/(c^2 + v^2/2 + Phi). With
  J = s/c^2 it leaves -s(v^2/2 + Phi)/c^2.
- **M1(e1) four-vectors.** J gamma (1, beta) = F (V, 1) needs beta = 1/V, so it needs |V| > c. f.f = F^2 (1 - V^2) > 0,
  while (J u).(J u) = -J^2. In the charge's rest frame the decrement can pay F V (energy). It cannot pay F (momentum).
- **M4.** H = N^2/(2m(t)) + eps Theta V(tau): Delta H = c N^2 + d, with d = eps V(tau_k) independent of N, and
  Delta N -> 0 across the step. An impulsive generator must be G = tau Delta H(N)/c^2 + g(N), which gives
  Delta tau = 2 tau delta N/N.

## 3. Numbers (`mdf1_numbers.out`; 12 cells per footing: log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3)

| item | canonical | alt |
|---|---|---|
| eps_1PN (remainder of J = s/c^2) | 1.5e-7 to 1.9e-6 | 1.6e-7 to 2.0e-6 |
| front speed V = (8/9) R_k/t; V/c | 2.1-14.6 km/s; 7.0e-6 to 4.9e-5 | same |
| Pi_W (edge tension / column weight) | 0.439-0.481 | 0.444-0.483 |
| Pi_W* (STP1's form; KA-PI) | 0.488-0.496 | 0.489-0.497 |
| recoil Delta v/v_f at gamma_Q 0.5 / 8/9 / 2 | 15.5-32.2 / 8.7-18.1 / 3.9-8.1 | 16.3-33.7 / 9.2-19.0 / 4.1-8.4 |
| recoil rest-mass cost | 5.3e-6 to 5.2e-5 | 6.3e-6 to 6.2e-5 |
| 10 % offset: a_sys/a0; d_10 | 6.9e-5 to 7.9e-4; 0.010-0.120 Mpc | 5.7e-5 to 6.6e-4; 0.010-0.121 Mpc |
| delta N/N held (E_W/Q 0.44-0.48) | 2.9e-8 to 3.2e-7 | 3.2e-8 to 3.5e-7 |
| delta N/N maxima: local / per galaxy (59.5 M_b) / x 3 | 3.4e-7 / 5.0e-8 / 9.5e-7 | 3.7e-7 / 6.1e-8 / 1.05e-6 |
| clock jump of the impulsive realisation | 630-9,350 yr | 690-10,300 yr |
| M5 delta M_dyn/M; M_lens - M_dyn; vs ACT2 (O) | 3.7e-8 to 5.1e-7; -1.9e-8 to -2.5e-7; -2.7e-8 to -2.9e-7 | 4.0e-8 to 5.5e-7; -2.0e-8 to -2.7e-7; -3.0e-8 to -3.2e-7 |

Cosmic: delta N/N = 9.7e-10 to 5.9e-7 (Omega_bgal 0.003-0.006, W 3.1-26 M_b v_f^2, v_f 50-300 km/s). Clusters, if
their charge switched: <= 3.8e-5.

- **M2, where N conservation is used.** The cosmic 5.41 has a 1 % late-charge line (R541B GB5); the readings are
  <= 1.1e-4 of it. The supply budgets have 0.10 dex lines; the readings are <= 4e-6 of them. The xi band: the cosmic
  reading is <= 5.3e-4 of it. RB1's cluster edge: <= 3.8e-4.
- **M5, lensing.** The held field's stress is a tension W (radial) and a pressure W* (transverse). Its trace,
  Int T_kk = 4.9-14.5 M_b v_f^2 inside R_k, makes the lensing mass lower than the dynamical mass by 2e-8 to 3e-7. The
  record's tightest lensing line is 0.05 dex (H9), and its readings sit at 1.3-1.4 times the law. So this cannot be
  seen. The stress is there in ACT2's held state with or without the mass defect.

## 4. Known answers and amendment A1

| check | result |
|---|---|
| KA-SKIN (closed form vs ODE shooting, nonlinear w) | PASS (agree to <= 1e-11; gate/W(P_X) = 1 at N = 0) |
| KA-PI (Pi_W* vs STP1's Pi_front, 16 cells) | PASS (max \|Delta\| 1.0e-10) |
| KA-W (E_W vs ACT2's L2 U_P) | **FAIL** as frozen (up to 9.8 %), so M2 is NO VERDICT |
| KA-W' (A1, POST HOC: ACT2's own L2 = min(X_law, C_R_k)) | PASS (2.0e-12, 16 cells). The frozen mismatch sits only where C_R_k < C_law(R_k). So the check was built against a different layout; the integrator is right |

Under A1 the M2 values stand. The frozen thresholds give MARGINAL, only because the cluster bracket (3.8e-5) exceeds the
frozen common line 1.1e-5. M2 does not enter the lane word.

## 5. M3: is it already closed?

Not as a class. No line on the record pays a step from the switching charge's own rest energy. The nearest lines:
- **MBS1 D1 / CBK1** close CREATING O(1) charge (to supply the halo, or dark energy to new mass). Here charge is
  destroyed, by 1e-7, inside the cold sector, with no dark energy involved. Omega_m(a) changes by about 1e-7 relative.
- **R7** asks that a non-variational completion not create energy. That is met: total energy is conserved exactly.
- **R541B** (V(tau) on the clock) is the nearest action form. It is TRADES on the record, not closed. Gated by the count,
  it fails here for its own reasons (M4).
- **X54**: the equivalent xi is <= 5.9e-7, inside the band. **CQ4** is a different symmetry (the unimodular
  Lambda -> Lambda + delta). **R541A, R541C-E**: no coupling to matter or to currents is used. **X14 C9**: nothing
  merges here.
- **BI1 (ii)** is where the momentum part lands. The record's own B0 gate fails any switched coupling whose Bianchi
  violation is >= 1e-3 of rho g. The edge tension is 0.44-0.48 of the column weight even when averaged over the whole
  column, the most generous way to read it.
- **STP1 and DEX1** named the momentum part and left it open. This lane closes it for every rest-mass payer.

## 6. Limits and caveats

- Newtonian order with the 1PN energy ledger; the four-vector argument is exact. Spherical law profile with point-mass
  baryons. The front speed is the self-similar R_k ~ t^(8/9). The word survives any front slower than c.
- The front is taken thin, as in reading (O), where the count steps per element. A thick transition in which held
  charge carries part of the tension is not computed. It would need a stiffness keyed on something other than the
  count, and those keys are closed (DSW1, MBS1 R8).
- Two things would remove the edge tension. One is held field lines that continue past R_k (the law's tail). In reading
  (O), mu_out kills P in the unswitched dust within 0.11 pc (ACT2 B2), so they cannot. The other is a new field with its
  own stress at the edge: a wall or a second carrier, both closed (SWT1 / HE1, MBS1 D5).
- The non-spherical d_10 assumes the truncated, offset held region stays in equilibrium; it is an estimate.
- The cosmic and cluster brackets are brackets, not runs.
- Compute: sympy ~1 s; numbers < 1 s; Lean ~10 s each. Memory < 0.3 GB. No GPU. A re-run of the numbers gives identical
  output (timing line aside).
- Lean `MDF1.lean` (E1 ledger, P1 no-pay, P2 front spacelike, P3, S1 stress equilibrium, K1 skin, C1 clock jump)
  compiles (exit 0). The twin `MDF1_MUTATE.lean` (wrong-sign ledger; no-pay claimed for a timelike source) fails on
  both theorems, as it must.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, mdf1_derive.py/.out/.json (+ _MUTATE),
mdf1_numbers.py/.out/.json (+ _MT3), mdf1_posthoc_A1.py/.out/.json, MDF1.lean, MDF1_MUTATE.lean, compile.txt,
compile_MUTATE.txt, run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
