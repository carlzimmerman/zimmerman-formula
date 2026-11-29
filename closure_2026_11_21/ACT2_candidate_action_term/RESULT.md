# ACT2 RESULT: candidate C* written as an action term (2026-11-21)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed. Criteria `FROZEN_CRITERIA.md`,
sha256 847ca9f4b8e16811b6e73065fe8a75228b6bea14a083f6ba47a7ba9f3e5d403c, frozen 2026-11-22T02:39:35Z (UTC) before any
script existed (`FROZEN_SHA256.txt`). The criteria disclose the hand expectation and one pre-freeze comparison (KA6).
Three post hoc amendments (`AMENDMENTS.md`). Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; every word is the same on both footings.

## 1. Words

| reading | word (canonical = alt) |
|---|---|
| **Lane** | **ONLY WITH A NON-CONSERVATIVE SOURCE** (the switch does work W_sw = +3.3 to +10.2 M_b v_f^2 per galaxy; no local payer at the switch; the one channel not closed is the vacuum, which the action does not contain) |
| (V) fully variational, n = n[phi] varied | EXISTS BUT NOT WELL-DEFINED AT THE SWITCH (C6: the Lagrangian jumps by Delta L = +4.1 to +9.7 M_b v_f^2, so the varied equations carry an impulsive memory force built from the flow map's Jacobian) |
| (M) count as a field with a multiplier | EXISTS BUT GHOST (C5: H = lambda (S - v n_x) is linear in the multiplier's momentum, unbounded below) |
| (O) action at fixed count, count updated (a rule) | meets A1, A2, B1, B2, C1-C4 on both footings; energy not conserved at switch events (E2) |

Said plainly:
- **The transfer needs no new term.** The adopted action already holds it. Its coupling h div P makes N the canonical
  momentum of the clock, and h is re-solved from N at every instant. When the count switches mu_K from mu_out to mu_in,
  N stays continuous and the same constraint moves the charge out of the dust part and into div P. After the switch
  the polarization part holds 0.9995-1.0000 of the charge (dust share 5e-5 to 2.3e-3). Before it, the polarization part
  holds 3e-11 to 7e-10.
- **N is conserved identically.** This is Noether's theorem for the shift symmetry, and it holds for any count-dependent
  mu_K(t, x).
- **Health is met on each side and across the switch.** No ghost, bounded growth rates, and a strictly convex
  constraint. Across the switch phi and v are continuous and only the acceleration jumps.
- **Energy is not conserved.** Lowering mu at fixed N raises the energy, since dH/d(mu^2)|_N = -h^2/(2K) < 0. So the
  switch does positive work, and no pure action with conserved energy gives C*. The two honest action readings fail:
  (V) is not well-defined at the switch and (M) is a ghost.
- **C*'s S3 is not delivered.** The law's profile is the minimum of the held energy at fixed charge. Reaching it
  needs a further sink (R = 0.25-0.87 M_b v_f^2) for any arrival layout that is not already the law's.

## 2. The construction

Newtonian order, gamma_L = 0 (the Pi^6-blend term acts on D.P and is unchanged). Units K = 4 pi G.

    L_ACT2 = -|grad Phi|^2/(2K) - rho_b Phi + (mu_K(n)^2/(2K)) h^2 + h div P - W(|P|),
    h = -(phi_t + |grad phi|^2/2 + Phi),   W(p) = -a0 p - (a0^2/K) ln(1 - K p/a0)   (W'(p) = |A|, K P = a0 A/(a0 + |A|))
    mu_K(n) = mu_out = 8.89e6 per Mpc (n < k),  mu_in in (0, 1.00] / (0, 0.765] per Mpc (n >= k),  k in {2, 3}
    n = Morse index of the element's flow line: D_t n = sum_j delta(t - t_j), J(t_j) = 0;  n = 0 before the first crossing
    covariant: K(Q) -> mu_K(n)^2 (Q - 1)^2 in v3s, n counted along the khronon's flow lines

Field equations (sympy, `act2_derive.out`):
- EL_phi gives d_t N + div(N v) = 0 with N = mu_K(n)^2 h/K + div P. The residual is 0 in 3D, for arbitrary
  mu_K^2(t, x) and arbitrary W.
- EL_Phi gives lap Phi = K (rho_b + N).
- EL_P gives -grad h = W'(|P|) P/|P|.

**Non-conservative source (reading O).** At each element's k-th crossing the coefficient steps at fixed (phi, N). The
energy density is

    H = (mu^2/2K) h^2 + W(P) + N v^2/2 + N Phi + gravity

It is conserved between switches and changes at a switch by

    W_sw = Int [W(P_+) + (mu_in^2/2K) h_+^2] dV + skin - Int (mu_out^2/2K) h_-^2 dV   > 0

The skin is the unswitched layer of width 1/mu_out = 0.11 pc around the switched region. There the unswitched dust
part absorbs the polarization flux: div P = -Q_k and the dust part is +Q_k, with N unchanged. The record's forced
outer tail (PAY2) is therefore absent in ACT2. The tail's energy would be 3.6-7.4 M_b v_f^2.

Accounting:
- The work comes from a source the action does not contain (section 4).
- Relaxation onto the law's profile needs a sink R.
- Net, from arrival dust at rest to the held minimum: W_sw - R.

## 3. Checks (`act2_derive.out`, `act2_numbers.out`)

| check | result |
|---|---|
| A1 n < k (incl. n = 0) | identical to the adopted density at mu_K = mu_out (sympy difference 0) |
| A2 n >= k, static | identical at mu_K = mu_in. Static equation div[g/(a0+g) grad psi] + mu_in^2 psi = K rho_b (row 2.5), and the law at mu_in -> 0. mu_in sits inside the KiDS / SPARC ceilings, so the rows the record passes are kept in the sense of those ceilings (exactly the adopted galaxy reading only as mu_in -> 0) |
| B1 Noether | residual 0 (3D, arbitrary mu_K(t, x), arbitrary W) |
| B2 transfer | per mode f_P = k^2/(k^2 + mu^2). At k = 2 pi/R_k: 2.8e-11 to 6.9e-10 before, 0.99954-0.99998 after. Spherical solve: dust share after 8.6e-5 to 2.3e-3 (canonical), 5.0e-5 to 1.3e-3 (alt) |
| C1 ghost | kinetic coefficient (mu^2 + k^2)/(2K) > 0 on both sides |
| C2 gradient / Hadamard | without gravity omega^2 = K N0 k^2/(mu^2 + k^2), tending to K N0. With gravity omega^2 = -K N0 mu^2/(mu^2 + k^2), tending to 0. Growth is bounded by sqrt(K N0), and the held side is Jeans-quiet below 1/mu_in. CPF1 (b2)'s c_s^2 = K N0/mu^2 is reproduced (KA3) as the k -> 0 slope; with div P kept, omega stays bounded as mu_in -> 0 |
| C3 convexity | Hessian of W: K/(1-s)^2 and K/(1-s) > 0 for 0 < s < 1, so the constraint is uniquely solvable (row 2.7) |
| C4 across the switch | solvable iff s = G N(<r)/(r^2 a0) < 1. NFW supply L1: s_max 0.316-0.747 (canonical) / 0.262-0.618 (alt), 16/16. Law profile L2: s < 1, 16/16 (A2: s -> 1 only at the point mass). phi and v are continuous; the acceleration jumps by a finite amount |
| C5 (M) | FAILS: H linear in the multiplier's momentum |
| C6 (V) | Delta L = 4.66-9.72 (canonical) / 4.12-8.15 (alt) M_b v_f^2 (L1), not 0 |
| D1 early | n = 0 on FRW (J = a^3 > 0), so ACT2 is the adopted action at mu_out and H1-H3 carry the record's numbers. f_P = (k/mu_out)^2 = 1.3e-14 / 1.3e-10 / 1.3e-6 at k = 1 / 100 / 1e4 per Mpc. Not computed: when the first minihalos' clock crosses k times. That sets the converted fraction by z 20 against H13 (<= 1 %) |
| E1 | H = (mu^2/2K) h^2 + W + N v^2/2 + N Phi (identity). The clock part is >= 0 |
| E2 | dH/d(mu^2)\|_N = -h^2/(2K). W_sw > 0 in 32/32 cells: L1 4.29-8.08 / 3.85-7.15, L2 3.30-9.63 / 3.68-10.22 M_b v_f^2 (canonical / alt). Dust energy before: <= 1.6e-9. Skin: <= 2.6e-5 |
| E3 | second variation (1/(1-s)^2 - 1)/x^2 >= 0, so the law's profile is the held minimum. Relaxation release R = 0.25-0.70 / 0.27-0.87. Net arrival-at-rest to held minimum: 3.72-7.79 / 3.12-6.83 (MBS1's D_vir(Q_k): 3.48-6.39) |

## 4. Where the energy goes: the channel table (E4)

| channel | status |
|---|---|
| element's kinetic energy at its k-th crossing | empty: the caustic is the crossed shell's apocentre, so radial v = 0 (CPF1 (c)); non-radial not computed |
| infall (gravitational energy of the gathering) | not available at the switch (positions fixed). Only a non-local transfer from other elements could route it, and no such term exists. MBS1's T0 also needs late collapse (0/16 at 2.6 Gyr) |
| baryons (binding, supernovae) | closed: couplings to matter R541A-E, supernova feedback C40. Binding covers 0/16 (MBS1) |
| vacuum / dark energy | **not closed** inside the xi band (MBS1 R8: C26 closed beyond the band). Size (A1, post hoc): Delta Omega 2.0e-8 / 2.4e-8, xi 7.8e-8 / 9.1e-8 against [-0.0035, +0.0011]. The adopted action has no such exchange term; writing one is a new coupling |
| count multiplier | ghost (C5) |
| dissipative sink (for R) | a sink, not a source. Class K1(c) / VSH1 is closed as a delivery route; as relaxation of already-held charge it is not graded on the record. H11 for a dissipative held state is not computed |

So not every channel is closed. The vacuum is the one open payer. It is background-safe by about 4 orders (xi 9e-8 against +0.0011) inside the
xi band, but it is not in the action.

## 5. Known answers and MUTATE

| check | result |
|---|---|
| KA1 row 2.3 | J_Y = -1/(1+u), 1 + J_Y = u/(1+u): PASS |
| KA2 row 9.3 | residual 0, J(0) = 1, min J = 1 - A; scan folds exactly for A = 1.0 and 1.5: PASS |
| KA3 CPF1 (b2) H12 | kinetic mu^2/(2K), gradient h0 mu^2/(2K), c_s^2 = h0 = K N0/mu^2: PASS |
| KA4 own action's static limit | g/(a0+g) = u/(1+u) (row 2.5); balance iff g^2 = g_N (g + a0) (row 4.1); W' inverts the constitutive law: PASS |
| KA5 | X_law(60) = 59.50; x_t inverts X_law; RRG1 demand = X_law(x_k) to 2e-16: PASS |
| KA6 (not blind) | energy functional with the tail = PAY1's E_H(Q) at Q = 2, 10, 59.5 to 1e-10: PASS |
| M1 transfer coupling sign flipped | B1 FAILS (residual != 0), the static law becomes (2 a0 + g)/(a0 + g): bites |
| M2 N without its dust term | B1 FAILS: bites |
| M3 W -> -W | C1 FAILS (ghost for k > mu), C3 FAILS: bites |

## 6. Limits

- Newtonian, spherical numbers, point-mass baryons.
- The supply is MBS1's upper bound (RRG1's NFW reference layout L1), or the law's profile holding the same charge (L2).
  Arrival is taken at rest. Elements actually switch at their own apocentres at different times; that is not modelled.
- Multi-stream sharing of the one P uses equal constant weights, a choice the action does not fix. Total N holds for
  any constant weights.
- The covariant form is stated, not derived beyond Newtonian order.
- H9, H11 and the minihalo epoch (H13) are not computed.
- Compute: 0.8 s (sympy) and 21 s (numbers), nice 19.
- Nothing downloaded. No existing file edited. RTN1 and XCF1 were not touched. SRH1's prefix was executed read-only,
  as RRG1 does.

Files: `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt`, `AMENDMENTS.md`, `act2_derive.py/.out/.json`,
`act2_derive_MUTATE.out/.json`, `act2_numbers.py/.out/.json`, `run_main.txt`, `run_MUTATE.txt`.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
